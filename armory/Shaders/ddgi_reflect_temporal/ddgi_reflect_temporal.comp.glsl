#version 450

// Denoising of the hardware ray reflections (ddgi_reflect_rt): one ray per
// pixel is noisy on glossy surfaces and TAA alone does not average it out,
// the more so with upscaling. The raw result is filtered over 7x7
// pixels on glossy surfaces, then blended with the history (two images, ping-
// pong), reprojected with the camera motion and rejected where the surface
// was not visible. Writes the result into "voxels_specular" (read by
// deferred_light) and the history.

layout (local_size_x = 8, local_size_y = 8, local_size_z = 1) in;

#include "compiled.inc"

vec3 decodeNormal(const vec2 enc) {
	// Octahedral, as std/gbuffer.glsl
	vec3 n;
	n.z = 1.0 - abs(enc.x) - abs(enc.y);
	n.xy = n.z >= 0.0 ? enc.xy : (1.0 - abs(enc.yx)) * vec2(enc.x >= 0.0 ? 1.0 : -1.0, enc.y >= 0.0 ? 1.0 : -1.0);
	return normalize(n);
}

uniform sampler2D raw;      // Current reflections
uniform sampler2D hist;     // Filtered reflections of the previous frame
uniform sampler2D gbufferD; // Full resolution depth (ddgi_d)
uniform sampler2D gbuffer0; // Roughness in z
uniform layout(rgba16f) image2D voxels_specular;
uniform layout(rgba16f) image2D histOut;
uniform mat4 InvVP;
uniform mat4 prevVP;
uniform vec2 postprocess_resolution;
uniform int ddgiHistoryValid;

// Weight of this frame in the blend: half when the camera moves, so the
// reflections follow it without lag; 0.1 when still, where the only change
// is the jitter of TAA/upscaling. At a low render scale the jitter slides
// thin surfaces (a step seen at a grazing angle is a few render pixels)
// under the filter window and each of its positions gives a slightly
// different average: DLSS showed that as light moving slowly over glossy
// surfaces, over its cycle of 64 positions. Large changes (objects,
// lights) take this frame at once
const float stillWeight = 0.1;
const float movingWeight = 0.5;

// The 7x7 window of the 8x8 pixels of a group, loaded once: color, world
// position and normal of each pixel, instead of 49 taps of three textures
// and a matrix per pixel (the filter took ~15 ms of a 46 ms frame)
const int R = 3;
const int TILE = 8 + 2 * R;
shared vec4 sCol[TILE * TILE]; // rgb, a: 1 when finite
shared vec4 sPos[TILE * TILE]; // world position, w: 1 on a surface
shared vec3 sNor[TILE * TILE];

vec2 pixelUV(const vec2 p) {
	vec2 uv = (p + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif
	return uv;
}

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	ivec2 ip = ivec2(pixel);

	// Load the tile (image pixel space: rows of the image, whatever _InvY)
	ivec2 origin = ivec2(gl_WorkGroupID.xy) * 8 - R;
	ivec2 res = ivec2(postprocess_resolution);
	for (int k = int(gl_LocalInvocationIndex); k < TILE * TILE; k += 64) {
		ivec2 p = origin + ivec2(k % TILE, k / TILE);
		vec4 col = vec4(0.0);
		vec4 pos = vec4(0.0);
		vec3 nor = vec3(0.0, 0.0, 1.0);
		if (all(greaterThanEqual(p, ivec2(0))) && all(lessThan(p, res))) {
			vec2 o = pixelUV(vec2(p));
			vec3 c = textureLod(raw, o, 0.0).rgb;
			if (!any(isnan(c)) && !any(isinf(c))) col = vec4(c, 1.0);
			float d = textureLod(gbufferD, o, 0.0).r;
			if (d > 0.0 && d < 1.0) {
				vec4 op = InvVP * vec4(o * 2.0 - 1.0, d * 2.0 - 1.0, 1.0);
				pos = vec4(op.xyz / op.w, 1.0);
				nor = decodeNormal(textureLod(gbuffer0, o, 0.0).xy);
			}
		}
		sCol[k] = col;
		sPos[k] = pos;
		sNor[k] = nor;
	}
	barrier();

	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = pixelUV(pixel);

	vec4 current = textureLod(raw, uv, 0.0);
	if (any(isnan(current)) || any(isinf(current))) current = vec4(0.0);
	float depth = textureLod(gbufferD, uv, 0.0).r;

	// Spatial filter on glossy surfaces, mirrors stay sharp: neighbors on
	// the same surface (similar plane and normal), each of the 16 stratified
	// directions of ddgi_reflect_rt (one per pixel of a 4x4 block) averaged
	// apart, then the directions found averaged evenly. A plain weighted sum
	// lets the directions present more often dominate: along the outline of
	// an object, where only one side of the window is on the surface, their
	// 4x4 pattern showed as stair steps switching every other frame. 7x7
	// pixels, so every direction is present (always: an outer ring added
	// only when a direction was missing flipped with the upscaling jitter).
	// No luminance weighting: it would favor the darker directions and leave
	// their pattern
	vec4 g0 = textureLod(gbuffer0, uv, 0.0);
	float roughness = g0.z;
	float spread = smoothstep(0.02, 0.1, roughness);
	// How much the directions of the lobe disagree (max channel of their
	// standard deviation): see the temporal blend
	float lobeSpread = 0.0;
	if (spread > 0.0 && depth > 0.0 && depth < 1.0) {
		ivec2 local = ip - origin; // the center in the tile
		int ci = local.y * TILE + local.x;
		vec3 n = sNor[ci];
		vec3 P = sPos[ci].xyz;
		vec4 cp = InvVP * vec4(uv * 2.0 - 1.0, depth * 2.0 - 1.0, 1.0);
		// Plane tolerance: 1% of the distance to the camera
		float planeScale = 100.0 * abs(cp.w);
		// The directions one at a time, each accumulated in registers (an
		// array of 16 bins indexed per tap lives in local memory): the pixels
		// of stratum (sx, sy) are those with (pixel & 3) == (sx, sy), at most
		// two offsets per axis inside -3..3
		vec3 sum = vec3(0.0);
		vec3 sum2 = vec3(0.0);
		float wsum = 0.0;
		for (int sy = 0; sy < 4; sy++) {
			int dy0 = (sy - ip.y) & 3; // 0..3
			for (int sx = 0; sx < 4; sx++) {
				int dx0 = (sx - ip.x) & 3;
				vec4 bin = vec4(0.0);
				for (int b = 0; b < 2; b++) {
					int dy = dy0 - 4 * b;
					if (dy < -R) continue;
					for (int a = 0; a < 2; a++) {
						int dx = dx0 - 4 * a;
						if (dx < -R) continue;
						int k = (local.y + dy) * TILE + local.x + dx;
						vec4 c = sCol[k];
						if (c.a == 0.0) continue;
						float w = 1.0;
						if (dx != 0 || dy != 0) {
							vec4 op = sPos[k];
							if (op.w == 0.0) continue;
							// Distance to the plane of this surface, not depth: on
							// a floor seen at a grazing angle the depth changes
							// fast and neighbors would drop out in blocks
							float planeDist = abs(dot(n, op.xyz - P));
							w = spread * exp(-planeDist * planeScale) * pow(max(dot(n, sNor[k]), 0.0), 8.0);
							if (w < 1e-3) continue;
						}
						bin += vec4(c.rgb * w, w);
					}
				}
				if (bin.w <= 0.0) continue;
				// A direction seen only through weak neighbors counts less
				float conf = min(bin.w, 1.0);
				vec3 m = bin.rgb / bin.w;
				sum += m * conf;
				sum2 += m * m * conf;
				wsum += conf;
			}
		}
		if (wsum > 0.0) {
			current.rgb = sum / wsum;
			vec3 var2 = max(sum2 / wsum - current.rgb * current.rgb, vec3(0.0));
			vec3 sd = sqrt(var2);
			lobeSpread = max(sd.r, max(sd.g, sd.b));
		}
	}
	vec3 result = current.rgb;
	// Clip space w of this surface, kept in the history to detect disocclusion
	float clipW = 0.0;

	if (depth > 0.0 && depth < 1.0) {
		vec4 wpos = InvVP * vec4(uv * 2.0 - 1.0, depth * 2.0 - 1.0, 1.0);
		clipW = 1.0 / wpos.w;
		wpos /= wpos.w;

		// Camera-only reprojection of the reflecting surface. No clamp to the
		// neighborhood colors: with one ray per pixel a sparse dark (or
		// bright) reflection is often absent from a 3x3 window, a clamp snaps
		// the history to it and flickers. The history is rejected where the
		// surface was not visible instead (its depth differs).
		vec4 prevPos = prevVP * vec4(wpos.xyz, 1.0);
		vec2 prevUV = (prevPos.xy / prevPos.w) * 0.5 + 0.5; // same convention as uv
		if (ddgiHistoryValid != 0 && prevPos.w > 0.0 && all(greaterThan(prevUV, vec2(0.0))) && all(lessThan(prevUV, vec2(1.0)))) {
			vec4 history = textureLod(hist, prevUV, 0.0);
			// The history starts uninitialized, a NaN would stick forever
			bool finite = !any(isnan(history)) && !any(isinf(history));
			if (finite && abs(history.a - prevPos.w) < 0.03 * prevPos.w) {
				// Camera motion in render pixels; the jitter moves at most one
				float motion = length((prevUV - uv) * postprocess_resolution);
				float w = mix(stillWeight, movingWeight, smoothstep(1.0, 3.0, motion));
				vec3 delta = abs(current.rgb - history.rgb);
				vec3 level = max(current.rgb, history.rgb);
				// Large changes are taken at once, but not those the sampling
				// explains: where the directions disagree (a small bright
				// object, an emissive cone, seen by some of them) the rays
				// moving inside their stratum change the result from frame to
				// frame, taking it whole made the reflection blink. A light
				// switched on changes every direction alike
				float change = max(delta.r, max(delta.g, delta.b)) / (max(level.r, max(level.g, level.b)) + 2.0 * lobeSpread + 0.02);
				w = mix(w, 1.0, smoothstep(0.3, 0.7, change));
				result = mix(history.rgb, current.rgb, w);
			}
		}
	}

	imageStore(voxels_specular, ivec2(pixel), vec4(result, 1.0));
	imageStore(histOut, ivec2(pixel), vec4(result, clipW));
}
