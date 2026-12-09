#version 450

// Denoising of the hardware ray reflections (ddgi_reflect_rt): one ray per
// pixel is noisy on glossy surfaces and TAA alone does not average it out,
// the more so with upscaling. The raw result is filtered over 3x3 or 5x5
// pixels on glossy surfaces, then averaged with the filtered result of the previous
// frame only (two images, no recursive history: it lags at most one frame),
// reprojected with the camera motion and rejected where the surface was not
// visible. Writes the result into "voxels_specular" (read by deferred_light)
// and this frame's filtered result for the next one (ping-pong).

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
uniform sampler2D gbufferD; // Half resolution depth
uniform sampler2D gbuffer0; // Roughness in z
uniform layout(rgba16f) image2D voxels_specular;
uniform layout(rgba16f) image2D histOut;
uniform mat4 InvVP;
uniform mat4 prevVP;
uniform vec2 postprocess_resolution;
uniform int ddgiHistoryValid;

// Weight of the current frame against the previous one
const float currentWeight = 0.5;

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = (pixel + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif

	vec2 texel = 1.0 / postprocess_resolution;
	vec4 current = textureLod(raw, uv, 0.0);
	if (any(isnan(current)) || any(isinf(current))) current = vec4(0.0);
	float depth = textureLod(gbufferD, uv, 0.0).r;

	// Spatial filter first on glossy surfaces, mirrors stay sharp: 3x3
	// neighbors, 5x5 from roughness 0.3 with the taps spread out further on
	// rougher surfaces (every 4th pixel at 0.8: their reflection is that
	// blurry anyway), on the same surface (similar depth and normal). Weighted by 1 / (1 + luminance) (Karis): a lone sample far
	// brighter than its neighbors (a ray reaching the sky or a lit wall among
	// darker ones) is not spread into a blotch
	vec4 g0 = textureLod(gbuffer0, uv, 0.0);
	float roughness = g0.z;
	float spread = smoothstep(0.05, 0.3, roughness);
	if (spread > 0.0 && depth > 0.0 && depth < 1.0) {
		vec3 n = decodeNormal(g0.xy);
		int radius = roughness >= 0.3 ? 2 : 1;
		float tapStep = mix(1.0, 4.0, smoothstep(0.3, 0.8, roughness));
		vec3 sum = vec3(0.0);
		float wsum = 0.0;
		for (int j = -radius; j <= radius; j++) {
			for (int i = -radius; i <= radius; i++) {
				vec2 o = uv + vec2(i, j) * texel * tapStep;
				vec3 c = textureLod(raw, o, 0.0).rgb;
				if (any(isnan(c)) || any(isinf(c))) continue;
				float w = 1.0;
				if (i != 0 || j != 0) {
					float d = textureLod(gbufferD, o, 0.0).r;
					vec3 on = decodeNormal(textureLod(gbuffer0, o, 0.0).xy);
					w = spread * exp(-abs(d - depth) * 2000.0) * pow(max(dot(n, on), 0.0), 8.0);
				}
				w /= 1.0 + dot(c, vec3(0.2126, 0.7152, 0.0722));
				sum += c * w;
				wsum += w;
			}
		}
		if (wsum > 0.0) current.rgb = sum / wsum;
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
				result = mix(history.rgb, current.rgb, currentWeight);
			}
		}
	}

	imageStore(voxels_specular, ivec2(pixel), vec4(result, 1.0));
	imageStore(histOut, ivec2(pixel), vec4(current.rgb, clipW));
}
