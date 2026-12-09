#version 450

// Temporal accumulation of the hardware ray reflections (ddgi_reflect_rt):
// one ray per pixel is noisy on glossy surfaces and TAA alone does not
// average it out, the more so with upscaling. The raw result is filtered over
// 3x3 pixels on glossy surfaces and blended into a history reprojected with
// the camera motion, rejected where the surface was not visible. Writes the
// result into "voxels_specular" (read by deferred_light) and the history of
// the next frame (ping-pong).

layout (local_size_x = 8, local_size_y = 8, local_size_z = 1) in;

#include "compiled.inc"

uniform sampler2D raw;      // Current reflections
uniform sampler2D hist;     // Accumulated reflections of the previous frame
uniform sampler2D gbufferD; // Half resolution depth
uniform sampler2D gbuffer0; // Roughness in z
uniform layout(rgba16f) image2D voxels_specular;
uniform layout(rgba16f) image2D histOut;
uniform mat4 InvVP;
uniform mat4 prevVP;
uniform vec2 postprocess_resolution;
uniform int ddgiHistoryValid;

// Weight of the current frame
const float currentWeight = 0.05;

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = (pixel + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif

	vec2 texel = 1.0 / postprocess_resolution;
	vec4 current = textureLod(raw, uv, 0.0);
	float depth = textureLod(gbufferD, uv, 0.0).r;

	// Spatial filter first on glossy surfaces: 3x3 neighbors of a similar
	// depth (linear in view space distance), mirrors stay sharp
	float roughness = textureLod(gbuffer0, uv, 0.0).z;
	float spread = smoothstep(0.05, 0.3, roughness);
	if (spread > 0.0 && depth > 0.0 && depth < 1.0) {
		vec3 sum = current.rgb;
		float wsum = 1.0;
		for (int j = -1; j <= 1; j++) {
			for (int i = -1; i <= 1; i++) {
				if (i == 0 && j == 0) continue;
				vec2 o = uv + vec2(i, j) * texel;
				float d = textureLod(gbufferD, o, 0.0).r;
				float w = spread * exp(-abs(d - depth) * 2000.0);
				sum += textureLod(raw, o, 0.0).rgb * w;
				wsum += w;
			}
		}
		current.rgb = sum / wsum;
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
	imageStore(histOut, ivec2(pixel), vec4(result, clipW));
}
