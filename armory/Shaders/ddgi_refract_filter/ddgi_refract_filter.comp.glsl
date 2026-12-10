#version 450

// Denoising and composite of the hardware ray refraction (ddgi_refract_rt):
// the traced result is filtered on rough surfaces as ddgi_reflect_temporal
// filters the reflections (each of the 16 stratified directions of a 4x4
// block averaged apart over same surface neighbors, then evenly) and blended
// with its history as the reflections are (two images, ping-pong), then
// with the screen space result by its confidence, then composited over "tex"
// as ssrefr_resolve does. Smooth surfaces stay sharp: one direction only.

layout (local_size_x = 8, local_size_y = 8, local_size_z = 1) in;

#include "compiled.inc"
#include "std/gbuffer.glsl"
#include "std/brdf.glsl"

uniform sampler2D raw;      // Traced refraction, alpha 1 where traced
uniform sampler2D ss;       // Screen space refraction, confidence in alpha
uniform sampler2D gbufferD; // Depth with the refractive layer
uniform sampler2D gbuffer0;
uniform sampler2D gbuffer_refraction; // ior\opacity
uniform sampler2D tex1;     // Shaded refractive surfaces
uniform layout(rgba16f) image2D tex;
uniform sampler2D hist;    // Traced and filtered refraction of the previous frame, clip w in alpha
uniform layout(rgba16f) image2D histOut;
uniform mat4 InvVP;
uniform mat4 prevVP;
uniform int ddgiHistoryValid;
uniform vec3 eye;
uniform vec2 postprocess_resolution;
#ifdef _Brdf
uniform sampler2D senvmapBrdf;
#endif

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = (pixel + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif

	float opac = textureLod(gbuffer_refraction, uv, 0.0).y;
	float depth = textureLod(gbufferD, uv, 0.0).r;
	// Not part of this refractive layer: keep the background
	if (depth >= 1.0 || opac >= 1.0) {
		imageStore(histOut, ivec2(pixel), vec4(0.0));
		return;
	}

	vec2 texel = 1.0 / postprocess_resolution;
	vec4 g0 = textureLod(gbuffer0, uv, 0.0);
	vec3 n = getNor(g0.xy);
	float roughness = g0.z;
	float metallic;
	uint matid;
	unpackFloatInt16(g0.w, metallic, matid);
	vec4 cp = InvVP * vec4(uv * 2.0 - 1.0, depth * 2.0 - 1.0, 1.0);
	vec3 P = cp.xyz / cp.w;
	vec3 viewDir = normalize(P - eye);
	if (dot(n, viewDir) > 0.0) n = -n;

	vec4 ssc = textureLod(ss, uv, 0.0);
	vec4 own = textureLod(raw, uv, 0.0);
	vec3 traced = own.rgb;
	float spread = smoothstep(0.02, 0.1, roughness);
	// How much the directions of the lobe disagree (max channel of their
	// standard deviation): see the temporal blend
	float lobeSpread = 0.0;
	if (spread > 0.0 && ssc.a < 0.99) {
		// Plane tolerance: 1% of the distance to the camera
		float planeScale = 100.0 * abs(cp.w);
		vec4 bins[16];
		for (int b = 0; b < 16; b++) bins[b] = vec4(0.0);
		ivec2 ip = ivec2(pixel);
		// Always 7x7, as ddgi_reflect_temporal: an outer ring added only when
		// a direction is missing flips with the jitter of upscaling
		{
			const int r = 3;
			for (int j = -r; j <= r; j++) {
				for (int i = -r; i <= r; i++) {
					vec2 o = uv + vec2(i, j) * texel;
					vec4 c = textureLod(raw, o, 0.0);
					if (c.a <= 0.0) continue;
					float w = 1.0;
					if (i != 0 || j != 0) {
						float d = textureLod(gbufferD, o, 0.0).r;
						if (d >= 1.0) continue;
						vec4 op = InvVP * vec4(o * 2.0 - 1.0, d * 2.0 - 1.0, 1.0);
						float planeDist = abs(dot(n, op.xyz / op.w - P));
						vec3 on = getNor(textureLod(gbuffer0, o, 0.0).xy);
						if (dot(on, viewDir) > 0.0) on = -on;
						w = spread * exp(-planeDist * planeScale) * pow(max(dot(n, on), 0.0), 8.0);
						if (w < 1e-3) continue;
					}
					// Stratum of that pixel (image rows run opposite to the
					// texture rows with _InvY, see uv)
					#ifdef _InvY
					ivec2 q = (ip + ivec2(i, -j)) & 3;
					#else
					ivec2 q = (ip + ivec2(i, j)) & 3;
					#endif
					bins[q.y * 4 + q.x] += vec4(c.rgb * w, w);
				}
			}
		}
		vec3 sum = vec3(0.0);
		float wsum = 0.0;
		for (int b = 0; b < 16; b++) {
			if (bins[b].w <= 0.0) continue;
			float conf = min(bins[b].w, 1.0);
			sum += bins[b].rgb / bins[b].w * conf;
			wsum += conf;
		}
		if (wsum > 0.0) {
			traced = sum / wsum;
			vec3 var2 = vec3(0.0);
			for (int b = 0; b < 16; b++) {
				if (bins[b].w <= 0.0) continue;
				vec3 dv = bins[b].rgb / bins[b].w - traced;
				var2 += dv * dv * min(bins[b].w, 1.0);
			}
			vec3 sd = sqrt(var2 / wsum);
			lobeSpread = max(sd.r, max(sd.g, sd.b));
		}
	}

	// Temporal blend, weights as in ddgi_reflect_temporal: 0.1 when the
	// camera is still (the rays are jittered in their stratum every frame
	// and the TAA/upscaling jitter slides the pixels), half when it moves,
	// all of this frame on large changes. Rejected where the refractive
	// surface was not there (its clip w differs)
	float clipW = 1.0 / cp.w;
	if (own.a > 0.0) {
		vec4 prevPos = prevVP * vec4(P, 1.0);
		vec2 prevUV = (prevPos.xy / prevPos.w) * 0.5 + 0.5;
		if (ddgiHistoryValid != 0 && prevPos.w > 0.0 && all(greaterThan(prevUV, vec2(0.0))) && all(lessThan(prevUV, vec2(1.0)))) {
			vec4 history = textureLod(hist, prevUV, 0.0);
			bool finite = !any(isnan(history)) && !any(isinf(history));
			if (finite && history.a > 0.0 && abs(history.a - prevPos.w) < 0.03 * prevPos.w) {
				float motion = length((prevUV - uv) * postprocess_resolution);
				float w = mix(0.1, 0.5, smoothstep(1.0, 3.0, motion));
				vec3 delta = abs(traced - history.rgb);
				vec3 level = max(traced, history.rgb);
				// Large changes are taken at once, but not those the sampling
				// explains: where the directions disagree (a small bright
				// object, an emissive cone, seen by some of them) the rays
				// moving inside their stratum change the result from frame to
				// frame, taking it whole made the reflection blink. A light
				// switched on changes every direction alike
				float change = max(delta.r, max(delta.g, delta.b)) / (max(level.r, max(level.g, level.b)) + 2.0 * lobeSpread + 0.02);
				w = mix(w, 1.0, smoothstep(0.3, 0.7, change));
				traced = mix(history.rgb, traced, w);
			}
		}
	}
	imageStore(histOut, ivec2(pixel), own.a > 0.0 ? vec4(traced, clipW) : vec4(0.0));
	vec3 refractionCol = mix(traced, ssc.rgb, ssc.a);

	// Composite as ssrefr_resolve
	vec3 f0 = surfaceF0(refractionCol, metallic);
	float dotNV = max(dot(n, -viewDir), 0.0);
	#ifdef _Brdf
	vec2 envBRDF = texelFetch(senvmapBrdf, ivec2(clamp(vec2(dotNV, 1.0 - roughness) * 256.0, 0.0, 255.0)), 0).xy;
	vec3 F = f0 * envBRDF.x + envBRDF.y;
	#else
	vec3 F = f0;
	#endif
	vec3 intensity = clamp((1.0 - opac) * (1.0 - F), 0.0, 1.0);
	vec3 color = textureLod(tex1, uv, 0.0).rgb;
	imageStore(tex, ivec2(pixel), vec4(mix(refractionCol * intensity, color, opac), 1.0));
}
