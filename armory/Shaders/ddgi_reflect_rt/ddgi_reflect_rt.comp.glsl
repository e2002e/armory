#version 460
#extension GL_EXT_ray_query : require

// Reflections for DDGI with hardware rays, in place of the voxel specular
// cones (voxel_resolve_specular): writes the incoming specular radiance of the
// visible surfaces into "voxels_specular", read by deferred_light.
//
// With the SSR fallback, screen space reflections are kept where they found a
// hit and rays are traced elsewhere. One ray per pixel along a GGX sampled
// reflection direction (the noise changes every frame, TAA averages it); very
// rough surfaces fade to the probes' irradiance around the reflection
// direction, a blurred reflection without the noise. Hits are shaded like the
// probe rays (std/ddgi_rt.glsl).

layout (local_size_x = 8, local_size_y = 8, local_size_z = 1) in;

#include "compiled.inc"
#define _DDGISample
#include "std/ddgi.glsl"
#include "std/ddgi_rt.glsl"
#include "std/gbuffer.glsl"
#include "std/math.glsl"
#include "std/brdf.glsl"

uniform sampler2D gbufferD;
uniform sampler2D gbuffer0;
uniform layout(rgba16f) image2D voxels_specular; // RGBA64 under rp_ddgi, see Inc.initGI
uniform mat4 InvVP;
uniform vec3 eye;
uniform vec2 postprocess_resolution;
uniform int ddgiFrame;
#ifdef _Rad
uniform sampler2D senvmapRadiance;
uniform int envmapNumMipmaps;
#endif
#ifdef _SSRVoxelFallback
uniform sampler2D ssrFallback; // SSR color, confidence in alpha
#endif

// Uncorrelated noise per pixel and frame (PCG 3D hash). Interleaved gradient
// noise leaves its diagonal structure visible once TAA upscales the image.
uvec3 pcg3d(uvec3 v) {
	v = v * 1664525u + 1013904223u;
	v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
	v ^= v >> 16u;
	v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
	return v;
}

vec2 noise2(const vec2 pixel) {
	uvec3 h = pcg3d(uvec3(uvec2(pixel), uint(ddgiFrame)));
	return vec2(h.xy) * (1.0 / 4294967296.0);
}

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = (pixel + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif

	float depth = textureLod(gbufferD, uv, 0.0).r * 2.0 - 1.0;
	if (depth == 0) return;

	// The depth is half resolution, the farthest of 2x2 pixels (downsample_depth),
	// and unfiltered: reconstruct the position at the center of its depth texel.
	// It can still be behind the surface by about a texel's footprint divided by
	// the cosine to the view, see the ray origin below.
	vec2 depthSize = vec2(textureSize(gbufferD, 0));
	vec2 uvD = (floor(uv * depthSize) + 0.5) / depthSize;
	vec4 worldPos = InvVP * vec4(uvD * 2.0 - 1.0, depth, 1.0);
	vec3 P = worldPos.xyz / worldPos.w;
	vec4 worldPosX = InvVP * vec4((uvD + vec2(1.0 / depthSize.x, 0.0)) * 2.0 - 1.0, depth, 1.0);
	float footprint = length(worldPosX.xyz / worldPosX.w - P);

	vec4 g0 = textureLod(gbuffer0, uv, 0.0);
	vec3 n;
	n.z = 1.0 - abs(g0.x) - abs(g0.y);
	n.xy = n.z >= 0.0 ? g0.xy : octahedronWrap(g0.xy);
	n = normalize(n);
	float roughness = g0.z;

	#ifdef _SSRVoxelFallback
	// As in voxel_resolve_specular: rays only where SSR found nothing, gathered
	// over a 5x5 neighborhood for a gradual transition
	vec2 texel = 1.0 / vec2(textureSize(ssrFallback, 0));
	vec3 ssrSum = vec3(0.0);
	float confSum = 0.0;
	for (int j = -2; j <= 2; j++) {
		for (int i = -2; i <= 2; i++) {
			vec4 s = textureLod(ssrFallback, uv + vec2(i, j) * texel, 0.0);
			ssrSum += s.rgb * s.a;
			confSum += s.a;
		}
	}
	float conf = confSum / 25.0;
	vec3 ssrCol = ssrSum / max(confSum, 1e-4);
	if (conf >= 0.99) {
		imageStore(voxels_specular, ivec2(pixel), vec4(ssrCol, 1.0));
		return;
	}
	#endif

	vec3 v = normalize(eye - P);
	vec3 mirror = reflect(-v, n);

	// Probes around the reflection direction: the reflection of a very rough surface
	float gridWeight;
	vec4 irr = ddgiSampleIrradiance(P, mirror, v, ddgiIrradiance, ddgiDepth, ddgiOffsets, gridWeight);
	vec3 blurred = irr.rgb * gridWeight + ddgiEnvironment(mirror) * (1.0 - gridWeight);
	// One ray per pixel is noisy on rough surfaces: fade to the probes from
	// roughness 0.3, entirely by 0.7
	float blur = smoothstep(0.3, 0.7, roughness);

	vec3 color = blurred;
	if (blur < 1.0) {
		// GGX sampled half vector around n (alpha = roughness^2)
		float a = roughness * roughness;
		vec2 u = noise2(pixel);
		float u1 = u.x, u2 = u.y;
		float phi = 6.2831853 * u1;
		float cosTheta = sqrt((1.0 - u2) / (1.0 + (a * a - 1.0) * u2));
		float sinTheta = sqrt(max(0.0, 1.0 - cosTheta * cosTheta));
		vec3 up = abs(n.z) < 0.999 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
		vec3 tx = normalize(cross(up, n));
		vec3 ty = cross(n, tx);
		vec3 h = normalize(tx * (sinTheta * cos(phi)) + ty * (sinTheta * sin(phi)) + n * cosTheta);
		vec3 r = reflect(-v, h);
		if (dot(r, n) <= 0.0) r = mirror;

		// Start in front of the surface: towards the camera by the possible depth
		// error, and off it along its normal
		float depthError = 2.0 * footprint / max(dot(n, v), 0.05);
		vec3 origin = P + v * depthError + n * 0.02;
		vec3 traced;
		float t = ddgiTraceRay(origin, r, 0.0, 1000.0, true, traced);
		#ifdef _Rad
		if (t == -1.0) {
			// Escaped: the sky as deferred_light reflects it, not the
			// irradiance the probe rays use
			traced = textureLod(senvmapRadiance, envMapEquirect(r), getMipFromRoughness(roughness, float(envmapNumMipmaps))).rgb;
			#ifdef _EnvLDR
			traced = pow(traced, vec3(2.2));
			#endif
			traced *= envmapStrength;
		}
		#endif
		if (t <= -2.0) traced = blurred; // started under a surface after all
		// Fireflies: a sample far brighter than the filtered reflection would
		// sparkle through TAA
		float lumTraced = dot(traced, vec3(0.2126, 0.7152, 0.0722));
		float lumMax = 8.0 * max(dot(blurred, vec3(0.2126, 0.7152, 0.0722)), 0.1);
		if (lumTraced > lumMax) traced *= lumMax / lumTraced;
		color = mix(traced, blurred, blur);
	}

	#ifdef _SSRVoxelFallback
	color = mix(color, ssrCol, conf);
	#endif

	imageStore(voxels_specular, ivec2(pixel), vec4(color, 1.0));
}
