#version 460
#extension GL_EXT_ray_query : require

// Reflections for DDGI with hardware rays, in place of the voxel specular
// cones (voxel_resolve_specular): writes the incoming specular radiance of the
// visible surfaces into "voxels_specular", read by deferred_light.
//
// One ray per pixel along a GGX sampled
// reflection direction (the noise changes every frame, TAA averages it); very
// rough surfaces fade to the probes' irradiance around the reflection
// direction, a blurred reflection without the noise. Hits are shaded like the
// probe rays (std/ddgi_rt.glsl), unless the hit is visible on screen: then the
// lit image of the previous frame ("ssr_prev") gives its full shading.
// Screen space first: where the screen space reflections (ssr_fallback) are
// confident no ray is traced, the result is blended by their confidence
// elsewhere, as in voxel_resolve_specular.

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
uniform mat4 VP;
uniform vec3 eye;
uniform vec2 postprocess_resolution;
uniform int ddgiFrame;
#ifdef _Rad
uniform sampler2D senvmapRadiance;
uniform int envmapNumMipmaps;
#endif
#ifdef _SSRVoxelFallback
uniform sampler2D ssrFallback; // SSR color, confidence in alpha
uniform sampler2D ssrPrev; // Lit image of the previous frame
uniform int ddgiScreenHits;
#ifdef _SSRefraction
// Closest refractive backface depth, 1 - z (0: none): the glass is not in
// the lit image, a hit on it must not take the color of what is behind it
uniform sampler2D gbufferD2;
#endif
#endif

// Stratified, not random: the 16 pixels of a 4x4 block take the 16 cells of a
// 4x4 grid over the lobe (in Bayer order, so neighbors are far apart in it).
// The 7x7 filter of ddgi_reflect_temporal then always averages the whole lobe
// evenly, instead of blotches boiling with random numbers
vec2 noise2(const vec2 pixel) {
	const int bayer[16] = int[16](0, 8, 2, 10, 12, 4, 14, 6, 3, 11, 1, 9, 15, 7, 13, 5);
	ivec2 p = ivec2(pixel) & 3;
	int index = bayer[p.y * 4 + p.x];
	// Each frame a different quarter of the stratum, in a cycle of 4 frames
	// (2x2 inside the cell): 16 directions showed a small bright object (an
	// emissive cone on a glossy floor) as 16 shifted copies, 64 over the
	// cycle blend into one. Not jittered per pixel (a fixed grain) nor
	// randomly per frame (with a still camera the light moved over glossy
	// surfaces under DLSS). The 4x4 blocks of a 2x2 group are a quarter of
	// the cycle apart, so every 7x7 filter window holds the 4 quarters in
	// each frame: with the same quarter on every pixel the whole window
	// moved together, the filter saw no disagreement between directions and
	// the temporal blend took each step as a real change, edges reflected
	// on a bar (the neck of a bottle) strobed with the cycle
	int f = (ddgiFrame + ((ivec2(pixel).x >> 2) & 1) + 2 * ((ivec2(pixel).y >> 2) & 1)) & 3;
	vec2 j = (vec2(f & 1, f >> 1) + 0.5) * 0.5;
	return (vec2(index & 3, index >> 2) + j) * 0.25;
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

	// Full resolution depth (ddgi_d), unfiltered: reconstruct the position
	// at the center of its texel. It can still be off the surface by about a
	// texel's footprint divided by the cosine to the view, see the ray origin
	// below.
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
	// Screen space reflections, gathered over 5x5 pixels for a gradual
	// transition to the rays; the pixel's own result when it has one
	float conf = 0.0;
	vec3 ssrCol = vec3(0.0);
	if (ddgiScreenHits != 0) {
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
		conf = confSum / 25.0;
		vec4 own = textureLod(ssrFallback, uv, 0.0);
		// The pixel's own hit on smooth surfaces, the gathered average from
		// slightly rough ones on (one sharp ray per pixel is a grain there)
		vec3 ssrAvg = ssrSum / max(confSum, 1e-4);
		ssrCol = own.a > 0.5 ? mix(own.rgb, ssrAvg, smoothstep(0.02, 0.1, roughness)) : ssrAvg;
		// One screen space ray cannot blur like the GGX lobe of the traced
		// rays: rough surfaces go to the rays, else the screen space part is
		// a sharp, saturated reflection that ends in a step where it hands
		// over to the blurred traced one (Cornell's glossy floor)
		conf *= 1.0 - smoothstep(0.1, 0.3, roughness);
		if (any(isnan(ssrCol)) || any(isinf(ssrCol))) { ssrCol = vec3(0.0); conf = 0.0; }
		if (conf >= 0.99) {
			imageStore(voxels_specular, ivec2(pixel), vec4(ssrCol, 1.0));
			return;
		}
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
		float t = ddgiTraceRay(origin, r, 0.0, 1000.0, true, true, traced);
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
		#ifdef _SSRVoxelFallback
		else if (t >= 0.0 && ddgiScreenHits != 0) {
			// Hit visible on screen: its lit color, with shadows and specular
			vec3 hit = origin + r * t;
			vec4 clip = VP * vec4(hit, 1.0);
			if (clip.w > 0.0) {
				// Sampled at the clip space position, as uv above
				vec2 suv = clip.xy / clip.w * 0.5 + 0.5;
				if (all(greaterThan(suv, vec2(0.0))) && all(lessThan(suv, vec2(1.0)))) {
					float sd = textureLod(gbufferD, suv, 0.0).r * 2.0 - 1.0;
					vec4 sp = InvVP * vec4(suv * 2.0 - 1.0, sd, 1.0);
					vec3 S = sp.xyz / sp.w;
					// The same surface: within the depth error
					float tolerance = 0.05 + 0.02 * distance(eye, hit);
					bool onScreen = distance(S, hit) < tolerance;
					#ifdef _SSRefraction
					// A hit on the glass (or anything in front of its back) is
					// within the tolerance of what is right behind it, like the
					// foot of a glass standing on the bar: not on screen
					float gd = textureLod(gbufferD2, suv, 0.0).r;
					if (gd > 0.0) {
						vec4 gp = InvVP * vec4(suv * 2.0 - 1.0, (1.0 - gd) * 2.0 - 1.0, 1.0);
						if (distance(eye, hit) < distance(eye, gp.xyz / gp.w) + 0.005) onScreen = false;
					}
					#endif
					if (onScreen) {
						// The lit image already holds the reflections of the
						// previous frame: reflected again through F, close to 1
						// on metals and at grazing angles, they feed back and
						// run away. Keep the screen color (shadows, textures,
						// specular) but bound it by the probe shading of the
						// hit, which does not depend on the previous frame
						vec3 screen = textureLod(ssrPrev, suv, 0.0).rgb;
						float lumScreen = dot(screen, vec3(0.2126, 0.7152, 0.0722));
						float lumBound = 2.0 * dot(traced, vec3(0.2126, 0.7152, 0.0722)) + 0.05;
						// A NaN in the lit image (uninitialized at start) would
						// sustain itself through this loop
						if (!any(isnan(screen)) && !any(isinf(screen)))
							traced = lumScreen > lumBound ? screen * (lumBound / lumScreen) : screen;
					}
				}
			}
		}
		#endif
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
	if (any(isnan(color)) || any(isinf(color))) color = blurred;

	imageStore(voxels_specular, ivec2(pixel), vec4(color, 1.0));
}
