#version 460
#extension GL_EXT_ray_query : require

// Refraction for DDGI with hardware rays, in place of the voxel cone of
// ssrefr_resolve (Trace Refraction), for one layer of refractive surfaces.
// Writes the traced result ("raw") and the screen space one ("ss"),
// ddgi_refract_filter denoises the first and composites over "tex".
//
// Screen space first when screen space refraction is on: the hits of
// ssrefr_pass are gathered over 5x5 pixels as in ssrefr_resolve, rays are
// traced only where they are not confident (everywhere without it, refrSS is
// then cleared). One ray per pixel, refracted into the medium at the surface
// (around a GGX sampled normal on rough surfaces, stratified), traced to
// where it leaves the medium through a backface,
// refracted out (total internal reflection bounces inside) and traced to what
// it sees. Absorption follows Beer-Lambert over the distance inside, as in
// ssrefr_pass. A surface without a backface behind it (a single sided pane)
// is thin: the view ray passes straight through it.
//
// What the ray sees is taken from the background on screen (the scene
// without this layer, "refr") when it is visible there, it is shaded like the
// probe rays otherwise (std/ddgi_rt.glsl).

layout (local_size_x = 8, local_size_y = 8, local_size_z = 1) in;

#include "compiled.inc"
#define _DDGISample
#include "std/ddgi.glsl"
#include "std/ddgi_rt.glsl"
#include "std/gbuffer.glsl"
#include "std/math.glsl"
#include "std/brdf.glsl"

uniform sampler2D gbufferD;   // Depth with the refractive layer
uniform sampler2D gbuffer0;
uniform sampler2D gbuffer_refraction; // ior\opacity
uniform sampler2D gbufferD1;  // Background depth, refractive layer excluded
uniform sampler2D background; // Background color
uniform sampler2D refrSS;     // ssrefr_pass: screen space hit uv, confidence, attenuation
uniform layout(rgba16f) image2D rawOut; // Traced refraction, alpha 1 where traced
uniform layout(rgba16f) image2D ssOut;  // Screen space refraction, confidence in alpha
uniform mat4 InvVP;
uniform mat4 VP;
uniform vec3 eye;
uniform vec2 postprocess_resolution;
uniform int ddgiFrame;
#ifdef _Rad
uniform sampler2D senvmapRadiance;
uniform int envmapNumMipmaps;
#endif

const int MAX_INSIDE_BOUNCES = 4;

// Stratified as ddgi_reflect_rt, not random: random directions change every
// frame, a ray landing on something much brighter or darker than its
// neighbors flashes. The 16 pixels of a 4x4 block take the 16 cells of a 4x4
// grid over the lobe (Bayer order), ddgi_refract_filter averages each cell
// of a block evenly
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

// GGX sampled microfacet normal around n (alpha = roughness^2)
vec3 sampleGGX(const vec3 n, const float roughness, const vec2 u) {
	float a = roughness * roughness;
	float phi = 6.2831853 * u.x;
	float cosTheta = sqrt((1.0 - u.y) / (1.0 + (a * a - 1.0) * u.y));
	float sinTheta = sqrt(max(0.0, 1.0 - cosTheta * cosTheta));
	vec3 up = abs(n.z) < 0.999 ? vec3(0.0, 0.0, 1.0) : vec3(1.0, 0.0, 0.0);
	vec3 tx = normalize(cross(up, n));
	vec3 ty = cross(n, tx);
	return normalize(tx * (sinTheta * cos(phi)) + ty * (sinTheta * sin(phi)) + n * cosTheta);
}

vec3 environment(const vec3 dir, const float roughness) {
	#ifdef _Rad
	vec3 c = textureLod(senvmapRadiance, envMapEquirect(dir), getMipFromRoughness(roughness, float(envmapNumMipmaps))).rgb;
	#ifdef _EnvLDR
	c = pow(c, vec3(2.2));
	#endif
	return c * envmapStrength;
	#else
	return ddgiEnvironment(dir);
	#endif
}

// What a ray leaving the medium sees
vec3 traceOut(const vec3 origin, const vec3 dir, const float roughness) {
	vec3 o = origin;
	float t;
	vec3 n;
	int material;
	vec3 hit;
	// The rays see every mesh as opaque. Where the screen shows something
	// behind the hit, the surface hit is not drawn there: the cut out part of
	// an alpha clipped mesh (a label wrapped around a bottle) or another
	// refractive surface. The ray goes on through it: shading it instead put
	// flat patches of the label's color in the holes, and which pixels did
	// changed with the TAA/upscaling jitter (flicker)
	for (int pass = 0; pass < 3; pass++) {
		if (!ddgiIntersectSolid(o, dir, 0.0, 1000.0, t, n, material)) return environment(dir, roughness);
		hit = o + dir * t;

		// Visible in the background on screen: its lit color
		vec4 clip = VP * vec4(hit, 1.0);
		if (clip.w <= 0.0) break;
		vec2 suv = clip.xy / clip.w * 0.5 + 0.5; // Sampled at the clip space position, as uv in main
		if (!(all(greaterThan(suv, vec2(0.0))) && all(lessThan(suv, vec2(1.0))))) break;
		float sd = textureLod(gbufferD1, suv, 0.0).r * 2.0 - 1.0;
		vec4 sp = InvVP * vec4(suv * 2.0 - 1.0, sd, 1.0);
		vec3 screenP = sp.xyz / sp.w;
		float tolerance = 0.02 + 0.01 * distance(eye, hit);
		if (distance(screenP, hit) < tolerance) return textureLod(background, suv, 0.0).rgb;
		// The screen sees past the hit: go on behind it
		if (distance(eye, screenP) > distance(eye, hit) + tolerance) {
			o = hit + dir * 0.002;
			continue;
		}
		// The surface on screen lies on the way to the hit: the ray went
		// through something drawn that it does not see (a mesh missing from
		// the ray traced scene, a single sided one), take its color. Stripes
		// of shaded and screen pixels flickered with the jitter behind the
		// label of a bottle
		vec3 rel = screenP - o;
		float along = dot(rel, dir);
		if (along > 0.0 && along < t && length(rel - dir * along) < tolerance) return textureLod(background, suv, 0.0).rgb;
		// Hidden on screen by something in front of it
		break;
	}
	return ddgiShade(hit, n, dir, material);
}

void main() {
	const vec2 pixel = gl_GlobalInvocationID.xy;
	if (any(greaterThanEqual(pixel, postprocess_resolution))) return;
	vec2 uv = (pixel + 0.5) / postprocess_resolution;
	#ifdef _InvY
	uv.y = 1.0 - uv.y;
	#endif

	vec4 gr = textureLod(gbuffer_refraction, uv, 0.0);
	float ior = gr.x;
	float opac = gr.y;
	float depth = textureLod(gbufferD, uv, 0.0).r;
	// Not part of this refractive layer: keep the background
	if (depth >= 1.0 || opac >= 1.0) {
		imageStore(rawOut, ivec2(pixel), vec4(0.0));
		imageStore(ssOut, ivec2(pixel), vec4(0.0));
		return;
	}

	vec4 wp = InvVP * vec4(uv * 2.0 - 1.0, depth * 2.0 - 1.0, 1.0);
	vec3 P = wp.xyz / wp.w;
	vec3 viewDir = normalize(P - eye);

	vec4 g0 = textureLod(gbuffer0, uv, 0.0);
	vec3 n;
	n.z = 1.0 - abs(g0.x) - abs(g0.y);
	n.xy = n.z >= 0.0 ? g0.xy : octahedronWrap(g0.xy);
	n = normalize(n);
	float roughness = g0.z;
	// Seen from behind (a double sided surface): refract as if entering
	if (dot(n, viewDir) > 0.0) n = -n;

	// Screen space hits, weighted by their confidence
	vec2 ssTexel = 1.0 / vec2(textureSize(refrSS, 0));
	vec3 ssSum = vec3(0.0);
	float confSum = 0.0;
	for (int j = -2; j <= 2; j++) {
		for (int i = -2; i <= 2; i++) {
			vec4 s = textureLod(refrSS, uv + vec2(i, j) * ssTexel, 0.0);
			if (s.z <= 0.0) continue;
			ssSum += textureLod(background, s.xy, 0.0).rgb * s.w * s.z;
			confSum += s.z;
		}
	}
	float conf = confSum / 25.0;
	// The pixel's own hit when it has one on smooth surfaces: the average of
	// the neighborhood only fills the pixels without, it would blur the
	// refraction. On rough ones the average: the step jitter of ssrefr_pass
	// is a grain that moves with the TAA jitter, and hits and misses
	// alternating where the confidence falls showed as a dithered seam
	vec4 own = textureLod(refrSS, uv, 0.0);
	vec3 ssAvg = ssSum / max(confSum, 1e-4);
	float spread = smoothstep(0.02, 0.1, roughness);
	vec3 refractionCol = own.z > 0.0 ? mix(textureLod(background, own.xy, 0.0).rgb * own.w, ssAvg, spread) : ssAvg;
	// One screen space ray cannot blur like the GGX lobe of the traced rays:
	// rough surfaces go to the rays, else the screen space part stays sharp
	// next to a blurred traced one
	conf *= 1.0 - smoothstep(0.1, 0.3, roughness);

	if (any(isnan(refractionCol)) || any(isinf(refractionCol))) { refractionCol = vec3(0.0); conf = 0.0; }
	vec4 traced = vec4(0.0);
	if (conf < 0.99) {
		vec3 h = roughness > 0.0 ? sampleGGX(n, roughness, noise2(pixel)) : n;
		if (dot(h, viewDir) >= 0.0) h = n;
		vec3 dir = refract(viewDir, h, 1.0 / max(ior, 1e-3));
		if (dot(dir, dir) == 0.0) dir = viewDir;

		// Inside the medium until a backface lets the ray out
		vec3 origin = P - n * 0.002;
		float travelled = 0.0;
		vec3 radiance;
		bool done = false;
		for (int i = 0; i < MAX_INSIDE_BOUNCES; i++) {
			float t;
			vec3 hn;
			int material;
			if (!ddgiIntersect(origin, dir, 0.0, 1000.0, t, hn, material)) {
				// Open mesh: nothing closes the medium
				radiance = environment(dir, roughness);
				done = true;
				break;
			}
			if (dot(hn, dir) <= 0.0) {
				if (i == 0) {
					// No backface behind the surface: thin, like a single
					// sided pane, the view ray goes straight through
					radiance = traceOut(P + viewDir * 0.002, viewDir, roughness);
				}
				else {
					// An object inside the medium
					travelled += t;
					radiance = ddgiShade(origin + dir * t, hn, dir, material);
				}
				done = true;
				break;
			}
			travelled += t;
			vec3 exitP = origin + dir * t;
			vec3 outDir = refract(dir, -hn, max(ior, 1e-3));
			if (dot(outDir, outDir) == 0.0) {
				// Total internal reflection
				dir = reflect(dir, -hn);
				origin = exitP - hn * 0.002;
				continue;
			}
			radiance = traceOut(exitP + hn * 0.002, outDir, roughness);
			done = true;
			break;
		}
		if (!done) radiance = environment(dir, roughness);

		// One ray per pixel and frame: a ray reaching something far brighter
		// than what is around (a lamp, the sky through a rough surface) flashes
		// for a frame. Bound it by the background behind the surface and the
		// screen space result
		vec3 behind = textureLod(background, uv, 0.0).rgb;
		const vec3 lw = vec3(0.2126, 0.7152, 0.0722);
		float lumRef = max(dot(behind, lw), dot(refractionCol, lw) * step(0.01, conf));
		float lumBound = 3.0 * lumRef + 0.05;
		float lumRad = dot(radiance, lw);
		if (lumRad > lumBound) radiance *= lumBound / lumRad;

		// Beer-Lambert absorption, as in ssrefr_pass: the opacity gives the
		// transmission through one unit of the medium
		float transmission = clamp(1.0 - opac, 0.001, 1.0);
		float absorption = -log(transmission) * ss_refractionAbsorption;
		traced.rgb = radiance * exp(-absorption * travelled) * voxelgiRefr;
		// A NaN written into tex would reach the next frames through the lit
		// image the reflections reuse
		traced.a = any(isnan(traced.rgb)) || any(isinf(traced.rgb)) ? 0.0 : 1.0;
		if (traced.a == 0.0) traced.rgb = vec3(0.0);
	}
	imageStore(rawOut, ivec2(pixel), traced);
	imageStore(ssOut, ivec2(pixel), vec4(refractionCol, conf));
}
