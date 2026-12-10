/*
Hardware ray queries against the DDGI scene (DDGIScene.hx), shared by the probe
trace (ddgi_trace_rt), the reflections (ddgi_reflect_rt) and the refraction
(ddgi_refract_rt).

The including shader must start with
	#version 460
	#extension GL_EXT_ray_query : require
and include compiled.inc and std/ddgi.glsl with _DDGISample defined.

A hit is shaded like a diffuse surface: albedo * (direct light of the scene
lights, with a shadow ray each + the probes' irradiance) + emission. Misses
see the environment's SH irradiance used as a blurred radiance.
*/
#ifndef _DDGI_RT_GLSL_
#define _DDGI_RT_GLSL_

#ifdef _Irr
#include "std/shirr.glsl"
#endif

uniform accelerationStructureEXT ddgiScene;
uniform sampler2D ddgiTriangles; // DDGIScene.triangles
uniform sampler2D ddgiInstances; // DDGIScene.instances
uniform sampler2D ddgiLights;    // DDGIScene.lights
uniform sampler2D ddgiIrradiance;
uniform sampler2D ddgiDepth;
uniform sampler2D ddgiOffsets;
uniform int ddgiLightCount;
uniform float envmapStrength;
#ifdef _Irr
uniform float shirr[7 * 4];
#endif

const int DDGI_SCENE_WIDTH = 4096; // DDGIScene.WIDTH

vec4 ddgiFetch1D(sampler2D tex, const int i) {
	return texelFetch(tex, ivec2(i % DDGI_SCENE_WIDTH, i / DDGI_SCENE_WIDTH), 0);
}

vec3 ddgiEnvironment(const vec3 n) {
#ifdef _Irr
	vec4 shPacked[7];
	for (int i = 0; i < 7; i++)
		shPacked[i] = vec4(shirr[i * 4], shirr[i * 4 + 1], shirr[i * 4 + 2], shirr[i * 4 + 3]);
	vec3 env = shIrradiance(n, shPacked);
	#ifdef _EnvTex
	env /= PI;
	#endif
	#ifdef _EnvLDR
	env = pow(env, vec3(2.2));
	#endif
	return max(env, vec3(0.0)) * envmapStrength;
#else
	return vec3(0.0);
#endif
}

bool ddgiOccluded(const vec3 origin, const vec3 dir, const float dist) {
	rayQueryEXT q;
	rayQueryInitializeEXT(q, ddgiScene, gl_RayFlagsOpaqueEXT | gl_RayFlagsTerminateOnFirstHitEXT, 0xFF, origin, 0.0, dir, dist);
	while (rayQueryProceedEXT(q)) {}
	return rayQueryGetIntersectionTypeEXT(q, true) != gl_RayQueryCommittedIntersectionNoneEXT;
}

// Diffuse direct light at P (normal n), lights as in deferred_light:
// sun = color, point/spot = color / d^2, spot cone smoothstep(cos - size) / blend
vec3 ddgiDirectLight(const vec3 P, const vec3 n) {
	vec3 sum = vec3(0.0);
	vec3 origin = P + n * 0.01;
	for (int i = 0; i < ddgiLightCount; ++i) {
		vec4 t0 = ddgiFetch1D(ddgiLights, i * 4);
		vec4 t1 = ddgiFetch1D(ddgiLights, i * 4 + 1);
		vec4 t2 = ddgiFetch1D(ddgiLights, i * 4 + 2);
		vec4 t3 = ddgiFetch1D(ddgiLights, i * 4 + 3);
		int type = int(t0.w + 0.5);
		vec3 l;
		float dist;
		vec3 radiance = t1.rgb;
		if (type == 0) {
			l = t2.xyz; // towards the sun
			dist = 1e4;
		}
		else {
			vec3 ld = t0.xyz - P;
			dist = length(ld);
			l = ld / max(dist, 1e-4);
			radiance /= max(dist * dist, 1e-4);
			if (type == 2) {
				float localZ = dot(t2.xyz, l);
				if (localZ <= 0.0) continue;
				radiance *= smoothstep(0.0, 1.0, (localZ - t1.w) / max(t2.w, 1e-4));
			}
		}
		float dotNL = dot(n, l);
		if (dotNL <= 0.0 || max(radiance.r, max(radiance.g, radiance.b)) < 1e-4) continue;
		if (t3.x > 0.5 && ddgiOccluded(origin, l, dist - 0.02)) continue;
		sum += radiance * dotNL;
	}
	return sum * (1.0 / PI);
}

// Closest hit of a ray: distance, world normal of the mesh (interpolated
// vertex normals, not flipped towards the ray) and material texel. False on a
// miss.
bool ddgiIntersect(const vec3 origin, const vec3 dir, const float tMin, const float tMax, out float t, out vec3 n, out int material) {
	rayQueryEXT q;
	rayQueryInitializeEXT(q, ddgiScene, gl_RayFlagsOpaqueEXT, 0xFF, origin, tMin, dir, tMax);
	while (rayQueryProceedEXT(q)) {}

	if (rayQueryGetIntersectionTypeEXT(q, true) == gl_RayQueryCommittedIntersectionNoneEXT) {
		t = -1.0;
		n = vec3(0.0);
		material = 0;
		return false;
	}

	t = rayQueryGetIntersectionTEXT(q, true);
	mat3 w2o = mat3(rayQueryGetIntersectionWorldToObjectEXT(q, true));

	int instance = rayQueryGetIntersectionInstanceCustomIndexEXT(q, true);
	int triangle = rayQueryGetIntersectionPrimitiveIndexEXT(q, true);
	vec2 bary = rayQueryGetIntersectionBarycentricsEXT(q, true);
	vec4 inst = ddgiFetch1D(ddgiInstances, instance);
	int tri = int(inst.x + 0.5) + triangle;
	vec4 v0 = ddgiFetch1D(ddgiTriangles, tri * 3);
	vec3 v1 = ddgiFetch1D(ddgiTriangles, tri * 3 + 1).xyz;
	vec3 v2 = ddgiFetch1D(ddgiTriangles, tri * 3 + 2).xyz;
	vec3 nObject = v0.xyz * (1.0 - bary.x - bary.y) + v1 * bary.x + v2 * bary.y;
	// Normals transform with the inverse transpose of the object to world matrix
	n = normalize(nObject * w2o);
	material = int(inst.y + 0.5) + int(v0.w + 0.5) * 2;
	return true;
}

// As ddgiIntersect, through the transparent surfaces (glass, the clear part
// of a mix with a Transparent BSDF: material opacity below 0.5, see
// ddgi_colors.material_opacity). The rays see every mesh as opaque and shaded
// a bottle as a flat solid: its reflection on a bar was a dark shape whose
// thin neck rays found or missed with the jitter (strobing)
bool ddgiIntersectSolid(const vec3 origin, const vec3 dir, const float tMin, const float tMax, out float t, out vec3 n, out int material) {
	vec3 o = origin;
	float travelled = 0.0;
	float tm = tMin;
	for (int i = 0; i < 4; i++) {
		if (!ddgiIntersect(o, dir, tm, tMax - travelled, t, n, material)) return false;
		if (ddgiFetch1D(ddgiInstances, material).a >= 0.5) {
			t += travelled;
			return true;
		}
		float advance = t + 0.002;
		travelled += advance;
		o += dir * advance;
		tm = 0.0;
	}
	return false;
}

// Diffuse shading of a hit at P with normal n: albedo * (direct + probes) + emission
vec3 ddgiShade(const vec3 P, const vec3 n, const vec3 dir, const int material) {
	vec3 albedo = ddgiFetch1D(ddgiInstances, material).rgb;
	vec3 emission = ddgiFetch1D(ddgiInstances, material + 1).rgb;
	float gridWeight;
	vec4 irr = ddgiSampleIrradiance(P, n, -dir, ddgiIrradiance, ddgiDepth, ddgiOffsets, gridWeight);
	vec3 indirect = irr.rgb * gridWeight + ddgiEnvironment(n) * (1.0 - gridWeight);
	return max(albedo * (ddgiDirectLight(P, n) + indirect) + emission, vec3(0.0));
}

// Traces a ray and shades what it hits. Returns the hit distance, -1 on a miss
// (color = environment) and -(2 + distance) when the back of a surface was hit
// (color = 0). With twoSided, backfaces are shaded instead, like the rasterizer
// draws them: with the mesh normal as is, not flipped (a single sided wall lit
// from its front looks lit from behind too). Reflections need it to match the
// screen space reflections they continue. The probe rays need the backfaces to
// find probes inside geometry. throughTransparent: see ddgiIntersectSolid.
float ddgiTraceRay(const vec3 origin, const vec3 dir, const float tMin, const float tMax, const bool twoSided, const bool throughTransparent, out vec3 color) {
	float t;
	vec3 n;
	int material;
	bool found = throughTransparent ? ddgiIntersectSolid(origin, dir, tMin, tMax, t, n, material) : ddgiIntersect(origin, dir, tMin, tMax, t, n, material);
	if (!found) {
		color = ddgiEnvironment(dir);
		return -1.0;
	}
	// Backface from the mesh normals, not the winding: the triangle winding
	// is not reliable (mirrored objects keep their object space winding in
	// the ray query, imported meshes may be inconsistent)
	if (dot(n, dir) > 0.0 && !twoSided) {
		color = vec3(0.0);
		return -(2.0 + t);
	}
	color = ddgiShade(origin + dir * t, n, dir, material);
	return t;
}

#endif
