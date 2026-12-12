#version 450

// DDGI probe ray tracing: one thread per (ray, probe).
// The paper traces these rays with DXR; here they are sphere traced through the
// voxel GI clipmaps: the SDF skips empty space, and close to surfaces the voxel
// radiance is composited front to back. The voxel radiance already contains
// direct light, emission and the previous frame's probe irradiance times albedo
// (see voxel_temporal), which gives the paper's infinite bounces.
//
// Output (ddgiRays, one row per probe of the cascade, one column block per cascade): rgb = radiance, a = hit distance,
// -1 when the ray escaped to the environment, -(2 + distance) when it hit the
// back of a surface (the probe is inside geometry, see ddgi_blend).

layout (local_size_x = 32, local_size_y = 1, local_size_z = 1) in;

#include "compiled.inc"
#include "std/ddgi.glsl"
#ifdef _Irr
#include "std/shirr.glsl"
#endif

uniform sampler3D voxels;
uniform sampler3D voxelsSDF;
uniform sampler2D ddgiOffsets;
uniform layout(rgba16f) image2D ddgiRays;
uniform mat4 ddgiRayRotation;
uniform int ddgiCascade;      // cascade traced by this dispatch
uniform int ddgiUpdateStride; // only every ddgiUpdateStride-th probe is traced this frame,
uniform int ddgiUpdateOffset; // starting at ddgiUpdateOffset
uniform float envmapStrength;
#ifdef _Irr
uniform float shirr[7 * 4];
#endif

// Environment radiance for an escaped ray. The SH irradiance is used as a
// (blurred) radiance, like the voxel GI environment term; this is exact for a
// uniform sky and only the low frequencies matter for diffuse probes.
vec3 environment(const vec3 dir) {
#ifdef _Irr
	vec4 shPacked[7];
	for (int i = 0; i < 7; i++)
		shPacked[i] = vec4(shirr[i * 4], shirr[i * 4 + 1], shirr[i * 4 + 2], shirr[i * 4 + 3]);
	vec3 env = shIrradiance(dir, shPacked);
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

void main() {
	int ray = int(gl_GlobalInvocationID.x);
	int local = int(gl_GlobalInvocationID.y) * ddgiUpdateStride + ddgiUpdateOffset;
	if (ray >= ddgiRaysPerProbe || local >= ddgiProbesPerCascade) return;
	int cascade = ddgiCascade;
	int probe = local + cascade * ddgiProbesPerCascade;

	ivec3 s = ddgiProbeStorage(probe);
	ivec3 g = ddgiGlobalCoord(s, ddgiGridMin(cascade));
	vec4 offset = texelFetch(ddgiOffsets, ddgiProbeTile(s, cascade), 0);
	vec3 origin = ddgiProbeBasePosition(g, cascade) + offset.xyz;
	vec3 dir = ddgiRayDirection(ray, ddgiRayRotation);

	vec3 color = vec3(0.0);
	float alpha = 0.0;
	float hitDistance = -1.0;
	bool backface = false;
	float t = 0.0;

	if (mod(offset.w, 2.0) > 0.5) { // w: enabled + 2 * relocation countdown
		for (int i = 0; i < 160; ++i) {
			if (t > ddgiMaxRayDistance) break;
			vec3 P = origin + dir * t;
			int c = ddgiClipmapAt(P, 1.0);
			if (c < 0) break; // left the voxelized volume
			float halfCell = clipmaps[c * 10];
			float cell = halfCell * 2.0;

			// The jump flood SDF counts clipmaps[c] (half a voxel) per voxel of
			// distance: twice the SDF estimates the distance to the closest
			// occupied voxel center (up to 2.0, the SDF saturates at 1.0)
			float dist = 2.0 * ddgiSampleSDF(voxelsSDF, P, c);
			if (dist > cell) {
				// Empty space: the closest voxel surface is at least dist - halfCell away
				t += max(dist - cell, halfCell);
				continue;
			}

			// Close to a surface: composite the voxels, one sample per half voxel,
			// with the same opacity per distance as the voxel cone traces
			vec4 v = ddgiSampleVoxel(voxels, P, c, dir);
			// The voxel faces are stored by surface normal: a voxel opaque only
			// on the faces turned away from the ray is the back of a surface
			if (alpha < 0.5 && v.a < 0.1 && ddgiSampleVoxel(voxels, P, c, -dir).a > 0.5) {
				backface = true;
				hitDistance = t;
				break;
			}
			float a = 1.0 - alpha;
			float alphaPrev = alpha;
			color += a * v.rgb;
			alpha += a * v.a;
			if (hitDistance < 0.0 && alpha > 0.5) {
				// Where the opacity crossed 0.5 between the previous and this sample,
				// pushed half a voxel further: voxelization is conservative, the
				// occupied voxels stick out of the surface. Distances that are too
				// short make the visibility test shadow surfaces against themselves.
				float f = (0.5 - alphaPrev) / max(alpha - alphaPrev, 1e-4);
				hitDistance = t - halfCell * (1.0 - f) + halfCell;
			}
			if (alpha > 0.95) break;
			t += halfCell;
		}
	}
	else {
		// Inactive probe: report a hit at zero distance so its depth stays small
		alpha = 1.0;
		hitDistance = 0.0;
	}

	alpha = clamp(alpha, 0.0, 1.0);
	color = max(color, vec3(0.0)) + (1.0 - alpha) * environment(dir);
	if (backface) {
		color = vec3(0.0);
		hitDistance = -(2.0 + hitDistance);
	}

	imageStore(ddgiRays, ivec2(ray + cascade * ddgiRaysPerProbe, local), vec4(color, hitDistance));
}
