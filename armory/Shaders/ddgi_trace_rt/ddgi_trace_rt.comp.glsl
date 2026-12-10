#version 460
#extension GL_EXT_ray_query : require

// DDGI probe ray tracing with hardware ray queries, as in the paper: one
// thread per (ray, probe), closest hit against the scene's triangles, shaded
// by std/ddgi_rt.glsl (direct light with shadow rays + the probes' own
// irradiance for the indirect bounces + emission).
//
// Output: the same ray buffer as ddgi_trace (rgb = radiance, a = hit distance,
// -1 for a miss, -(2 + distance) for a backface hit).

layout (local_size_x = 32, local_size_y = 1, local_size_z = 1) in;

#include "compiled.inc"
#define _DDGISample
#include "std/ddgi.glsl"
#include "std/ddgi_rt.glsl"

uniform layout(rgba16f) image2D ddgiRays;
uniform mat4 ddgiRayRotation;
uniform int ddgiCascade;
uniform int ddgiUpdateStride;
uniform int ddgiUpdateOffset;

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

	vec3 color;
	float hitDistance = ddgiTraceRay(origin, dir, 0.0, ddgiMaxRayDistance, false, false, color);

	imageStore(ddgiRays, ivec2(ray + cascade * ddgiRaysPerProbe, local), vec4(color, hitDistance));
}
