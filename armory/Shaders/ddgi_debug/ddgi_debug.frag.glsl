#version 450

// DDGI probe visualization: the probes are drawn as spheres at their relocated
// positions, shaded with their own irradiance in the direction of the sphere
// normal. Disabled probes (inside geometry) are drawn dark red. Probes of a
// coarse cascade are hidden where a finer cascade covers them.

#include "compiled.inc"
#include "std/gbuffer.glsl"
#include "std/ddgi.glsl"

//!uniform float ddgiGrid[ddgiCascadeCount * 3]; // declared by std/ddgi.glsl
uniform sampler2D gbufferD;
uniform sampler2D ddgiIrradiance;
uniform sampler2D ddgiOffsets;
uniform vec3 eye;
uniform vec3 eyeLook;
uniform vec2 cameraProj;

in vec2 texCoord;
in vec3 viewRay;
out vec4 fragColor;

bool insideCascade(const vec3 p, const int c) {
	vec3 gridPos = p / ddgiCascadeSpacing(c) - vec3(ddgiGridMin(c));
	return all(greaterThanEqual(gridPos, vec3(0.0))) && all(lessThanEqual(gridPos, vec3(ddgiProbeCount - 1)));
}

void main() {
	vec3 dir = normalize(viewRay);
	float depth = textureLod(gbufferD, texCoord, 0.0).r * 2.0 - 1.0;
	float sceneDist = 1e10;
	if (depth < 1.0) sceneDist = length(getPos(eye, eyeLook, dir, depth, cameraProj) - eye);

	float bestT = 1e10;
	ivec3 bestS = ivec3(0);
	int bestC = 0;
	vec3 bestCenter = vec3(0.0);
	float bestActive = 1.0;

	for (int c = 0; c < ddgiCascadeCount; ++c) {
		float spacing = ddgiCascadeSpacing(c);
		float radius = spacing * 0.1;
		ivec3 gridMin = ddgiGridMin(c);
		vec3 boxMin = vec3(gridMin) * spacing - spacing;
		vec3 boxMax = vec3(gridMin + ddgiProbeCount - 1) * spacing + spacing;

		// Clip the view ray to the grid bounds
		vec3 invDir = 1.0 / dir;
		vec3 t0 = (boxMin - eye) * invDir;
		vec3 t1 = (boxMax - eye) * invDir;
		vec3 tmin = min(t0, t1);
		vec3 tmax = max(t0, t1);
		float tNear = max(max(tmin.x, tmin.y), max(tmin.z, 0.0));
		float tFar = min(min(tmax.x, tmax.y), min(tmax.z, min(sceneDist, bestT)));
		if (tNear >= tFar) continue;

		// March in quarter cells; at each step test the 8 probes of the cell
		// (relocated probes stay within 0.45 cells of their grid position)
		ivec3 lastCell = ivec3(-100000);
		for (float t = tNear; t < tFar + spacing * 0.25 && t < bestT; t += spacing * 0.25) {
			ivec3 cell = ivec3(floor((eye + dir * t) / spacing));
			if (cell == lastCell) continue;
			lastCell = cell;
			for (int i = 0; i < 8; ++i) {
				ivec3 g = cell + (ivec3(i, i >> 1, i >> 2) & ivec3(1));
				if (any(lessThan(g, gridMin)) || any(greaterThanEqual(g, gridMin + ddgiProbeCount))) continue;
				// Coarse probes inside a finer cascade are not used there: hide them
				if (c > 0 && insideCascade(ddgiProbeBasePosition(g, c), c - 1)) continue;
				ivec3 s = ddgiStorageCoord(g);
				vec4 offset = texelFetch(ddgiOffsets, ddgiProbeTile(s, c), 0);
				vec3 center = ddgiProbeBasePosition(g, c) + offset.xyz;
				// Ray-sphere intersection
				vec3 oc = eye - center;
				float b = dot(oc, dir);
				float cc = dot(oc, oc) - radius * radius;
				float h = b * b - cc;
				if (h < 0.0) continue;
				float th = -b - sqrt(h);
				if (th > 0.0 && th < bestT && th < sceneDist) {
					bestT = th;
					bestS = s;
					bestC = c;
					bestCenter = center;
					bestActive = mod(offset.w, 2.0); // w: enabled + 2 * relocation countdown
				}
			}
		}
	}
	if (bestT >= 1e10) discard;

	vec3 n = normalize(eye + dir * bestT - bestCenter);
	vec3 irr = textureLod(ddgiIrradiance, ddgiAtlasUV(bestS, bestC, n, DDGI_IRR_TILE), 0.0).rgb;
	fragColor = vec4(bestActive > 0.5 ? irr : vec3(0.3, 0.0, 0.0), 1.0);
}
