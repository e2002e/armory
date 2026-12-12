/*
Dynamic Diffuse Global Illumination

Based on Majercik, Guertin, Nowrouzezahrai, McGuire,
"Dynamic Diffuse Global Illumination with Ray-Traced Irradiance Fields",
Journal of Computer Graphics Techniques, vol. 8, no. 2, 2019.

Probes sit on a regular grid that follows the camera. Each probe stores
- an octahedral irradiance map (DDGI_IRR_TEXELS interior texels, 1 texel border),
  alpha = fraction of its rays that escaped to the environment,
- an octahedral map of the mean distance and mean squared distance to the
  closest surface (DDGI_DEPTH_TEXELS interior texels, 1 texel border),
  used for the Chebyshev visibility test that prevents light leaks.

Instead of hardware ray tracing, the probe rays are sphere traced through the
voxel GI clipmaps (SDF for empty space skipping, voxel radiance at hits).

Cascades (clipmaps): ddgiCascadeCount grids with the same probe count, the
probe spacing doubling from one cascade to the next, all following the camera.
A point is shaded by the finest cascade that contains it, cross-faded into the
next one over the outermost probe cell. Cascade c is stored below cascade c - 1
in the atlases (tile rows c * ddgiProbeCount.z ...) and in the ray buffer
(rows c * probe count ...).

Each grid scrolls with the camera: a probe with integer grid coordinate g is
stored at g mod ddgiProbeCount ("storage" coordinate), so moving the grid only
invalidates the probes of the slices that enter it.

The first probe of each cascade grid is in the uniform ddgiGrid (xyz per cascade).

Requires compiled.inc constants: ddgiProbeCount (ivec3), ddgiCascadeCount,
ddgiSpacing (of cascade 0), ddgiRaysPerProbe, ddgiHysteresis, ddgiNormalBias,
ddgiViewBias, ddgiMaxRayDistance.
*/
#ifndef _DDGI_GLSL_
#define _DDGI_GLSL_

#include "std/constants.glsl"

#define DDGI_IRR_TEXELS 6
#define DDGI_DEPTH_TEXELS 14
#define DDGI_IRR_TILE (DDGI_IRR_TEXELS + 2)
#define DDGI_DEPTH_TILE (DDGI_DEPTH_TEXELS + 2)

#ifndef _DDGIGrid
#define _DDGIGrid
uniform float ddgiGrid[ddgiCascadeCount * 3];
#endif

const int ddgiProbesPerCascade = ddgiProbeCount.x * ddgiProbeCount.y * ddgiProbeCount.z;

ivec3 ddgiGridMin(const int c) {
	return ivec3(round(vec3(ddgiGrid[c * 3], ddgiGrid[c * 3 + 1], ddgiGrid[c * 3 + 2])));
}

// Position of the camera in probe units from the first probe of cascade c:
// ddgiGrid holds its offset in the central cell (times 0.9) on top of the grid
vec3 ddgiCameraCell(const int c) {
	vec3 raw = vec3(ddgiGrid[c * 3], ddgiGrid[c * 3 + 1], ddgiGrid[c * 3 + 2]);
	return (raw - round(raw)) / 0.9 + vec3(ddgiProbeCount / 2);
}

float ddgiCascadeSpacing(const int c) {
	return ddgiSpacing * float(1 << c);
}

// Probe atlas layout: a probe of cascade c with storage coordinate s occupies the
// tile (s.x + s.y * ddgiProbeCount.x, s.z + c * ddgiProbeCount.z).
ivec2 ddgiProbeTile(const ivec3 s, const int c) {
	return ivec2(s.x + s.y * ddgiProbeCount.x, s.z + c * ddgiProbeCount.z);
}

// Probe index over all cascades (row of the ray buffer) <-> storage coordinate, cascade
int ddgiProbeIndex(const ivec3 s, const int c) {
	return s.x + s.y * ddgiProbeCount.x + s.z * ddgiProbeCount.x * ddgiProbeCount.y + c * ddgiProbesPerCascade;
}

ivec3 ddgiProbeStorage(const int probe) {
	int i = probe % ddgiProbesPerCascade;
	return ivec3(i % ddgiProbeCount.x, (i / ddgiProbeCount.x) % ddgiProbeCount.y, i / (ddgiProbeCount.x * ddgiProbeCount.y));
}

ivec3 ddgiStorageCoord(const ivec3 g) {
	return ((g % ddgiProbeCount) + ddgiProbeCount) % ddgiProbeCount;
}

// Global grid coordinate of the probe stored at s, for a grid starting at gridMin
ivec3 ddgiGlobalCoord(const ivec3 s, const ivec3 gridMin) {
	return gridMin + ddgiStorageCoord(s - gridMin);
}

vec3 ddgiProbeBasePosition(const ivec3 g, const int c) {
	return vec3(g) * ddgiCascadeSpacing(c);
}

// Distances stored in the depth maps are clamped to this
float ddgiMaxDepth(const int c) {
	return ddgiCascadeSpacing(c) * 1.5;
}

// Octahedral mapping, [-1, 1]^2 <-> unit sphere
vec2 ddgiSignNotZero(const vec2 v) {
	return vec2(v.x >= 0.0 ? 1.0 : -1.0, v.y >= 0.0 ? 1.0 : -1.0);
}

vec2 ddgiOctEncode(vec3 n) {
	n /= (abs(n.x) + abs(n.y) + abs(n.z));
	vec2 r = n.xy;
	if (n.z < 0.0) r = (1.0 - abs(n.yx)) * ddgiSignNotZero(n.xy);
	return r;
}

vec3 ddgiOctDecode(const vec2 o) {
	vec3 n = vec3(o, 1.0 - abs(o.x) - abs(o.y));
	if (n.z < 0.0) n.xy = (1.0 - abs(n.yx)) * ddgiSignNotZero(n.xy);
	return normalize(n);
}

// Direction of a texel inside a tile of tileSize texels (interior + 1 texel border).
// Border texels take the direction of the interior texel they mirror, so that
// bilinear filtering across the tile edge matches the octahedral wrap.
vec3 ddgiTexelDirection(ivec2 t, const int tileSize) {
	const int last = tileSize - 1;
	bool bx = t.x == 0 || t.x == last;
	bool by = t.y == 0 || t.y == last;
	if (bx && by) { // corners
		t = ivec2(t.x == 0 ? last - 1 : 1, t.y == 0 ? last - 1 : 1);
	}
	else if (by) {
		t = ivec2(last - t.x, t.y == 0 ? 1 : last - 1);
	}
	else if (bx) {
		t = ivec2(t.x == 0 ? 1 : last - 1, last - t.y);
	}
	vec2 o = (vec2(t - 1) + 0.5) / float(tileSize - 2);
	return ddgiOctDecode(o * 2.0 - 1.0);
}

vec2 ddgiAtlasUV(const ivec3 s, const int c, const vec3 dir, const int tileSize) {
	vec2 atlasSize = vec2(ddgiProbeCount.x * ddgiProbeCount.y, ddgiProbeCount.z * ddgiCascadeCount) * float(tileSize);
	vec2 o = ddgiOctEncode(dir) * 0.5 + 0.5;
	vec2 texel = vec2(ddgiProbeTile(s, c) * tileSize) + 1.0 + o * float(tileSize - 2);
	return texel / atlasSize;
}

// Ray directions: a spherical Fibonacci set, randomly rotated every frame
vec3 ddgiSphericalFibonacci(const float i, const float n) {
	const float PHI = 1.6180339887;
	float phi = 6.2831853 * fract(i * (PHI - 1.0));
	float cosTheta = 1.0 - (2.0 * i + 1.0) / n;
	float sinTheta = sqrt(clamp(1.0 - cosTheta * cosTheta, 0.0, 1.0));
	return vec3(cos(phi) * sinTheta, sin(phi) * sinTheta, cosTheta);
}

vec3 ddgiRayDirection(const int i, const mat4 rotation) {
	return normalize(mat3(rotation) * ddgiSphericalFibonacci(float(i), float(ddgiRaysPerProbe)));
}

// Voxel clipmap helpers (clipmaps[] is the voxel GI uniform, read as a global:
// SPIR-V copies arrays passed as parameters)
#ifndef _ConetraceClipmaps
#define _ConetraceClipmaps
uniform float clipmaps[voxelgiClipmapCount * 10];
#endif

// Finest clipmap that contains P with a margin of `border` texels, -1 if none
int ddgiClipmapAt(const vec3 P, const float border) {
	for (int i = 0; i < voxelgiClipmapCount; ++i) {
		vec3 center = vec3(clipmaps[i * 10 + 4], clipmaps[i * 10 + 5], clipmaps[i * 10 + 6]);
		vec3 tc = (P - center) / (clipmaps[i * 10] * vec3(voxelgiResolution)); // [-1, 1] inside
		vec3 toBorder = (1.0 - abs(tc)) * vec3(voxelgiResolution) * 0.5;
		if (min(toBorder.x, min(toBorder.y, toBorder.z)) > border) return i;
	}
	return -1;
}

vec3 ddgiClipmapTC(const vec3 P, const int c) {
	vec3 center = vec3(clipmaps[c * 10 + 4], clipmaps[c * 10 + 5], clipmaps[c * 10 + 6]);
	vec3 tc = (P - center) / (clipmaps[c * 10] * vec3(voxelgiResolution)) * 0.5 + 0.5;
	vec3 halfTexel = vec3(0.5) / vec3(voxelgiResolution);
	return clamp(tc, halfTexel, 1.0 - halfTexel);
}

// Distance to the closest voxel, in world units (saturates at 1.0: R8 texture)
float ddgiSampleSDF(const sampler3D sdf, const vec3 P, const int c) {
	vec3 tc = ddgiClipmapTC(P, c);
	tc.y = (tc.y + float(c)) / float(voxelgiClipmapCount);
	return textureLod(sdf, tc, 0.0).r;
}

// Radiance leaving the voxels at P towards -dir (anisotropic faces), alpha = opacity
vec4 ddgiSampleVoxel(const sampler3D voxels, const vec3 P, const int c, const vec3 dir) {
	vec3 tc = ddgiClipmapTC(P, c);
	tc.y = (tc.y + float(c)) / float(voxelgiClipmapCount);
	const float faces = float(6 + DIFFUSE_CONE_COUNT);
	vec3 face = vec3(dir.x < 0.0 ? 0.0 : 1.0, dir.y < 0.0 ? 2.0 : 3.0, dir.z < 0.0 ? 4.0 : 5.0);
	vec3 w = abs(dir);
	float x = tc.x / faces;
	return w.x * textureLod(voxels, vec3(x + face.x / faces, tc.yz), 0.0)
		 + w.y * textureLod(voxels, vec3(x + face.y / faces, tc.yz), 0.0)
		 + w.z * textureLod(voxels, vec3(x + face.z / faces, tc.yz), 0.0);
}

#ifdef _DDGISample
// Irradiance of one cascade. weight is 1 inside the cascade grid and fades to 0
// over its outermost probe cell.
vec4 ddgiSampleCascade(const vec3 P, const vec3 n, const vec3 v, const int c,
					sampler2D ddgiIrr, sampler2D ddgiDepth, sampler2D ddgiOffsets, out float weightOut) {
	ivec3 gridMin = ddgiGridMin(c);
	float spacing = ddgiCascadeSpacing(c);
	// The biases are given for cascade 0 and grow with the probe spacing
	float biasScale = float(1 << c);

	vec3 biasedP = P + (n * ddgiNormalBias + v * ddgiViewBias) * biasScale;
	vec3 gridPos = biasedP / spacing - vec3(gridMin); // in probe units, 0 = first probe
	vec3 maxPos = vec3(ddgiProbeCount - 1);

	// Fade out towards the grid border over a quarter of the grid (at least one
	// cell) per axis, so the switch to the coarser cascade is gradual: over a
	// single cell it shows as a line where the cascades differ slightly. The
	// fade is centered on the camera, not on the grid: the grid moves by
	// whole cells and the mix of the cascades jumped everywhere in the fade
	// at each step, the diffuse light danced as the camera moved. The box
	// is the largest the grid holds wherever the camera is in its cell
	vec3 halfBox = min(vec3(ddgiProbeCount / 2), maxPos - vec3(ddgiProbeCount / 2)) - 0.5;
	vec3 toBorder = min(halfBox - abs(gridPos - ddgiCameraCell(c)), min(gridPos, maxPos - gridPos));
	vec3 blendCells = max(vec3(1.0), vec3(ddgiProbeCount - 1) * 0.25);
	vec3 axisWeight = clamp(toBorder / blendCells, 0.0, 1.0);
	axisWeight = axisWeight * axisWeight * (3.0 - 2.0 * axisWeight); // smoothstep
	weightOut = axisWeight.x * axisWeight.y * axisWeight.z;
	if (weightOut <= 0.0) return vec4(0.0);

	ivec3 base = clamp(ivec3(floor(gridPos)), ivec3(0), ddgiProbeCount - 2);
	vec3 alpha = clamp(gridPos - vec3(base), 0.0, 1.0);

	vec4 sum = vec4(0.0);
	float sumWeight = 0.0;
	for (int i = 0; i < 8; ++i) {
		ivec3 corner = ivec3(i, i >> 1, i >> 2) & ivec3(1);
		ivec3 g = gridMin + base + corner;
		ivec3 s = ddgiStorageCoord(g);
		vec4 offset = texelFetch(ddgiOffsets, ddgiProbeTile(s, c), 0);
		if (mod(offset.w, 2.0) < 0.5) continue; // probe inside geometry (w: enabled + 2 * relocation countdown)

		vec3 probeP = ddgiProbeBasePosition(g, c) + offset.xyz;
		vec3 trilinear = mix(1.0 - alpha, alpha, vec3(corner));

		// Smooth backface test: probes behind the surface barely contribute
		vec3 dirToProbe = normalize(probeP - P);
		float backface = (dot(dirToProbe, n) + 1.0) * 0.5;
		float weight = backface * backface + 0.2;

		// Chebyshev visibility test (variance shadow map like)
		vec3 probeToP = biasedP - probeP;
		float distToProbe = length(probeToP);
		vec3 dirFromProbe = probeToP / max(distToProbe, 1e-5);
		vec3 moments = textureLod(ddgiDepth, ddgiAtlasUV(s, c, dirFromProbe, DDGI_DEPTH_TILE), 0.0).rgb;
		// Probe inside geometry: many of its rays hit backfaces
		float outside = 1.0 - smoothstep(0.15, 0.3, moments.z);
		if (outside <= 0.0) continue;
		float mean = moments.x;
		float variance = abs(mean * mean - moments.y);
		float chebyshev = 1.0;
		if (distToProbe > mean) {
			float d = distToProbe - mean;
			chebyshev = variance / (variance + d * d);
			chebyshev = max(chebyshev * chebyshev * chebyshev, 0.0);
		}
		weight *= max(0.05, chebyshev);
		weight = max(1e-6, weight);

		// Crush tiny weights to reduce leaking
		const float crush = 0.2;
		if (weight < crush) weight *= weight * weight / (crush * crush);

		weight *= trilinear.x * trilinear.y * trilinear.z * outside;

		vec4 irr = textureLod(ddgiIrr, ddgiAtlasUV(s, c, n, DDGI_IRR_TILE), 0.0);
		sum += irr * weight;
		sumWeight += weight;
	}

	if (sumWeight <= 0.0) {
		weightOut = 0.0; // every probe around is disabled: let the coarser cascade answer
		return vec4(0.0);
	}
	return sum / sumWeight;
}

// Irradiance at P with normal n, seen from direction v (towards the viewer).
// rgb = irradiance (cosine weighted mean radiance, the convention of the voxel
// diffuse cone traces), a = environment visibility.
// gridWeight is 1 inside the cascades and fades to 0 at the border of the last one.
vec4 ddgiSampleIrradiance(const vec3 P, const vec3 n, const vec3 v,
					sampler2D ddgiIrr, sampler2D ddgiDepth, sampler2D ddgiOffsets, out float gridWeight) {
	vec4 sum = vec4(0.0);
	float remaining = 1.0;
	for (int c = 0; c < ddgiCascadeCount; ++c) {
		float w;
		vec4 irr = ddgiSampleCascade(P, n, v, c, ddgiIrr, ddgiDepth, ddgiOffsets, w);
		sum += irr * (w * remaining);
		remaining *= 1.0 - w;
		if (remaining <= 0.0) break;
	}
	gridWeight = 1.0 - remaining;
	if (gridWeight <= 0.0) return vec4(0.0, 0.0, 0.0, 1.0);
	return sum / gridWeight;
}
#endif

#endif
