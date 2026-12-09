#version 450

// DDGI probe relocation: moves probes out of geometry along the voxel SDF
// gradient (at most 0.45 probe spacing), and disables those that stay inside.
// The paper's follow-up work does this from the ratio of backface hits; the
// voxel SDF gives the same information directly. Stateless, run every frame.

layout (local_size_x = 4, local_size_y = 4, local_size_z = 4) in;

#include "compiled.inc"
#include "std/ddgi.glsl"

uniform sampler3D voxelsSDF;
uniform layout(rgba16f) image2D ddgiOffsets;

void main() {
	// z runs over the probe rows of all cascades
	ivec3 id = ivec3(gl_GlobalInvocationID.xyz);
	int cascade = id.z / ddgiProbeCount.z;
	ivec3 s = ivec3(id.xy, id.z % ddgiProbeCount.z);
	if (any(greaterThanEqual(s.xy, ddgiProbeCount.xy)) || cascade >= ddgiCascadeCount) return;
	float spacing = ddgiCascadeSpacing(cascade);

	ivec3 g = ddgiGlobalCoord(s, ddgiGridMin(cascade));
	vec3 base = ddgiProbeBasePosition(g, cascade);
	vec3 P = base;
	float probeActive = 1.0;

	int c = ddgiClipmapAt(P, 2.0);
	if (c >= 0) {
		float cell = clipmaps[c * 10] * 2.0;
		// Distances are twice the SDF (see ddgi_trace), which saturates at 1.0 (R8)
		float clearance = min(max(spacing * 0.25, cell), 1.8);
		float maxOffset = spacing * 0.45;
		float sdf = 2.0 * ddgiSampleSDF(voxelsSDF, P, c);
		for (int i = 0; i < 8 && sdf < clearance; ++i) {
			vec3 grad = vec3(
				ddgiSampleSDF(voxelsSDF, P + vec3(cell, 0.0, 0.0), c) - ddgiSampleSDF(voxelsSDF, P - vec3(cell, 0.0, 0.0), c),
				ddgiSampleSDF(voxelsSDF, P + vec3(0.0, cell, 0.0), c) - ddgiSampleSDF(voxelsSDF, P - vec3(0.0, cell, 0.0), c),
				ddgiSampleSDF(voxelsSDF, P + vec3(0.0, 0.0, cell), c) - ddgiSampleSDF(voxelsSDF, P - vec3(0.0, 0.0, cell), c)
			);
			float len = length(grad);
			if (len < 1e-4) break; // flat: deep inside a solid or far from everything
			P += (grad / len) * max(clearance - sdf, cell * 0.5);
			vec3 offset = P - base;
			float offsetLen = length(offset);
			if (offsetLen > maxOffset) P = base + offset * (maxOffset / offsetLen);
			sdf = 2.0 * ddgiSampleSDF(voxelsSDF, P, c);
		}
		// Stuck (flat SDF inside a solid, or squeezed between two surfaces):
		// try the 26 directions at 3 distances, keep the clearest position
		if (sdf < clearance) {
			vec3 best = P;
			float bestSdf = sdf;
			for (int r = 1; r <= 3; ++r) {
				float radius = maxOffset * float(r) / 3.0;
				for (int i = 0; i < 27; ++i) {
					vec3 d = vec3(i % 3, (i / 3) % 3, i / 9) - 1.0;
					if (i == 13) continue; // center
					vec3 Q = base + normalize(d) * radius;
					float q = 2.0 * ddgiSampleSDF(voxelsSDF, Q, c);
					// Prefer the closest position that is clear enough
					if (q > bestSdf + cell * 0.25) { best = Q; bestSdf = q; }
				}
				if (bestSdf >= clearance) break;
			}
			P = best;
			sdf = bestSdf;
		}

		// Still inside a voxel: the probe would only see backfaces
		if (sdf < cell * 0.5) probeActive = 0.0;
	}

	imageStore(ddgiOffsets, ddgiProbeTile(s, cascade), vec4(P - base, probeActive));
}
