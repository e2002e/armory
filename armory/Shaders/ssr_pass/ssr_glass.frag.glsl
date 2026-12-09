// Glass tiles for the SSR voxel fallback (_SSRVoxelFallback with a refraction
// layer): the closest refractive backface depth (1 - z, 0: none) of each
// 16x16 pixel tile of gbufferD2. The SSR march steps about 20 pixels at a
// time and stepped over thin glass such as the stem of a wine glass, finding
// what is behind it; tested per tile, a step cannot miss it.

#version 450

#include "compiled.inc"

uniform sampler2D gbufferD2;

out float fragColor;

const int tileSize = 16;

void main() {
	ivec2 size = textureSize(gbufferD2, 0);
	ivec2 base = ivec2(gl_FragCoord.xy) * tileSize;
	float closest = 0.0;
	for (int j = 0; j < tileSize; j++) {
		for (int i = 0; i < tileSize; i++) {
			ivec2 p = min(base + ivec2(i, j), size - 1);
			closest = max(closest, texelFetch(gbufferD2, p, 0).r);
		}
	}
	fragColor = closest;
}
