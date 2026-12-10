//https://lettier.github.io/3d-game-shaders-for-beginners/screen-space-refraction.html
//Implemented by Yvain Douard.

#version 450

#include "compiled.inc"
#include "std/math.glsl"
#include "std/brdf.glsl"
#include "std/gbuffer.glsl"

#ifdef _Brdf
uniform sampler2D senvmapBrdf;
#endif

uniform sampler2D tex;  // Background color, refractive meshes excluded
uniform sampler2D tex1; // Shaded refractive surfaces
uniform sampler2D gbufferD;
uniform sampler2D gbuffer0;
uniform sampler2D gbufferD1; // Opaque scene depth, refractive meshes excluded
uniform sampler2D gbufferD2; // Closest refractive backface depth
uniform sampler2D gbuffer_refraction; // ior\opacity
uniform mat4 P;
uniform mat4 invP;
uniform mat3 V3;
uniform vec2 cameraProj;
uniform vec3 eye;

in vec3 viewRay;
in vec2 texCoord;
out vec4 fragColor;

vec3 hitCoord;
vec3 entryCoord;
// Distance the ray travelled inside the medium
float travelled;
float ior;

const int numBinarySearchSteps = 7;
const int maxSteps = int(ceil(1.0 / ss_refractionRayStep) * ss_refractionSearchDist);

vec2 getProjectedCoord(const vec3 hit) {
	vec4 projectedCoord = P * vec4(hit, 1.0);
	projectedCoord.xy /= projectedCoord.w;
	projectedCoord.xy = projectedCoord.xy * 0.5 + 0.5;
#ifdef _InvY
	projectedCoord.y = 1.0 - projectedCoord.y;
#endif
	return projectedCoord.xy;
}

// > 0.0 once the ray passed behind the opaque scene
float getDeltaDepth(const vec3 hit) {
	float d = textureLod(gbufferD1, getProjectedCoord(hit), 0.0).r;
	return getPosView(viewRay, d, cameraProj).z - hit.z;
}

// > 0.0 once the ray left the refractive medium through a backface
float getDeltaBackface(const vec3 hit) {
	float d = textureLod(gbufferD2, getProjectedCoord(hit), 0.0).r;
	// No backface recorded here, the ray is out of the silhouette already
	if (d <= 0.0) return 1.0;
	return getPosView(viewRay, 1.0 - d, cameraProj).z - hit.z;
}

// View position of the depth d at the screen position uv, like getPosView for
// another pixel than this one
vec3 getPosViewAt(const vec2 uv, const float d) {
	vec2 ndc = uv * 2.0 - 1.0;
#ifdef _InvY
	ndc.y = -ndc.y;
#endif
	vec4 v = invP * vec4(ndc, 1.0, 1.0);
	return vec3(v.xy / v.z, 1.0) * (cameraProj.y / (cameraProj.x - d));
}

// Normal of the backface the ray leaves the medium through, pointing out of
// the medium (along the ray). The backface pass stores it (gba), without it
// (displaced surfaces) it comes from the backface depths around the crossing
// (the neighbor on the same surface on each axis, the closest in depth),
// faceted on low poly meshes. Zero when it cannot be told.
vec3 getBackfaceNormal(const vec3 hit, const vec3 rayDir) {
	vec2 size = vec2(textureSize(gbufferD2, 0));
	vec2 uv = (floor(getProjectedCoord(hit) * size) + 0.5) / size;
	vec4 back = textureLod(gbufferD2, uv, 0.0);
	float c = back.r;
	if (c <= 0.0) return vec3(0.0);
	if (dot(back.gba, back.gba) > 0.0) {
		vec3 n = normalize(V3 * back.gba);
		// Interpolated normals can face the camera near the silhouette
		return dot(n, rayDir) < 0.0 ? reflect(n, normalize(rayDir)) : n;
	}
	vec3 p0 = getPosViewAt(uv, 1.0 - c);
	vec3 axes[2];
	for (int a = 0; a < 2; a++) {
		vec2 o = a == 0 ? vec2(1.0 / size.x, 0.0) : vec2(0.0, 1.0 / size.y);
		float dp = textureLod(gbufferD2, uv + o, 0.0).r;
		float dm = textureLod(gbufferD2, uv - o, 0.0).r;
		vec3 pp = getPosViewAt(uv + o, 1.0 - dp);
		vec3 pm = getPosViewAt(uv - o, 1.0 - dm);
		bool vp = dp > 0.0;
		bool vm = dm > 0.0;
		if (!vp && !vm) return vec3(0.0);
		if (vp && (!vm || abs(pp.z - p0.z) <= abs(pm.z - p0.z))) axes[a] = pp - p0;
		else axes[a] = p0 - pm;
	}
	vec3 n = cross(axes[0], axes[1]);
	if (dot(n, n) <= 0.0) return vec3(0.0);
	n = normalize(n);
	return dot(n, rayDir) < 0.0 ? -n : n;
}

vec4 binarySearch(vec3 dir) {
	float ddepth;
	for (int i = 0; i < numBinarySearchSteps; i++) {
		dir *= 0.5;
		hitCoord -= dir;
		ddepth = getDeltaDepth(hitCoord);
		if (ddepth < 0.0) hitCoord += dir;
	}
	return vec4(getProjectedCoord(hitCoord), 0.0, 1.0);
}

// Refine the position at which the ray crossed the backface
vec3 binarySearchBackface(vec3 dir) {
	vec3 hit = hitCoord;
	for (int i = 0; i < numBinarySearchSteps; i++) {
		dir *= 0.5;
		hit -= dir;
		if (getDeltaBackface(hit) < 0.0) hit += dir;
	}
	return hit;
}

vec4 rayCast(vec3 dir) {
	vec3 rayStep = dir * ss_refractionRayStep;
	bool inside = true;
	#ifdef _VoxelRefract
	// Like the SSR voxel fallback: a crossing is a hit only if the refinement
	// settles on a surface, a ray passing behind an object keeps marching
	// (and falls back to the voxels if it finds nothing)
	float thickness = length(rayStep);
	bool behind = false;
	#endif
	for (int i = 0; i < maxSteps; i++) {
		hitCoord += rayStep;

		// Backface z test, the medium ends here so absorption stops accumulating,
		// and the ray is refracted out as the hardware rays are
		// (ddgi_refract_rt): through a solid object (a ball of glass) only the
		// entry refraction bent the background the wrong way, and the image
		// blended into the traced one where screen space failed
		if (inside && getDeltaBackface(hitCoord) > 0.0) {
			vec3 exitCoord = binarySearchBackface(rayStep);
			travelled = distance(exitCoord, entryCoord);
			inside = false;
			vec3 nb = getBackfaceNormal(exitCoord, rayStep);
			if (dot(nb, nb) > 0.0) {
				vec3 outDir = refract(normalize(rayStep), -nb, ior);
				// Total internal reflection: the screen cannot follow the ray
				// inside, let it pass straight on
				if (dot(outDir, outDir) > 0.0) {
					float stepLen = length(rayStep);
					dir = outDir * length(dir);
					rayStep = outDir * stepLen;
					hitCoord = exitCoord;
					#ifdef _VoxelRefract
					behind = false;
					#endif
					continue;
				}
			}
		}

		#ifdef _VoxelRefract
		float ddepth = getDeltaDepth(hitCoord);
		if (ddepth > 0.0 && !behind) {
			vec3 crossing = hitCoord;
			vec4 coords = binarySearch(rayStep);
			if (abs(getDeltaDepth(hitCoord)) <= thickness) {
				if (inside) travelled = distance(hitCoord, entryCoord);
				return coords;
			}
			hitCoord = crossing;
		}
		behind = ddepth > 0.0;
		#else
		if (getDeltaDepth(hitCoord) > 0.0) {
			vec4 coords = binarySearch(dir);
			if (inside) travelled = distance(hitCoord, entryCoord);
			return coords;
		}
		#endif
	}
	if (inside) travelled = distance(hitCoord, entryCoord);
	return vec4(getProjectedCoord(hitCoord), 0.0, 0.0);
}

void main() {
	vec4 g0 = textureLod(gbuffer0, texCoord, 0.0);
	float roughness = g0.b;
	float metallic;
	uint matid;
	unpackFloatInt16(g0.a, metallic, matid);
	vec4 gr = textureLod(gbuffer_refraction, texCoord, 0.0);
	ior = max(gr.x, 1e-3);
	float opac = gr.y;
	float d = textureLod(gbufferD, texCoord, 0.0).r;

	if (d >= 1.0 || opac == 1.0) {
		#ifdef _VoxelRefract
		fragColor = vec4(0.0, 0.0, 0.0, 1.0);
		#else
		fragColor.rgb = textureLod(tex, texCoord, 0.0).rgb;
		#endif
		return;
	}

	vec2 enc = g0.rg;
	vec3 n;
	n.z = 1.0 - abs(enc.x) - abs(enc.y);
	n.xy = n.z >= 0.0 ? enc.xy : octahedronWrap(enc.xy);
	n = normalize(n);

	vec3 viewNormal = V3 * n;
	vec3 viewPos = getPosView(viewRay, d, cameraProj);
	vec3 viewDir = normalize(viewPos);
	// Seen from behind (a double sided surface): refract as if entering
	if (dot(viewNormal, viewDir) > 0.0) viewNormal = -viewNormal;
	vec3 refracted = refract(viewDir, viewNormal, 1.0 / ior);
	// Total internal reflection, let the ray pass straight through. No
	// backface behind the surface: thin, like a single sided pane, the view
	// ray goes straight through (as the hardware rays)
	if (dot(refracted, refracted) == 0.0 || textureLod(gbufferD2, texCoord, 0.0).r <= 0.0) refracted = viewDir;

	entryCoord = viewPos;
	hitCoord = viewPos;
	travelled = 0.0;

	// Keep the screen space step proportional to the view distance
	vec3 dir = refracted * (1.0 - rand(texCoord) * ss_refractionJitter * roughness) * length(viewPos) * 2.0;

	vec4 coords = rayCast(dir);

	// Beer-Lambert absorption over the distance travelled inside the medium,
	// the opacity gives the transmission through one unit of the medium
	float transmission = clamp(1.0 - opac, 0.001, 1.0);
	float absorption = -log(transmission) * ss_refractionAbsorption;
	float attenuation = exp(-absorption * travelled);

	#ifdef _VoxelRefract
	// Voxel fallback, like the SSR one: this pass only writes the screen space
	// hit, ssrefr_resolve gathers it over 5x5 pixels, traces the voxel cone
	// where the neighborhood is not confident and composites.
	// The confidence says whether the hit is valid, not the artistic fade of
	// the screen space only path:
	// - a hit was found
	float confidence = coords.w;
	// - fade out only over the last 10% of the screen border (and drop hits
	//   projected outside of it)
	vec2 border = min(coords.xy, 1.0 - coords.xy);
	confidence *= clamp(min(border.x, border.y) / 0.1, 0.0, 1.0);
	// - a single screen space ray cannot blur like a wide cone: leave rough
	//   surfaces to the voxels
	confidence *= 1.0 - smoothstep(0.6, 0.8, roughness);
	fragColor = vec4(coords.xy, confidence, attenuation);
	#else
	vec3 refractionCol = textureLod(tex, coords.xy, 0.0).rgb * attenuation;

	vec3 f0 = surfaceF0(refractionCol.rgb, metallic);
	float dotNV = max(dot(viewNormal, -viewDir), 0.0);

	#ifdef _Brdf
	vec2 envBRDF = texelFetch(senvmapBrdf, ivec2(clamp(vec2(dotNV, 1.0 - roughness) * 256.0, 0.0, 255.0)), 0).xy;
	vec3 F = f0 * envBRDF.x + envBRDF.y;
	#else
	vec3 F = f0;
	#endif

	float refractivity = 1.0 - opac;
	vec2 deltaCoords = abs(vec2(0.5, 0.5) - coords.xy);
	float screenEdgeFactor = clamp(1.0 - (deltaCoords.x + deltaCoords.y), 0.0, 1.0);
	float fade = screenEdgeFactor * clamp(abs(refracted.z), 0.0, 1.0);
	vec3 intensity = refractivity * fade * (1.0 - F);

	intensity = clamp(intensity, 0.0, 1.0);

	refractionCol *= intensity;
	vec3 color = textureLod(tex1, texCoord.xy, 0.0).rgb;

	fragColor.rgb = mix(refractionCol, color, opac);
	#endif
}
