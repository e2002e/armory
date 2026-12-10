#version 450

// DDGI probe update: one workgroup per probe, one thread per depth texel
// (16x16 tile), the threads of the upper left 8x8 also update the irradiance
// texel. Border texels compute the value of the interior texel they mirror
// (same direction), so no separate border copy pass is needed.
//
// irradiance: rgb = sum(radiance * max(0, cos)) / sum(max(0, cos)),
//             a = fraction of rays that escaped (environment visibility)
// depth:      rg = mean distance, mean squared distance, weighted by cos^50,
//             b = fraction of rays that hit the back of a surface: above ~0.25
//             the probe is inside geometry and the shading ignores it
// Both are blended with the previous value with hysteresis.

#include "compiled.inc"
#include "std/ddgi.glsl"

layout (local_size_x = 16, local_size_y = 16, local_size_z = 1) in; // DDGI_DEPTH_TILE

uniform layout(rgba16f) image2D ddgiRays;
uniform layout(rgba16f) image2D ddgiIrradiance;
uniform layout(rgba16f) image2D ddgiDepth;
uniform float ddgiGridPrev[ddgiCascadeCount * 3]; // ddgiGrid of the previous frame
uniform int ddgiReset;
uniform mat4 ddgiRayRotation;
uniform int ddgiCascade;      // see ddgi_trace
uniform int ddgiUpdateStride;
uniform int ddgiUpdateOffset;
// Hardware rays: probe relocation from the ray hits (RTXGI) instead of the
// voxel SDF (ddgi_relocate), offsets read and written here
uniform int ddgiRelocate;
uniform layout(rgba16f) image2D ddgiOffsets;

shared vec4 rayData[ddgiRaysPerProbe];
shared vec3 rayDir[ddgiRaysPerProbe];

void main() {
	// One workgroup per updated probe
	int localProbe = int(gl_WorkGroupID.x) * ddgiUpdateStride + ddgiUpdateOffset;
	if (localProbe >= ddgiProbesPerCascade) return; // whole workgroup
	int cascade = ddgiCascade;
	int probe = localProbe + cascade * ddgiProbesPerCascade;
	ivec3 s = ddgiProbeStorage(probe);
	ivec2 tile = ddgiProbeTile(s, cascade);
	float maxDepth = ddgiMaxDepth(cascade);
	ivec2 local = ivec2(gl_LocalInvocationID.xy);

	int threadIndex = local.x + local.y * DDGI_DEPTH_TILE;
	for (int i = threadIndex; i < ddgiRaysPerProbe; i += DDGI_DEPTH_TILE * DDGI_DEPTH_TILE) {
		rayData[i] = imageLoad(ddgiRays, ivec2(i + cascade * ddgiRaysPerProbe, localProbe));
		rayDir[i] = ddgiRayDirection(i, ddgiRayRotation);
	}
	barrier();

	// Probes that just entered the scrolling grid have no history
	ivec3 gridMin = ddgiGridMin(cascade);
	ivec3 gridMinPrev = ivec3(round(vec3(ddgiGridPrev[cascade * 3], ddgiGridPrev[cascade * 3 + 1], ddgiGridPrev[cascade * 3 + 2])));
	ivec3 g = ddgiGlobalCoord(s, gridMin);
	bool fresh = ddgiReset != 0 ||
		any(lessThan(g, gridMinPrev)) || any(greaterThanEqual(g, gridMinPrev + ddgiProbeCount));

	float backfaces = 0.0;
	for (int i = 0; i < ddgiRaysPerProbe; ++i) backfaces += rayData[i].a <= -2.0 ? 1.0 : 0.0;
	backfaces /= float(ddgiRaysPerProbe);

	if (ddgiRelocate != 0 && threadIndex == 0) {
		// The rays started from the current offset: move the probe out of the
		// geometry it is in (behind the closest backface), away from a front
		// face that is too close, or else back towards its grid position.
		// Probes seeing mostly backfaces are disabled until they get out.
		float spacing = ddgiCascadeSpacing(cascade);
		float minFront = spacing * 0.25;
		float maxOffset = spacing * 0.45;
		float closestBack = 1e27, closestFront = 1e27, farthestFront = 0.0;
		vec3 closestBackDir = vec3(0.0), closestFrontDir = vec3(0.0), farthestFrontDir = vec3(0.0);
		for (int i = 0; i < ddgiRaysPerProbe; ++i) {
			float d = rayData[i].a;
			if (d <= -2.0) {
				d = -d - 2.0;
				if (d < closestBack) { closestBack = d; closestBackDir = rayDir[i]; }
			}
			else {
				if (d < 0.0) d = 1e27; // miss: open space
				if (d < closestFront) { closestFront = d; closestFrontDir = rayDir[i]; }
				if (d > farthestFront) { farthestFront = d; farthestFrontDir = rayDir[i]; }
			}
		}
		vec3 offset = imageLoad(ddgiOffsets, tile).xyz;
		vec3 move = vec3(0.0);
		if (backfaces > 0.25 && closestBack < 1e26) {
			move = closestBackDir * (closestBack + minFront * 0.5);
		}
		else if (closestFront < minFront) {
			// Away from the closest surface, if that does not head into another one
			if (dot(closestFrontDir, farthestFrontDir) <= 0.0)
				move = farthestFrontDir * min(minFront - closestFront, farthestFront * 0.5);
			else
				move = -closestFrontDir * (minFront - closestFront);
		}
		else if (closestFront > minFront && dot(offset, offset) > 1e-8) {
			float back = min(closestFront - minFront, length(offset));
			move = -normalize(offset) * back;
		}
		vec3 next = offset + move;
		float len = length(next);
		if (len > maxOffset) next *= maxOffset / len;
		imageStore(ddgiOffsets, tile, vec4(next, backfaces > 0.25 ? 0.0 : 1.0));
	}

	// Depth
	{
		vec3 texelDir = ddgiTexelDirection(local, DDGI_DEPTH_TILE);
		vec2 result = vec2(0.0);
		float sumWeight = 0.0;
		for (int i = 0; i < ddgiRaysPerProbe; ++i) {
			float w = max(0.0, dot(texelDir, rayDir[i]));
			if (w <= 0.0) continue;
			w = pow(w, 50.0);
			float d = rayData[i].a;
			if (d <= -2.0) d = 0.2 * (-d - 2.0); // backface: keep the probe from seeing past it
			else d = d < 0.0 ? maxDepth : min(d, maxDepth);
			result += vec2(d, d * d) * w;
			sumWeight += w;
		}
		if (sumWeight > 1e-6) result /= sumWeight;
		else result = vec2(maxDepth, maxDepth * maxDepth);

		vec3 depth = vec3(result, backfaces);
		ivec2 texel = tile * DDGI_DEPTH_TILE + local;
		if (!fresh) {
			vec3 prev = imageLoad(ddgiDepth, texel).rgb;
			depth = mix(depth, prev, ddgiHysteresis);
		}
		imageStore(ddgiDepth, texel, vec4(depth, 1.0));
	}

	// Irradiance
	if (local.x < DDGI_IRR_TILE && local.y < DDGI_IRR_TILE) {
		vec3 texelDir = ddgiTexelDirection(local, DDGI_IRR_TILE);
		vec4 result = vec4(0.0);
		float sumWeight = 0.0;
		for (int i = 0; i < ddgiRaysPerProbe; ++i) {
			float w = max(0.0, dot(texelDir, rayDir[i]));
			if (w <= 0.0) continue;
			vec4 r = rayData[i];
			if (r.a <= -2.0) continue; // backface: no light from inside geometry
			result += vec4(r.rgb, r.a < 0.0 ? 1.0 : 0.0) * w;
			sumWeight += w;
		}
		if (sumWeight > 1e-6) result /= sumWeight;

		ivec2 texel = tile * DDGI_IRR_TILE + local;
		if (!fresh) {
			vec4 prev = imageLoad(ddgiIrradiance, texel);
			float hysteresis = ddgiHysteresis;
			// Adapt faster to large changes (lights switched on/off, moved
			// objects), relative to the brightness: an absolute threshold is
			// crossed by the ordinary noise of one update in a bright scene,
			// the texel then took that noisy value and the light moved
			// around like firelight. Never all at once: a few updates.
			vec3 delta = abs(result.rgb - prev.rgb);
			float change = max(delta.r, max(delta.g, delta.b));
			float level = max(max(prev.r, max(prev.g, prev.b)), max(result.r, max(result.g, result.b)));
			if (change > 0.8 * max(level, 0.05)) hysteresis *= 0.75;
			// One update moves a texel by at most twice (half) its value: a
			// few rays reaching a lamp or a bright gap made spots pulse. Real
			// changes still go through, over several updates
			result.rgb = clamp(result.rgb, prev.rgb * 0.5, prev.rgb * 2.0 + 0.05);
			result = mix(result, prev, hysteresis);
		}
		imageStore(ddgiIrradiance, texel, result);
	}
}
