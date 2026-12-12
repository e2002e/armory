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
// voxel SDF (ddgi_relocate), offsets read and written here. 0: voxel rays,
// 1: relocate the probes still counting down only, 2: relocate all (reset,
// an object moved). The offsets' w is enabled (0/1) + 2 * the number of
// updates a probe still relocates: it starts when the probe enters the grid
uniform int ddgiRelocate;
// 1 for the first frames after a reset: all probes update every frame, the
// blend converges faster and the probes relocate at full step, so the light
// (and its bounces, each going through the probes once more) settles in a
// few seconds instead of glowing on objects for many after the start
uniform float ddgiSettle;
uniform layout(rgba16f) image2D ddgiOffsets;

shared vec4 rayData[ddgiRaysPerProbe];
shared vec3 rayDir[ddgiRaysPerProbe];
shared float probeChange;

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

	// Change of the whole probe: the average radiance of its rays against
	// the average of its irradiance texels so far. One texel is too noisy to
	// tell a light switched on from a few rays reaching a small emitter (an
	// emissive cone lit the floor every other update), the probe is not
	if (threadIndex == 0) {
		vec3 cur = vec3(0.0);
		float n = 0.0;
		for (int i = 0; i < ddgiRaysPerProbe; ++i) {
			if (rayData[i].a <= -2.0) continue;
			cur += rayData[i].rgb;
			n += 1.0;
		}
		cur /= max(n, 1.0);
		vec3 prev = vec3(0.0);
		for (int y = 0; y < DDGI_IRR_TILE; ++y)
			for (int x = 0; x < DDGI_IRR_TILE; ++x)
				prev += imageLoad(ddgiIrradiance, tile * DDGI_IRR_TILE + ivec2(x, y)).rgb;
		prev /= float(DDGI_IRR_TILE * DDGI_IRR_TILE);
		vec3 d = abs(cur - prev);
		vec3 l = max(cur, prev);
		probeChange = max(d.r, max(d.g, d.b)) / (max(l.r, max(l.g, l.b)) + 0.05);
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

	vec4 offsetData = imageLoad(ddgiOffsets, tile);
	// Probes entering the grid relocate for 30 updates; after a reset the
	// settle phase moves them all instead
	float countdown = ddgiReset != 0 ? 0.0 : fresh ? 30.0 : floor(offsetData.w * 0.5 + 0.25);
	float step = (fresh || ddgiSettle > 0.5) ? 1.0 : 0.25;
	float hysteresisBase = mix(ddgiHysteresis, min(ddgiHysteresis, 0.85), ddgiSettle);
	if (ddgiRelocate != 0 && threadIndex == 0 && (ddgiRelocate == 2 || countdown > 0.0)) {
		// The rays started from the current offset: move the probe out of the
		// geometry it is in (behind the closest backface), away from a front
		// face that is too close, or else back towards its grid position.
		// Probes seeing mostly backfaces are disabled until they get out.
		// With hysteresis: the ray directions are random every update, a
		// probe close to a surface crossed the thresholds now and then,
		// switched off and on or jumped back and forth, and the light around
		// it flickered by moments (at the base of an emissive cone)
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
		vec3 offset = offsetData.xyz;
		bool wasEnabled = mod(offsetData.w, 2.0) > 0.5;
		bool enabled = fresh ? backfaces <= 0.25 : (wasEnabled ? backfaces <= 0.35 : backfaces < 0.15);
		vec3 move = vec3(0.0);
		if (!enabled && closestBack < 1e26) {
			// Inside: out at once, the probe is disabled meanwhile
			move = closestBackDir * (closestBack + minFront * 0.5);
		}
		else if (closestFront < minFront) {
			// Away from the closest surface, if that does not head into
			// another one. A quarter per update: one ray passing closer than
			// the others made the probe jump
			if (dot(closestFrontDir, farthestFrontDir) <= 0.0)
				move = farthestFrontDir * min(minFront - closestFront, farthestFront * 0.5) * step;
			else
				move = -closestFrontDir * (minFront - closestFront) * step;
		}
		else if (closestFront > minFront * 2.0 && dot(offset, offset) > 1e-8) {
			// Back towards the grid position once clearly away from the
			// surfaces, gradually
			float back = min(closestFront - minFront * 2.0, length(offset)) * 0.25;
			move = -normalize(offset) * back;
		}
		vec3 next = offset + move;
		float len = length(next);
		if (len > maxOffset) next *= maxOffset / len;
		imageStore(ddgiOffsets, tile, vec4(next, (enabled ? 1.0 : 0.0) + 2.0 * max(countdown - 1.0, 0.0)));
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
			depth = mix(depth, prev, hysteresisBase);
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
			// Adapt faster to large changes of the whole probe (lights
			// switched on/off, moved objects), relative to its brightness:
			// an absolute threshold per texel is crossed by the ordinary
			// noise of one update in a bright scene and the light moved
			// around like firelight
			float fast = smoothstep(0.4, 0.8, probeChange);
			float hysteresis = hysteresisBase * mix(1.0, 0.5, fast);
			// Otherwise one update moves a texel by at most twice (half) its
			// value: a few rays reaching a lamp or a bright gap made spots
			// pulse. Real changes still go through, over several updates
			if (fast < 1.0) result.rgb = clamp(result.rgb, prev.rgb * 0.5, prev.rgb * 2.0 + 0.05);
			result = mix(result, prev, hysteresis);
		}
		imageStore(ddgiIrradiance, texel, result);
	}
}
