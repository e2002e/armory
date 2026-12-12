package armory.renderpath;

#if rp_ddgi

import iron.RenderPath;
import kha.arrays.Float32Array;
import kha.compute.Compute;
import kha.compute.ConstantLocation;
import kha.compute.Shader;
import kha.compute.TextureUnit;

/**
	Dynamic Diffuse Global Illumination (Majercik et al. 2019) on top of the
	voxel GI clipmaps: probe rays are sphere traced through the voxel SDF and
	radiance instead of hardware ray tracing. See Shaders/std/ddgi.glsl.

	Per frame, after the voxels are updated: relocate, trace, blend; then
	`resolve` writes the indirect diffuse of the visible surfaces into
	"voxels_diffuse", read by deferred_light like the voxel diffuse resolve.

	Cascades: Main.ddgiCascadeCount grids of the same probe count, each with
	twice the spacing of the previous one, all following the camera.
**/
class DDGI {
	static inline var IRR_TILE = 8; // DDGI_IRR_TILE
	static inline var DEPTH_TILE = 16; // DDGI_DEPTH_TILE

	/** First probe of each cascade grid, in integer probe coordinates of that cascade (xyz per cascade). **/
	public static var grid = new Float32Array(Main.ddgiCascadeCount * 3);
	static var gridPrev = new Float32Array(Main.ddgiCascadeCount * 3);
	static var gridFar: Float32Array = null;
	/** Throw away the probe history at the next update (first frame, voxels cleared). **/
	public static var reset = true;
	static var rotation = iron.math.Mat4.identity();
	static var m = iron.math.Mat4.identity();

	static var path: RenderPath;

	static var shRelocate: Shader = null;
	static var relocateSDF: TextureUnit;
	static var relocateOffsets: TextureUnit;
	static var relocateClipmaps: ConstantLocation;
	static var relocateGrid: ConstantLocation;

	static var shTrace: Shader = null;
	static var traceVoxels: TextureUnit;
	static var traceSDF: TextureUnit;
	static var traceOffsets: TextureUnit;
	static var traceRays: TextureUnit;
	static var traceClipmaps: ConstantLocation;
	static var traceGrid: ConstantLocation;
	static var traceRotation: ConstantLocation;
	static var traceStride: ConstantLocation;
	static var traceCascade: ConstantLocation;
	static var traceOffset: ConstantLocation;
	static var traceEnvStrength: ConstantLocation;
	#if arm_irradiance
	static var traceShirr: ConstantLocation;
	#end

	#if rp_ddgi_rt
	// Hardware ray queries (DDGIScene), used instead of shTrace when available
	static var shTraceRT: Shader = null;
	static var rtTriangles: TextureUnit;
	static var rtInstances: TextureUnit;
	static var rtLights: TextureUnit;
	static var rtIrradiance: TextureUnit;
	static var rtDepth: TextureUnit;
	static var rtOffsets: TextureUnit;
	static var rtRays: TextureUnit;
	static var rtGrid: ConstantLocation;
	static var rtRotation: ConstantLocation;
	static var rtStride: ConstantLocation;
	static var rtCascade: ConstantLocation;
	static var rtOffset: ConstantLocation;
	static var rtLightCount: ConstantLocation;
	static var rtEnvStrength: ConstantLocation;
	#if arm_irradiance
	static var rtShirr: ConstantLocation;
	#end

	// Reflections traced in place of the voxel specular cones
	static var shReflect: Shader = null;
	static var refTriangles: TextureUnit;
	static var refInstances: TextureUnit;
	static var refLights: TextureUnit;
	static var refIrradiance: TextureUnit;
	static var refDepth: TextureUnit;
	static var refOffsets: TextureUnit;
	static var refGbufferD: TextureUnit;
	static var refGbuffer0: TextureUnit;
	static var refOut: TextureUnit;
	static var refSSR: TextureUnit;
	static var refSSRFallback: TextureUnit;
	#if rp_ssrefr
	static var refGlassD: TextureUnit;
	#end
	static var refGrid: ConstantLocation;
	static var refInvVP: ConstantLocation;
	static var refEye: ConstantLocation;
	static var refVP: ConstantLocation;
	static var refScreenHits: ConstantLocation;
	static var refResolution: ConstantLocation;
	static var refFrame: ConstantLocation;
	static var refLightCount: ConstantLocation;
	static var refEnvStrength: ConstantLocation;
	#if arm_irradiance
	static var refShirr: ConstantLocation;
	#end
	#if arm_radiance
	static var refRadiance: TextureUnit;
	static var refNumMips: ConstantLocation;
	#end

	static var shReflTemporal: Shader = null;
	static var rtUnits: Map<String, TextureUnit> = new Map();
	static var rtConsts: Map<String, ConstantLocation> = new Map();
	static var prevVP = iron.math.Mat4.identity();
	static var reflHistory = 0;
	static var reflHistoryValid = false;

	#if (arm_voxelgi_refract && rp_ssrefr)
	static var shRefract: Shader = null;
	static var shRefractFilter: Shader = null;
	static var rffUnits: Map<String, TextureUnit> = new Map();
	static var rffConsts: Map<String, ConstantLocation> = new Map();
	static var rfrUnits: Map<String, TextureUnit> = new Map();
	static var rfrConsts: Map<String, ConstantLocation> = new Map();
	// Ping-pong history of the refraction filter, as the reflections
	static var refrHistory = 0;
	static var refrHistoryValid = false;
	static var refrPrevVP = iron.math.Mat4.identity();
	#end
	#end

	static var shBlend: Shader = null;
	static var blendRays: TextureUnit;
	static var blendIrradiance: TextureUnit;
	static var blendDepth: TextureUnit;
	static var blendGrid: ConstantLocation;
	static var blendGridPrev: ConstantLocation;
	static var blendReset: ConstantLocation;
	static var blendRotation: ConstantLocation;
	static var blendStride: ConstantLocation;
	static var blendCascade: ConstantLocation;
	static var blendOffset: ConstantLocation;
	static var blendRelocate: ConstantLocation;
	static var relocateFrames = 0;
	static var settleFrames = 0;
	static inline var SETTLE_FRAMES = 150;
	static var blendSettle: ConstantLocation;
	static var blendOffsets: TextureUnit;

	static var frame = 0;

	static var shResolve: Shader = null;
	static var resIrradiance: TextureUnit;
	static var resDepth: TextureUnit;
	static var resOffsets: TextureUnit;
	static var resGbufferD: TextureUnit;
	static var resGbuffer0: TextureUnit;
	static var resGbuffer1: TextureUnit;
	static var resGbuffer2: TextureUnit;
	static var resOut: TextureUnit;
	#if arm_brdf
	static var resBrdf: TextureUnit;
	#end
	#if arm_radiance
	static var resRadiance: TextureUnit;
	static var resNumMips: ConstantLocation;
	#end
	static var resGrid: ConstantLocation;
	static var resInvVP: ConstantLocation;
	static var resEye: ConstantLocation;
	static var resResolution: ConstantLocation;
	static var resEnvStrength: ConstantLocation;
	#if arm_irradiance
	static var resShirr: ConstantLocation;
	#end
	#if arm_envcol
	static var resBackgroundCol: ConstantLocation;
	#end

	/** Probes of one cascade. **/
	public static inline function probeCount(): Int {
		return Main.ddgiProbeCountX * Main.ddgiProbeCountY * Main.ddgiProbeCountZ;
	}

	public static inline function cascadeSpacing(c: Int): Float {
		return Main.ddgiSpacing * (1 << c);
	}

	public static function init(_path: RenderPath) {
		path = _path;
		var tilesX = Main.ddgiProbeCountX * Main.ddgiProbeCountY;
		var tilesY = Main.ddgiProbeCountZ * Main.ddgiCascadeCount; // cascades stacked vertically
		createImage("ddgi_irradiance", tilesX * IRR_TILE, tilesY * IRR_TILE);
		createImage("ddgi_depth", tilesX * DEPTH_TILE, tilesY * DEPTH_TILE);
		// One row per probe of a cascade, the cascades side by side
		createImage("ddgi_rays", Main.ddgiRaysPerProbe * Main.ddgiCascadeCount, probeCount());
		createImage("ddgi_offsets", tilesX, tilesY);

		#if rp_ddgi_rt
		// Hardware ray reflections: raw result and the ping-pong history of
		// their temporal accumulation, at render resolution like voxels_specular
		for (name in ["ddgi_refl_raw", "ddgi_refl_hist0", "ddgi_refl_hist1"
				#if (arm_voxelgi_refract && rp_ssrefr) , "ddgi_refr_raw", "ddgi_refr_ss", "ddgi_refr_hist0", "ddgi_refr_hist1" #end]) {
			var t = new iron.RenderPath.RenderTargetRaw();
			t.name = name;
			t.width = 0;
			t.height = 0;
			t.displayp = Inc.getDisplayp();
			t.format = "RGBA64";
			t.scale = Inc.getSuperSampling();
			path.createRenderTarget(t);
		}
		#end
	}

	static function gridCoord(x: Float, count: Int): Float {
		var cell = Math.floor(x + 0.5);
		return cell - Std.int(count / 2) + (x - cell) * 0.9;
	}

	static function createImage(name: String, width: Int, height: Int) {
		var t = new iron.RenderPath.RenderTargetRaw();
		t.name = name;
		t.width = width;
		t.height = height;
		t.format = "RGBA64";
		t.mipmaps = false;
		t.is_image = true;
		path.createRenderTarget(t);
	}

	static function getShaders() {
		if (shRelocate != null) return;

		shRelocate = path.getComputeShader("ddgi_relocate");
		relocateSDF = shRelocate.getTextureUnit("voxelsSDF");
		relocateOffsets = shRelocate.getTextureUnit("ddgiOffsets");
		relocateClipmaps = shRelocate.getConstantLocation("clipmaps");
		relocateGrid = shRelocate.getConstantLocation("ddgiGrid");

		shTrace = path.getComputeShader("ddgi_trace");
		traceVoxels = shTrace.getTextureUnit("voxels");
		traceSDF = shTrace.getTextureUnit("voxelsSDF");
		traceOffsets = shTrace.getTextureUnit("ddgiOffsets");
		traceRays = shTrace.getTextureUnit("ddgiRays");
		traceClipmaps = shTrace.getConstantLocation("clipmaps");
		traceGrid = shTrace.getConstantLocation("ddgiGrid");
		traceCascade = shTrace.getConstantLocation("ddgiCascade");
		traceRotation = shTrace.getConstantLocation("ddgiRayRotation");
		traceStride = shTrace.getConstantLocation("ddgiUpdateStride");
		traceOffset = shTrace.getConstantLocation("ddgiUpdateOffset");
		traceEnvStrength = shTrace.getConstantLocation("envmapStrength");
		#if arm_irradiance
		traceShirr = shTrace.getConstantLocation("shirr");
		#end

		#if rp_ddgi_rt
		DDGIScene.init();
		if (DDGIScene.supported) {
			shTraceRT = path.getComputeShader("ddgi_trace_rt");
			rtTriangles = shTraceRT.getTextureUnit("ddgiTriangles");
			rtInstances = shTraceRT.getTextureUnit("ddgiInstances");
			rtLights = shTraceRT.getTextureUnit("ddgiLights");
			rtIrradiance = shTraceRT.getTextureUnit("ddgiIrradiance");
			rtDepth = shTraceRT.getTextureUnit("ddgiDepth");
			rtOffsets = shTraceRT.getTextureUnit("ddgiOffsets");
			rtRays = shTraceRT.getTextureUnit("ddgiRays");
			rtGrid = shTraceRT.getConstantLocation("ddgiGrid");
			rtRotation = shTraceRT.getConstantLocation("ddgiRayRotation");
			rtStride = shTraceRT.getConstantLocation("ddgiUpdateStride");
			rtCascade = shTraceRT.getConstantLocation("ddgiCascade");
			rtOffset = shTraceRT.getConstantLocation("ddgiUpdateOffset");
			rtLightCount = shTraceRT.getConstantLocation("ddgiLightCount");
			rtEnvStrength = shTraceRT.getConstantLocation("envmapStrength");
			#if arm_irradiance
			rtShirr = shTraceRT.getConstantLocation("shirr");
			#end

			shReflect = path.getComputeShader("ddgi_reflect_rt");
			refTriangles = shReflect.getTextureUnit("ddgiTriangles");
			refInstances = shReflect.getTextureUnit("ddgiInstances");
			refLights = shReflect.getTextureUnit("ddgiLights");
			refIrradiance = shReflect.getTextureUnit("ddgiIrradiance");
			refDepth = shReflect.getTextureUnit("ddgiDepth");
			refOffsets = shReflect.getTextureUnit("ddgiOffsets");
			refGbufferD = shReflect.getTextureUnit("gbufferD");
			refGbuffer0 = shReflect.getTextureUnit("gbuffer0");
			refOut = shReflect.getTextureUnit("voxels_specular");
			refSSR = shReflect.getTextureUnit("ssrPrev");
			refSSRFallback = shReflect.getTextureUnit("ssrFallback");
			#if (rp_ssr_voxel_fallback && rp_ssrefr)
			refGlassD = shReflect.getTextureUnit("gbufferD2");
			#end
			refScreenHits = shReflect.getConstantLocation("ddgiScreenHits");
			refVP = shReflect.getConstantLocation("VP");
			refGrid = shReflect.getConstantLocation("ddgiGrid");
			refInvVP = shReflect.getConstantLocation("InvVP");
			refEye = shReflect.getConstantLocation("eye");
			refResolution = shReflect.getConstantLocation("postprocess_resolution");
			refFrame = shReflect.getConstantLocation("ddgiFrame");
			refLightCount = shReflect.getConstantLocation("ddgiLightCount");
			refEnvStrength = shReflect.getConstantLocation("envmapStrength");
			#if arm_irradiance
			refShirr = shReflect.getConstantLocation("shirr");
			#end
			#if arm_radiance
			refRadiance = shReflect.getTextureUnit("senvmapRadiance");
			refNumMips = shReflect.getConstantLocation("envmapNumMipmaps");
			#end

			shReflTemporal = path.getComputeShader("ddgi_reflect_temporal");
			for (u in ["raw", "hist", "gbufferD", "gbuffer0", "voxels_specular", "histOut"]) rtUnits.set(u, shReflTemporal.getTextureUnit(u));
			for (c in ["InvVP", "prevVP", "postprocess_resolution", "ddgiHistoryValid"]) rtConsts.set(c, shReflTemporal.getConstantLocation(c));

			#if (arm_voxelgi_refract && rp_ssrefr)
			shRefract = path.getComputeShader("ddgi_refract_rt");
			for (u in ["ddgiTriangles", "ddgiInstances", "ddgiLights", "ddgiIrradiance", "ddgiDepth", "ddgiOffsets",
					"gbufferD", "gbuffer0", "gbuffer_refraction", "gbufferD1", "background", "refrSS", "rawOut", "ssOut",
					"senvmapRadiance"]) {
				rfrUnits.set(u, shRefract.getTextureUnit(u));
			}
			shRefractFilter = path.getComputeShader("ddgi_refract_filter");
			for (u in ["raw", "ss", "gbufferD", "gbuffer0", "gbuffer_refraction", "tex1", "tex", "senvmapBrdf", "hist", "histOut"]) {
				rffUnits.set(u, shRefractFilter.getTextureUnit(u));
			}
			for (c in ["InvVP", "prevVP", "ddgiHistoryValid", "eye", "postprocess_resolution"]) rffConsts.set(c, shRefractFilter.getConstantLocation(c));
			for (c in ["ddgiGrid", "InvVP", "VP", "eye", "postprocess_resolution", "ddgiFrame", "ddgiLightCount",
					"envmapStrength", "shirr", "envmapNumMipmaps"]) {
				rfrConsts.set(c, shRefract.getConstantLocation(c));
			}
			#end
		}
		#end

		shBlend = path.getComputeShader("ddgi_blend");
		blendRays = shBlend.getTextureUnit("ddgiRays");
		blendIrradiance = shBlend.getTextureUnit("ddgiIrradiance");
		blendDepth = shBlend.getTextureUnit("ddgiDepth");
		blendGrid = shBlend.getConstantLocation("ddgiGrid");
		blendGridPrev = shBlend.getConstantLocation("ddgiGridPrev");
		blendCascade = shBlend.getConstantLocation("ddgiCascade");
		blendReset = shBlend.getConstantLocation("ddgiReset");
		blendRotation = shBlend.getConstantLocation("ddgiRayRotation");
		blendStride = shBlend.getConstantLocation("ddgiUpdateStride");
		blendOffset = shBlend.getConstantLocation("ddgiUpdateOffset");
		blendRelocate = shBlend.getConstantLocation("ddgiRelocate");
		blendSettle = shBlend.getConstantLocation("ddgiSettle");
		blendOffsets = shBlend.getTextureUnit("ddgiOffsets");

		shResolve = path.getComputeShader("ddgi_resolve");
		resIrradiance = shResolve.getTextureUnit("ddgiIrradiance");
		resDepth = shResolve.getTextureUnit("ddgiDepth");
		resOffsets = shResolve.getTextureUnit("ddgiOffsets");
		resGbufferD = shResolve.getTextureUnit("gbufferD");
		resGbuffer0 = shResolve.getTextureUnit("gbuffer0");
		resGbuffer1 = shResolve.getTextureUnit("gbuffer1");
		resGbuffer2 = shResolve.getTextureUnit("gbuffer2");
		resOut = shResolve.getTextureUnit("voxels_diffuse");
		#if arm_brdf
		resBrdf = shResolve.getTextureUnit("senvmapBrdf");
		#end
		#if arm_radiance
		resRadiance = shResolve.getTextureUnit("senvmapRadiance");
		resNumMips = shResolve.getConstantLocation("envmapNumMipmaps");
		#end
		resGrid = shResolve.getConstantLocation("ddgiGrid");
		resInvVP = shResolve.getConstantLocation("InvVP");
		resEye = shResolve.getConstantLocation("eye");
		resResolution = shResolve.getConstantLocation("postprocess_resolution");
		resEnvStrength = shResolve.getConstantLocation("envmapStrength");
		#if arm_irradiance
		resShirr = shResolve.getConstantLocation("shirr");
		#end
		#if arm_envcol
		resBackgroundCol = shResolve.getConstantLocation("backgroundCol");
		#end
	}

	/** Probe atlases must be filtered: their 1 texel borders make bilinear filtering wrap like the octahedral map. **/
	public static function setAtlasSampler(unit: TextureUnit) {
		Compute.setTextureParameters(unit, kha.graphics4.TextureAddressing.Clamp, kha.graphics4.TextureAddressing.Clamp,
			kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.MipMapFilter.NoMipFilter);
	}

	static function clipmapsArray(): Float32Array {
		var clipmaps = iron.RenderPath.clipmaps;
		var fa = new Float32Array(Main.voxelgiClipmapCount * 10);
		for (i in 0...Main.voxelgiClipmapCount) {
			fa[i * 10] = clipmaps[i].voxelSize;
			fa[i * 10 + 1] = clipmaps[i].extents.x;
			fa[i * 10 + 2] = clipmaps[i].extents.y;
			fa[i * 10 + 3] = clipmaps[i].extents.z;
			fa[i * 10 + 4] = clipmaps[i].center.x;
			fa[i * 10 + 5] = clipmaps[i].center.y;
			fa[i * 10 + 6] = clipmaps[i].center.z;
			fa[i * 10 + 7] = clipmaps[i].offset_prev.x;
			fa[i * 10 + 8] = clipmaps[i].offset_prev.y;
			fa[i * 10 + 9] = clipmaps[i].offset_prev.z;
		}
		return fa;
	}

	/**
		Grid minimum given to voxel_temporal, which bounces the previous frame's
		probe irradiance: far away while the probes hold no data yet, so that
		the voxels fall back to the environment.
	**/
	public static function voxelGrid(): Float32Array {
		if (!reset) return grid;
		if (gridFar == null) {
			gridFar = new Float32Array(Main.ddgiCascadeCount * 3);
			for (i in 0...gridFar.length) gridFar[i] = 1e6;
		}
		return gridFar;
	}

	/**
		Whether the probes are traced with hardware rays: then nothing reads
		the voxels, and the render path skips voxelizing the scene. Also the
		reflections are traced (reflect) instead of cone traced.
	**/
	public static function hardwareRays(): Bool {
		#if rp_ddgi_rt
		getShaders();
		return DDGIScene.supported;
		#else
		return false;
		#end
	}

	/** Probe update: run after the voxels and their SDF are updated (with voxel rays). **/
	public static function update() {
		getShaders();
		var rts = path.renderTargets;
		var camera = iron.Scene.active.camera;

		// Each cascade grid is centered on the camera, snapped to its probe
		// spacing. Probes are stored at their grid coordinate
		// modulo the probe count, so scrolling only resets the probes that
		// enter the grid.
		for (i in 0...grid.length) gridPrev[i] = grid[i];
		for (c in 0...Main.ddgiCascadeCount) {
			var s = cascadeSpacing(c);
			// floor(x / s + 0.5) - n / 2: the camera is inside the central probe
			// cell. Plus the offset of the camera in that cell (-0.5..0.5)
			// times 0.9: the shaders round it away for the grid and use it to
			// fade the cascades around the camera itself, see ddgiCameraCell
			grid[c * 3] = gridCoord(camera.transform.worldx() / s, Main.ddgiProbeCountX);
			grid[c * 3 + 1] = gridCoord(camera.transform.worldy() / s, Main.ddgiProbeCountY);
			grid[c * 3 + 2] = gridCoord(camera.transform.worldz() / s, Main.ddgiProbeCountZ);
		}

		// Uniformly random rotation of the ray directions (Shoemake)
		var u1 = Math.random(), u2 = Math.random() * Math.PI * 2.0, u3 = Math.random() * Math.PI * 2.0;
		var a = Math.sqrt(1.0 - u1), b = Math.sqrt(u1);
		rotation.fromQuat(new iron.math.Quat(a * Math.sin(u2), a * Math.cos(u2), b * Math.sin(u3), b * Math.cos(u3)));

		var world = iron.Scene.active.world;
		var rt = false;
		#if rp_ddgi_rt
		rt = DDGIScene.supported;
		if (rt) DDGIScene.update();
		#end
		var clipmaps = rt ? null : clipmapsArray();

		if (rt) {
			// Relocated from the ray hits in ddgi_blend, the offsets persist
			if (reset) path.clearImage("ddgi_offsets", 0x00000000);
		}
		else {
		// Relocation, all cascades at once (z runs over the probe rows of every cascade)
		Compute.setShader(shRelocate);
		Compute.setSampledTexture(relocateSDF, rts.get("voxelsSDF").image);
		Compute.setTexture(relocateOffsets, rts.get("ddgi_offsets").image, kha.compute.Access.Write);
		Compute.setFloats(relocateClipmaps, clipmaps);
		Compute.setFloats(relocateGrid, grid);
		Compute.compute(Std.int((Main.ddgiProbeCountX + 3) / 4), Std.int((Main.ddgiProbeCountY + 3) / 4), Std.int((Main.ddgiProbeCountZ * Main.ddgiCascadeCount + 3) / 4));
		}

		// Amortization: each frame only every stride-th probe of a cascade is
		// traced and blended. A cascade is updated entirely when its grid
		// scrolled, so that the probes entering it never show the data of the
		// slot's previous probe.
		frame++;
		#if rp_ddgi_rt
		// Probe relocation (hardware rays) runs a while after a change only:
		// on the random rays of every update the probes near surfaces never
		// settled, and each move changed the light around them by moments.
		// All probes after a reset or when an object moved; when the grid
		// scrolls, only the probes entering it (their own countdown, see
		// ddgi_blend): restarting all of them made the light glow on the
		// objects near the camera every time it moved
		// Settle: all probes every frame, faster blend, so the bounces build
		// up in a few seconds (each one goes through the probes once more)
		if (reset) settleFrames = SETTLE_FRAMES;
		if (reset) relocateFrames = Std.int(SETTLE_FRAMES * 0.4); // full step, see ddgi_blend
		else if (rt && DDGIScene.moved) relocateFrames = 120;
		var relocate = rt ? (relocateFrames > 0 ? 2 : 1) : 0;
		if (relocateFrames > 0) relocateFrames--;
		var settle = settleFrames > 0;
		var settleAmount = settle ? 1.0 : 0.0;
		if (settleFrames > 0) settleFrames--;
		#else
		var relocate = rt ? 1 : 0;
		var settle = false;
		var settleAmount = 0.0;
		#end
		for (c in 0...Main.ddgiCascadeCount) {
			var scrolled = Math.round(grid[c * 3]) != Math.round(gridPrev[c * 3]) || Math.round(grid[c * 3 + 1]) != Math.round(gridPrev[c * 3 + 1]) ||
				Math.round(grid[c * 3 + 2]) != Math.round(gridPrev[c * 3 + 2]);
			var stride = (reset || scrolled || settle) ? 1 : Main.ddgiUpdateStride;
			var offset = stride == 1 ? 0 : frame % stride;
			var updated = Std.int((probeCount() + stride - 1) / stride);

			// Rays
			#if rp_ddgi_rt
			if (rt) {
				Compute.setShader(shTraceRT);
				Compute.setSampledTexture(rtTriangles, DDGIScene.triangles);
				Compute.setSampledTexture(rtInstances, DDGIScene.instances);
				Compute.setSampledTexture(rtLights, DDGIScene.lights);
				Compute.setSampledTexture(rtIrradiance, rts.get("ddgi_irradiance").image);
				Compute.setSampledTexture(rtDepth, rts.get("ddgi_depth").image);
				Compute.setSampledTexture(rtOffsets, rts.get("ddgi_offsets").image);
				setAtlasSampler(rtIrradiance);
				setAtlasSampler(rtDepth);
				Compute.setTexture(rtRays, rts.get("ddgi_rays").image, kha.compute.Access.Write);
				Compute.setFloats(rtGrid, grid);
				Compute.setMatrix(rtRotation, rotation.self);
				Compute.setInt(rtCascade, c);
				Compute.setInt(rtStride, stride);
				Compute.setInt(rtOffset, offset);
				Compute.setInt(rtLightCount, DDGIScene.lightCount);
				Compute.setFloat(rtEnvStrength, world == null ? 0.0 : world.probe.raw.strength);
				#if arm_irradiance
				Compute.setFloats(rtShirr, world == null ? iron.data.WorldData.getEmptyIrradiance() : world.probe.irradiance);
				#end
				Compute.compute(Std.int((Main.ddgiRaysPerProbe + 31) / 32), updated, 1);
			}
			else
			#end
			{
			Compute.setShader(shTrace);
			Compute.setSampledTexture(traceVoxels, rts.get("voxelsOut").image);
			Compute.setSampledTexture(traceSDF, rts.get("voxelsSDF").image);
			Compute.setSampledTexture(traceOffsets, rts.get("ddgi_offsets").image);
			Compute.setTexture(traceRays, rts.get("ddgi_rays").image, kha.compute.Access.Write);
			Compute.setFloats(traceClipmaps, clipmaps);
			Compute.setFloats(traceGrid, grid);
			Compute.setMatrix(traceRotation, rotation.self);
			Compute.setInt(traceCascade, c);
			Compute.setInt(traceStride, stride);
			Compute.setInt(traceOffset, offset);
			Compute.setFloat(traceEnvStrength, world == null ? 0.0 : world.probe.raw.strength);
			#if arm_irradiance
			Compute.setFloats(traceShirr, world == null ? iron.data.WorldData.getEmptyIrradiance() : world.probe.irradiance);
			#end
			Compute.compute(Std.int((Main.ddgiRaysPerProbe + 31) / 32), updated, 1);
			}

			// Irradiance and distance maps
			Compute.setShader(shBlend);
			Compute.setTexture(blendRays, rts.get("ddgi_rays").image, kha.compute.Access.Read);
			Compute.setTexture(blendIrradiance, rts.get("ddgi_irradiance").image, kha.compute.Access.ReadWrite);
			Compute.setTexture(blendDepth, rts.get("ddgi_depth").image, kha.compute.Access.ReadWrite);
			Compute.setFloats(blendGrid, grid);
			Compute.setFloats(blendGridPrev, gridPrev);
			Compute.setInt(blendReset, reset ? 1 : 0);
			Compute.setMatrix(blendRotation, rotation.self);
			Compute.setInt(blendCascade, c);
			Compute.setInt(blendStride, stride);
			Compute.setInt(blendOffset, offset);
			Compute.setInt(blendRelocate, relocate);
			Compute.setFloat(blendSettle, settleAmount);
			Compute.setTexture(blendOffsets, rts.get("ddgi_offsets").image, kha.compute.Access.ReadWrite);
			Compute.compute(updated, 1, 1);
		}

		reset = false;
	}

	/** Indirect diffuse of the visible surfaces, into "voxels_diffuse". **/
	public static function resolve() {
		var rts = path.renderTargets;
		var camera = iron.Scene.active.camera;
		var world = iron.Scene.active.world;

		Compute.setShader(shResolve);
		Compute.setSampledTexture(resIrradiance, rts.get("ddgi_irradiance").image);
		Compute.setSampledTexture(resDepth, rts.get("ddgi_depth").image);
		setAtlasSampler(resIrradiance);
		setAtlasSampler(resDepth);
		Compute.setSampledTexture(resOffsets, rts.get("ddgi_offsets").image);
		Compute.setSampledTexture(resGbufferD, rts.get("ddgi_d").image);
		Compute.setSampledTexture(resGbuffer0, rts.get("gbuffer0").image);
		Compute.setSampledTexture(resGbuffer1, rts.get("gbuffer1").image);
		#if rp_gbuffer2
		Compute.setSampledTexture(resGbuffer2, rts.get("gbuffer2").image);
		#end
		Compute.setTexture(resOut, rts.get("voxels_diffuse").image, kha.compute.Access.Write);
		#if arm_brdf
		Compute.setSampledTexture(resBrdf, iron.Scene.active.embedded.get("brdf.png"));
		#end
		#if arm_radiance
		Compute.setSampledTexture(resRadiance, world.probe.radiance);
		Compute.setFloat(resNumMips, world != null ? world.probe.raw.radiance_mipmaps + 1 - 2 : 1);
		#end

		Compute.setFloats(resGrid, grid);

		m.setFrom(camera.V);
		m.multmat(camera.P);
		m.getInverse(m);
		Compute.setMatrix(resInvVP, m.self);
		Compute.setFloat3(resEye, camera.transform.worldx(), camera.transform.worldy(), camera.transform.worldz());

		var target = rts.get("voxels_diffuse").image;
		Compute.setFloat2(resResolution, target.width, target.height);

		Compute.setFloat(resEnvStrength, world == null ? 0.0 : world.probe.raw.strength);
		#if arm_irradiance
		Compute.setFloats(resShirr, world == null ? iron.data.WorldData.getEmptyIrradiance() : world.probe.irradiance);
		#end
		#if arm_envcol
		var x = 0.0, y = 0.0, z = 0.0;
		if (camera.data.raw.clear_color != null) {
			x = camera.data.raw.clear_color[0];
			y = camera.data.raw.clear_color[1];
			z = camera.data.raw.clear_color[2];
		}
		Compute.setFloat3(resBackgroundCol, x, y, z);
		#end

		Compute.compute(Std.int((target.width + 7) / 8), Std.int((target.height + 7) / 8), 1);
	}

	#if rp_ddgi_rt
	/** Specular radiance of the visible surfaces, into "voxels_specular" (in place of Inc.resolveSpecular). **/
	public static function reflect() {
		var rts = path.renderTargets;
		var camera = iron.Scene.active.camera;
		var world = iron.Scene.active.world;

		Compute.setShader(shReflect);
		Compute.setSampledTexture(refTriangles, DDGIScene.triangles);
		Compute.setSampledTexture(refInstances, DDGIScene.instances);
		Compute.setSampledTexture(refLights, DDGIScene.lights);
		Compute.setSampledTexture(refIrradiance, rts.get("ddgi_irradiance").image);
		Compute.setSampledTexture(refDepth, rts.get("ddgi_depth").image);
		setAtlasSampler(refIrradiance);
		setAtlasSampler(refDepth);
		Compute.setSampledTexture(refOffsets, rts.get("ddgi_offsets").image);
		Compute.setSampledTexture(refGbufferD, rts.get("ddgi_d").image);
		Compute.setSampledTexture(refGbuffer0, rts.get("gbuffer0").image);
		#if rp_ssr_voxel_fallback
		Compute.setSampledTexture(refSSR, rts.get("ssr_prev").image);
		Compute.setSampledTexture(refSSRFallback, rts.get("ssr_fallback").image);
		Compute.setInt(refScreenHits, armory.data.Config.raw.rp_ssr != false ? 1 : 0);
		#if rp_ssrefr
		Compute.setSampledTexture(refGlassD, rts.get("gbufferD2").image);
		#end
		#end
		Compute.setTexture(refOut, rts.get("ddgi_refl_raw").image, kha.compute.Access.Write);

		Compute.setFloats(refGrid, grid);
		m.setFrom(camera.V);
		m.multmat(camera.P);
		Compute.setMatrix(refVP, m.self);
		m.getInverse(m);
		Compute.setMatrix(refInvVP, m.self);
		Compute.setFloat3(refEye, camera.transform.worldx(), camera.transform.worldy(), camera.transform.worldz());
		var target = rts.get("voxels_specular").image;
		Compute.setFloat2(refResolution, target.width, target.height);
		Compute.setInt(refFrame, frame);
		Compute.setInt(refLightCount, DDGIScene.lightCount);
		Compute.setFloat(refEnvStrength, world == null ? 0.0 : world.probe.raw.strength);
		#if arm_irradiance
		Compute.setFloats(refShirr, world == null ? iron.data.WorldData.getEmptyIrradiance() : world.probe.irradiance);
		#end
		#if arm_radiance
		if (world != null) {
			Compute.setSampledTexture(refRadiance, world.probe.radiance);
			Compute.setTextureParameters(refRadiance, kha.graphics4.TextureAddressing.Repeat, kha.graphics4.TextureAddressing.Clamp,
				kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.MipMapFilter.LinearMipFilter);
			Compute.setInt(refNumMips, world.probe.raw.radiance_mipmaps + 1 - 2);
		}
		#end

		Compute.compute(Std.int((target.width + 7) / 8), Std.int((target.height + 7) / 8), 1);

		// Temporal accumulation into voxels_specular
		var histIn = rts.get(reflHistory == 0 ? "ddgi_refl_hist0" : "ddgi_refl_hist1").image;
		var histOut = rts.get(reflHistory == 0 ? "ddgi_refl_hist1" : "ddgi_refl_hist0").image;
		reflHistory = 1 - reflHistory;
		Compute.setShader(shReflTemporal);
		Compute.setSampledTexture(rtUnits.get("raw"), rts.get("ddgi_refl_raw").image);
		Compute.setSampledTexture(rtUnits.get("hist"), histIn);
		Compute.setTextureParameters(rtUnits.get("hist"), kha.graphics4.TextureAddressing.Clamp, kha.graphics4.TextureAddressing.Clamp,
			kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.MipMapFilter.NoMipFilter);
		Compute.setSampledTexture(rtUnits.get("gbufferD"), rts.get("ddgi_d").image);
		Compute.setSampledTexture(rtUnits.get("gbuffer0"), rts.get("gbuffer0").image);
		Compute.setTexture(rtUnits.get("voxels_specular"), target, kha.compute.Access.Write);
		Compute.setTexture(rtUnits.get("histOut"), histOut, kha.compute.Access.Write);
		m.setFrom(camera.V);
		m.multmat(camera.P);
		var vp = m.clone();
		m.getInverse(m);
		Compute.setMatrix(rtConsts.get("InvVP"), m.self);
		Compute.setMatrix(rtConsts.get("prevVP"), prevVP.self);
		Compute.setFloat2(rtConsts.get("postprocess_resolution"), target.width, target.height);
		Compute.setInt(rtConsts.get("ddgiHistoryValid"), reflHistoryValid && !reset ? 1 : 0);
		Compute.compute(Std.int((target.width + 7) / 8), Std.int((target.height + 7) / 8), 1);
		prevVP.setFrom(vp);
		reflHistoryValid = true;
	}
	#end

	#if (rp_ddgi_rt && arm_voxelgi_refract && rp_ssrefr)
	/**
		Refraction of the layer of refractive surfaces just drawn: traced
		(ddgi_refract_rt), denoised and composited over "tex"
		(ddgi_refract_filter), in place of ssrefr_resolve.
		Needs "refr_d" (the depth with the layer), "refr" and "gbufferD1" (the
		background without it).
	**/
	public static function refract() {
		var rts = path.renderTargets;
		var camera = iron.Scene.active.camera;
		var world = iron.Scene.active.world;

		Compute.setShader(shRefract);
		Compute.setSampledTexture(rfrUnits.get("ddgiTriangles"), DDGIScene.triangles);
		Compute.setSampledTexture(rfrUnits.get("ddgiInstances"), DDGIScene.instances);
		Compute.setSampledTexture(rfrUnits.get("ddgiLights"), DDGIScene.lights);
		Compute.setSampledTexture(rfrUnits.get("ddgiIrradiance"), rts.get("ddgi_irradiance").image);
		Compute.setSampledTexture(rfrUnits.get("ddgiDepth"), rts.get("ddgi_depth").image);
		setAtlasSampler(rfrUnits.get("ddgiIrradiance"));
		setAtlasSampler(rfrUnits.get("ddgiDepth"));
		Compute.setSampledTexture(rfrUnits.get("ddgiOffsets"), rts.get("ddgi_offsets").image);
		Compute.setSampledTexture(rfrUnits.get("gbufferD"), rts.get("refr_d").image);
		Compute.setSampledTexture(rfrUnits.get("gbuffer0"), rts.get("gbuffer0").image);
		Compute.setSampledTexture(rfrUnits.get("gbuffer_refraction"), rts.get("gbuffer_refraction").image);
		Compute.setSampledTexture(rfrUnits.get("gbufferD1"), rts.get("gbufferD1").image);
		Compute.setSampledTexture(rfrUnits.get("background"), rts.get("refr").image);
		Compute.setSampledTexture(rfrUnits.get("refrSS"), rts.get("refr_ss").image);
		Compute.setTexture(rfrUnits.get("rawOut"), rts.get("ddgi_refr_raw").image, kha.compute.Access.Write);
		Compute.setTexture(rfrUnits.get("ssOut"), rts.get("ddgi_refr_ss").image, kha.compute.Access.Write);

		Compute.setFloats(rfrConsts.get("ddgiGrid"), grid);
		m.setFrom(camera.V);
		m.multmat(camera.P);
		Compute.setMatrix(rfrConsts.get("VP"), m.self);
		m.getInverse(m);
		Compute.setMatrix(rfrConsts.get("InvVP"), m.self);
		Compute.setFloat3(rfrConsts.get("eye"), camera.transform.worldx(), camera.transform.worldy(), camera.transform.worldz());
		var target = rts.get("tex").image;
		Compute.setFloat2(rfrConsts.get("postprocess_resolution"), target.width, target.height);
		Compute.setInt(rfrConsts.get("ddgiFrame"), frame);
		Compute.setInt(rfrConsts.get("ddgiLightCount"), DDGIScene.lightCount);
		Compute.setFloat(rfrConsts.get("envmapStrength"), world == null ? 0.0 : world.probe.raw.strength);
		#if arm_irradiance
		Compute.setFloats(rfrConsts.get("shirr"), world == null ? iron.data.WorldData.getEmptyIrradiance() : world.probe.irradiance);
		#end
		#if arm_radiance
		if (world != null) {
			var unit = rfrUnits.get("senvmapRadiance");
			Compute.setSampledTexture(unit, world.probe.radiance);
			Compute.setTextureParameters(unit, kha.graphics4.TextureAddressing.Repeat, kha.graphics4.TextureAddressing.Clamp,
				kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.MipMapFilter.LinearMipFilter);
			Compute.setInt(rfrConsts.get("envmapNumMipmaps"), world.probe.raw.radiance_mipmaps + 1 - 2);
		}
		#end

		Compute.compute(Std.int((target.width + 7) / 8), Std.int((target.height + 7) / 8), 1);

		// Denoise and composite over tex
		Compute.setShader(shRefractFilter);
		Compute.setSampledTexture(rffUnits.get("raw"), rts.get("ddgi_refr_raw").image);
		Compute.setSampledTexture(rffUnits.get("ss"), rts.get("ddgi_refr_ss").image);
		Compute.setSampledTexture(rffUnits.get("gbufferD"), rts.get("refr_d").image);
		Compute.setSampledTexture(rffUnits.get("gbuffer0"), rts.get("gbuffer0").image);
		Compute.setSampledTexture(rffUnits.get("gbuffer_refraction"), rts.get("gbuffer_refraction").image);
		Compute.setSampledTexture(rffUnits.get("tex1"), rts.get("gbuffer1").image);
		Compute.setTexture(rffUnits.get("tex"), target, kha.compute.Access.Write);
		var histIn = rts.get(refrHistory == 0 ? "ddgi_refr_hist0" : "ddgi_refr_hist1").image;
		var histOut = rts.get(refrHistory == 0 ? "ddgi_refr_hist1" : "ddgi_refr_hist0").image;
		refrHistory = 1 - refrHistory;
		Compute.setSampledTexture(rffUnits.get("hist"), histIn);
		Compute.setTextureParameters(rffUnits.get("hist"), kha.graphics4.TextureAddressing.Clamp, kha.graphics4.TextureAddressing.Clamp,
			kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.TextureFilter.LinearFilter, kha.graphics4.MipMapFilter.NoMipFilter);
		Compute.setTexture(rffUnits.get("histOut"), histOut, kha.compute.Access.Write);
		#if arm_brdf
		Compute.setSampledTexture(rffUnits.get("senvmapBrdf"), iron.Scene.active.embedded.get("brdf.png"));
		#end
		Compute.setMatrix(rffConsts.get("InvVP"), m.self);
		Compute.setMatrix(rffConsts.get("prevVP"), refrPrevVP.self);
		Compute.setInt(rffConsts.get("ddgiHistoryValid"), refrHistoryValid && !reset ? 1 : 0);
		Compute.setFloat3(rffConsts.get("eye"), camera.transform.worldx(), camera.transform.worldy(), camera.transform.worldz());
		Compute.setFloat2(rffConsts.get("postprocess_resolution"), target.width, target.height);
		Compute.compute(Std.int((target.width + 7) / 8), Std.int((target.height + 7) / 8), 1);
		m.setFrom(camera.V);
		m.multmat(camera.P);
		refrPrevVP.setFrom(m);
		refrHistoryValid = true;
	}
	#end

	#if rp_ddgi_debug
	/** Draws the probes into the bound target ("tex"), needs the depth buffer unbound. **/
	public static function drawDebug() {
		path.bindTarget("_main", "gbufferD");
		path.bindTarget("ddgi_irradiance", "ddgiIrradiance");
		path.bindTarget("ddgi_offsets", "ddgiOffsets");
		path.drawShader("shader_datas/ddgi_debug/ddgi_debug");
	}
	#end
}

#end
