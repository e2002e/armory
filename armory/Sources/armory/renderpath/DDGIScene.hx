package armory.renderpath;

#if rp_ddgi_rt

import iron.Scene;
import iron.data.MaterialData;
import iron.data.MeshData;
import iron.object.LightObject;
import iron.object.MeshObject;
import kha.arrays.Float32Array;
import kha.arrays.Int32Array;
import kha.arrays.Uint32Array;

/**
	The scene as seen by the DDGI probe rays when they are traced with hardware
	ray queries (Krom.raytrace*, Vulkan): one acceleration structure per mesh,
	instanced by every visible mesh object, plus the data the trace shader
	needs to shade a hit:

	- "triangles": 3 texels per triangle (the vertex normals in object space,
	  texel 0 w = material slot), triangles of a mesh after each other
	- "instances": 1 texel per instance (first triangle, first material), then
	  the materials, 2 texels each (albedo, emission)
	- "lights": 4 texels per light (position + type, color * strength + spot
	  size, direction + spot blend, unused)

	All of them are RGBA32F textures read with texelFetch, wrapped at
	`WIDTH` texels per row.
**/
class DDGIScene {
	public static inline var WIDTH = 4096;
	public static inline var MAX_LIGHTS = 32;

	public static var supported(default, null) = false;
	public static var triangles: kha.Image = null;
	public static var instances: kha.Image = null;
	public static var lights: kha.Image = null;
	public static var lightCount = 0;

	static var meshIds = new Map<MeshData, Int>(); // acceleration structure per mesh
	static var meshTriangleBase = new Map<MeshData, Int>();
	static var objects: Array<MeshObject> = [];
	static var objectMaterialBase: Array<Int> = [];
	static var instanceMeshes: Int32Array = null;
	static var instanceTransforms: Float32Array = null;
	static var instanceIndices: Uint32Array = null;
	static var prevTransforms: Float32Array = null;
	static var prevCount = -1;
	/** An object moved (or appeared) since the previous update: the probes relocate again. **/
	public static var moved(default, null) = true;
	static var initialized = false;

	public static function init() {
		if (initialized) return;
		initialized = true;
		supported = Krom.raytraceSupported();
		if (!supported) {
			trace("DDGI: hardware ray queries are not available");
			return;
		}

		// Meshes
		var triangleData: Array<Float> = [];
		var triangleCount = 0;
		for (o in Scene.active.meshes) {
			if (!usable(o)) continue;
			var data = o.data;
			if (meshIds.exists(data)) continue;
			var id = createMesh(data, triangleData);
			meshIds.set(data, id);
			meshTriangleBase.set(data, triangleCount);
			triangleCount += Std.int(triangleData.length / 12) - triangleCount;
		}

		// Instances and their materials
		var materialData: Array<Float> = [];
		for (o in Scene.active.meshes) {
			if (!meshIds.exists(o.data) || meshIds.get(o.data) < 0) continue;
			objects.push(o);
			objectMaterialBase.push(Std.int(materialData.length / 8));
			for (slot in 0...o.data.geom.materialIndices.length) {
				var mi = o.data.geom.materialIndices[slot];
				var mat = mi < o.materials.length ? o.materials[mi] : (o.materials.length > 0 ? o.materials[0] : null);
				var albedo = materialColor(mat, "ddgi_albedo", 0.8);
				var emission = materialColor(mat, "ddgi_emission", 0.0);
				for (c in albedo) materialData.push(c);
				materialData.push(materialOpacity(mat));
				for (c in emission) materialData.push(c);
				materialData.push(1.0);
			}
		}
		var instanceData: Array<Float> = [];
		for (i in 0...objects.length) {
			instanceData.push(meshTriangleBase.get(objects[i].data));
			instanceData.push(objects.length + objectMaterialBase[i] * 2); // texel of the first material
			instanceData.push(0.0);
			instanceData.push(0.0);
		}
		for (f in materialData) instanceData.push(f);

		triangles = createTexture(triangleData);
		instances = createTexture(instanceData);
		lights = kha.Image.create(MAX_LIGHTS * 4, 1, kha.graphics4.TextureFormat.RGBA128, kha.graphics4.Usage.DynamicUsage);

		instanceMeshes = new Int32Array(objects.length > 0 ? objects.length : 1);
		instanceTransforms = new Float32Array((objects.length > 0 ? objects.length : 1) * 12);
		instanceIndices = new Uint32Array(objects.length > 0 ? objects.length : 1);
		trace('DDGI: ray traced scene of ${objects.length} objects, $triangleCount triangles');
	}

	static function usable(o: MeshObject): Bool {
		return o.data != null && o.data.geom != null && !o.data.isSkinned && o.data.geom.positions != null && o.data.geom.normals != null;
	}

	/** Acceleration structure of a mesh; appends its triangles to `triangleData`. **/
	static function createMesh(data: MeshData, triangleData: Array<Float>): Int {
		var geom = data.geom;
		var pos = geom.positions.values; // short4norm: xyz position, w normal z
		var nor = geom.normals.values; // short2norm: normal xy
		var psize = geom.positions.size;
		var nsize = geom.normals.size;
		var vertexCount = Std.int(pos.length / psize);
		var scale = data.scalePos / 32767.0;
		var positions = new Float32Array(vertexCount * 3);
		for (v in 0...vertexCount) {
			positions[v * 3] = pos[v * psize] * scale;
			positions[v * 3 + 1] = pos[v * psize + 1] * scale;
			positions[v * 3 + 2] = pos[v * psize + 2] * scale;
		}

		var indexCount = 0;
		for (ind in geom.indices) indexCount += ind.length;
		var indices = new Uint32Array(indexCount);
		var n = 0;
		for (slot in 0...geom.indices.length) {
			var ind = geom.indices[slot];
			for (i in 0...ind.length) indices[n++] = ind[i];
			var i = 0;
			while (i + 2 < ind.length) {
				for (k in 0...3) {
					var v = ind[i + k];
					triangleData.push(nor[v * nsize] / 32767.0);
					triangleData.push(nor[v * nsize + 1] / 32767.0);
					triangleData.push(pos[v * psize + 3] / 32767.0);
					triangleData.push(k == 0 ? slot : 0.0);
				}
				i += 3;
			}
		}
		var id = Krom.raytraceCreateMesh(positions.buffer, indices.buffer);
		if (id < 0) trace('DDGI: could not build the acceleration structure of ${data.name}');
		return id;
	}

	/** Opacity of a material for the rays, the 4th value of ddgi_albedo: 1 when absent. **/
	static function materialOpacity(mat: MaterialData): Float {
		var c: kha.arrays.Float32Array = mat != null ? Reflect.field(mat.raw, "ddgi_albedo") : null;
		return c != null && c.length >= 4 ? c[3] : 1.0;
	}

	static function materialColor(mat: MaterialData, field: String, def: Float): Array<Float> {
		// ArmPack decodes float arrays as kha Float32Array (a DataView on Krom):
		// it must be typed as such, plain array access on it reads nothing
		var c: kha.arrays.Float32Array = mat != null ? Reflect.field(mat.raw, field) : null;
		return c != null && c.length >= 3 ? [c[0], c[1], c[2]] : [def, def, def];
	}

	static function createTexture(data: Array<Float>): kha.Image {
		var texels = Std.int(data.length / 4);
		if (texels < 1) texels = 1;
		var height = Std.int((texels + WIDTH - 1) / WIDTH);
		var width = height > 1 ? WIDTH : texels;
		var bytes = haxe.io.Bytes.alloc(width * height * 16);
		for (i in 0...data.length) bytes.setFloat(i * 4, data[i]);
		return kha.Image.fromBytes(bytes, width, height, kha.graphics4.TextureFormat.RGBA128);
	}

	/** Instance transforms and lights of this frame. **/
	public static function update() {
		if (!supported) return;
		var count = 0;
		for (i in 0...objects.length) {
			var o = objects[i];
			if (!o.visible || o.data == null) continue;
			var m = o.transform.world;
			instanceMeshes[count] = meshIds.get(o.data);
			// Row major 3x4 (Iron matrices are _{column}{row})
			var t = count * 12;
			instanceTransforms[t] = m._00; instanceTransforms[t + 1] = m._10; instanceTransforms[t + 2] = m._20; instanceTransforms[t + 3] = m._30;
			instanceTransforms[t + 4] = m._01; instanceTransforms[t + 5] = m._11; instanceTransforms[t + 6] = m._21; instanceTransforms[t + 7] = m._31;
			instanceTransforms[t + 8] = m._02; instanceTransforms[t + 9] = m._12; instanceTransforms[t + 10] = m._22; instanceTransforms[t + 11] = m._32;
			instanceIndices[count] = i;
			count++;
		}
		// Beyond 0.1 mm: a resting rigid body stays put
		moved = count != prevCount;
		if (prevTransforms == null || prevTransforms.length != instanceTransforms.length) {
			prevTransforms = new Float32Array(instanceTransforms.length);
			moved = true;
		}
		for (i in 0...count * 12) {
			if (!moved && Math.abs(instanceTransforms[i] - prevTransforms[i]) > 1e-4) moved = true;
			prevTransforms[i] = instanceTransforms[i];
		}
		prevCount = count;
		Krom.raytraceSetInstances(instanceMeshes.buffer, instanceTransforms.buffer, instanceIndices.buffer, count);
		updateLights();
	}

	static function updateLights() {
		var bytes = lights.lock();
		lightCount = 0;
		for (l in Scene.active.lights) {
			if (lightCount >= MAX_LIGHTS) break;
			if (!l.visible || l.data.raw.strength == 0.0) continue;
			var raw = l.data.raw;
			var type = switch (raw.type) {
				case "sun": 0.0;
				case "point": 1.0;
				case "spot": 2.0;
				default: 1.0; // area lights: approximated as points
			}
			var look = l.look().normalize();
			var str = raw.strength;
			var f = lightCount * 16 * 4;
			inline function set(i: Int, v: Float) bytes.setFloat(f + i * 4, v);
			set(0, l.transform.worldx()); set(1, l.transform.worldy()); set(2, l.transform.worldz()); set(3, type);
			set(4, raw.color[0] * str); set(5, raw.color[1] * str); set(6, raw.color[2] * str); set(7, raw.spot_size != null ? raw.spot_size : 0.0);
			set(8, look.x); set(9, look.y); set(10, look.z); set(11, raw.spot_blend != null ? raw.spot_blend : 1.0);
			set(12, raw.cast_shadow ? 1.0 : 0.0); set(13, 0.0); set(14, 0.0); set(15, 0.0);
			lightCount++;
		}
		lights.unlock();
	}
}

#end
