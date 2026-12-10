"""Constant colors of a material for the DDGI probe rays.

Rays traced with hardware ray queries hit triangles outside the screen: they
are shaded with one albedo and one emission color per material, estimated here
from the node tree (base color / emission inputs, the average color of an image
texture plugged into them). Colors are linear.
"""
import bpy

try:
    import numpy as np
except ImportError:
    np = None

_image_cache = {}

DEFAULT_ALBEDO = (0.8, 0.8, 0.8)


def clear_cache():
    _image_cache.clear()


def _image_average(image):
    key = (image.name, image.size[0], image.size[1])
    if key in _image_cache:
        return _image_cache[key]
    result = None
    try:
        count = image.size[0] * image.size[1]
        if count > 0 and np is not None:
            pixels = np.empty(count * 4, dtype=np.float32)
            image.pixels.foreach_get(pixels)
            pixels = pixels.reshape(-1, 4)
            # Enough samples for a mean color, cheap on large textures
            step = max(1, count // 262144)
            rgb = pixels[::step, :3]
            if not image.is_float and image.colorspace_settings.name in ('sRGB', 'srgb'):
                rgb = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
            mean = rgb.mean(axis=0)
            result = (float(mean[0]), float(mean[1]), float(mean[2]))
    except Exception:
        result = None
    _image_cache[key] = result
    return result


def _socket_color(socket, depth=0):
    """Color of a color input: its value, or what is linked to it."""
    if socket is None:
        return None
    if not socket.is_linked:
        v = socket.default_value
        try:
            return (float(v[0]), float(v[1]), float(v[2]))
        except TypeError:
            return (float(v), float(v), float(v))
    if depth > 8:
        return None
    link = socket.links[0]
    node = link.from_node
    if node.type == 'TEX_IMAGE' and node.image is not None:
        return _image_average(node.image)
    if node.type == 'RGB':
        v = node.outputs[0].default_value
        return (v[0], v[1], v[2])
    if node.type in ('MIX_RGB', 'MIX'):
        # Mix of two colors: the factor's value
        inputs = [i for i in node.inputs if i.enabled]
        fac = inputs[0].default_value if not inputs[0].is_linked else 0.5
        try:
            fac = float(fac)
        except TypeError:
            fac = 0.5
        colors = [i for i in inputs[1:] if i.type == 'RGBA']
        if len(colors) >= 2:
            a = _socket_color(colors[0], depth + 1) or DEFAULT_ALBEDO
            b = _socket_color(colors[1], depth + 1) or DEFAULT_ALBEDO
            return tuple(a[k] * (1.0 - fac) + b[k] * fac for k in range(3))
    # Anything else: follow its first color input (gamma, hue/saturation, ...)
    for i in node.inputs:
        if i.type == 'RGBA':
            return _socket_color(i, depth + 1)
    return None


def _shader_colors(socket, depth=0):
    """(albedo, emission) of what is plugged into a shader socket."""
    if socket is None or not socket.is_linked or depth > 8:
        return DEFAULT_ALBEDO, (0.0, 0.0, 0.0)
    node = socket.links[0].from_node
    t = node.type
    if t == 'BSDF_PRINCIPLED':
        albedo = _socket_color(node.inputs.get('Base Color')) or DEFAULT_ALBEDO
        emission = (0.0, 0.0, 0.0)
        ecol = _socket_color(node.inputs.get('Emission Color') or node.inputs.get('Emission'))
        estr = node.inputs.get('Emission Strength')
        strength = estr.default_value if estr is not None and not estr.is_linked else 1.0
        if ecol is not None and strength > 0.0:
            emission = tuple(c * strength for c in ecol)
        return albedo, emission
    if t in ('BSDF_DIFFUSE', 'BSDF_GLOSSY', 'BSDF_SHEEN', 'SUBSURFACE_SCATTERING', 'BSDF_TRANSLUCENT'):
        return _socket_color(node.inputs.get('Color')) or DEFAULT_ALBEDO, (0.0, 0.0, 0.0)
    if t == 'EMISSION':
        col = _socket_color(node.inputs.get('Color')) or (1.0, 1.0, 1.0)
        s = node.inputs.get('Strength')
        strength = s.default_value if s is not None and not s.is_linked else 1.0
        return (0.0, 0.0, 0.0), tuple(c * strength for c in col)
    if t in ('BSDF_TRANSPARENT', 'HOLDOUT'):
        return (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
    if t in ('MIX_SHADER', 'ADD_SHADER'):
        shaders = [i for i in node.inputs if i.type == 'SHADER']
        a = _shader_colors(shaders[0], depth + 1) if len(shaders) > 0 else (DEFAULT_ALBEDO, (0.0, 0.0, 0.0))
        b = _shader_colors(shaders[1], depth + 1) if len(shaders) > 1 else (DEFAULT_ALBEDO, (0.0, 0.0, 0.0))
        if t == 'ADD_SHADER':
            return tuple(min(1.0, a[0][k] + b[0][k]) for k in range(3)), tuple(a[1][k] + b[1][k] for k in range(3))
        fac = node.inputs[0].default_value if not node.inputs[0].is_linked else 0.5
        return (tuple(a[0][k] * (1.0 - fac) + b[0][k] * fac for k in range(3)),
                tuple(a[1][k] * (1.0 - fac) + b[1][k] * fac for k in range(3)))
    if t == 'GROUP' and node.node_tree is not None:
        out = next((n for n in node.node_tree.nodes if n.type == 'GROUP_OUTPUT'), None)
        if out is not None:
            for i in out.inputs:
                if i.type == 'SHADER':
                    return _shader_colors(i, depth + 1)
    return DEFAULT_ALBEDO, (0.0, 0.0, 0.0)


def material_colors(material):
    """Linear (albedo, emission) of a material."""
    if material is None or not material.use_nodes or material.node_tree is None:
        if material is not None:
            c = material.diffuse_color
            return (c[0], c[1], c[2]), (0.0, 0.0, 0.0)
        return DEFAULT_ALBEDO, (0.0, 0.0, 0.0)
    output = None
    for n in material.node_tree.nodes:
        if n.type == 'OUTPUT_MATERIAL' and (output is None or n.is_active_output):
            output = n
    if output is None:
        return DEFAULT_ALBEDO, (0.0, 0.0, 0.0)
    albedo, emission = _shader_colors(output.inputs.get('Surface'))
    albedo = tuple(max(0.0, min(1.0, c)) for c in albedo)
    emission = tuple(max(0.0, c) for c in emission)
    return albedo, emission


def _shader_opacity(socket, depth=0):
    """How much of what is plugged into a shader socket the flat shading of
    the rays can stand for: 1 for diffuse-like surfaces, 0 for what is seen
    through (Transparent, Glass, Refraction, transmission) or seen as a
    reflection (Glossy). Mixes average by their factor (0.5 when driven)."""
    if socket is None or not socket.is_linked or depth > 8:
        return 1.0
    node = socket.links[0].from_node
    t = node.type
    if t == 'BSDF_PRINCIPLED':
        a = node.inputs.get('Alpha')
        alpha = 0.5 if a is not None and a.is_linked else (a.default_value if a is not None else 1.0)
        tr = node.inputs.get('Transmission Weight') or node.inputs.get('Transmission')
        trans = 0.0 if tr is None or tr.is_linked else tr.default_value
        return max(0.0, min(1.0, alpha * (1.0 - trans)))
    if t in ('BSDF_TRANSPARENT', 'BSDF_GLASS', 'BSDF_REFRACTION', 'BSDF_GLOSSY', 'BSDF_ANISOTROPIC', 'HOLDOUT'):
        return 0.0
    if t in ('MIX_SHADER', 'ADD_SHADER'):
        shaders = [i for i in node.inputs if i.type == 'SHADER']
        a = _shader_opacity(shaders[0], depth + 1) if len(shaders) > 0 else 1.0
        b = _shader_opacity(shaders[1], depth + 1) if len(shaders) > 1 else 1.0
        if t == 'ADD_SHADER':
            return min(1.0, a + b)
        fac = node.inputs[0].default_value if not node.inputs[0].is_linked else 0.5
        return a * (1.0 - fac) + b * fac
    if t == 'GROUP' and node.node_tree is not None:
        out = next((n for n in node.node_tree.nodes if n.type == 'GROUP_OUTPUT'), None)
        if out is not None:
            for i in out.inputs:
                if i.type == 'SHADER':
                    return _shader_opacity(i, depth + 1)
    return 1.0


def material_opacity(material):
    """Opacity of a material for the hardware rays (ddgi_albedo alpha):
    reflection rays and refraction rays leaving a medium go through what is
    below 0.5. Only the materials of the transparent layers (refraction,
    translucent) can be below 1; alpha clipped ones are opaque where drawn."""
    import arm.material.mat_utils as mat_utils
    if material is None or not material.use_nodes or material.node_tree is None:
        return 1.0
    if material.arm_discard or not mat_utils.is_transluc(material):
        return 1.0
    output = None
    for n in material.node_tree.nodes:
        if n.type == 'OUTPUT_MATERIAL' and (output is None or n.is_active_output):
            output = n
    if output is None:
        return 1.0
    return _shader_opacity(output.inputs.get('Surface'))
