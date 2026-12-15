"""The Oviz viewer: a fast, self-contained WebGL2 figure runtime.

``compile_scene_spec`` turns a scene spec into a columnar binary bundle and
``OvizFigure`` writes it into one standalone HTML file.
"""

from .bundle import Bundle, BundleBuilder
from .compile import CompileError, compile_scene_spec
from .figure import OvizFigure, render_bundle_html
from .mesh import CurvedMesh, galactic_warp_mesh, mesh_layer
from .upgrade import read_legacy_scene_spec, upgrade_html

__all__ = [
    "Bundle",
    "BundleBuilder",
    "CompileError",
    "CurvedMesh",
    "OvizFigure",
    "compile_scene_spec",
    "galactic_warp_mesh",
    "mesh_layer",
    "read_legacy_scene_spec",
    "render_bundle_html",
    "upgrade_html",
]
