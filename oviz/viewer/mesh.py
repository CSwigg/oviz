"""Curved 3D mesh / sheet layers for the Oviz WebGL2 viewer.

A :class:`CurvedMesh` stores an indexed triangle surface with smooth vertex
normals, an optional scalar field (e.g. vertical warp displacement ``z_w``),
2D surface coordinates ``uv`` (e.g. Galactocentric ``(R_kpc, phi_deg)`` for
anti-aliased shader grid lines and elevation contours), and an outer-rim
fade weight ``edge``.

:func:`mesh_layer` wraps any :class:`CurvedMesh` into a scene-spec dictionary
for ``spec["meshes"]``. :func:`galactic_warp_mesh` builds a ready-to-render
3D Milky Way Galactic warp sheet (defaulting to Chen et al. 2019, *Nature
Astronomy*, 3, 320, power-law Cepheid warp extending out to ``R ~ 20 kpc``).
"""

from __future__ import annotations

import base64
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np

from .colors import parse_color

#: 1 km/s/kpc expressed in rad/Myr (1 km/s = 1.022712165 pc/Myr).
KMS_KPC_TO_RAD_PER_MYR = 1.0227121650537077e-3

#: Built-in colour ramps (position, hex) tailored for translucent 3D sheets.
MESH_COLORMAPS: dict[str, list[tuple[float, str]]] = {
    # Diverging cool-blue (southern warp, z < 0) -> soft slate (flat midplane)
    # -> warm amber/coral (northern warp, z > 0): reads cleanly over dark space
    # without competing with bright cluster markers.
    "warp-diverging": [
        (0.00, "#1f5da8"),
        (0.22, "#4696cc"),
        (0.42, "#7ca0b8"),
        (0.50, "#97a5b3"),
        (0.58, "#c29e83"),
        (0.78, "#e38748"),
        (1.00, "#d44530"),
    ],
    # Cool ice-blue to soft gold diverging sheet.
    "warp-ice-gold": [
        (0.00, "#194b8c"),
        (0.25, "#3ea8d4"),
        (0.50, "#8fa2b2"),
        (0.75, "#e8b45a"),
        (1.00, "#f27838"),
    ],
    # Subtle monochromatic cyan-slate surface.
    "sheet-slate": [
        (0.00, "#35536b"),
        (0.50, "#6892ad"),
        (1.00, "#b8d9eb"),
    ],
}


@dataclass
class CurvedMesh:
    """Indexed 3D curved triangle mesh with per-vertex normals and attributes."""

    positions: np.ndarray  #: (V, 3) float32 vertices in pc.
    normals: np.ndarray  #: (V, 3) float32 unit vertex normals.
    indices: np.ndarray  #: (T, 3) uint32 triangle vertex indices.
    values: np.ndarray  #: (V,) float32 scalar field for colormap shading.
    uv: np.ndarray  #: (V, 2) float32 surface coordinates for shader grid lines.
    edge: np.ndarray  #: (V,) float32 boundary fade weight in [0, 1].
    summary: dict[str, Any] = field(default_factory=dict)

    @property
    def n_vertices(self) -> int:
        return int(len(self.positions))

    @property
    def n_triangles(self) -> int:
        return int(self.indices.size // 3)


def mesh_colormap_lut(colormap: str | Sequence[tuple[float, str]], width: int = 256) -> np.ndarray:
    """An RGBA uint8 lookup table from a built-in ramp, stop list or Matplotlib name."""

    stops = MESH_COLORMAPS.get(colormap) if isinstance(colormap, str) else list(colormap)
    x = np.linspace(0.0, 1.0, width)
    if stops is None:
        import matplotlib

        cmap = matplotlib.colormaps[str(colormap)]
        return np.round(np.asarray(cmap(x)) * 255).astype(np.uint8)
    pos = np.array([float(s[0]) for s in stops], dtype=float)
    rgb = np.array([parse_color(s[1])[:3] for s in stops], dtype=float)
    out = np.empty((width, 4), dtype=float)
    for c in range(3):
        out[:, c] = np.interp(x, pos, rgb[:, c])
    out[:, 3] = 1.0
    return np.round(out * 255).astype(np.uint8)


def galactic_warp_mesh(
    *,
    model: str = "chen2019",
    r_min_kpc: float = 0.0,
    r_max_kpc: float = 20.5,
    fade_start_kpc: float = 19.2,
    n_r: int = 96,
    n_phi: int = 180,
    r0_kpc: float = 8.122,
    z_sun_pc: float = 20.8,
    r_w_kpc: float | None = None,
    a_w_pc: float | None = None,
    b_w: float | None = None,
    phi_w_deg: float | None = None,
) -> CurvedMesh:
    """Build a smooth 3D Milky Way Galactic warp curved sheet in Oviz coordinates.

    Oviz coordinates place the Sun at ``(0, 0, 0)``, the Galactic Center at
    ``(+R0, 0, 0)``, Galactic longitude ``l = 90°`` (direction of Galactic
    rotation) along ``+y``, and North Galactic Pole along ``+z``. Because
    heliocentric ``z`` puts the local Galactic midplane at ``-z_sun``, the
    warped midplane height is:

    .. math::
        z_{\\text{oviz}}(R, \\phi) = -z_\\odot + a_w \\max(R - R_w, 0)^{b_w}
        \\sin(\\phi - \\phi_w)

    where :math:`\\phi = \\operatorname{atan2}(y,\\; -(x - R_0))` is the
    Galactocentric azimuth measured from the GC–Sun line increasing in the
    direction of Galactic rotation (``l = 90°`` -> ``+90°``).

    Supported named models:
    * ``"chen2019"`` (default): Chen et al. (2019, *Nature Astronomy*, 3, 320)
      power-law Classical Cepheid warp (``R_w = 7.72 kpc``, ``a_w = 60 pc``,
      ``b_w = 1.33``, ``phi_w = -17.5°`` in rotation-positive azimuth; extends
      to ``R ~ 20 kpc``).
    * ``"chen2019_linear"``: Chen et al. (2019) linear Cepheid warp
      (``R_w = 9.26 kpc``, ``a_w = 148 pc``, ``b_w = 1.0``, ``phi_w = -17.4°``).
    """

    presets = {
        "chen2019": dict(r_w_kpc=7.72, a_w_pc=60.0, b_w=1.33, phi_w_deg=-17.5),
        "chen2019_linear": dict(r_w_kpc=9.26, a_w_pc=148.0, b_w=1.0, phi_w_deg=-17.4),
    }
    if model not in presets:
        raise ValueError(f"Unknown Galactic warp model {model!r}; expected one of {sorted(presets)}")
    cfg = presets[model]
    rw = float(cfg["r_w_kpc"] if r_w_kpc is None else r_w_kpc)
    aw = float(cfg["a_w_pc"] if a_w_pc is None else a_w_pc)
    bw = float(cfg["b_w"] if b_w is None else b_w)
    pw_deg = float(cfg["phi_w_deg"] if phi_w_deg is None else phi_w_deg)
    pw = np.radians(pw_deg)

    n_r = max(int(n_r), 8)
    n_phi = max(int(n_phi), 16)
    r_kpc = np.linspace(float(r_min_kpc), float(r_max_kpc), n_r, dtype=np.float64)
    # Duplicate the seam column (phi = -180° and +180°) so shader fwidth(uv.y)
    # never sees a 360° jump across the seam triangles.
    phi_deg = np.linspace(-180.0, 180.0, n_phi + 1, dtype=np.float64)
    rr, pp_deg = np.meshgrid(r_kpc, phi_deg, indexing="ij")  # (n_r, n_phi + 1)
    pp = np.radians(pp_deg)

    # World coordinates (pc): GC at (+R0, 0, 0), Sun at (0, 0, 0), l=90° along +y.
    r_pc = rr * 1000.0
    x = r0_kpc * 1000.0 - r_pc * np.cos(pp)
    y = r_pc * np.sin(pp)

    dr = np.maximum(rr - rw, 0.0)
    sin_term = np.sin(pp - pw)
    cos_term = np.cos(pp - pw)
    z_warp = aw * np.power(dr, bw) * sin_term
    z = -float(z_sun_pc) + z_warp

    # Exact analytic upward (+z) normal from d(r)/dR_pc and d(r)/dphi:
    #   N = (cos(phi)*dz/dR_pc - (sin(phi)/R_pc)*dz/dphi,
    #       -sin(phi)*dz/dR_pc - (cos(phi)/R_pc)*dz/dphi,  1)
    dz_dr_pc = np.where(dr > 0.0, (aw * bw / 1000.0) * np.power(np.maximum(dr, 1e-12), bw - 1.0) * sin_term, 0.0)
    dz_dphi = aw * np.power(dr, bw) * cos_term
    inv_r_pc = np.where(r_pc > 1.0, 1.0 / np.maximum(r_pc, 1.0), 0.0)
    nx = np.cos(pp) * dz_dr_pc - np.sin(pp) * inv_r_pc * dz_dphi
    ny = -np.sin(pp) * dz_dr_pc - np.cos(pp) * inv_r_pc * dz_dphi
    nz = np.ones_like(nx)
    nlen = np.sqrt(nx * nx + ny * ny + nz * nz)
    nx /= nlen
    ny /= nlen
    nz /= nlen

    # Smooth outer radial fade so the disk sheet blends softly into space.
    if fade_start_kpc < r_max_kpc:
        t_out = np.clip((r_max_kpc - rr) / max(r_max_kpc - fade_start_kpc, 1e-6), 0.0, 1.0)
        edge = t_out * t_out * (3.0 - 2.0 * t_out)
    else:
        edge = np.ones_like(rr)

    # Triangle strip indices over (n_r, n_phi + 1) grid.
    stride = n_phi + 1
    ir = np.arange(n_r - 1, dtype=np.uint32)[:, None]
    ip = np.arange(n_phi, dtype=np.uint32)[None, :]
    v00 = ir * stride + ip
    v10 = (ir + 1) * stride + ip
    v01 = ir * stride + (ip + 1)
    v11 = (ir + 1) * stride + (ip + 1)
    tri1 = np.stack([v00, v10, v11], axis=-1)
    tri2 = np.stack([v00, v11, v01], axis=-1)
    indices = np.concatenate([tri1.reshape(-1, 3), tri2.reshape(-1, 3)], axis=0).astype(np.uint32)

    positions = np.column_stack([x.ravel(), y.ravel(), z.ravel()]).astype(np.float32)
    normals = np.column_stack([nx.ravel(), ny.ravel(), nz.ravel()]).astype(np.float32)
    values = z_warp.ravel().astype(np.float32)
    uv = np.column_stack([rr.ravel(), pp_deg.ravel()]).astype(np.float32)
    edge_flat = edge.ravel().astype(np.float32)

    summary = {
        "model": model,
        "r_min_kpc": float(r_min_kpc),
        "r_max_kpc": float(r_max_kpc),
        "r0_kpc": float(r0_kpc),
        "z_sun_pc": float(z_sun_pc),
        "r_w_kpc": rw,
        "a_w_pc": aw,
        "b_w": bw,
        "phi_w_deg": pw_deg,
        "max_abs_zw_pc": float(np.max(np.abs(values))),
        "n_vertices": int(len(positions)),
        "n_triangles": int(len(indices)),
    }
    return CurvedMesh(
        positions=positions,
        normals=normals,
        indices=indices,
        values=values,
        uv=uv,
        edge=edge_flat,
        summary=summary,
    )


def mesh_layer(
    mesh: CurvedMesh,
    *,
    key: str = "galactic-warp",
    name: str = "Galactic Warp (Chen+2019)",
    colormap: str | Sequence[tuple[float, str]] = "warp-diverging",
    value_range: tuple[float, float] | None = (-1200.0, 1200.0),
    value_label: str = "z_warp",
    unit: str = "pc",
    color: str | None = None,
    opacity: float = 0.34,
    grid_opacity: float = 0.45,
    contour_opacity: float = 0.50,
    grid_spacing: tuple[float, float, float] = (2.0, 30.0, 250.0),
    solar_radius_kpc: float = 8.122,
    warp_onset_kpc: float = 7.72,
    follow_galactic_center: bool = True,
    pivot: tuple[float, float, float] = (8122.0, 0.0, 0.0),
    precession_rate_kms_kpc: float = 10.86,
    precess_default: bool = False,
    visible: bool = True,
    show_in_legend: bool = True,
    present_day_only: bool = False,
    hide_in_sky: bool = True,
    description: str = "",
) -> dict[str, Any]:
    """Scene-spec entry for a translucent curved 3D mesh layer (``spec["meshes"]``)."""

    vals = np.asarray(mesh.values, dtype=np.float32).ravel()
    if value_range is None:
        p2, p98 = np.percentile(vals, [2, 98])
        vmax = max(abs(float(p2)), abs(float(p98)), 1.0)
        lo, hi = -vmax, vmax
    else:
        lo, hi = float(value_range[0]), float(value_range[1])
        if not hi > lo:
            hi = lo + 1.0
    lut = mesh_colormap_lut(colormap)
    cmap_name = colormap if isinstance(colormap, str) else f"{key}-colormap"
    legend = color or "#{:02x}{:02x}{:02x}".format(*lut[int(0.8 * (len(lut) - 1)), :3])
    # Prograde Galactic precession is clockwise about +z in Oviz coordinates.
    prec_rad_myr = -float(precession_rate_kms_kpc) * KMS_KPC_TO_RAD_PER_MYR
    return {
        "key": str(key),
        "name": str(name),
        "description": str(description),
        "positions": np.ascontiguousarray(mesh.positions, dtype=np.float32),
        "normals": np.ascontiguousarray(mesh.normals, dtype=np.float32),
        "indices": np.ascontiguousarray(mesh.indices, dtype=np.uint32),
        "values": np.ascontiguousarray(vals, dtype=np.float32),
        "uv": np.ascontiguousarray(mesh.uv, dtype=np.float32),
        "edge": np.ascontiguousarray(mesh.edge, dtype=np.float32),
        "colormap": {
            "name": str(cmap_name),
            "label": str(cmap_name),
            "lut_b64": base64.b64encode(lut.tobytes()).decode("ascii"),
            "legend_color": legend,
        },
        "value_range": [float(lo), float(hi)],
        "color_label": str(value_label),
        "unit": str(unit),
        "color": color,
        "legend_color": legend,
        "opacity": float(opacity),
        "grid_opacity": float(grid_opacity),
        "contour_opacity": float(contour_opacity),
        "grid_spacing": [float(grid_spacing[0]), float(grid_spacing[1]), float(grid_spacing[2])],
        "solar_radius_kpc": float(solar_radius_kpc),
        "warp_onset_kpc": float(warp_onset_kpc),
        "follow_galactic_center": bool(follow_galactic_center),
        "pivot": [float(pivot[0]), float(pivot[1]), float(pivot[2])],
        "precession_rate_rad_per_myr": float(prec_rad_myr),
        "precession_rate_kms_kpc": float(precession_rate_kms_kpc),
        "precess_default": bool(precess_default),
        "visible": bool(visible),
        "show_in_legend": bool(show_in_legend),
        "present_day_only": bool(present_day_only),
        "hide_in_sky": bool(hide_in_sky),
        "summary": dict(mesh.summary),
    }
