"""Tests for curved 3D mesh / sheet layers (Galactic warp + Oviz compiler/bundler)."""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from oviz.viewer import build, compile_scene_spec, galactic_warp_mesh, mesh_layer


class CurvedMeshTests(unittest.TestCase):
    def test_galactic_warp_geometry_and_normals(self):
        m = galactic_warp_mesh(model="chen2019", r_max_kpc=20.5, n_r=48, n_phi=90)
        self.assertEqual(m.positions.dtype, np.float32)
        self.assertEqual(m.normals.dtype, np.float32)
        self.assertEqual(m.indices.dtype, np.uint32)
        self.assertTrue(np.all(np.isfinite(m.positions)))
        self.assertTrue(np.all(np.isfinite(m.normals)))
        self.assertEqual(int(m.indices.max()), m.n_vertices - 1)

        # Normals are unit-length and point toward Galactic North (+z).
        norms = np.linalg.norm(m.normals, axis=1)
        np.testing.assert_allclose(norms, 1.0, atol=1e-5)
        self.assertTrue(np.all(m.normals[:, 2] > 0.5))

        # Inner disk (R <= 7.72 kpc) sits flat at z = -z_sun (-20.8 pc).
        r_kpc = m.uv[:, 0]
        inner = r_kpc <= 7.5
        np.testing.assert_allclose(m.values[inner], 0.0, atol=1e-5)
        np.testing.assert_allclose(m.positions[inner, 2], -20.8, atol=1e-3)

        # Outer warp sign: positive (+z) near l=90 deg (+y), negative (-z) near l=270 deg (-y).
        outer_north = (r_kpc > 15.0) & (m.positions[:, 1] > 10000.0)
        outer_south = (r_kpc > 15.0) & (m.positions[:, 1] < -10000.0)
        self.assertGreater(float(np.median(m.values[outer_north])), 600.0)
        self.assertLess(float(np.median(m.values[outer_south])), -600.0)

    def test_compile_scene_spec_with_curved_mesh(self):
        m = galactic_warp_mesh(model="chen2019", r_max_kpc=20.0, n_r=20, n_phi=36)
        layer = mesh_layer(m, key="warp-test", name="Galactic Warp", follow_galactic_center=True)
        spec = {
            "title": "Mesh test",
            "frames": [
                {"time": -10.0, "traces": [{"key": "p", "name": "P", "points": [{"x": 0.0, "y": 0.0, "z": 0.0}]}], "decorations": []},
                {"time": 0.0, "traces": [{"key": "p", "name": "P", "points": [{"x": 0.0, "y": 0.0, "z": 0.0}]}], "decorations": []},
            ],
            "volumes": {"co_rotation_rate_rad_per_myr": 0.03, "layers": []},
            "meshes": [layer],
        }
        bundle = compile_scene_spec(spec)
        mesh_traces = [t for t in bundle.manifest["traces"] if t.get("mesh")]
        self.assertEqual(len(mesh_traces), 1)
        mt = mesh_traces[0]
        self.assertEqual(mt["key"], "warp-test")
        self.assertEqual(mt["mesh"]["vertices"], m.n_vertices)
        self.assertEqual(mt["mesh"]["triangles"], m.n_triangles)
        self.assertIn("center", mt["mesh"])
        pos = bundle.decode(mt["mesh"]["position"]["blob"])
        idx = bundle.decode(mt["mesh"]["indices"]["blob"])
        ctr = bundle.decode(mt["mesh"]["center"]["blob"])
        self.assertEqual(pos.shape, (m.n_vertices, 3))
        self.assertEqual(idx.size, m.n_triangles * 3)
        self.assertEqual(ctr.shape, (2, 3))
        np.testing.assert_allclose(ctr[1], [8122.0, 0.0, 0.0], atol=1e-2)

    def test_hidden_mesh_stays_legendonly_across_groups(self):
        m = galactic_warp_mesh(model="chen2019", r_max_kpc=20.0, n_r=12, n_phi=24)
        layer = mesh_layer(m, key="warp-off", name="Galactic Warp", visible=False)
        spec = {
            "title": "Hidden mesh test",
            "frames": [
                {"time": 0.0, "traces": [{"key": "p", "name": "P", "points": [{"x": 0.0, "y": 0.0, "z": 0.0}]}], "decorations": []},
            ],
            "group_order": ["G1", "G2"],
            "default_group": "G1",
            "group_visibility": {"G1": {"p": True}, "G2": {"p": True}},
            "meshes": [layer],
        }
        bundle = compile_scene_spec(spec)
        self.assertIs(bundle.manifest["initialState"]["legend_state"]["warp-off"], False)
        for g in ("G1", "G2"):
            self.assertEqual(bundle.manifest["groups"]["visibility"][g]["warp-off"], "legendonly")

    def test_bundled_runtime_js_valid(self):
        js = build.bundle_js()
        self.assertIn("MeshesLayer", js)
        self.assertIn("meshStyle", js)
        with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as tf:
            tf.write(js)
            tpath = Path(tf.name)
        try:
            proc = subprocess.run(["node", "--check", str(tpath)], capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, proc.stderr)
        finally:
            tpath.unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main()
