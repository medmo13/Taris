"""Headless tests for the optional Textual TUI, general builder, and taris CLI."""

from __future__ import annotations

import asyncio
import contextlib
import io
import os
import pathlib
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

import taris
from taris.cli import main as cli_main
from taris.tui.builder import (
    CARVE_SHAPES,
    BuilderSpec,
    ModOp,
    build_structure,
    generate_builder_script_lines,
    parse_absorber,
    parse_facet,
    parse_vec3,
)


def _has_textual() -> bool:
    try:
        import textual  # noqa: F401
        return True
    except ImportError:
        return False


class TestTarisCLIAndRenderers(unittest.TestCase):
    def test_cli_version_and_info(self) -> None:
        buf_v = io.StringIO()
        with contextlib.redirect_stdout(buf_v):
            rc_v = cli_main(["version"])
        self.assertEqual(rc_v, 0)
        self.assertIn(taris.__version__, buf_v.getvalue())

        buf_i = io.StringIO()
        with contextlib.redirect_stdout(buf_i):
            rc_i = cli_main(["info"])
        self.assertEqual(rc_i, 0)
        self.assertIn("Taris version", buf_i.getvalue())
        self.assertIn("CUDA GPU", buf_i.getvalue())

    def test_tui_graceful_missing_textual(self) -> None:
        err = io.StringIO()
        with mock.patch.dict(sys.modules, {"textual": None}):
            with contextlib.redirect_stderr(err):
                rc = cli_main(["tui"])
        self.assertEqual(rc, 1)
        self.assertIn('pip install "taris[tui]"', err.getvalue())

    def test_renderers_halfblock_and_braille(self) -> None:
        from taris.tui.renderers import braille_plot, rgb_to_halfblock

        grad = np.zeros((32, 32, 3), dtype=np.uint8)
        grad[:, :, 0] = np.linspace(0, 255, 32, dtype=np.uint8)[None, :]
        grad[:, :, 2] = np.linspace(255, 0, 32, dtype=np.uint8)[:, None]
        hb = rgb_to_halfblock(grad, cols=20, rows=8)
        self.assertIn("▀", hb.plain)
        self.assertEqual(hb.plain.count("\n"), 7)

        empty = braille_plot([], title="Empty")
        self.assertIn("no finite data", empty.plain)

        single = braille_plot([("pt", np.array([5.0]), np.array([2.0]), "#38bdf8")], cols=24, rows=6)
        self.assertIn("pt", single.plain)
        const = braille_plot([("c", np.linspace(0, 10, 5), np.full(5, 3.5), "#f59e0b")], cols=24, rows=6, title="Const")
        self.assertIn("Const", const.plain)

        x = np.linspace(0.0, 2.0 * np.pi, 40)
        multi = braille_plot(
            [("sin", x, np.sin(x), "#38bdf8"), ("cos", x, np.cos(x), "#f59e0b")],
            cols=40,
            rows=8,
            title="Waves",
            xlabel="x",
            ylabel="y",
        )
        self.assertIn("Waves", multi.plain)
        self.assertIn("sin", multi.plain)
        self.assertIn("cos", multi.plain)

    def test_general_builder_all_shapes_files_and_ops(self) -> None:
        self.assertEqual(parse_facet("1,1,1"), (1, 1, 1))
        self.assertEqual(parse_facet("(1 0 0)"), (1, 0, 0))
        self.assertEqual(parse_facet("110"), (1, 1, 0))
        self.assertEqual(parse_absorber("0"), 0)
        self.assertEqual(parse_absorber("1.0, 2.0, 3.0"), (1.0, 2.0, 3.0))
        self.assertEqual(parse_absorber("layer:2"), "layer:2")
        self.assertEqual(parse_vec3("0.1, -0.2, 0.3"), (0.1, -0.2, 0.3))
        with self.assertRaises(ValueError):
            parse_facet("0,0,0")

        # All 5 carving shapes on a custom Cu(110) slab
        for shape in CARVE_SHAPES:
            spec = BuilderSpec(
                source_mode="crystal_surface",
                formula_or_path="Cu",
                crystalstructure="fcc",
                a_ang=3.615,
                facet=(1, 1, 0),
                layers=5,
                shape=shape,
                radius_ang=4.5,
                depth_ang=3.5 if shape == "cylinder" else None,
                cone_half_angle_deg=55.0,
                absorber="subsurface" if shape in ("hemisphere", "cone") else "surface",
                core_hole="2p",
            )
            _atoms, cl = build_structure(spec, [])
            self.assertGreater(len(cl.symbols), 0)
            script = "\n".join(generate_builder_script_lines(spec, []))
            compile(script, f"<builder_{shape}>", "exec")

        # Arbitrary atomic file (.cif and .extxyz) across all 3 file modes
        from ase.build import bulk
        import ase.io as ase_io

        with tempfile.TemporaryDirectory(prefix="taris_builder_file_") as tmp:
            cif_path = pathlib.Path(tmp) / "cu.cif"
            ase_io.write(str(cif_path), bulk("Cu", "fcc", a=3.615, cubic=True))

            s_cleave = BuilderSpec(
                source_mode="file_cleave",
                formula_or_path=str(cif_path),
                facet=(0, 0, 1),
                layers=4,
                shape="hemisphere",
                radius_ang=4.5,
                absorber="surface",
                core_hole="2p",
            )
            _a1, cl_cleave = build_structure(s_cleave, [])
            self.assertGreater(len(cl_cleave.symbols), 5)

            s_bulk = BuilderSpec(
                source_mode="file_bulk",
                formula_or_path=str(cif_path),
                shape="sphere",
                radius_ang=4.3,
                absorber="bulk",
                core_hole="2p",
            )
            _a2, cl_bulk = build_structure(s_bulk, [])
            self.assertGreater(len(cl_bulk.symbols), 5)

            xyz_path = pathlib.Path(tmp) / "raw_cluster.extxyz"
            cl_bulk.save(xyz_path)
            s_raw = BuilderSpec(source_mode="file_raw", formula_or_path=str(xyz_path), core_hole="2p")
            _a3, cl_raw = build_structure(s_raw, [])
            self.assertEqual(len(cl_raw.symbols), len(cl_bulk.symbols))

        # Full stackable pipeline: adsorbate + move + vacancy + sub + interstitial + relax + Voronoi ES
        base_spec = BuilderSpec(
            source_mode="crystal_surface",
            formula_or_path="Cu",
            crystalstructure="fcc",
            a_ang=3.615,
            facet=(1, 1, 1),
            layers=5,
            shape="hemisphere",
            radius_ang=4.6,
            absorber="subsurface",
            core_hole="2p",
        )
        ops = [
            ModOp("adsorbate", {"adsorbate": "O", "site": "fcc", "height_angstrom": 1.85, "on_slab": True}),
            ModOp("move_adsorbate", {"dxy": (0.05, 0.0), "dz": 0.1}),
            ModOp("vacancy", {"target": "nearest_neighbor", "shell": 1}),
            ModOp("substitutional", {"dopant": "Ag", "target": "nearest_neighbor", "shell": 1}),
            ModOp("interstitial", {"symbol": "H", "position": None}),
            ModOp("relax_layer", {"layer": 1, "dz_angstrom": -0.05, "dr_radial_angstrom": 0.0}),
            ModOp("voronoi_es", {"r_min": 0.65, "max_empty_spheres": 4}),
        ]
        _atoms_f, cl_f = build_structure(base_spec, ops)
        self.assertIn("O", cl_f.symbols)
        self.assertIn("Ag", cl_f.symbols)
        self.assertIn("H", cl_f.symbols)
        self.assertIn("X", cl_f.symbols)
        full_code = "\n".join(generate_builder_script_lines(base_spec, ops))
        compile(full_code, "<builder_full>", "exec")
        for tok in ("place_adsorbate", "move_adsorbate", "add_vacancy", "add_substitutional", "add_interstitial", "relax_layer", "add_empty_spheres"):
            self.assertIn(tok, full_code)

    def test_energy_parser_and_script_generator(self) -> None:
        if not _has_textual():
            self.skipTest("textual not installed")
        from taris.tui.app import TUIState, generate_reproducible_script, parse_energy_spec

        self.assertEqual(parse_energy_spec("300"), [300.0])
        self.assertEqual(parse_energy_spec("100, 200, 350"), [100.0, 200.0, 350.0])
        rng = parse_energy_spec("50:250:5")
        self.assertEqual(len(rng), 5)
        self.assertAlmostEqual(rng[0], 50.0)
        self.assertAlmostEqual(rng[-1], 250.0)
        with self.assertRaises(ValueError):
            parse_energy_spec("-10")
        with self.assertRaises(ValueError):
            parse_energy_spec("10:20")

        code = generate_reproducible_script(TUIState(structure_preset="Cu(001) fcc"), has_es=True)
        compile(code, "<tui_cu>", "exec")
        self.assertIn("optimize_empty_spheres", code)
        self.assertIn("make_surface_slab", code)


class TestTarisTextualPilot(unittest.TestCase):
    def setUp(self) -> None:
        if not _has_textual():
            self.skipTest('textual not installed (pip install "taris[tui]")')

    def test_tui_mount_builder_run_bo_and_exports(self) -> None:
        from taris.tui.app import TarisTUI, _count_empty_spheres
        from textual.widgets import DataTable

        async def _scenario() -> None:
            with mock.patch.dict(os.environ, {"TARIS_NO_VIZ": "1"}):
                app = TarisTUI(initial_preset="Si(001) Hemisphere")
                async with app.run_test(size=(136, 44)) as pilot:
                    for _ in range(120):
                        if app.cluster is not None and app.last_rgb is not None:
                            break
                        await pilot.pause(0.1)
                    self.assertIsNotNone(app.cluster)
                    self.assertIsNotNone(app.last_rgb)

                    # Load Cu(111)+O Hemisphere preset and stack + undo a defect
                    app._load_preset("Cu(111)+O Hemisphere")
                    await pilot.pause(0.2)
                    for _ in range(120):
                        if app.cluster is not None and "O" in app.cluster.symbols:
                            break
                        await pilot.pause(0.1)
                    self.assertIn("O", app.cluster.symbols)
                    n_ops_before = len(app.mod_ops)
                    app._push_mod_op(ModOp("vacancy", {"target": "nearest_neighbor", "shell": 1}))
                    await pilot.pause(0.2)
                    self.assertEqual(len(app.mod_ops), n_ops_before + 1)
                    app.query_one("#btn-undo-op").scroll_visible(animate=False)
                    await pilot.pause(0.2)
                    await pilot.click("#btn-undo-op")
                    for _ in range(40):
                        if len(app.mod_ops) == n_ops_before:
                            break
                        await pilot.pause(0.1)
                    self.assertEqual(len(app.mod_ops), n_ops_before)

                    # Run Taris calculation
                    await pilot.press("r")
                    for _ in range(180):
                        if app.last_result is not None and not app._busy:
                            break
                        await pilot.pause(0.1)
                    self.assertIsNotNone(app.last_result)
                    self.assertGreater(app.query_one("#tbl-protos", DataTable).row_count, 0)
                    self.assertGreater(app.query_one("#tbl-radial", DataTable).row_count, 0)

                    # Run fast BO empty-sphere search on Si(001) Hemisphere
                    app._load_preset("Si(001) Hemisphere")
                    await pilot.pause(0.2)
                    for _ in range(120):
                        if app.cluster is not None and "Si" in app.cluster.symbols:
                            break
                        await pilot.pause(0.1)
                    app._run_bo_worker(n_init=3, n_iter=3, max_es=6)
                    await pilot.pause(0.15)
                    for _ in range(240):
                        if app.last_bo_result is not None and not app._busy:
                            break
                        await pilot.pause(0.1)
                    self.assertIsNotNone(app.last_bo_result)
                    self.assertGreater(_count_empty_spheres(app.cluster), 0)
                    self.assertLess(app.last_bo_result.best_loss, app.last_bo_result.baseline_loss)

                    # Cycle all 5 tabs cleanly
                    for key in ("2", "3", "4", "5", "1"):
                        await pilot.press(key)
                        await pilot.pause(0.05)

                    # Export every artifact and verify compilable Python
                    with tempfile.TemporaryDirectory(prefix="taris_tui_exp_") as tmp:
                        tdir = pathlib.Path(tmp)
                        py_p = app.export_artifact("py", tdir)
                        compile(py_p.read_text(encoding="utf-8"), str(py_p), "exec")
                        self.assertTrue(app.export_artifact("xyz", tdir).exists())
                        self.assertTrue(app.export_artifact("png", tdir).exists())
                        self.assertTrue(app.export_artifact("h5", tdir).exists())
                        self.assertTrue((app.export_artifact("msspec", tdir) / "tmatrix.tl").exists())
                        self.assertTrue(any(app.export_artifact("edac", tdir).iterdir()))
                        self.assertTrue(any(app.export_artifact("mscd", tdir).iterdir()))

        asyncio.run(_scenario())


if __name__ == "__main__":
    unittest.main()
