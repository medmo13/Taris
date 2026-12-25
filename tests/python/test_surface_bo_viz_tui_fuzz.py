"""Adversarial oracle and contract tests for surface, BO, viz, and TUI modules."""

from __future__ import annotations

import asyncio
import importlib.util
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from unittest import mock

import numpy as np

import taris
from taris.muffintin import Cluster, build_muffintin


def _has_module(name: str) -> bool:
    return importlib.util.find_spec(name) is not None


_HAS_ASE = _has_module("ase")
_HAS_SCIPY = _has_module("scipy")
_HAS_MPL = _has_module("matplotlib")
_HAS_TEXTUAL = _has_module("textual")


def _bruteforce_carve_oracle(
    slab,
    *,
    radius: float,
    shape: str,
    depth: float | None,
    cone_half_angle_deg: float,
    abs_idx: int,
) -> list[tuple[str, tuple[float, float, float]]]:
    """Independent brute-force periodic-image oracle for carve_surface_cluster."""
    pos0 = np.asarray(slab.get_positions(), dtype=np.float64)
    syms0 = slab.get_chemical_symbols()
    r_abs = pos0[abs_idx]
    cell = np.asarray(slab.get_cell(), dtype=np.float64)
    pbc = np.asarray(slab.get_pbc(), dtype=bool)
    assert pbc[0] and pbc[1]

    reach = radius + (depth if depth is not None else radius) + 1.0
    if pbc[2]:
        # Independent 3D face-normal bounds via scalar triple product V = |a . (b x c)|
        vol = abs(float(np.dot(cell[0], np.cross(cell[1], cell[2]))))
        k0 = int(np.ceil(reach * np.linalg.norm(np.cross(cell[1], cell[2])) / vol)) + 1
        k1 = int(np.ceil(reach * np.linalg.norm(np.cross(cell[2], cell[0])) / vol)) + 1
        k2 = int(np.ceil(reach * np.linalg.norm(np.cross(cell[0], cell[1])) / vol)) + 1
        r3 = range(-k2, k2 + 1)
    else:
        # Independent 2D Cramer's rule determinant bounds for slab cells
        a, b = cell[0, :2], cell[1, :2]
        det = abs(float(a[0] * b[1] - a[1] * b[0]))
        k0 = int(np.ceil(reach * np.linalg.norm(b) / det)) + 2
        k1 = int(np.ceil(reach * np.linalg.norm(a) / det)) + 2
        r3 = range(0, 1)
    assert (2 * k0 + 1) * (2 * k1 + 1) * len(r3) <= 20000

    seen: set[tuple[int, int, int]] = set()
    kept: list[tuple[str, tuple[float, float, float]]] = []
    ads0 = slab.arrays.get("taris_is_adsorbate")
    sub_mask = (np.asarray(ads0) == 0) if (ads0 is not None and np.any(np.asarray(ads0) == 0)) else np.ones(len(syms0), dtype=bool)
    z_surf_slab = float(slab.info["taris_z_surf_angstrom"]) if "taris_z_surf_angstrom" in slab.info else float(np.max(pos0[sub_mask, 2]))
    r_hemi_center = np.array([r_abs[0], r_abs[1], z_surf_slab], dtype=np.float64)
    for n1 in range(-k0, k0 + 1):
        for n2 in range(-k1, k1 + 1):
            for n3 in r3:
                shift = n1 * cell[0] + n2 * cell[1] + n3 * cell[2]
                for i, sym in enumerate(syms0):
                    world_pt = pos0[i] + shift
                    rel = world_pt - r_abs
                    dist = float(np.linalg.norm(rel))
                    if shape == "hemisphere":
                        ok = float(np.linalg.norm(world_pt - r_hemi_center)) <= radius + 1e-7
                        if ok and depth is not None:
                            ok = rel[2] >= -(depth + 1e-7)
                    elif shape == "sphere":
                        ok = dist <= radius + 1e-7
                        if ok and depth is not None:
                            ok = rel[2] >= -(depth + 1e-7)
                    elif shape == "lower_hemisphere":
                        ok = (dist <= radius + 1e-7) and (rel[2] <= 1e-4)
                        if ok and depth is not None:
                            ok = rel[2] >= -(depth + 1e-7)
                    elif shape == "cylinder":
                        dlim = depth if depth is not None else radius
                        ok = (float(np.hypot(rel[0], rel[1])) <= radius + 1e-7) and (rel[2] >= -(dlim + 1e-7))
                    elif shape == "cone":
                        if dist < 1e-8:
                            ok = True
                        elif dist <= radius + 1e-7:
                            cos_t = rel[2] / dist
                            if cone_half_angle_deg >= 0.0:
                                ok = cos_t >= np.cos(np.deg2rad(cone_half_angle_deg)) - 1e-9
                            else:
                                ok = cos_t <= -np.cos(np.deg2rad(abs(cone_half_angle_deg))) + 1e-9
                        else:
                            ok = False
                    else:
                        raise ValueError(shape)
                    if not ok:
                        continue
                    key = (int(round(rel[0] * 1e4)), int(round(rel[1] * 1e4)), int(round(rel[2] * 1e4)))
                    if key not in seen:
                        seen.add(key)
                        kept.append((sym, (round(float(rel[0]), 5), round(float(rel[1]), 5), round(float(rel[2]), 5))))
    return sorted(kept, key=lambda item: (item[1][0], item[1][1], item[1][2], item[0]))


def _canonical_cluster_sites(atoms) -> list[tuple[str, tuple[float, float, float]]]:
    syms = atoms.get_chemical_symbols()
    pos = np.asarray(atoms.get_positions(), dtype=np.float64)
    return sorted(
        [(s, (round(float(p[0]), 5), round(float(p[1]), 5), round(float(p[2]), 5))) for s, p in zip(syms, pos)],
        key=lambda item: (item[1][0], item[1][1], item[1][2], item[0]),
    )


@unittest.skipUnless(_HAS_ASE, "ASE not installed")
class TestSurfaceCarvingOracle(unittest.TestCase):
    def test_carve_all_shapes_match_bruteforce_periodic_oracle(self) -> None:
        import ase
        from taris import surface

        cubic_slab = surface.make_surface_slab("Cu", (0, 0, 1), layers=4, a=3.615, vacuum=10.0)
        hex_slab = surface.make_surface_slab("Cu", (1, 1, 1), layers=4, a=3.615, vacuum=10.0)
        skew_slab = ase.Atoms(
            ["Cu", "O"],
            positions=[[0.0, 0.0, 0.0], [0.8, 0.25, 1.4]],
            cell=[[3.0, 0.0, 0.0], [4.5, 0.75, 0.0], [0.0, 0.0, 12.0]],
            pbc=[True, True, False],
        )
        # Use subsurface index for cubic/hex so upward & downward shapes both contain neighbors
        cu001_sub = surface._resolve_absorber_index(cubic_slab, "subsurface")
        cu111_sub = surface._resolve_absorber_index(hex_slab, "subsurface")
        cells = [
            ("cubic_001", cubic_slab, cu001_sub, 3.8),
            ("hex_111", hex_slab, cu111_sub, 3.8),
            ("skew_2d", skew_slab, 0, 3.1),
        ]
        shape_cases = [
            ("hemisphere", None, 45.0),
            ("hemisphere", 2.2, 45.0),
            ("lower_hemisphere", None, 45.0),
            ("sphere", None, 45.0),
            ("cylinder", 2.5, 45.0),
            ("cone", None, 45.0),
            ("cone", None, -45.0),
        ]

        for cell_name, slab, abs_idx, radius in cells:
            for shape, depth, cone_deg in shape_cases:
                with self.subTest(cell=cell_name, shape=shape, depth=depth, cone=cone_deg):
                    got_atoms = surface.carve_surface_cluster(
                        slab,
                        radius=radius,
                        shape=shape,
                        depth=depth,
                        cone_half_angle_deg=cone_deg,
                        absorber=abs_idx,
                        as_cluster=False,
                    )
                    expected = _bruteforce_carve_oracle(
                        slab,
                        radius=radius,
                        shape=shape,
                        depth=depth,
                        cone_half_angle_deg=cone_deg,
                        abs_idx=abs_idx,
                    )
                    self.assertEqual(got_atoms.info["taris_absorber_index"], 0)
                    np.testing.assert_allclose(got_atoms.get_positions()[0], [0.0, 0.0, 0.0], atol=1e-12)
                    self.assertEqual(_canonical_cluster_sites(got_atoms), expected)

    def test_carve_metadata_preserves_core_hole_fraction_and_absorber(self) -> None:
        from taris import surface

        slab = surface.make_surface_slab("Cu", (1, 1, 1), layers=4, a=3.615, repeat=(2, 2, 1))
        # Path 1: per-site array present on slab survives carve and stays aligned to absorber=0
        sub_idx = surface._resolve_absorber_index(slab, "subsurface")
        slab_arr = slab.copy()
        chf_in = np.full(len(slab_arr), 0.9, dtype=np.float64)
        chf_in[sub_idx] = 0.35
        slab_arr.arrays["taris_core_hole_fraction"] = chf_in
        cl_arr = surface.carve_surface_cluster(slab_arr, radius=3.8, absorber=sub_idx, as_cluster=True)
        self.assertEqual(cl_arr.absorber_index, 0)
        self.assertIsNotNone(cl_arr.core_hole_fraction)
        self.assertAlmostEqual(float(cl_arr.core_hole_fraction[0]), 0.35, places=12)

        # Path 2: scalar core_hole_fraction=0.5 passed to carve_surface_cluster with no slab array
        # Real bug check: atoms.info["taris_core_hole_fraction"] must survive as_cluster=True conversion
        atoms_sc = surface.carve_surface_cluster(
            slab, radius=3.8, absorber="subsurface", core_hole_fraction=0.5, as_cluster=False
        )
        self.assertEqual(atoms_sc.info["taris_absorber_index"], 0)
        self.assertAlmostEqual(float(atoms_sc.info["taris_core_hole_fraction"]), 0.5, places=12)
        cl_sc = surface.carve_surface_cluster(
            slab, radius=3.8, absorber="subsurface", core_hole_fraction=0.5, as_cluster=True
        )
        self.assertEqual(cl_sc.absorber_index, 0)
        self.assertIsNotNone(cl_sc.core_hole_fraction)
        self.assertAlmostEqual(float(cl_sc.core_hole_fraction[0]), 0.5, places=12)


@unittest.skipUnless(_HAS_ASE and _HAS_SCIPY, "ASE and SciPy required")
class TestAdsorbateEmptySpheresAndBO(unittest.TestCase):
    def test_adsorbate_anchoring_places_expected_anchor_and_absorber(self) -> None:
        from taris import surface

        slab = surface.make_surface_slab("Cu", (1, 1, 1), layers=4, a=3.615, repeat=(2, 2, 1))
        n0 = len(slab)
        z_top = float(np.max(slab.get_positions()[:, 2]))
        height = 1.9

        for species, anchor_sym, upper_sym in [("CO", "C", "O"), ("NO", "N", "O"), ("O", "O", None)]:
            for site in ("ontop", "bridge", "fcc"):
                with self.subTest(species=species, site=site):
                    out = surface.place_adsorbate(
                        slab,
                        species,
                        site=site,
                        height_angstrom=height,
                        absorber_on_adsorbate=True,
                    )
                    syms = out.get_chemical_symbols()
                    pos = out.get_positions()
                    abs_idx = out.info["taris_absorber_index"]
                    self.assertGreaterEqual(abs_idx, n0)
                    self.assertEqual(syms[abs_idx], anchor_sym)
                    self.assertAlmostEqual(float(pos[abs_idx, 2]), z_top + height, places=4)
                    if upper_sym is not None:
                        other_idx = [i for i in range(n0, len(out)) if i != abs_idx][0]
                        self.assertEqual(syms[other_idx], upper_sym)
                        self.assertGreater(float(pos[other_idx, 2]), float(pos[abs_idx, 2]) + 0.9)

    def test_add_empty_spheres_remaps_absorber_with_leading_x(self) -> None:
        import ase
        from taris import surface

        syms = ["X", "X", "Cu", "Cu", "Cu", "Cu", "Cu"]
        pos = np.array(
            [
                [-1.5, -1.5, 0.0],
                [-1.5, 1.5, 0.0],
                [0.0, 0.0, 0.0],
                [2.5, 0.0, 0.0],
                [0.0, 2.5, 0.0],
                [0.0, 0.0, 2.5],
                [2.5, 2.5, 2.5],
            ],
            dtype=np.float64,
        )
        abs_old = 5
        holes = [None] * len(syms)
        holes[abs_old] = "2p"
        chf = np.ones(len(syms), dtype=np.float64)
        chf[abs_old] = 0.5
        cl_in = Cluster(syms, pos, absorber_index=abs_old, core_hole_labels=holes, core_hole_fraction=chf)
        atoms_in = surface.cluster_to_ase(cl_in)

        for kind, obj in [("cluster", cl_in), ("ase_atoms", atoms_in)]:
            with self.subTest(input_kind=kind):
                out = surface.add_empty_spheres(obj, r_min=0.35, max_empty_spheres=4)
                if kind == "cluster":
                    self.assertEqual(out.absorber_index, 3)
                    self.assertEqual(out.symbols[out.absorber_index], "Cu")
                    np.testing.assert_allclose(out.positions_angstrom[out.absorber_index], pos[abs_old])
                    self.assertEqual(out.core_hole_labels[out.absorber_index], "2p")
                    self.assertAlmostEqual(float(out.core_hole_fraction[out.absorber_index]), 0.5)
                else:
                    self.assertEqual(out.info["taris_absorber_index"], 3)
                    self.assertEqual(out.get_chemical_symbols()[3], "Cu")
                    np.testing.assert_allclose(out.get_positions()[3], pos[abs_old])
                    self.assertAlmostEqual(float(out.arrays["taris_core_hole_fraction"][3]), 0.5)

        # Reject absorber placed on an empty sphere
        bad_cl = Cluster(["X", "Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0]], absorber_index=0)
        with self.assertRaises(ValueError):
            surface.add_empty_spheres(bad_cl)
        bad_atoms = surface.cluster_to_ase(bad_cl)
        with self.assertRaises(ValueError):
            surface.add_empty_spheres(bad_atoms)

    def test_find_void_candidates_degenerate_clusters_return_empty(self) -> None:
        from taris import surface

        cases = [
            ("single", ["Cu"], [[0.0, 0.0, 0.0]], False),
            ("triple", ["Cu"] * 3, [[0.0, 0.0, 0.0], [2.5, 0.0, 0.0], [0.0, 2.5, 0.0]], False),
            ("planar_4", ["Cu"] * 4, [[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0], [2.5, 2.5, 0]], False),
            ("planar_4_vac", ["Cu"] * 4, [[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0], [2.5, 2.5, 0]], True),
            ("collinear_6", ["Cu"] * 6, [[2.5 * i, 0.0, 0.0] for i in range(6)], False),
            ("collinear_6_vac", ["Cu"] * 6, [[2.5 * i, 0.0, 0.0] for i in range(6)], True),
        ]
        for label, syms, coords, inc_vac in cases:
            with self.subTest(case=label):
                cl = Cluster(syms, np.asarray(coords, dtype=np.float64))
                pts, rads = surface.find_void_candidates(cl, include_surface_vacuum=inc_vac)
                self.assertEqual(pts.shape, (0, 3))
                self.assertEqual(rads.shape, (0,))

    def test_optimize_empty_spheres_mode_a_parity_and_seed_determinism(self) -> None:
        from taris.optimize import evaluate_muffin_tin_loss, optimize_empty_spheres

        # Open Si-like tetrahedral pocket so voids exist while keeping runtime small
        cl = Cluster(
            ["Si"] * 6,
            np.array(
                [
                    [0.0, 0.0, 0.0],
                    [2.35, 0.0, 0.0],
                    [0.0, 2.35, 0.0],
                    [0.0, 0.0, 2.35],
                    [2.35, 2.35, 0.0],
                    [2.35, 0.0, 2.35],
                ],
                dtype=np.float64,
            ),
        )
        weights = (1.0, 0.8, 0.3, 0.25)
        r1 = optimize_empty_spheres(
            cl, level="2p", xc="hl", n_init=2, n_iter=1, max_empty_spheres=4, loss_weights=weights, seed=17
        )
        r2 = optimize_empty_spheres(
            cl, level="2p", xc="hl", n_init=2, n_iter=1, max_empty_spheres=4, loss_weights=weights, seed=17
        )

        # Seed determinism
        self.assertEqual(r1.best_params, r2.best_params)
        self.assertEqual(r1.best_loss, r2.best_loss)
        self.assertEqual([h["loss"] for h in r1.history], [h["loss"] for h in r2.history])

        # Exact recomputed Mode A loss parity
        mt_best = build_muffintin(r1.best_cluster, xc="hl")
        recomp = evaluate_muffin_tin_loss(r1.best_cluster, mt_best, weights=weights)
        self.assertAlmostEqual(r1.best_loss, recomp["loss"], places=12)
        self.assertAlmostEqual(
            r1.best_metrics["interstitial_std_ev"], recomp["interstitial_std_ev"], places=12
        )
        self.assertAlmostEqual(
            r1.best_metrics["interstitial_frac"], recomp["interstitial_frac"], places=12
        )

    def test_optimize_empty_spheres_mode_b_rejects_non_finite_callback(self) -> None:
        from taris.optimize import optimize_empty_spheres

        cl = Cluster(["Cu"] * 4, [[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0], [0, 0, 2.5]])
        for bad_val in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(callback_value=bad_val):
                with self.assertRaises(ValueError):
                    optimize_empty_spheres(
                        cl,
                        n_init=2,
                        n_iter=1,
                        max_empty_spheres=2,
                        energies_ev=[100.0],
                        callback=lambda _cl, _p, _r, v=bad_val: v,
                    )


@unittest.skipUnless(_HAS_MPL and _HAS_SCIPY, "matplotlib and SciPy required")
class TestVizEdgeCases(unittest.TestCase):
    def tearDown(self) -> None:
        from taris import viz

        viz.reset()

    def test_single_atom_renders_and_exports_without_error(self) -> None:
        from taris import viz

        cl1 = Cluster(["Cu"], [[0.0, 0.0, 0.0]])
        rgb = viz.render_cluster_image(cl1, view="3d", size=64, ssaa=1, draw_triad=False, draw_scalebar=False)
        self.assertEqual(rgb.shape, (64, 64, 3))
        self.assertEqual(rgb.dtype, np.uint8)
        self.assertTrue(np.any(rgb < 250))

        fig, axes = viz.plot_cluster(cl1, views=("3d",), render_size=64, show=False)
        self.assertEqual(len(axes), 1)
        self.assertIsNotNone(fig)

        with tempfile.TemporaryDirectory() as td:
            pov = viz.export_povray(cl1, pathlib.Path(td) / "one.pov")
            pov_txt = pov.read_text(encoding="utf-8")
            self.assertEqual(pov_txt.count("sphere {"), 1)
            html = viz.view_cluster(cl1, backend="html", save_html=pathlib.Path(td) / "one.html", open_browser=False)
            self.assertTrue(html.is_file())
            self.assertIn("Taris 3D Studio Viewer", html.read_text(encoding="utf-8"))

    def test_plot_potentials_zero_energy_and_so_tmatrix_minus_curves(self) -> None:
        from taris import viz

        cl = Cluster(["Au", "Cu"], [[0.0, 0.0, 0.0], [2.6, 0.0, 0.0]])
        res_1 = taris.Calculator(relativity="so", cache=False).calculate(cl, [100.0], level="2p3/2")
        res_2 = taris.Calculator(relativity="so", cache=False).calculate(cl, [100.0, 200.0], level="2p3/2")

        # energy_ev=0.0 must not fall back to default 100.0 eV
        _fig_p, (ax1_p, _ax2_p) = viz.plot_potentials(res_1.muffintin, energy_ev=0.0, show=False)
        self.assertIn("0.0 eV", ax1_p.get_title())
        self.assertGreater(len(ax1_p.lines), 0)

        # Single-energy SO: bars + phase curves for both j=l+1/2 and j=l-1/2
        _fig_1, (ax1_1, ax2_1) = viz.plot_tmatrix(res_1, proto_idx=0, show=False)
        leg1 = [t.get_text() for t in ax1_1.get_legend().get_texts()]
        leg2 = [t.get_text() for t in ax2_1.get_legend().get_texts()]
        self.assertEqual(leg1, ["j=l+1/2", "j=l-1/2"])
        self.assertEqual(leg2, ["j=l+1/2", "j=l-1/2"])
        ent = res_1.tmatrix.table[0][0]
        np.testing.assert_allclose(ax2_1.lines[0].get_ydata(), np.real(ent.delta[: ent.lmax_used + 1]))
        np.testing.assert_allclose(ax2_1.lines[1].get_ydata(), np.real(ent.delta_minus[: ent.lmax_used + 1]))

        # Multi-energy SO: dispersion lines include (-) spin-orbit branch for l >= 1
        _fig_2, (ax1_2, _ax2_2) = viz.plot_tmatrix(res_2, proto_idx=0, l_values=(0, 1, 2), show=False)
        labels_2 = [line.get_label() for line in ax1_2.lines]
        self.assertIn("l=1 (+)", labels_2)
        self.assertIn("l=1 (-)", labels_2)
        self.assertIn("l=2 (-)", labels_2)
        self.assertNotIn("l=0 (-)", labels_2)

    def test_env_precedence_and_disabled_context_exception_safety(self) -> None:
        from taris import viz

        matrix = [
            (None, None, True),
            ("1", "1", False),
            ("true", "1", False),
            ("0", "0", False),
            ("0", "1", True),
            ("invalid", "0", False),
            ("invalid", "1", True),
            ("invalid", None, True),
        ]
        for no_viz, yes_viz, expected in matrix:
            with self.subTest(TARIS_NO_VIZ=no_viz, TARIS_VIZ=yes_viz):
                env: dict[str, str] = {}
                if no_viz is not None:
                    env["TARIS_NO_VIZ"] = no_viz
                if yes_viz is not None:
                    env["TARIS_VIZ"] = yes_viz
                with mock.patch.dict(os.environ, env, clear=True):
                    viz.reset()
                    self.assertIs(viz.is_enabled(), expected)

        # Explicit override beats env until reset()
        with mock.patch.dict(os.environ, {"TARIS_NO_VIZ": "1"}, clear=True):
            viz.reset()
            self.assertFalse(viz.is_enabled())
            viz.enable()
            self.assertTrue(viz.is_enabled())
            viz.reset()
            self.assertFalse(viz.is_enabled())

        # Exception safety of disabled() from both env-driven and explicit-enabled states
        with mock.patch.dict(os.environ, {"TARIS_NO_VIZ": "0", "TARIS_VIZ": "1"}, clear=True):
            viz.reset()
            with self.assertRaisesRegex(RuntimeError, "boom"):
                with viz.disabled():
                    self.assertFalse(viz.is_enabled())
                    raise RuntimeError("boom")
            self.assertTrue(viz.is_enabled())

            viz.enable()
            with self.assertRaisesRegex(RuntimeError, "inner"):
                with viz.disabled():
                    self.assertFalse(viz.is_enabled())
                    with viz.enabled():
                        self.assertTrue(viz.is_enabled())
                        raise RuntimeError("inner")
            self.assertTrue(viz.is_enabled())


@unittest.skipUnless(_HAS_TEXTUAL and _HAS_ASE and _HAS_SCIPY, "textual, ASE, and SciPy required")
class TestTuiContractsAndSubprocessExport(unittest.TestCase):
    def test_energy_parser_rejects_malformed_specs(self) -> None:
        from taris.tui.app import parse_energy_spec

        for bad in ("", "   ", "0", "-10", "100,nan", "100,inf", "10:20", "10:50:0", "abc"):
            with self.subTest(spec=bad):
                with self.assertRaises(ValueError):
                    parse_energy_spec(bad)

    def test_malformed_widget_inputs_survive_and_bo_kpi_reports_emt(self) -> None:
        from textual.widgets import Input, Static
        from taris.optimize import EmptySphereOptResult
        from taris.tui.app import TarisTUI

        async def _scenario() -> None:
            with mock.patch.dict(os.environ, {"TARIS_NO_VIZ": "1"}):
                app = TarisTUI(initial_preset="Diamond Si")
                async with app.run_test(size=(136, 90)) as pilot:
                    for _ in range(100):
                        if app.cluster is not None:
                            break
                        await pilot.pause(0.05)
                    self.assertIsNotNone(app.cluster)

                    # Inject malformed values across sidebar, builder, and mod-op inputs
                    bad_inputs = {
                        "#inp-energies": "not-an-energy",
                        "#inp-overlap": "abc",
                        "#inp-chf": "xyz",
                        "#inp-v0shift": "??",
                        "#inp-s02": "bad",
                        "#inp-bo-max": "nope",
                        "#b-facet": "0,0,0",
                        "#b-radius": "rad",
                        "#b-layers": "lay",
                        "#b-vac": "vac",
                        "#b-depth": "dep",
                        "#b-cone": "cone",
                        "#b-a": "aaa",
                        "#b-c": "ccc",
                        "#op-ads-h": "high",
                        "#op-ads-ang": "bad,ang",
                        "#op-mv-vec": "1,2",
                        "#op-def-shell": "sh",
                        "#op-rel-lay": "l",
                        "#op-rel-dz": "dz",
                        "#op-rel-dr": "dr",
                        "#op-es-rmin": "rmin",
                    }
                    for wid, val in bad_inputs.items():
                        app.query_one(wid, Input).value = val

                    # Trigger all builder / op buttons and tab switches; none may crash the app
                    for bid in (
                        "#btn-build",
                        "#btn-add-ads",
                        "#btn-mv-ads",
                        "#btn-add-def",
                        "#btn-add-rel",
                        "#btn-add-es",
                    ):
                        await pilot.click(bid)
                    await pilot.pause(0.05)
                    self.assertEqual(len(app.mod_ops), 0)
                    st = app.read_state()
                    self.assertEqual(st.overlap, 0.0)
                    self.assertEqual(st.bo_max_es, 10)
                    for key in ("2", "3", "4", "5", "1"):
                        await pilot.press(key)
                        await pilot.pause(0.02)

                    # Real EmptySphereOptResult contract: #bo-kpi reports interstitial_std_ev, NOT loss
                    bo_res = EmptySphereOptResult(
                        best_cluster=app.cluster,
                        best_params={"r_min": 0.62, "es_overlap": 0.08},
                        best_loss=1.23,
                        baseline_loss=4.56,
                        baseline_metrics={"interstitial_std_ev": 9.87, "interstitial_frac": 0.42},
                        best_metrics={"interstitial_std_ev": 3.21, "interstitial_frac": 0.11},
                        history=[
                            {"loss": 4.56, "interstitial_std_ev": 9.87},
                            {"loss": 1.23, "interstitial_std_ev": 3.21},
                        ],
                    )
                    app.last_bo_result = bo_res
                    app._populate_bo_view()
                    kpi_text = str(app.query_one("#bo-kpi", Static).render())
                    self.assertIn("E_MT:", kpi_text)
                    self.assertIn("9.87", kpi_text)
                    self.assertIn("3.21", kpi_text)
                    self.assertNotIn("4.56", kpi_text)
                    self.assertNotIn("1.23", kpi_text)

        asyncio.run(_scenario())

    def test_exported_reproducible_scripts_execute_in_subprocess(self) -> None:
        from taris.tui.app import TUIState, generate_reproducible_script
        from taris.tui.builder import PRESET_SPECS, ModOp

        cu_spec, cu_ops = PRESET_SPECS["Cu(111)+O Hemisphere"]
        cu_spec = replace(cu_spec, radius_ang=3.8)
        si_spec, si_ops = PRESET_SPECS["Si(001) Hemisphere"]
        si_spec = replace(si_spec, radius_ang=4.2)
        si_ops = list(si_ops) + [
            ModOp(
                "voronoi_es",
                {"r_min": 0.6, "es_overlap": 0.08, "at_overlap": 0.04, "max_empty_spheres": 4},
            )
        ]

        configs = [
            (
                "cu_preset.py",
                generate_reproducible_script(
                    TUIState(structure_preset="Cu(111)+O Hemisphere", energy_spec="120", xc="hl"),
                    builder_spec=cu_spec,
                    mod_ops=cu_ops,
                    has_es=False,
                ),
            ),
            (
                "si_voronoi_overlap.py",
                generate_reproducible_script(
                    TUIState(
                        structure_preset="Diamond Si",
                        energy_spec="150",
                        xc="dh_complex",
                        overlap=0.05,
                        bo_max_es=4,
                        bo_n_init=2,
                        bo_n_iter=1,
                    ),
                    builder_spec=si_spec,
                    mod_ops=si_ops,
                    has_es=False,
                ),
            ),
        ]

        repo_root = pathlib.Path(__file__).resolve().parents[2]
        env = os.environ.copy()
        env["PYTHONPATH"] = str(repo_root / "python")
        env["TARIS_NO_VIZ"] = "1"

        with tempfile.TemporaryDirectory(prefix="taris_subproc_") as td:
            for fname, code in configs:
                with self.subTest(script=fname):
                    script_path = pathlib.Path(td) / fname
                    script_path.write_text(code, encoding="utf-8")
                    proc = subprocess.run(
                        [sys.executable, str(script_path)],
                        cwd=str(td),
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=30,
                    )
                    self.assertEqual(proc.returncode, 0, msg=f"stderr:\n{proc.stderr}\ncode:\n{code}")
                    self.assertIn("V0=", proc.stdout)
                    self.assertIn("l_max=", proc.stdout)


if __name__ == "__main__":
    unittest.main()
