"""Targeted regression tests for the Taris full-stack bug hunt fixes."""
from __future__ import annotations

import ctypes
import json
import math
import pathlib
import tempfile
import unittest
import zipfile
from unittest import mock

import numpy as np

import taris
from taris._lib import get_lib
from taris.cache import CacheConfig, TarisCache
from taris.config import TarisConfig
from taris.imfp import infer_tpp2m_material, tpp2m_imfp_angstrom
from taris.io import msspec as io_msspec
from taris.io import nomad as io_nomad
from taris.oracles import solve_custom_continuum
from taris import surface, viz
from taris.tui.app import parse_energy_spec, generate_reproducible_script, TUIState
from taris.tui.builder import BuilderSpec, ModOp, generate_builder_script_lines, parse_facet


class TestBugHuntCppAndGpu(unittest.TestCase):
    def test_spherical_and_complex_bessel_large_x(self) -> None:
        lib = get_lib()
        dp = ctypes.POINTER(ctypes.c_double)
        j, y, dj, dy = (np.zeros(6) for _ in range(4))
        rc = lib.taris_spherical_bessel_jy(
            35.0, 1, j.ctypes.data_as(dp), y.ctypes.data_as(dp), dj.ctypes.data_as(dp), dy.ctypes.data_as(dp)
        )
        self.assertEqual(rc, 0)
        j1_exact = math.sin(35.0) / 1225.0 - math.cos(35.0) / 35.0
        self.assertAlmostEqual(j[1], j1_exact, delta=1e-12)

        jr, ji, yr, yi, djr, dji, dyr, dyi = (np.zeros(6) for _ in range(8))
        rc = lib.taris_complex_bessel_jy(
            500.0, 0.0, 5,
            jr.ctypes.data_as(dp), ji.ctypes.data_as(dp), yr.ctypes.data_as(dp), yi.ctypes.data_as(dp),
            djr.ctypes.data_as(dp), dji.ctypes.data_as(dp), dyr.ctypes.data_as(dp), dyi.ctypes.data_as(dp),
        )
        self.assertEqual(rc, 0)
        self.assertAlmostEqual(jr[0], math.sin(500.0) / 500.0, delta=1e-12)

        rc_big = lib.taris_complex_bessel_jy(
            1e10, 0.0, 1,
            jr.ctypes.data_as(dp), ji.ctypes.data_as(dp), yr.ctypes.data_as(dp), yi.ctypes.data_as(dp),
            djr.ctypes.data_as(dp), dji.ctypes.data_as(dp), dyr.ctypes.data_as(dp), dyi.ctypes.data_as(dp),
        )
        self.assertEqual(rc_big, 0)
        self.assertAlmostEqual(jr[0], math.sin(1e10) / 1e10, delta=1e-15)

    def test_dirac_hara_near_fermi_and_xc_nan_guard(self) -> None:
        lib = get_lib()
        re_out, im_out = ctypes.c_double(), ctypes.c_double()
        lib.taris_eval_xc(1, 0.1, 3.6832e-5, 0.7, ctypes.byref(re_out), ctypes.byref(im_out))
        alpha_hl = (4.0 / (9.0 * math.pi)) ** (1.0 / 3.0)
        kf = 1.0 / (alpha_hl * 0.1)
        eta = math.sqrt(1.0 + 3.6832e-5 / (kf * kf))
        d = eta - 1.0
        v_exact = -(4.0 * kf / math.pi) * (0.5 + 0.5 * d * math.log(0.5 * d))
        self.assertAlmostEqual(re_out.value, v_exact, delta=1e-8)

        lib.taris_eval_xc(4, float("nan"), 1.0, 0.7, ctypes.byref(re_out), ctypes.byref(im_out))
        self.assertTrue(math.isnan(re_out.value) and math.isnan(im_out.value))

    def test_lowdin_uniform_grid_and_r_zero(self) -> None:
        lib = get_lib()
        dp = ctypes.POINTER(ctypes.c_double)
        r_src = np.linspace(0.05, 10.0, 200)
        f_src = -2.0 * np.exp(-r_src) / r_src
        r_dst = np.array([0.0, 1.0])
        out = np.zeros_like(r_dst)
        lib.taris_lowdin_average(
            len(r_src), r_src.ctypes.data_as(dp), f_src.ctypes.data_as(dp),
            3.0, len(r_dst), r_dst.ctypes.data_as(dp), 0, out.ctypes.data_as(dp),
        )
        self.assertAlmostEqual(out[0], -2.0 * math.exp(-3.0) / 3.0, delta=1e-4)
        exact_1 = -(math.exp(-2.0) - math.exp(-4.0)) / 3.0
        self.assertAlmostEqual(out[1], exact_1, delta=5e-4)

    def test_invalid_inputs_and_abi_validation(self) -> None:
        lib = get_lib()
        err = ctypes.c_int(0)
        # NaN alpha_xalpha / ionicity / core_hole_fraction rejected
        self.assertFalse(lib.taris_solve_atom_ex(29, None, 1.0, 1, 0.0, 1, float("nan"), ctypes.byref(err)))
        self.assertNotEqual(err.value, 0)
        self.assertFalse(lib.taris_solve_atom_ex(29, None, 1.0, 1, float("-inf"), 1, 0.7, ctypes.byref(err)))
        self.assertNotEqual(err.value, 0)
        # Invalid enum rejected
        z = (ctypes.c_int * 1)(29)
        zero_d = (ctypes.c_double * 1)(0.0)
        is_abs = (ctypes.c_int * 1)(1)
        ch = (ctypes.c_char_p * 1)(None)
        self.assertFalse(
            lib.taris_build_muffintin_v2(
                1, z, zero_d, zero_d, zero_d, is_abs, None, None, ch, None, None, None,
                99, 0, 0.0, 1.0, 0.7, 1, 1e-3, 0, 0, None, ctypes.byref(err)
            )
        )
        self.assertNotEqual(err.value, 0)

        # Invalid radial SO label rejected
        cl = taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]])
        mt = taris.build_muffintin(cl, xc="hl")
        tm = taris.compute_tmatrix(mt, [100.0])
        with self.assertRaises(RuntimeError):
            taris.compute_radial_integrals(mt, tm, level="1s7/2")

        # Custom continuum bound_q shape & non-monotonic r
        r = np.geomspace(0.01, 2.0, 16)
        v = -2.0 / r
        with self.assertRaises(ValueError):
            solve_custom_continuum(r, v, bound_p=np.zeros_like(r), bound_q=np.zeros(5), rad_l_target=1, lmax=2)
        r_bad = r.copy()
        r_bad[4], r_bad[5] = r_bad[5], r_bad[4]
        with self.assertRaises(RuntimeError):
            solve_custom_continuum(r_bad, v, lmax=2)

    @unittest.skipUnless(taris.gpu_available(), "CUDA GPU not available")
    def test_gpu_so_l64_lowdin_cusp_and_mixed_promote(self) -> None:
        cl_w = taris.Cluster(["W", "W"], [[0, 0, 0], [2.74, 0, 0]])
        rc = taris.Calculator(xc="hl", relativity="so", lmax_mode="imposed", imposed_lmax=64, max_tl=64, backend="cpu", cache=False).calculate(cl_w, [500.0])
        rg = taris.Calculator(xc="hl", relativity="so", lmax_mode="imposed", imposed_lmax=64, max_tl=64, backend="gpu", precision="fp64", cache=False).calculate(cl_w, [500.0])
        self.assertLess(abs(rg.tmatrix.table[0][0].t_minus[64] - rc.tmatrix.table[0][0].t_minus[64]), 1e-12)

        cl_cu = surface.carve_surface_cluster(
            surface.make_surface_slab("Cu", (1, 1, 1), 5, repeat=(3, 3, 1)), radius=4.8, as_cluster=True
        )
        mtc = taris.build_muffintin(cl_cu, xc="hl", backend="cpu", use_prototypes=False)
        mtg = taris.build_muffintin(cl_cu, xc="hl", backend="gpu", precision="fp64", use_prototypes=False)
        max_dvc = max(
            float(np.max(np.abs(pc.v_coul_ry[pc.r_bohr <= pc.r_mt_bohr] - pg.v_coul_ry[pc.r_bohr <= pc.r_mt_bohr])))
            for pc, pg in zip(mtc.prototypes, mtg.prototypes)
        )
        self.assertLess(max_dvc, 1e-5)

        cl_au = taris.Cluster(["Au", "Au"], [[0, 0, 0], [2.88, 0, 0]])
        mt_au = taris.build_muffintin(cl_au, xc="hl", backend="cpu")
        t_cpu = taris.compute_tmatrix(mt_au, [50.0], relativity="so", lmax_mode="imposed", imposed_lmax=20, max_tl=20, backend="cpu")
        t_mix = taris.compute_tmatrix(mt_au, [50.0], relativity="so", lmax_mode="imposed", imposed_lmax=20, max_tl=20, backend="gpu", precision="mixed", l_promote_cutoff=0)
        self.assertEqual(t_mix.telemetry["promoted_l_count"], 2 * (2 * 20 + 1))
        self.assertLess(float(np.max(np.abs(t_mix.table[0][0].t - t_cpu.table[0][0].t))), 1e-12)


class TestBugHuntPythonAndIO(unittest.TestCase):
    def test_l3_cache_delta_minus_relax_hole_and_corruption(self) -> None:
        cl = taris.Cluster(["Au", "Cu"], [[0, 0, 0], [2.5, 0, 0]])
        with tempfile.TemporaryDirectory() as td:
            cache = TarisCache(CacheConfig(disk_dir=td))
            c_so = taris.Calculator(relativity="so", cache=cache)
            r1 = c_so.calculate(cl, [100.0, 200.0], level="2p3/2")
            r2 = c_so.calculate(cl, [100.0, 200.0], level="2p3/2")
            np.testing.assert_allclose(r2.tmatrix.table[0][0].delta_minus, r1.tmatrix.table[0][0].delta_minus, atol=1e-14)
            self.assertFalse(r2.tmatrix.table[0][0].delta_minus is r2.tmatrix.table[0][0].delta)

            # charge_relaxation=False must differ and not hit True cache
            r_true = taris.Calculator(charge_relaxation=True, cache=cache).calculate(cl, [100.0], level="2p")
            r_false = taris.Calculator(charge_relaxation=False, cache=cache).calculate(cl, [100.0], level="2p")
            self.assertGreater(float(np.max(np.abs(r_true.tmatrix.table[0][0].t - r_false.tmatrix.table[0][0].t))), 1e-3)

            # Explicit core_hole_fraction=1.0 overrides cluster 0.5; default preserves 0.5
            cl_half = taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]], core_hole_fraction=np.array([0.5, 1.0]))
            r_keep = taris.Calculator(cache=False).calculate(cl_half, [100.0], level="2p")
            self.assertAlmostEqual(float(r_keep.cluster.core_hole_fraction[0]), 0.5)
            r_one = taris.Calculator(core_hole_fraction=1.0, cache=False).calculate(cl_half, [100.0], level="2p")
            self.assertAlmostEqual(float(r_one.cluster.core_hole_fraction[0]), 1.0)

            # LEED clears pre-existing core_hole_labels
            cl_hole = taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]], core_hole_labels=["2p", None])
            r_leed = taris.Calculator(spectroscopy="LEED", cache=False).calculate(cl_hole, [100.0])
            self.assertTrue(all(h is None for h in r_leed.cluster.core_hole_labels))

            # Corrupt .npz treated as miss and overwritten
            npz_files = list(pathlib.Path(td).glob("taris_*.npz"))
            self.assertTrue(npz_files)
            np.savez_compressed(npz_files[0], bogus=np.array([1, 2, 3]))
            r_recover = c_so.calculate(cl, [100.0, 200.0], level="2p3/2")
            np.testing.assert_allclose(r_recover.tmatrix.table[0][0].t, r1.tmatrix.table[0][0].t, atol=1e-14)

            # .tmp.npz ignored in stats
            (pathlib.Path(td) / "taris_leftover.npz.tmp.npz").write_bytes(b"xx")
            st = cache.stats()
            self.assertEqual(st["l3_entries"], len([p for p in pathlib.Path(td).glob("taris_*.npz") if not p.name.endswith(".tmp.npz")]))

    def test_imfp_ndarray_and_callable_cache(self) -> None:
        cl = taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]])
        with tempfile.TemporaryDirectory() as td:
            cache = TarisCache(CacheConfig(disk_dir=td))
            c_arr = taris.Calculator(imfp=np.array([5.0, 6.0]), cache=cache)
            _ = c_arr.calculate(cl, [100.0, 200.0])
            self.assertIn("5.0", c_arr.config.to_json())

            box = [3.0]
            fn = lambda e: np.full_like(e, box[0], dtype=np.float64)
            c_fn = taris.Calculator(imfp=fn, cache=cache)
            r_a = c_fn.calculate(cl, [100.0, 200.0])
            box[0] = 20.0
            r_b = c_fn.calculate(cl, [100.0, 200.0])
            self.assertAlmostEqual(float(r_a.tmatrix.imfp_angstrom[0]), 3.0, delta=1e-2)
            self.assertAlmostEqual(float(r_b.tmatrix.imfp_angstrom[0]), 20.0, delta=1e-2)

    def test_cluster_validation_from_structure_and_io(self) -> None:
        with self.assertRaises(ValueError):
            taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]], ionicity=np.array([0.0]))
        cl = taris.Cluster(["Cu", "Cu"], [[0, 0, 0], [2.5, 0, 0]])
        cl2 = taris.Cluster.from_structure(cl, absorber_index=1, core_hole_label="1s", charge_relaxation=False, core_hole_fraction=0.5)
        self.assertEqual(cl2.absorber_index, 1)
        self.assertEqual(cl2.core_hole_labels[1], "1s")
        self.assertEqual(int(cl2.charge_relaxation[1]), 0)
        self.assertAlmostEqual(float(cl2.core_hole_fraction[1]), 0.5)

        self.assertEqual(infer_tpp2m_material(["Cu", "X"]), "Cu")
        with self.assertRaises(ValueError):
            tpp2m_imfp_angstrom([100.0], rho_g_cm3=0.0, n_valence=11.0, molar_mass=63.5)

        with self.assertRaises(FileNotFoundError):
            TarisConfig.from_json("/tmp/nonexistent_taris_cfg_12345.json")
        self.assertIsInstance(TarisConfig.from_dict({"potential": None}), TarisConfig)

        with tempfile.TemporaryDirectory() as td:
            # Z >= 100 cluster.clu round-trip
            p_clu = pathlib.Path(td) / "cluster.clu"
            io_msspec.write_cluster_clu(p_clu, [[0, 0, 0], [3, 0, 0]], [1, 2], symbols=["Fm", "Cu"], atomic_numbers=[100, 29])
            pos, proto, _ = io_msspec.read_cluster_clu(p_clu)
            np.testing.assert_allclose(pos[1], [3.0, 0.0, 0.0], atol=1e-4)
            np.testing.assert_array_equal(proto, [1, 2])

            # export_msspec omits missing files; export_edac validates comp
            res = taris.Calculator(spectroscopy="LEED", cache=False).calculate(cl, [100.0])
            ex = res.export_msspec(td, write_cluster=False)
            self.assertNotIn("tmatrix.rad", ex)
            self.assertNotIn("cluster.clu", ex)
            self.assertTrue(all(p.is_file() for p in ex.values()))
            with self.assertRaises(ValueError):
                res.export_edac(td, comp="phases")

    def test_nomad_archive_and_timeout(self) -> None:
        cl = surface.carve_surface_cluster(
            surface.make_surface_slab("Cu", (1, 1, 1), 4, repeat=(2, 2, 1)), radius=4.0, as_cluster=True
        )
        res = taris.Calculator(spectroscopy="XAS", core_hole_fraction=0.5, cache=False).calculate(cl, [100.0, 200.0], level="1s")
        arch = io_nomad.result_to_nomad_archive(res)["data"]
        self.assertEqual(arch["radial_integrals"]["e1_abs_lminus"], [0.0, 0.0])
        self.assertGreater(arch["radial_integrals"]["e1_abs_lplus"][0], 1e-5)
        self.assertAlmostEqual(arch["inputs"]["core_hole_fraction"], 0.5)
        desc = json.loads(arch["ml_descriptors"]["descriptors_json"])
        self.assertAlmostEqual(arch["ml_descriptors"]["z_exposure"], desc["surface_exposure"])

        with tempfile.TemporaryDirectory() as td:
            zp = pathlib.Path(td) / "u.zip"
            zp.write_bytes(b"zip")
            with mock.patch.object(io_nomad, "_http_json", return_value={"upload_id": "u1", "data": {"process_running": True, "process_status": "RUNNING"}}):
                with self.assertRaises(TimeoutError):
                    io_nomad.upload_to_nomad(zp, token="tok", publish=True, wait=True, timeout_s=0.1, poll_interval_s=0.05)

        bundle = pathlib.Path(__file__).resolve().parents[2] / "benchmarks" / "taris_nomad_showcase.zip"
        if bundle.is_file():
            with zipfile.ZipFile(bundle) as zf:
                cu_xas = json.loads(zf.read("cu111_1s_xas.archive.json"))["data"]
                self.assertEqual(max(cu_xas["radial_integrals"]["e1_abs_lminus"]), 0.0)
                self.assertGreater(max(cu_xas["radial_integrals"]["e1_abs_lplus"]), 1e-4)


class TestBugHuntEcoAndTUI(unittest.TestCase):
    def test_surface_adsorbate_ase_es_and_planar_voids(self) -> None:
        import ase

        slab = surface.make_surface_slab("Cu", (1, 1, 1), 4, repeat=(2, 2, 1))
        co = surface.place_adsorbate(slab, "CO", site="ontop", height_angstrom=2.0, absorber_on_adsorbate=True)
        self.assertEqual(co.get_chemical_symbols()[co.info["taris_absorber_index"]], "C")

        atoms_es = ase.Atoms(
            ["X", "Cu", "Cu", "Cu", "Cu", "Cu"],
            positions=[[0, 0, 0], [1, 1, 1], [3, 1, 1], [1, 3, 1], [1, 1, 3], [3, 3, 3]],
        )
        atoms_es.info["taris_absorber_index"] = 5
        out = surface.add_empty_spheres(atoms_es, r_min=0.4)
        self.assertEqual(out.info["taris_absorber_index"], 4)

        planar = ase.Atoms("Cu4", positions=[[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0], [2.5, 2.5, 0]])
        pts, rads = surface.find_void_candidates(planar)
        self.assertEqual(pts.shape, (0, 3))
        self.assertEqual(rads.shape, (0,))

        # Skewed 2D cell carving
        skew = ase.Atoms("Cu", positions=[[0, 0, 0]], cell=[[3.0, 0, 0], [5.0, 0.6, 0], [0, 0, 0]], pbc=[True, True, False])
        cl_skew = surface.carve_surface_cluster(skew, radius=2.5, shape="sphere", as_cluster=True)
        self.assertEqual(cl_skew.n_atoms, 11)

        # Preserve taris_core_hole_fraction during carving
        slab.arrays["taris_core_hole_fraction"] = np.full(len(slab), 0.5)
        cl_chf = surface.carve_surface_cluster(slab, radius=4.0, as_cluster=True)
        self.assertIsNotNone(cl_chf.core_hole_fraction)
        self.assertAlmostEqual(float(cl_chf.core_hole_fraction[0]), 0.5)

        # Re-sort precomputed candidates after at_overlap recompute
        base = taris.Cluster(["H", "Cu", "Cu", "Cu", "Cu", "Cu"], [[0, 0, 0], [0.8, 0, 0], [4, 0, 0], [4, 3.5, 0], [4, 0, 3.5], [7, 0, 0]])
        cand = (np.array([[1.45, 0, 0], [5.5, 1.5, 1.5]]), np.array([0.85, 0.80]))
        aug = surface.add_empty_spheres(base, r_min=0.1, at_overlap=0.25, max_empty_spheres=1, candidates=cand)
        np.testing.assert_allclose(aug.positions_angstrom[-1], [5.5, 1.5, 1.5])

    def test_optimize_viz_and_tui_helpers(self) -> None:
        cl4 = taris.Cluster(
            ["Si"] * 4,
            [[0, 0, 0], [2.35, 0, 0], [0, 2.35, 0], [0, 0, 2.35]],
            overlap_override=np.array([0.05, 0.05, 0.05, 0.05]),
        )
        bo = taris.optimize_empty_spheres(cl4, level="2p", n_init=2, n_iter=0, max_empty_spheres=4)
        self.assertIsNotNone(bo.best_cluster.overlap_override)
        with self.assertRaises(ValueError):
            taris.optimize_empty_spheres(cl4, n_init=2, n_iter=1, callback=lambda *a: float("nan"))

        mt = taris.build_muffintin(cl4, xc="hl")
        fig, (ax1, _ax2) = viz.plot_potentials(mt, energy_ev=0.0, show=False)
        self.assertIn("0.0 eV", ax1.get_title())
        with mock.patch.dict("os.environ", {"TARIS_NO_VIZ": "0", "TARIS_VIZ": "0"}):
            self.assertFalse(viz.is_enabled())

        with self.assertRaises(ValueError):
            parse_facet("000")
        with self.assertRaises(ValueError):
            parse_energy_spec("100,nan")

        script = "\n".join(
            generate_builder_script_lines(
                BuilderSpec(),
                [ModOp("voronoi_es", {"r_min": 0.55, "es_overlap": 0.1, "at_overlap": 0.05, "max_empty_spheres": 4})],
            )
        )
        self.assertIn("es_overlap=0.100", script)
        self.assertIn("at_overlap=0.050", script)

        full_py = generate_reproducible_script(TUIState(xc="dh_complex", relativity="sr"), has_es=True)
        self.assertIn("xc='dh_complex'", full_py)
        self.assertIn("relativity='sr'", full_py)


if __name__ == "__main__":
    unittest.main()
