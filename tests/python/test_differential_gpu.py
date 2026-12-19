"""Differential CPU-vs-GPU parity, precision-tier, arena-cycling, and concurrency tests."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
import pathlib
import subprocess
import sys
import unittest

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402

_PRECISIONS = ("fp64", "fp32", "mixed", "tensor_fp16")
_REL_MODES = ("nr", "sr", "so")
_XC_MODES = ("xalpha", "dh_real", "hl_real", "dh_complex", "hl")


def _expected_promoted_count(
    n_energies: int,
    n_prototypes: int,
    lmax: int,
    relativity: str,
    precision: str,
    l_promote_cutoff: int,
) -> int:
    if precision not in ("mixed", "tensor_fp16"):
        return 0
    cutoff = max(0, l_promote_cutoff)
    if relativity == "so":
        per_entry = (2 * lmax + 1) if cutoff == 0 else 2 * max(0, lmax - cutoff + 1)
    else:
        per_entry = max(0, lmax - cutoff + 1)
    return n_energies * n_prototypes * per_entry


def _tmatrix_max_diffs(
    tm_ref: taris.TMatrixResult,
    tm_got: taris.TMatrixResult,
    l_slice: slice = slice(None),
) -> tuple[float, float, float, float]:
    max_dt = 0.0
    max_dtm = 0.0
    max_dd = 0.0
    max_ddm = 0.0
    for ie in range(tm_ref.n_energies):
        for ip in range(tm_ref.n_prototypes):
            er = tm_ref.table[ie][ip]
            eg = tm_got.table[ie][ip]
            max_dt = max(max_dt, float(np.max(np.abs(er.t[l_slice] - eg.t[l_slice]))))
            max_dtm = max(max_dtm, float(np.max(np.abs(er.t_minus[l_slice] - eg.t_minus[l_slice]))))
            max_dd = max(max_dd, float(np.max(np.abs(er.delta[l_slice] - eg.delta[l_slice]))))
            max_ddm = max(
                max_ddm,
                float(np.max(np.abs(er.delta_minus[l_slice] - eg.delta_minus[l_slice]))),
            )
    return max_dt, max_dtm, max_dd, max_ddm


def _process_vram_mb() -> int | None:
    """Return current process CUDA memory in MiB via nvidia-smi, or None if unavailable."""
    pid = str(os.getpid())
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-compute-apps=pid,used_memory", "--format=csv,noheader,nounits"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=5,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    for line in out.splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) == 2 and parts[0] == pid:
            try:
                return int(parts[1])
            except ValueError:
                return None
    return None


@unittest.skipUnless(taris.gpu_available(), "CUDA GPU unavailable")
class TestDifferentialGpu(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.fcc_cu = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=3.7, core_hole_label="2p")
        cls.w_cluster = taris.make_fcc_cluster("W", 3.1652, radius_angstrom=3.5, core_hole_label="4f")
        cls.w_large = taris.make_fcc_cluster("W", 3.1652, radius_angstrom=5.5, core_hole_label="4f")
        cls.cu_tiny = taris.Cluster(
            symbols=["Cu", "Cu"],
            positions_angstrom=np.array([[0.0, 0.0, 0.0], [2.55, 0.0, 0.0]], dtype=np.float64),
            absorber_index=0,
        )

        rng = np.random.default_rng(42)
        dis_pos = np.array(
            [
                [0.0, 0.0, 0.0],
                [2.13, 0.14, -0.09],
                [-1.92, 1.45, 0.31],
                [0.42, -2.01, 1.18],
                [1.11, -0.78, -2.15],
            ],
            dtype=np.float64,
        ) + rng.uniform(-0.08, 0.08, size=(5, 3))
        cls.disordered = taris.Cluster(
            symbols=["Fe", "Cu", "Ni", "O", "Cu"],
            positions_angstrom=dis_pos,
            absorber_index=0,
            core_hole_labels=["2p", None, None, None, None],
        )

        d_close_ang = 0.30 * taris.BOHR_TO_ANGSTROM
        cls.close_pair = taris.Cluster(
            symbols=["Cu", "Cu", "O"],
            positions_angstrom=np.array(
                [[0.0, 0.0, 0.0], [d_close_ang, 0.0, 0.0], [2.2, 0.0, 0.0]],
                dtype=np.float64,
            ),
            absorber_index=0,
        )

        cls.es_cluster = taris.Cluster(
            symbols=["Cu", "Cu", "X", "Cu", "X"],
            positions_angstrom=np.array(
                [
                    [0.0, 0.0, 0.0],
                    [2.55, 0.0, 0.0],
                    [1.275, 1.275, 0.0],
                    [0.0, 2.55, 0.0],
                    [1.275, 0.0, 1.275],
                ],
                dtype=np.float64,
            ),
            absorber_index=0,
            core_hole_labels=["2p", None, None, None, None],
        )

        cls.mt_cu_by_xc = {
            xc: taris.build_muffintin(cls.fcc_cu, xc=xc, backend="cpu", precision="fp64")
            for xc in _XC_MODES
        }
        cls.mt_w_hl = taris.build_muffintin(cls.w_cluster, xc="hl", backend="cpu", precision="fp64")

    def test_muffintin_radial_and_interstitial_parity_across_clusters_and_precisions(self) -> None:
        clusters = [
            ("fcc_cu", self.fcc_cu),
            ("disordered", self.disordered),
            ("close_pair_0p30_bohr", self.close_pair),
            ("empty_sphere_z0", self.es_cluster),
        ]
        # fp64 v_rel allows 1e-6 because CPU uses 2-term Taylor below 0.025*d while GPU uses GL4 below 0.05*d.
        tolerances = {
            "fp64": (1e-12, 1e-6, 1e-11, 1e-7),
            "fp32": (5e-5, 5e-5, 1e-4, 2e-4),
            "mixed": (5e-5, 5e-5, 1e-4, 2e-4),
            "tensor_fp16": (5e-5, 5e-5, 1e-4, 2e-4),
        }
        for cname, cluster in clusters:
            mt_cpu = taris.build_muffintin(cluster, xc="hl", backend="cpu", precision="fp64")
            for prec in _PRECISIONS:
                dvcons_tol, vrel_tol, vcusp_tol, rhorel_tol = tolerances[prec]
                with self.subTest(cluster=cname, precision=prec):
                    mt_gpu = taris.build_muffintin(cluster, xc="hl", backend="gpu", precision=prec)
                    self.assertEqual(mt_gpu.telemetry["backend_used"], "gpu")
                    self.assertEqual(mt_gpu.telemetry["precision_used"], prec)
                    self.assertEqual(mt_cpu.n_prototypes, mt_gpu.n_prototypes)
                    self.assertLess(abs(mt_cpu.v_cons_ry - mt_gpu.v_cons_ry), dvcons_tol)

                    for pc, pg in zip(mt_cpu.prototypes, mt_gpu.prototypes):
                        mask = pc.r_bohr <= pc.r_mt_bohr
                        self.assertTrue(np.any(mask))
                        vc_c, vc_g = pc.v_coul_ry[mask], pg.v_coul_ry[mask]
                        rho_c, rho_g = pc.rho_rad[mask], pg.rho_rad[mask]
                        self.assertTrue(np.all(np.isfinite(vc_g)))
                        self.assertTrue(np.all(np.isfinite(rho_g)))

                        v_rel = np.abs(vc_c - vc_g) / np.maximum(np.abs(vc_c), 1.0)
                        rho_rel = np.abs(rho_c - rho_g) / np.maximum(np.abs(rho_c), 1.0)
                        self.assertLess(float(np.max(v_rel)), vrel_tol)
                        self.assertLess(float(np.max(v_rel[:16])), vcusp_tol)
                        self.assertLess(float(np.max(rho_rel)), rhorel_tol)

    def test_continuum_parity_across_relativity_and_all_five_xc_modes(self) -> None:
        energies = [80.0, 450.0]
        for xc in _XC_MODES:
            mt_cpu = self.mt_cu_by_xc[xc]
            for rel in _REL_MODES:
                with self.subTest(xc=xc, relativity=rel):
                    tm_cpu = taris.compute_tmatrix(
                        mt_cpu, energies, relativity=rel, backend="cpu", precision="fp64"
                    )
                    tm_gpu = taris.compute_tmatrix(
                        mt_cpu, energies, relativity=rel, backend="gpu", precision="fp64"
                    )
                    self.assertEqual(tm_gpu.telemetry["backend_used"], "gpu")
                    self.assertEqual(tm_gpu.telemetry["precision_used"], "fp64")
                    self.assertEqual(tm_gpu.telemetry["promoted_l_count"], 0)
                    max_dt, max_dtm, max_dd, max_ddm = _tmatrix_max_diffs(tm_cpu, tm_gpu)
                    self.assertLess(max_dt, 1e-12)
                    self.assertLess(max_dtm, 1e-12)
                    self.assertLess(max_dd, 1e-12)
                    self.assertLess(max_ddm, 1e-12)
                    self.assertLess(float(np.max(np.abs(tm_cpu.k_eff - tm_gpu.k_eff))), 1e-13)
                    self.assertLess(float(np.max(np.abs(tm_cpu.v0_ry - tm_gpu.v0_ry))), 1e-13)

    def test_continuum_options_parity_and_physical_effects(self) -> None:
        energies = [100.0, 400.0]
        base_cpu = taris.Calculator(
            relativity="so", xc="hl", backend="cpu", precision="fp64", cache=False
        ).calculate(self.fcc_cu, energies, level="2p")

        cases = [
            ("imfp_tpp2m", dict(relativity="sr", xc="hl", imfp="tpp2m")),
            ("v0_shift_pos", dict(relativity="so", xc="hl", v0_shift_ev=5.0)),
            ("v0_shift_neg", dict(relativity="sr", xc="dh_complex", v0_shift_ev=-4.0)),
            ("real_phases_only", dict(relativity="so", xc="hl", real_phases_only=True)),
            ("core_hole_half", dict(relativity="so", xc="hl", core_hole_fraction=0.5)),
        ]
        for label, opts in cases:
            with self.subTest(option=label):
                res_cpu = taris.Calculator(**opts, backend="cpu", precision="fp64", cache=False).calculate(
                    self.fcc_cu, energies, level="2p"
                )
                res_gpu = taris.Calculator(**opts, backend="gpu", precision="fp64", cache=False).calculate(
                    self.fcc_cu, energies, level="2p"
                )
                self.assertEqual(res_gpu.telemetry["mt_backend_used"], "gpu")
                self.assertEqual(res_gpu.telemetry["cont_backend_used"], "gpu")
                max_dt, max_dtm, max_dd, max_ddm = _tmatrix_max_diffs(res_cpu.tmatrix, res_gpu.tmatrix)
                self.assertLess(max_dt, 1e-7)
                self.assertLess(max_dtm, 1e-7)
                self.assertLess(max_dd, 1e-7)
                self.assertLess(max_ddm, 1e-7)
                self.assertLess(float(np.max(np.abs(res_cpu.tmatrix.k_eff - res_gpu.tmatrix.k_eff))), 1e-12)
                self.assertLess(float(np.max(np.abs(res_cpu.tmatrix.v0_ry - res_gpu.tmatrix.v0_ry))), 1e-12)

                if label == "real_phases_only":
                    for row in res_gpu.tmatrix.table:
                        for ent in row:
                            self.assertEqual(float(np.max(np.abs(np.imag(ent.delta)))), 0.0)
                            self.assertEqual(float(np.max(np.abs(np.imag(ent.delta_minus)))), 0.0)
                elif label == "imfp_tpp2m":
                    self.assertTrue(np.all(np.imag(res_gpu.tmatrix.k_eff) > 0.0))
                    self.assertGreater(float(np.max(np.abs(np.imag(res_gpu.tmatrix.table[0][0].delta)))), 0.0)
                elif label == "v0_shift_pos":
                    expected_shift = 5.0 * taris.EV_TO_RY
                    actual_shift = np.real(res_gpu.tmatrix.v0_ry - base_cpu.tmatrix.v0_ry)
                    np.testing.assert_allclose(actual_shift, expected_shift, atol=1e-12)
                elif label == "core_hole_half":
                    delta_diff, _, _, _ = _tmatrix_max_diffs(base_cpu.tmatrix, res_gpu.tmatrix)
                    self.assertGreater(delta_diff, 1e-3)

    def test_heavy_w_centrifugal_promotion_exact_count_and_fp64_accuracy(self) -> None:
        cutoff = 14
        configs = [
            ("sr", 20, [200.0, 1200.0]),
            ("so", 20, [200.0, 1200.0]),
            ("so", 64, [1500.0]),
        ]
        for rel, lmax, energies in configs:
            tm_cpu = taris.compute_tmatrix(
                self.mt_w_hl,
                energies,
                relativity=rel,
                lmax_mode="imposed",
                imposed_lmax=lmax,
                max_tl=lmax,
                backend="cpu",
                precision="fp64",
            )
            for prec in _PRECISIONS:
                with self.subTest(relativity=rel, lmax=lmax, precision=prec):
                    tm_gpu = taris.compute_tmatrix(
                        self.mt_w_hl,
                        energies,
                        relativity=rel,
                        lmax_mode="imposed",
                        imposed_lmax=lmax,
                        max_tl=lmax,
                        l_promote_cutoff=cutoff,
                        backend="gpu",
                        precision=prec,
                    )
                    expected_prom = _expected_promoted_count(
                        len(energies), self.mt_w_hl.n_prototypes, lmax, rel, prec, cutoff
                    )
                    self.assertEqual(tm_gpu.telemetry["promoted_l_count"], expected_prom)

                    ent0 = tm_gpu.table[0][0]
                    self.assertEqual(ent0.lmax_used, lmax)
                    if rel == "so":
                        n_ch = ent0.t.size + ent0.t_minus.size - 1
                        self.assertEqual(n_ch, 2 * lmax + 1)
                        self.assertEqual(ent0.t_minus[0], 0.0 + 0.0j)
                        self.assertEqual(ent0.delta_minus[0], 0.0 + 0.0j)

                    max_dt, max_dtm, max_dd, max_ddm = _tmatrix_max_diffs(tm_cpu, tm_gpu)
                    if prec == "fp64":
                        self.assertLess(max_dt, 1e-12)
                        self.assertLess(max_dtm, 1e-12)
                        self.assertLess(max_dd, 1e-12)
                        self.assertLess(max_ddm, 1e-12)
                    else:
                        self.assertLess(max_dt, 5e-5)
                        self.assertLess(max_dtm, 5e-5)

                    if prec in ("mixed", "tensor_fp16"):
                        hi_dt, hi_dtm, hi_dd, hi_ddm = _tmatrix_max_diffs(
                            tm_cpu, tm_gpu, l_slice=slice(cutoff, None)
                        )
                        self.assertLess(hi_dt, 1e-12)
                        self.assertLess(hi_dtm, 1e-12)
                        self.assertLess(hi_dd, 1e-12)
                        self.assertLess(hi_ddm, 1e-12)

    def test_device_arena_cycling_and_concurrent_gpu_stress_preserve_parity_and_vram(self) -> None:
        tiny_energies = [120.0]
        large_energies = [100.0, 300.0, 600.0, 900.0, 1200.0, 1500.0]

        mt_tiny_ref = taris.build_muffintin(self.cu_tiny, xc="hl", backend="cpu", precision="fp64")
        tm_tiny_ref = taris.compute_tmatrix(
            mt_tiny_ref,
            tiny_energies,
            relativity="nr",
            lmax_mode="imposed",
            imposed_lmax=4,
            max_tl=4,
            backend="cpu",
            precision="fp64",
        )
        mt_large_ref = taris.build_muffintin(self.w_large, xc="hl", backend="cpu", precision="fp64")
        tm_large_ref = taris.compute_tmatrix(
            mt_large_ref,
            large_energies,
            relativity="so",
            lmax_mode="imposed",
            imposed_lmax=64,
            max_tl=64,
            backend="cpu",
            precision="fp64",
        )

        # Warm up grow-only DeviceArena to its high-water mark before measuring leak delta.
        _ = taris.build_muffintin(self.w_large, xc="hl", backend="gpu", precision="fp64")
        warm_tm = taris.compute_tmatrix(
            mt_large_ref,
            large_energies,
            relativity="so",
            lmax_mode="imposed",
            imposed_lmax=64,
            max_tl=64,
            l_promote_cutoff=14,
            backend="gpu",
            precision="mixed",
        )
        warm_peak_mb = float(warm_tm.telemetry["peak_vram_mb"])
        vram_before = _process_vram_mb()

        # Cycle tiny -> large -> tiny -> large across alternating precisions and backends.
        cycle_plan = [
            ("tiny", "gpu", "fp64"),
            ("large", "gpu", "fp32"),
            ("tiny", "cpu", "fp64"),
            ("large", "gpu", "mixed"),
            ("tiny", "gpu", "tensor_fp16"),
            ("large", "gpu", "fp64"),
        ]
        for size_tag, backend, prec in cycle_plan:
            with self.subTest(phase="arena_cycle", size=size_tag, backend=backend, precision=prec):
                if size_tag == "tiny":
                    mt_g = taris.build_muffintin(self.cu_tiny, xc="hl", backend=backend, precision=prec)
                    tm_g = taris.compute_tmatrix(
                        mt_tiny_ref,
                        tiny_energies,
                        relativity="nr",
                        lmax_mode="imposed",
                        imposed_lmax=4,
                        max_tl=4,
                        backend=backend,
                        precision=prec,
                    )
                    max_dt, _, _, _ = _tmatrix_max_diffs(tm_tiny_ref, tm_g)
                else:
                    mt_g = taris.build_muffintin(self.w_large, xc="hl", backend=backend, precision=prec)
                    tm_g = taris.compute_tmatrix(
                        mt_large_ref,
                        large_energies,
                        relativity="so",
                        lmax_mode="imposed",
                        imposed_lmax=64,
                        max_tl=64,
                        l_promote_cutoff=14,
                        backend=backend,
                        precision=prec,
                    )
                    max_dt, _, _, _ = _tmatrix_max_diffs(tm_large_ref, tm_g)
                self.assertEqual(mt_g.telemetry["backend_used"], backend)
                self.assertEqual(tm_g.telemetry["backend_used"], backend)
                tol = 1e-12 if prec == "fp64" else 5e-5
                self.assertLess(max_dt, tol)
                if size_tag == "large" and prec == "mixed":
                    self.assertAlmostEqual(float(tm_g.telemetry["peak_vram_mb"]), warm_peak_mb, delta=0.5)

        # 4-thread concurrent GPU stress across distinct precisions, clusters, and relativity modes.
        w_ens, w_lmax = [200.0, 900.0], 20
        cu_ens, cu_lmax = [150.0, 600.0], 16
        tm_w_ref = taris.compute_tmatrix(
            self.mt_w_hl, w_ens, relativity="so", lmax_mode="imposed", imposed_lmax=w_lmax, max_tl=w_lmax,
            backend="cpu", precision="fp64",
        )
        tm_cu_ref = taris.compute_tmatrix(
            self.mt_cu_by_xc["hl"], cu_ens, relativity="sr", lmax_mode="imposed", imposed_lmax=cu_lmax, max_tl=cu_lmax,
            backend="cpu", precision="fp64",
        )

        def _worker(idx: int) -> tuple[str, float, float]:
            prec = _PRECISIONS[idx % len(_PRECISIONS)]
            if idx % 2 == 0:
                cluster, mt_ref, tm_ref, rel, ens, lmax = (
                    self.w_cluster, self.mt_w_hl, tm_w_ref, "so", w_ens, w_lmax
                )
            else:
                cluster, mt_ref, tm_ref, rel, ens, lmax = (
                    self.fcc_cu, self.mt_cu_by_xc["hl"], tm_cu_ref, "sr", cu_ens, cu_lmax
                )
            mt_g = taris.build_muffintin(cluster, xc="hl", backend="gpu", precision=prec)
            tm_g = taris.compute_tmatrix(
                mt_ref, ens, relativity=rel, lmax_mode="imposed", imposed_lmax=lmax, max_tl=lmax,
                backend="gpu", precision=prec,
            )
            max_dt, max_dtm, _, _ = _tmatrix_max_diffs(tm_ref, tm_g)
            self.assertEqual(mt_g.telemetry["backend_used"], "gpu")
            return prec, max_dt, max_dtm

        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(_worker, range(8)))
        for prec, max_dt, max_dtm in results:
            tol = 1e-12 if prec == "fp64" else 5e-5
            self.assertLess(max_dt, tol)
            self.assertLess(max_dtm, tol)

        vram_after = _process_vram_mb()
        if vram_before is not None and vram_after is not None:
            self.assertLessEqual(vram_after - vram_before, 32)


if __name__ == "__main__":
    unittest.main()
