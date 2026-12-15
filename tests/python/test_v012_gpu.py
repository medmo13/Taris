"""Unit and parity tests for v0.1.2 Consumer CUDA sm_86 GPU backend."""

from __future__ import annotations

import pathlib
import sys
import unittest

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402


class TestV012ConsumerGpu(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if not taris.gpu_available():
            raise unittest.SkipTest("CUDA GPU not available on this machine")
        cls.cu_cluster = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=5.2, core_hole_label="2p")
        cls.w_cluster = taris.make_fcc_cluster("W", 3.1652, radius_angstrom=4.8, core_hole_label="4f")

    def test_gpu_device_info_sm86(self) -> None:
        info = taris.gpu_device_info()
        self.assertTrue(info["available"])
        self.assertGreaterEqual(info["sm_major"], 8)
        self.assertGreater(info["vram_mb"], 1000.0)

    def test_gpu_fp64_exact_parity_all_modes(self) -> None:
        energies = [80.0, 400.0]
        for rel in ("nr", "sr", "so"):
            for xc in ("xalpha", "dh_real", "hl"):
                res_cpu = taris.Calculator(relativity=rel, xc=xc, backend="cpu", precision="fp64").calculate(
                    self.cu_cluster, energies, level="2p"
                )
                res_gpu = taris.Calculator(relativity=rel, xc=xc, backend="gpu", precision="fp64").calculate(
                    self.cu_cluster, energies, level="2p"
                )
                self.assertEqual(res_gpu.telemetry["mt_backend_used"], "gpu")
                self.assertEqual(res_gpu.telemetry["cont_backend_used"], "gpu")
                self.assertEqual(res_gpu.telemetry["precision_used"], "fp64")

                max_dt = 0.0
                for ie in range(len(energies)):
                    for ip in range(res_cpu.muffintin.n_prototypes):
                        t_c = res_cpu.tmatrix.get_t(ie, ip)
                        t_g = res_gpu.tmatrix.get_t(ie, ip)
                        n = min(t_c.size, t_g.size)
                        max_dt = max(max_dt, float(np.max(np.abs(t_c[:n] - t_g[:n]))))
                self.assertLess(max_dt, 1e-6, f"rel={rel}, xc={xc}: max |dt| = {max_dt}")

                e1_diff = float(np.max(np.abs(res_cpu.radial.e1 - res_gpu.radial.e1)))
                self.assertLess(e1_diff, 1e-6, f"rel={rel}, xc={xc}: E1 diff = {e1_diff}")

    def test_consumer_precisions_and_centrifugal_promotion(self) -> None:
        energies = [100.0, 1200.0]
        res_cpu = taris.Calculator(relativity="sr", xc="hl", backend="cpu", precision="fp64").calculate(
            self.cu_cluster, energies, level="2p"
        )
        thresholds = {
            "fp64": 1e-6,
            "fp32": 1e-3,
            "mixed": 1e-3,
            "tensor_fp16": 5e-3,
        }
        for prec, tol in thresholds.items():
            res_gpu = taris.Calculator(relativity="sr", xc="hl", backend="gpu", precision=prec).calculate(
                self.cu_cluster, energies, level="2p"
            )
            tel = res_gpu.telemetry
            self.assertEqual(tel["cont_backend_used"], "gpu")
            self.assertEqual(tel["precision_used"], prec)
            if prec in ("mixed", "tensor_fp16"):
                self.assertGreater(tel["promoted_l_count"], 0, f"{prec} should promote l>14 channels at 1200 eV")
            else:
                self.assertEqual(tel["promoted_l_count"], 0)

            max_dt = 0.0
            for ie in range(len(energies)):
                for ip in range(res_cpu.muffintin.n_prototypes):
                    tc = res_cpu.tmatrix.get_t(ie, ip)
                    tg = res_gpu.tmatrix.get_t(ie, ip)
                    self.assertTrue(np.all(np.isfinite(tg)))
                    n = min(tc.size, tg.size)
                    max_dt = max(max_dt, float(np.max(np.abs(tc[:n] - tg[:n]))))
            self.assertLess(max_dt, tol, f"prec={prec}: max |dt| = {max_dt} >= {tol}")

            e1_rel = float(np.max(np.abs(res_cpu.radial.e1 - res_gpu.radial.e1))) / max(
                float(np.max(np.abs(res_cpu.radial.e1))), 1e-12
            )
            self.assertLess(e1_rel, tol, f"prec={prec}: rel E1 err = {e1_rel}")

    def test_heavy_so_auto_and_determinism(self) -> None:
        # 4 prototypes * 5 energies = 20 >= 16 triggers AUTO on continuum
        energies = [150.0, 300.0, 500.0, 800.0, 1200.0]
        r1 = taris.Calculator(relativity="so", xc="hl", backend="auto", precision="mixed").calculate(
            self.w_cluster, energies, level="4f"
        )
        r2 = taris.Calculator(relativity="so", xc="hl", backend="auto", precision="mixed").calculate(
            self.w_cluster, energies, level="4f"
        )
        self.assertEqual(r1.telemetry["cont_backend_used"], "gpu")
        self.assertGreater(r1.telemetry["promoted_l_count"], 0)
        for ie in range(len(energies)):
            for ip in range(r1.muffintin.n_prototypes):
                np.testing.assert_allclose(r1.tmatrix.get_t(ie, ip), r2.tmatrix.get_t(ie, ip), atol=1e-12)
                np.testing.assert_allclose(
                    r1.tmatrix.table[ie][ip].t_minus, r2.tmatrix.table[ie][ip].t_minus, atol=1e-12
                )


if __name__ == "__main__":
    unittest.main()
