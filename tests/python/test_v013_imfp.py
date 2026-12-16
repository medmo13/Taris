"""Tests for Taris v0.1.3 built-in TPP-2M and custom empirical IMFP damping (CPU + GPU)."""

import sys
import unittest
import pathlib
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "python"))
import taris  # noqa: E402


class TestImfpV013(unittest.TestCase):
    def test_tpp2m_cu_values(self) -> None:
        es = np.array([100.0, 500.0, 1000.0, 1200.0])
        lam = taris.tpp2m_imfp_angstrom(es, rho_g_cm3=8.96, n_valence=11.0, molar_mass=63.546)
        self.assertAlmostEqual(float(lam[0]), 4.049, places=2)
        self.assertAlmostEqual(float(lam[1]), 9.402, places=2)
        self.assertAlmostEqual(float(lam[2]), 15.448, places=2)
        self.assertAlmostEqual(float(lam[3]), 17.724, places=2)

    def test_calculator_tpp2m_cpu_sr_and_nr_preserve_re_v0(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        es = [60.0, 150.0, 500.0, 1200.0]
        res_nat = taris.Calculator(xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(
            cl, kinetic_energy=es, level="2p"
        )
        res_tpp = taris.Calculator(xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12, imfp="tpp2m").calculate(
            cl, kinetic_energy=es, level="2p"
        )
        # Re(V_0) must stay identical to native HL while IMFP matches TPP-2M cleanly
        np.testing.assert_allclose(np.real(res_tpp.tmatrix.v0_ry), np.real(res_nat.tmatrix.v0_ry), rtol=1e-13, atol=1e-13)
        rho, nv, mw, eg = taris.TPP2M_MATERIALS["Cu"]
        expected = taris.tpp2m_imfp_angstrom(es, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg)
        np.testing.assert_allclose(res_tpp.tmatrix.imfp_angstrom, expected, rtol=1e-10, atol=1e-10)
        self.assertLess(res_tpp.telemetry["max_unitarity_err"], 0.1)

        # Verify NR closed-form inversion as well
        res_nr = taris.Calculator(xc="hl", relativity="nr", lmax_mode="imposed", imposed_lmax=10, imfp=8.5).calculate(
            cl, kinetic_energy=es, level="2p"
        )
        np.testing.assert_allclose(res_nr.tmatrix.imfp_angstrom, np.full(len(es), 8.5), rtol=1e-12, atol=1e-12)

    def test_custom_callable_imfp_and_gpu_parity(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        es = [100.0, 400.0, 1000.0]
        fn = lambda e: 3.0 + 0.015 * e  # noqa: E731
        res_cpu = taris.Calculator(xc="dirac_hara_real", relativity="sr", lmax_mode="imposed", imposed_lmax=12, imfp=fn).calculate(
            cl, kinetic_energy=es, level="2p"
        )
        expected = np.array([4.5, 9.0, 18.0])
        np.testing.assert_allclose(res_cpu.tmatrix.imfp_angstrom, expected, rtol=1e-10, atol=1e-10)
        if taris.gpu_available():
            res_gpu = taris.Calculator(
                xc="dirac_hara_real", relativity="sr", lmax_mode="imposed", imposed_lmax=12,
                imfp=fn, backend="gpu", precision="fp32",
            ).calculate(cl, kinetic_energy=es, level="2p")
            np.testing.assert_allclose(res_gpu.tmatrix.imfp_angstrom, expected, rtol=1e-10, atol=1e-10)
            for ie in range(len(es)):
                diff = np.max(np.abs(res_gpu.tmatrix.get_t(ie, 0) - res_cpu.tmatrix.get_t(ie, 0)))
                self.assertLess(diff, 2e-4)


if __name__ == "__main__":
    unittest.main()
