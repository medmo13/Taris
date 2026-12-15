"""Sprint 4 (v0.0.4) unit tests for complex Bessel and NR/SR/SO continuum t-matrices."""

from __future__ import annotations

import unittest

import numpy as np

import taris


class TestV004Continuum(unittest.TestCase):
    def test_version_v004(self) -> None:
        self.assertEqual(taris.__version__, taris.version())
        self.assertGreaterEqual(tuple(int(x) for x in taris.__version__.split(".")), (0, 0, 4))

    def test_complex_bessel_wronskian(self) -> None:
        for z in (0.4 + 0.05j, 7.2 + 0.4j, 25.0 + 1.8j, np.pi + 0j):
            j, y, dj, dy = taris.complex_spherical_bessel_jy(z, 40)
            w = j * dy - dj * y
            rel = np.max(np.abs(w - 1.0 / (z * z))) / abs(1.0 / (z * z))
            self.assertLess(rel, 1e-12)

    def test_real_xc_unitarity_and_hl_passivity(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        mt_real = taris.build_muffintin(cl, xc="dirac_hara_real")
        for rel_mode in ("nr", "sr", "so"):
            tm = taris.compute_tmatrix(
                mt_real, [150.0, 550.0, 1200.0], relativity=rel_mode, lmax_mode="true_ke"
            )
            for row in tm.table:
                for entry in row:
                    res = taris.unitarity_residual(entry.t)
                    self.assertLess(res, 1e-13)
                    if rel_mode == "so" and entry.lmax_used >= 1:
                        res_m = taris.unitarity_residual(entry.t_minus[1:])
                        self.assertLess(res_m, 1e-13)

        # Complex optical potentials matched to damped interstitial wavenumber k_eff = k_r + i*k_i
        # obey the causal displaced-medium optical bound |S_l| <= exp(2 * k_i * R_MT).
        for xc_mode, gamma_ev in (("dirac_hara_real", 2.0), ("hl", 0.3)):
            mt_c = taris.build_muffintin(cl, xc=xc_mode)
            tm_c = taris.compute_tmatrix(
                mt_c, [50.0, 400.0], relativity="sr", lmax_mode="imposed", imposed_lmax=20, gamma_ev=gamma_ev
            )
            for ie, row in enumerate(tm_c.table):
                k_im = max(0.0, tm_c.k_eff[ie].imag)
                self.assertGreater(k_im, 0.0)
                for ip, entry in enumerate(row):
                    r_mt = mt_c.prototypes[ip].r_mt_bohr
                    bound = np.exp(2.0 * k_im * r_mt)
                    s_mag = np.abs(1.0 + 2j * entry.t)
                    self.assertTrue(np.all(s_mag <= bound + 1e-12))
                    self.assertTrue(np.all(np.isfinite(entry.t)))

    def test_heavy_element_so_splitting_w(self) -> None:
        # Simple W dimer/small cluster to check SO p/d splitting strength
        a_w = 3.165
        d = a_w * np.sqrt(3.0) * 0.5
        coords = np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]])
        cl = taris.Cluster(symbols=["W", "W"], positions_angstrom=coords, absorber_index=0)
        mt = taris.build_muffintin(cl, xc="hl")
        tm = taris.compute_tmatrix(mt, [300.0], relativity="so", lmax_mode="imposed", imposed_lmax=12)
        entry = tm.table[0][0]
        self.assertEqual(entry.t_minus[0], 0.0 + 0.0j)
        so_diff_p = abs(entry.t[1] - entry.t_minus[1])
        self.assertGreater(so_diff_p, 1e-3)


if __name__ == "__main__":
    unittest.main()
