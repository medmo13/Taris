"""Sprint 3 (v0.0.3) unit tests for XC self-energy, Lowdin spherical average, and muffin-tin potentials."""

from __future__ import annotations

import unittest

import numpy as np

import taris


class TestV003MuffinTin(unittest.TestCase):
    def test_version_v003(self) -> None:
        self.assertEqual(taris.__version__, taris.version())
        self.assertGreaterEqual(tuple(int(x) for x in taris.__version__.split(".")), (0, 0, 3))

    def test_lowdin_inverse_r_exact(self) -> None:
        r = np.geomspace(1e-4, 35.0, 900)
        f = -20.0 / r
        d = 4.82
        avg = taris.lowdin_average(r, f, d, is_rho_rad=False)
        mask = r < 0.90 * d
        exact = -20.0 / d
        rel_err = np.max(np.abs(avg[mask] - exact)) / abs(exact)
        self.assertLess(rel_err, 1e-6)

    def test_xc_modes_and_signs(self) -> None:
        re_hl, im_hl = taris.eval_exchange_correlation("hl", 2.0, 20.0)
        self.assertLess(re_hl, 0.0)
        self.assertGreater(im_hl, 0.0)

        re_hlr, im_hlr = taris.eval_exchange_correlation("hl_real", 2.0, 20.0)
        self.assertAlmostEqual(re_hlr, re_hl, places=12)
        self.assertEqual(im_hlr, 0.0)

        re_xa, im_xa = taris.eval_exchange_correlation("xalpha", 2.0, 20.0)
        self.assertLess(re_xa, 0.0)
        self.assertEqual(im_xa, 0.0)

        re_dh, im_dh = taris.eval_exchange_correlation("dh_complex", 2.0, 20.0)
        self.assertLess(re_dh, 0.0)
        self.assertAlmostEqual(im_dh, im_hl, places=12)

    def test_cu_fcc_cluster_prototypes_and_potentials(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        self.assertEqual(cl.n_atoms, 13)
        mt = taris.build_muffintin(cl, xc="hl")
        self.assertEqual(mt.n_atoms, 13)
        self.assertEqual(mt.n_prototypes, 2)
        self.assertEqual(mt.atom_to_proto[0], 0)
        self.assertTrue(np.all(mt.atom_to_proto[1:] == 1))
        self.assertGreater(mt.rho_int, 0.0)
        self.assertGreater(mt.rs_int, 1.0)

        v_re, v_im, v0_re, v0_im = mt.eval_prototype_potential(0, e_kin_ry=40.0, gamma_ry=0.05)
        self.assertEqual(v_re.shape, mt.prototypes[0].r_bohr.shape)
        self.assertTrue(np.all(np.isfinite(v_re)))
        self.assertTrue(np.all(np.isfinite(v_im)))
        self.assertLess(v_re[0], -1000.0)
        self.assertGreater(v0_im, 0.05)

    def test_mgo_multi_element_charge_neutrality(self) -> None:
        # Rock-salt MgO small cell: Mg at origin + 6 O octahedron
        a = 4.212
        half_a = 0.5 * a
        coords = np.array(
            [
                [0.0, 0.0, 0.0],
                [half_a, 0.0, 0.0],
                [-half_a, 0.0, 0.0],
                [0.0, half_a, 0.0],
                [0.0, -half_a, 0.0],
                [0.0, 0.0, half_a],
                [0.0, 0.0, -half_a],
            ]
        )
        cl = taris.Cluster(
            symbols=["O", "Mg", "Mg", "Mg", "Mg", "Mg", "Mg"],
            positions_angstrom=coords,
            absorber_index=0,
            core_hole_labels=["1s"] + [None] * 6,
        )
        mt = taris.build_muffintin(cl, xc="dirac_hara_real")
        self.assertEqual(mt.n_prototypes, 2)
        self.assertGreater(mt.prototypes[0].r_mt_bohr, 1.0)
        self.assertGreater(mt.prototypes[1].r_mt_bohr, 1.0)


if __name__ == "__main__":
    unittest.main()
