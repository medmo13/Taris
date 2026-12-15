"""Sprint 5 (v0.0.5) unit tests for radial E1/E2 integrals, Calculator, and exporters."""

from __future__ import annotations

import pathlib
import tempfile
import unittest

import numpy as np

import taris


class TestV005RadialAndCalc(unittest.TestCase):
    def test_version_v005(self) -> None:
        self.assertEqual(taris.__version__, taris.version())
        self.assertGreaterEqual(tuple(int(x) for x in taris.__version__.split(".")), (0, 0, 5))

    def test_multi_material_shells_and_selection_rules(self) -> None:
        # 1. MgO O 1s (s shell)
        a_mgo = 4.212
        h = 0.5 * a_mgo
        cl_mgo = taris.Cluster(
            symbols=["O", "Mg", "Mg", "Mg", "Mg", "Mg", "Mg"],
            positions_angstrom=[[0, 0, 0], [h, 0, 0], [-h, 0, 0], [0, h, 0], [0, -h, 0], [0, 0, h], [0, 0, -h]],
            absorber_index=0,
        )
        res_mgo = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr").calculate(
            cl_mgo, kinetic_energy=[400.0], level="1s"
        )
        self.assertEqual(res_mgo.radial.n0, 1)
        self.assertEqual(res_mgo.radial.l0, 0)
        self.assertEqual(res_mgo.radial.e1[0, 0], 0.0 + 0.0j)
        self.assertGreater(abs(res_mgo.radial.e1[0, 1]), 1e-6)
        self.assertEqual(res_mgo.radial.e2[0, 0], 0.0 + 0.0j)

        # 2. Si 2p (diamond NN)
        d_si = 2.3517 / np.sqrt(3.0)
        cl_si = taris.Cluster(
            symbols=["Si"] * 5,
            positions_angstrom=[[0, 0, 0], [d_si, d_si, d_si], [d_si, -d_si, -d_si], [-d_si, d_si, -d_si], [-d_si, -d_si, d_si]],
        )
        res_si = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr").calculate(
            cl_si, kinetic_energy=[250.0, 600.0], level="2p"
        )
        self.assertEqual(res_si.radial.e1.shape, (2, 2))
        self.assertTrue(np.all(np.abs(res_si.radial.e1) > 1e-6))

        # 3. Ag 3d & W 4f SO
        cl_ag = taris.make_fcc_cluster("Ag", 4.085, 3.0)
        res_ag = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr").calculate(
            cl_ag, kinetic_energy=[350.0], level="3d"
        )
        self.assertTrue(np.all(np.abs(res_ag.radial.e2[0]) > 1e-7))

        a_w = 3.165
        hw = 0.5 * a_w
        cl_w = taris.Cluster(
            symbols=["W"] * 9,
            positions_angstrom=[[0, 0, 0]] + [
                [sx * hw, sy * hw, sz * hw] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
            ],
        )
        res_w = taris.Calculator(spectroscopy="PED", xc="hl", relativity="so").calculate(
            cl_w, kinetic_energy=[400.0], level="4f"
        )
        self.assertGreater(abs(res_w.radial.e1[0, 1] - res_w.radial.e1_so[0, 1]), 1e-5)

    def test_spectroscopies_xas_leed_and_exporters(self) -> None:
        cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7)

        res_xas = taris.Calculator(spectroscopy="XAS", xc="hl", relativity="sr").calculate(
            cl_cu, kinetic_energy=[30.0, 60.0], level="2p"
        )
        self.assertIsNotNone(res_xas.radial)

        res_leed = taris.Calculator(spectroscopy="LEED", xc="hl", relativity="sr").calculate(
            cl_cu, kinetic_energy=[80.0, 150.0], level=None
        )
        self.assertIsNone(res_leed.radial)

        res_ped = taris.Calculator(spectroscopy="PED", xc="hl", relativity="so").calculate(
            cl_cu, kinetic_energy=[200.0, 400.0], level="2p"
        )
        with tempfile.TemporaryDirectory() as d:
            root = pathlib.Path(d)
            ms_files = res_ped.export_msspec(root / "msspec")
            ed_files = res_ped.export_edac(root / "edac")
            mc_files = res_ped.export_mscd(root / "mscd")

            tl = taris.io.msspec.read_tmatrix_tl(ms_files["tmatrix.tl"])
            self.assertEqual(tl["nat"], 2)
            self.assertEqual(tl["ne"], 2)
            rad_vals = taris.io.msspec.read_tmatrix_rad_values(ms_files["tmatrix.rad"])
            self.assertGreaterEqual(rad_vals.size, 20)
            pos, proto_idx, ipha = taris.io.msspec.read_cluster_clu(ms_files["cluster.clu"])
            self.assertEqual(pos.shape, (13, 3))
            self.assertEqual(ipha, 1)

            ed = taris.io.edac.read_phases(ed_files["proto_0"])
            self.assertEqual(ed["mode"], "so")
            self.assertEqual(ed["n_k"], 2)

            ps = taris.io.mscd.read_phase_file(mc_files["ps_0"])
            self.assertEqual(ps["phases"].shape[0], 2)
            rm = taris.io.mscd.read_radma_file(mc_files["radma"])
            self.assertEqual(rm["r_lp1"].size, 2)


if __name__ == "__main__":
    unittest.main()
