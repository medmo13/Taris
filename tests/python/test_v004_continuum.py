"""Sprint 4 (v0.0.4) unit tests for complex Bessel and NR/SR/SO continuum t-matrices."""

from __future__ import annotations

import unittest

import numpy as np

import taris


class TestV004Continuum(unittest.TestCase):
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

    def test_so_delta_minus_unpacked_and_roundtrips(self) -> None:
        import pathlib
        import tempfile

        from taris.io import edac as io_edac
        from taris.io import hdf5 as io_hdf5
        from taris.io import nomad as io_nomad

        a_w = 3.165
        d = a_w * np.sqrt(3.0) * 0.5
        coords = np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]])
        cl = taris.Cluster(symbols=["W", "W"], positions_angstrom=coords, absorber_index=0, core_hole_labels=["4f", None])
        cfg = taris.TarisConfig.for_ped(level="4f", xc="hl", relativistic="so", backend="cpu", precision="fp64")
        res = taris.Calculator(config=cfg).calculate(cl, [300.0, 500.0], level="4f")

        ent = res.tmatrix.table[0][0]
        self.assertIsNotNone(ent.delta_minus)
        self.assertEqual(ent.delta_minus.shape, (ent.lmax_used + 1,))
        self.assertEqual(ent.delta_minus[0], 0.0 + 0.0j)
        so_d_split = float(np.max(np.abs(ent.delta[1:] - ent.delta_minus[1:])))
        self.assertGreater(so_d_split, 1e-2)
        alg_res = float(np.max(np.abs(np.exp(1j * ent.delta_minus[1:]) * np.sin(ent.delta_minus[1:]) - ent.t_minus[1:])))
        self.assertLess(alg_res, 1e-12)

        with tempfile.TemporaryDirectory() as td:
            td_p = pathlib.Path(td)
            # EDAC complex phase export must preserve distinct delta+ and delta- channels
            exported = res.export_edac(td_p / "edac", comp="complex")
            edac_doc = io_edac.read_phases(exported["proto_0"])
            self.assertEqual(edac_doc["mode"], "so")
            ph_arr = edac_doc["data"]
            self.assertEqual(ph_arr.shape[1], 2)
            self.assertGreater(float(np.max(np.abs(ph_arr[0, 0, 1:] - ph_arr[0, 1, 1:]))), 1e-2)

            # HDF5 + NOMAD round-trip (when h5py is installed)
            try:
                import h5py  # noqa: F401
            except ImportError:
                return
            h5_path = td_p / "w_so.h5"
            io_hdf5.save_hdf5(res, h5_path)
            reloaded = io_hdf5.load_hdf5(h5_path)
            dm_rel = reloaded.tmatrix.table[0][0].delta_minus
            self.assertLess(float(np.max(np.abs(dm_rel - ent.delta_minus))), 1e-14)

            parsed = io_nomad.TarisNomadParser().parse(h5_path)["data"]["t_matrix"]
            dm_nomad = np.asarray(parsed["delta_minus_real"][0][0], dtype=np.float64) + 1j * np.asarray(
                parsed["delta_minus_imag"][0][0], dtype=np.float64
            )
            self.assertLess(float(np.max(np.abs(dm_nomad[: ent.lmax_used + 1] - ent.delta_minus))), 1e-14)


if __name__ == "__main__":
    unittest.main()
