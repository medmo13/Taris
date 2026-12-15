"""Sprint 1 (v0.1.0) verification tests: C++ oracles, Python bindings, and MsSpec/EDAC/MSCD I/O."""

from __future__ import annotations

import math
import pathlib
import tempfile
import unittest
import numpy as np

import taris


class TestOraclesAndIO(unittest.TestCase):
    def test_version_and_constants(self) -> None:
        self.assertEqual(taris.__version__, "0.1.0")
        self.assertEqual(taris.version(), "0.1.0")
        self.assertAlmostEqual(taris.RY_TO_EV * taris.EV_TO_RY, 1.0, places=14)

    def test_bessel_wronskian_and_square_well_parity(self) -> None:
        for x in (0.05, 0.7, 4.2, 18.0):
            j, y, dj, dy = taris.spherical_bessel_jy(x, 25)
            w = j * dy - dj * y
            rel = np.max(np.abs(w - 1.0 / (x * x))) * (x * x)
            self.assertLess(rel, 1e-12)

        radius = 2.4
        v_well = -1.8
        lmax = 10
        r = np.linspace(1e-4, radius, 3600, dtype=np.float64)
        v = np.full_like(r, v_well)
        for e_ev in (30.0, 250.0, 900.0):
            k = math.sqrt(e_ev * taris.EV_TO_RY)
            d_ana = taris.square_well_phase_shifts(k, v_well, radius, lmax)
            d_ode = taris.radial_phase_shifts_nr(k, r, v, lmax)
            diff = np.mod(d_ode - d_ana + 0.5 * math.pi, math.pi) - 0.5 * math.pi
            self.assertLess(float(np.max(np.abs(diff))), 1e-9)

            t = taris.phase_to_tmatrix(d_ode)
            self.assertLess(taris.unitarity_residual(t), 1e-14)

    def test_coulomb_recurrence(self) -> None:
        eta = -1.25
        sigma = taris.coulomb_phase_shifts(eta, 8)
        for l in range(8):
            self.assertAlmostEqual(sigma[l + 1] - sigma[l], math.atan2(eta, l + 1), places=14)

    def test_phase_unwrapping(self) -> None:
        raw = np.array([[0.1, 1.5, 3.0], [0.2, 1.6, 3.1 - math.pi]])
        unwrapped = taris.unwrap_phases(raw, period=math.pi, axis=0)
        self.assertAlmostEqual(unwrapped[1, 2], 3.1, places=12)

    def test_edac_and_msspec_io_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory(prefix="taris_io_") as tmp:
            tdir = pathlib.Path(tmp)
            k_angs = np.array([2.5, 5.0, 8.5])
            phases_reg = np.linspace(-0.8, 0.4, 3 * 5).reshape(3, 5)
            edac_path = tdir / "phases_reg.dat"
            taris.io.edac.write_phases(edac_path, k_angs, phases_reg, mode="regular", comp="real")
            parsed_edac = taris.io.edac.read_phases(edac_path)
            np.testing.assert_allclose(parsed_edac["k"], k_angs, rtol=1e-7)
            np.testing.assert_allclose(parsed_edac["data"][:, 0, :], phases_reg, rtol=1e-9, atol=1e-12)

            # Complex spin-orbit EDAC roundtrip
            t_so = np.zeros((3, 2, 5), dtype=np.complex128)
            t_so[:, 0, :] = taris.phase_to_tmatrix(phases_reg)
            t_so[:, 1, :] = taris.phase_to_tmatrix(0.5 * phases_reg)
            edac_so = tdir / "phases_so.dat"
            taris.io.edac.write_phases(edac_so, k_angs, t_so, mode="so", comp="tmatrix")
            parsed_so = taris.io.edac.read_phases(edac_so)
            np.testing.assert_allclose(parsed_so["data"], t_so, rtol=1e-9, atol=1e-12)

            # MsSpec fort.35 / tmatrix.tl roundtrip
            tl_grid = [[t_so[ie, 0, :] for ie in range(3)], [0.8 * t_so[ie, 0, :] for ie in range(3)]]
            tl_path = tdir / "tmatrix.tl"
            taris.io.msspec.write_tmatrix_tl(tl_path, k_angs, tl_grid)
            parsed_tl = taris.io.msspec.read_tmatrix_tl(tl_path)
            self.assertEqual(parsed_tl["nat"], 2)
            self.assertEqual(parsed_tl["ne"], 3)
            for ia in range(2):
                for ie in range(3):
                    got = parsed_tl["tl"][ia][ie][:, 2] + 1j * parsed_tl["tl"][ia][ie][:, 3]
                    np.testing.assert_allclose(got, tl_grid[ia][ie], rtol=1e-5, atol=1e-10)

            # MSCD phase file roundtrip
            mscd_path = tdir / "ps_test.txt"
            taris.io.mscd.write_phase_file(mscd_path, k_angs, phases_reg, title="Cu test")
            parsed_mscd = taris.io.mscd.read_phase_file(mscd_path)
            np.testing.assert_allclose(parsed_mscd["k_angs"], k_angs, atol=1e-4)
            np.testing.assert_allclose(parsed_mscd["phases"], phases_reg, rtol=1e-5, atol=1e-10)

    def test_local_mscd_reference_files_if_present(self) -> None:
        mscd_root = pathlib.Path(__file__).resolve().parents[3] / "review" / "work" / "thirdparty" / "mscd"
        ps_cu = mscd_root / "phase" / "pscu.txt"
        rm_cu = mscd_root / "radma" / "rmcu3p.txt"
        if ps_cu.is_file():
            ps = taris.io.mscd.read_phase_file(ps_cu)
            self.assertEqual(ps["lmax"], 17)
            self.assertEqual(ps["phases"].shape[0], 105)
        if rm_cu.is_file():
            rm = taris.io.mscd.read_radma_file(rm_cu)
            self.assertIn("r_lp1", rm)
            self.assertGreater(rm["k_angs"].size, 20)


if __name__ == "__main__":
    unittest.main()
