"""Permanent unit test gate for all 6 Tier 0 exact analytical and MMS oracles."""

from __future__ import annotations

import pathlib
import sys
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

import run_tier0_analytical_oracles as t0  # noqa: E402


class TestTier0AnalyticalAndMMS(unittest.TestCase):
    def test_1_complex_optical_square_well(self) -> None:
        res = t0.oracle_1_complex_optical_square_well()
        self.assertTrue(res["passed"], f"Complex square well failed: {res}")
        self.assertLess(res["max_abs_t_err"], 1e-7)
        self.assertLess(res["siegel_passivity_max_abs_S"], 1.0)

    def test_2_dirac_relativistic_square_well(self) -> None:
        res = t0.oracle_2_dirac_relativistic_square_well()
        self.assertTrue(res["passed"], f"Dirac square well failed: {res}")
        self.assertLess(res["max_abs_t_plus_err"], 5e-7)
        self.assertLess(res["max_abs_t_minus_err"], 5e-7)

    def test_3_hydrogenic_coulomb_bound_continuum_stobbe(self) -> None:
        res = t0.oracle_3_hydrogenic_coulomb_bound_continuum_stobbe()
        self.assertTrue(res["passed"], f"Hydrogenic oracle failed: {res}")
        self.assertLess(res["max_bound_dirac_rel_err"], 1e-10)
        self.assertLess(res["max_stobbe_dipole_rel_err"], 1e-4)

    def test_4_poschl_teller_smooth_and_levinson(self) -> None:
        res = t0.oracle_4_poschl_teller_smooth_potential()
        self.assertTrue(res["passed"], f"Poschl-Teller failed: {res}")
        self.assertLess(res["max_abs_delta_err_rad"], 1e-5)

    def test_5_analytical_slater_lowdin(self) -> None:
        res = t0.oracle_5_analytical_slater_lowdin()
        self.assertTrue(res["passed"], f"Slater Lowdin failed: {res}")
        self.assertLess(res["max_rel_err"], 1e-4)

    def test_6_method_of_manufactured_solutions_rk4_order(self) -> None:
        res = t0.oracle_6_method_of_manufactured_solutions()
        self.assertTrue(res["passed"], f"MMS convergence failed: {res}")
        self.assertGreater(res["empirical_rk4_order_nr"], 3.8)
        self.assertLess(res["finest_nr_err_rad"], 1e-9)

    def test_7_msspec_tmatrix_tl_four_column_header_nat24(self) -> None:
        import math
        import pathlib
        import tempfile
        import numpy as np
        from taris.io.msspec import read_tmatrix_tl, write_tmatrix_tl

        nat, ne, lmax = 24, 2, 12
        k_angs = np.array([10.0 + 0.2j, 12.0 + 0.25j], dtype=np.complex128)
        tl = [
            [
                np.array([(ia + 1) * 1e-3 * (l + 1) + 1j * (ie + 1) * 1e-4 for l in range(lmax + 1)])
                for ie in range(ne)
            ]
            for ia in range(nat)
        ]
        with tempfile.TemporaryDirectory() as tmp:
            p = pathlib.Path(tmp) / "fort.35"
            write_tmatrix_tl(p, k_angs, tl)
            lines = p.read_text(encoding="utf-8").splitlines()
            # Expect 1 global header + ceil(24/4)=6 4-column lmax rows before ATOM 1
            first_atom_idx = next(i for i, ln in enumerate(lines) if "ATOM   1" in ln)
            self.assertEqual(first_atom_idx, 1 + math.ceil(nat / 4))
            for row_ln in lines[1:first_atom_idx]:
                self.assertEqual(len(row_ln.split()), 4)
            parsed = read_tmatrix_tl(p)
            self.assertEqual(parsed["nat"], nat)
            self.assertEqual(parsed["ne"], ne)
            self.assertTrue(np.all(parsed["lmax"] == lmax))
            self.assertLess(abs(parsed["tl"][23][1][12, 2] - tl[23][1][12].real), 1e-6)

    def test_8_msspec_rad_principal_branch_and_xas_fort55(self) -> None:
        import pathlib
        import tempfile
        import numpy as np
        import taris
        from taris.io.msspec import read_tmatrix_rad_values

        cl_si = taris.make_fcc_cluster("Si", 5.431, 4.0, core_hole_label="2p")
        res_si = taris.Calculator(
            spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=10
        ).calculate(cl_si, 100.0, level="2p")
        with tempfile.TemporaryDirectory() as tmp:
            p = pathlib.Path(tmp)
            res_si.export_msspec(p)
            rv = read_tmatrix_rad_values(p / "tmatrix.rad")
            # Principal branch Re >= 0 for both E1 channels (2p -> s and 2p -> d) matching phagen_scf.f
            self.assertGreaterEqual(rv[0], 0.0)
            self.assertGreaterEqual(rv[2], 0.0)

        cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        res_xas = taris.Calculator(
            spectroscopy="XAS", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=10
        ).calculate(cl_cu, 100.0, level="2p")
        with tempfile.TemporaryDirectory() as tmp:
            p = pathlib.Path(tmp)
            res_xas.export_msspec(p)
            rv_xas = read_tmatrix_rad_values(p / "tmatrix.rad")
            r_s = abs(complex(rv_xas[0], rv_xas[1]))
            r_d = abs(complex(rv_xas[2], rv_xas[3]))
            self.assertGreater(r_s, 0.005)
            self.assertLess(r_s, 0.012)
            self.assertGreater(r_d, 0.10)
            self.assertLess(r_d, 0.22)

    def test_9_feff6l_cu_55atom_parity(self) -> None:
        import json
        import pathlib
        import subprocess
        import sys

        feff_bin = pathlib.Path(__file__).resolve().parents[2] / "build" / "feff6l"
        feff_inp = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/med_spec/spec_CODES/Feff6ldist/feff.inp")
        if not feff_bin.exists() or not feff_inp.exists():
            self.skipTest("FEFF6L binary or feff.inp not available locally")

        bench_py = pathlib.Path(__file__).resolve().parents[2] / "benchmarks" / "run_feff6l_benchmark.py"
        out_json = pathlib.Path(__file__).resolve().parents[2] / "benchmarks" / "feff6l_benchmark_results.json"
        subprocess.run([sys.executable, str(bench_py)], check=True, capture_output=True, text=True)
        d = json.loads(out_json.read_text(encoding="utf-8"))
        self.assertLess(d["rf_bwd_180deg"]["R_P"], 0.08)
        self.assertGreater(d["rf_bwd_180deg"]["pearson_r"], 0.95)
        self.assertGreater(d["rf_fwd_0deg"]["pearson_r"], 0.95)
        self.assertLess(abs(d["taris_bulk_rmt_ang"] - d["feff_bulk_rmt_ang"]), 0.01)


if __name__ == "__main__":
    unittest.main()
