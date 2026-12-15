"""Publication 1 (v0.1.0) cross-code validation and drop-in injection tests."""

from __future__ import annotations

import pathlib
import sys
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

import taris  # noqa: E402
import run_v010_validation as v010  # noqa: E402


class TestV010CrossCode(unittest.TestCase):
    def test_version_v010(self) -> None:
        self.assertEqual(taris.__version__, "0.1.2")
        self.assertEqual(taris.version(), "0.1.2")

    def test_tier1_oracles_gate(self) -> None:
        t1 = v010.tier1_analytical_oracles()
        self.assertTrue(t1["passed"], f"Tier 1 failed: {t1}")

    def test_tier2_same_potential_edac_salvat(self) -> None:
        t2 = v010.tier2_same_potential_vs_edac_salvat()
        if t2.get("skipped"):
            self.skipTest(t2["reason"])
        self.assertTrue(t2["executed"], f"Tier 2 EDAC run failed: {t2}")
        # EDAC uses c_au*1000 (NR) internally; Taris NR matches Salvat::phases to <1e-4
        self.assertLess(t2["max_abs_t_diff_nr"], 1e-4)

    def test_tier4_edac_dropin(self) -> None:
        ed = v010.tier3_and_tier4_edac()
        if ed.get("skipped"):
            self.skipTest(ed["reason"])
        self.assertTrue(ed["executed"])
        rf = ed["tier4_edac_diffraction_rfactors"]
        self.assertLess(rf["R_P"], 0.05)
        self.assertGreater(rf["pearson_r"], 0.99)

    def test_tier4_msspec_dropin(self) -> None:
        ms = v010.tier3_and_tier4_msspec()
        if ms.get("skipped"):
            self.skipTest(ms["reason"])
        rf = ms["tier4_downstream_diffraction_rfactors"]
        self.assertLess(rf["R_P"], 0.12)
        self.assertLess(rf["R_1"], 0.05)

    def test_tier4_mscd_dropin(self) -> None:
        mc = v010.tier3_and_tier4_mscd()
        if mc.get("skipped"):
            self.skipTest(mc["reason"])
        self.assertTrue(mc["executed"])
        self.assertLess(mc["tier4_mscd_ps_only_rfactors"]["R_P"], 0.15)
        self.assertGreater(mc["tier4_mscd_ps_only_rfactors"]["pearson_r"], 0.95)


if __name__ == "__main__":
    unittest.main()
