#!/usr/bin/env python3
"""Rerun v012_gpu_results.json Suite A (42-atom Cu 2p 2D Stereogram Accuracy at 100 & 1200 eV)
against v0.1.7 build_repro/libtaris.so to check whether Section 4.5, Highlights, Cover Letter,
and Fig. 5c numbers (R_P <= 6.37e-6, max|dt| <= 1.61e-4, prom=180) are stale v0.1.2 artifacts!"""

from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
ORIG = ROOT / "paper" / "orig_data_v017_readonly"
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"

sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "benchmarks"))

import taris  # noqa: E402
import run_v012_gpu_benchmark as v12_mod  # noqa: E402


def main() -> None:
    print("Loaded libtaris from:", taris._lib._locate_shared_library(), "version:", taris.version())
    sa_new = v12_mod.run_suite_a_stereogram()
    sa_orig = json.loads((ORIG / "v012_gpu_results.json").read_text())["suite_a_stereogram"]

    cmp = {}
    for ro, rn in zip(sa_orig["rows"], sa_new["rows"]):
        p = ro["precision"]
        cmp[p] = {
            "orig_v012_max_dt_all": ro["max_dt_all"],
            "rerun_v017_max_dt_all": rn["max_dt_all"],
            "orig_v012_rel_e1_err": ro["rel_e1_err"],
            "rerun_v017_rel_e1_err": rn["rel_e1_err"],
            "orig_v012_RP_100ev": ro["stereo_100ev"]["R_P"],
            "rerun_v017_RP_100ev": rn["stereo_100ev"]["R_P"],
            "orig_v012_RP_1200ev": ro["stereo_1200ev"]["R_P"],
            "rerun_v017_RP_1200ev": rn["stereo_1200ev"]["R_P"],
            "orig_v012_promoted_l": ro["telemetry"]["promoted_l_count"],
            "rerun_v017_promoted_l": rn["telemetry"]["promoted_l_count"],
        }

    out = {"suite_a_v017": sa_new, "v012_vs_v017_comparison": cmp}
    (OUT_DIR / "v012_suite_a_rerun.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(cmp, indent=2))


if __name__ == "__main__":
    main()
