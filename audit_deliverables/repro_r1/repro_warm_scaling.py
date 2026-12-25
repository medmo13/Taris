#!/usr/bin/env python3
"""Fresh Round-1 rerun of run_warm_scaling_benchmark.py writing exclusively into
audit_deliverables/repro_r1/warm_scaling_results.json against build_repro/libtaris.so."""

from __future__ import annotations

import json
import pathlib
import shutil
import sys
import tempfile

import numpy as np

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
ORIG = ROOT / "paper" / "orig_data_v017_readonly"
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"

sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "paper" / "pub1_cpc" / "scripts"))

import taris  # noqa: E402
import run_warm_scaling_benchmark as ws_mod  # noqa: E402


def main() -> None:
    print("Loaded libtaris from:", taris._lib._locate_shared_library(), "version:", taris.version(), flush=True)
    meta = ws_mod._collect_platform_meta()
    feff_energies = [float(x) for x in json.loads((ORIG / "feff6l_benchmark_results.json").read_text())["energies_ev"]]
    e10 = np.linspace(100.0, 1000.0, 10).tolist()
    e20 = np.linspace(100.0, 1000.0, 20).tolist()

    workloads = [
        {"id": "cu55_37e", "label": "Cu 55-at (37E)", "kind": "cu55_ordered", "n_atoms": 55, "level": "1s", "energies_ev": feff_energies},
        {"id": "dis_cu_50_10e", "label": "Disord. Cu N=50 (10E)", "kind": "disordered", "n_atoms": 50, "level": "2p", "energies_ev": e10},
        {"id": "dis_cu_200_10e", "label": "Disord. Cu N=200 (10E)", "kind": "disordered", "n_atoms": 200, "level": "2p", "energies_ev": e10},
        {"id": "dis_cu_500_10e", "label": "Disord. Cu N=500 (10E)", "kind": "disordered", "n_atoms": 500, "level": "2p", "energies_ev": e10},
        {"id": "dis_cu_1000_10e", "label": "Disord. Cu N=1000 (10E)", "kind": "disordered", "n_atoms": 1000, "level": "2p", "energies_ev": e10},
        {"id": "dis_cu_1000_20e", "label": "Disord. Cu N=1000 (20E)", "kind": "disordered", "n_atoms": 1000, "level": "2p", "energies_ev": e20},
        {"id": "dis_cu_1000_1e", "label": "Disord. Cu N=1000 (1E)", "kind": "disordered", "n_atoms": 1000, "level": "2p", "energies_ev": [400.0]},
    ]

    ref_dir = pathlib.Path(tempfile.mkdtemp(prefix="taris_repro_warm_"))
    try:
        wl_results = {}
        all_loads = []
        for wl in workloads:
            res = ws_mod._run_warm_workload(wl, ref_dir=ref_dir, reps=3)
            wl_results[wl["id"]] = res
            all_loads.extend([res["load_1m_min"], res["load_1m_max"]])
        cuda_startup = ws_mod._measure_cuda_startup_overhead(feff_energies, reps=3)
    finally:
        shutil.rmtree(ref_dir, ignore_errors=True)

    out = {
        "protocol": {
            "mode": "persistent_warm_arena",
            "repetitions": 3,
            "warmup_calls_per_profile": 1,
            "cache_enabled": False,
            "openblas_num_threads": 1,
            "cpu_1t_omp_threads": 1,
            "cpu_omp_threads": 14,
            "relativity": "sr",
            "xc": "hl",
            "disorder_sigma_angstrom": 0.08,
            "disorder_rng_seed": 42,
            "load_1m_min": float(min(all_loads)),
            "load_1m_max": float(max(all_loads)),
        },
        "platform": meta,
        "cuda_startup_overhead": cuda_startup,
        "workloads": wl_results,
    }
    (OUT_DIR / "warm_scaling_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    # Compare against orig_data_v017_readonly/warm_scaling_results.json
    orig_ws = json.loads((ORIG / "warm_scaling_results.json").read_text())
    cmp = {}
    for wid, wdata in wl_results.items():
        orig_w = orig_ws["workloads"][wid]
        cmp[wid] = {}
        for pkey in ("cpu_1t", "cpu_omp", "gpu_fp64", "gpu_fp32", "gpu_mixed", "gpu_tensor_fp16"):
            pn = wdata["profiles"][pkey]
            po = orig_w["profiles"][pkey]
            cmp[wid][pkey] = {
                "orig_med_ms": po["wall_s"]["median"] * 1e3,
                "rerun_med_ms": pn["wall_s"]["median"] * 1e3,
                "orig_sp_14c": po["speedup_vs_cpu_omp"],
                "rerun_sp_14c": pn["speedup_vs_cpu_omp"],
                "orig_max_dt": po["max_abs_dt_vs_cpu_fp64"],
                "rerun_max_dt": pn["max_abs_dt_vs_cpu_fp64"],
                "orig_prom": po["promoted_l"],
                "rerun_prom": pn["promoted_l"],
            }
    (OUT_DIR / "warm_scaling_diff.json").write_text(json.dumps(cmp, indent=2), encoding="utf-8")
    print("Saved warm_scaling_results.json and warm_scaling_diff.json", flush=True)


if __name__ == "__main__":
    main()
