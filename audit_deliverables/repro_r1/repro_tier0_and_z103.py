#!/usr/bin/env python3
"""Fresh Round-1 rerun of Tier-0 Analytical Oracles and Z=1..103 Dirac-Slater SCF Audit
against build_repro/libtaris.so, writing exclusively to audit_deliverables/repro_r1/."""

from __future__ import annotations

import json
import math
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
ORIG = ROOT / "paper" / "orig_data_v017_readonly"
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"

sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "benchmarks"))

import taris  # noqa: E402
import run_tier0_analytical_oracles as t0_mod  # noqa: E402


def _loggrid_integral(r: np.ndarray, y: np.ndarray) -> float:
    n = r.size
    h = math.log(float(r[-1] / r[0])) / float(n - 1)
    w = np.ones(n, dtype=np.float64)
    w[0] = w[-1] = 3.0 / 8.0
    w[1] = w[-2] = 7.0 / 6.0
    w[2] = w[-3] = 23.0 / 24.0
    return float(np.sum(w * h * r * y))


def main() -> None:
    print("Loaded libtaris from:", taris._lib._locate_shared_library(), "version:", taris.version())

    # 1. Rerun Tier-0 analytical oracles
    t_start = time.perf_counter()
    t0_new = {
        "oracle_1_complex_optical_square_well": t0_mod.oracle_1_complex_optical_square_well(),
        "oracle_2_dirac_square_well": t0_mod.oracle_2_dirac_relativistic_square_well(),
        "oracle_3_hydrogenic_coulomb": t0_mod.oracle_3_hydrogenic_coulomb_bound_continuum_stobbe(),
        "oracle_4_poschl_teller": t0_mod.oracle_4_poschl_teller_smooth_potential(),
        "oracle_5_slater_lowdin": t0_mod.oracle_5_analytical_slater_lowdin(),
        "oracle_6_mms_convergence": t0_mod.oracle_6_method_of_manufactured_solutions(),
    }
    t0_wall = time.perf_counter() - t_start
    (OUT_DIR / "tier0_analytical_results.json").write_text(json.dumps(t0_new, indent=2), encoding="utf-8")

    t0_orig = json.loads((ORIG / "tier0_analytical_results.json").read_text())
    t0_cmp = {}
    keys_check = [
        ("oracle_1_complex_optical_square_well", "max_abs_t_err"),
        ("oracle_1_complex_optical_square_well", "max_sigma_abs_rel_err"),
        ("oracle_1_complex_optical_square_well", "siegel_passivity_max_abs_S"),
        ("oracle_2_dirac_square_well", "max_abs_t_plus_err"),
        ("oracle_2_dirac_square_well", "max_abs_t_minus_err"),
        ("oracle_2_dirac_square_well", "sr_vs_nr_relativistic_shift"),
        ("oracle_3_hydrogenic_coulomb", "max_bound_dirac_rel_err"),
        ("oracle_3_hydrogenic_coulomb", "max_coulomb_continuum_t_err"),
        ("oracle_3_hydrogenic_coulomb", "max_stobbe_dipole_rel_err"),
        ("oracle_4_poschl_teller", "max_abs_delta_err_rad"),
        ("oracle_5_slater_lowdin", "max_rel_err"),
        ("oracle_6_mms_convergence", "empirical_rk4_order_nr"),
        ("oracle_6_mms_convergence", "finest_nr_err_rad"),
    ]
    for ok, mk in keys_check:
        v_o = float(t0_orig[ok][mk])
        v_n = float(t0_new[ok][mk])
        t0_cmp[f"{ok}.{mk}"] = {
            "orig": v_o,
            "rerun": v_n,
            "abs_diff": abs(v_n - v_o),
            "rel_diff": abs(v_n - v_o) / max(abs(v_o), 1e-30),
        }

    # 2. Rerun Z=1..103 SCF audit
    t_z0 = time.perf_counter()
    rows = []
    for z in range(1, 104):
        at = taris.solve_atom(z, relativistic=True)
        q_err = abs(_loggrid_integral(at.r, at.rho_rad) - float(z))
        orb_err = max(
            abs(_loggrid_integral(at.r, orb.p ** 2 + orb.q ** 2) - 1.0)
            for orb in at.orbitals
        )
        rows.append({
            "z": int(z),
            "symbol": at.symbol,
            "converged": bool(at.converged),
            "n_iter": int(at.iterations),
            "max_dv_residual": float(at.max_dv_residual),
            "charge_err": float(q_err),
            "max_orb_norm_err": float(orb_err),
        })
    z_wall = time.perf_counter() - t_z0
    z_new = {
        "n_elements": len(rows),
        "all_converged": all(r["converged"] for r in rows),
        "max_charge_err": max(r["charge_err"] for r in rows),
        "max_orb_norm_err": max(r["max_orb_norm_err"] for r in rows),
        "wall_s": z_wall,
        "rows": rows,
    }
    (OUT_DIR / "pub1_z103_audit.json").write_text(json.dumps(z_new, indent=2), encoding="utf-8")

    z_orig = json.loads((ORIG / "pub1_z103_audit.json").read_text())
    z_cmp = {
        "orig_all_converged": z_orig["all_converged"],
        "rerun_all_converged": z_new["all_converged"],
        "orig_max_charge_err": z_orig["max_charge_err"],
        "rerun_max_charge_err": z_new["max_charge_err"],
        "orig_max_orb_norm_err": z_orig["max_orb_norm_err"],
        "rerun_max_orb_norm_err": z_new["max_orb_norm_err"],
        "max_iter_diff": max(abs(a["n_iter"] - b["n_iter"]) for a, b in zip(z_orig["rows"], z_new["rows"])),
        "wall_s": z_wall,
    }

    diff_summary = {"tier0_wall_s": t0_wall, "tier0_comparison": t0_cmp, "z103_comparison": z_cmp}
    (OUT_DIR / "tier0_z103_diff.json").write_text(json.dumps(diff_summary, indent=2), encoding="utf-8")
    print(json.dumps(diff_summary, indent=2))


if __name__ == "__main__":
    main()
