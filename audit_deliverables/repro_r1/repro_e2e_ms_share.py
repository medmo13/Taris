#!/usr/bin/env python3
"""Measure End-to-End Single-Site vs Cluster Multiple-Scattering Runtime Share (Amdahl's Law Audit)
across both paper-sized clusters (40-50 atoms) and realistic converged PED/XPD/XANES clusters (150-400+ atoms)."""

from __future__ import annotations

import contextlib
import io
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
from ase.build import bulk

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "benchmarks"))

PURE_MSSPEC_SRC = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/phagen&msspec/standard/msspec_python3/src")
sys.path.insert(0, str(PURE_MSSPEC_SRC))

import taris  # noqa: E402
from taris.constants import RY_TO_EV  # noqa: E402
import msspec  # noqa: E402
from msspec.calculator import MSSPEC  # noqa: E402
import run_v014_diamond_zincblende_xanes_eels as dz_mod  # noqa: E402

EDAC_FAST_BIN = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/edac/edac_fast")
EDAC_O2_BIN = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/spec_CODES/edac0/edac_github_copy/edac")


def measure_edac_scaling() -> list[dict]:
    """Measure EDAC 2D stereogram (39x60) MS time vs Taris single-site gen+export across N = 50, 160, 405 atoms
    (both ordered and thermally disordered sigma=0.08 A!)."""
    rows = []
    b_cu = bulk("Cu", "fcc", a=3.615, cubic=True)
    for radius, disorder in [(5.2, False), (7.2, False), (8.5, False)]:
        slab = taris.surface.make_surface_slab("Cu", facet=(0, 0, 1), layers=9, a=3.615, repeat=(9, 9, 1))
        cl_base = taris.surface.carve_surface_cluster(
            slab, radius=radius, shape="hemisphere", absorber="subsurface", core_hole="2p", as_cluster=True
        )
        pos = cl_base.positions_angstrom.copy()
        n_at = len(pos)
        if disorder:
            rng = np.random.default_rng(42)
            pos[1:] += rng.normal(0.0, 0.08, size=(n_at - 1, 3))
        cl = taris.Cluster(
            symbols=["Cu"] * n_at,
            positions_angstrom=pos,
            absorber_index=cl_base.absorber_index,
            core_hole_labels=["2p" if i == cl_base.absorber_index else None for i in range(n_at)],
        )

        e_grid = [260.0, 280.0, 297.0, 315.0, 335.0]
        calc_gpu = taris.Calculator(
            spectroscopy="PED", xc="hl", relativity="sr", backend="gpu", precision="fp32",
            lmax_mode="imposed", imposed_lmax=12, cache=False,
        )
        _ = calc_gpu.calculate(cl, kinetic_energy=[297.0], level="2p")

        with tempfile.TemporaryDirectory() as td:
            dp = pathlib.Path(td)
            t0 = time.perf_counter()
            res = calc_gpu.calculate(cl, kinetic_energy=e_grid, level="2p")
            t_calc = time.perf_counter() - t0
            ex = res.export_edac(dp / "tar", comp="tmatrix")
            t_gen_export = time.perf_counter() - t0

            mt = res.muffintin
            a2p = mt.atom_to_proto
            abs_idx = int(cl.absorber_index)
            r_abs = cl.positions_angstrom[abs_idx]
            imfp_mid = float(res.tmatrix.imfp_angstrom[2])
            v0_ev = max(0.0, -float(np.real(res.tmatrix.v0_ry[2]) * RY_TO_EV))

            # Build EDAC 2D stereogram (39x60 = 2340 angles, orders 1..4)
            lines = [
                "verbose off",
                "cluster surface off",
                "cluster reference-point l(A) 0 0 0",
                "cluster Rmax l(A) 40",
            ]
            for i in range(n_at):
                rel = cl.positions_angstrom[i] - r_abs
                if disorder:
                    lines.append(f"add cluster atom {int(a2p[i]) + 1} l(A) {rel[0]:.6f} {rel[1]:.6f} {rel[2]:.6f}")
                else:
                    lines.append(f"add cluster atom Cu l(A) {rel[0]:.6f} {rel[1]:.6f} {rel[2]:.6f}")
            lines.extend([
                f"cluster natoms {n_at}",
                "emitters 1 l(A)",
                "       0 0 0 0",
                "initial state 2p",
                "polarization LPx",
                "movable cluster",
                "beta 45",
                "emission energy E(eV) 297 297 1",
                f"imfp inline 1 l(A) {imfp_mid:.5f}",
                f"V0 E(eV) {v0_ev:.5f}",
                "lmax 12",
                "iteration recursion",
                "orders 1 4",
                "muffin-tin",
            ])

            # Native EDAC run (only for ordered Cu since EDAC native handles Cu symbol)
            t_edac_nat_tot = None
            if not disorder:
                s_nat = "\n".join(lines + [
                    "temperature 293 343",
                    "emission angle window 0",
                    "emission angle theta 0 76 39",
                    "emission angle phi 0 354 60",
                    "scan pd nat.out",
                    "end",
                ])
                (dp / "nat.ms").write_text(s_nat, encoding="utf-8")
                tn0 = time.perf_counter()
                subprocess.run([str(EDAC_FAST_BIN), "nat.ms"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                t_edac_nat_tot = time.perf_counter() - tn0

            # Injected Taris + EDAC MS-only run (matching run_pub1_stereograms.py injection)
            sc_p = next((ip for ip in range(mt.n_prototypes) if ip != int(a2p[abs_idx])), int(a2p[abs_idx]))
            inj_lines = list(lines)
            inj_lines.append(f"scatterer 0 {str(ex[f'proto_{sc_p}'].relative_to(dp))}")
            inj_lines.append(f"rmat {str(ex['rmat'].relative_to(dp))}")
            inj_lines.extend([
                "temperature 293 343",
                "emission angle window 0",
                "emission angle theta 0 76 39",
                "emission angle phi 0 354 60",
                "scan pd inj.out",
                "end",
            ])
            (dp / "inj.ms").write_text("\n".join(inj_lines), encoding="utf-8")
            tm0 = time.perf_counter()
            subprocess.run([str(EDAC_FAST_BIN), "inj.ms"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            t_edac_ms = time.perf_counter() - tm0

            tot_taris_e2e = t_gen_export + t_edac_ms
            rec = {
                "solver": "EDAC (-O3 -march=native, 39x60 2D stereogram, order 4)",
                "radius_ang": radius,
                "disordered": disorder,
                "n_atoms": n_at,
                "n_prototypes": int(mt.n_prototypes),
                "taris_gpu_calc_s": t_calc,
                "taris_gpu_gen_export_s": t_gen_export,
                "edac_ms_s": t_edac_ms,
                "taris_e2e_total_s": tot_taris_e2e,
                "taris_single_site_share_pct": 100.0 * t_gen_export / tot_taris_e2e,
                "ms_share_pct": 100.0 * t_edac_ms / tot_taris_e2e,
                "edac_native_total_s": t_edac_nat_tot,
                "e2e_speedup_vs_native": (t_edac_nat_tot / tot_taris_e2e) if t_edac_nat_tot else None,
            }
            rows.append(rec)
            print(f"[EDAC] R={radius}A dis={disorder} N={n_at} (Np={mt.n_prototypes}): Taris gen+exp={t_gen_export:.3f}s ({rec['taris_single_site_share_pct']:.1f}%), MS={t_edac_ms:.3f}s ({rec['ms_share_pct']:.1f}%), NatTot={t_edac_nat_tot}", flush=True)
    return rows


def measure_kkr_fms_xanes_share() -> dict:
    """Measure Taris single-site vs KKR Full-Multiple-Scattering O(N^3) share on 63-site (47 GaAs + 16 ES) 42-energy XANES."""
    solver = dz_mod.ExactKKRSolver(lmax=3)
    b = bulk("GaAs", "zincblende", a=5.653, cubic=True)
    cl_base = taris.surface.carve_surface_cluster(
        b.repeat((3, 3, 3)), radius=6.2, shape="sphere", absorber="bulk",
        absorber_symbol="As", core_hole="1s", as_cluster=True,
    )
    cl_es = taris.surface.add_empty_spheres(cl_base, r_min=0.95, max_empty_spheres=16)
    e_kin = np.linspace(2.5, 70.0, 42)
    calc = taris.Calculator(
        spectroscopy="XAS", xc="hl", relativity="sr", backend="cpu", precision="fp64",
        lmax_mode="imposed", imposed_lmax=3, cache=False,
    )
    _ = calc.calculate(cl_es, kinetic_energy=[10.0], level="1s")
    t0 = time.perf_counter()
    res = calc.calculate(cl_es, kinetic_energy=e_kin, level="1s")
    t_ss = time.perf_counter() - t0
    t1 = time.perf_counter()
    _ = solver.solve_fms_ldos(cl_es.positions_angstrom, res)
    t_fms = time.perf_counter() - t1
    tot = t_ss + t_fms
    return {
        "solver": "ExactKKRSolver FMS (O(N^3) dense LU, lmax=3, 42 energies)",
        "n_sites": int(cl_es.n_atoms),
        "n_prototypes": int(res.muffintin.n_prototypes),
        "taris_cpu_omp_s": t_ss,
        "kkr_fms_s": t_fms,
        "total_s": tot,
        "taris_share_pct": 100.0 * t_ss / tot,
        "fms_share_pct": 100.0 * t_fms / tot,
    }


def measure_edac_O2_vs_O3() -> dict:
    """Compare EDAC compiled with -O2 (upstream benchmark binary) vs -O3 -march=native (edac_fast) on cu4.ms."""
    cu4 = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/edac/t/cu4.ms").read_text()
    s = cu4.replace("t/cu4.cl", "cu4.cl").replace("t/cu4.ms.out", "out.pd")
    s = "\n".join(ln for ln in s.splitlines() if not ln.strip().startswith("emission angle") and not ln.strip().startswith("scan pd") and ln.strip() != "end")
    s += "\nemission angle theta 0 76 39\nemission angle phi 0 354 60\nscan pd out.pd\nend\n"
    t_o2, t_o3 = [], []
    with tempfile.TemporaryDirectory() as td:
        (pathlib.Path(td) / "in.ms").write_text(s)
        for _ in range(3):
            a = time.perf_counter()
            subprocess.run([str(EDAC_O2_BIN), "in.ms"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            t_o2.append(time.perf_counter() - a)
            b = time.perf_counter()
            subprocess.run([str(EDAC_FAST_BIN), "in.ms"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            t_o3.append(time.perf_counter() - b)
    return {
        "edac_O2_generic_median_s": float(np.median(t_o2)),
        "edac_O3_march_native_median_s": float(np.median(t_o3)),
        "O2_handicap_ratio": float(np.median(t_o2) / np.median(t_o3)),
    }


def main() -> None:
    edac_rows = measure_edac_scaling()
    fms_row = measure_kkr_fms_xanes_share()
    edac_flags = measure_edac_O2_vs_O3()

    # Also summarize archived Suite B1/B2/B3 from pure_upstream_speed_results.json
    pure = json.loads((ROOT / "benchmarks" / "pure_upstream_speed_results.json").read_text())
    b1 = pure["suite_b1_msspec_e2e"]
    b2 = pure["suite_b2_edac_e2e"]
    b3 = pure["suite_b3_mscd_e2e"]
    archived_shares = {
        "B1_msspec_40at_1e_theta": {
            "native_gen_share_pct": 100.0 * b1["native_1e"]["gen"]["median_s"] / b1["native_1e"]["total"]["median_s"],
            "taris_gpu_gen_share_pct": 100.0 * b1["taris_gpu_fp32_1e"]["gen_export"]["median_s"] / b1["taris_gpu_fp32_1e"]["total"]["median_s"],
            "e2e_speedup": b1["native_1e"]["total"]["median_s"] / b1["taris_gpu_fp32_1e"]["total"]["median_s"],
        },
        "B1_msspec_40at_21e_1angle": {
            "native_gen_share_pct": 100.0 * b1["native_21e"]["gen"]["median_s"] / b1["native_21e"]["total"]["median_s"],
            "taris_gpu_gen_share_pct": 100.0 * b1["taris_gpu_fp32_21e"]["gen_export"]["median_s"] / b1["taris_gpu_fp32_21e"]["total"]["median_s"],
            "e2e_speedup": b1["native_21e"]["total"]["median_s"] / b1["taris_gpu_fp32_21e"]["total"]["median_s"],
        },
        "B2_edac_50at_1e_theta": {
            "native_gen_share_pct": 100.0 * b2["implied_edac_gen_s"] / b2["native_total"]["median_s"],
            "taris_gpu_gen_share_pct": 100.0 * b2["taris_gpu_fp32"]["gen_export"]["median_s"] / b2["taris_gpu_fp32"]["total"]["median_s"],
            "e2e_speedup": b2["native_total"]["median_s"] / b2["taris_gpu_fp32"]["total"]["median_s"],
        },
        "B3_mscd_26e_arpefs": {
            "taris_omp_gen_share_pct": 100.0 * b3["taris_cpu_omp"]["gen_export"]["median_s"] / b3["taris_cpu_omp"]["total"]["median_s"],
            "taris_gpu_gen_share_pct": 100.0 * b3["taris_gpu_fp32"]["gen_export"]["median_s"] / b3["taris_gpu_fp32"]["total"]["median_s"],
            "e2e_speedup_omp": b3["native_tables_ms"]["median_s"] / b3["taris_cpu_omp"]["total"]["median_s"],
        },
    }

    out = {
        "edac_2d_stereogram_scaling_e2e": edac_rows,
        "kkr_fms_63site_42e_xanes_e2e": fms_row,
        "edac_compiler_flag_O2_vs_O3_native": edac_flags,
        "archived_b1_b2_b3_shares": archived_shares,
    }
    (OUT_DIR / "e2e_ms_runtime_share.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
