#!/usr/bin/env python3
"""Sprint 3 Benchmark for Taris v0.2.0:
  - Exp 3A: 5-material optical-ELF IMFP benchmark (Al, Cu, Au, Si, MgO, 10 eV - 5 keV)
            comparing hl vs. mpse vs. penn vs. TPP-2M (+ real FEFF10 Cu loss.dat).
  - Exp 3B: Head-to-head parity against upstream FEFF10 REFERENCE/mpse.dat (Cu)
            and N_p-scaling benchmark (N_p = 1, 5, 16, 32, 64) on CPU 1T, CPU 14c OMP,
            CUDA sm_86 FP64/FP32 vs. local FEFF10 xsph.

Outputs:
  - benchmarks/v020_sprint3_results.json
  - benchmarks/figures_v020/fig_sprint3_imfp_and_feff10.{png,pdf}
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, EV_TO_RY, RY_TO_EV  # noqa: E402

FEFF10_CU_DIR = pathlib.Path(
    "/home/mohammed/Desktop/REAL-WORK/my_OWN_MsSpec/online_codes/feff10/feff10_github/examples/MPSE/Cu"
)
FEFF10_SEQ_BIN = pathlib.Path("/tmp/pure_upstream_bins/feff10_build/bin/Seq")
OUT_JSON = REPO_ROOT / "benchmarks" / "v020_sprint3_results.json"
FIG_DIR = REPO_ROOT / "benchmarks" / "figures_v020"


def _mrd_pct(y_test: np.ndarray, y_ref: np.ndarray) -> float:
    mask = np.isfinite(y_test) & np.isfinite(y_ref) & (y_ref > 0.0) & (y_test > 0.0) & (y_test < 1e4)
    if not np.any(mask):
        return float("nan")
    return float(100.0 * np.mean(np.abs(y_test[mask] - y_ref[mask]) / y_ref[mask]))


def _parse_feff10_reference_mpse() -> dict[str, Any]:
    ref_zip = FEFF10_CU_DIR / "REFERENCE.zip"
    if not ref_zip.is_file():
        return {"status": "missing"}
    with zipfile.ZipFile(ref_zip) as zf:
        mpse_txt = zf.read("REFERENCE/mpse.dat").decode("utf-8", errors="replace").splitlines()
        exc_txt = zf.read("REFERENCE/exc.dat").decode("utf-8", errors="replace").splitlines()

    rs_bohr, wp_ev = 0.0, 0.0
    rows = []
    for ln in mpse_txt:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("#HD#"):
            toks = s.split()
            rs_bohr = float(toks[1])
            wp_ev = float(toks[2])
            continue
        if s.startswith("#"):
            continue
        toks = s.split()
        if len(toks) >= 8:
            rows.append([float(v) for v in toks[:8]])
    arr = np.asarray(rows, dtype=np.float64)

    exc_rows = []
    for ln in exc_txt:
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.split()
        if len(toks) >= 4:
            exc_rows.append([float(v) for v in toks[:4]])
    exc_arr = np.asarray(exc_rows, dtype=np.float64)
    # FEFF10 xcpot.f90: col1=E-EF(eV), col2=Re(delta)(eV), col3=Im(delta)(eV), col4=Re(Z), col5=Im(Z), col6=|Z|, col7=arg(Z), col8=IMFP(A)
    return {
        "status": "ok",
        "rs_bohr": rs_bohr,
        "wp_ev": wp_ev,
        "e_ev": arr[:, 0],
        "re_delta_ev": arr[:, 1],
        "im_delta_ev": arr[:, 2],
        "z_abs": arr[:, 5],
        "imfp_angstrom": arr[:, 7],
        "exc_poles_omega_ev": exc_arr[:, 0],
        "exc_poles_gamma_ev": exc_arr[:, 1],
        "exc_poles_weight": exc_arr[:, 2],  # col 3 = gi (sum ~ 1)
    }


def run_exp3a_imfp() -> dict[str, Any]:
    e_ev = np.geomspace(10.0, 5000.0, 220)
    m50_2k = (e_ev >= 50.0) & (e_ev <= 2000.0)
    m50_5k = (e_ev >= 50.0) & (e_ev <= 5000.0)
    materials = ["Al", "Cu", "Au", "Si", "MgO"]
    out: dict[str, Any] = {"energies_ev": e_ev.tolist(), "materials": {}}

    for mat in materials:
        elf_data = taris.get_optical_elf(mat)
        rho, nv, mw, eg = taris.TPP2M_MATERIALS[mat]
        imfp_tpp = taris.tpp2m_imfp_angstrom(
            e_ev, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg
        )
        wp_hl = math.sqrt(12.0 / (elf_data.rs_ref_bohr ** 3)) * RY_TO_EV
        with taris.PoleSet.from_poles([wp_hl], [0.0], [1.0], wp_hl, gap_ev=0.0) as p_hl:
            se_hl = p_hl.eval_self_energy(e_ev, elf_data.rs_ref_bohr, relativity="sr")

        with elf_data.fit_poles(n_poles=32, method="kas_equal_area", broaden_poles=False) as p_opt:
            se_mpse = p_opt.eval_self_energy(
                e_ev, elf_data.rs_ref_bohr,
                mpse_config=taris.MpseConfig(dispersion="lundqvist", scaling="uniform"),
                relativity="sr",
            )
            se_penn = p_opt.eval_self_energy(
                e_ev, elf_data.rs_ref_bohr,
                mpse_config=taris.MpseConfig(dispersion="penn_fpa", scaling="uniform"),
                relativity="sr",
            )
            n_fit = p_opt.n_poles

        # Also check smoothness of broadened poles (n_poles=16) to guard against ripples
        with elf_data.fit_poles(n_poles=16, method="kas_equal_area", broaden_poles=True, min_gamma_ev=0.25) as p_br:
            se_br = p_br.eval_self_energy(
                e_ev[m50_2k], elf_data.rs_ref_bohr,
                mpse_config=taris.MpseConfig(dispersion="lundqvist", scaling="uniform"),
                relativity="sr",
            )
            br_max_step = float(np.max(np.abs(np.diff(se_br.imfp_angstrom) / se_br.imfp_angstrom[:-1])))

        rec: dict[str, Any] = {
            "rs_ref_bohr": elf_data.rs_ref_bohr,
            "wp_ref_ev": elf_data.omega_p_ref_ev,
            "gap_ev": elf_data.gap_ev,
            "n_poles_fit": n_fit,
            "broadened_max_step": br_max_step,
            "imfp_tpp2m": imfp_tpp.tolist(),
            "imfp_hl": [float(v) if (np.isfinite(v) and v < 1e6) else None for v in se_hl.imfp_angstrom],
            "imfp_mpse": [float(v) if (np.isfinite(v) and v < 1e6) else None for v in se_mpse.imfp_angstrom],
            "imfp_penn": [float(v) if (np.isfinite(v) and v < 1e6) else None for v in se_penn.imfp_angstrom],
            "mrd_50_2000_pct": {
                "hl": _mrd_pct(se_hl.imfp_angstrom[m50_2k], imfp_tpp[m50_2k]),
                "mpse": _mrd_pct(se_mpse.imfp_angstrom[m50_2k], imfp_tpp[m50_2k]),
                "penn": _mrd_pct(se_penn.imfp_angstrom[m50_2k], imfp_tpp[m50_2k]),
            },
            "mrd_50_5000_pct": {
                "hl": _mrd_pct(se_hl.imfp_angstrom[m50_5k], imfp_tpp[m50_5k]),
                "mpse": _mrd_pct(se_mpse.imfp_angstrom[m50_5k], imfp_tpp[m50_5k]),
                "penn": _mrd_pct(se_penn.imfp_angstrom[m50_5k], imfp_tpp[m50_5k]),
            },
        }
        if mat == "MgO":
            with elf_data.fit_poles(n_poles=16) as p_mgo:
                se_sub = p_mgo.eval_self_energy([0.0, 2.0, 5.0, 7.7], elf_data.rs_ref_bohr)
                rec["subgap_im_max_ev"] = float(np.max(se_sub.im_sigma_mag_ev))
        out["materials"][mat] = rec

    # Bonus real FEFF10 Cu loss.dat curve (9,628 optical points!)
    loss_path = FEFF10_CU_DIR / "loss.dat"
    if loss_path.is_file():
        cu_loss = taris.load_elf_file(loss_path, omega_p_ref_ev=0.0)
        rho, nv, mw, eg = taris.TPP2M_MATERIALS["Cu"]
        imfp_tpp_cu = taris.tpp2m_imfp_angstrom(e_ev, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg)
        with cu_loss.fit_poles(n_poles=32, method="kas_equal_area", broaden_poles=False) as p_feff:
            se_mpse_l = p_feff.eval_self_energy(e_ev, 2.669, mpse_config=taris.MpseConfig(dispersion="lundqvist", scaling="uniform"))
            se_penn_l = p_feff.eval_self_energy(e_ev, 2.669, mpse_config=taris.MpseConfig(dispersion="penn_fpa", scaling="uniform"))
        out["cu_feff10_loss"] = {
            "n_points": int(cu_loss.omega_ev.size),
            "imfp_mpse": [float(v) if (np.isfinite(v) and v < 1e6) else None for v in se_mpse_l.imfp_angstrom],
            "imfp_penn": [float(v) if (np.isfinite(v) and v < 1e6) else None for v in se_penn_l.imfp_angstrom],
            "mrd_50_2000_pct": {
                "mpse": _mrd_pct(se_mpse_l.imfp_angstrom[m50_2k], imfp_tpp_cu[m50_2k]),
                "penn": _mrd_pct(se_penn_l.imfp_angstrom[m50_2k], imfp_tpp_cu[m50_2k]),
            },
            "mrd_50_5000_pct": {
                "mpse": _mrd_pct(se_mpse_l.imfp_angstrom[m50_5k], imfp_tpp_cu[m50_5k]),
                "penn": _mrd_pct(se_penn_l.imfp_angstrom[m50_5k], imfp_tpp_cu[m50_5k]),
            },
        }
    return out


def run_exp3b_feff10_parity_and_scaling() -> dict[str, Any]:
    ref = _parse_feff10_reference_mpse()
    out: dict[str, Any] = {"reference_status": ref["status"]}
    if ref["status"] == "ok":
        e_ref = ref["e_ev"]
        rs_ref = ref["rs_bohr"]
        wp_ref = ref["wp_ev"]
        # 1) Feed exact FEFF10 loss.dat into Taris (n_poles=32, sharp Kas M_-1 poles like FEFF10)
        cu_loss = taris.load_elf_file(FEFF10_CU_DIR / "loss.dat", omega_p_ref_ev=0.0)
        with cu_loss.fit_poles(n_poles=32, method="kas_equal_area", broaden_poles=False) as p32:
            se32 = p32.eval_self_energy(
                e_ref, rs_ref,
                mpse_config=taris.MpseConfig(dispersion="lundqvist", scaling="uniform"),
                relativity="nr",
            )
        # 2) Feed exact FEFF10 exc.dat poles into Taris (bin 98 -> 64 max poles, exact f-sum weights)
        w_exc = ref["exc_poles_omega_ev"]
        gi_exc = ref["exc_poles_weight"]
        edges = np.linspace(0, len(w_exc), 65, dtype=int)
        wm_list, fm_list = [], []
        for b in range(64):
            i0, i1 = int(edges[b]), int(edges[b + 1])
            if i1 <= i0:
                continue
            gb = float(np.sum(gi_exc[i0:i1]))
            mb = float(np.sum(gi_exc[i0:i1] * w_exc[i0:i1] ** 2))
            if gb > 0.0 and mb > 0.0:
                wm_list.append(math.sqrt(mb / gb))
                fm_list.append(mb)
        wm_arr = np.asarray(wm_list, dtype=np.float64)
        fm_arr = np.asarray(fm_list, dtype=np.float64)
        wp_tot_exc = math.sqrt(float(np.sum(fm_arr)))
        wt_exc = fm_arr / (wp_tot_exc ** 2)
        with taris.PoleSet.from_poles(wm_arr, np.zeros_like(wm_arr), wt_exc, wp_tot_exc) as p_exc:
            se_exc = p_exc.eval_self_energy(
                e_ref, rs_ref,
                mpse_config=taris.MpseConfig(dispersion="lundqvist", scaling="uniform"),
                relativity="nr",
            )
        # 3) Single-pole HL at same rs_ref for comparison
        with taris.PoleSet.from_poles([wp_ref], [0.0], [1.0], wp_ref) as p_hl:
            se_hl = p_hl.eval_self_energy(e_ref, rs_ref, relativity="nr")

        # Note FEFF10 REFERENCE/mpse.dat uses negative Im Sigma convention; Taris outputs |Im Sigma| >= 0
        im_ref_mag = np.abs(ref["im_delta_ev"])
        imfp_ref = ref["imfp_angstrom"]
        m_hi = (e_ref >= 30.0) & (e_ref <= 365.0) & (imfp_ref < 500.0)
        out["parity"] = {
            "rs_bohr": rs_ref,
            "wp_ev": wp_ref,
            "n_exc_poles": int(wt_exc.size),
            "e_ev": e_ref.tolist(),
            "feff10_im_ev": im_ref_mag.tolist(),
            "feff10_imfp_ang": imfp_ref.tolist(),
            "taris_loss32_im_ev": se32.im_sigma_mag_ev.tolist(),
            "taris_loss32_imfp_ang": se32.imfp_angstrom.tolist(),
            "taris_exc_im_ev": se_exc.im_sigma_mag_ev.tolist(),
            "taris_exc_imfp_ang": se_exc.imfp_angstrom.tolist(),
            "taris_hl_imfp_ang": se_hl.imfp_angstrom.tolist(),
            "mrd_imfp_30_365_pct": {
                "loss32_vs_feff10": _mrd_pct(se32.imfp_angstrom[m_hi], imfp_ref[m_hi]),
                "exc_vs_feff10": _mrd_pct(se_exc.imfp_angstrom[m_hi], imfp_ref[m_hi]),
                "hl_vs_feff10": _mrd_pct(se_hl.imfp_angstrom[m_hi], imfp_ref[m_hi]),
            },
            "pearson_im_30_365": {
                "loss32_vs_feff10": float(np.corrcoef(se32.im_sigma_mag_ev[m_hi], im_ref_mag[m_hi])[0, 1]),
                "exc_vs_feff10": float(np.corrcoef(se_exc.im_sigma_mag_ev[m_hi], im_ref_mag[m_hi])[0, 1]),
                "hl_vs_feff10": float(np.corrcoef(se_hl.im_sigma_mag_ev[m_hi], im_ref_mag[m_hi])[0, 1]),
            },
        }

    # N_p scaling benchmark on identical 45-atom Cu cluster, 37 energies (10 - 500 eV)
    cl = taris.make_fcc_cluster("Cu", lattice_constant_angstrom=3.615, radius_angstrom=4.5, core_hole_label="2p")
    energies = np.geomspace(15.0, 500.0, 37)
    mt = taris.build_muffintin(cl, xc="mpse", backend="cpu", precision="fp64")
    cu_loss = taris.load_elf_file(FEFF10_CU_DIR / "loss.dat", omega_p_ref_ev=0.0)

    np_list = [1, 5, 16, 32, 64]
    has_gpu = taris.gpu_available()
    scaling: dict[str, Any] = {
        "n_atoms": int(cl.n_atoms),
        "n_energies": int(energies.size),
        "n_poles": np_list,
        "cpu_omp_ms": [],
        "cpu_1t_ms": [],
        "gpu_fp64_ms": [],
        "gpu_fp64_cold_ms": [],
        "gpu_fp32_ms": [],
        "gpu_fp64_max_dt": [],
        "feff10_xsph_hl_ms": None,
        "feff10_xsph_mpse_status": "upstream gfortran STOP 6 (TOO MANY REGIONS in csigma.f90)",
    }

    # Time single-thread CPU cleanly in subprocesses so OpenMP thread pool is strictly 1 thread
    t_1t_code = """
import json, pathlib, sys, numpy as np
sys.path.insert(0, sys.argv[1])
import taris, time
cl = taris.make_fcc_cluster("Cu", 3.615, 4.5, "2p")
energies = np.geomspace(15.0, 500.0, 37)
mt = taris.build_muffintin(cl, xc="mpse", backend="cpu", precision="fp64")
cu_loss = taris.load_elf_file(sys.argv[2], omega_p_ref_ev=0.0)
out = []
for npoles in [1, 5, 16, 32, 64]:
    with cu_loss.fit_poles(n_poles=npoles, broaden_poles=False) as ps:
        # warmup
        taris.compute_tmatrix(mt, energies, backend="cpu", precision="fp64", poles=ps)
        ts = []
        for _ in range(3):
            t0 = time.perf_counter()
            taris.compute_tmatrix(mt, energies, backend="cpu", precision="fp64", poles=ps)
            ts.append((time.perf_counter() - t0) * 1000.0)
        out.append(float(np.median(ts)))
print(json.dumps(out))
"""
    env1 = dict(os.environ)
    env1["OMP_NUM_THREADS"] = "1"
    env1["OPENBLAS_NUM_THREADS"] = "1"
    p1 = subprocess.run(
        [sys.executable, "-c", t_1t_code, str(REPO_ROOT / "python"), str(FEFF10_CU_DIR / "loss.dat")],
        env=env1, capture_output=True, text=True, timeout=180,
    )
    if p1.returncode == 0:
        scaling["cpu_1t_ms"] = json.loads(p1.stdout.strip().splitlines()[-1])

    for idx_np, npoles in enumerate(np_list):
        with cu_loss.fit_poles(n_poles=npoles, broaden_poles=False) as ps:
            t_ref = taris.compute_tmatrix(mt, energies, backend="cpu", precision="fp64", poles=ps)
            ts = []
            for _ in range(3):
                t0 = time.perf_counter()
                taris.compute_tmatrix(mt, energies, backend="cpu", precision="fp64", poles=ps)
                ts.append((time.perf_counter() - t0) * 1000.0)
            scaling["cpu_omp_ms"].append(float(np.median(ts)))

            if has_gpu:
                # Cold GPU timing (distinct energy jitter forces parallel host MPSE table build + H2D upload)
                e_cold = energies * (1.0 + 1e-8 * (idx_np + 1))
                t0 = time.perf_counter()
                taris.compute_tmatrix(mt, e_cold, backend="gpu", precision="fp64", poles=ps)
                scaling["gpu_fp64_cold_ms"].append((time.perf_counter() - t0) * 1000.0)

                # Warm GPU timing (table resident in GPU LRU cache)
                t_g64 = taris.compute_tmatrix(mt, energies, backend="gpu", precision="fp64", poles=ps)
                tg64 = []
                for _ in range(3):
                    t0 = time.perf_counter()
                    taris.compute_tmatrix(mt, energies, backend="gpu", precision="fp64", poles=ps)
                    tg64.append((time.perf_counter() - t0) * 1000.0)
                scaling["gpu_fp64_ms"].append(float(np.median(tg64)))
                scaling["gpu_fp64_max_dt"].append(float(np.max(np.abs(t_ref.t_all - t_g64.t_all))))

                taris.compute_tmatrix(mt, energies, backend="gpu", precision="fp32", poles=ps)
                tg32 = []
                for _ in range(3):
                    t0 = time.perf_counter()
                    taris.compute_tmatrix(mt, energies, backend="gpu", precision="fp32", poles=ps)
                    tg32.append((time.perf_counter() - t0) * 1000.0)
                scaling["gpu_fp32_ms"].append(float(np.median(tg32)))

    # Time pure FEFF10 xsph MPSE 0 (HL) on 45-atom Cu cluster as real baseline
    if (FEFF10_SEQ_BIN / "xsph").is_file():
        with tempfile.TemporaryDirectory() as td:
            dp = pathlib.Path(td)
            shutil.copy(FEFF10_CU_DIR / "loss.dat", dp / "loss.dat")
            lines = (FEFF10_CU_DIR / "feff.inp").read_text().splitlines()
            out_lines, in_at, n_at = [], False, 0
            for ln in lines:
                if ln.startswith("CONTROL"):
                    ln = "CONTROL 1 1 1 0 0 0"
                elif ln.startswith("SCF"):
                    ln = "SCF 3.8 0 5 0.2 1"
                elif ln.startswith("MPSE"):
                    ln = "MPSE 0"
                if ln.strip() == "ATOMS":
                    in_at = True
                    out_lines.append(ln)
                    continue
                if in_at:
                    if ln.strip() == "END":
                        out_lines.append(ln)
                        break
                    if n_at < 45:
                        out_lines.append(ln)
                        n_at += 1
                else:
                    out_lines.append(ln)
            if out_lines[-1].strip() != "END":
                out_lines.append("END")
            (dp / "feff.inp").write_text("\n".join(out_lines) + "\n")
            for st in ("rdinp", "atomic", "pot"):
                subprocess.run([str(FEFF10_SEQ_BIN / st)], cwd=td, capture_output=True)
            tx = []
            for _ in range(3):
                t0 = time.perf_counter()
                p = subprocess.run([str(FEFF10_SEQ_BIN / "xsph")], cwd=td, capture_output=True)
                if p.returncode == 0:
                    tx.append((time.perf_counter() - t0) * 1000.0)
            if tx:
                scaling["feff10_xsph_hl_ms"] = float(np.median(tx))

    out["scaling"] = scaling
    return out


def plot_sprint3(res: dict[str, Any]) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 8.2,
        "axes.titlesize": 8.9,
        "axes.labelsize": 8.1,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 6.4,
        "axes.linewidth": 0.75,
        "lines.linewidth": 1.5,
        "axes.grid": True,
        "grid.alpha": 0.22,
        "grid.linewidth": 0.5,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E2E8F0",
    })
    BLUE, VERM, GREEN, PURPLE, AMBER, BLACK = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#1A1A1A"

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.6))
    fig.subplots_adjust(wspace=0.26, hspace=0.33)
    e_ev = np.asarray(res["exp3a"]["energies_ev"])

    # (a) Cu IMFP: HL vs MPSE vs Penn vs FEFF10 loss.dat vs TPP-2M
    ax = axes[0, 0]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    cu = res["exp3a"]["materials"]["Cu"]
    def _arr(xs): return np.array([np.nan if v is None else v for v in xs], dtype=np.float64)
    ax.loglog(e_ev, cu["imfp_tpp2m"], color=BLACK, lw=1.7, label="TPP-2M (optical ref)")
    ax.loglog(e_ev, _arr(cu["imfp_hl"]), color=VERM, ls="--", lw=1.4, label=f"1-pole HL (MRD {cu['mrd_50_2000_pct']['hl']:.1f}%)")
    ax.loglog(e_ev, _arr(cu["imfp_mpse"]), color=BLUE, lw=1.6, label=f"MPSE preset (MRD {cu['mrd_50_2000_pct']['mpse']:.1f}%)")
    ax.loglog(e_ev, _arr(cu["imfp_penn"]), color=GREEN, ls="-.", lw=1.45, label=f"Penn FPA (MRD {cu['mrd_50_2000_pct']['penn']:.1f}%)")
    if "cu_feff10_loss" in res["exp3a"]:
        fl = res["exp3a"]["cu_feff10_loss"]
        ax.loglog(e_ev, _arr(fl["imfp_mpse"]), color=PURPLE, ls=":", lw=1.6, label=f"MPSE FEFF10 loss.dat ({fl['mrd_50_2000_pct']['mpse']:.1f}%)")
    ax.set_xlim(10, 5000); ax.set_ylim(2, 120)
    ax.set_xticks([10, 30, 100, 300, 1000, 3000, 5000])
    ax.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xlabel("Kinetic energy $E - E_F$ (eV)")
    ax.set_ylabel(r"IMFP $\lambda(E)$ ($\mathrm{\AA}$)")
    ax.set_title("(a) Cu IMFP (10 eV – 5 keV) vs. TPP-2M")
    ax.legend(loc="upper left", fontsize=6.1)

    # (b) 5-material MRD (%) bar chart (50 - 2000 eV vs TPP-2M)
    ax = axes[0, 1]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    mats = ["Al", "Cu", "Au", "Si", "MgO"]
    x = np.arange(len(mats))
    w = 0.26
    hl_m = [res["exp3a"]["materials"][m]["mrd_50_2000_pct"]["hl"] for m in mats]
    mp_m = [res["exp3a"]["materials"][m]["mrd_50_2000_pct"]["mpse"] for m in mats]
    pn_m = [res["exp3a"]["materials"][m]["mrd_50_2000_pct"]["penn"] for m in mats]
    ax.bar(x - w, hl_m, w, color=VERM, alpha=0.88, label="1-pole HL")
    ax.bar(x, mp_m, w, color=BLUE, alpha=0.90, label="MPSE (optical ELF)")
    ax.bar(x + w, pn_m, w, color=GREEN, alpha=0.90, label="Full Penn (FPA)")
    ax.set_xticks(x); ax.set_xticklabels(mats)
    ax.set_ylim(0, 48)
    ax.set_ylabel("Mean relative dev. vs. TPP-2M (%)")
    ax.set_title("(b) 5-Material IMFP Error (50–2000 eV)")
    ax.legend(loc="upper left", fontsize=6.4)

    # (c) Head-to-head parity vs FEFF10 REFERENCE/mpse.dat (Cu, Rs=1.823 bohr)
    ax = axes[1, 0]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    par = res["exp3b"]["parity"]
    er = np.asarray(par["e_ev"])
    m = (er >= 10.0) & (er <= 365.0)
    ax.plot(er[m], np.asarray(par["feff10_imfp_ang"])[m], color=BLACK, lw=1.9, label="FEFF10 REFERENCE/mpse.dat")
    ax.plot(er[m], np.asarray(par["taris_exc_imfp_ang"])[m], color=BLUE, ls="--", lw=1.55,
            label=f"Taris on exc.dat (MRD {par['mrd_imfp_30_365_pct']['exc_vs_feff10']:.1f}%)")
    ax.plot(er[m], np.asarray(par["taris_loss32_imfp_ang"])[m], color=GREEN, ls="-.", lw=1.45,
            label=f"Taris on loss.dat 32p ({par['mrd_imfp_30_365_pct']['loss32_vs_feff10']:.1f}%)")
    ax.plot(er[m], np.asarray(par["taris_hl_imfp_ang"])[m], color=VERM, ls=":", lw=1.45,
            label=f"Taris 1-pole HL ({par['mrd_imfp_30_365_pct']['hl_vs_feff10']:.1f}%)")
    ax.set_xlim(0, 175); ax.set_ylim(0, 35)
    ax.set_xlabel("Energy above $E_F$ (eV)")
    ax.set_ylabel(r"IMFP $\lambda(E)$ ($\mathrm{\AA}$)")
    ax.set_title(r"(c) Parity vs. Upstream FEFF10 MPSE ($r_s=1.823$ bohr)")
    ax.legend(loc="upper right", fontsize=6.1)

    # (d) N_p scaling benchmark (O(1) radial cost in N_p)
    ax = axes[1, 1]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    sc = res["exp3b"]["scaling"]
    nps = np.asarray(sc["n_poles"])
    if sc["cpu_1t_ms"]:
        ax.plot(nps, sc["cpu_1t_ms"], "o-", color=AMBER, label="Taris CPU 1T (FP64)")
    ax.plot(nps, sc["cpu_omp_ms"], "s-", color=BLUE, label="Taris CPU 14c OMP (FP64)")
    if sc["gpu_fp64_ms"]:
        ax.plot(nps, sc["gpu_fp64_ms"], "^-", color=GREEN, label="Taris GPU sm_86 FP64 (warm)")
        if sc.get("gpu_fp64_cold_ms"):
            ax.plot(nps, sc["gpu_fp64_cold_ms"], "^--", color=GREEN, alpha=0.65, label="Taris GPU sm_86 FP64 (cold)")
        ax.plot(nps, sc["gpu_fp32_ms"], "d-", color=PURPLE, label="Taris GPU sm_86 FP32 (warm)")
    if sc["feff10_xsph_hl_ms"] is not None:
        ax.axhline(sc["feff10_xsph_hl_ms"], color=VERM, ls="--", lw=1.3,
                   label=f"FEFF10 xsph MPSE 0 (HL): {sc['feff10_xsph_hl_ms']:.0f} ms")
    ax.set_xscale("log", base=2); ax.set_xticks(nps); ax.set_xticklabels([str(n) for n in nps])
    ax.set_xlabel(r"Number of ELF poles $N_p$")
    ax.set_ylabel("Median T-matrix wall time (ms)")
    ax.set_title(f"(d) $N_p$-Scaling on {sc['n_atoms']}-atom Cu ({sc['n_energies']}E, sharp Kas)")
    ax.legend(loc="upper left", fontsize=5.8)

    fig.suptitle("Taris v0.2.0 Sprint 3: 5-Material Optical-ELF IMFP, FEFF10 MPSE Parity, and $N_p$-Scaling",
                 fontsize=10.1, fontweight="bold", y=0.985)
    fig.savefig(FIG_DIR / "fig_sprint3_imfp_and_feff10.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(FIG_DIR / "fig_sprint3_imfp_and_feff10.png", dpi=220, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig_sprint3_imfp_and_feff10.png'}")


def main() -> None:
    print("Running Sprint 3 Experiment 3A (5-material IMFP)...")
    exp3a = run_exp3a_imfp()
    for m, rec in exp3a["materials"].items():
        d = rec["mrd_50_2000_pct"]
        print(f"  {m:3s} (50-2000 eV MRD vs TPP-2M): HL={d['hl']:5.1f}% | MPSE={d['mpse']:5.1f}% | Penn={d['penn']:5.1f}%")
    if "cu_feff10_loss" in exp3a:
        fl = exp3a["cu_feff10_loss"]["mrd_50_2000_pct"]
        print(f"  Cu FEFF10 loss.dat ({exp3a['cu_feff10_loss']['n_points']} pts): MPSE={fl['mpse']:5.1f}% | Penn={fl['penn']:5.1f}%")

    print("Running Sprint 3 Experiment 3B (FEFF10 MPSE parity & N_p scaling)...")
    exp3b = run_exp3b_feff10_parity_and_scaling()
    if "parity" in exp3b:
        print("  FEFF10 REFERENCE/mpse.dat MRD (30-365 eV):", exp3b["parity"]["mrd_imfp_30_365_pct"])
        print("  FEFF10 Im Sigma Pearson r (30-365 eV):    ", exp3b["parity"]["pearson_im_30_365"])
    sc = exp3b["scaling"]
    print("  N_p scaling:", sc["n_poles"])
    print("    CPU 1T  (ms):", [round(v, 2) for v in sc["cpu_1t_ms"]])
    print("    CPU OMP (ms):", [round(v, 2) for v in sc["cpu_omp_ms"]])
    print("    GPU F64 (ms):", [round(v, 2) for v in sc["gpu_fp64_ms"]])
    print("    GPU F32 (ms):", [round(v, 2) for v in sc["gpu_fp32_ms"]])
    print("    FEFF10 xsph HL (ms):", sc["feff10_xsph_hl_ms"])

    payload = {"exp3a": exp3a, "exp3b": exp3b}
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    plot_sprint3(payload)


if __name__ == "__main__":
    main()
