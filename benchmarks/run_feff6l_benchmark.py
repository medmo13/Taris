#!/usr/bin/env python3
"""Benchmark Taris (v0.1.1) against local FEFF6L (Feff6ldist/feff6L.f) on 55-atom Cu(fcc)."""

from __future__ import annotations

import json
import pathlib
import shutil
import subprocess
import tempfile
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import sys
REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

import taris
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV
from run_v011_bulletproof_suite import compute_rfactors

FEFF_BIN = next(
    (p for p in [
        REPO_ROOT / "build_repro" / "upstream_bins" / "feff6l_O3",
        REPO_ROOT / "build_repro" / "feff6l",
        REPO_ROOT / "build" / "feff6l",
    ] if p.exists()),
    REPO_ROOT / "build" / "feff6l",
)
FEFF_INP = next(
    (p for p in [
        REPO_ROOT / "benchmarks" / "expdata_open" / "feff6l_cu55.inp",
        REPO_ROOT.parents[1] / "med_spec" / "spec_CODES" / "Feff6ldist" / "feff.inp",
    ] if p.exists()),
    REPO_ROOT / "benchmarks" / "expdata_open" / "feff6l_cu55.inp",
)
OUT_JSON = REPO_ROOT / "benchmarks" / "feff6l_benchmark_results.json"
PUB_JSON = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "feff6l_benchmark_results.json"
OUT_FIG = REPO_ROOT / "benchmarks" / "figures_v011" / "fig5_feff6l_vs_taris.png"


def _parse_phase_dat(path: pathlib.Path, edge_ry: float) -> tuple[dict, list[dict]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    meta: dict[str, float | str] = {}
    for ln in lines[:6]:
        if "Abs" in ln and "Rmt=" in ln:
            toks = ln.split()
            meta["abs_rmt_ang"] = float(toks[toks.index("Rmt=") + 1])
        if "Pot 1" in ln and "Rmt=" in ln:
            toks = ln.split()
            meta["pot1_rmt_ang"] = float(toks[toks.index("Rmt=") + 1])
        if "Rs_int=" in ln:
            toks = ln.split()
            meta["kf_au"] = float(toks[1].split("=")[1]) if "=" in toks[1] else float("nan")
            meta["vint_ev"] = float(toks[2].split("=")[1]) if "=" in toks[2] else float("nan")
            meta["rs_int"] = float(toks[-1])

    idx = 0
    while idx < len(lines) and "unique pot" not in lines[idx]:
        idx += 1
    upot, lmax, ne = [int(x) for x in lines[idx].split()[:3]]
    meta["unique_pot"] = upot
    meta["lmax"] = lmax
    meta["ne"] = ne
    idx += 1

    rows = []
    for _ in range(ne):
        while idx < len(lines) and "ie" in lines[idx] and "energy" in lines[idx]:
            idx += 1
        hdr = lines[idx].split()
        idx += 1
        ie_i = int(hdr[0])
        em_ry = float(hdr[1])
        eref = complex(float(hdr[2]), float(hdr[3]))
        p_bohr = complex(float(hdr[4]), float(hdr[5]))
        vals: list[float] = []
        while len(vals) < 2 * (lmax + 1):
            vals.extend(float(x) for x in lines[idx].split())
            idx += 1
        ph = np.array([complex(vals[2 * l], vals[2 * l + 1]) for l in range(lmax + 1)], dtype=np.complex128)
        e_kin_ev = (em_ry - edge_ry) * RY_TO_EV
        rows.append({
            "ie": ie_i,
            "em_ry": em_ry,
            "e_kin_ev": e_kin_ev,
            "eref_ry": eref,
            "p_bohr": p_bohr,
            "delta": ph,
        })
    return meta, rows


def _scattering_amp(k: complex, delta: np.ndarray, theta_deg: float, l_use: int) -> complex:
    """Plane-wave scattering amplitude f(theta) = (1/k) sum_l (2l+1) e^{i delta_l} sin(delta_l) P_l(cos theta)."""
    mu = float(np.cos(np.deg2rad(theta_deg)))
    p_vals = np.polynomial.legendre.legval(mu, np.eye(l_use + 1))
    t_dimless = np.exp(1j * delta[: l_use + 1]) * np.sin(delta[: l_use + 1])
    weights = np.array([2 * l + 1 for l in range(l_use + 1)], dtype=np.float64) * p_vals
    return complex(np.sum(weights * t_dimless) / k)


def main() -> None:
    feff_raw = FEFF_INP.read_text(encoding="utf-8")
    mod_inp = feff_raw.replace(
        "TITLE Cu crystal, 4 shells",
        "TITLE Cu crystal, 4 shells\nCONTROL 1 0 0 0\nPRINT   3 0 0 0",
    )

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "feff.inp").write_text(mod_inp, encoding="utf-8")
        t0 = time.perf_counter()
        subprocess.run([str(FEFF_BIN)], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        feff_wall_s = time.perf_counter() - t0

        emesh = (dp / "emesh.dat").read_text(encoding="utf-8").splitlines()
        edge_ry = float(emesh[0].split()[3])
        meta0, rows0 = _parse_phase_dat(dp / "phase00.dat", edge_ry)
        meta1, rows1 = _parse_phase_dat(dp / "phase01.dat", edge_ry)

    # Build exact 55-atom Cu cluster from feff.inp
    atoms_block = feff_raw.split("ATOMS")[1].strip().splitlines()
    pos = np.array([[float(t[0]), float(t[1]), float(t[2])] for ln in atoms_block for t in [ln.split()] if t])
    cl = taris.Cluster(
        symbols=["Cu"] * len(pos),
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=["1s"] + [None] * (len(pos) - 1),
    )

    # Compare across all valid continuum points above 20 eV
    sel = [r for r in rows1 if 20.0 <= r["e_kin_ev"] <= 1550.0]
    ekins = np.array([r["e_kin_ev"] for r in sel], dtype=np.float64)

    t1 = time.perf_counter()
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12
    ).calculate(cl, kinetic_energy=ekins, level="1s")
    taris_wall_s = time.perf_counter() - t1

    l_cmp = 8
    f_fwd_feff, f_fwd_tar = [], []
    f_bwd_feff, f_bwd_tar = [], []
    mean_dt_per_e = []
    # Dimensionless t_l = exp(i delta_l) * sin(delta_l) for bulk Cu scatterer (proto 1 in both codes)
    tl_feff_110, tl_tar_110 = None, None
    idx_mid = int(np.argmin(np.abs(ekins - 110.0)))

    for ie, r_f in enumerate(sel):
        k_f = r_f["p_bohr"]
        d_f = r_f["delta"]
        k_t = complex(res.tmatrix.k_eff[ie])
        ent = res.tmatrix.table[ie][1]
        d_t = ent.delta

        t_dim_f = np.exp(1j * d_f[: l_cmp + 1]) * np.sin(d_f[: l_cmp + 1])
        t_dim_t = np.exp(1j * d_t[: l_cmp + 1]) * np.sin(d_t[: l_cmp + 1])
        mean_dt_per_e.append(float(np.mean(np.abs(t_dim_t - t_dim_f))))

        f_fwd_feff.append(abs(_scattering_amp(k_f, d_f, 0.0, l_cmp)))
        f_fwd_tar.append(abs(_scattering_amp(k_t, d_t, 0.0, l_cmp)))
        f_bwd_feff.append(abs(_scattering_amp(k_f, d_f, 180.0, l_cmp)))
        f_bwd_tar.append(abs(_scattering_amp(k_t, d_t, 180.0, l_cmp)))

        if ie == idx_mid:
            tl_feff_110 = t_dim_f
            tl_tar_110 = t_dim_t

    f_fwd_feff_a = np.asarray(f_fwd_feff)
    f_fwd_tar_a = np.asarray(f_fwd_tar)
    f_bwd_feff_a = np.asarray(f_bwd_feff)
    f_bwd_tar_a = np.asarray(f_bwd_tar)

    rf_fwd = compute_rfactors(ekins, f_fwd_feff_a, f_fwd_tar_a, v0i=4.0)
    rf_bwd = compute_rfactors(ekins, f_bwd_feff_a, f_bwd_tar_a, v0i=4.0)

    out = {
        "natoms": int(len(pos)),
        "feff_wall_s": feff_wall_s,
        "taris_wall_s": taris_wall_s,
        "feff_abs_rmt_ang": float(meta0.get("abs_rmt_ang", float("nan"))),
        "feff_bulk_rmt_ang": float(meta0.get("pot1_rmt_ang", meta1.get("pot1_rmt_ang", float("nan")))),
        "taris_abs_rmt_ang": float(res.muffintin.prototypes[0].r_mt_bohr * BOHR_TO_ANGSTROM),
        "taris_bulk_rmt_ang": float(res.muffintin.prototypes[1].r_mt_bohr * BOHR_TO_ANGSTROM),
        "feff_rs_int": float(meta1["rs_int"]),
        "taris_rs_int": float(res.muffintin.rs_int),
        "energies_ev": [float(x) for x in ekins],
        "mean_abs_dt_dimless": mean_dt_per_e,
        "mean_abs_dt_overall": float(np.mean(mean_dt_per_e)),
        "f_fwd_feff": [float(x) for x in f_fwd_feff_a],
        "f_fwd_taris": [float(x) for x in f_fwd_tar_a],
        "f_bwd_feff": [float(x) for x in f_bwd_feff_a],
        "f_bwd_taris": [float(x) for x in f_bwd_tar_a],
        "rf_fwd_0deg": rf_fwd,
        "rf_bwd_180deg": rf_bwd,
        "e_mid_ev": float(ekins[idx_mid]),
        "tl_feff_mid_real": [float(x) for x in tl_feff_110.real],
        "tl_feff_mid_imag": [float(x) for x in tl_feff_110.imag],
        "tl_tar_mid_real": [float(x) for x in tl_tar_110.real],
        "tl_tar_mid_imag": [float(x) for x in tl_tar_110.imag],
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    if PUB_JSON.parent.exists():
        PUB_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")

    # Plot 2x2 publication comparison figure
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.6), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(ekins, f_fwd_feff_a, "k-", lw=2.0, label="FEFF6L (potph)")
    ax.plot(ekins, f_fwd_tar_a, "--", lw=2.0, color="#0284c7", label="Taris (HL SR)")
    ax.set_title(f"(a) Forward Focusing $|f(0^\\circ, E)|$ ($R_P={rf_fwd['R_P']:.4f}, r={rf_fwd['pearson_r']:.4f}$)")
    ax.set_xlabel("Kinetic Energy $E - E_F$ (eV)")
    ax.set_ylabel("$|f(0^\\circ)|$ (Bohr)")
    ax.legend(framealpha=0.9)

    ax = axes[0, 1]
    ax.plot(ekins, f_bwd_feff_a, "k-", lw=2.0, label="FEFF6L (potph)")
    ax.plot(ekins, f_bwd_tar_a, "--", lw=2.0, color="#dc2626", label="Taris (HL SR)")
    ax.set_title(f"(b) Backscattering $|f(180^\\circ, E)|$ ($R_P={rf_bwd['R_P']:.4f}, r={rf_bwd['pearson_r']:.4f}$)")
    ax.set_xlabel("Kinetic Energy $E - E_F$ (eV)")
    ax.set_ylabel("$|f(\\pi)|$ (Bohr)")
    ax.legend(framealpha=0.9)

    ax = axes[1, 0]
    ls = np.arange(l_cmp + 1)
    ax.plot(ls, tl_feff_110.real, "ko-", ms=5, lw=1.7, label="FEFF6L Re($e^{i\\delta}\\sin\\delta$)")
    ax.plot(ls, tl_tar_110.real, "s--", ms=4.5, lw=1.7, color="#0284c7", label="Taris Re($e^{i\\delta}\\sin\\delta$)")
    ax.plot(ls, tl_feff_110.imag, "k^:", ms=5, lw=1.5, label="FEFF6L Im")
    ax.plot(ls, tl_tar_110.imag, "d--", ms=4.5, lw=1.5, color="#16a34a", label="Taris Im")
    ax.set_title(f"(c) Partial-Wave $t_\\ell$ Spectrum at $E = {ekins[idx_mid]:.1f}$ eV")
    ax.set_xlabel("Angular Momentum $\\ell$")
    ax.set_ylabel("Dimensionless Amplitude $e^{i\\delta_\\ell}\\sin\\delta_\\ell$")
    ax.legend(framealpha=0.9, fontsize=8.0)

    ax = axes[1, 1]
    ax.semilogy(ekins, mean_dt_per_e, "o-", ms=4, lw=1.8, color="#7c3aed", label="mean $|\\Delta (e^{i\\delta_\\ell}\\sin\\delta_\\ell)|$")
    ax.axhline(out["mean_abs_dt_overall"], color="#94a3b8", ls="--", label=f"Overall mean = {out['mean_abs_dt_overall']:.4f}")
    ax.set_title(f"(d) Mean Partial-Wave Deviation Across Energy (wall: FEFF={feff_wall_s:.2f}s, Taris={taris_wall_s:.2f}s)")
    ax.set_xlabel("Kinetic Energy $E - E_F$ (eV)")
    ax.set_ylabel("Mean $|\\Delta t_\\ell|$ ($\\ell=0\\dots 8$)")
    ax.legend(framealpha=0.9)

    fig.suptitle("Taris v0.1.1 vs. FEFF6L (55-atom Cu 1s, Hedin–Lundqvist, Scalar Relativistic)", y=1.02)
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG, dpi=180, bbox_inches="tight")
    fig.savefig(OUT_FIG.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)

    import csv
    with OUT_FIG.with_suffix(".csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["energy_ev", "f_fwd_feff", "f_fwd_taris", "f_bwd_feff", "f_bwd_taris", "mean_abs_dt_l_le_8"])
        for e_v, ff0, ft0, ffp, ftp, dt_v in zip(ekins, f_fwd_feff_a, f_fwd_tar_a, f_bwd_feff_a, f_bwd_tar_a, mean_dt_per_e):
            w.writerow([f"{e_v:.6g}", f"{ff0:.8g}", f"{ft0:.8g}", f"{ffp:.8g}", f"{ftp:.8g}", f"{dt_v:.8g}"])

    print(f"Saved {OUT_JSON} and {OUT_FIG}")
    print(f"FEFF6L wall={feff_wall_s:.3f}s, Taris wall={taris_wall_s:.3f}s ({len(ekins)} energies)")
    print(f"Rmt(bulk): FEFF={meta0.get('pot1_rmt_ang')} A vs Taris={out['taris_bulk_rmt_ang']:.4f} A | Rs_int: FEFF={meta1['rs_int']:.3f} vs Taris={res.muffintin.rs_int:.3f}")
    print(f"Forward |f(0)|   : R_P={rf_fwd['R_P']:.4f}, R_1={rf_fwd['R_1']:.4f}, r={rf_fwd['pearson_r']:.4f}")
    print(f"Backward |f(180)|: R_P={rf_bwd['R_P']:.4f}, R_1={rf_bwd['R_1']:.4f}, r={rf_bwd['pearson_r']:.4f}")
    print(f"Overall mean |dt| (ell<=8): {out['mean_abs_dt_overall']:.4f}")


if __name__ == "__main__":
    main()
