#!/usr/bin/env python3
"""Generate publication-quality static figures for Taris v0.1.1 validation."""

from __future__ import annotations

import json
import pathlib
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
TIER0_JSON = REPO_ROOT / "benchmarks" / "tier0_analytical_results.json"
V011_JSON = REPO_ROOT / "benchmarks" / "v011_bulletproof_results.json"
OUT_DIR = REPO_ROOT / "benchmarks" / "figures_v011"
ARTIFACT_DIR = pathlib.Path(
    "/home/mohammed/.gemini/antigravity/brain/bc7791f8-2e43-4f30-82fd-2a606ecc3566"
)


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.titlesize": 13.0,
        "figure.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def _norm(arr: np.ndarray) -> np.ndarray:
    m = np.max(arr)
    return arr / m if m > 0 else arr


def _save_both(fig: plt.Figure, name: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / name
    fig.savefig(p, dpi=180, bbox_inches="tight")
    fig.savefig(p.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    if ARTIFACT_DIR.exists():
        shutil.copy2(p, ARTIFACT_DIR / name)
    print(f"Saved {p} (+ .pdf)")


def plot_fig0_tier0(t0: dict) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(16.8, 9.5), constrained_layout=True)

    # (a) Oracle 1: Complex Optical Square Well (l=1 partial wave vs Energy)
    ax = axes[0, 0]
    rows = t0["oracle_1_complex_optical_square_well"]["per_energy"]
    e1 = [r["energy_ev"] for r in rows]
    tr_n = [r["t_num_real"][1] for r in rows]
    tr_e = [r["t_exact_real"][1] for r in rows]
    ti_n = [r["t_num_imag"][1] for r in rows]
    ti_e = [r["t_exact_imag"][1] for r in rows]
    ax.plot(e1, tr_e, "k-", lw=2.0, label="Exact Re($t_1$)")
    ax.plot(e1, tr_n, "o", ms=5.5, color="#0284c7", label="Taris Re($t_1$)")
    ax.plot(e1, ti_e, "k--", lw=1.8, label="Exact Im($t_1$)")
    ax.plot(e1, ti_n, "s", ms=5.0, color="#dc2626", label="Taris Im($t_1$)")
    ax.set_title(f"(a) Optical Square Well (max |Δt| = {t0['oracle_1_complex_optical_square_well']['max_abs_t_err']:.2e})")
    ax.set_xlabel("Kinetic Energy (eV)")
    ax.set_ylabel("$t_{\\ell=1}$ (a.u.)")
    ax.legend(framealpha=0.9)

    # (b) Oracle 2: Relativistic Dirac Square Well Spin-Orbit Split
    ax = axes[0, 1]
    o2 = t0["oracle_2_dirac_square_well"]
    l_vals = np.array(o2["l_vals"])
    ax.semilogy(l_vals, np.maximum(o2["so_split_exact_rad"], 1e-12), "k-o", ms=5, lw=1.8, label="Exact $|\\delta^+_\\ell - \\delta^-_\\ell|$")
    ax.semilogy(l_vals, np.maximum(o2["so_split_num_rad"], 1e-12), "^", ms=6, color="#ea580c", label="Taris Dirac")
    ax.semilogy(l_vals, np.maximum(o2["t_plus_err_per_l"], 1e-12), "--", color="#16a34a", label="$|\\Delta t^+_\\ell|$ err")
    ax.set_title(f"(b) Dirac Square Well SO (max |Δt| = {max(o2['max_abs_t_plus_err'], o2['max_abs_t_minus_err']):.2e})")
    ax.set_xlabel("Angular Momentum $\\ell$")
    ax.set_ylabel("Radians / Error")
    ax.legend(framealpha=0.9)

    # (c) Oracle 3: Coulomb Dirac Bound + Gordon-Stobbe Dipole
    ax = axes[0, 2]
    o3 = t0["oracle_3_hydrogenic_coulomb"]
    sr = o3["stobbe_rows"]
    ks = [r["k_au"] for r in sr]
    d_ex = [r["dipole_stobbe_exact"] for r in sr]
    d_nm = [r["dipole_num"] for r in sr]
    ax.plot(ks, d_ex, "k-", lw=2.0, label="Exact Gordon–Stobbe $R_{1s\\to p}$")
    ax.plot(ks, d_nm, "o", ms=5.5, color="#7c3aed", label="Taris Numerov+Gregory")
    ax.set_title(
        f"(c) Coulomb 1s ({o3['max_bound_dirac_rel_err']:.1e}) & Stobbe ({o3['max_stobbe_dipole_rel_err']:.1e})"
    )
    ax.set_xlabel("Momentum $k$ (a.u.)")
    ax.set_ylabel("Dipole Matrix Element $|R_{1s\\to p}|$ (a.u.)")
    ax.legend(framealpha=0.9)

    # (d) Oracle 4: Smooth Pöschl-Teller
    ax = axes[1, 0]
    o4 = t0["oracle_4_poschl_teller"]
    e4 = o4["energies_ev"]
    ax.plot(e4, o4["delta_exact_rad"], "k-", lw=2.0, label="Exact Analytical $\\delta_0(E)$")
    ax.plot(e4, o4["delta_num_rad"], "o", ms=5, color="#0d9488", label="Taris Continuum")
    ax.axhline(2.0 * np.pi, color="#94a3b8", ls=":", label="Levinson Limit $2\\pi$ ($N_b=2$)")
    ax.set_title(f"(d) Smooth Pöschl–Teller (max |Δδ| = {o4['max_abs_delta_err_rad']:.2e} rad)")
    ax.set_xlabel("Energy (eV)")
    ax.set_ylabel("Phase Shift $\\delta_0$ (rad)")
    ax.legend(framealpha=0.9)

    # (e) Oracle 5: Analytical Slater-Löwdin
    ax = axes[1, 1]
    o5 = t0["oracle_5_slater_lowdin"]
    rs = np.array(o5["r_sample"])
    ax.plot(rs, rs * np.array(o5["avg_exact"]), "k-", lw=2.0, label="Exact Closed-Form $r\\bar{\\rho}(r)$")
    ax.plot(rs, rs * np.array(o5["avg_num"]), "o", ms=5, color="#2563eb", label="Taris Löwdin Spherical Avg")
    ax.set_title(f"(e) Slater–Löwdin Superposition (rel err = {o5['max_rel_err']:.2e})")
    ax.set_xlabel("Radius $r$ (Bohr)")
    ax.set_ylabel("$r \\cdot \\bar{\\rho}(r)$ ($a_0^{-2}$)")
    ax.legend(framealpha=0.9)

    # (f) Oracle 6: MMS RK4 Order Convergence
    ax = axes[1, 2]
    o6 = t0["oracle_6_mms_convergence"]
    hv = np.array(o6["h_vals"])
    ax.loglog(hv, o6["errs_nr"], "o-", lw=1.8, color="#0284c7", label=f"NR (slope = {o6['empirical_rk4_order_nr']:.2f})")
    ax.loglog(hv[:-1], o6["errs_sr_vs_fine"], "s--", lw=1.5, color="#ea580c", label="SR vs fine")
    ax.loglog(hv[:-1], o6["errs_so_vs_fine"], "^:", lw=1.5, color="#7c3aed", label="Dirac SO vs fine")
    ref_h4 = o6["errs_nr"][0] * (hv / hv[0]) ** 4
    ax.loglog(hv, ref_h4, "k--", lw=1.3, label="$O(h^4)$ reference")
    ax.invert_xaxis()
    ax.set_title(f"(f) MMS Step-Size Convergence (finest = {o6['finest_nr_err_rad']:.1e} rad)")
    ax.set_xlabel("Log-Grid Step $h$")
    ax.set_ylabel("Max Phase Error (rad)")
    ax.legend(framealpha=0.9)

    fig.suptitle("Taris v0.1.1 — Tier 0 First-Principles Analytical & MMS Verification Oracles", y=1.02)
    _save_both(fig, "fig0_tier0_analytical_mms.png")


def _plot_polar_stereo(fig: plt.Figure, pos: tuple[int, int, int], th: np.ndarray, ph: np.ndarray,
                       z: np.ndarray, title: str, cmap: str = "inferno", vmin: float | None = None, vmax: float | None = None) -> None:
    ax = fig.add_subplot(*pos, projection="polar")
    ph_rad = np.deg2rad(np.append(ph, ph[0] + 360.0))
    z_wrap = np.hstack([z, z[:, :1]])
    r_grid, phi_grid = np.meshgrid(th, ph_rad, indexing="ij")
    pcm = ax.pcolormesh(phi_grid, r_grid, z_wrap, shading="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_ylim(0, float(np.max(th)))
    ax.set_theta_zero_location("E")
    ax.set_yticks([20, 40, 60])
    ax.set_yticklabels(["20°", "40°", "60°"], color="white", fontsize=7.5)
    ax.set_title(title, pad=10, fontsize=9.8, fontweight="bold")
    fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.07)


def plot_fig1_m1_stereograms(d: dict) -> None:
    m1a = d["M1A_msspec_cu001_42atoms"]
    m1b = d["M1B_edac_cu001_50atoms"]

    fig = plt.figure(figsize=(15.5, 13.0), constrained_layout=True)

    # Row 1: MsSpec 42-atom Cu(001) Stereograms
    th_a = np.array(m1a["stereo_theta_deg"])
    ph_a = np.array(m1a["stereo_phi_deg"])
    sa_nat = _norm(np.array(m1a["stereo_nat"]))
    sa_tar = _norm(np.array(m1a["stereo_full"]))
    sa_diff = np.abs(sa_tar - sa_nat)
    _plot_polar_stereo(fig, (3, 3, 1), th_a, ph_a, sa_nat, "M1A MsSpec Native (42-at Cu 2p @ 300 eV)", vmin=0, vmax=1)
    _plot_polar_stereo(fig, (3, 3, 2), th_a, ph_a, sa_tar,
                       f"M1A MsSpec + Taris Full ($R_P={m1a['rf_stereo_2d']['R_P']:.4f}, r={m1a['rf_stereo_2d']['pearson_r']:.4f}$)",
                       vmin=0, vmax=1)
    _plot_polar_stereo(fig, (3, 3, 3), th_a, ph_a, sa_diff,
                       f"M1A |Diff| ($R_1={m1a['rf_stereo_2d']['R_1']:.4f}$, max={np.max(sa_diff):.3f})",
                       cmap="magma", vmin=0, vmax=max(0.05, float(np.max(sa_diff))))

    # Row 2: EDAC 50-atom Cu(001) Stereograms
    th_b = np.array(m1b["stereo_theta_deg"])
    ph_b = np.array(m1b["stereo_phi_deg"])
    sb_nat = _norm(np.array(m1b["stereo_nat"]))
    sb_tar = _norm(np.array(m1b["stereo_full"]))
    sb_diff = np.abs(sb_tar - sb_nat)
    _plot_polar_stereo(fig, (3, 3, 4), th_b, ph_b, sb_nat, "M1B EDAC Native (50-at Cu 2p @ 297 eV)", cmap="viridis", vmin=0, vmax=1)
    _plot_polar_stereo(fig, (3, 3, 5), th_b, ph_b, sb_tar,
                       f"M1B EDAC + Taris Full ($R_P={m1b['rf_stereo_2d']['R_P']:.4f}, r={m1b['rf_stereo_2d']['pearson_r']:.4f}$)",
                       cmap="viridis", vmin=0, vmax=1)
    _plot_polar_stereo(fig, (3, 3, 6), th_b, ph_b, sb_diff,
                       f"M1B |Diff| ($R_1={m1b['rf_stereo_2d']['R_1']:.4f}$, max={np.max(sb_diff):.3f})",
                       cmap="magma", vmin=0, vmax=max(0.05, float(np.max(sb_diff))))

    # Row 3: 1D Scans & 3-Way Ablations
    ax7 = fig.add_subplot(3, 3, 7)
    tha = m1a["theta_deg"]
    ax7.plot(tha, _norm(np.array(m1a["I_theta_nat"])), "k-", lw=2.2, label="MsSpec Native")
    if "I_theta_tl_only" in m1a:
        ax7.plot(tha, _norm(np.array(m1a["I_theta_tl_only"])), "--", lw=1.7, color="#f59e0b", label="MsSpec + Taris $t_\\ell$ only")
    ax7.plot(tha, _norm(np.array(m1a["I_theta_full"])), ":", lw=2.2, color="#0284c7", label="MsSpec + Taris Full ($t_\\ell$ + E1/E2)")
    ax7.set_title(f"M1A 1D $\\theta$-Scan ($R_P(I)={m1a['rf_theta_I']['R_P']:.4f}, r={m1a['rf_theta_I']['pearson_r']:.4f}$)")
    ax7.set_xlabel("Polar Angle $\\theta$ (deg)")
    ax7.set_ylabel("Normalized Intensity")
    ax7.legend(framealpha=0.9)

    ax8 = fig.add_subplot(3, 3, 8)
    pha = m1a["phi_deg"]
    ax8.plot(pha, _norm(np.array(m1a["I_phi_nat"])), "k-", lw=2.2, label="MsSpec Native")
    if "I_phi_tl_only" in m1a:
        ax8.plot(pha, _norm(np.array(m1a["I_phi_tl_only"])), "--", lw=1.7, color="#f59e0b", label="MsSpec + Taris $t_\\ell$ only")
    ax8.plot(pha, _norm(np.array(m1a["I_phi_full"])), ":", lw=2.2, color="#0284c7", label="MsSpec + Taris Full")
    ax8.set_title(f"M1A 1D $\\phi$-Scan ($\\theta=45^\\circ$, $R_P={m1a['rf_phi_I']['R_P']:.4f}, r={m1a['rf_phi_I']['pearson_r']:.4f}$)")
    ax8.set_xlabel("Azimuthal Angle $\\phi$ (deg)")
    ax8.set_ylabel("Normalized Intensity")
    ax8.legend(framealpha=0.9)

    ax9 = fig.add_subplot(3, 3, 9)
    thb = m1b["theta_deg"]
    ax9.plot(thb, _norm(np.array(m1b["I_theta_nat"])), "k-", lw=2.2, label="EDAC Native")
    ax9.plot(thb, _norm(np.array(m1b["I_theta_full"])), "--", lw=2.0, color="#16a34a", label="EDAC + Taris Full")
    ax9.set_title(f"M1B EDAC 1D $\\theta$-Scan ($R_P(I)={m1b['rf_theta_I']['R_P']:.4f}, r={m1b['rf_theta_I']['pearson_r']:.4f}$)")
    ax9.set_xlabel("Polar Angle $\\theta$ (deg)")
    ax9.set_ylabel("Normalized Intensity")
    ax9.legend(framealpha=0.9)

    fig.suptitle("Taris v0.1.1 — M1A MsSpec (42-at) & M1B EDAC (50-at) 2D Stereograms + 1D Ablations", y=1.01)
    _save_both(fig, "fig1_m1_stereograms_and_1d_ablations.png")


def plot_fig2_m2_mscd(d: dict) -> None:
    m2 = d["M2_mscd_cu111_arpefs"]
    k = np.array(m2["k_angs"])

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.8), constrained_layout=True)

    ax = axes[0]
    ax.plot(k, m2["chi_exp"], "o-", ms=3.5, lw=1.6, color="#475569", label="Experimental (excupk01.txt)")
    ax.plot(k, m2["chi_nat"], "k-", lw=2.0, label="MSCD Native")
    ax.plot(k, m2["chi_ps_only"], "--", lw=1.8, color="#f59e0b", label="MSCD + Taris Phases")
    ax.plot(k, m2["chi_full"], ":", lw=2.2, color="#0284c7", label="MSCD + Taris Full (+Radma)")
    ax.set_title("(a) ARPEFS $\\chi(k)$ vs Experiment")
    ax.set_xlabel("Wavevector $k$ ($\\mathrm{\\AA}^{-1}$)")
    ax.set_ylabel("Normalized $\\chi(k)$")
    ax.legend(framealpha=0.9)

    ax = axes[1]
    ax.plot(k, _norm(np.array(m2["I_nat"])), "k-", lw=2.1, label="MSCD Native")
    ax.plot(k, _norm(np.array(m2["I_ps_only"])), "--", lw=1.8, color="#f59e0b", label="MSCD + Taris Phases")
    ax.plot(k, _norm(np.array(m2["I_full"])), ":", lw=2.2, color="#0284c7", label="MSCD + Taris Full")
    ax.set_title(
        f"(b) Raw $I(k)$ Drop-In ($R_P(I)={m2['rf_full_vs_nat_I']['R_P']:.4f}$, $r={m2['rf_full_vs_nat_I']['pearson_r']:.4f}$)"
    )
    ax.set_xlabel("Wavevector $k$ ($\\mathrm{\\AA}^{-1}$)")
    ax.set_ylabel("Normalized Intensity $I(k)$")
    ax.legend(framealpha=0.9)

    ax = axes[2]
    labels = ["Native\nvs Exp", "+Phases\nvs Exp", "+Full\nvs Exp", "+Phases\nvs Native", "+Full\nvs Native"]
    rp_vals = [
        m2["rf_nat_vs_exp_chi"]["R_P"],
        m2["rf_ps_only_vs_exp_chi"]["R_P"],
        m2["rf_full_vs_exp_chi"]["R_P"],
        m2["rf_ps_only_vs_nat_chi"]["R_P"],
        m2["rf_full_vs_nat_chi"]["R_P"],
    ]
    r_vals = [
        m2["rf_nat_vs_exp_chi"]["pearson_r"],
        m2["rf_ps_only_vs_exp_chi"]["pearson_r"],
        m2["rf_full_vs_exp_chi"]["pearson_r"],
        m2["rf_ps_only_vs_nat_chi"]["pearson_r"],
        m2["rf_full_vs_nat_chi"]["pearson_r"],
    ]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax.bar(x - w / 2, rp_vals, w, color="#dc2626", label="Pendry $R_P(\\chi)$ (lower = closer)")
    b2 = ax.bar(x + w / 2, r_vals, w, color="#0284c7", label="Pearson $r(\\chi)$ (higher = closer)")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.02, f"{h:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.18)
    ax.set_title("(c) Explicit $\\chi(k)$ Metrics (vs Native & Exp)")
    ax.legend(loc="upper left", framealpha=0.9)

    fig.suptitle("Taris v0.1.1 — M2 MSCD Cu(111) 3p ARPEFS 3-Way Drop-In & Experimental Validation", y=1.04)
    _save_both(fig, "fig2_m2_mscd_arpefs_vs_exp.png")


def plot_fig3_m3_m8(d: dict) -> None:
    fig, axes = plt.subplots(2, 4, figsize=(18.5, 8.8), constrained_layout=True)

    # (a) M3 Cu(001) 1200 eV
    m3 = d["M3_cu001_1200ev"]
    ax = axes[0, 0]
    ax.plot(m3["theta_deg"], _norm(np.array(m3["I_theta_nat"])), "k-", lw=2.0, label="MsSpec Native")
    ax.plot(m3["theta_deg"], _norm(np.array(m3["I_theta_full"])), "--", lw=1.9, color="#0284c7", label="MsSpec + Taris")
    ax.set_title(f"(a) M3 High-KE Cu 2p @ 1200 eV ($\\ell_{{\\max}}=24$)\n$R_P={m3['rf_theta_I']['R_P']:.4f}, r={m3['rf_theta_I']['pearson_r']:.4f}$")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.set_ylabel("Norm. Intensity")
    ax.legend()

    # (b) M4 MgO(001) O 1s @ 400 eV
    m4 = d["M4_mgo_o1s"]
    ax = axes[0, 1]
    ax.plot(m4["theta_deg"], _norm(np.array(m4["I_theta_nat"])), "k-", lw=2.0, label="MsSpec Native")
    ax.plot(m4["theta_deg"], _norm(np.array(m4["I_theta_full"])), "--", lw=1.9, color="#7c3aed", label="MsSpec + Taris")
    ax.set_title(f"(b) M4 MgO(001) O 1s @ 400 eV (E1+E2)\n$R_P(1D)={m4['rf_theta_I']['R_P']:.4f}$, Stereo $R_P={m4['rf_stereo_2d']['R_P']:.4f}$")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.legend()

    # (c) M5 Si(001) 2p @ 100 eV
    m5 = d["M5_si_2p_100ev"]
    ax = axes[0, 2]
    ax.plot(m5["theta_deg"], _norm(np.array(m5["I_theta_nat"])), "k-", lw=2.0, label="MsSpec Native")
    ax.plot(m5["theta_deg"], _norm(np.array(m5["I_theta_full"])), "--", lw=1.9, color="#0d9488", label="MsSpec + Taris")
    ax.set_title(f"(c) M5 Low-KE Si(001) 2p @ 100 eV\n$R_P={m5['rf_theta_I']['R_P']:.4f}, r={m5['rf_theta_I']['pearson_r']:.4f}$")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.legend()

    # (d) M6 Ag(001) 3d @ 400 eV
    m6 = d["M6_ag_3d_400ev"]
    ax = axes[0, 3]
    ax.plot(m6["theta_deg"], _norm(np.array(m6["I_theta_nat"])), "k-", lw=2.0, label="MsSpec Native")
    ax.plot(m6["theta_deg"], _norm(np.array(m6["I_theta_full"])), "--", lw=1.9, color="#ea580c", label="MsSpec + Taris")
    ax.set_title(f"(d) M6 Ag(001) 3d @ 400 eV ($d \\to p,f$)\n$R_P={m6['rf_theta_I']['R_P']:.4f}, r={m6['rf_theta_I']['pearson_r']:.4f}$")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.legend()

    # (e) M7A W(001) 4f @ 500 eV
    m7 = d["M7_w4f_and_cdad"]
    mw = m7["w4f_msspec"]
    ax = axes[1, 0]
    ax.plot(mw["theta_deg"], _norm(np.array(mw["I_theta_nat"])), "k-", lw=2.0, label="MsSpec Native (SR)")
    ax.plot(mw["theta_deg"], _norm(np.array(mw["I_theta_full"])), "--", lw=1.9, color="#dc2626", label="MsSpec + Taris (SR)")
    ax.set_title(f"(e) M7A Heavy W(001) 4f @ 500 eV\n$R_P={mw['rf_theta_I']['R_P']:.4f}, r={mw['rf_theta_I']['pearson_r']:.4f}$")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.set_ylabel("Norm. Intensity")
    ax.legend()

    # (f) M7A Spin-Orbit Splitting |t_kappa+ - t_kappa-| in W 4f
    ax = axes[1, 1]
    ls = np.arange(len(m7["w4f_so_split_abs_dt"]))
    ax.plot(ls, m7["w4f_so_split_abs_dt"], "o-", color="#9333ea", lw=1.8, label="$|t_{\\ell+1/2} - t_{\\ell-1/2}|$ (SO)")
    ax.plot(ls, m7["w4f_nr_vs_sr_abs_dt"], "s--", color="#0284c7", lw=1.6, label="$|t_{\\mathrm{NR}} - t_{\\mathrm{SR}}|$")
    ax.set_title("(f) M7A Relativistic W Spin–Orbit vs Scalar")
    ax.set_xlabel("Partial Wave $\\ell$")
    ax.set_ylabel("$|\\Delta t_\\ell|$ (a.u.)")
    ax.legend()

    # (g) M7B EDAC CDAD Asymmetry (LCP - RCP)/(LCP + RCP)
    ax = axes[1, 2]
    ax.plot(m7["cdad_theta_deg"], m7["cdad_asym_native"], "k-", lw=2.0, label="EDAC Native CDAD")
    ax.plot(m7["cdad_theta_deg"], m7["cdad_asym_taris"], "--", lw=1.9, color="#16a34a", label="EDAC + Taris CDAD")
    ax.axhline(0.0, color="#94a3b8", lw=0.8)
    ax.set_title(f"(g) M7B EDAC CDAD (Phase-Sign Test)\nPearson $r={m7['cdad_pearson_r']:.4f}$, sign match={m7['cdad_sign_agreement_frac']:.2f}")
    ax.set_xlabel("$\\theta$ (deg)")
    ax.set_ylabel("Asymmetry $A_{\\mathrm{CDAD}}$")
    ax.legend()

    # (h) M8 XAS Dipole & EDAC LEED I(V)
    m8 = d["M8_xas_and_leed"]
    ax = axes[1, 3]
    ax.plot(m8["leed_energies_ev"], _norm(np.array(m8["leed_iv_native"])), "k-", lw=2.0, label="EDAC LEED I(V) Native")
    ax.plot(m8["leed_energies_ev"], _norm(np.array(m8["leed_iv_taris"])), "--", lw=1.9, color="#0284c7", label="EDAC + Taris LEED I(V)")
    ax.set_title(f"(h) M8 Cu(001) (0,0) LEED $I(V)$ (50–250 eV)\n$R_P={m8['leed_rfactors']['R_P']:.4f}, r={m8['leed_rfactors']['pearson_r']:.4f}$")
    ax.set_xlabel("Kinetic Energy (eV)")
    ax.set_ylabel("Norm. Beam Intensity")
    ax.legend()

    fig.suptitle("Taris v0.1.1 — M3–M8 Physics Coverage (1s/2p/3d/4f, 100–1200 eV, Oxide, SO, CDAD, LEED)", y=1.02)
    _save_both(fig, "fig3_m3_to_m8_physics_matrix.png")


def plot_fig4_m9(d: dict) -> None:
    m9 = d["M9_xc_and_scaling"]
    e = np.array(m9["energies_ev"])
    curves = m9["xc_curves"]
    colors = {
        "xalpha_real": "#64748b",
        "dirac_hara_real": "#f59e0b",
        "hl_real": "#16a34a",
        "dirac_hara_complex": "#7c3aed",
        "hl": "#0284c7",
    }
    labels = {
        "xalpha_real": "X$\\alpha$ (real)",
        "dirac_hara_real": "Dirac–Hara (real)",
        "hl_real": "Hedin–Lundqvist (real)",
        "dirac_hara_complex": "Dirac–Hara + Complex Im",
        "hl": "Hedin–Lundqvist (complex)",
    }

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.8), constrained_layout=True)

    # (a) Re(Sigma)
    ax = axes[0, 0]
    styles = {
        "xalpha_real": dict(ls="-", lw=2.0),
        "dirac_hara_real": dict(ls="-", lw=2.6),
        "hl_real": dict(ls="-", lw=2.6),
        "dirac_hara_complex": dict(ls="--", lw=1.9, marker="o", ms=3.5),
        "hl": dict(ls="--", lw=1.9, marker="s", ms=3.2),
    }
    for k_mode, col in colors.items():
        ax.semilogx(e, curves[k_mode]["re_ev"], color=col, label=labels[k_mode], **styles[k_mode])
    ax.set_title("(a) Real Exchange-Correlation Shift $\\mathrm{Re}\\,\\Sigma(E)$")
    ax.set_xlabel("Kinetic Energy $E$ (eV)")
    ax.set_ylabel("$\\mathrm{Re}\\,\\Sigma$ (eV)")
    ax.legend(framealpha=0.9)

    # (b) Im(Sigma)
    ax = axes[0, 1]
    ax.semilogx(e, curves["hl"]["im_ev"], "-", lw=2.8, color=colors["hl"], label=labels["hl"])
    ax.semilogx(e, curves["dirac_hara_complex"]["im_ev"], "--o", ms=3.8, lw=1.6, color=colors["dirac_hara_complex"], label=labels["dirac_hara_complex"])
    ax.set_title("(b) Inelastic Plasmon/Single-Particle Damping $\\mathrm{Im}\\,\\Sigma(E)$")
    ax.set_xlabel("Kinetic Energy $E$ (eV)")
    ax.set_ylabel("$\\mathrm{Im}\\,\\Sigma$ (eV)")
    ax.legend(framealpha=0.9)

    # (c) IMFP vs TPP-2M
    ax = axes[1, 0]
    ax.loglog(e, m9["tpp2m_cu_ang"], "k--", lw=2.0, label="Analytical TPP-2M (Cu reference)")
    ax.loglog(e, curves["hl"]["imfp_ang"], "-", lw=2.6, color=colors["hl"], label=f"Taris {labels['hl']}")
    ax.loglog(e, curves["dirac_hara_complex"]["imfp_ang"], ":o", ms=3.5, lw=1.6, color=colors["dirac_hara_complex"], label=f"Taris {labels['dirac_hara_complex']}")
    ax.set_title("(c) Inelastic Mean Free Path $\\lambda(E)$ vs TPP-2M")
    ax.set_xlabel("Kinetic Energy $E$ (eV)")
    ax.set_ylabel("IMFP $\\lambda$ ($\\mathrm{\\AA}$)")
    ax.legend(framealpha=0.9)

    # (d) Disordered Cu Scaling + Peak Host RSS
    ax = axes[1, 1]
    rows = m9["scaling_disordered"]
    ns = np.array([r["n"] for r in rows])
    tcold = np.array([r["cold_s"] for r in rows])
    twarm = np.array([r["warm_s"] for r in rows])
    rss = np.array([r["peak_rss_mb"] for r in rows])
    ax.plot(ns, tcold, "o-", lw=2.0, color="#dc2626", label="Cold Wall Time (s)")
    ax.plot(ns, twarm, "s--", lw=1.8, color="#0284c7", label="Warm Wall Time (s)")
    ax.set_xlabel("Unique Disordered Cu Atoms $N$ ($\\sigma=0.08\\,\\mathrm{\\AA}$)")
    ax.set_ylabel("Wall Time (s)")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(ns, rss, "^:", lw=1.8, color="#16a34a", label="Peak Host RSS (MB)")
    ax2.set_ylabel("Peak Host RSS (MB)", color="#16a34a")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", framealpha=0.9)
    ax.set_title(f"(d) Disordered Cluster Scaling ($N=10\\dots{ns[-1]}$, max |dt|={max(r['bitwise_diff'] for r in rows):.1e})")

    fig.suptitle("Taris v0.1.1 — M9 Five XC/Self-Energy Modes, TPP-2M IMFP & Disordered Scaling", y=1.02)
    _save_both(fig, "fig4_m9_xc_modes_and_scaling.png")


def _write_sidecar_csvs(t0: dict, d: dict) -> None:
    import csv
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # fig0 CSV: MMS convergence + Oracle 1..4 summaries
    with (OUT_DIR / "fig0_tier0_analytical_mms.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["section", "x_label", "x_val", "y_num", "y_exact"])
        for r in t0["oracle_1_complex_optical_square_well"]["per_energy"]:
            w.writerow(["oracle1_t1_real", "energy_ev", r["energy_ev"], r["t_num_real"][1], r["t_exact_real"][1]])
            w.writerow(["oracle1_t1_imag", "energy_ev", r["energy_ev"], r["t_num_imag"][1], r["t_exact_imag"][1]])
        for e4, dn, de in zip(
            t0["oracle_4_poschl_teller"]["energies_ev"],
            t0["oracle_4_poschl_teller"]["delta_num_rad"],
            t0["oracle_4_poschl_teller"]["delta_exact_rad"],
        ):
            w.writerow(["oracle4_poschl_teller", "energy_ev", e4, dn, de])
        for hv, en in zip(t0["oracle_6_mms_convergence"]["h_vals"], t0["oracle_6_mms_convergence"]["errs_nr"]):
            w.writerow(["oracle6_mms_nr", "step_h", hv, en, ""])

    # fig1 CSV: M1A 1D theta/phi + M1B 1D theta
    m1a, m1b = d["M1A_msspec_cu001_42atoms"], d["M1B_edac_cu001_50atoms"]
    with (OUT_DIR / "fig1_m1_stereograms_and_1d_ablations.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "angle_deg", "native", "tl_only", "taris_full"])
        tl_th = m1a.get("I_theta_tl_only", [""] * len(m1a["theta_deg"]))
        for th, n_v, tl_v, f_v in zip(m1a["theta_deg"], m1a["I_theta_nat"], tl_th, m1a["I_theta_full"]):
            w.writerow(["M1A_theta", th, n_v, tl_v, f_v])
        tl_ph = m1a.get("I_phi_tl_only", [""] * len(m1a["phi_deg"]))
        for ph, n_v, tl_v, f_v in zip(m1a["phi_deg"], m1a["I_phi_nat"], tl_ph, m1a["I_phi_full"]):
            w.writerow(["M1A_phi", ph, n_v, tl_v, f_v])
        for th, n_v, f_v in zip(m1b["theta_deg"], m1b["I_theta_nat"], m1b["I_theta_full"]):
            w.writerow(["M1B_theta", th, n_v, "", f_v])

    # fig2 CSV: M2 MSCD ARPEFS vs exp
    m2 = d["M2_mscd_cu111_arpefs"]
    with (OUT_DIR / "fig2_m2_mscd_arpefs_vs_exp.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["k_inv_ang", "chi_exp", "chi_nat", "chi_ps_only", "chi_full", "I_nat", "I_ps_only", "I_full"])
        for row in zip(
            m2["k_angs"], m2["chi_exp"], m2["chi_nat"], m2["chi_ps_only"], m2["chi_full"],
            m2["I_nat"], m2["I_ps_only"], m2["I_full"],
        ):
            w.writerow(row)

    # fig3 CSV: M3-M8 curves
    with (OUT_DIR / "fig3_m3_to_m8_physics_matrix.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "x_val", "native", "taris"])
        for key, label in [
            ("M3_cu001_1200ev", "M3_theta"), ("M4_mgo_o1s", "M4_theta"),
            ("M5_si_2p_100ev", "M5_theta"), ("M6_ag_3d_400ev", "M6_theta"),
        ]:
            obj = d[key]
            for xv, nv, tv in zip(obj["theta_deg"], obj["I_theta_nat"], obj["I_theta_full"]):
                w.writerow([label, xv, nv, tv])
        m7 = d["M7_w4f_and_cdad"]
        for xv, nv, tv in zip(m7["w4f_msspec"]["theta_deg"], m7["w4f_msspec"]["I_theta_nat"], m7["w4f_msspec"]["I_theta_full"]):
            w.writerow(["M7A_W4f_theta", xv, nv, tv])
        for xv, nv, tv in zip(m7["cdad_theta_deg"], m7["cdad_asym_native"], m7["cdad_asym_taris"]):
            w.writerow(["M7B_CDAD_theta", xv, nv, tv])
        m8 = d["M8_xas_and_leed"]
        for xv, nv, tv in zip(m8["leed_energies_ev"], m8["leed_iv_native"], m8["leed_iv_taris"]):
            w.writerow(["M8_LEED_ev", xv, nv, tv])

    # fig4 CSV: M9 XC & scaling
    m9 = d["M9_xc_and_scaling"]
    with (OUT_DIR / "fig4_m9_xc_modes_and_scaling.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["table", "x_val", "col1", "col2", "col3", "col4"])
        for i, ev in enumerate(m9["energies_ev"]):
            w.writerow([
                "xc_imfp", ev,
                m9["xc_curves"]["hl"]["re_ev"][i],
                m9["xc_curves"]["hl"]["im_ev"][i],
                m9["xc_curves"]["hl"]["imfp_ang"][i],
                m9["tpp2m_cu_ang"][i],
            ])
        for r in m9["scaling_disordered"]:
            w.writerow(["scaling", r["n"], r["n_proto"], r["cold_s"], r["warm_s"], r["peak_rss_mb"]])


def main() -> None:
    _setup_style()
    t0 = json.loads(TIER0_JSON.read_text(encoding="utf-8"))
    d = json.loads(V011_JSON.read_text(encoding="utf-8"))
    plot_fig0_tier0(t0)
    plot_fig1_m1_stereograms(d)
    plot_fig2_m2_mscd(d)
    plot_fig3_m3_m8(d)
    plot_fig4_m9(d)
    _write_sidecar_csvs(t0, d)


if __name__ == "__main__":
    main()
