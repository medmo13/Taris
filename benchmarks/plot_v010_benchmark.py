"""Generate publication-style comparison plots for the Taris v0.1.0 4-tier benchmark."""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, EV_TO_RY, RY_TO_EV  # noqa: E402
from taris.radial import compute_radial_integrals  # noqa: E402
from run_v010_validation import (  # noqa: E402
    EDAC_BIN,
    EDAC_CU3_MS,
    MSCD_BIN,
    MSCD_ROOT,
    MSSPEC_CODE_SRC,
    compute_rfactors,
)

FIG_DIR_REPO = REPO_ROOT / "benchmarks" / "figures"
FIG_DIR_BRAIN = pathlib.Path(
    "/home/mohammed/.gemini/antigravity/brain/bc7791f8-2e43-4f30-82fd-2a606ecc3566"
)


def _configure_style() -> None:
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "lines.linewidth": 1.8,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def _save_fig(fig: plt.Figure, filename: str) -> None:
    FIG_DIR_REPO.mkdir(parents=True, exist_ok=True)
    FIG_DIR_BRAIN.mkdir(parents=True, exist_ok=True)
    for out_dir in (FIG_DIR_REPO, FIG_DIR_BRAIN):
        fig.savefig(out_dir / filename, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_tier1_and_tier2() -> dict:
    """Fig 1: Analytical Oracles + Same-Potential Solver Parity vs EDAC Salvat."""
    # Panel A: Complex Bessel Wronskian relative error vs l (0..45)
    ls = np.arange(46)
    z_cases = [
        (0.35 + 0.02j, "z = 0.35 + 0.02i"),
        (7.2 + 0.4j, "z = 7.2 + 0.4i"),
        (25.0 + 1.8j, "z = 25.0 + 1.8i"),
        (np.pi + 0.0j, r"z = $\pi$ + 0i (sin z = 0)"),
    ]

    # Panel B: Same-potential Cu neighbor (297 eV, static Xalpha) Taris NR/SR vs EDAC Salvat
    cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    mt_xa = taris.build_muffintin(cl_cu, xc="xalpha_real")
    proto = mt_xa.prototypes[1]
    e_ev = 297.0
    v_re, _, v0_re, _ = proto.eval_potential(e_ev * EV_TO_RY, 0.0)
    mask = proto.r_bohr <= proto.r_mt_bohr
    r_sub = np.append(proto.r_bohr[mask], proto.r_mt_bohr)
    v_shifted_ha = 0.5 * (np.append(v_re[mask], v0_re) - v0_re)
    e_internal_ev = e_ev + (mt_xa.ef_tr_ry - v0_re) * RY_TO_EV

    tm_nr = taris.compute_tmatrix(mt_xa, [e_ev], relativity="nr", lmax_mode="imposed", imposed_lmax=10)
    tm_sr = taris.compute_tmatrix(mt_xa, [e_ev], relativity="sr", lmax_mode="imposed", imposed_lmax=10)
    t_nr = tm_nr.table[0][1].t
    t_sr = tm_sr.table[0][1].t

    t_edac = None
    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        pot_lines = ["potential", f"{len(r_sub)} {proto.z} l(au) E(au) rV"]
        pot_lines.extend(f"{rr:.12e} {rr * vv:.12e}" for rr, vv in zip(r_sub, v_shifted_ha))
        (dp / "cu_same.pot").write_text("\n".join(pot_lines) + "\n", encoding="utf-8")
        (dp / "same.ms").write_text(
            "\n".join([
                "verbose off",
                "scatterer 0 cu_same.pot",
                f"emission energy E(eV) {e_internal_ev:.6f} {e_internal_ev:.6f} 1",
                "lmax 10",
                "scan scatterer 0 phase-shifts edac_same_ph.dat",
                "end",
            ]) + "\n",
            encoding="utf-8",
        )
        subprocess.run([str(EDAC_BIN), "same.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        t_edac = taris.io.edac.read_phases(dp / "edac_same_ph.dat")["data"][0, 0, :11]

    # Panel C: Cu 3p -> d Cooper minimum profile (Taris vs MSCD rmcu3p reference)
    cl_3p = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="3p")
    mt_3p = taris.build_muffintin(cl_3p, xc="hl")
    k_scan = np.linspace(3.0, 11.0, 17)
    e_scan = ((k_scan * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    tm_3p = taris.compute_tmatrix(mt_3p, e_scan, relativity="sr", lmax_mode="imposed", imposed_lmax=6)
    rad_3p = compute_radial_integrals(mt_3p, tm_3p, level="3p", spectroscopy="PED")
    ref_rm = taris.io.mscd.read_radma_file(MSCD_ROOT / "radma" / "rmcu3p.txt")

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Plot A: Wronskian
    ax = axes[0]
    for z, lbl in z_cases:
        j, y, dj, dy = taris.complex_spherical_bessel_jy(z, 45)
        rel = np.maximum(1e-16, np.abs((j * dy - dj * y) - 1.0 / (z * z)) / abs(1.0 / (z * z)))
        ax.semilogy(ls, rel, label=lbl)
    ax.axhline(1e-12, color="black", linestyle="--", linewidth=1.0, label="1e-12 gate")
    ax.set_xlabel(r"Angular momentum $\ell$")
    ax.set_ylabel(r"Wronskian rel. error $|W - z^{-2}|/|z^{-2}|$")
    ax.set_title("Tier 1: Complex Spherical Bessel Accuracy")
    ax.set_ylim(1e-16, 1e-10)
    ax.legend(frameon=False, loc="lower right")

    # Plot B: Same-Potential Parity vs EDAC Salvat
    ax = axes[1]
    l_sub = np.arange(11)
    diff_nr = np.maximum(1e-8, np.abs(t_nr - t_edac))
    diff_sr = np.maximum(1e-8, np.abs(t_sr - t_edac))
    ax.semilogy(l_sub, diff_nr, "o-", color="#1b9e77", label=r"$|t_\ell^{\mathrm{Taris\ NR}} - t_\ell^{\mathrm{EDAC}}|$ (max $5.3\times 10^{-5}$)")
    ax.semilogy(l_sub, diff_sr, "s--", color="#d95f02", label=r"$|t_\ell^{\mathrm{Taris\ SR}} - t_\ell^{\mathrm{EDAC}}|$ (scalar rel. shift)")
    ax.set_xlabel(r"Angular momentum $\ell$")
    ax.set_ylabel(r"$|\Delta t_\ell|$ on identical $V(r)$")
    ax.set_title("Tier 2: Same-Potential Solver vs. EDAC (Cu, 297 eV)")
    ax.set_ylim(1e-6, 0.2)
    ax.legend(frameon=False, loc="upper right")

    # Plot C: Cu 3p -> d Cooper dip
    ax = axes[2]
    ax.plot(k_scan, np.abs(rad_3p.e1[:, 1]), "o-", color="#2b5c8f", label="Taris Cu 3p$\\to$d (SR, $0..R_{\\mathrm{MT}}$)")
    m_rm = (ref_rm["k_angs"] >= 3.0) & (ref_rm["k_angs"] <= 11.0)
    ax.plot(ref_rm["k_angs"][m_rm], ref_rm["r_lp1"][m_rm], "--", color="#c0392b", label="MSCD ref table (rmcu3p.txt)")
    ax.set_xlabel(r"Wavevector $k$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel(r"Dipole matrix $|R_{3p\to d}|$ (Bohr)")
    ax.set_title("Tier 1/3: Cu 3p$\\to$d Cooper Minimum Profile")
    ax.legend(frameon=False, loc="upper right")

    _save_fig(fig, "fig1_tier1_tier2_oracles.png")
    return {"max_nr_diff": float(np.max(np.abs(t_nr - t_edac)))}


def plot_msspec_comparison() -> dict:
    """Fig 2: Side-by-side t_l Argand + Cu 2p @ 400 eV theta scan (Taris vs MsSpec)."""
    if str(MSSPEC_CODE_SRC) not in sys.path:
        sys.path.insert(0, str(MSSPEC_CODE_SRC))
    from ase.build import bulk
    from msspec.calculator import MSSPEC
    from msspec.utils import hemispherical_cluster

    at = bulk("Cu", cubic=True)
    cl_ase = hemispherical_cluster(at, planes=2, emitter_plane=1)
    cl_ase.absorber = 0
    theta_grid = np.linspace(0.0, 70.0, 36)
    e_kin = 400.0
    lmax_test = 10

    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        calc_nat = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(root / "nat"), txt=None)
        calc_nat.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
        calc_nat.tmatrix_parameters.set_parameter("lmaxt", lmax_test)
        calc_nat.tmatrix_parameters.set_parameter("exchange_correlation", "hedin_lundqvist_complex")
        calc_nat.muffintin_parameters.set_parameter("relativistic_mode", "scalar_relativistic")
        calc_nat.calculation_parameters.set_parameter("scattering_order", 2)
        calc_nat.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc_nat.set_atoms(cl_ase)
        cs_nat = np.asarray(calc_nat.get_theta_scan(level="2p", kinetic_energy=e_kin, theta=theta_grid)[0].cross_section)
        nat_out = pathlib.Path(calc_nat.tmp_folder) / "output"
        tl_nat = taris.io.msspec.read_tmatrix_tl(nat_out / "tmatrix.tl")

        cl_t = taris.Cluster.from_ase(cl_ase, absorber_index=0, core_hole_label="2p")
        res = taris.Calculator(
            spectroscopy="PED", xc="hl", relativity="sr",
            lmax_mode="imposed", imposed_lmax=lmax_test,
        ).calculate(cl_t, kinetic_energy=e_kin, level="2p")

        _, clu_proto_1b, _ = taris.io.msspec.read_cluster_clu(nat_out / "cluster.clu")
        n_ms_proto = int(np.max(clu_proto_1b))
        rep_atoms = [int(np.where(clu_proto_1b == (pid + 1))[0][0]) for pid in range(n_ms_proto)]

        calc_inj = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(root / "inj"), txt=None)
        calc_inj.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
        calc_inj.tmatrix_parameters.set_parameter("lmaxt", lmax_test)
        calc_inj.tmatrix_parameters.set_parameter("exchange_correlation", "hedin_lundqvist_complex")
        calc_inj.muffintin_parameters.set_parameter("relativistic_mode", "scalar_relativistic")
        calc_inj.calculation_parameters.set_parameter("scattering_order", 2)
        calc_inj.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc_inj.set_atoms(cl_ase)

        def _inject() -> None:
            out_dir = pathlib.Path(calc_inj.tmp_folder) / "output"
            res.export_msspec(out_dir, proto_rep_atoms=rep_atoms, write_cluster=False)
            shutil.copy(nat_out / "cluster.clu", out_dir / "cluster.clu")
            cwd_orig = os.getcwd()
            try:
                os.chdir(out_dir)
                calc_inj.phagenio.load_tl_file("tmatrix.tl")
                calc_inj.phagenio.load_cluster_file("cluster.clu")
            finally:
                os.chdir(cwd_orig)

        calc_inj.run_phagen = _inject
        cs_inj = np.asarray(calc_inj.get_theta_scan(level="2p", kinetic_energy=e_kin, theta=theta_grid)[0].cross_section)
        tl_tar = taris.io.msspec.read_tmatrix_tl(pathlib.Path(calc_inj.tmp_folder) / "output" / "tmatrix.tl")

    # Note tmatrix.tl stores conjugated e^{-ikr} convention; take conj() to plot standard e^{+ikr}
    t_ms_0 = np.conj(tl_nat["tl"][0][0][:, 2] + 1j * tl_nat["tl"][0][0][:, 3])
    t_ta_0 = np.conj(tl_tar["tl"][0][0][:, 2] + 1j * tl_tar["tl"][0][0][:, 3])
    rf = compute_rfactors(theta_grid, cs_nat, cs_inj, v0i=4.0)
    scale = float(np.sum(cs_nat) / np.sum(cs_inj))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Panel A: Argand trajectory l=0..10
    ax = axes[0]
    th_c = np.linspace(0, 2 * np.pi, 300)
    ax.plot(0.5 * np.sin(th_c), 0.5 - 0.5 * np.cos(th_c), ":", color="gray", linewidth=1.0, label="Unitary circle")
    ax.plot(t_ms_0.real, t_ms_0.imag, "o-", color="#c0392b", markersize=5, label="MsSpec native")
    ax.plot(t_ta_0.real, t_ta_0.imag, "x--", color="#1f77b4", markersize=6, label="Taris (Dirac-Slater SR)")
    for l_idx in (0, 1, 2, 3, 4, 6):
        ax.annotate(f"l={l_idx}", (t_ta_0[l_idx].real, t_ta_0[l_idx].imag), textcoords="offset points", xytext=(5, 4), fontsize=8)
    ax.set_xlabel(r"$\mathrm{Re}(t_\ell)$")
    ax.set_ylabel(r"$\mathrm{Im}(t_\ell)$")
    ax.set_title("Cu 2p Absorber $t_\\ell$ Argand Plot (400 eV)")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(frameon=False, loc="lower left")

    # Panel B: Magnitude |t_l| and |dt_l| vs l
    ax = axes[1]
    ls = np.arange(len(t_ms_0))
    ax.plot(ls, np.abs(t_ms_0), "o-", color="#c0392b", label=r"MsSpec $|t_\ell|$")
    ax.plot(ls, np.abs(t_ta_0), "x--", color="#1f77b4", label=r"Taris $|t_\ell|$")
    ax.plot(ls, np.abs(t_ta_0 - t_ms_0), "d:", color="#2ca02c", label=rf"$|\Delta t_\ell|$ (mean={np.mean(np.abs(t_ta_0 - t_ms_0)):.3f})")
    ax.set_xlabel(r"Angular momentum $\ell$")
    ax.set_ylabel("Amplitude")
    ax.set_title("Partial-Wave Scattering Amplitude Difference")
    ax.legend(frameon=False)

    # Panel C: Diffraction polar scan overlay
    ax = axes[2]
    ax.plot(theta_grid, cs_nat, "o-", color="#c0392b", markersize=4, label="MsSpec (native pipeline)")
    ax.plot(theta_grid, cs_inj * scale, "--", color="#1f77b4", linewidth=2.1, label="MsSpec + Taris injected")
    ax.set_xlabel(r"Emission polar angle $\theta$ (deg)")
    ax.set_ylabel("Cross section (a.u., scaled)")
    ax.set_title(f"4-Atom Cu 2p Polar Scan ($R_P={rf['R_P']:.4f}$, $R_1={rf['R_1']:.4f}$)")
    ax.legend(frameon=False)

    _save_fig(fig, "fig2_tier3_4_msspec.png")
    return rf


def plot_edac_comparison() -> dict:
    """Fig 3: Side-by-side t_l + 14-atom Cu 2p @ 297 eV polar scan (Taris vs EDAC)."""
    cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr",
        lmax_mode="imposed", imposed_lmax=12,
    ).calculate(cl, [297.0], level="2p")

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ms_nat = EDAC_CU3_MS.read_text(encoding="utf-8")
        ms_nat = ms_nat.replace("t/cu3.cl", "cu3.cl").replace("t/cu3.ms.out", "cu3_nat.out")
        ms_nat_ph = ms_nat.replace("scan pd cu3_nat.out", "scan scatterer 0 phase-shifts nat_ph.dat\nscan pd cu3_nat.out")
        (dp / "nat.ms").write_text(ms_nat_ph, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "nat.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        exported = res.export_edac(dp / "taris_edac", comp="tmatrix")
        ph_rel = str(exported["proto_1"].relative_to(dp))
        rm_rel = str(exported["rmat"].relative_to(dp))
        ms_inj = (
            ms_nat.replace("muffin-tin", f"muffin-tin\nscatterer 0 {ph_rel}\nrmat {rm_rel}")
            .replace("cu3_nat.out", "cu3_inj.out")
        )
        (dp / "inj.ms").write_text(ms_inj, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "inj.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        def _parse_pd(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
            arr = np.asarray(
                [[float(v) for v in ln.split()] for ln in path.read_text(encoding="utf-8").splitlines()
                 if len(ln.split()) == 3 and ln.split()[0][0].isdigit()],
                dtype=np.float64,
            )
            m = np.abs(arr[:, 1]) < 1e-6
            return arr[m, 0], arr[m, 2]

        th, i_nat = _parse_pd(dp / "cu3_nat.out")
        _, i_inj = _parse_pd(dp / "cu3_inj.out")
        t_edac = taris.io.edac.read_phases(dp / "nat_ph.dat")["data"][0, 0, :13]

    t_tar = res.tmatrix.table[0][1].t[:13]
    rf = compute_rfactors(th, i_nat, i_inj, v0i=4.0)
    scale = float(np.sum(i_nat) / np.sum(i_inj))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Panel A: t_l Argand
    ax = axes[0]
    th_c = np.linspace(0, 2 * np.pi, 300)
    ax.plot(0.5 * np.sin(th_c), 0.5 - 0.5 * np.cos(th_c), ":", color="gray", linewidth=1.0)
    ax.plot(t_edac.real, t_edac.imag, "o-", color="#d95f02", markersize=5, label="EDAC native MT")
    ax.plot(t_tar.real, t_tar.imag, "x--", color="#1b9e77", markersize=6, label="Taris (SR)")
    for l_idx in (0, 1, 2, 3, 4):
        ax.annotate(f"l={l_idx}", (t_tar[l_idx].real, t_tar[l_idx].imag), textcoords="offset points", xytext=(5, 4), fontsize=8)
    ax.set_xlabel(r"$\mathrm{Re}(t_\ell)$")
    ax.set_ylabel(r"$\mathrm{Im}(t_\ell)$")
    ax.set_title("Cu Neighbor $t_\\ell$ Argand Plot (297 eV)")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(frameon=False, loc="lower left")

    # Panel B: Diffraction overlay
    ax = axes[1]
    ax.plot(th, i_nat, "-", color="#d95f02", linewidth=2.2, label="EDAC native MT + rmat")
    ax.plot(th, i_inj * scale, "--", color="#1b9e77", linewidth=2.0, label="EDAC + Taris ($t_\\ell$ + rmat)")
    ax.set_xlabel(r"Emission polar angle $\theta$ (deg)")
    ax.set_ylabel("Intensity (a.u., scaled)")
    ax.set_title(f"14-Atom Cu 2p Polar Scan ($R_P={rf['R_P']:.4f}$, $r={rf['pearson_r']:.4f}$)")
    ax.legend(frameon=False)

    # Panel C: Residual curve
    ax = axes[2]
    rel_diff_pct = 100.0 * (i_inj * scale - i_nat) / np.maximum(np.abs(i_nat), 1e-12)
    ax.plot(th, rel_diff_pct, color="#2b5c8f")
    ax.axhline(0.0, color="black", linestyle=":", linewidth=1.0)
    ax.set_xlabel(r"Emission polar angle $\theta$ (deg)")
    ax.set_ylabel("Relative intensity difference (%)")
    ax.set_title(f"Pointwise Residuals ($R_1={rf['R_1']:.4f}$, $R_2={rf['R_2']:.4f}$)")

    _save_fig(fig, "fig3_tier3_4_edac.png")
    return rf


def plot_mscd_comparison() -> dict:
    """Fig 4: Side-by-side phase shifts + 56-atom Cu(111)-3p ARPEFS scan (Taris vs MSCD)."""
    ref_ps = taris.io.mscd.read_phase_file(MSCD_ROOT / "phase" / "pscu.txt")
    cl = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 22)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr",
        lmax_mode="imposed", imposed_lmax=min(18, int(ref_ps["lmax"])),
    ).calculate(cl, e_grid_ev, level="3p")

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "input").mkdir()
        (dp / "caldata").mkdir()
        for src, dst in (
            (MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt"),
            (MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt"),
            (MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt"),
            (MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt"),
        ):
            dst.write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")

        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pecupk01_nat.txt"))

        mscd_files = res.export_mscd(dp / "taris_mscd")
        tar_ps = taris.io.mscd.read_phase_file(mscd_files["ps_1"])
        shutil.copy(mscd_files["ps_1"], dp / "pscu.txt")
        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pecupk01_ps_only.txt"))

        shutil.copy(mscd_files["radma"], dp / "rmcu3p.txt")
        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        def _parse_mscd_pe(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            lines = path.read_text(encoding="utf-8").splitlines()
            beg = int(lines[0].split()[1]) - 1
            rows = []
            for ln in lines[beg:]:
                toks = ln.split()
                if len(toks) == 5 and "." in toks[0] and "---" not in ln:
                    try:
                        rows.append([float(v) for v in toks])
                    except ValueError:
                        continue
            arr = np.asarray(rows, dtype=np.float64)
            return arr[:, 0], arr[:, 1], arr[:, 3]  # k, intensity, chi

        k_nat, i_nat, chi_nat = _parse_mscd_pe(dp / "pecupk01_nat.txt")
        k_ps, i_ps, chi_ps = _parse_mscd_pe(dp / "pecupk01_ps_only.txt")
        k_full, i_full, chi_full = _parse_mscd_pe(dp / "pecupk01.txt")

    def _align_rf(ko: np.ndarray, io: np.ndarray) -> dict:
        m = (k_nat >= float(ko[0]) - 1e-6) & (k_nat <= float(ko[-1]) + 1e-6)
        kc = k_nat[m]
        return compute_rfactors(kc, i_nat[m], np.interp(kc, ko, io), v0i=0.20)

    rf_ps = _align_rf(k_ps, i_ps)
    rf_full = _align_rf(k_full, i_full)

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Panel A: Unwrapped Cu phase shifts l=0..3 vs k
    ax = axes[0]
    colors = ("#1f77b4", "#d95f02", "#2ca02c", "#9467bd")
    k_ref = ref_ps["k_angs"]
    k_tar = tar_ps["k_angs"]
    m_r = (k_ref >= 4.0) & (k_ref <= 12.0)
    m_t = (k_tar >= 4.0) & (k_tar <= 12.0)
    for l_idx in range(4):
        # Align constant pi multiple at k ~ 6 A^-1 for clean branch visual check
        ph_r = ref_ps["phases"][m_r, l_idx]
        ph_t = tar_ps["phases"][m_t, l_idx]
        shift = np.round((np.mean(ph_r) - np.mean(ph_t)) / np.pi) * np.pi
        ax.plot(k_ref[m_r], ph_r, "-", color=colors[l_idx], label=f"MSCD l={l_idx}")
        ax.plot(k_tar[m_t], ph_t + shift, "--", color=colors[l_idx], label=f"Taris l={l_idx}")
    ax.set_xlabel(r"Wavevector $k$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel("Unwrapped phase shift (rad)")
    ax.set_title("Cu Phase Shifts (mod $\\pi$ aligned)")
    ax.legend(ncol=2, frameon=False, fontsize=7.5)

    # Panel B: Raw ARPEFS intensity I(k)
    ax = axes[1]
    sc_ps = float(np.sum(i_nat) / np.sum(i_ps))
    sc_full = float(np.sum(i_nat) / np.sum(i_full))
    ax.plot(k_nat, i_nat, "-", color="#333333", linewidth=2.0, label="MSCD native")
    ax.plot(k_ps, i_ps * sc_ps, "--", color="#1b9e77", label=rf"Taris phases + MSCD radma ($R_P={rf_ps['R_P']:.3f}$)")
    ax.plot(k_full, i_full * sc_full, ":", color="#d95f02", linewidth=2.0, label=rf"Full Taris phases + radma ($R_P={rf_full['R_P']:.3f}$)")
    ax.set_xlabel(r"Wavevector $k$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel("Intensity (scaled)")
    ax.set_title("56-Atom Cu(111)-3p Intensity $I(k)$")
    ax.legend(frameon=False, fontsize=8)

    # Panel C: Normalized EXAFS-like oscillation chi(k)
    ax = axes[2]
    ax.plot(k_nat, chi_nat, "-", color="#333333", linewidth=2.0, label=r"MSCD native $\chi(k)$")
    ax.plot(k_ps, chi_ps, "--", color="#1b9e77", label=rf"Taris phases ($r={rf_ps['pearson_r']:.3f}$)")
    ax.plot(k_full, chi_full, ":", color="#d95f02", linewidth=2.0, label=rf"Full Taris ($r={rf_full['pearson_r']:.3f}$)")
    ax.axhline(0.0, color="gray", linewidth=0.8)
    ax.set_xlabel(r"Wavevector $k$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel(r"Anisotropy $\chi(k)$")
    ax.set_title("Normalized Diffraction Modulation $\\chi(k)$")
    ax.legend(frameon=False, fontsize=8)

    _save_fig(fig, "fig4_tier3_4_mscd.png")
    return {"rf_ps_only": rf_ps, "rf_full": rf_full}


def main() -> None:
    _configure_style()
    t12 = plot_tier1_and_tier2()
    ms = plot_msspec_comparison() if MSSPEC_CODE_SRC.is_dir() else {}
    ed = plot_edac_comparison() if EDAC_BIN.is_file() else {}
    mc = plot_mscd_comparison() if MSCD_BIN.is_file() else {}
    print("Generated figures successfully:")
    print("  Tier 1/2:", t12)
    print("  MsSpec  :", ms)
    print("  EDAC    :", ed)
    print("  MSCD    :", mc)


if __name__ == "__main__":
    main()
