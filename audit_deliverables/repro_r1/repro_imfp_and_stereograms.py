#!/usr/bin/env python3
"""Fresh Round-1 rerun of IMFP check (TPP-2M + MSCD ARPEFS), 5x 2D Stereograms (EDAC + MsSpec),
and FEFF6L 55-atom Cu backscattering against build_repro/libtaris.so."""

from __future__ import annotations

import json
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
from ase.build import bulk

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
ORIG = ROOT / "paper" / "orig_data_v017_readonly"
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"
BUILD_REPRO = ROOT / "build_repro"

sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "paper" / "pub1_cpc" / "scripts"))

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV  # noqa: E402
import run_v011_bulletproof_suite as suite  # noqa: E402
import run_pub1_imfp_check as imfp_script  # noqa: E402
import run_pub1_stereograms as stereo_script  # noqa: E402
import run_feff6l_benchmark as feff_script  # noqa: E402
from msspec.utils import hemispherical_cluster  # noqa: E402


def rerun_imfp() -> dict:
    cl_cu13 = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    e_grid = np.geomspace(25.0, 1200.0, 28)
    res_hl = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(
        cl_cu13, kinetic_energy=e_grid, level="2p"
    )
    res_tpp = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12, imfp="tpp2m"
    ).calculate(cl_cu13, kinetic_energy=e_grid, level="2p")

    rho, nv, mw, eg = taris.TPP2M_MATERIALS["Cu"]
    tpp_exact = taris.tpp2m_imfp_angstrom(e_grid, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg)
    max_imfp_err = float(np.max(np.abs(res_tpp.tmatrix.imfp_angstrom - tpp_exact)))
    max_re_v0_diff = float(np.max(np.abs(np.real(res_tpp.tmatrix.v0_ry - res_hl.tmatrix.v0_ry))))

    cl_arpefs = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 26)
    e_arpefs_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV

    res_mscd_hl = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15
    ).calculate(cl_arpefs, kinetic_energy=e_arpefs_ev, level="3p")
    res_mscd_tpp = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15, imfp="tpp2m"
    ).calculate(cl_arpefs, kinetic_energy=e_arpefs_ev, level="3p")

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "input").mkdir()
        (dp / "caldata").mkdir()
        for src, dst in [
            (suite.MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt"),
            (suite.MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt"),
            (suite.MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt"),
            (suite.MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt"),
        ]:
            dst.write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")

        subprocess.run([str(suite.MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_nat.txt"))

        ex_hl = res_mscd_hl.export_mscd(dp / "tar_hl")
        shutil.copy(ex_hl["ps_1"], dp / "pscu.txt")
        shutil.copy(ex_hl["radma"], dp / "rmcu3p.txt")
        subprocess.run([str(suite.MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_hl.txt"))

        ex_tp = res_mscd_tpp.export_mscd(dp / "tar_tpp")
        shutil.copy(ex_tp["ps_1"], dp / "pscu.txt")
        shutil.copy(ex_tp["radma"], dp / "rmcu3p.txt")
        subprocess.run([str(suite.MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_tpp.txt"))

        k_exp, _, chi_exp = imfp_script._parse_exp(dp / "excupk01.txt")
        k_nat, i_nat, chi_nat = imfp_script._parse_pe(dp / "pe_nat.txt")
        k_hl, i_hl, chi_hl = imfp_script._parse_pe(dp / "pe_hl.txt")
        k_tp, i_tp, chi_tp = imfp_script._parse_pe(dp / "pe_tpp.txt")

        k_lo = max(float(k_exp[0]), float(k_nat[0]), float(k_hl[0]), float(k_tp[0]))
        k_hi = min(float(k_exp[-1]), float(k_nat[-1]), float(k_hl[-1]), float(k_tp[-1]))
        mask = (k_nat >= k_lo - 1e-6) & (k_nat <= k_hi + 1e-6)
        kc = k_nat[mask]

        chi_e_c = np.interp(kc, k_exp, chi_exp)
        chi_n_c = chi_nat[mask] if np.std(chi_nat[mask]) > 0 else suite.normalize_chi_arpefs(kc, i_nat[mask])
        chi_h_c = np.interp(kc, k_hl, chi_hl) if np.std(chi_hl) > 0 else suite.normalize_chi_arpefs(kc, np.interp(kc, k_hl, i_hl))
        chi_t_c = np.interp(kc, k_tp, chi_tp) if np.std(chi_tp) > 0 else suite.normalize_chi_arpefs(kc, np.interp(kc, k_tp, i_tp))

    out = {
        "taris_version": taris.version(),
        "max_imfp_err_ang": max_imfp_err,
        "max_re_v0_diff_ry": max_re_v0_diff,
        "arpefs": {
            "rf_nat_vs_exp": suite.compute_rfactors(kc, chi_e_c, chi_n_c, v0i=0.20),
            "rf_hl_vs_exp": suite.compute_rfactors(kc, chi_e_c, chi_h_c, v0i=0.20),
            "rf_tpp2m_vs_exp": suite.compute_rfactors(kc, chi_e_c, chi_t_c, v0i=0.20),
            "rf_tpp2m_vs_hl": suite.compute_rfactors(kc, chi_h_c, chi_t_c, v0i=0.20),
        },
    }
    (OUT_DIR / "pub1_imfp_v013.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def rerun_stereograms() -> dict:
    st_th = np.linspace(0.0, 78.0, 31)
    st_ph = np.linspace(0.0, 356.0, 90)
    edac_th = np.linspace(0.0, 76.0, 39)
    edac_ph = np.linspace(0.0, 354.0, 60)

    c1 = stereo_script.run_edac_cu50_stereo(edac_th, edac_ph)

    cl_cu = hemispherical_cluster(bulk("Cu", cubic=True), planes=4, emitter_plane=3)
    cl_cu.absorber = int(np.argmin(np.sum(cl_cu.get_positions() ** 2, axis=1)))
    r2 = suite._run_msspec_ablation(cl_cu, level="2p", e_kin=300.0, lmax=12, order=3, stereo_theta=st_th, stereo_phi=st_ph, do_3way=False)
    c2 = stereo_script._pack_msspec_case("cu_msspec_42", "Cu(001)", "Cu 2p", r2)

    cl_mgo = suite.make_slab_hemisphere(bulk("MgO", "rocksalt", a=4.212, cubic=True), "O", radius=5.8, z_max=4.3)
    r3 = suite._run_msspec_ablation(cl_mgo, level="1s", e_kin=400.0, lmax=12, order=3, stereo_theta=st_th, stereo_phi=st_ph, do_3way=False)
    c3 = stereo_script._pack_msspec_case("mgo_msspec_51", "MgO(001)", "O 1s", r3)

    cl_ag = suite.make_slab_hemisphere(bulk("Ag", cubic=True), "Ag", radius=6.2, z_max=4.6)
    r4 = suite._run_msspec_ablation(cl_ag, level="3d", e_kin=400.0, lmax=14, order=3, stereo_theta=st_th, stereo_phi=st_ph, do_3way=False)
    c4 = stereo_script._pack_msspec_case("ag_msspec_34", "Ag(001)", "Ag 3d", r4)

    cl_w = suite.make_slab_hemisphere(bulk("W", cubic=True), "W", radius=6.0, z_max=4.8)
    r5 = suite._run_msspec_ablation(
        cl_w, level="4f", e_kin=500.0, lmax=14, order=3,
        taris_rel="sr", msspec_rel="scalar_relativistic",
        stereo_theta=st_th, stereo_phi=st_ph, do_3way=False,
    )
    c5 = stereo_script._pack_msspec_case("w_msspec_34", "W(001)", "W 4f", r5, rel_note="SR")

    out = {"cases": [c1, c2, c3, c4, c5]}
    (OUT_DIR / "pub1_stereograms.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def rerun_feff6l() -> dict:
    feff_src = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/spec_CODES/Feff6ldist/feff6L.f")
    feff_inp_path = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/spec_CODES/Feff6ldist/feff.inp")
    feff_bin = BUILD_REPRO / "feff6l"
    if not feff_bin.exists():
        subprocess.run(["gfortran", "-O3", "-march=native", "-std=legacy", "-o", str(feff_bin), str(feff_src)], check=True)

    feff_raw = feff_inp_path.read_text(encoding="utf-8")
    mod_inp = feff_raw.replace(
        "TITLE Cu crystal, 4 shells",
        "TITLE Cu crystal, 4 shells\nCONTROL 1 0 0 0\nPRINT   3 0 0 0",
    )
    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "feff.inp").write_text(mod_inp, encoding="utf-8")
        t0 = time.perf_counter()
        subprocess.run([str(feff_bin)], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        feff_wall_s = time.perf_counter() - t0
        emesh = (dp / "emesh.dat").read_text(encoding="utf-8").splitlines()
        edge_ry = float(emesh[0].split()[3])
        meta0, _ = feff_script._parse_phase_dat(dp / "phase00.dat", edge_ry)
        meta1, rows1 = feff_script._parse_phase_dat(dp / "phase01.dat", edge_ry)

    atoms_block = feff_raw.split("ATOMS")[1].strip().splitlines()
    pos = np.array([[float(t[0]), float(t[1]), float(t[2])] for ln in atoms_block for t in [ln.split()] if t])
    cl = taris.Cluster(symbols=["Cu"] * len(pos), positions_angstrom=pos, absorber_index=0, core_hole_labels=["1s"] + [None] * (len(pos) - 1))
    sel = [r for r in rows1 if 20.0 <= r["e_kin_ev"] <= 1550.0]
    ekins = np.array([r["e_kin_ev"] for r in sel], dtype=np.float64)

    t1 = time.perf_counter()
    res = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(
        cl, kinetic_energy=ekins, level="1s"
    )
    taris_wall_s = time.perf_counter() - t1

    l_cmp = 8
    f_fwd_feff, f_fwd_tar, f_bwd_feff, f_bwd_tar, mean_dt_per_e = [], [], [], [], []
    for ie, r_f in enumerate(sel):
        k_f, d_f = r_f["p_bohr"], r_f["delta"]
        k_t = complex(res.tmatrix.k_eff[ie])
        d_t = res.tmatrix.table[ie][1].delta
        t_dim_f = np.exp(1j * d_f[: l_cmp + 1]) * np.sin(d_f[: l_cmp + 1])
        t_dim_t = np.exp(1j * d_t[: l_cmp + 1]) * np.sin(d_t[: l_cmp + 1])
        mean_dt_per_e.append(float(np.mean(np.abs(t_dim_t - t_dim_f))))
        f_fwd_feff.append(abs(feff_script._scattering_amp(k_f, d_f, 0.0, l_cmp)))
        f_fwd_tar.append(abs(feff_script._scattering_amp(k_t, d_t, 0.0, l_cmp)))
        f_bwd_feff.append(abs(feff_script._scattering_amp(k_f, d_f, 180.0, l_cmp)))
        f_bwd_tar.append(abs(feff_script._scattering_amp(k_t, d_t, 180.0, l_cmp)))

    rf_fwd = suite.compute_rfactors(ekins, np.asarray(f_fwd_feff), np.asarray(f_fwd_tar), v0i=4.0)
    rf_bwd = suite.compute_rfactors(ekins, np.asarray(f_bwd_feff), np.asarray(f_bwd_tar), v0i=4.0)
    out = {
        "feff_wall_s": feff_wall_s,
        "taris_wall_s": taris_wall_s,
        "feff_bulk_rmt_ang": float(meta0.get("pot1_rmt_ang", meta1.get("pot1_rmt_ang", float("nan")))),
        "taris_bulk_rmt_ang": float(res.muffintin.prototypes[1].r_mt_bohr * BOHR_TO_ANGSTROM),
        "mean_abs_dt_overall": float(np.mean(mean_dt_per_e)),
        "rf_fwd_0deg": rf_fwd,
        "rf_bwd_180deg": rf_bwd,
    }
    (OUT_DIR / "feff6l_benchmark_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print("Running IMFP check...", flush=True)
    imfp_new = rerun_imfp()
    imfp_orig = json.loads((ORIG / "pub1_imfp_v013.json").read_text())

    print("Running 5x 2D Stereograms...", flush=True)
    st_new = rerun_stereograms()
    st_orig = json.loads((ORIG / "pub1_stereograms.json").read_text())

    print("Running FEFF6L benchmark...", flush=True)
    feff_new = rerun_feff6l()
    feff_orig = json.loads((ORIG / "feff6l_benchmark_results.json").read_text())

    diff = {
        "imfp": {
            "orig_max_imfp_err": imfp_orig["max_imfp_err_ang"],
            "rerun_max_imfp_err": imfp_new["max_imfp_err_ang"],
            "orig_tpp2m_RP": imfp_orig["arpefs"]["rf_tpp2m_vs_exp"]["R_P"],
            "rerun_tpp2m_RP": imfp_new["arpefs"]["rf_tpp2m_vs_exp"]["R_P"],
            "orig_tpp2m_r": imfp_orig["arpefs"]["rf_tpp2m_vs_exp"]["pearson_r"],
            "rerun_tpp2m_r": imfp_new["arpefs"]["rf_tpp2m_vs_exp"]["pearson_r"],
            "orig_hl_RP": imfp_orig["arpefs"]["rf_hl_vs_exp"]["R_P"],
            "rerun_hl_RP": imfp_new["arpefs"]["rf_hl_vs_exp"]["R_P"],
        },
        "stereograms": {
            c_o["key"]: {
                "orig_R_P": c_o["rf_stereo_2d"]["R_P"],
                "rerun_R_P": c_n["rf_stereo_2d"]["R_P"],
                "abs_diff_R_P": abs(c_n["rf_stereo_2d"]["R_P"] - c_o["rf_stereo_2d"]["R_P"]),
                "orig_r": c_o["rf_stereo_2d"]["pearson_r"],
                "rerun_r": c_n["rf_stereo_2d"]["pearson_r"],
                "abs_diff_r": abs(c_n["rf_stereo_2d"]["pearson_r"] - c_o["rf_stereo_2d"]["pearson_r"]),
            }
            for c_o, c_n in zip(st_orig["cases"], st_new["cases"])
        },
        "feff6l": {
            "orig_bwd_RP": feff_orig["rf_bwd_180deg"]["R_P"],
            "rerun_bwd_RP": feff_new["rf_bwd_180deg"]["R_P"],
            "orig_bwd_r": feff_orig["rf_bwd_180deg"]["pearson_r"],
            "rerun_bwd_r": feff_new["rf_bwd_180deg"]["pearson_r"],
            "orig_fwd_r": feff_orig["rf_fwd_0deg"]["pearson_r"],
            "rerun_fwd_r": feff_new["rf_fwd_0deg"]["pearson_r"],
            "orig_mean_dt": feff_orig["mean_abs_dt_overall"],
            "rerun_mean_dt": feff_new["mean_abs_dt_overall"],
            "feff_O3_native_wall_s": feff_new["feff_wall_s"],
            "taris_wall_s": feff_new["taris_wall_s"],
        },
    }
    (OUT_DIR / "crosscode_diff.json").write_text(json.dumps(diff, indent=2), encoding="utf-8")
    print(json.dumps(diff, indent=2))


if __name__ == "__main__":
    main()
