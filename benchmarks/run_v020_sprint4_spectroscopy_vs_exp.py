#!/usr/bin/env python3
"""Sprint 4 End-to-End Spectroscopy Benchmark for Taris v0.2.0:
  - Exp 4A: Cu(111)-3p ARPEFS vs. real experiment (excupk01.txt) inside MSCD
            comparing HL vs. HL+TPP-2M vs. MPSE (FEFF10 loss.dat) vs. Penn FPA.
  - Exp 4B: EDAC 50-atom Cu(001) PED (polar & azimuthal scans) comparing
            HL vs. MPSE (FEFF10 loss.dat) vs. Penn FPA.
  - Exp 4C: MsSpec MgO(001) O 1s PED (150 eV & 400 eV polar scans) comparing
            HL (no gap) vs. MPSE (Eg=7.8 eV) vs. Penn FPA (Eg=7.8 eV).
  - Exp 4D: Diamond C K-edge (eelsdb21541) & Si K-edge (eelsdb22050) XANES/EELS
            vs. real experimental spectra via ExactKKRSolver (HL vs. MPSE vs. Penn).

Outputs:
  - benchmarks/v020_sprint4_results.json
  - benchmarks/figures_v020/fig_sprint4_spectroscopy_vs_exp.{png,pdf}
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
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(WORKSPACE_ROOT / "release" / "msspec_fast_phagen" / "code" / "src"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from ase.build import bulk  # noqa: E402
import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV  # noqa: E402

import run_v011_bulletproof_suite as v011  # noqa: E402
import run_v014_diamond_zincblende_xanes_eels as v014  # noqa: E402

FEFF10_CU_LOSS = pathlib.Path(
    "/home/mohammed/Desktop/REAL-WORK/my_OWN_MsSpec/online_codes/feff10/feff10_github/examples/MPSE/Cu/loss.dat"
)
EXP_DIR = REPO_ROOT / "benchmarks" / "expdata_open"
OUT_JSON = REPO_ROOT / "benchmarks" / "v020_sprint4_results.json"
FIG_DIR = REPO_ROOT / "benchmarks" / "figures_v020"


def _parse_mscd_exp(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    beg = int(lines[0].split()[1]) - 1
    rows = []
    for ln in lines[beg:]:
        toks = ln.split()
        if len(toks) == 4 and "." in toks[0]:
            try:
                rows.append([float(v) for v in toks])
            except ValueError:
                continue
    arr = np.asarray(rows, dtype=np.float64)
    return arr[:, 0], arr[:, 1], arr[:, 3]


def _parse_mscd_pe(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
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
    return arr[:, 0], arr[:, 1], arr[:, 3]


def _best_k_shift_rp(k: np.ndarray, chi_exp: np.ndarray, chi_cal: np.ndarray, v0i: float = 0.20) -> dict[str, float]:
    raw = v011.compute_rfactors(k, chi_exp, chi_cal, v0i=v0i)
    best = dict(raw)
    best["shift_e_ev"] = 0.0
    # Scan rigid inner-potential shift dE in [-10, +10] eV (0.5 eV steps)
    for de_ev in np.linspace(-10.0, 10.0, 41):
        e_orig = ((k * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
        e_sh = e_orig + de_ev
        if np.any(e_sh <= 1.0):
            continue
        k_sh = np.sqrt(e_sh / RY_TO_EV) / BOHR_TO_ANGSTROM
        chi_sh = np.interp(k, k_sh, chi_cal, left=chi_cal[0], right=chi_cal[-1])
        rf = v011.compute_rfactors(k, chi_exp, chi_sh, v0i=v0i)
        if rf["R_P"] < best["R_P"]:
            best = dict(rf)
            best["shift_e_ev"] = float(de_ev)
    return {"raw": raw, "shifted": best}


def run_exp4a_cu111_arpefs() -> dict[str, Any]:
    cl = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 26)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV

    cu_loss = taris.load_elf_file(FEFF10_CU_LOSS, omega_p_ref_ev=19.1462223) if FEFF10_CU_LOSS.is_file() else taris.get_optical_elf("Cu")
    results: dict[str, Any] = {}
    with cu_loss.fit_poles(n_poles=16, method="kas_equal_area", broaden_poles=False) as p_cu:
        modes = [
            ("hl", dict(xc="hl", imfp=None, poles=None, mpse_config=None)),
            ("hl_tpp2m", dict(xc="hl", imfp="tpp2m", poles=None, mpse_config=None)),
            ("mpse", dict(xc="mpse", imfp=None, poles=p_cu, mpse_config=taris.MpseConfig(dispersion="lundqvist"))),
            ("penn", dict(xc="penn", imfp=None, poles=p_cu, mpse_config=taris.MpseConfig(dispersion="penn_fpa"))),
        ]
        with tempfile.TemporaryDirectory() as d:
            dp = pathlib.Path(d)
            (dp / "input").mkdir()
            (dp / "caldata").mkdir()
            for src, dst in [
                (v011.MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt"),
                (v011.MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt"),
                (v011.MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt"),
                (v011.MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt"),
            ]:
                dst.write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")

            k_exp, _i_exp, chi_exp = _parse_mscd_exp(dp / "excupk01.txt")
            kc_ref = None
            chi_exp_c = None

            # Run native MSCD baseline (MSCD's own pscu.txt and rmcu3p.txt)
            subprocess.run([str(v011.MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            k_nat, i_nat, chi_nat = _parse_mscd_pe(dp / "pecupk01.txt")
            k_lo_n = max(float(k_exp[0]), float(k_nat[0]))
            k_hi_n = min(float(k_exp[-1]), float(k_nat[-1]))
            mask_n = (k_nat >= k_lo_n - 1e-6) & (k_nat <= k_hi_n + 1e-6)
            kc_ref = k_nat[mask_n]
            chi_exp_c = np.interp(kc_ref, k_exp, chi_exp)
            chi_nat_c = np.interp(kc_ref, k_nat, chi_nat)
            if np.std(chi_nat_c) <= 1e-12:
                chi_nat_c = v011.normalize_chi_arpefs(kc_ref, np.interp(kc_ref, k_nat, i_nat))
            results["mscd_native"] = {
                "chi": chi_nat_c.tolist(),
                "score": _best_k_shift_rp(kc_ref, chi_exp_c, chi_nat_c, v0i=0.20),
            }

            for name, kw in modes:
                res_t = taris.Calculator(
                    spectroscopy="PED", relativity="sr", lmax_mode="imposed", imposed_lmax=15,
                    cache=False, **kw,
                ).calculate(cl, kinetic_energy=e_grid_ev, level="3p")
                ex = res_t.export_mscd(dp / f"tar_{name}")
                shutil.copy(ex["ps_1"], dp / "pscu.txt")
                shutil.copy(ex["radma"], dp / "rmcu3p.txt")
                subprocess.run([str(v011.MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                k_cal, i_cal, chi_cal = _parse_mscd_pe(dp / "pecupk01.txt")

                if kc_ref is None:
                    k_lo = max(float(k_exp[0]), float(k_cal[0]))
                    k_hi = min(float(k_exp[-1]), float(k_cal[-1]))
                    mask = (k_cal >= k_lo - 1e-6) & (k_cal <= k_hi + 1e-6)
                    kc_ref = k_cal[mask]
                    chi_exp_c = np.interp(kc_ref, k_exp, chi_exp)
                chi_c = np.interp(kc_ref, k_cal, chi_cal)
                if np.std(chi_c) <= 1e-12:
                    chi_c = v011.normalize_chi_arpefs(kc_ref, np.interp(kc_ref, k_cal, i_cal))
                score = _best_k_shift_rp(kc_ref, chi_exp_c, chi_c, v0i=0.20)
                results[name] = {
                    "chi": chi_c.tolist(),
                    "score": score,
                }
            return {
                "elf_source": str(cu_loss.source or cu_loss.name),
                "k_angs": kc_ref.tolist(),
                "chi_exp": chi_exp_c.tolist(),
                "modes": results,
            }


def run_exp4b_edac_cu4() -> dict[str, Any]:
    cu4_text = v011.EDAC_CU4_MS.read_text(encoding="utf-8")
    coords = []
    for ln in cu4_text.splitlines():
        if ln.strip().startswith("add cluster atom Cu"):
            toks = ln.split()
            coords.append([float(toks[-3]), float(toks[-2]), float(toks[-1])])
    pos = np.asarray(coords, dtype=np.float64)
    cl_t = taris.Cluster(
        symbols=["Cu"] * len(pos),
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=["2p"] + [None] * (len(pos) - 1),
    )
    e_grid = np.array([260.0, 280.0, 297.0, 315.0, 335.0])
    th_1d = np.linspace(0.0, 76.0, 39)
    ph_1d = np.linspace(0.0, 90.0, 31)

    def _run_edac(dp: pathlib.Path, inject_clause: str, tag: str) -> tuple[np.ndarray, np.ndarray]:
        base = "\n".join(
            ln for ln in cu4_text.splitlines()
            if not ln.strip().startswith("emission angle")
            and not ln.strip().startswith("scan pd")
            and not ln.strip().startswith("cluster output")
            and ln.strip() != "end"
        )
        if inject_clause:
            base = base.replace("muffin-tin", f"muffin-tin\n{inject_clause}")
        s_th = base + f"\nemission angle theta 0 76 {th_1d.size}\nemission angle phi 0 0 1\nscan pd {tag}_th.out\nend\n"
        (dp / f"{tag}_th.ms").write_text(s_th, encoding="utf-8")
        subprocess.run([str(v011.EDAC_BIN), f"{tag}_th.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_th = v011._parse_edac_pd(dp / f"{tag}_th.out", th_1d.size, 1)

        s_ph = base + f"\nemission angle theta 45 45 1\nemission angle phi 0 90 {ph_1d.size}\nscan pd {tag}_ph.out\nend\n"
        (dp / f"{tag}_ph.ms").write_text(s_ph, encoding="utf-8")
        subprocess.run([str(v011.EDAC_BIN), f"{tag}_ph.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_ph = v011._parse_edac_pd(dp / f"{tag}_ph.out", 1, ph_1d.size)
        return arr_th, arr_ph

    cu_loss = taris.load_elf_file(FEFF10_CU_LOSS, omega_p_ref_ev=19.1462223) if FEFF10_CU_LOSS.is_file() else taris.get_optical_elf("Cu")
    out: dict[str, Any] = {"natoms": int(len(pos)), "energy_ev": 297.0, "theta_deg": th_1d.tolist(), "phi_deg": ph_1d.tolist(), "modes": {}}
    with (
        cu_loss.fit_poles(n_poles=16, broaden_poles=False) as p_cu,
        tempfile.TemporaryDirectory() as d,
    ):
        dp = pathlib.Path(d)
        th_nat, ph_nat = _run_edac(dp, "", "nat")
        out["native"] = {"I_theta": th_nat.tolist(), "I_phi": ph_nat.tolist()}

        for name, kw in [
            ("hl", dict(xc="hl", poles=None, mpse_config=None)),
            ("mpse", dict(xc="mpse", poles=p_cu, mpse_config=taris.MpseConfig(dispersion="lundqvist"))),
            ("penn", dict(xc="penn", poles=p_cu, mpse_config=taris.MpseConfig(dispersion="penn_fpa"))),
        ]:
            res_t = taris.Calculator(
                spectroscopy="PED", relativity="sr", lmax_mode="imposed", imposed_lmax=12, cache=False, **kw
            ).calculate(cl_t, kinetic_energy=e_grid, level="2p")
            ex = res_t.export_edac(dp / f"tar_{name}", comp="tmatrix")
            ph_rel = str(ex["proto_1"].relative_to(dp))
            rm_rel = str(ex["rmat"].relative_to(dp))
            th_i, ph_i = _run_edac(dp, f"scatterer 0 {ph_rel}\nrmat {rm_rel}", name)
            out["modes"][name] = {
                "I_theta": th_i.tolist(),
                "I_phi": ph_i.tolist(),
                "rf_theta_vs_nat": v011.compute_rfactors(th_1d, v011.normalize_chi(th_nat), v011.normalize_chi(th_i), v0i=4.0),
                "rf_phi_vs_nat": v011.compute_rfactors(ph_1d, v011.normalize_chi(ph_nat), v011.normalize_chi(ph_i), v0i=6.0),
                "v0_re_ev": float(np.real(res_t.tmatrix.v0_ry[2]) * RY_TO_EV),
                "v0_im_ev": float(np.imag(res_t.tmatrix.v0_ry[2]) * RY_TO_EV),
            }
    return out


def run_exp4c_msspec_mgo_o1s() -> dict[str, Any]:
    cl_ase = v011.make_slab_hemisphere(bulk("MgO", "rocksalt", a=4.212, cubic=True), "O", radius=5.8, z_max=4.3)
    cl_t = taris.Cluster.from_ase(cl_ase, absorber_index=0, core_hole_label="1s")
    th_1d = np.linspace(0.0, 76.0, 39)
    out: dict[str, Any] = {"natoms": int(len(cl_ase)), "theta_deg": th_1d.tolist(), "energies": {}}

    with (
        taris.get_optical_poles("MgO", n_poles=16, broaden_poles=False) as p_mgo,
        tempfile.TemporaryDirectory() as d,
    ):
        root = pathlib.Path(d)
        for e_kin in (50.0, 150.0):
            tag_e = f"{int(e_kin)}eV"
            c_nat = v011._make_msspec_calc(root / f"nat_{tag_e}", lmax=12, order=3, rel_mode="scalar_relativistic")
            c_nat.set_atoms(cl_ase)
            v_th = c_nat.get_theta_scan(level="1s", kinetic_energy=e_kin, phi=0.0, theta=th_1d)[-1]
            d_nat = np.asarray(v_th.cross_section, dtype=np.float64)
            nat_out = pathlib.Path(c_nat.tmp_folder) / "output"
            tl_nat = taris.io.msspec.read_tmatrix_tl(nat_out / "tmatrix.tl")
            k_nat = complex(tl_nat["tl"][0][0][0][0], tl_nat["tl"][0][0][0][1])
            _, clu_proto_1b, _ = taris.io.msspec.read_cluster_clu(nat_out / "cluster.clu")
            n_ms_proto = int(np.max(clu_proto_1b))
            rep_atoms = [int(np.where(clu_proto_1b == (pid + 1))[0][0]) for pid in range(n_ms_proto)]

            e_rec: dict[str, Any] = {
                "native_I": d_nat.tolist(),
                "native_k_ang": [float(k_nat.real), float(k_nat.imag)],
                "modes": {},
            }
            for name, kw in [
                ("hl", dict(xc="hl", poles=None, mpse_config=None)),
                ("mpse", dict(xc="mpse", poles=p_mgo, mpse_config=taris.MpseConfig(dispersion="lundqvist"))),
                ("penn", dict(xc="penn", poles=p_mgo, mpse_config=taris.MpseConfig(dispersion="penn_fpa"))),
            ]:
                res_t = taris.Calculator(
                    spectroscopy="PED", relativity="sr", lmax_mode="imposed", imposed_lmax=12, cache=False, **kw
                ).calculate(cl_t, kinetic_energy=e_kin, level="1s")
                c_inj = v011._make_msspec_calc(root / f"{name}_{tag_e}", lmax=12, order=3, rel_mode="scalar_relativistic")
                c_inj.set_atoms(cl_ase)

                def _inject(ci=c_inj, rt=res_t, ra=rep_atoms, no=nat_out):
                    out_dir = pathlib.Path(ci.tmp_folder) / "output"
                    rt.export_msspec(out_dir, proto_rep_atoms=ra, write_cluster=False)
                    shutil.copy(no / "cluster.clu", out_dir / "cluster.clu")
                    cwd_orig = os.getcwd()
                    try:
                        os.chdir(out_dir)
                        ci.phagenio.load_tl_file("tmatrix.tl")
                        ci.phagenio.load_cluster_file("cluster.clu")
                    finally:
                        os.chdir(cwd_orig)
                    return None

                c_inj.run_phagen = _inject
                d_i = np.asarray(
                    c_inj.get_theta_scan(level="1s", kinetic_energy=e_kin, phi=0.0, theta=th_1d)[-1].cross_section,
                    dtype=np.float64,
                )
                k_tar = np.conj(res_t.tmatrix.k_tilde_angstrom[0])
                e_rec["modes"][name] = {
                    "I_theta": d_i.tolist(),
                    "k_ang": [float(k_tar.real), float(k_tar.imag)],
                    "rf_vs_nat": v011.compute_rfactors(th_1d, v011.normalize_chi(d_nat), v011.normalize_chi(d_i), v0i=4.0),
                    "v0_re_ev": float(np.real(res_t.tmatrix.v0_ry[0]) * RY_TO_EV),
                    "v0_im_ev": float(np.imag(res_t.tmatrix.v0_ry[0]) * RY_TO_EV),
                }
                if name == "hl":
                    # Diagnostic energy-zero alignment: match PHAGEN k_nat (which double-counts vx_static in phagen_fast.cpp:6218)
                    c_al = v011._make_msspec_calc(root / f"hl_aligned_{tag_e}", lmax=12, order=3, rel_mode="scalar_relativistic")
                    c_al.set_atoms(cl_ase)
                    def _inject_al(ci=c_al, rt=res_t, ra=rep_atoms, no=nat_out, kn=k_nat):
                        out_dir = pathlib.Path(ci.tmp_folder) / "output"
                        rt.export_msspec(out_dir, proto_rep_atoms=ra, write_cluster=False)
                        shutil.copy(no / "cluster.clu", out_dir / "cluster.clu")
                        for fn in ("tmatrix.tl", "fort.35"):
                            lines = (out_dir / fn).read_text().splitlines()
                            new_l = []
                            for ln in lines:
                                toks = ln.split()
                                if len(toks) == 4 and "." in toks[0] and "E" in toks[2]:
                                    new_l.append(f"{kn.real:12.4f}{kn.imag:10.4f}  {toks[2]:>16s}  {toks[3]:>16s}")
                                else:
                                    new_l.append(ln)
                            (out_dir / fn).write_text("\n".join(new_l) + "\n")
                        cwd_orig = os.getcwd()
                        try:
                            os.chdir(out_dir)
                            ci.phagenio.load_tl_file("tmatrix.tl")
                            ci.phagenio.load_cluster_file("cluster.clu")
                        finally:
                            os.chdir(cwd_orig)
                        return None
                    c_al.run_phagen = _inject_al
                    d_al = np.asarray(
                        c_al.get_theta_scan(level="1s", kinetic_energy=e_kin, phi=0.0, theta=th_1d)[-1].cross_section,
                        dtype=np.float64,
                    )
                    e_rec["hl_aligned_k"] = {
                        "I_theta": d_al.tolist(),
                        "rf_vs_nat": v011.compute_rfactors(th_1d, v011.normalize_chi(d_nat), v011.normalize_chi(d_al), v0i=4.0),
                    }
            # Direct MPSE vs HL comparison inside MsSpec
            chi_hl = v011.normalize_chi(np.asarray(e_rec["modes"]["hl"]["I_theta"]))
            chi_mp = v011.normalize_chi(np.asarray(e_rec["modes"]["mpse"]["I_theta"]))
            e_rec["rf_mpse_vs_hl"] = v011.compute_rfactors(th_1d, chi_hl, chi_mp, v0i=4.0)
            out["energies"][tag_e] = e_rec
    return out


def _make_diamond_cluster(sym: str, a: float, radius: float, hole: str = "1s") -> taris.Cluster:
    basis = np.array([
        [0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0],
        [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
    ], dtype=np.float64)
    pts = []
    for ix in (-2, -1, 0, 1, 2):
        for iy in (-2, -1, 0, 1, 2):
            for iz in (-2, -1, 0, 1, 2):
                for b in basis:
                    r = (np.array([ix, iy, iz], dtype=np.float64) + b) * a
                    if np.linalg.norm(r) <= radius + 1e-9:
                        pts.append(r)
    pts.sort(key=lambda p: float(np.dot(p, p)))
    pos = np.asarray(pts, dtype=np.float64)
    return taris.Cluster(
        symbols=[sym] * len(pos),
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=[hole] + [None] * (len(pos) - 1),
    )


def run_exp4d_diamond_si_xanes() -> dict[str, Any]:
    solver = v014.ExactKKRSolver(lmax=3)
    out: dict[str, Any] = {}

    # 1) Diamond C K-edge (eelsdb21541.msa) — exact v0.1.4 cluster/grid
    ec_raw, yc_raw = v014.parse_msa(EXP_DIR / "diamond_C_K_eelsdb21541.msa")
    ec, mc, e0_c = v014.normalize_spectrum(ec_raw, yc_raw, pre_win=(266.0, 281.0), post_win=(340.0, 366.0), eels_powerlaw=True)
    cl_c = _make_diamond_cluster("C", a=3.567, radius=3.95, hole="1s")
    e_kin_c = np.linspace(2.5, 62.0, 42)

    # 2) Si K-edge (eelsdb22050.msa) — exact v0.1.4 cluster/grid
    esi_raw, ysi_raw = v014.parse_msa(EXP_DIR / "si_Si_K_eelsdb22050.msa")
    esi_m = ysi_raw > 0
    esi, msi, e0_si = v014.normalize_spectrum(
        esi_raw[esi_m], ysi_raw[esi_m], pre_win=(1760.0, 1815.0), post_win=(1925.0, 2000.0), flat_pre=True
    )
    cl_si = _make_diamond_cluster("Si", a=5.431, radius=5.6, hole="1s")
    e_kin_si = np.linspace(2.5, 70.0, 42)

    cases = [
        ("diamond_C_K", cl_c, e_kin_c, ec, mc, e0_c, (284.0, 340.0), 0.8, 0.8, 5.47, "Diamond"),
        ("si_Si_K", cl_si, e_kin_si, esi, msi, e0_si, (1838.0, 1906.0), 0.9, 0.9, 1.12, "Si"),
    ]
    for label, cl_base, e_kin, e_exp, mu_exp, e0_exp, win, g_fwhm, s_g, gap_ev, preset_mat in cases:
        # Mode A Bayesian Empty-Sphere Optimization to fix open-lattice spherical MT error before comparing XC!
        bo_es = taris.optimize_empty_spheres(
            cl_base, level="1s", max_empty_spheres=12, n_init=6, n_iter=10, xc="hl"
        )
        cl = bo_es.best_cluster
        n_es = int(bo_es.best_metrics["n_es"])
        print(f"    {label}: N_real={cl_base.n_atoms}, N_ES={n_es}, E_MT {bo_es.baseline_metrics['interstitial_std_ev']:.2f}->{bo_es.best_metrics['interstitial_std_ev']:.2f} eV")
        rec: dict[str, Any] = {
            "natoms": int(cl_base.n_atoms),
            "n_es": n_es,
            "e_mt_before_ev": float(bo_es.baseline_metrics["interstitial_std_ev"]),
            "e_mt_after_ev": float(bo_es.best_metrics["interstitial_std_ev"]),
            "e_kin": e_kin.tolist(),
            "e_exp_rel": (e_exp - e0_exp).tolist(),
            "mu_exp": mu_exp.tolist(),
            "modes": {},
        }
        p_ctx = taris.get_optical_poles(preset_mat, n_poles=16, broaden_poles=False)
        try:
            for name, kw in [
                ("hl", dict(xc="hl", poles=None, mpse_config=None)),
                ("mpse", dict(xc="mpse", poles=p_ctx, mpse_config=taris.MpseConfig(dispersion="lundqvist"))),
                ("penn", dict(xc="penn", poles=p_ctx, mpse_config=taris.MpseConfig(dispersion="penn_fpa"))),
            ]:
                res_t = taris.Calculator(
                    spectroscopy="XAS", relativity="sr", lmax_mode="imposed", imposed_lmax=3, cache=False, **kw
                ).calculate(cl, kinetic_energy=e_kin, level="1s")
                ldos = solver.solve_fms_ldos(cl.positions_angstrom, res_t)
                spec = v014.lorentz_gauss_broaden(e_kin, ldos[:, 1], gamma_fwhm=g_fwhm, sigma_gauss=s_g)
                # Normalize post-edge mean to 1 for fair comparison
                tail = np.mean(spec[e_kin >= 0.65 * e_kin[-1]])
                spec_n = spec / max(float(tail), 1e-12)
                sc = v014.align_and_score_xanes(
                    e_exp, mu_exp, e_kin, spec_n,
                    e0_guess=e0_exp,
                    e_fit_rel=(0.0, float(win[1] - e0_exp)),
                )
                rf = sc["rfactors"]
                rec["modes"][name] = {
                    "spec": spec_n.tolist(),
                    "e_grid_rel": (np.asarray(sc["e_grid_ev"]) - e0_exp).tolist(),
                    "sim_aligned": sc["sim_norm"],
                    "exp_aligned": sc["exp_norm"],
                    "R_P": float(rf["R_P"]),
                    "pearson_r": float(rf["pearson_r"]),
                    "shift_ev": float(sc["e_edge_ev"] - e0_exp),
                }
        finally:
            if p_ctx is not None:
                p_ctx.close()
        out[label] = rec
    return out


def plot_sprint4(res: dict[str, Any]) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 8.2,
        "axes.titlesize": 8.9,
        "axes.labelsize": 8.1,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 6.2,
        "axes.linewidth": 0.75,
        "lines.linewidth": 1.45,
        "axes.grid": True,
        "grid.alpha": 0.22,
        "grid.linewidth": 0.5,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E2E8F0",
    })
    BLUE, VERM, GREEN, PURPLE, BLACK = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#1A1A1A"

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.6))
    fig.subplots_adjust(wspace=0.25, hspace=0.33)

    # (a) Cu(111)-3p ARPEFS vs experiment (MSCD)
    ax = axes[0, 0]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    a = res["exp4a"]
    k = np.asarray(a["k_angs"])
    ax.plot(k, a["chi_exp"], color=BLACK, lw=1.7, label="Exp (excupk01.txt)")
    if "mscd_native" in a["modes"]:
        rp_n = a["modes"]["mscd_native"]["score"]["shifted"]["R_P"]
        ax.plot(k, a["modes"]["mscd_native"]["chi"], color="#666666", ls="-", lw=1.25, alpha=0.85,
                label=f"MSCD Native ($R_P={rp_n:.3f}$)")
    for key, col, ls, lbl in [
        ("hl", VERM, "--", "HL"),
        ("hl_tpp2m", PURPLE, ":", "HL+TPP2M"),
        ("mpse", BLUE, "-", "MPSE"),
        ("penn", GREEN, "-.", "Penn FPA"),
    ]:
        rp = a["modes"][key]["score"]["shifted"]["R_P"]
        ax.plot(k, a["modes"][key]["chi"], color=col, ls=ls, lw=1.35, label=f"{lbl} ($R_P={rp:.3f}$)")
    ax.set_xlabel(r"Photoelectron wavevector $k$ ($\mathrm{\AA}^{-1}$)")
    ax.set_ylabel(r"ARPEFS anisotropy $\chi(k)$")
    ax.set_title("(a) Cu(111) $3p$ ARPEFS in MSCD vs. Experiment")
    ax.legend(loc="upper right", fontsize=5.7)

    # (b) EDAC Cu(001) 50-atom polar scan
    ax = axes[0, 1]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    b = res["exp4b"]
    th = np.asarray(b["theta_deg"])
    ax.plot(th, v011.normalize_chi(np.asarray(b["native"]["I_theta"])), color=BLACK, lw=1.6, label="EDAC Native (ref sim)")
    for key, col, ls, lbl in [("hl", VERM, "--", "HL"), ("mpse", BLUE, "-", "MPSE"), ("penn", GREEN, "-.", "Penn")]:
        rp = b["modes"][key]["rf_theta_vs_nat"]["R_P"]
        ax.plot(th, v011.normalize_chi(np.asarray(b["modes"][key]["I_theta"])), color=col, ls=ls, lw=1.35,
                label=f"{lbl} ($R_P={rp:.3f}$)")
    ax.set_xlabel(r"Polar angle $\theta$ (deg)")
    ax.set_ylabel(r"Normalized anisotropy $\chi(\theta)$")
    ax.set_title("(b) EDAC 50-atom Cu(001) $2p$ Polar Scan (297 eV)")
    ax.legend(loc="lower left", fontsize=6.0)

    # (c) MsSpec MgO(001) O 1s @ 150 eV (Norman MT + PHAGEN energy-zero aligned check)
    ax = axes[1, 0]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    c = res["exp4c"]["energies"]["150eV"]
    th_m = np.asarray(res["exp4c"]["theta_deg"])
    ax.plot(th_m, v011.normalize_chi(np.asarray(c["native_I"])), color=BLACK, lw=1.6, label="MsSpec Native (ref sim)")
    if "hl_aligned_k" in c:
        rp_al = c["hl_aligned_k"]["rf_vs_nat"]["R_P"]
        ax.plot(th_m, v011.normalize_chi(np.asarray(c["hl_aligned_k"]["I_theta"])), color="#666666", ls=":", lw=1.45,
                label=f"Taris HL (E$_0$-aligned, $R_P={rp_al:.3f}$)")
    for key, col, ls, lbl in [("hl", VERM, "--", "Taris HL"), ("mpse", BLUE, "-", "MPSE ($E_g=7.8$ eV)"), ("penn", GREEN, "-.", "Penn ($E_g=7.8$ eV)")]:
        rp = c["modes"][key]["rf_vs_nat"]["R_P"]
        ax.plot(th_m, v011.normalize_chi(np.asarray(c["modes"][key]["I_theta"])), color=col, ls=ls, lw=1.35,
                label=f"{lbl} ($R_P={rp:.3f}$)")
    ax.set_xlabel(r"Polar angle $\theta$ (deg)")
    ax.set_ylabel(r"Normalized anisotropy $\chi(\theta)$")
    ax.set_title("(c) MsSpec MgO(001) O $1s$ @ 150 eV ($E_g=7.8$ eV)")
    ax.legend(loc="lower left", fontsize=5.6)

    # (d) Si K-edge XANES/EELS vs real EELSDB experiment (with BO empty spheres!)
    ax = axes[1, 1]
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    d = res["exp4d"]["si_Si_K"]
    e_g = np.asarray(d["modes"]["mpse"]["e_grid_rel"])
    ax.plot(e_g, np.asarray(d["modes"]["mpse"]["exp_aligned"]), color=BLACK, lw=1.7, label="Exp (EELSDB Si K)")
    for key, col, ls, lbl in [("hl", VERM, "--", "HL"), ("mpse", BLUE, "-", "MPSE"), ("penn", GREEN, "-.", "Penn FPA")]:
        rp = d["modes"][key]["R_P"]
        sh = d["modes"][key]["shift_ev"]
        ax.plot(
            np.asarray(d["modes"][key]["e_grid_rel"]),
            np.asarray(d["modes"][key]["sim_aligned"]),
            color=col, ls=ls, lw=1.35,
            label=f"{lbl} ($R_P={rp:.3f}$, $\\Delta={sh:+.1f}$ eV)",
        )
    ax.set_xlim(0, 68)
    ax.set_xlabel(r"Energy above threshold (eV)")
    ax.set_ylabel("Normalized intensity (arb.)")
    ax.set_title(f"(d) Si K-edge XANES/EELS (+{d.get('n_es', 0)} BO ES)")
    ax.legend(loc="lower right", fontsize=5.9)

    fig.suptitle("Taris v0.2.0 Sprint 4: End-to-End MSCD, EDAC, MsSpec, and XANES vs. Experiment",
                 fontsize=10.1, fontweight="bold", y=0.985)
    fig.savefig(FIG_DIR / "fig_sprint4_spectroscopy_vs_exp.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(FIG_DIR / "fig_sprint4_spectroscopy_vs_exp.png", dpi=220, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig_sprint4_spectroscopy_vs_exp.png'}")


def main() -> None:
    print("Running Exp 4A: Cu(111)-3p ARPEFS (MSCD) vs. excupk01.txt...")
    exp4a = run_exp4a_cu111_arpefs()
    for k, v in exp4a["modes"].items():
        r0 = v["score"]["raw"]
        rs = v["score"]["shifted"]
        print(f"  {k:9s}: raw R_P={r0['R_P']:.4f} (r={r0['pearson_r']:.3f}) | shifted R_P={rs['R_P']:.4f} (dE={rs['shift_e_ev']:+.1f} eV, r={rs['pearson_r']:.3f})")

    print("Running Exp 4B: EDAC 50-atom Cu(001) PED...")
    exp4b = run_exp4b_edac_cu4()
    for k, v in exp4b["modes"].items():
        print(f"  {k:9s}: theta R_P={v['rf_theta_vs_nat']['R_P']:.4f} | phi R_P={v['rf_phi_vs_nat']['R_P']:.4f} | V0=({v['v0_re_ev']:.2f}, {v['v0_im_ev']:.2f}) eV")

    print("Running Exp 4C: MsSpec MgO(001) O 1s PED (50 & 150 eV)...")
    exp4c = run_exp4c_msspec_mgo_o1s()
    for et, er in exp4c["energies"].items():
        al_rp = er["hl_aligned_k"]["rf_vs_nat"]["R_P"] if "hl_aligned_k" in er else float("nan")
        print(f"  @{et}: nat_k={er['native_k_ang']} | hl_aligned_k vs_nat R_P={al_rp:.4f} | mpse_vs_hl R_P={er['rf_mpse_vs_hl']['R_P']:.4f}")
        for k, v in er["modes"].items():
            print(f"    {k:6s}: vs_nat R_P={v['rf_vs_nat']['R_P']:.4f} | k={v['k_ang']} | V0=({v['v0_re_ev']:.2f}, {v['v0_im_ev']:.2f}) eV")

    print("Running Exp 4D: Diamond C K & Si K XANES/EELS vs. EELSDB...")
    exp4d = run_exp4d_diamond_si_xanes()
    for lab, lr in exp4d.items():
        print(f"  {lab}:")
        for k, v in lr["modes"].items():
            print(f"    {k:6s}: R_P={v['R_P']:.4f}, r={v['pearson_r']:.3f}, shift={v['shift_ev']:+.2f} eV")

    payload = {"exp4a": exp4a, "exp4b": exp4b, "exp4c": exp4c, "exp4d": exp4d}
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    plot_sprint4(payload)


if __name__ == "__main__":
    main()
