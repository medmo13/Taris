#!/usr/bin/env python3
"""Full multi-material (Si, GaAs, Cu, c(2x2)S/Ni) empty-sphere + BO benchmark across Taris, MsSpec, EDAC, and MSCD."""

from __future__ import annotations

import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any

import numpy as np
from ase import Atoms
from ase.build import bulk

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "python"))

MSSPEC_CODE_SRC = WORKSPACE_ROOT / "release" / "msspec_fast_phagen" / "code" / "src"
sys.path.insert(0, str(MSSPEC_CODE_SRC))

from msspec.calculator import MSSPEC  # noqa: E402
import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV  # noqa: E402

EDAC_BIN = WORKSPACE_ROOT / "review" / "work" / "edac" / "edac_fast"
MSCD_ROOT = WORKSPACE_ROOT / "review" / "work" / "thirdparty" / "mscd"
MSCD_BIN = MSCD_ROOT / "build" / "mscd"
OUT_JSON = REPO_ROOT / "benchmarks" / "v014_empty_spheres_results.json"


def compute_rfactors(x: np.ndarray, ref: np.ndarray, test: np.ndarray, *, v0i: float = 4.0) -> dict[str, float]:
    """Standard 1D Pendry R_P, R_1, R_2, Pearson r, and RMS |delta chi|."""
    a = np.asarray(ref, dtype=np.float64)
    b = np.asarray(test, dtype=np.float64)
    # Match baseline curvature R_P cleanly for both intensity I>=0 and chi(k) curves
    if np.all(a > 0) and np.all(b > 0):
        c = float(np.sum(a * b) / np.maximum(np.sum(b * b), 1e-30))
        bs = b * c
        dya = np.gradient(a, x) / np.maximum(a, 1e-30)
        dyb = np.gradient(bs, x) / np.maximum(bs, 1e-30)
    else:
        bs = b
        dya = np.gradient(a, x)
        dyb = np.gradient(bs, x)
    ya = dya / (1.0 + (dya * v0i) ** 2)
    yb = dyb / (1.0 + (dyb * v0i) ** 2)
    num = float(np.sum((ya - yb) ** 2))
    den = float(np.sum(ya * ya + yb * yb))
    r1 = float(np.sum(np.abs(a - bs)) / np.maximum(np.sum(np.abs(a)), 1e-30))
    r2 = float(np.sum((a - bs) ** 2) / np.maximum(np.sum(a * a), 1e-30))
    corr = float(np.corrcoef(a, bs)[0, 1]) if np.std(a) > 0 and np.std(bs) > 0 else 0.0
    return {
        "R_P": num / max(den, 1e-30),
        "R_1": r1,
        "R_2": r2,
        "pearson_r": corr,
    }


def compute_rfactors_2d(theta: np.ndarray, a: np.ndarray, b: np.ndarray, *, v0i: float = 4.0) -> dict[str, float]:
    c = float(np.sum(a * b) / np.maximum(np.sum(b * b), 1e-30))
    bs = b * c
    num, den = 0.0, 0.0
    for j in range(a.shape[1]):
        dya = np.gradient(a[:, j], theta) / np.maximum(a[:, j], 1e-30)
        dyb = np.gradient(bs[:, j], theta) / np.maximum(bs[:, j], 1e-30)
        ya = dya / (1.0 + (dya * v0i) ** 2)
        yb = dyb / (1.0 + (dyb * v0i) ** 2)
        num += float(np.sum((ya - yb) ** 2))
        den += float(np.sum(ya * ya + yb * yb))
    return {
        "R_P": num / max(den, 1e-30),
        "pearson_r": float(np.corrcoef(a.ravel(), bs.ravel())[0, 1]),
    }


def _extract_stereogram_grid(view, theta_grid: np.ndarray, phi_grid: np.ndarray) -> np.ndarray:
    th = np.round(np.asarray(view.theta, dtype=np.float64), 4)
    ph = np.asarray(view.phi, dtype=np.float64) % 360.0
    cs = np.asarray(view.cross_section, dtype=np.float64)
    grid = np.zeros((theta_grid.size, phi_grid.size), dtype=np.float64)
    for it, tv in enumerate(theta_grid):
        mask = np.abs(th - tv) < 0.35
        if not np.any(mask):
            continue
        p_ring, c_ring = ph[mask], cs[mask]
        order = np.argsort(p_ring)
        p_ring, c_ring = p_ring[order], c_ring[order]
        if p_ring.size == 1:
            grid[it, :] = c_ring[0]
        else:
            p_ext = np.concatenate([p_ring - 360.0, p_ring, p_ring + 360.0])
            c_ext = np.concatenate([c_ring, c_ring, c_ring])
            grid[it, :] = np.interp(phi_grid, p_ext, c_ext)
    return grid


def _run_msspec_taris_cluster(
    cluster: taris.Cluster,
    *,
    level: str,
    e_kin: float,
    lmax: int = 10,
    order: int = 3,
    theta_1d: np.ndarray,
    stereo_theta: np.ndarray | None = None,
    stereo_phi: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray | None, taris.TarisResult]:
    """Run MsSpec driven entirely by Taris (supports Z=0 empty spheres via placeholder ASE species)."""
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=lmax,
    ).calculate(cluster, kinetic_energy=e_kin, level=level)

    # MsSpec Atoms cannot accept Z=0 'X' internally cleanly, so use 'He' as dummy atom tag
    # while Taris exports exact Z=0 tmatrix.tl & cluster.clu directly into MsSpec's out_dir.
    syms_ms = ["He" if s == "X" else s for s in cluster.symbols]
    cl_ase = Atoms(symbols=syms_ms, positions=cluster.positions_angstrom, pbc=False)
    cl_ase.absorber = int(cluster.absorber_index)

    with tempfile.TemporaryDirectory() as d:
        calc = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(pathlib.Path(d) / "ms_run"), txt=None)
        calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
        calc.tmatrix_parameters.set_parameter("lmaxt", int(lmax))
        calc.tmatrix_parameters.set_parameter("exchange_correlation", "hedin_lundqvist_complex")
        calc.muffintin_parameters.set_parameter("relativistic_mode", "scalar_relativistic")
        calc.calculation_parameters.set_parameter("scattering_order", int(order))
        calc.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc.set_atoms(cl_ase)

        def _inject():
            out_dir = pathlib.Path(calc.tmp_folder) / "output"
            out_dir.mkdir(parents=True, exist_ok=True)
            res.export_msspec(out_dir, write_cluster=True)
            cwd_orig = os.getcwd()
            try:
                os.chdir(out_dir)
                calc.phagenio.nat = res.muffintin.n_prototypes
                calc.phagenio.load_tl_file("tmatrix.tl")
                calc.phagenio.load_cluster_file("cluster.clu")
            finally:
                os.chdir(cwd_orig)
            return None

        calc.run_phagen = _inject
        v_th = calc.get_theta_scan(level=level, kinetic_energy=e_kin, phi=0.0, theta=theta_1d)[-1]
        i_th = np.asarray(v_th.cross_section, dtype=np.float64)
        st_grid = None
        if stereo_theta is not None and stereo_phi is not None:
            v_st = calc.get_theta_phi_scan(level=level, kinetic_energy=e_kin, theta=stereo_theta, phi=stereo_phi)[-1]
            st_grid = _extract_stereogram_grid(v_st, stereo_theta, stereo_phi)
    return i_th, st_grid, res


def _run_edac_taris_cluster(
    cluster: taris.Cluster,
    *,
    level: str,
    e_kin: float,
    lmax: int = 10,
    order: int = 8,
    theta_1d: np.ndarray,
    phi_1d: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Run EDAC with Taris prototypes (integer IDs 1..N_proto so Z=0 empty spheres inject cleanly)."""
    e_grid = np.array([e_kin - 25.0, e_kin - 10.0, e_kin, e_kin + 15.0, e_kin + 35.0])
    e_grid = np.maximum(20.0, e_grid)
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=lmax,
    ).calculate(cluster, kinetic_energy=e_grid, level=level)

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ex = res.export_edac(dp / "tar", comp="tmatrix")
        mt = res.muffintin
        a2p = mt.atom_to_proto
        abs_idx = int(cluster.absorber_index)
        r_abs = cluster.positions_angstrom[abs_idx]
        imfp_mid = float(res.tmatrix.imfp_angstrom[2])
        v0_ev = max(0.0, -float(np.real(res.tmatrix.v0_ry[2]) * RY_TO_EV))

        lines = [
            "verbose off",
            "cluster surface off",
            "cluster reference-point l(A) 0 0 0",
            "cluster Rmax l(A) 30",
        ]
        for i in range(cluster.n_atoms):
            rel = cluster.positions_angstrom[i] - r_abs
            lines.append(f"add cluster atom {int(a2p[i]) + 1} l(A) {rel[0]:.6f} {rel[1]:.6f} {rel[2]:.6f}")
        lines.extend([
            f"cluster natoms {cluster.n_atoms}",
            "emitters 1 l(A)",
            "       0 0 0 0",
            f"initial state {level}",
            "polarization LPx",
            f"emission energy E(eV) {e_kin:.3f} {e_kin:.3f} 1",
            f"imfp inline 1 l(A) {imfp_mid:.5f}",
            f"V0 E(eV) {v0_ev:.5f}",
            "lmax {lmax}".format(lmax=lmax),
            "iteration Jacobi",
            f"orders 1 {order}",
        ])
        abs_p = int(mt.atom_to_proto[abs_idx])
        lines.append(f"scatterer 0 {str(ex[f'proto_{abs_p}'].relative_to(dp))}")
        for ip in range(mt.n_prototypes):
            ph_rel = str(ex[f"proto_{ip}"].relative_to(dp))
            lines.append(f"scatterer {ip + 1} {ph_rel}")
        lines.append(f"rmat {str(ex['rmat'].relative_to(dp))}")
        lines.extend([
            "temperature 0 1",
            "emission angle window 0",
        ])

        base = "\n".join(lines)

        def _parse_pd(path: pathlib.Path, n_th: int, n_ph: int) -> np.ndarray:
            vals = []
            for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
                toks = ln.strip().split()
                if len(toks) < 2:
                    continue
                try:
                    float(toks[0])
                    vals.append(float(toks[-1]))
                except ValueError:
                    continue
            return np.asarray(vals, dtype=np.float64).reshape((n_th, n_ph))

        s_th = base + f"\nemission angle theta {theta_1d[0]:.2f} {theta_1d[-1]:.2f} {theta_1d.size}\nemission angle phi 0 0 1\nscan pd th.out\nend\n"
        (dp / "th.ms").write_text(s_th, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "th.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_th = _parse_pd(dp / "th.out", theta_1d.size, 1)[:, 0]

        s_ph = base + f"\nemission angle theta 45 45 1\nemission angle phi {phi_1d[0]:.2f} {phi_1d[-1]:.2f} {phi_1d.size}\nscan pd ph.out\nend\n"
        (dp / "ph.ms").write_text(s_ph, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "ph.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_ph = _parse_pd(dp / "ph.out", 1, phi_1d.size)[0, :]

    return arr_th, arr_ph


def study_open_semiconductor(
    name: str, element: str, crystalstructure: str, a_ang: float, abs_sym: str, level: str, e_kin: float
) -> dict[str, Any]:
    """Full MsSpec + EDAC + Taris Mode A BO comparison on oriented (001) flat-top hemispheres."""
    b = bulk(element, crystalstructure, a=a_ang, cubic=True)
    slab = taris.surface.make_surface_slab(b, facet=(0, 0, 1), layers=6, vacuum=12.0)
    cl_base = taris.surface.carve_surface_cluster(
        slab,
        radius=5.8 if element == "Si" else 6.0,
        shape="hemisphere",
        absorber="subsurface",
        absorber_symbol=abs_sym,
        core_hole=level,
        as_cluster=True,
    )

    t0 = time.perf_counter()
    bo_res = taris.optimize_empty_spheres(
        cl_base,
        level=level,
        max_empty_spheres=18,
        n_init=8,
        n_iter=12,
        xc="hl",
    )
    bo_time_s = time.perf_counter() - t0
    cl_es = bo_res.best_cluster

    theta_1d = np.linspace(0.0, 70.0, 36)
    phi_1d = np.linspace(0.0, 90.0, 31)
    st_th = np.linspace(0.0, 70.0, 15)
    st_ph = np.linspace(0.0, 345.0, 24)

    ms_th_no, ms_st_no, res_no = _run_msspec_taris_cluster(
        cl_base, level=level, e_kin=e_kin, theta_1d=theta_1d, stereo_theta=st_th, stereo_phi=st_ph
    )
    ms_th_es, ms_st_es, res_es = _run_msspec_taris_cluster(
        cl_es, level=level, e_kin=e_kin, theta_1d=theta_1d, stereo_theta=st_th, stereo_phi=st_ph
    )

    ed_th_no, ed_ph_no = _run_edac_taris_cluster(cl_base, level=level, e_kin=e_kin, theta_1d=theta_1d, phi_1d=phi_1d)
    ed_th_es, ed_ph_es = _run_edac_taris_cluster(cl_es, level=level, e_kin=e_kin, theta_1d=theta_1d, phi_1d=phi_1d)

    # Check empty-sphere forward scattering strength |t_l^ES| at absorber energy
    es_max_t = 0.0
    for ip, pr in enumerate(res_es.muffintin.prototypes):
        if pr.z == 0:
            es_max_t = max(es_max_t, float(np.max(np.abs(res_es.tmatrix.get_t(0, ip)))))

    return {
        "name": name,
        "energy_ev": e_kin,
        "level": level,
        "n_real": int(cl_base.n_atoms),
        "n_es": int(bo_res.best_metrics["n_es"]),
        "bo_time_s": bo_time_s,
        "best_params": bo_res.best_params,
        "baseline_metrics": bo_res.baseline_metrics,
        "best_metrics": bo_res.best_metrics,
        "es_max_abs_t": es_max_t,
        "bo_history_best_so_far": [float(np.minimum.accumulate([h["loss"] for h in bo_res.history])[i]) for i in range(len(bo_res.history))],
        "theta_deg": theta_1d.tolist(),
        "phi_deg": phi_1d.tolist(),
        "msspec_I_theta_no_es": ms_th_no.tolist(),
        "msspec_I_theta_with_es": ms_th_es.tolist(),
        "msspec_shift_theta": compute_rfactors(theta_1d, ms_th_no, ms_th_es, v0i=4.0),
        "msspec_shift_stereo": compute_rfactors_2d(st_th, ms_st_no, ms_st_es, v0i=4.0),
        "edac_I_theta_no_es": ed_th_no.tolist(),
        "edac_I_theta_with_es": ed_th_es.tolist(),
        "edac_shift_theta": compute_rfactors(theta_1d, ed_th_no, ed_th_es, v0i=4.0),
        "edac_I_phi_no_es": ed_ph_no.tolist(),
        "edac_I_phi_with_es": ed_ph_es.tolist(),
        "edac_shift_phi": compute_rfactors(phi_1d, ed_ph_no, ed_ph_es, v0i=6.0),
    }


def _parse_mscd_pe_curve1(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    beg = int(lines[0].split()[1]) - 1
    rows = []
    started = False
    for ln in lines[beg:]:
        if "---" in ln:
            if started:
                break
            started = True
            continue
        if not started:
            continue
        toks = ln.split()
        if len(toks) >= 4:
            try:
                vals = [float(toks[0]), float(toks[1]), float(toks[3]), float(toks[-1])]
                rows.append(vals)
            except ValueError:
                continue
    arr = np.asarray(rows, dtype=np.float64)
    return arr[:, 0], arr[:, 2], arr[:, 3]  # k, chi_cal, chi_exp


def _parse_mscd_cupk(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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
    return arr[:, 0], arr[:, 3], arr[:, 4]


def study_cu_arpefs_and_control() -> dict[str, Any]:
    """Close-packed Cu(111)-3p: Mode A control (expect 0 ES) + Mode B experimental callback BO vs excupk01.txt."""
    cl = taris.make_fcc_cluster("Cu", 3.62, 3.65, core_hole_label="3p")
    mode_a = taris.optimize_empty_spheres(cl, level="3p", max_empty_spheres=18, n_init=8, n_iter=12)

    k_grid_a = np.linspace(2.5, 13.0, 26)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV

    def _run_mscd_cu(res_t: taris.TarisResult, v0_inner: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        with tempfile.TemporaryDirectory() as d:
            dp = pathlib.Path(d)
            (dp / "input").mkdir()
            (dp / "caldata").mkdir()
            in_txt = (MSCD_ROOT / "input" / "incupk01.txt").read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n")
            if v0_inner is not None:
                in_txt = in_txt.replace("7.5\t350.0\t80.0\t0.01", f"{v0_inner:.3f}\t350.0\t80.0\t0.01")
            (dp / "input" / "incupk01.txt").write_text(in_txt, encoding="utf-8")
            for src_rel in ("phase/pscu.txt", "radma/rmcu3p.txt", "expdata/excupk01.txt"):
                (dp / pathlib.Path(src_rel).name).write_text(
                    (MSCD_ROOT / src_rel).read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"),
                    encoding="utf-8",
                )
            if res_t is not None:
                ex_mc = res_t.export_mscd(dp / "tar")
                abs_p = int(res_t.muffintin.atom_to_proto[res_t.cluster.absorber_index])
                # Use scatterer prototype (non-absorber) if present
                sc_p = next((ip for ip in range(res_t.muffintin.n_prototypes) if ip != abs_p and res_t.muffintin.prototypes[ip].z > 0), abs_p)
                shutil.copy(ex_mc[f"ps_{sc_p}"], dp / "pscu.txt")
                shutil.copy(ex_mc["radma"], dp / "rmcu3p.txt")
            subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return _parse_mscd_cupk(dp / "pecupk01.txt")

    k_nat, chi_nat, chi_exp = _run_mscd_cu(None)
    res_def = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15).calculate(cl, e_grid_ev, level="3p")
    _, chi_def, _ = _run_mscd_cu(res_def)

    def _exp_callback(aug_cl: taris.Cluster, params: dict[str, float], res_t: taris.TarisResult) -> float:
        # res_t already incorporates params['v0_shift_ev'] once inside optimize_empty_spheres;
        # note MSCD exports only real Cu scatterer phase shifts (0 Z=0 ES scatterers in incupk01.txt).
        k_c, chi_c, chi_e = _run_mscd_cu(res_t, v0_inner=None)
        rf = compute_rfactors(k_c, chi_e, chi_c, v0i=0.20)
        return float(rf["R_P"])

    mode_b = taris.optimize_empty_spheres(
        cl,
        level="3p",
        energies_ev=e_grid_ev,
        bounds={"r_min": (0.8, 1.3), "es_overlap": (0.0, 0.05), "at_overlap": (0.0, 0.14), "v0_shift_ev": (-4.0, 4.0)},
        max_empty_spheres=0,
        n_init=5,
        n_iter=8,
        callback=_exp_callback,
    )
    res_bo = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15,
        radius_overlapping=float(mode_b.best_params.get("at_overlap", 0.0)),
        v0_shift_ev=float(mode_b.best_params.get("v0_shift_ev", 0.0)),
    ).calculate(mode_b.best_cluster, e_grid_ev, level="3p")
    _, chi_bo, _ = _run_mscd_cu(res_bo, v0_inner=None)

    return {
        "mode_a_n_es": int(mode_a.best_metrics["n_es"]),
        "mode_b_n_es_in_mscd": 0,
        "mode_a_base_emt_ev": float(mode_a.baseline_metrics["interstitial_std_ev"]),
        "mode_a_best_emt_ev": float(mode_a.best_metrics["interstitial_std_ev"]),
        "mode_a_base_loss": mode_a.baseline_loss,
        "mode_a_best_loss": mode_a.best_loss,
        "mode_b_best_params": mode_b.best_params,
        "k_angs": k_nat.tolist(),
        "chi_exp": chi_exp.tolist(),
        "chi_mscd_native": chi_nat.tolist(),
        "chi_taris_default": chi_def.tolist(),
        "chi_taris_callback_bo": chi_bo.tolist(),
        "rf_nat_vs_exp": compute_rfactors(k_nat, chi_exp, chi_nat, v0i=0.20),
        "rf_def_vs_exp": compute_rfactors(k_nat, chi_exp, chi_def, v0i=0.20),
        "rf_bo_vs_exp": compute_rfactors(k_nat, chi_exp, chi_bo, v0i=0.20),
    }


def study_s_ni001_experiment_and_surface_es() -> dict[str, Any]:
    """Open c(2x2)S/Ni(001)-1s: MSCD experimental ARPEFS (exsnisk1.txt) + MsSpec surface vacuum empty spheres."""
    # Exact cluster matching insnisk1.txt: FCC Ni(001), a=3.52 A, c(2x2)-S hollow at z=1.242 A above top Ni
    a = 3.52
    slab = taris.surface.make_surface_slab("Ni", facet=(1, 0, 0), layers=5, a=a, vacuum=12.0, repeat=(2, 2, 1))
    # Expand top Ni spacing to 0.530562 * a (vs 0.5 * a)
    slab = taris.surface.relax_layer(slab, layer=1, dz_angstrom=(0.530562 - 0.5) * a)
    # Place c(2x2) S at 4-fold hollow: in (2x2) unit cell with 2 atoms/plane rotated, use explicit clean c(2x2) S placement
    s_height = 0.3527896 * a
    ads_slab = taris.surface.place_adsorbate(slab, "S", site="hollow", height_angstrom=s_height, absorber_on_adsorbate=True)
    cl_sni = taris.surface.carve_surface_cluster(
        ads_slab, radius=5.4, shape="hemisphere", absorber="adsorbate", absorber_symbol="S", core_hole="1s", as_cluster=True
    )

    k_grid_a = np.linspace(3.6, 12.6, 26)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV

    def _run_mscd_sni(res_t: taris.TarisResult | None, v0_inner: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        with tempfile.TemporaryDirectory() as d:
            dp = pathlib.Path(d)
            (dp / "input").mkdir()
            (dp / "caldata").mkdir()
            in_txt = (MSCD_ROOT / "input" / "insnisk1.txt").read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n")
            if v0_inner is not None:
                in_txt = in_txt.replace("4.7\t450.0\t300.0\t0.01", f"{v0_inner:.3f}\t450.0\t300.0\t0.01")
            (dp / "input" / "insnisk1.txt").write_text(in_txt, encoding="utf-8")
            for src_rel in ("phase/psni.txt", "phase/pss.txt", "expdata/exsnisk1.txt"):
                (dp / pathlib.Path(src_rel).name).write_text(
                    (MSCD_ROOT / src_rel).read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"),
                    encoding="utf-8",
                )
            if res_t is not None:
                ex_mc = res_t.export_mscd(dp / "tar")
                mt = res_t.muffintin
                abs_p = int(mt.atom_to_proto[res_t.cluster.absorber_index])
                ni_p = next((ip for ip, p in enumerate(mt.prototypes) if p.z == 28), abs_p)
                shutil.copy(ex_mc[f"ps_{abs_p}"], dp / "pss.txt")
                shutil.copy(ex_mc[f"ps_{ni_p}"], dp / "psni.txt")
                shutil.copy(ex_mc["radma"], dp / "rms1s.txt")
            subprocess.run([str(MSCD_BIN), "input/insnisk1.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return _parse_mscd_pe_curve1(dp / "pesnisk1.txt")

    k_nat, chi_nat, chi_exp = _run_mscd_sni(None)
    res_def = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15).calculate(cl_sni, e_grid_ev, level="1s")
    _, chi_def, _ = _run_mscd_sni(res_def)

    def _exp_sni_callback(aug_cl: taris.Cluster, params: dict[str, float], res_t: taris.TarisResult) -> float:
        k_c, chi_c, chi_e = _run_mscd_sni(res_t, v0_inner=None)
        return float(compute_rfactors(k_c, chi_e, chi_c, v0i=0.20)["R_P"])

    mode_b = taris.optimize_empty_spheres(
        cl_sni,
        level="1s",
        energies_ev=e_grid_ev,
        bounds={"r_min": (0.85, 1.3), "es_overlap": (0.0, 0.05), "at_overlap": (0.0, 0.14), "v0_shift_ev": (-4.0, 4.0)},
        max_empty_spheres=0,
        n_init=5,
        n_iter=8,
        callback=_exp_sni_callback,
    )
    res_bo = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15,
        radius_overlapping=float(mode_b.best_params.get("at_overlap", 0.0)),
        v0_shift_ev=float(mode_b.best_params.get("v0_shift_ev", 0.0)),
    ).calculate(mode_b.best_cluster, e_grid_ev, level="1s")
    _, chi_bo, _ = _run_mscd_sni(res_bo, v0_inner=None)

    # Surface vacuum Mode A BO + MsSpec check on S/Ni(001) at 100 eV
    surf_bo = taris.optimize_empty_spheres(
        cl_sni,
        level="1s",
        include_surface_vacuum=True,
        max_empty_spheres=12,
        n_init=8,
        n_iter=10,
    )
    theta_1d = np.linspace(0.0, 70.0, 36)
    ms_no, _, _ = _run_msspec_taris_cluster(cl_sni, level="1s", e_kin=100.0, theta_1d=theta_1d)
    ms_es, _, _ = _run_msspec_taris_cluster(surf_bo.best_cluster, level="1s", e_kin=100.0, theta_1d=theta_1d)

    return {
        "n_real": int(cl_sni.n_atoms),
        "surf_bo_n_es": int(surf_bo.best_metrics["n_es"]),
        "surf_bo_base_emt": float(surf_bo.baseline_metrics["interstitial_std_ev"]),
        "surf_bo_best_emt": float(surf_bo.best_metrics["interstitial_std_ev"]),
        "msspec_s1s_100ev_shift": compute_rfactors(theta_1d, ms_no, ms_es, v0i=4.0),
        "mscd_best_params": mode_b.best_params,
        "k_angs": k_nat.tolist(),
        "chi_exp": chi_exp.tolist(),
        "chi_mscd_native": chi_nat.tolist(),
        "chi_taris_default": chi_def.tolist(),
        "chi_taris_callback_bo": chi_bo.tolist(),
        "rf_nat_vs_exp": compute_rfactors(k_nat, chi_exp, chi_nat, v0i=0.20),
        "rf_def_vs_exp": compute_rfactors(k_nat, chi_exp, chi_def, v0i=0.20),
        "rf_bo_vs_exp": compute_rfactors(k_nat, chi_exp, chi_bo, v0i=0.20),
    }


def main() -> None:
    print("1/4 Running Diamond Si(001) Si 2p @ 100 eV (MsSpec + EDAC, without vs with BO empty spheres)...")
    si = study_open_semiconductor("Si (diamond)", "Si", "diamond", 5.431, "Si", "2p", 100.0)
    print(f"    Si: n_es={si['n_es']}, E_MT {si['baseline_metrics']['interstitial_std_ev']:.2f}->{si['best_metrics']['interstitial_std_ev']:.2f} eV, MsSpec R_P shift={si['msspec_shift_theta']['R_P']:.4f}, EDAC R_P shift={si['edac_shift_theta']['R_P']:.4f}")

    print("2/4 Running Zincblende GaAs(001) Ga 3d @ 120 eV (MsSpec + EDAC, without vs with BO empty spheres)...")
    gaas = study_open_semiconductor("GaAs (zincblende)", "GaAs", "zincblende", 5.653, "Ga", "3d", 120.0)
    print(f"    GaAs: n_es={gaas['n_es']}, E_MT {gaas['baseline_metrics']['interstitial_std_ev']:.2f}->{gaas['best_metrics']['interstitial_std_ev']:.2f} eV, MsSpec R_P shift={gaas['msspec_shift_theta']['R_P']:.4f}, EDAC R_P shift={gaas['edac_shift_theta']['R_P']:.4f}")

    print("3/4 Running Close-Packed Cu(111)-3p ARPEFS + Mode A control + Mode B Experimental Callback BO...")
    cu = study_cu_arpefs_and_control()
    print(f"    Cu: Mode A n_es={cu['mode_a_n_es']}, R_P vs exp: nat={cu['rf_nat_vs_exp']['R_P']:.4f}, def={cu['rf_def_vs_exp']['R_P']:.4f}, BO={cu['rf_bo_vs_exp']['R_P']:.4f}")

    print("4/4 Running c(2x2)S/Ni(001)-1s ARPEFS vs exsnisk1.txt + MsSpec surface vacuum BO...")
    sni = study_s_ni001_experiment_and_surface_es()
    print(f"    S/Ni: surf n_es={sni['surf_bo_n_es']}, MsSpec shift R_P={sni['msspec_s1s_100ev_shift']['R_P']:.4f}, MSCD R_P vs exp: nat={sni['rf_nat_vs_exp']['R_P']:.4f}, def={sni['rf_def_vs_exp']['R_P']:.4f}, BO={sni['rf_bo_vs_exp']['R_P']:.4f}")

    results = {
        "note_exciting": "exciting (LAPW+lo DFT) is not installed on this machine; full MS runs performed with MsSpec, EDAC, and MSCD.",
        "si": si,
        "gaas": gaas,
        "cu_arpefs": cu,
        "s_ni001": sni,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    pub_es = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "v014_empty_spheres_results.json"
    if pub_es.parent.exists():
        pub_es.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
