"""Bulletproof v0.1.1 Multi-Code, 2D Stereogram, Ablation, Experiment & Scaling Suite for Taris."""

from __future__ import annotations

import json
import math
import os
import pathlib
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any

import numpy as np
from scipy.interpolate import UnivariateSpline

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "python"))
MSSPEC_CODE_SRC = WORKSPACE_ROOT / "release" / "msspec_fast_phagen" / "code" / "src"
sys.path.insert(0, str(MSSPEC_CODE_SRC))

from ase import Atoms  # noqa: E402
from ase.build import bulk  # noqa: E402
from msspec.calculator import MSSPEC  # noqa: E402
from msspec.utils import hemispherical_cluster  # noqa: E402

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, EV_TO_RY, RY_TO_EV  # noqa: E402

EDAC_BIN = WORKSPACE_ROOT / "review" / "work" / "edac" / "edac_fast"
EDAC_CU4_MS = WORKSPACE_ROOT / "review" / "work" / "edac" / "t" / "cu4.ms"
MSCD_ROOT = WORKSPACE_ROOT / "review" / "work" / "thirdparty" / "mscd"
MSCD_BIN = MSCD_ROOT / "build" / "mscd"


def normalize_chi(y: np.ndarray) -> np.ndarray:
    """Normalized anisotropy chi = (I - mean(I)) / mean(I) for angular scans/maps."""
    arr = np.asarray(y, dtype=np.float64)
    m = float(np.mean(arr))
    return (arr - m) / max(abs(m), 1e-30)


def normalize_chi_arpefs(k: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Smooth low-order spline background subtraction chi(k) = (I - I_0) / I_0 for ARPEFS I(k)."""
    k_arr = np.asarray(k, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    # 2nd/3rd degree polynomial baseline cleanly isolates EXAFS/ARPEFS oscillations
    deg = 2 if k_arr.size >= 8 else 1
    coeff = np.polyfit(k_arr, y_arr, deg)
    bg = np.polyval(coeff, k_arr)
    return (y_arr - bg) / np.maximum(np.abs(bg), 1e-30)


def compute_rfactors(x: np.ndarray, y_ref: np.ndarray, y_test: np.ndarray, v0i: float) -> dict[str, float]:
    """Pendry R_P, R_1, R_2, and Pearson r (works on positive intensities or zero-mean chi curves)."""
    x_arr = np.asarray(x, dtype=np.float64)
    a = np.asarray(y_ref, dtype=np.float64)
    b = np.asarray(y_test, dtype=np.float64)
    # Optimal least-squares scaling c preserves signed chi curves cleanly while aligning raw intensities
    denom_b = float(np.sum(b * b))
    c = float(np.sum(a * b) / denom_b) if denom_b > 1e-30 else 1.0
    b_scaled = b * c
    r1 = float(np.sum(np.abs(a - b_scaled)) / np.maximum(np.sum(np.abs(a)), 1e-30))
    r2 = float(np.sum((a - b_scaled) ** 2) / np.maximum(np.sum(a**2), 1e-30))

    # Shift to positive floor for Pendry L = y'/y if curve crosses zero (e.g. chi)
    shift = 0.0
    min_val = min(float(np.min(a)), float(np.min(b_scaled)))
    if min_val <= 1e-6:
        span = max(float(np.ptp(a)), 1.0)
        shift = -min_val + 0.5 * span
    a_p = a + shift
    b_p = b_scaled + shift

    def _pendry_y(yy: np.ndarray) -> np.ndarray:
        dy = np.gradient(yy, x_arr)
        lval = dy / np.maximum(yy, 1e-30)
        return lval / (1.0 + (lval * v0i) ** 2)

    ya = _pendry_y(a_p)
    yb = _pendry_y(b_p)
    rp = float(np.sum((ya - yb) ** 2) / np.maximum(np.sum(ya**2 + yb**2), 1e-30))
    corr = float(np.corrcoef(a, b_scaled)[0, 1]) if a.size >= 3 and np.std(a) > 0 and np.std(b_scaled) > 0 else 1.0
    return {"R_P": rp, "R_1": r1, "R_2": r2, "pearson_r": corr}


def compute_rfactors_2d(
    theta: np.ndarray,
    phi: np.ndarray,
    z_ref: np.ndarray,
    z_test: np.ndarray,
    v0i: float,
) -> dict[str, float]:
    """2D Pendry R_P (averaged along theta slices), R_1, R_2, Pearson r, and max |d_chi| on stereograms."""
    a = np.asarray(z_ref, dtype=np.float64)
    b = np.asarray(z_test, dtype=np.float64)
    c = float(np.sum(a * b) / np.maximum(np.sum(b * b), 1e-30))
    bs = b * c
    r1 = float(np.sum(np.abs(a - bs)) / np.maximum(np.sum(np.abs(a)), 1e-30))
    r2 = float(np.sum((a - bs) ** 2) / np.maximum(np.sum(a**2), 1e-30))
    corr = float(np.corrcoef(a.ravel(), bs.ravel())[0, 1])

    # Average Pendry R_P along theta scan cuts across all azimuths phi
    num, den = 0.0, 0.0
    for j in range(a.shape[1]):
        dya = np.gradient(a[:, j], theta) / np.maximum(a[:, j], 1e-30)
        dyb = np.gradient(bs[:, j], theta) / np.maximum(bs[:, j], 1e-30)
        ya = dya / (1.0 + (dya * v0i) ** 2)
        yb = dyb / (1.0 + (dyb * v0i) ** 2)
        num += float(np.sum((ya - yb) ** 2))
        den += float(np.sum(ya**2 + yb**2))
    rp = num / max(den, 1e-30)

    chi_a = normalize_chi(a)
    chi_b = normalize_chi(b)
    return {
        "R_P": rp,
        "R_1": r1,
        "R_2": r2,
        "pearson_r": corr,
        "max_abs_delta_chi": float(np.max(np.abs(chi_a - chi_b))),
        "rms_delta_chi": float(np.sqrt(np.mean((chi_a - chi_b) ** 2))),
    }


def _extract_stereogram_grid(view, theta_grid: np.ndarray, phi_grid: np.ndarray) -> np.ndarray:
    """Resample MsSpec equal-solid-angle theta_phi view cleanly per-theta-ring onto (n_theta, n_phi)."""
    th = np.round(np.asarray(view.theta, dtype=np.float64), 4)
    ph = np.asarray(view.phi, dtype=np.float64) % 360.0
    cs = np.asarray(view.cross_section, dtype=np.float64)
    grid = np.zeros((theta_grid.size, phi_grid.size), dtype=np.float64)
    for it, tv in enumerate(theta_grid):
        mask = np.abs(th - tv) < 0.25
        if not np.any(mask):
            continue
        p_ring = ph[mask]
        c_ring = cs[mask]
        order = np.argsort(p_ring)
        p_ring, c_ring = p_ring[order], c_ring[order]
        if p_ring.size == 1:
            grid[it, :] = c_ring[0]
        else:
            p_ext = np.concatenate([p_ring - 360.0, p_ring, p_ring + 360.0])
            c_ext = np.concatenate([c_ring, c_ring, c_ring])
            grid[it, :] = np.interp(phi_grid, p_ext, c_ext)
    return grid


def _make_msspec_calc(
    folder: pathlib.Path,
    *,
    lmax: int = 12,
    order: int = 3,
    ra_cutoff: int = 2,
    rel_mode: str = "scalar_relativistic",
    xc: str = "hedin_lundqvist_complex",
    polarization: str | None = None,
) -> MSSPEC:
    calc = MSSPEC(
        spectroscopy="PED",
        algorithm="expansion",
        folder=str(folder),
        txt=None,
        polarization=polarization,
    )
    calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    calc.tmatrix_parameters.set_parameter("lmaxt", int(lmax))
    calc.tmatrix_parameters.set_parameter("exchange_correlation", xc)
    calc.muffintin_parameters.set_parameter("relativistic_mode", rel_mode)
    calc.calculation_parameters.set_parameter("scattering_order", int(order))
    calc.calculation_parameters.set_parameter("RA_cutoff", int(ra_cutoff))
    return calc


def _run_msspec_ablation(
    cl_ase: Atoms,
    *,
    level: str,
    e_kin: float,
    lmax: int = 12,
    order: int = 3,
    taris_rel: str = "sr",
    msspec_rel: str = "scalar_relativistic",
    theta_1d: np.ndarray | None = None,
    phi_1d: np.ndarray | None = None,
    phi_for_theta: float = 0.0,
    theta_for_phi: float = 45.0,
    stereo_theta: np.ndarray | None = None,
    stereo_phi: np.ndarray | None = None,
    do_3way: bool = False,
) -> dict[str, Any]:
    """Run MsSpec Native vs Taris (optional tl-only) vs Taris Full across 1D and 2D scans."""
    out: dict[str, Any] = {"natoms": int(len(cl_ase)), "level": level, "energy_ev": float(e_kin)}
    abs_idx = int(getattr(cl_ase, "absorber", 0))

    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        # 1. Native MsSpec
        t0 = time.perf_counter()
        c_nat = _make_msspec_calc(root / "nat", lmax=lmax, order=order, rel_mode=msspec_rel)
        c_nat.set_atoms(cl_ase)
        if theta_1d is not None:
            v_th = c_nat.get_theta_scan(level=level, kinetic_energy=e_kin, phi=phi_for_theta, theta=theta_1d)[-1]
            theta_actual = np.asarray(v_th.theta, dtype=np.float64)
            d_th_nat = np.asarray(v_th.cross_section, dtype=np.float64)
        else:
            theta_actual, d_th_nat = None, None
        if phi_1d is not None:
            v_ph = c_nat.get_phi_scan(level=level, kinetic_energy=e_kin, theta=theta_for_phi, phi=phi_1d)[-1]
            phi_actual = np.asarray(v_ph.phi, dtype=np.float64)
            d_ph_nat = np.asarray(v_ph.cross_section, dtype=np.float64)
        else:
            phi_actual, d_ph_nat = None, None
        if stereo_theta is not None and stereo_phi is not None:
            d_st = c_nat.get_theta_phi_scan(level=level, kinetic_energy=e_kin, theta=stereo_theta, phi=stereo_phi)
            map_nat = _extract_stereogram_grid(d_st[-1], stereo_theta, stereo_phi)
        else:
            map_nat = None
        out["native_time_s"] = time.perf_counter() - t0

        nat_out = pathlib.Path(c_nat.tmp_folder) / "output"
        _, clu_proto_1b, _ = taris.io.msspec.read_cluster_clu(nat_out / "cluster.clu")
        n_ms_proto = int(np.max(clu_proto_1b))
        rep_atoms = [int(np.where(clu_proto_1b == (pid + 1))[0][0]) for pid in range(n_ms_proto)]
        tl_nat = taris.io.msspec.read_tmatrix_tl(nat_out / "tmatrix.tl")
        rad_nat_vals = taris.io.msspec.read_tmatrix_rad_values(nat_out / "tmatrix.rad")

        # 2. Taris Calculation on Exact Same Cluster
        t1 = time.perf_counter()
        cl_t = taris.Cluster.from_ase(cl_ase, absorber_index=abs_idx, core_hole_label=level)
        res_t = taris.Calculator(
            spectroscopy="PED", xc="hl", relativity=taris_rel,
            lmax_mode="imposed", imposed_lmax=lmax,
        ).calculate(cl_t, kinetic_energy=e_kin, level=level)
        out["taris_time_s"] = time.perf_counter() - t1

        mt = res_t.muffintin
        out["taris_v0_re_ev"] = float(np.real(res_t.tmatrix.v0_ry[0]) * RY_TO_EV)
        out["taris_v0_im_ev"] = float(np.imag(res_t.tmatrix.v0_ry[0]) * RY_TO_EV)
        out["taris_r_mt_ang"] = [
            {"symbol": p.symbol, "r_mt_ang": float(p.r_mt_bohr * BOHR_TO_ANGSTROM)}
            for p in mt.prototypes[:min(4, len(mt.prototypes))]
        ]

        def _run_injected(folder_name: str, keep_native_rad: bool) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None, Any]:
            c_inj = _make_msspec_calc(root / folder_name, lmax=lmax, order=order, rel_mode=msspec_rel)
            c_inj.set_atoms(cl_ase)

            def _inject():
                out_dir = pathlib.Path(c_inj.tmp_folder) / "output"
                res_t.export_msspec(out_dir, proto_rep_atoms=rep_atoms, write_cluster=False)
                shutil.copy(nat_out / "cluster.clu", out_dir / "cluster.clu")
                if keep_native_rad:
                    shutil.copy(nat_out / "tmatrix.rad", out_dir / "tmatrix.rad")
                    shutil.copy(nat_out / "fort.55", out_dir / "fort.55")
                cwd_orig = os.getcwd()
                try:
                    os.chdir(out_dir)
                    c_inj.phagenio.load_tl_file("tmatrix.tl")
                    c_inj.phagenio.load_cluster_file("cluster.clu")
                finally:
                    os.chdir(cwd_orig)
                return None

            c_inj.run_phagen = _inject
            th_arr = np.asarray(c_inj.get_theta_scan(level=level, kinetic_energy=e_kin, phi=phi_for_theta, theta=theta_1d)[-1].cross_section, dtype=np.float64) if theta_1d is not None else None
            ph_arr = np.asarray(c_inj.get_phi_scan(level=level, kinetic_energy=e_kin, theta=theta_for_phi, phi=phi_1d)[-1].cross_section, dtype=np.float64) if phi_1d is not None else None
            st_arr = _extract_stereogram_grid(c_inj.get_theta_phi_scan(level=level, kinetic_energy=e_kin, theta=stereo_theta, phi=stereo_phi)[-1], stereo_theta, stereo_phi) if (stereo_theta is not None and stereo_phi is not None) else None
            tl_inj = taris.io.msspec.read_tmatrix_tl(pathlib.Path(c_inj.tmp_folder) / "output" / "tmatrix.tl")
            return th_arr, ph_arr, st_arr, tl_inj

        if do_3way:
            d_th_tl, d_ph_tl, map_tl, _ = _run_injected("inj_tl", keep_native_rad=True)
        else:
            d_th_tl, d_ph_tl, map_tl = None, None, None

        d_th_full, d_ph_full, map_full, tl_inj = _run_injected("inj_full", keep_native_rad=False)

        # Component t_l diff on absorber & first scatterer
        ph_arr = tl_nat["tl"][0][0][:, 2] + 1j * tl_nat["tl"][0][0][:, 3]
        ta_arr = tl_inj["tl"][0][0][:, 2] + 1j * tl_inj["tl"][0][0][:, 3]
        out["tl_absorber_nat_real"] = [float(v) for v in ph_arr.real]
        out["tl_absorber_nat_imag"] = [float(v) for v in ph_arr.imag]
        out["tl_absorber_tar_real"] = [float(v) for v in ta_arr.real]
        out["tl_absorber_tar_imag"] = [float(v) for v in ta_arr.imag]
        out["tl_mean_abs_diff"] = float(np.mean(np.abs(ta_arr - ph_arr)))

        rad_tar_vals = taris.io.msspec.read_tmatrix_rad_values(pathlib.Path(root / "inj_full" / "output" / "tmatrix.rad"))
        out["rad_e1_nat"] = [[float(rad_nat_vals[0]), float(rad_nat_vals[1])], [float(rad_nat_vals[2]), float(rad_nat_vals[3])]]
        out["rad_e1_tar"] = [[float(rad_tar_vals[0]), float(rad_tar_vals[1])], [float(rad_tar_vals[2]), float(rad_tar_vals[3])]]

        if d_th_nat is not None and d_th_full is not None:
            out["theta_deg"] = [float(v) for v in theta_actual]
            out["I_theta_nat"] = [float(v) for v in d_th_nat]
            out["I_theta_full"] = [float(v) for v in d_th_full]
            out["rf_theta_I"] = compute_rfactors(theta_actual, d_th_nat, d_th_full, v0i=4.0)
            out["rf_theta_chi"] = compute_rfactors(theta_actual, normalize_chi(d_th_nat), normalize_chi(d_th_full), v0i=4.0)
            if d_th_tl is not None:
                out["I_theta_tl_only"] = [float(v) for v in d_th_tl]
                out["rf_theta_tl_only_I"] = compute_rfactors(theta_actual, d_th_nat, d_th_tl, v0i=4.0)

        if d_ph_nat is not None and d_ph_full is not None:
            out["phi_deg"] = [float(v) for v in phi_actual]
            out["I_phi_nat"] = [float(v) for v in d_ph_nat]
            out["I_phi_full"] = [float(v) for v in d_ph_full]
            out["rf_phi_I"] = compute_rfactors(phi_actual, d_ph_nat, d_ph_full, v0i=6.0)
            out["rf_phi_chi"] = compute_rfactors(phi_actual, normalize_chi(d_ph_nat), normalize_chi(d_ph_full), v0i=6.0)
            if d_ph_tl is not None:
                out["I_phi_tl_only"] = [float(v) for v in d_ph_tl]
                out["rf_phi_tl_only_I"] = compute_rfactors(phi_actual, d_ph_nat, d_ph_tl, v0i=6.0)

        if map_nat is not None and map_full is not None:
            out["stereo_theta_deg"] = [float(v) for v in stereo_theta]
            out["stereo_phi_deg"] = [float(v) for v in stereo_phi]
            out["stereo_nat"] = [[float(v) for v in row] for row in map_nat]
            out["stereo_full"] = [[float(v) for v in row] for row in map_full]
            out["rf_stereo_2d"] = compute_rfactors_2d(stereo_theta, stereo_phi, map_nat, map_full, v0i=4.0)
            if map_tl is not None:
                out["stereo_tl_only"] = [[float(v) for v in row] for row in map_tl]
                out["rf_stereo_tl_only_2d"] = compute_rfactors_2d(stereo_theta, stereo_phi, map_nat, map_tl, v0i=4.0)

    return out


def _parse_edac_pd(path: pathlib.Path, n_theta: int, n_phi: int) -> np.ndarray:
    rows = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        toks = ln.split()
        if toks and (toks[0][0].isdigit() or (toks[0][0] == "-" and len(toks[0]) > 1 and toks[0][1].isdigit())):
            rows.append([float(v) for v in toks])
    arr = np.asarray(rows, dtype=np.float64)
    if arr.shape[1] == 2:
        return arr[:, 1]
    if n_phi == 1 or n_theta == 1:
        return arr[:, 2]
    # EDAC outputs theta outer, phi inner -> (n_theta, n_phi)
    return arr[:, 2].reshape(n_theta, n_phi)


def run_m1b_edac_cu4_50atoms() -> dict[str, Any]:
    """M1B: EDAC 50-atom Cu(001) (cu4.ms) 3-way ablation across 1D theta, 1D phi, and 2D stereogram."""
    cu4_text = EDAC_CU4_MS.read_text(encoding="utf-8")
    # Build identical Taris Cluster from cu4.ms atom lines (emitter at (0,0,0) = atom 0)
    coords = []
    for ln in cu4_text.splitlines():
        if ln.strip().startswith("add cluster atom Cu"):
            toks = ln.split()
            coords.append([float(toks[-3]), float(toks[-2]), float(toks[-1])])
    pos = np.asarray(coords, dtype=np.float64)
    cl_t = taris.Cluster(symbols=["Cu"] * len(pos), positions_angstrom=pos, absorber_index=0, core_hole_labels=["2p"] + [None] * (len(pos) - 1))

    # IMPORTANT: >= 4 bracketing energies so EDAC cubic splinec never sees n_k == 3
    e_grid = np.array([260.0, 280.0, 297.0, 315.0, 335.0])
    t0 = time.perf_counter()
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12
    ).calculate(cl_t, kinetic_energy=e_grid, level="2p")
    t_taris = time.perf_counter() - t0

    th_1d = np.linspace(0.0, 76.0, 39)
    ph_1d = np.linspace(0.0, 90.0, 31)
    st_th = np.linspace(0.0, 76.0, 20)
    st_ph = np.linspace(0.0, 354.0, 60)

    def _run_edac_scans(dp: pathlib.Path, inject_clause: str, tag: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        base = "\n".join(ln for ln in cu4_text.splitlines()
                         if not ln.strip().startswith("emission angle")
                         and not ln.strip().startswith("scan pd")
                         and not ln.strip().startswith("cluster output")
                         and ln.strip() != "end")
        if inject_clause:
            base = base.replace("muffin-tin", f"muffin-tin\n{inject_clause}")

        # 1D theta scan (phi=0)
        s_th = base + f"\nemission angle theta 0 76 {th_1d.size}\nemission angle phi 0 0 1\nscan pd {tag}_th.out\nend\n"
        (dp / f"{tag}_th.ms").write_text(s_th, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), f"{tag}_th.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_th = _parse_edac_pd(dp / f"{tag}_th.out", th_1d.size, 1)

        # 1D phi scan (theta=45)
        s_ph = base + f"\nemission angle theta 45 45 1\nemission angle phi 0 90 {ph_1d.size}\nscan pd {tag}_ph.out\nend\n"
        (dp / f"{tag}_ph.ms").write_text(s_ph, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), f"{tag}_ph.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_ph = _parse_edac_pd(dp / f"{tag}_ph.out", 1, ph_1d.size)

        # 2D Stereogram (20 x 60)
        s_st = base + f"\nemission angle theta 0 76 {st_th.size}\nemission angle phi 0 354 {st_ph.size}\nscan pd {tag}_st.out\nend\n"
        (dp / f"{tag}_st.ms").write_text(s_st, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), f"{tag}_st.ms"], cwd=str(dp), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        arr_st = _parse_edac_pd(dp / f"{tag}_st.out", st_th.size, st_ph.size)
        return arr_th, arr_ph, arr_st

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ex = res.export_edac(dp / "tar", comp="tmatrix")
        ph_rel = str(ex["proto_1"].relative_to(dp))
        rm_rel = str(ex["rmat"].relative_to(dp))

        t1 = time.perf_counter()
        th_nat, ph_nat, st_nat = _run_edac_scans(dp, "", "nat")
        t_nat = time.perf_counter() - t1

        th_full, ph_full, st_full = _run_edac_scans(dp, f"scatterer 0 {ph_rel}\nrmat {rm_rel}", "full")

        return {
            "natoms": int(len(pos)),
            "energy_ev": 297.0,
            "taris_time_s": t_taris,
            "edac_native_time_s": t_nat,
            "taris_v0_re_ev": float(np.real(res.tmatrix.v0_ry[2]) * RY_TO_EV),
            "theta_deg": [float(v) for v in th_1d],
            "I_theta_nat": [float(v) for v in th_nat],
            "I_theta_full": [float(v) for v in th_full],
            "rf_theta_I": compute_rfactors(th_1d, th_nat, th_full, v0i=4.0),
            "rf_theta_chi": compute_rfactors(th_1d, normalize_chi(th_nat), normalize_chi(th_full), v0i=4.0),
            "phi_deg": [float(v) for v in ph_1d],
            "I_phi_nat": [float(v) for v in ph_nat],
            "I_phi_full": [float(v) for v in ph_full],
            "rf_phi_I": compute_rfactors(ph_1d, ph_nat, ph_full, v0i=6.0),
            "rf_phi_chi": compute_rfactors(ph_1d, normalize_chi(ph_nat), normalize_chi(ph_full), v0i=6.0),
            "stereo_theta_deg": [float(v) for v in st_th],
            "stereo_phi_deg": [float(v) for v in st_ph],
            "stereo_nat": [[float(v) for v in r] for r in st_nat],
            "stereo_full": [[float(v) for v in r] for r in st_full],
            "rf_stereo_2d": compute_rfactors_2d(st_th, st_ph, st_nat, st_full, v0i=4.0),
        }


def run_m2_mscd_vs_experiment() -> dict[str, Any]:
    """M2: Cu(111)-3p ARPEFS 3-way ablation in MSCD + real experimental chi(k) anchor (excupk01.txt)."""
    cl = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 26)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    t0 = time.perf_counter()
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15
    ).calculate(cl, kinetic_energy=e_grid_ev, level="3p")
    t_taris = time.perf_counter() - t0

    def _parse_exp(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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
        return arr[:, 0], arr[:, 1], arr[:, 3]  # k, I_exp, chi_exp

    def _parse_pe(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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
        return arr[:, 0], arr[:, 1], arr[:, 3]  # k, I_cal, chi_cal

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "input").mkdir()
        (dp / "caldata").mkdir()
        for src, dst in [
            (MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt"),
            (MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt"),
            (MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt"),
            (MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt"),
        ]:
            dst.write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")

        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_nat.txt"))

        ex_mc = res.export_mscd(dp / "tar_mc")
        shutil.copy(ex_mc["ps_1"], dp / "pscu.txt")
        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_ps.txt"))

        shutil.copy(ex_mc["radma"], dp / "rmcu3p.txt")
        subprocess.run([str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pe_full.txt"))

        k_exp, i_exp, chi_exp = _parse_exp(dp / "excupk01.txt")
        k_nat, i_nat, chi_nat = _parse_pe(dp / "pe_nat.txt")
        k_ps, i_ps, chi_ps = _parse_pe(dp / "pe_ps.txt")
        k_fu, i_fu, chi_fu = _parse_pe(dp / "pe_full.txt")

        # Align on common MSCD calculation + experimental k range
        k_lo = max(float(k_exp[0]), float(k_nat[0]), float(k_ps[0]), float(k_fu[0]))
        k_hi = min(float(k_exp[-1]), float(k_nat[-1]), float(k_ps[-1]), float(k_fu[-1]))
        mask = (k_nat >= k_lo - 1e-6) & (k_nat <= k_hi + 1e-6)
        kc = k_nat[mask]

        i_n_c = i_nat[mask]
        i_p_c = np.interp(kc, k_ps, i_ps)
        i_f_c = np.interp(kc, k_fu, i_fu)

        chi_e_c = np.interp(kc, k_exp, chi_exp)
        chi_n_c = chi_nat[mask] if np.std(chi_nat[mask]) > 0 else normalize_chi_arpefs(kc, i_n_c)
        chi_p_c = np.interp(kc, k_ps, chi_ps) if np.std(chi_ps) > 0 else normalize_chi_arpefs(kc, i_p_c)
        chi_f_c = np.interp(kc, k_fu, chi_fu) if np.std(chi_fu) > 0 else normalize_chi_arpefs(kc, i_f_c)

        return {
            "taris_time_s": t_taris,
            "k_angs": [float(v) for v in kc],
            "I_nat": [float(v) for v in i_n_c],
            "I_ps_only": [float(v) for v in i_p_c],
            "I_full": [float(v) for v in i_f_c],
            "chi_exp": [float(v) for v in chi_e_c],
            "chi_nat": [float(v) for v in chi_n_c],
            "chi_ps_only": [float(v) for v in chi_p_c],
            "chi_full": [float(v) for v in chi_f_c],
            "rf_ps_only_vs_nat_I": compute_rfactors(kc, i_n_c, i_p_c, v0i=0.20),
            "rf_ps_only_vs_nat_chi": compute_rfactors(kc, chi_n_c, chi_p_c, v0i=0.20),
            "rf_full_vs_nat_I": compute_rfactors(kc, i_n_c, i_f_c, v0i=0.20),
            "rf_full_vs_nat_chi": compute_rfactors(kc, chi_n_c, chi_f_c, v0i=0.20),
            "rf_nat_vs_exp_chi": compute_rfactors(kc, chi_e_c, chi_n_c, v0i=0.20),
            "rf_ps_only_vs_exp_chi": compute_rfactors(kc, chi_e_c, chi_p_c, v0i=0.20),
            "rf_full_vs_exp_chi": compute_rfactors(kc, chi_e_c, chi_f_c, v0i=0.20),
        }


def make_slab_hemisphere(unit_cell: Atoms, target_symbol: str, radius: float, z_max: float) -> Atoms:
    """Build a reliable hemispherical surface slab cluster (z >= 0) centered on target_symbol absorber at (0,0,0)."""
    sc = unit_cell.repeat((7, 7, 5))
    pos = sc.get_positions()
    syms = np.array(sc.get_chemical_symbols())
    com = np.mean(pos, axis=0)
    cand = np.where((syms == target_symbol) & (pos[:, 2] <= com[2]))[0]
    abs_i = cand[int(np.argmin(np.linalg.norm(pos[cand] - com, axis=1)))]
    pos = pos - pos[abs_i]
    dist = np.linalg.norm(pos, axis=1)
    keep = (pos[:, 2] >= -1e-4) & (pos[:, 2] <= z_max + 1e-4) & (dist <= radius + 1e-4)
    idx = np.where(keep)[0]
    idx = idx[np.argsort(dist[idx])]
    cl = Atoms(symbols=[syms[i] for i in idx], positions=pos[idx])
    cl.absorber = 0
    return cl


def run_m4_mgo_o1s() -> dict[str, Any]:
    """M4: MgO(001) multi-element ionic rocksalt oxide, O 1s @ 400 eV (E1 + E2, 1D theta + 2D stereogram)."""
    cl = make_slab_hemisphere(bulk("MgO", "rocksalt", a=4.212, cubic=True), "O", radius=5.8, z_max=4.3)
    th_1d = np.linspace(0.0, 76.0, 39)
    st_th = np.linspace(0.0, 76.0, 20)
    st_ph = np.linspace(0.0, 354.0, 60)
    return _run_msspec_ablation(
        cl, level="1s", e_kin=400.0, lmax=12, order=3,
        theta_1d=th_1d, stereo_theta=st_th, stereo_phi=st_ph, do_3way=False,
    )


def run_m7_w4f_and_cdad() -> dict[str, Any]:
    """M7: W(001) W 4f @ 500 eV (NR/SR/SO t_kappa splitting + MsSpec) AND EDAC LCP/RCP CDAD phase-sign check."""
    # 7A: W 4f SO spin-orbit t_kappa splitting in Taris + MsSpec W(001) 4f theta scan
    cl_w = make_slab_hemisphere(bulk("W", cubic=True), "W", radius=6.0, z_max=4.8)
    th_1d = np.linspace(0.0, 76.0, 39)
    ms_w = _run_msspec_ablation(
        cl_w, level="4f", e_kin=500.0, lmax=14, order=3,
        taris_rel="sr", msspec_rel="scalar_relativistic", theta_1d=th_1d,
    )

    cl_wt = taris.Cluster.from_ase(cl_w, absorber_index=cl_w.absorber, core_hole_label="4f")
    w_nr = taris.Calculator(spectroscopy="PED", xc="hl", relativity="nr", lmax_mode="imposed", imposed_lmax=12).calculate(cl_wt, 500.0, level="4f")
    w_sr = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(cl_wt, 500.0, level="4f")
    w_so = taris.Calculator(spectroscopy="PED", xc="hl", relativity="so", lmax_mode="imposed", imposed_lmax=12).calculate(cl_wt, 500.0, level="4f")
    ent_so = w_so.tmatrix.table[0][0]
    ent_nr = w_nr.tmatrix.table[0][0]
    ent_sr = w_sr.tmatrix.table[0][0]
    so_split = [float(np.abs(ent_so.t[l] - ent_so.t_minus[l])) if l >= 1 else 0.0 for l in range(13)]

    # 7B: EDAC LCP vs RCP CDAD check on 50-atom Cu4 cluster (tests relative sign of delta_{l0+1} - delta_{l0-1}!)
    cu4_text = EDAC_CU4_MS.read_text(encoding="utf-8")
    coords = []
    for ln in cu4_text.splitlines():
        if ln.strip().startswith("add cluster atom Cu"):
            toks = ln.split()
            coords.append([float(toks[-3]), float(toks[-2]), float(toks[-1])])
    pos = np.asarray(coords, dtype=np.float64)
    cl_c = taris.Cluster(symbols=["Cu"] * len(pos), positions_angstrom=pos, absorber_index=0, core_hole_labels=["2p"] + [None] * (len(pos) - 1))
    res_c = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(
        cl_c, [260.0, 280.0, 297.0, 315.0, 335.0], level="2p"
    )

    th_cdad = np.linspace(10.0, 70.0, 31)
    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ex = res_c.export_edac(dp / "tar", comp="tmatrix")
        ph_rel = str(ex["proto_1"].relative_to(dp))
        rm_rel = str(ex["rmat"].relative_to(dp))
        base = "\n".join(ln for ln in cu4_text.splitlines()
                         if not ln.strip().startswith("emission angle")
                         and not ln.strip().startswith("scan pd")
                         and not ln.strip().startswith("cluster output")
                         and not ln.strip().startswith("polarization")
                         and ln.strip() != "end")

        def _cdad_pair(inject: str, pfx: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            arrs = {}
            for pol in ("LCP", "RCP"):
                s = base.replace("initial state 2p", f"initial state 2p\npolarization {pol}")
                if inject:
                    s = s.replace("muffin-tin", f"muffin-tin\n{inject}")
                s += f"\nemission angle theta 10 70 {th_cdad.size}\nemission angle phi 25 25 1\nscan pd {pfx}_{pol}.out\nend\n"
                (dp / f"{pfx}_{pol}.ms").write_text(s, encoding="utf-8")
                subprocess.run([str(EDAC_BIN), f"{pfx}_{pol}.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                arrs[pol] = _parse_edac_pd(dp / f"{pfx}_{pol}.out", th_cdad.size, 1)
            asym = (arrs["LCP"] - arrs["RCP"]) / np.maximum(arrs["LCP"] + arrs["RCP"], 1e-30)
            return arrs["LCP"], arrs["RCP"], asym

        _, _, asym_nat = _cdad_pair("", "nat")
        _, _, asym_tar = _cdad_pair(f"scatterer 0 {ph_rel}\nrmat {rm_rel}", "tar")
        cdad_corr = float(np.corrcoef(asym_nat, asym_tar)[0, 1])
        cdad_sign_match = float(np.mean(np.sign(asym_nat) == np.sign(asym_tar)))

    return {
        "w4f_msspec": ms_w,
        "w4f_so_split_abs_dt": so_split,
        "w4f_nr_vs_sr_abs_dt": [float(abs(ent_nr.t[l] - ent_sr.t[l])) for l in range(13)],
        "cdad_theta_deg": [float(v) for v in th_cdad],
        "cdad_asym_native": [float(v) for v in asym_nat],
        "cdad_asym_taris": [float(v) for v in asym_tar],
        "cdad_pearson_r": cdad_corr,
        "cdad_sign_agreement_frac": cdad_sign_match,
    }


def run_m8_xas_and_leed() -> dict[str, Any]:
    """M8: Cu 2p XAS radial dipole profile + EDAC Cu(001) LEED I(V) native vs Taris drop-in."""
    # 8A: XAS cross-section magnitude across 20..300 eV (Taris XAS vs MsSpec XAS PHAGEN)
    cl_cu13 = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    e_xas = np.linspace(20.0, 260.0, 13)
    res_xas = taris.Calculator(spectroscopy="XAS", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=10).calculate(
        cl_cu13, kinetic_energy=e_xas, level="2p"
    )
    e1_xas_mags = np.abs(res_xas.radial.e1)  # (ne, 2): [l0-1=s, l0+1=d]
    with tempfile.TemporaryDirectory() as d_xas_tar:
        tar_xas_dir = pathlib.Path(d_xas_tar)
        res_xas.export_msspec(tar_xas_dir)
        rad_tar_xas = taris.io.msspec.read_tmatrix_rad_values(tar_xas_dir / "tmatrix.rad")
        # Each energy row in fort.55 (SR) has 10 floats; index 4 corresponds to e_xas[4] == 100 eV
        row4 = rad_tar_xas[4 * 10 : 5 * 10]
        taris_xas_fort55_100ev = [float(abs(complex(row4[0], row4[1]))), float(abs(complex(row4[2], row4[3])))]

    # Run MsSpec PHAGEN in XAS calctype via calc.phagen_parameters.calctype = 'xas'
    at_cu = bulk("Cu", cubic=True)
    cl_ase = hemispherical_cluster(at_cu, planes=2, emitter_plane=1)
    cl_ase.absorber = 0
    ms_xas_e1_d = []
    with tempfile.TemporaryDirectory() as d:
        c_xas = _make_msspec_calc(pathlib.Path(d) / "xas_run", lmax=10, order=1)
        c_xas.phagen_parameters.set_parameter("calctype", "xas")
        c_xas.set_atoms(cl_ase)
        # Trigger phagen directly for each energy to inspect fort.35 / fort.55
        try:
            c_xas.get_theta_scan(level="2p", kinetic_energy=float(e_xas[4]), theta=[0.0])
            rad_vals = taris.io.msspec.read_tmatrix_rad_values(pathlib.Path(c_xas.tmp_folder) / "output" / "tmatrix.rad")
            ms_xas_e1_d = [float(abs(complex(rad_vals[0], rad_vals[1]))), float(abs(complex(rad_vals[2], rad_vals[3])))]
        except Exception as exc:
            ms_xas_e1_d = [float("nan"), float("nan")]

    # 8B: EDAC LEED I(V) over 50..250 eV on 14-atom Cu(001)
    cl_leed = taris.make_fcc_cluster("Cu", 3.615, 3.0, core_hole_label=None)
    # Build 4-layer slab matching cu3-style geometry
    at_slab = hemispherical_cluster(bulk("Cu", cubic=True), planes=3, emitter_plane=2)
    pos_l = at_slab.get_positions()
    cl_leed_t = taris.Cluster(symbols=["Cu"] * len(pos_l), positions_angstrom=pos_l, absorber_index=0)
    e_leed_grid = np.linspace(35.0, 275.0, 15)
    res_leed = taris.Calculator(spectroscopy="LEED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=10).calculate(
        cl_leed_t, kinetic_energy=e_leed_grid, level="2p"
    )
    e_iv = np.linspace(50.0, 250.0, 21)
    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ex_l = res_leed.export_edac(dp / "tar_leed", comp="tmatrix")
        ph_rel = str(ex_l["proto_0"].relative_to(dp))
        atom_lines = "\n".join(f"add cluster atom Cu l(A) {x:.6f} {y:.6f} {-z:.6f}" for x, y, z in pos_l)
        base_leed = f"""verbose off
cluster surface off
cluster reference-point l(A) 0 0 0
cluster Rmax l(A) 30
{atom_lines}
cluster natoms {len(pos_l)}
leed lattice l(A) 2.556 2.556 0 90
leed beam 0 0
emission energy E(eV) 50 250 21
emission angle normal
imfp inline 1 l(A) 6
lmax 10
iteration recursion
orders 1 4
muffin-tin
"""
        (dp / "nat_leed.ms").write_text(base_leed + "leed emitters\nscan leed nat_leed.out\nend\n", encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "nat_leed.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        (dp / "inj_leed.ms").write_text(
            base_leed + f"scatterer 0 {ph_rel}\nleed emitters\nscan leed inj_leed.out\nend\n", encoding="utf-8"
        )
        subprocess.run([str(EDAC_BIN), "inj_leed.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        iv_nat = _parse_edac_pd(dp / "nat_leed.out", 21, 1)
        iv_inj = _parse_edac_pd(dp / "inj_leed.out", 21, 1)

    return {
        "xas_energies_ev": [float(v) for v in e_xas],
        "xas_e1_2p_to_s_mag": [float(v) for v in e1_xas_mags[:, 0]],
        "xas_e1_2p_to_d_mag": [float(v) for v in e1_xas_mags[:, 1]],
        "xas_taris_fort55_e1_at_100ev": taris_xas_fort55_100ev,
        "xas_msspec_e1_at_100ev": ms_xas_e1_d,
        "leed_energies_ev": [float(v) for v in e_iv],
        "leed_iv_native": [float(v) for v in iv_nat],
        "leed_iv_taris": [float(v) for v in iv_inj],
        "leed_rfactors": compute_rfactors(e_iv, iv_nat, iv_inj, v0i=4.0),
    }


def _tpp2m_cu_imfp_angstrom(energies_ev: np.ndarray) -> np.ndarray:
    """Analytical Tanuma-Powell-Penn (TPP-2M) inelastic mean free path for Cu (rho=8.96, Nv=11, M=63.546, Eg=0)."""
    rho, nv, mol_wt, eg = 8.96, 11.0, 63.546, 0.0
    ep = 28.816 * math.sqrt(nv * rho / mol_wt)  # 35.89 eV free-electron plasmon parameter
    beta = -0.10 + 0.944 / math.sqrt(ep * ep + eg * eg) + 0.069 * (rho ** 0.1)
    gamma = 0.191 / math.sqrt(rho)
    u = (ep * ep) / 829.4
    c = 1.97 - 0.91 * u
    d = 53.4 - 20.8 * u
    e = np.asarray(energies_ev, dtype=np.float64)
    return e / ((ep * ep) * (beta * np.log(np.maximum(gamma * e, 1.05)) - c / e + d / (e * e)))


def run_m9_xc_and_scaling() -> dict[str, Any]:
    """M9: All 5 XC/self-energy modes vs TPP-2M IMFP + disordered cluster wall-time, Peak RSS, determinism."""
    cl13 = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    mt_ref = taris.build_muffintin(cl13, xc="hl")
    rs_int = mt_ref.rs_int
    e_grid = np.geomspace(25.0, 1200.0, 28)
    ef_ev = mt_ref.ef_tr_ry * RY_TO_EV

    xc_modes = ("xalpha_real", "dirac_hara_real", "hl_real", "dirac_hara_complex", "hl")
    xc_curves: dict[str, Any] = {}
    for xm in xc_modes:
        vre, vim, imfp_a = [], [], []
        for e_ev in e_grid:
            re_ry, im_mag_ry = taris.eval_exchange_correlation(xm, rs_int, float(e_ev) * EV_TO_RY)
            vre.append(float(re_ry * RY_TO_EV))
            vim.append(float(-im_mag_ry * RY_TO_EV))
            if im_mag_ry > 1e-9:
                k_c = np.sqrt(max(float(e_ev) + ef_ev, 5.0) * EV_TO_RY + 1j * im_mag_ry)
                lam = 0.5 / max(float(k_c.imag), 1e-12) * BOHR_TO_ANGSTROM
            else:
                lam = float("nan")
            imfp_a.append(float(lam))
        xc_curves[xm] = {"re_ev": vre, "im_ev": vim, "imfp_ang": imfp_a}

    tpp2m = _tpp2m_cu_imfp_angstrom(e_grid)

    # Disordered scaling benchmark in fresh Python subprocesses so Peak RSS (ru_maxrss) is isolated cleanly per N!
    n_targets = [10, 50, 200, 500, 1000]
    scaling_rows = []
    for n_at in n_targets:
        print(f"    M9 scaling subprocess N={n_at} (sigma=0.08 A)...", flush=True)
        code = f"""
import json, resource, time, numpy as np, sys
sys.path.insert(0, "{REPO_ROOT / 'python'}")
import taris
rng = np.random.default_rng(42)
# Build large Cu lattice and slice first N={n_at} atoms with thermal disorder sigma=0.08 A (all sites unique!)
base = taris.make_fcc_cluster("Cu", 3.615, 22.0, core_hole_label="2p")
pos = base.positions_angstrom[:{n_at}].copy()
pos[1:] += rng.normal(0.0, 0.08, size=pos[1:].shape)
holes = ["2p"] + [None] * ({n_at} - 1)
cl = taris.Cluster(symbols=["Cu"]*{n_at}, positions_angstrom=pos, absorber_index=0, core_hole_labels=holes)
t0 = time.perf_counter()
res1 = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(cl, 400.0, level="2p")
t_cold = time.perf_counter() - t0
t1 = time.perf_counter()
res2 = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12).calculate(cl, 400.0, level="2p")
t_warm = time.perf_counter() - t1
rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
det = float(np.max(np.abs(res1.tmatrix.table[0][0].t - res2.tmatrix.table[0][0].t)))
print(json.dumps({{"n": {n_at}, "n_proto": int(res1.muffintin.n_prototypes), "cold_s": t_cold, "warm_s": t_warm, "peak_rss_mb": rss_mb, "bitwise_diff": det}}))
"""
        try:
            proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True, timeout=180)
            scaling_rows.append(json.loads(proc.stdout.strip().splitlines()[-1]))
        except subprocess.TimeoutExpired:
            print(f"    M9 N={n_at} exceeded 180s timeout; stopping scaling ladder cleanly.", flush=True)
            break

    return {
        "rs_int_bohr": float(rs_int),
        "energies_ev": [float(v) for v in e_grid],
        "xc_curves": xc_curves,
        "tpp2m_cu_ang": [float(v) for v in tpp2m],
        "scaling_disordered": scaling_rows,
    }


def write_report(data: dict[str, Any], out_md: pathlib.Path) -> None:
    m1a = data["M1A_msspec_cu001_42atoms"]
    m1b = data["M1B_edac_cu001_50atoms"]
    m2 = data["M2_mscd_cu111_arpefs"]
    m3 = data["M3_cu001_1200ev"]
    m4 = data["M4_mgo_o1s"]
    m5 = data["M5_si_2p_100ev"]
    m6 = data["M6_ag_3d_400ev"]
    m7 = data["M7_w4f_and_cdad"]
    m8 = data["M8_xas_and_leed"]
    m9 = data["M9_xc_and_scaling"]

    lines = [
        "# Taris `v0.1.1` Bulletproof Validation & Cross-Code Drop-In Report",
        "",
        "## Cross-Code Drop-In Matrix (`Native` vs. `Taris` Drop-In)",
        "",
        "| Case | System & Mode | Observable | `R_P` (I) | `R_P` (chi) | `R_1` | Pearson `r` |",
        "|---|---|---|---|---|---|---|",
        f"| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`order=3`) | 1D theta (0-76) | `{m1a['rf_theta_I']['R_P']:.4f}` | `{m1a['rf_theta_chi']['R_P']:.4f}` | `{m1a['rf_theta_I']['R_1']:.4f}` | `{m1a['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`theta=45`) | 1D phi (0-90) | `{m1a['rf_phi_I']['R_P']:.4f}` | `{m1a['rf_phi_chi']['R_P']:.4f}` | `{m1a['rf_phi_I']['R_1']:.4f}` | `{m1a['rf_phi_I']['pearson_r']:.4f}` |",
        f"| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV | **2D Stereogram (20x60)** | `{m1a['rf_stereo_2d']['R_P']:.4f}` | — | `{m1a['rf_stereo_2d']['R_1']:.4f}` | `{m1a['rf_stereo_2d']['pearson_r']:.4f}` |",
        f"| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV (`cu4.ms`) | 1D theta (0-76) | `{m1b['rf_theta_I']['R_P']:.4f}` | `{m1b['rf_theta_chi']['R_P']:.4f}` | `{m1b['rf_theta_I']['R_1']:.4f}` | `{m1b['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV | **2D Stereogram (20x60)** | `{m1b['rf_stereo_2d']['R_P']:.4f}` | — | `{m1b['rf_stereo_2d']['R_1']:.4f}` | `{m1b['rf_stereo_2d']['pearson_r']:.4f}` |",
        f"| **M2 (MSCD phases only)** | `Cu(111) 3p` ARPEFS (`k=5.16..11.86`) | 1D `k`-scan | `{m2['rf_ps_only_vs_nat_I']['R_P']:.4f}` | `{m2['rf_ps_only_vs_nat_chi']['R_P']:.4f}` | `{m2['rf_ps_only_vs_nat_I']['R_1']:.4f}` | `{m2['rf_ps_only_vs_nat_chi']['pearson_r']:.4f}` (`chi`) |",
        f"| **M2 (MSCD full)** | `Cu(111) 3p` ARPEFS | 1D `k`-scan | `{m2['rf_full_vs_nat_I']['R_P']:.4f}` | `{m2['rf_full_vs_nat_chi']['R_P']:.4f}` | `{m2['rf_full_vs_nat_I']['R_1']:.4f}` | `{m2['rf_full_vs_nat_chi']['pearson_r']:.4f}` (`chi`) |",
        f"| **M3 (MsSpec)** | 42-at `Cu(001) 2p` @ **1200 eV** (`lmax=24`) | 1D theta (0-76) | `{m3['rf_theta_I']['R_P']:.4f}` | `{m3['rf_theta_chi']['R_P']:.4f}` | `{m3['rf_theta_I']['R_1']:.4f}` | `{m3['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M4 (MsSpec)** | `MgO(001) O 1s` @ 400 eV (oxide, E1+E2) | 1D theta / **2D Stereo** | `{m4['rf_theta_I']['R_P']:.4f}` / `{m4['rf_stereo_2d']['R_P']:.4f}` | `{m4['rf_theta_chi']['R_P']:.4f}` | `{m4['rf_theta_I']['R_1']:.4f}` / `{m4['rf_stereo_2d']['R_1']:.4f}` | `{m4['rf_theta_I']['pearson_r']:.4f}` / `{m4['rf_stereo_2d']['pearson_r']:.4f}` |",
        f"| **M5 (MsSpec)** | `Si(001) Si 2p` @ **100 eV** (low KE) | 1D theta (0-76) | `{m5['rf_theta_I']['R_P']:.4f}` | `{m5['rf_theta_chi']['R_P']:.4f}` | `{m5['rf_theta_I']['R_1']:.4f}` | `{m5['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M6 (MsSpec)** | `Ag(001) Ag 3d` @ 400 eV (`d -> p,f`) | 1D theta (0-76) | `{m6['rf_theta_I']['R_P']:.4f}` | `{m6['rf_theta_chi']['R_P']:.4f}` | `{m6['rf_theta_I']['R_1']:.4f}` | `{m6['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M7A (MsSpec)** | `W(001) W 4f` @ 500 eV (`f -> d,g`) | 1D theta (0-76) | `{m7['w4f_msspec']['rf_theta_I']['R_P']:.4f}` | `{m7['w4f_msspec']['rf_theta_chi']['R_P']:.4f}` | `{m7['w4f_msspec']['rf_theta_I']['R_1']:.4f}` | `{m7['w4f_msspec']['rf_theta_I']['pearson_r']:.4f}` |",
        f"| **M7B (EDAC CDAD)** | 50-at `Cu(001) 2p` (`LCP - RCP`) | Phase-sign asym `A_CDAD` | — | — | sign={m7['cdad_sign_agreement_frac']:.2f} | **`{m7['cdad_pearson_r']:.4f}`** |",
        f"| **M8 (EDAC LEED)** | 14-at `Cu(001)` (0,0) beam (`50..250 eV`) | `I(V)` curve | `{m8['leed_rfactors']['R_P']:.4f}` | — | `{m8['leed_rfactors']['R_1']:.4f}` | `{m8['leed_rfactors']['pearson_r']:.4f}` |",
    ]
    if "M10_feff6l_cu55" in data:
        m10 = data["M10_feff6l_cu55"]
        lines.append(
            f"| **M10 (FEFF6L)** | 55-at `Cu(fcc) 1s` (`21.9..1524 eV`) | Backscatter `|f(180)|` / Fwd `|f(0)|` | `{m10['rf_bwd_180deg']['R_P']:.4f}` / `{m10['rf_fwd_0deg']['R_P']:.4f}` | — | `{m10['rf_bwd_180deg']['R_1']:.4f}` / `{m10['rf_fwd_0deg']['R_1']:.4f}` | `{m10['rf_bwd_180deg']['pearson_r']:.4f}` / `{m10['rf_fwd_0deg']['pearson_r']:.4f}` |"
        )
    lines += [
        "",
        "## M2 Experimental ARPEFS Anchor (`excupk01.txt` $\\chi_{\\mathrm{exp}}$)",
        f"- `MSCD Native` vs `Exp`: `R_P(chi) = {m2['rf_nat_vs_exp_chi']['R_P']:.4f}`, `r = {m2['rf_nat_vs_exp_chi']['pearson_r']:.4f}`",
        f"- `MSCD + Taris Phases` vs `Exp`: `R_P(chi) = {m2['rf_ps_only_vs_exp_chi']['R_P']:.4f}`, `r = {m2['rf_ps_only_vs_exp_chi']['pearson_r']:.4f}`",
        f"- `MSCD + Taris Full` vs `Exp`: `R_P(chi) = {m2['rf_full_vs_exp_chi']['R_P']:.4f}`, `r = {m2['rf_full_vs_exp_chi']['pearson_r']:.4f}`",
        "",
        "## M9 Thermally Disordered Cluster Scaling & Peak Host RSS (`400 eV`)",
        "",
        "| `N` Atoms | Unique Prototypes | Cold Wall Time (s) | Warm Wall Time (s) | Peak RSS (MB) | Determinism max |dt| |",
        "|---|---|---|---|---|---|",
    ]
    for row in m9["scaling_disordered"]:
        lines.append(
            f"| `{row['n']}` | `{row['n_proto']}` | `{row['cold_s']:.3f}` | `{row['warm_s']:.3f}` | `{row['peak_rss_mb']:.1f}` | `{row['bitwise_diff']:.2e}` |"
        )
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    th_1d = np.linspace(0.0, 76.0, 39)
    ph_1d = np.linspace(0.0, 90.0, 31)
    st_th = np.linspace(0.0, 76.0, 20)
    st_ph = np.linspace(0.0, 354.0, 60)

    print("[1/9] Running M1A: MsSpec 42-atom Cu(001) 3-way ablation + 2D stereogram...", flush=True)
    cl_cu = hemispherical_cluster(bulk("Cu", cubic=True), planes=4, emitter_plane=3)
    cl_cu.absorber = int(np.argmin(np.sum(cl_cu.get_positions()**2, axis=1)))
    m1a = _run_msspec_ablation(
        cl_cu, level="2p", e_kin=300.0, lmax=12, order=3,
        theta_1d=th_1d, phi_1d=ph_1d, stereo_theta=st_th, stereo_phi=st_ph, do_3way=True,
    )

    print("[2/9] Running M1B: EDAC 50-atom Cu(001) 3-way ablation + 2D stereogram...", flush=True)
    m1b = run_m1b_edac_cu4_50atoms()

    print("[3/9] Running M2: MSCD Cu(111)-3p ARPEFS vs Experiment (excupk01.txt)...", flush=True)
    m2 = run_m2_mscd_vs_experiment()

    print("[4/9] Running M3: Cu(001) High-KE 1200 eV (lmax=24)...", flush=True)
    m3 = _run_msspec_ablation(cl_cu, level="2p", e_kin=1200.0, lmax=24, order=3, theta_1d=th_1d)

    print("[5/9] Running M4: MgO(001) O 1s @ 400 eV + 2D stereogram...", flush=True)
    m4 = run_m4_mgo_o1s()

    print("[6/9] Running M5 & M6: Si(001) 2p @ 100 eV and Ag(001) 3d @ 400 eV...", flush=True)
    cl_si = make_slab_hemisphere(bulk("Si", "diamond", a=5.431, cubic=True), "Si", radius=6.8, z_max=5.8)
    m5 = _run_msspec_ablation(cl_si, level="2p", e_kin=100.0, lmax=10, order=3, theta_1d=th_1d)

    cl_ag = make_slab_hemisphere(bulk("Ag", cubic=True), "Ag", radius=6.2, z_max=4.6)
    m6 = _run_msspec_ablation(cl_ag, level="3d", e_kin=400.0, lmax=14, order=3, theta_1d=th_1d)

    print("[7/9] Running M7: W(001) W 4f (NR/SR/SO) + EDAC CDAD LCP/RCP...", flush=True)
    m7 = run_m7_w4f_and_cdad()

    print("[8/9] Running M8: Cu XAS & EDAC LEED I(V)...", flush=True)
    m8 = run_m8_xas_and_leed()

    print("[9/9] Running M9: 5 XC modes + TPP-2M IMFP + N=10..1000 scaling & RSS...", flush=True)
    m9 = run_m9_xc_and_scaling()

    m10 = None
    feff_bin = next(
        (p for p in [
            REPO_ROOT / "build_repro" / "upstream_bins" / "feff6l_O3",
            REPO_ROOT / "build_repro" / "feff6l",
            REPO_ROOT / "build" / "feff6l",
        ] if p.exists()),
        REPO_ROOT / "build" / "feff6l",
    )
    if feff_bin.exists():
        print("[10/10] Running M10: FEFF6L 55-atom Cu(fcc) parity benchmark...", flush=True)
        subprocess.run([sys.executable, str(REPO_ROOT / "benchmarks" / "run_feff6l_benchmark.py")], check=True)
        m10 = json.loads((REPO_ROOT / "benchmarks" / "feff6l_benchmark_results.json").read_text(encoding="utf-8"))

    results = {
        "taris_version": taris.__version__,
        "M1A_msspec_cu001_42atoms": m1a,
        "M1B_edac_cu001_50atoms": m1b,
        "M2_mscd_cu111_arpefs": m2,
        "M3_cu001_1200ev": m3,
        "M4_mgo_o1s": m4,
        "M5_si_2p_100ev": m5,
        "M6_ag_3d_400ev": m6,
        "M7_w4f_and_cdad": m7,
        "M8_xas_and_leed": m8,
        "M9_xc_and_scaling": m9,
    }
    if m10 is not None:
        results["M10_feff6l_cu55"] = m10
    json_path = REPO_ROOT / "benchmarks" / "v011_bulletproof_results.json"
    pub_json = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "v011_bulletproof_results.json"
    md_path = REPO_ROOT / "benchmarks" / "v011_bulletproof_report.md"
    json_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    if pub_json.parent.exists():
        pub_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    write_report(results, md_path)
    print("\n" + md_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
