#!/usr/bin/env python3
"""Out-of-sample split-energy validation & zero-empty-sphere nuisance-parameter ablation
on Mode-B Empty-Sphere Optimization (GaAs XANES, ZnS XANES, Si EELS, Diamond C EELS, Cu(111) ARPEFS)."""

from __future__ import annotations

import json
import pathlib
import shutil
import subprocess
import sys
import tempfile
from typing import Any

import numpy as np
from ase.build import bulk

ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit")
OUT_DIR = ROOT / "audit_deliverables" / "repro_r1"
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "benchmarks"))

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV  # noqa: E402
import run_v014_diamond_zincblende_xanes_eels as dz_mod  # noqa: E402
import run_v014_empty_spheres_study as es_mod  # noqa: E402


def eval_xanes_fixed_align(
    exp_e: np.ndarray,
    exp_mu: np.ndarray,
    e_kin: np.ndarray,
    mu_sim: np.ndarray,
    *,
    e_edge_fixed: float,
    scale_fixed: float,
    eval_win_abs: tuple[float, float],
) -> dict[str, float]:
    """Evaluate R_P and Pearson r on an out-of-sample energy window using FROZEN e_edge and scale from training!"""
    e_lo = max(float(exp_e[0]), eval_win_abs[0])
    e_hi = min(float(exp_e[-1]), eval_win_abs[1])
    grid = np.linspace(e_lo, e_hi, 80)
    ref_g = np.interp(grid, exp_e, exp_mu)
    e_abs = e_edge_fixed + e_kin
    sim_g = np.interp(grid, e_abs, mu_sim, left=0.0, right=mu_sim[-1]) * scale_fixed

    # Compute R_P WITHOUT re-fitting scale on the test window!
    a = ref_g
    bs = sim_g
    v0i = 3.5
    dya = np.gradient(a, grid) / np.maximum(np.abs(a), 0.05)
    dyb = np.gradient(bs, grid) / np.maximum(np.abs(bs), 0.05)
    ya = dya / (1.0 + (dya * v0i) ** 2)
    yb = dyb / (1.0 + (dyb * v0i) ** 2)
    rp_frozen = float(np.sum((ya - yb) ** 2) / max(float(np.sum(ya * ya + yb * yb)), 1e-30))
    r2_frozen = float(np.sum((a - bs) ** 2) / max(float(np.sum(a * a)), 1e-30))
    corr = float(np.corrcoef(a, bs)[0, 1]) if np.std(a) > 0 and np.std(bs) > 0 else 0.0
    # Also compute refitted-scale R_P for reference
    rf_rescaled = dz_mod.compute_rfactors(grid, ref_g, sim_g, v0i=3.5)
    return {
        "R_P_frozen": rp_frozen,
        "R_2_frozen": r2_frozen,
        "R_P_rescaled": float(rf_rescaled["R_P"]),
        "pearson_r": corr,
    }


def fit_align_on_window(
    exp_e: np.ndarray,
    exp_mu: np.ndarray,
    e_kin: np.ndarray,
    mu_sim: np.ndarray,
    *,
    e0_guess: float,
    rel_win: tuple[float, float],
    e_shift_bounds: tuple[float, float] = (-9.0, 9.0),
) -> dict[str, Any]:
    shifts = np.linspace(e_shift_bounds[0], e_shift_bounds[1], 73)
    e_lo = max(float(exp_e[0]), e0_guess + rel_win[0])
    e_hi = min(float(exp_e[-1]), e0_guess + rel_win[1])
    grid = np.linspace(e_lo, e_hi, 80)
    ref_g = np.interp(grid, exp_e, exp_mu)
    best_score = 1e18
    best: dict[str, Any] = {}
    for sh in shifts:
        e_edge = e0_guess + float(sh)
        e_abs = e_edge + e_kin
        sim_g = np.interp(grid, e_abs, mu_sim, left=0.0, right=mu_sim[-1])
        rf = dz_mod.compute_rfactors(grid, ref_g, sim_g, v0i=3.5)
        loss = rf["R_P"] + 0.5 * rf["R_2"]
        if loss < best_score:
            best_score = loss
            best = {
                "e_edge_ev": e_edge,
                "shift_ev": float(sh),
                "scale": float(rf["scale"]),
                "R_P": float(rf["R_P"]),
                "R_2": float(rf["R_2"]),
                "pearson_r": float(rf["pearson_r"]),
            }
    return best


def audit_xanes_eels_cases() -> dict[str, Any]:
    solver = dz_mod.ExactKKRSolver(lmax=3)
    exp_dir = ROOT / "benchmarks" / "expdata_open"

    ec_raw, yc_raw = dz_mod.parse_msa(exp_dir / "diamond_C_K_eelsdb21541.msa")
    ec, mc, e0_c = dz_mod.normalize_spectrum(ec_raw, yc_raw, pre_win=(266.0, 281.0), post_win=(340.0, 366.0), eels_powerlaw=True)

    esi_raw, ysi_raw = dz_mod.parse_msa(exp_dir / "si_Si_K_eelsdb22050.msa")
    esi_m = ysi_raw > 0
    esi, msi, e0_si = dz_mod.normalize_spectrum(esi_raw[esi_m], ysi_raw[esi_m], pre_win=(1760.0, 1815.0), post_win=(1925.0, 2000.0), flat_pre=True)

    ega_raw, yga_raw = dz_mod.parse_xdi(exp_dir / "gaas_As_K_xaslib32.xdi")
    ega, mga, e0_ga = dz_mod.normalize_spectrum(ega_raw, yga_raw, pre_win=(11680.0, 11845.0), post_win=(11955.0, 12150.0))

    ezn_raw, yzn_raw = dz_mod.parse_xdi(exp_dir / "zns_Zn_K_xaslib265.xdi")
    ezn, mzn, e0_zn = dz_mod.normalize_spectrum(ezn_raw, yzn_raw, pre_win=(9480.0, 9635.0), post_win=(9745.0, 9950.0))

    specs = [
        ("diamond_c", "C", "diamond", 3.567, 3.95, "C", ec, mc, e0_c, (2.0, 56.0), (2.0, 29.0), (29.0, 56.0), np.linspace(2.5, 62.0, 24), 0.8, 0.8),
        ("diamond_si", "Si", "diamond", 5.431, 6.0, "Si", esi, msi, e0_si, (2.0, 64.0), (2.0, 33.0), (33.0, 64.0), np.linspace(2.5, 70.0, 24), 0.9, 0.9),
        ("zb_gaas", "GaAs", "zincblende", 5.653, 6.2, "As", ega, mga, e0_ga, (2.0, 64.0), (2.0, 33.0), (33.0, 64.0), np.linspace(2.5, 70.0, 24), 1.8, 1.0),
        ("zb_zns", "ZnS", "zincblende", 5.409, 6.0, "Zn", ezn, mzn, e0_zn, (2.0, 64.0), (2.0, 33.0), (33.0, 64.0), np.linspace(2.5, 70.0, 24), 1.7, 1.0),
    ]

    out: dict[str, Any] = {}
    for key, elem, cryst, a_ang, rad, abs_sym, exp_e, exp_mu, e0, full_w, low_w, high_w, e_kin, gfwhm, sgauss in specs:
        print(f"[Leakage Audit] {key} ...", flush=True)
        b = bulk(elem, cryst, a=a_ang, cubic=True)
        cl_base = taris.surface.carve_surface_cluster(
            b.repeat((3, 3, 3)), radius=rad, shape="sphere", absorber="bulk",
            absorber_symbol=abs_sym, core_hole="1s", as_cluster=True,
        )

        def _sim_mu(cl: taris.Cluster, v0_sh: float, eg: np.ndarray) -> np.ndarray:
            r = taris.Calculator(
                spectroscopy="XAS", xc="hl", relativity="sr",
                lmax_mode="imposed", imposed_lmax=3, v0_shift_ev=v0_sh,
            ).calculate(cl, kinetic_energy=eg, level="1s")
            ldos = solver.solve_fms_ldos(cl.positions_angstrom, r)
            return dz_mod.lorentz_gauss_broaden(eg, np.maximum(ldos[:, 1], 0.05), gamma_fwhm=gfwhm, sigma_gauss=sgauss)

        mu_no = _sim_mu(cl_base, 0.0, e_kin)

        # Mode A (zero experimental feedback)
        bo_a = taris.optimize_empty_spheres(cl_base, level="1s", max_empty_spheres=16, n_init=6, n_iter=8, xc="hl")
        mu_a = _sim_mu(bo_a.best_cluster, 0.0, e_kin)

        e_coarse = np.linspace(float(e_kin[0]), float(e_kin[-1]), 8)

        # Ablation 1: ZERO-Empty-Sphere Nuisance Control (max_empty_spheres=0! Only tuning at_overlap + v0_shift_ev + e_edge!)
        def _cb_full(win: tuple[float, float]):
            def _f(aug_cl: taris.Cluster, _p: dict[str, float], res_t: taris.TarisResult) -> float:
                ldos_c = solver.solve_fms_ldos(aug_cl.positions_angstrom, res_t)
                mu_c = dz_mod.lorentz_gauss_broaden(e_coarse, np.maximum(ldos_c[:, 1], 0.05), gamma_fwhm=gfwhm, sigma_gauss=sgauss)
                b_fit = fit_align_on_window(exp_e, exp_mu, e_coarse, mu_c, e0_guess=e0, rel_win=win)
                return float(b_fit["R_P"] + 0.35 * b_fit["R_2"])
            return _f

        bo_nuis_0es = taris.optimize_empty_spheres(
            cl_base, spectroscopy="XAS", level="1s", energies_ev=e_coarse,
            bounds={"r_min": (5.0, 6.0), "es_overlap": (0.0, 0.01), "at_overlap": (0.0, 0.16), "v0_shift_ev": (-5.0, 5.0)},
            max_empty_spheres=0, n_init=3, n_iter=4, xc="hl", callback=_cb_full(full_w),
        )
        mu_nuis = _sim_mu(bo_nuis_0es.best_cluster, float(bo_nuis_0es.best_params["v0_shift_ev"]), e_kin)
        fit_nuis_full = fit_align_on_window(exp_e, exp_mu, e_kin, mu_nuis, e0_guess=e0, rel_win=full_w)

        # Ablation 2: Out-of-sample Split 1 (Train on low energy [2..mid], Test out-of-sample on high energy [mid..64])
        bo_train_low = taris.optimize_empty_spheres(
            cl_base, spectroscopy="XAS", level="1s", energies_ev=e_coarse,
            bounds={"v0_shift_ev": (-5.0, 5.0)}, max_empty_spheres=16, n_init=3, n_iter=4, xc="hl",
            callback=_cb_full(low_w),
        )
        mu_b_low = _sim_mu(bo_train_low.best_cluster, float(bo_train_low.best_params["v0_shift_ev"]), e_kin)

        # Compare No-ES, Mode A, and Mode B (trained on low_w) evaluated out-of-sample on high_w
        no_low_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_no, e0_guess=e0, rel_win=low_w)
        no_high_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_no,
            e_edge_fixed=no_low_fit["e_edge_ev"], scale_fixed=no_low_fit["scale"],
            eval_win_abs=(e0 + high_w[0], e0 + high_w[1]),
        )

        a_low_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_a, e0_guess=e0, rel_win=low_w)
        a_high_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_a,
            e_edge_fixed=a_low_fit["e_edge_ev"], scale_fixed=a_low_fit["scale"],
            eval_win_abs=(e0 + high_w[0], e0 + high_w[1]),
        )

        b_low_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_b_low, e0_guess=e0, rel_win=low_w)
        b_high_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_b_low,
            e_edge_fixed=b_low_fit["e_edge_ev"], scale_fixed=b_low_fit["scale"],
            eval_win_abs=(e0 + high_w[0], e0 + high_w[1]),
        )

        # Ablation 3: Out-of-sample Split 2 (Train on high energy [mid..64], Test out-of-sample on low energy [2..mid])
        bo_train_high = taris.optimize_empty_spheres(
            cl_base, spectroscopy="XAS", level="1s", energies_ev=e_coarse,
            bounds={"v0_shift_ev": (-5.0, 5.0)}, max_empty_spheres=16, n_init=3, n_iter=4, xc="hl",
            callback=_cb_full(high_w),
        )
        mu_b_high = _sim_mu(bo_train_high.best_cluster, float(bo_train_high.best_params["v0_shift_ev"]), e_kin)

        no_high_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_no, e0_guess=e0, rel_win=high_w)
        no_low_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_no,
            e_edge_fixed=no_high_fit["e_edge_ev"], scale_fixed=no_high_fit["scale"],
            eval_win_abs=(e0 + low_w[0], e0 + low_w[1]),
        )

        a_high_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_a, e0_guess=e0, rel_win=high_w)
        a_low_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_a,
            e_edge_fixed=a_high_fit["e_edge_ev"], scale_fixed=a_high_fit["scale"],
            eval_win_abs=(e0 + low_w[0], e0 + low_w[1]),
        )

        b_high_fit = fit_align_on_window(exp_e, exp_mu, e_kin, mu_b_high, e0_guess=e0, rel_win=high_w)
        b_low_oos = eval_xanes_fixed_align(
            exp_e, exp_mu, e_kin, mu_b_high,
            e_edge_fixed=b_high_fit["e_edge_ev"], scale_fixed=b_high_fit["scale"],
            eval_win_abs=(e0 + low_w[0], e0 + low_w[1]),
        )

        out[key] = {
            "in_sample_full_window": {
                "no_es": fit_align_on_window(exp_e, exp_mu, e_kin, mu_no, e0_guess=e0, rel_win=full_w),
                "mode_a_16es_zero_exp_fit_in_bo": fit_align_on_window(exp_e, exp_mu, e_kin, mu_a, e0_guess=e0, rel_win=full_w),
                "nuisance_only_0_empty_spheres": {
                    "n_es": int(np.sum(bo_nuis_0es.best_cluster.atomic_numbers == 0)),
                    "params": bo_nuis_0es.best_params,
                    **fit_nuis_full,
                },
            },
            "split1_train_low_test_high": {
                "train_win_rel_ev": low_w,
                "test_win_rel_ev": high_w,
                "mode_b_n_es": int(np.sum(bo_train_low.best_cluster.atomic_numbers == 0)),
                "mode_b_params": bo_train_low.best_params,
                "train_R_P": {"no_es": no_low_fit["R_P"], "mode_a": a_low_fit["R_P"], "mode_b": b_low_fit["R_P"]},
                "test_oos_frozen": {"no_es": no_high_oos, "mode_a": a_high_oos, "mode_b": b_high_oos},
            },
            "split2_train_high_test_low": {
                "train_win_rel_ev": high_w,
                "test_win_rel_ev": low_w,
                "mode_b_n_es": int(np.sum(bo_train_high.best_cluster.atomic_numbers == 0)),
                "mode_b_params": bo_train_high.best_params,
                "train_R_P": {"no_es": no_high_fit["R_P"], "mode_a": a_high_fit["R_P"], "mode_b": b_high_fit["R_P"]},
                "test_oos_frozen": {"no_es": no_low_oos, "mode_a": a_low_oos, "mode_b": b_low_oos},
            },
        }
        print(f"  {key}: 0-ES nuisance R_P={fit_nuis_full['R_P']:.4f} | Split1 OOS high R_P: NoES={no_high_oos['R_P_frozen']:.4f}, ModeA={a_high_oos['R_P_frozen']:.4f}, ModeB={b_high_oos['R_P_frozen']:.4f} | Split2 OOS low R_P: NoES={no_low_oos['R_P_frozen']:.4f}, ModeA={a_low_oos['R_P_frozen']:.4f}, ModeB={b_low_oos['R_P_frozen']:.4f}", flush=True)

    return out


def audit_cu_arpefs_split_k() -> dict[str, Any]:
    print("[Leakage Audit] Cu(111) 3p ARPEFS split-k validation ...", flush=True)
    cl = taris.make_fcc_cluster("Cu", 3.62, 3.65, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 26)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    mscd_root = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/thirdparty/mscd")
    mscd_bin = mscd_root / "build" / "mscd"

    def _run_mscd_cu(res_t: taris.TarisResult | None, v0_inner: float | None = None):
        with tempfile.TemporaryDirectory() as d:
            dp = pathlib.Path(d)
            (dp / "input").mkdir()
            (dp / "caldata").mkdir()
            in_txt = (mscd_root / "input" / "incupk01.txt").read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n")
            if v0_inner is not None:
                in_txt = in_txt.replace("7.5\t350.0\t80.0\t0.01", f"{v0_inner:.3f}\t350.0\t80.0\t0.01")
            (dp / "input" / "incupk01.txt").write_text(in_txt, encoding="utf-8")
            for src_rel in ("phase/pscu.txt", "radma/rmcu3p.txt", "expdata/excupk01.txt"):
                (dp / pathlib.Path(src_rel).name).write_text(
                    (mscd_root / src_rel).read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"),
                    encoding="utf-8",
                )
            if res_t is not None:
                ex_mc = res_t.export_mscd(dp / "tar")
                abs_p = int(res_t.muffintin.atom_to_proto[res_t.cluster.absorber_index])
                sc_p = next((ip for ip in range(res_t.muffintin.n_prototypes) if ip != abs_p and res_t.muffintin.prototypes[ip].z > 0), abs_p)
                shutil.copy(ex_mc[f"ps_{sc_p}"], dp / "pscu.txt")
                shutil.copy(ex_mc["radma"], dp / "rmcu3p.txt")
            subprocess.run([str(mscd_bin), "input/incupk01.txt"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return es_mod._parse_mscd_cupk(dp / "pecupk01.txt")

    k_nat, chi_nat, chi_exp = _run_mscd_cu(None)
    res_def = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15).calculate(cl, e_grid_ev, level="3p")
    _, chi_def, _ = _run_mscd_cu(res_def)

    mid = len(k_nat) // 2
    # Train on first half of k-grid, test on second half
    def _cb_low(aug_cl: taris.Cluster, params: dict[str, float], res_t: taris.TarisResult) -> float:
        kc, chic, chie = _run_mscd_cu(res_t, v0_inner=7.5 + params.get("v0_shift_ev", 0.0))
        return float(es_mod.compute_rfactors(kc[:mid], chie[:mid], chic[:mid], v0i=0.20)["R_P"])

    bo_low = taris.optimize_empty_spheres(
        cl, level="3p", energies_ev=e_grid_ev,
        bounds={"r_min": (0.8, 1.3), "es_overlap": (0.0, 0.05), "at_overlap": (0.0, 0.14), "v0_shift_ev": (-4.0, 4.0)},
        n_init=5, n_iter=8, callback=_cb_low,
    )
    res_bo_low = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15,
        v0_shift_ev=bo_low.best_params.get("v0_shift_ev", 0.0),
    ).calculate(bo_low.best_cluster, e_grid_ev, level="3p")
    _, chi_bo_low, _ = _run_mscd_cu(res_bo_low, v0_inner=7.5 + bo_low.best_params.get("v0_shift_ev", 0.0))

    # Train on second half of k-grid, test on first half
    def _cb_high(aug_cl: taris.Cluster, params: dict[str, float], res_t: taris.TarisResult) -> float:
        kc, chic, chie = _run_mscd_cu(res_t, v0_inner=7.5 + params.get("v0_shift_ev", 0.0))
        return float(es_mod.compute_rfactors(kc[mid:], chie[mid:], chic[mid:], v0i=0.20)["R_P"])

    bo_high = taris.optimize_empty_spheres(
        cl, level="3p", energies_ev=e_grid_ev,
        bounds={"r_min": (0.8, 1.3), "es_overlap": (0.0, 0.05), "at_overlap": (0.0, 0.14), "v0_shift_ev": (-4.0, 4.0)},
        n_init=5, n_iter=8, callback=_cb_high,
    )
    res_bo_high = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=15,
        v0_shift_ev=bo_high.best_params.get("v0_shift_ev", 0.0),
    ).calculate(bo_high.best_cluster, e_grid_ev, level="3p")
    _, chi_bo_high, _ = _run_mscd_cu(res_bo_high, v0_inner=7.5 + bo_high.best_params.get("v0_shift_ev", 0.0))

    return {
        "n_k_points_total": int(len(k_nat)),
        "k_range_low": [float(k_nat[0]), float(k_nat[mid - 1])],
        "k_range_high": [float(k_nat[mid]), float(k_nat[-1])],
        "split1_train_lowk_test_highk": {
            "n_es_placed": int(np.sum(bo_low.best_cluster.atomic_numbers == 0)),
            "best_params": bo_low.best_params,
            "train_lowk_def": es_mod.compute_rfactors(k_nat[:mid], chi_exp[:mid], chi_def[:mid], v0i=0.20),
            "train_lowk_bo": es_mod.compute_rfactors(k_nat[:mid], chi_exp[:mid], chi_bo_low[:mid], v0i=0.20),
            "test_highk_def": es_mod.compute_rfactors(k_nat[mid:], chi_exp[mid:], chi_def[mid:], v0i=0.20),
            "test_highk_bo": es_mod.compute_rfactors(k_nat[mid:], chi_exp[mid:], chi_bo_low[mid:], v0i=0.20),
        },
        "split2_train_highk_test_lowk": {
            "n_es_placed": int(np.sum(bo_high.best_cluster.atomic_numbers == 0)),
            "best_params": bo_high.best_params,
            "train_highk_def": es_mod.compute_rfactors(k_nat[mid:], chi_exp[mid:], chi_def[mid:], v0i=0.20),
            "train_highk_bo": es_mod.compute_rfactors(k_nat[mid:], chi_exp[mid:], chi_bo_high[mid:], v0i=0.20),
            "test_lowk_def": es_mod.compute_rfactors(k_nat[:mid], chi_exp[:mid], chi_def[:mid], v0i=0.20),
            "test_lowk_bo": es_mod.compute_rfactors(k_nat[:mid], chi_exp[:mid], chi_bo_high[:mid], v0i=0.20),
        },
    }


def main() -> None:
    res = {
        "xanes_eels_leakage_and_ablation": audit_xanes_eels_cases(),
        "cu_arpefs_split_k": audit_cu_arpefs_split_k(),
    }
    out_p = OUT_DIR / "mode_b_leakage_audit.json"
    out_p.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("Saved Mode-B leakage audit to", out_p)


if __name__ == "__main__":
    main()
