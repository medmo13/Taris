"""Tier 0 Exact Analytical & Method-of-Manufactured-Solutions (MMS) Oracles for Taris."""

from __future__ import annotations

import json
import math
import pathlib
import sys
from typing import Any

import mpmath as mp
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "python") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402
from taris.constants import EV_TO_RY, FINE_STRUCTURE, RY_TO_EV, SPEED_OF_LIGHT_AU  # noqa: E402

mp.mp.dps = 35


def _mp_sph_jy(l: int, z: complex) -> tuple[complex, complex, complex, complex]:
    """Independent arbitrary-precision spherical Bessel j_l, y_l and derivatives via mpmath."""
    zm = mp.mpc(z.real, z.imag)
    nu = mp.mpf(l) + mp.mpf("0.5")
    pref = mp.sqrt(mp.pi / (2 * zm))
    j_val = pref * mp.besselj(nu, zm)
    y_val = pref * mp.bessely(nu, zm)
    jp = pref * mp.besselj(nu + 1, zm)
    yp = pref * mp.bessely(nu + 1, zm)
    dj_val = (mp.mpf(l) / zm) * j_val - jp
    dy_val = (mp.mpf(l) / zm) * y_val - yp
    return complex(j_val), complex(y_val), complex(dj_val), complex(dy_val)


def oracle_1_complex_optical_square_well() -> dict[str, Any]:
    """Oracle 1: Complex optical square well V = -V0 - i*W0 against exact complex Bessel matching."""
    v0_ry = 2.6
    w0_ry = 0.55
    r_mt = 2.4
    nr = 6000
    r0 = 1e-4
    r_grid = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
    v_re = np.full(nr, -v0_ry, dtype=np.float64)
    v_im = np.full(nr, w0_ry, dtype=np.float64)

    energies_ev = np.array([50.0, 150.0, 400.0, 800.0, 1000.0])
    lmax = 15
    max_t_err = 0.0
    max_sigma_rel_err = 0.0
    max_s_norm = 0.0
    per_energy: list[dict[str, Any]] = []

    for e_ev in energies_ev:
        e_ry = float(e_ev) * EV_TO_RY
        out = taris.solve_custom_continuum(
            r_grid,
            v_re,
            r_mt_bohr=r_mt,
            v_im_mag_ry=v_im,
            e_tot_ry=e_ry,
            v0_re_ry=0.0,
            v0_im_mag_ry=0.0,
            z_cusp=0,
            relativity="nr",
            lmax=lmax,
        )
        t_num = out["t"]
        k_ext = complex(math.sqrt(e_ry), 0.0)
        q_in = complex(mp.sqrt(mp.mpc(e_ry + v0_ry, w0_ry)))

        t_exact = np.empty(lmax + 1, dtype=np.complex128)
        for l in range(lmax + 1):
            j_e, y_e, dj_e, dy_e = _mp_sph_jy(l, k_ext * r_mt)
            j_i, _, dj_i, _ = _mp_sph_jy(l, q_in * r_mt)
            num = k_ext * dj_e * j_i - q_in * dj_i * j_e
            den = k_ext * dy_e * j_i - q_in * dj_i * y_e
            tan_d = num / den
            t_exact[l] = tan_d / (1.0 - 1j * tan_d)

        s_num = 1.0 + 2j * t_num
        s_ex = 1.0 + 2j * t_exact
        l_weights = 2.0 * np.arange(lmax + 1) + 1.0
        sigma_abs_num = (math.pi / e_ry) * float(np.sum(l_weights * (1.0 - np.abs(s_num) ** 2)))
        sigma_abs_ex = (math.pi / e_ry) * float(np.sum(l_weights * (1.0 - np.abs(s_ex) ** 2)))
        sigma_rel = abs(sigma_abs_num - sigma_abs_ex) / max(abs(sigma_abs_ex), 1e-30)

        t_err = float(np.max(np.abs(t_num - t_exact)))
        s_max = float(np.max(np.abs(s_num)))
        max_t_err = max(max_t_err, t_err)
        max_sigma_rel_err = max(max_sigma_rel_err, sigma_rel)
        max_s_norm = max(max_s_norm, s_max)
        per_energy.append({
            "energy_ev": float(e_ev),
            "max_abs_t_err": t_err,
            "sigma_abs_num": sigma_abs_num,
            "sigma_abs_exact": sigma_abs_ex,
            "sigma_abs_rel_err": sigma_rel,
            "max_s_abs": s_max,
            "t_num_real": [float(v) for v in t_num.real],
            "t_num_imag": [float(v) for v in t_num.imag],
            "t_exact_real": [float(v) for v in t_exact.real],
            "t_exact_imag": [float(v) for v in t_exact.imag],
        })

    return {
        "name": "Complex Optical Spherical Square Well",
        "max_abs_t_err": max_t_err,
        "max_sigma_abs_rel_err": max_sigma_rel_err,
        "siegel_passivity_max_abs_S": max_s_norm,
        "passed": bool(max_t_err < 1e-7 and max_sigma_rel_err < 1e-7 and max_s_norm < 1.0),
        "per_energy": per_energy,
    }


def oracle_2_dirac_relativistic_square_well() -> dict[str, Any]:
    """Oracle 2: Exact relativistic Dirac spherical square well (kappa = -(l+1) and +l)."""
    v_well_ry = -100.0
    r_mt = 2.0
    nr = 6000
    r0 = 1e-4
    r_grid = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
    v_re = np.full(nr, v_well_ry, dtype=np.float64)

    e_ev = 200.0
    e_ry = e_ev * EV_TO_RY
    e_ha = 0.5 * e_ry
    v_ha = 0.5 * v_well_ry
    c_au = SPEED_OF_LIGHT_AU
    lmax = 8

    out_so = taris.solve_custom_continuum(
        r_grid, v_re, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="so", lmax=lmax
    )
    out_nr = taris.solve_custom_continuum(
        r_grid, v_re, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="nr", lmax=lmax
    )
    out_sr = taris.solve_custom_continuum(
        r_grid, v_re, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="sr", lmax=lmax
    )

    de_ext = e_ha
    de_in = e_ha - v_ha
    k_ext = math.sqrt(de_ext * (de_ext + 2.0 * c_au * c_au)) / c_au
    q_in = math.sqrt(de_in * (de_in + 2.0 * c_au * c_au)) / c_au
    two_c_ext = 2.0 * c_au + de_ext / c_au
    two_c_in = 2.0 * c_au + de_in / c_au

    t_plus_ex = np.zeros(lmax + 1, dtype=np.complex128)
    t_minus_ex = np.zeros(lmax + 1, dtype=np.complex128)
    so_split_ex = np.zeros(lmax + 1, dtype=np.float64)
    so_split_num = np.zeros(lmax + 1, dtype=np.float64)

    for l in range(lmax + 1):
        j_e, y_e, dj_e, dy_e = _mp_sph_jy(l, complex(k_ext * r_mt, 0.0))
        kap_p = -(l + 1)
        j_in_l, _, _, _ = _mp_sph_jy(l, complex(q_in * r_mt, 0.0))
        j_in_lp1, _, _, _ = _mp_sph_jy(l + 1, complex(q_in * r_mt, 0.0))
        q_over_p_p = (-q_in / two_c_in) * (j_in_lp1.real / j_in_l.real)
        log_d_p = (-kap_p - 1.0) / r_mt + two_c_ext * q_over_p_p
        tan_p = (k_ext * dj_e.real - log_d_p * j_e.real) / (k_ext * dy_e.real - log_d_p * y_e.real)
        t_plus_ex[l] = tan_p / (1.0 - 1j * tan_p)

        if l >= 1:
            kap_m = l
            j_in_lm1, _, _, _ = _mp_sph_jy(l - 1, complex(q_in * r_mt, 0.0))
            q_over_p_m = (q_in / two_c_in) * (j_in_lm1.real / j_in_l.real)
            log_d_m = (-kap_m - 1.0) / r_mt + two_c_ext * q_over_p_m
            tan_m = (k_ext * dj_e.real - log_d_m * j_e.real) / (k_ext * dy_e.real - log_d_m * y_e.real)
            t_minus_ex[l] = tan_m / (1.0 - 1j * tan_m)

            d_p_ex = 0.5 * math.atan2((1.0 + 2j * t_plus_ex[l]).imag, (1.0 + 2j * t_plus_ex[l]).real)
            d_m_ex = 0.5 * math.atan2((1.0 + 2j * t_minus_ex[l]).imag, (1.0 + 2j * t_minus_ex[l]).real)
            so_split_ex[l] = float(np.angle(np.exp(1j * (d_p_ex - d_m_ex))))
            so_split_num[l] = float(np.angle(np.exp(1j * (out_so["delta"][l].real - out_so["delta_minus"][l].real))))

    err_plus = float(np.max(np.abs(out_so["t"] - t_plus_ex)))
    err_minus = float(np.max(np.abs(out_so["t_minus"][1:] - t_minus_ex[1:])))
    sr_vs_nr = float(np.max(np.abs(out_sr["t"] - out_nr["t"])))
    so_vs_sr_l0 = float(abs(out_so["t"][0] - out_sr["t"][0]))

    return {
        "name": "Exact Relativistic Dirac Spherical Square Well",
        "v_well_ry": v_well_ry,
        "energy_ev": e_ev,
        "lmax": lmax,
        "max_abs_t_plus_err": err_plus,
        "max_abs_t_minus_err": err_minus,
        "sr_vs_nr_relativistic_shift": sr_vs_nr,
        "so_vs_sr_l0_diff": so_vs_sr_l0,
        "max_so_split_err_rad": float(np.max(np.abs(so_split_num[1:] - so_split_ex[1:]))),
        "l_vals": list(range(lmax + 1)),
        "so_split_num_rad": [float(v) for v in so_split_num],
        "so_split_exact_rad": [float(v) for v in so_split_ex],
        "t_plus_err_per_l": [float(v) for v in np.abs(out_so["t"] - t_plus_ex)],
        "t_minus_err_per_l": [0.0] + [float(v) for v in np.abs(out_so["t_minus"][1:] - t_minus_ex[1:])],
        "passed": bool(err_plus < 5e-7 and err_minus < 5e-7 and sr_vs_nr > 1e-3),
    }


def oracle_3_hydrogenic_coulomb_bound_continuum_stobbe() -> dict[str, Any]:
    """Oracle 3: Dirac-Sommerfeld 1s1/2 ions (Z=1..79), Coulomb continuum sigma_l, and Stobbe 1s->ep dipole."""
    z_list = [1, 10, 29, 47, 79]
    bound_rows = []
    max_bound_rel_err = 0.0
    c2 = SPEED_OF_LIGHT_AU * SPEED_OF_LIGHT_AU
    for z in z_list:
        at = taris.solve_atom(z, ionicity=float(z - 1), relativistic=True, alpha_xalpha=0.0)
        e_num_ry = at.orbitals[0].eigenvalue_ry
        zeta2 = (z * FINE_STRUCTURE) ** 2
        e_exact_ry = 2.0 * c2 * (math.sqrt(1.0 - zeta2) - 1.0)
        e_nr_ry = -float(z * z)
        rel_err = abs(e_num_ry - e_exact_ry) / abs(e_exact_ry)
        max_bound_rel_err = max(max_bound_rel_err, rel_err)
        bound_rows.append({
            "Z": z,
            "e_num_ry": float(e_num_ry),
            "e_dirac_exact_ry": float(e_exact_ry),
            "e_nr_ry": float(e_nr_ry),
            "rel_shift_ry": float(e_exact_ry - e_nr_ry),
            "rel_err": float(rel_err),
        })

    # Pure Coulomb continuum V(r) = -2Z/r up to R_cut = 10 Bohr (Z=3 => P_1s(10) ~ 1e-12) + Gordon-Stobbe dipole
    z = 3
    r_mt = 10.0
    nr = 7000
    r0 = 1e-5
    r_grid = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
    v_coul_ry = -2.0 * z / r_grid
    p_1s = 2.0 * (z ** 1.5) * r_grid * np.exp(-z * r_grid)

    k_vals = np.array([1.0, 1.5, 2.5, 4.0, 5.5, 7.0])
    lmax = 6
    max_coul_t_err = 0.0
    max_stobbe_rel_err = 0.0
    stobbe_rows = []

    for k in k_vals:
        e_ry = float(k * k)
        out = taris.solve_custom_continuum(
            r_grid,
            v_coul_ry,
            r_mt_bohr=r_mt,
            z_cusp=z,
            e_tot_ry=e_ry,
            v0_re_ry=0.0,
            relativity="nr",
            lmax=lmax,
            rad_l_target=1,
            bound_p=p_1s,
        )
        eta = -float(z) / float(k)
        rho = float(k) * r_mt

        t_exact = np.zeros(lmax + 1, dtype=np.complex128)
        for l in range(lmax + 1):
            f_val = complex(mp.coulombf(l, eta, rho)).real
            df_d_rho = complex(mp.diff(lambda x: mp.coulombf(l, eta, x), rho)).real
            log_d = float(k) * df_d_rho / f_val - 1.0 / r_mt
            j_e, y_e, dj_e, dy_e = _mp_sph_jy(l, complex(rho, 0.0))
            tan_d = (k * dj_e.real - log_d * j_e.real) / (k * dy_e.real - log_d * y_e.real)
            t_exact[l] = tan_d / (1.0 - 1j * tan_d)

        coul_t_err = float(np.max(np.abs(out["t"] - t_exact)))
        max_coul_t_err = max(max_coul_t_err, coul_t_err)

        j1, y1, _, _ = _mp_sph_jy(1, complex(rho, 0.0))
        p_tar_rmt = r_mt * (j1 + 1j * out["t"][1] * (j1 + 1j * y1))
        f1_rmt = complex(mp.coulombf(1, eta, rho)).real
        amp_scale = abs(p_tar_rmt) / (abs(f1_rmt) / k)
        dip_num_coul = abs(out["e1"]) / amp_scale

        n_eff = float(z) / float(k)
        stobbe_exact = math.sqrt(
            (128.0 * math.pi * (z ** 6))
            / (k * ((z * z + k * k) ** 5))
            * math.exp(-4.0 * n_eff * math.atan(float(k) / float(z)))
            / (1.0 - math.exp(-2.0 * math.pi * n_eff))
        )
        stobbe_rel = abs(dip_num_coul - stobbe_exact) / max(stobbe_exact, 1e-30)
        max_stobbe_rel_err = max(max_stobbe_rel_err, stobbe_rel)
        stobbe_rows.append({
            "k_au": float(k),
            "energy_ev": float(e_ry * RY_TO_EV),
            "coulomb_t_max_err": coul_t_err,
            "dipole_num": float(dip_num_coul),
            "dipole_stobbe_exact": float(stobbe_exact),
            "dipole_rel_err": float(stobbe_rel),
        })

    return {
        "name": "Exact Hydrogenic / Coulomb Atom (Bound, Continuum, Dipole)",
        "max_bound_dirac_rel_err": max_bound_rel_err,
        "max_coulomb_continuum_t_err": max_coul_t_err,
        "max_stobbe_dipole_rel_err": max_stobbe_rel_err,
        "bound_rows": bound_rows,
        "stobbe_rows": stobbe_rows,
        "passed": bool(max_bound_rel_err < 1e-5 and max_coul_t_err < 1e-4 and max_stobbe_rel_err < 1e-4),
    }


def oracle_4_poschl_teller_smooth_potential() -> dict[str, Any]:
    """Oracle 4: Smooth C^inf Poschl-Teller V(r) = -2 / (a^2 * cosh^2(r/a)) with exact closed-form delta_0(k) = atan(1/(k*a))."""
    a = 0.70
    r_mt = 8.0
    nr = 10000
    r0 = 1e-4
    r_grid = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
    v_re = -2.0 / ((a * np.cosh(r_grid / a)) ** 2)

    energies_ev = np.geomspace(5.0, 1000.0, 18)
    delta_num_raw = []
    delta_exact = []
    max_err = 0.0

    for e_ev in energies_ev:
        e_ry = float(e_ev) * EV_TO_RY
        k = math.sqrt(e_ry)
        out = taris.solve_custom_continuum(
            r_grid, v_re, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="nr", lmax=2
        )
        d0_num = float(out["delta"][0].real)
        d0_ex = math.atan(1.0 / (k * a))
        diff = abs(math.atan2(math.sin(d0_num - d0_ex), math.cos(d0_num - d0_ex)))
        max_err = max(max_err, diff)
        delta_num_raw.append(d0_num)
        delta_exact.append(d0_ex)

    d_unwrapped = list(taris.unwrap_phases(np.array(delta_num_raw)))
    shift = round((delta_exact[-1] - d_unwrapped[-1]) / math.pi) * math.pi
    d_unwrapped = [float(v + shift) for v in d_unwrapped]

    return {
        "name": "Smooth Poschl-Teller Potential & Levinson Continuity",
        "a_bohr": a,
        "energies_ev": [float(v) for v in energies_ev],
        "delta_num_rad": d_unwrapped,
        "delta_exact_rad": [float(v) for v in delta_exact],
        "max_abs_delta_err_rad": max_err,
        "passed": bool(max_err < 1e-5),
    }


def oracle_5_analytical_slater_lowdin() -> dict[str, Any]:
    """Oracle 5: Analytical Slater exponential superposition via taris.lowdin_average."""
    nr = 600
    r = 1e-4 * np.exp(np.linspace(0.0, math.log(12.0 / 1e-4), nr))
    alpha = 1.65
    d_bond = 4.82
    f_src = np.exp(-alpha * r)
    avg_num = taris.lowdin_average(r, f_src, d_bond, is_rho_rad=False)

    s_lo = np.abs(d_bond - r)
    s_hi = d_bond + r
    avg_exact = (
        np.exp(-alpha * s_lo) * (1.0 + alpha * s_lo)
        - np.exp(-alpha * s_hi) * (1.0 + alpha * s_hi)
    ) / (2.0 * (alpha ** 2) * r * d_bond)

    mask = r <= 10.5
    max_rel_err = float(np.max(np.abs(avg_num[mask] - avg_exact[mask]) / np.maximum(avg_exact[mask], 1e-30)))
    idx_sub = np.linspace(0, int(np.sum(mask)) - 1, 60, dtype=int)
    return {
        "name": "Analytical Slater-Exponential Lowdin Superposition",
        "alpha": alpha,
        "d_bond_bohr": d_bond,
        "max_rel_err": max_rel_err,
        "r_sample": [float(v) for v in r[idx_sub]],
        "avg_num": [float(v) for v in avg_num[idx_sub]],
        "avg_exact": [float(v) for v in avg_exact[idx_sub]],
        "passed": bool(max_rel_err < 1e-4),
    }


def _mms_potential_and_phase(r: np.ndarray, k: float, delta0: float, beta: float) -> np.ndarray:
    """Compute exact V_MMS(r) for u(r) = sin(k*r + delta0 * tanh(beta*r)^3) [O(r^3) onset => zero O(r) cusp]."""
    th = np.tanh(beta * r)
    sc2 = 1.0 - th * th
    phi_p = 3.0 * delta0 * beta * (th ** 2) * sc2
    phi_pp = 6.0 * delta0 * (beta ** 2) * th * sc2 * (1.0 - 2.0 * th * th)
    theta = k * r + delta0 * (th ** 3)
    theta_p = k + phi_p
    return (k * k - theta_p * theta_p) + phi_pp / np.tan(theta)


def oracle_6_method_of_manufactured_solutions() -> dict[str, Any]:
    """Oracle 6: Method of Manufactured Solutions (MMS) verifying O(h^4) RK4 convergence across grid refinements."""
    k = 0.85
    e_ry = k * k
    delta0 = 0.62
    beta = 6.5
    r_mt = 2.6  # k*R_MT + delta0 = 2.83 < pi -> strictly node-free on (0, R_MT] and 1-tanh(beta*R_MT)^3 < 1e-14!
    r0 = 1e-5

    nr_vals = [100, 200, 400, 800, 1600, 3200]
    errs_nr, errs_sr, errs_so = [], [], []
    h_vals = []

    for nr in nr_vals:
        r = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
        h = math.log(r_mt / r0) / float(nr - 1)
        h_vals.append(h)

        v_mms = _mms_potential_and_phase(r, k, delta0, beta)
        out_nr = taris.solve_custom_continuum(
            r, v_mms, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="nr", lmax=0
        )
        d_nr = float(out_nr["delta"][0].real)
        err_nr = abs(math.atan2(math.sin(d_nr - delta0), math.cos(d_nr - delta0)))
        errs_nr.append(err_nr)

    x_log = np.log10(np.array(h_vals[:4]))
    y_log = np.log10(np.maximum(np.array(errs_nr[:4]), 1e-16))
    slope = float(np.polyfit(x_log, y_log, 1)[0])

    r_ref = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), 3200))
    v_ref = _mms_potential_and_phase(r_ref, k, delta0, beta)
    d_sr_ref = float(taris.solve_custom_continuum(r_ref, v_ref, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="sr", lmax=0)["delta"][0].real)
    d_so_ref = float(taris.solve_custom_continuum(r_ref, v_ref, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="so", lmax=0)["delta"][0].real)

    for nr in nr_vals[:-1]:
        r = r0 * np.exp(np.linspace(0.0, math.log(r_mt / r0), nr))
        v_mms = _mms_potential_and_phase(r, k, delta0, beta)
        d_sr = float(taris.solve_custom_continuum(r, v_mms, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="sr", lmax=0)["delta"][0].real)
        d_so = float(taris.solve_custom_continuum(r, v_mms, r_mt_bohr=r_mt, e_tot_ry=e_ry, z_cusp=0, relativity="so", lmax=0)["delta"][0].real)
        errs_sr.append(abs(math.atan2(math.sin(d_sr - d_sr_ref), math.cos(d_sr - d_sr_ref))))
        errs_so.append(abs(math.atan2(math.sin(d_so - d_so_ref), math.cos(d_so - d_so_ref))))

    return {
        "name": "Method of Manufactured Solutions (MMS) Convergence",
        "nr_vals": nr_vals,
        "h_vals": h_vals,
        "errs_nr": errs_nr,
        "errs_sr_vs_fine": errs_sr,
        "errs_so_vs_fine": errs_so,
        "empirical_rk4_order_nr": slope,
        "finest_nr_err_rad": errs_nr[-1],
        "passed": bool(slope > 3.7 and errs_nr[-1] < 1e-8),
    }


def main() -> None:
    results = {
        "oracle_1_complex_optical_square_well": oracle_1_complex_optical_square_well(),
        "oracle_2_dirac_square_well": oracle_2_dirac_relativistic_square_well(),
        "oracle_3_hydrogenic_coulomb": oracle_3_hydrogenic_coulomb_bound_continuum_stobbe(),
        "oracle_4_poschl_teller": oracle_4_poschl_teller_smooth_potential(),
        "oracle_5_slater_lowdin": oracle_5_analytical_slater_lowdin(),
        "oracle_6_mms_convergence": oracle_6_method_of_manufactured_solutions(),
    }

    out_path = REPO_ROOT / "benchmarks" / "tier0_analytical_results.json"
    pub_path = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "tier0_analytical_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    if pub_path.parent.exists():
        pub_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    for k, v in results.items():
        print(f"{k}: passed={v['passed']}")
        for m in ("max_abs_t_err", "max_sigma_abs_rel_err", "max_abs_t_plus_err", "max_abs_t_minus_err",
                  "max_bound_dirac_rel_err", "max_coulomb_continuum_t_err", "max_stobbe_dipole_rel_err",
                  "max_abs_delta_err_rad", "max_rel_err", "empirical_rk4_order_nr", "finest_nr_err_rad"):
            if m in v:
                print(f"  {m}: {v[m]:.4e}" if isinstance(v[m], float) else f"  {m}: {v[m]}")


if __name__ == "__main__":
    main()
