#!/usr/bin/env python3
"""Open-lattice (Diamond C/Si, Zincblende GaAs/ZnS) XANES & q-EELS benchmark vs. open-access experiment."""

from __future__ import annotations

import json
import pathlib
import re
import time
from typing import Any

import numpy as np
from ase.build import bulk
from scipy.ndimage import gaussian_filter1d
from scipy.special import spherical_jn, spherical_yn, sph_harm_y

import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402
from taris.constants import BOHR_TO_ANGSTROM, RY_TO_EV  # noqa: E402

EXP_DIR = REPO_ROOT / "benchmarks" / "expdata_open"
OUT_JSON = REPO_ROOT / "benchmarks" / "v014_diamond_zincblende_xanes_eels.json"


# ---------------------------------------------------------------------------
# Experimental File Parsers & Edge Normalization
# ---------------------------------------------------------------------------

def parse_msa(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    x, y = [], []
    in_spec = False
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("#SPECTRUM"):
            in_spec = True
            continue
        if s.startswith("#ENDOFDATA"):
            break
        if in_spec and not s.startswith("#"):
            parts = [float(v) for v in re.split(r"[\s,;]+", s) if v]
            if len(parts) >= 2:
                x.append(parts[0])
                y.append(parts[1])
    return np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)


def parse_xdi(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    cols: dict[int, str] = {}
    rows = []
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("#"):
            m = re.match(r"#\s*Column\.(\d+)\s*:\s*(.+)", s, re.I)
            if m:
                cols[int(m.group(1)) - 1] = m.group(2).strip().lower()
            continue
        parts = [float(v) for v in s.split()]
        if len(parts) >= 3:
            rows.append(parts)
    arr = np.asarray(rows, dtype=np.float64)
    e_idx = next(k for k, v in cols.items() if "energy" in v)
    i0_idx = next(k for k, v in cols.items() if v.startswith("i0"))
    it_idx = next(k for k, v in cols.items() if "itrans" in v)
    e = arr[:, e_idx]
    mu = np.log(np.maximum(arr[:, i0_idx], 1e-12) / np.maximum(arr[:, it_idx], 1e-12))
    order = np.argsort(e)
    return e[order], mu[order]


def normalize_spectrum(
    e_ev: np.ndarray,
    mu_raw: np.ndarray,
    *,
    pre_win: tuple[float, float],
    post_win: tuple[float, float],
    eels_powerlaw: bool = False,
    flat_pre: bool = False,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Subtract pre-edge background, normalize post-edge mean step to 1.0, return half-step E0."""
    m_pre = (e_ev >= pre_win[0]) & (e_ev <= pre_win[1]) & np.isfinite(mu_raw)
    if flat_pre:
        bg = float(np.median(mu_raw[m_pre]))
    elif eels_powerlaw and np.all(mu_raw[m_pre] > 0):
        # Standard EELS log-log AE^{-r} pre-edge extrapolation
        lx = np.log(e_ev[m_pre])
        ly = np.log(mu_raw[m_pre])
        slope, intercept = np.polyfit(lx, ly, 1)
        bg = np.exp(intercept + slope * np.log(np.maximum(e_ev, 1.0)))
    else:
        slope, intercept = np.polyfit(e_ev[m_pre], mu_raw[m_pre], 1)
        bg = intercept + slope * e_ev
    mu_sub = mu_raw - bg

    m_post = (e_ev >= post_win[0]) & (e_ev <= post_win[1])
    if flat_pre:
        step = max(float(np.median(mu_sub[m_post])), 1e-12)
    else:
        post_slope, post_int = np.polyfit(e_ev[m_post], mu_sub[m_post], 1)
        e_mid = 0.5 * (post_win[0] + post_win[1])
        step = max(float(post_int + post_slope * e_mid), 1e-12)
    mu_norm = mu_sub / step

    # Find half-height crossing near the rising edge
    m_edge = (e_ev >= pre_win[1]) & (e_ev <= post_win[0])
    ee = e_ev[m_edge]
    yy = mu_norm[m_edge]
    idx = int(np.argmax(yy >= 0.5))
    e0 = float(ee[idx])
    return e_ev, mu_norm, e0


# ---------------------------------------------------------------------------
# Fast Vectorized Exact Real-Space KKR Full-Multiple-Scattering Solver
# ---------------------------------------------------------------------------

class ExactKKRSolver:
    """Exact l=0..lmax spherical-wave KKR Full-Multiple-Scattering Green-function solver."""

    def __init__(self, lmax: int = 3) -> None:
        self.lmax = lmax
        self.L_list = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
        self.N_L = len(self.L_list)
        self.l_of_idx = np.array([l for l, _ in self.L_list], dtype=np.int32)
        self.lmax2 = 2 * lmax

        # Exact Gauss-Legendre spherical quadrature (order 2*lmax+6 -> exact to <1e-14)
        pts, wts = np.polynomial.legendre.leggauss(2 * lmax + 18)
        thetas = np.arccos(pts)
        nphi = 4 * lmax + 20
        phis = np.linspace(0.0, 2.0 * np.pi, nphi, endpoint=False)
        TH, PH = np.meshgrid(thetas, phis, indexing="ij")
        W_q = np.broadcast_to(wts[:, None], TH.shape) * (2.0 * np.pi / nphi)

        def _Y(l: int, m: int) -> np.ndarray:
            return sph_harm_y(l, m, TH, PH)

        # Precompute C_tensor[a, b, k_pp] = 4*pi*i * i^{l - lp - lpp} * Gaunt(L_a, L_b, L''_{k_pp})
        self.Lpp_list = [(lpp, mpp) for lpp in range(self.lmax2 + 1) for mpp in range(-lpp, lpp + 1)]
        self.N_Lpp = len(self.Lpp_list)
        lpp_idx = {lm: i for i, lm in enumerate(self.Lpp_list)}

        # Precompute conjugate-Y tables cleanly
        Y_L = [_Y(l, m) for l, m in self.L_list]
        Y_Lpp = [_Y(lpp, mpp) for lpp, mpp in self.Lpp_list]

        self.coeff_mat = np.zeros((self.N_L, self.N_L, self.N_Lpp), dtype=np.complex128)
        for a, (l, m) in enumerate(self.L_list):
            for b, (lp, mp) in enumerate(self.L_list):
                mpp = m - mp
                for lpp in range(abs(l - lp), l + lp + 1):
                    if abs(mpp) <= lpp:
                        g = complex(np.sum(W_q * np.conj(Y_L[a]) * Y_L[b] * Y_Lpp[lpp_idx[(lpp, mpp)]]))
                        if abs(g) > 1e-13:
                            k_pp = lpp_idx[(lpp, mpp)]
                            self.coeff_mat[a, b, k_pp] = 4.0 * np.pi * 1j * (1j ** (l - lp - lpp)) * g

    def _pair_basis(self, positions_angstrom: np.ndarray) -> dict[str, Any]:
        pos_bohr = np.asarray(positions_angstrom, dtype=np.float64) / BOHR_TO_ANGSTROM
        n_at = pos_bohr.shape[0]
        diff = pos_bohr[None, :, :] - pos_bohr[:, None, :]  # (i, j, 3) = R_j - R_i
        dists = np.linalg.norm(diff, axis=-1)
        ii, jj = np.where((np.arange(n_at)[:, None] != np.arange(n_at)[None, :]))
        r_pairs = dists[ii, jj]
        u = diff[ii, jj] / r_pairs[:, None]
        th = np.arccos(np.clip(u[:, 2], -1.0, 1.0))
        ph = np.arctan2(u[:, 1], u[:, 0])

        # Y^*_{lpp, mpp}(R_hat_{ij}) for all pairs -> shape (N_pairs, N_Lpp)
        Ypp_conj = np.empty((len(ii), self.N_Lpp), dtype=np.complex128)
        for k_pp, (lpp, mpp) in enumerate(self.Lpp_list):
            Ypp_conj[:, k_pp] = np.conj(sph_harm_y(lpp, mpp, th, ph))
        lpp_of_k = np.array([lpp for lpp, _ in self.Lpp_list], dtype=np.int32)
        return {
            "n_at": n_at,
            "ii": ii,
            "jj": jj,
            "r_pairs": r_pairs,
            "Ypp_conj": Ypp_conj,
            "lpp_of_k": lpp_of_k,
        }

    def solve_fms_ldos(
        self,
        positions_angstrom: np.ndarray,
        taris_res: taris.TarisResult,
    ) -> np.ndarray:
        """Return partial LDOS enhancement factor (1 + chi_l) of shape (n_energies, lmax + 1)."""
        geom = self._pair_basis(positions_angstrom)
        n_at = geom["n_at"]
        ii, jj = geom["ii"], geom["jj"]
        r_pairs = geom["r_pairs"]
        Ypp_conj = geom["Ypp_conj"]
        lpp_of_k = geom["lpp_of_k"]
        N_L = self.N_L
        atom_to_proto = taris_res.muffintin.atom_to_proto
        ne = taris_res.tmatrix.n_energies

        # Reshape coeff_mat to ((N_L*N_L), N_Lpp) for BLAS contraction
        C_flat = self.coeff_mat.reshape(N_L * N_L, self.N_Lpp)
        ldos = np.zeros((ne, self.lmax + 1), dtype=np.float64)

        for ie in range(ne):
            k = complex(taris_res.tmatrix.k_eff[ie])
            z = k * r_pairs
            hl_all = np.empty((len(r_pairs), self.lmax2 + 1), dtype=np.complex128)
            for lpp in range(self.lmax2 + 1):
                hl_all[:, lpp] = spherical_jn(lpp, z) + 1j * spherical_yn(lpp, z)

            # Pair weights: hl(k R_ij) * Y^*_{lpp, mpp}(R_hat_ij), shape (N_pairs, N_Lpp)
            w_pair = hl_all[:, lpp_of_k] * Ypp_conj
            blocks = (w_pair @ C_flat.T).reshape(len(r_pairs), N_L, N_L)

            G = np.zeros((n_at, N_L, n_at, N_L), dtype=np.complex128)
            G[ii, :, jj, :] = blocks
            Gmat = G.reshape(n_at * N_L, n_at * N_L)

            T_site = np.empty((n_at, N_L), dtype=np.complex128)
            for ia in range(n_at):
                t_arr = taris_res.tmatrix.get_t(ie, atom_to_proto[ia])
                T_site[ia, :] = t_arr[self.l_of_idx]
            Tvec = T_site.reshape(-1)

            A = np.eye(n_at * N_L, dtype=np.complex128) - Gmat * Tvec[None, :]
            W0 = np.linalg.solve(A, Gmat[:, :N_L])[:N_L, :N_L]

            t0 = taris_res.tmatrix.get_t(ie, atom_to_proto[0])
            for l in range(self.lmax + 1):
                e2id = 1.0 + 2j * complex(t0[l])
                mask_l = self.l_of_idx == l
                w_tr = np.mean(np.diag(W0)[mask_l])
                ldos[ie, l] = 1.0 + float(np.imag(e2id * w_tr))

        return ldos


# ---------------------------------------------------------------------------
# Absorber Radial Matrix Elements M_l(q, E) for XANES & q-Dependent EELS
# ---------------------------------------------------------------------------

def _numerov_radial_regular(
    l: int,
    z_atom: int,
    r_grid: np.ndarray,
    v_ry: np.ndarray,
    e_ry: float,
    r_mt_bohr: float,
    k_real: float,
    delta_real: float,
) -> np.ndarray:
    """Integrate real radial wavefunction P_l(r; E) inside r_MT normalized to flux outside r_MT."""
    # Map onto uniform linear fine grid [r0, r_mt * 1.02] for exact Numerov integration
    r0 = float(r_grid[0])
    n_lin = 1200
    r_lin = np.linspace(r0, r_mt_bohr * 1.02, n_lin)
    h = float(r_lin[1] - r_lin[0])
    v_lin = np.interp(r_lin, r_grid, v_ry)

    g_lin = (l * (l + 1)) / (r_lin * r_lin) + v_lin - e_ry
    # Numerov P'' = g P
    f_lin = 1.0 - (h * h / 12.0) * g_lin
    p = np.zeros(n_lin, dtype=np.float64)
    p[0] = r_lin[0] ** (l + 1)
    p[1] = r_lin[1] ** (l + 1) * (1.0 - z_atom * r_lin[1] / max(l + 1, 1))
    if abs(p[1]) < 1e-30:
        p[1] = r_lin[1] ** (l + 1)

    c10 = 12.0 * (h * h / 12.0)
    for i in range(1, n_lin - 1):
        num = (2.0 + 10.0 * (h * h / 12.0) * g_lin[i]) * p[i] - f_lin[i - 1] * p[i - 1]
        p[i + 1] = num / max(f_lin[i + 1], 1e-12)
        if abs(p[i + 1]) > 1e8:
            p[: i + 2] *= 1e-8

    # Normalize amplitude at r_MT so P/r matches cos(delta)*j_l(kr) - sin(delta)*n_l(kr) (unit-flux)
    idx_mt = int(np.searchsorted(r_lin, r_mt_bohr))
    idx_mt = min(max(idx_mt, 2), n_lin - 2)
    rm = r_lin[idx_mt]
    pm = p[idx_mt]
    dpm = (p[idx_mt + 1] - p[idx_mt - 1]) / (2.0 * h)
    # Free-space energy-normalized amplitude: sqrt(P^2 + ((r P' - ...)^2)) via R = P/r:
    u_m = pm / rm
    du_m = (dpm * rm - pm) / (rm * rm)
    jl = float(spherical_jn(l, k_real * rm))
    djl = float(spherical_jn(l, k_real * rm, derivative=True)) * k_real
    nl = float(spherical_yn(l, k_real * rm))
    dnl = float(spherical_yn(l, k_real * rm, derivative=True)) * k_real
    ref_u = np.cos(delta_real) * jl - np.sin(delta_real) * nl
    ref_du = np.cos(delta_real) * djl - np.sin(delta_real) * dnl
    scale = (u_m * ref_u + du_m * ref_du) / max(u_m * u_m + du_m * du_m, 1e-30)
    #Wait: keep positive overall phase sign aligned with energy-normalized DOS sqrt(k / pi)
    p_mt = p * np.sign(scale if abs(scale) > 1e-15 else 1.0)
    norm = np.sqrt((u_m * u_m + (du_m / max(k_real, 1e-3)) ** 2) / max(ref_u * ref_u + (ref_du / max(k_real, 1e-3)) ** 2, 1e-30))
    p_norm = (p_mt / max(norm, 1e-30)) * np.sqrt(max(k_real, 1e-4) / np.pi)
    return np.interp(r_grid, r_lin, p_norm)


def compute_bessel_matrix_elements(
    absorber_z: int,
    taris_res: taris.TarisResult,
    q_angs_list: list[float],
    lmax: int = 3,
) -> np.ndarray:
    """Return |M_l(q, E)|^2 with shape (len(q_angs_list), n_energies, lmax + 1)."""
    atom = taris.solve_atom(absorber_z, core_hole="1s")
    p_1s = np.asarray(atom.orbitals[0].p, dtype=np.float64)
    p0 = taris_res.muffintin.prototypes[0]
    r_grid = np.asarray(p0.r_bohr, dtype=np.float64)
    p_1s_mt = np.interp(r_grid, np.asarray(atom.r, dtype=np.float64), p_1s)
    r_mt = float(p0.r_mt_bohr)
    m_in = r_grid <= r_mt
    r_in = r_grid[m_in]
    p1s_in = p_1s_mt[m_in]
    ne = taris_res.tmatrix.n_energies
    m2 = np.zeros((len(q_angs_list), ne, lmax + 1), dtype=np.float64)
    for ie in range(ne):
        e_kin_ry = float(taris_res.tmatrix.energies_ry[ie])
        v_re_ry, _v_im_ry, v0_re_ry, _v0_im_ry = p0.eval_potential(e_kin_ry)
        v_ry = np.asarray(v_re_ry, dtype=np.float64)
        k_c = complex(taris_res.tmatrix.k_eff[ie])
        k_real = max(float(np.real(k_c)), 0.05)
        e_int_ry = k_real * k_real + float(v0_re_ry)
        t0 = taris_res.tmatrix.get_t(ie, 0)
        for l in range(lmax + 1):
            e2id = 1.0 + 2j * complex(t0[l])
            delta_r = 0.5 * float(np.angle(e2id))
            p_cont = _numerov_radial_regular(l, absorber_z, r_grid, v_ry, e_int_ry, r_mt, k_real, delta_r)
            p_in = p_cont[m_in]
            for iq, q_ang in enumerate(q_angs_list):
                q_bohr = float(q_ang) * BOHR_TO_ANGSTROM
                if l == 0:
                    op = spherical_jn(0, q_bohr * r_in) - 1.0
                else:
                    op = spherical_jn(l, q_bohr * r_in)
                amp = float(np.trapezoid(p1s_in * op * p_in, r_in))
                m2[iq, ie, l] = amp * amp
    return m2


# ---------------------------------------------------------------------------
# Broadening & R-factor / Alignment Utilities
# ---------------------------------------------------------------------------

def lorentz_gauss_broaden(e_ev: np.ndarray, y: np.ndarray, *, gamma_fwhm: float, sigma_gauss: float) -> np.ndarray:
    """Convolve spectrum on possibly non-uniform energy grid via fine uniform resampling."""
    ef = np.linspace(float(e_ev[0]), float(e_ev[-1]), 401)
    de = float(ef[1] - ef[0])
    yf = np.interp(ef, e_ev, y)
    # Pad edges gently
    pad = 80
    yp = np.pad(yf, (pad, pad), mode="edge")
    # Lorentzian kernel
    half_w = 0.5 * gamma_fwhm
    kx = np.arange(-40, 41) * de
    lor = (half_w / np.pi) / (kx * kx + half_w * half_w)
    lor /= np.sum(lor)
    yc = np.convolve(yp, lor, mode="same")[pad:-pad]
    if sigma_gauss > 0.05:
        yc = gaussian_filter1d(yc, sigma=sigma_gauss / de, mode="nearest")
    return np.interp(e_ev, ef, yc)


def compute_rfactors(x: np.ndarray, ref: np.ndarray, test: np.ndarray, *, v0i: float = 3.5) -> dict[str, float]:
    a = np.asarray(ref, dtype=np.float64)
    b = np.asarray(test, dtype=np.float64)
    scale = float(np.sum(a * b) / max(float(np.sum(b * b)), 1e-30))
    bs = b * scale
    dya = np.gradient(a, x) / np.maximum(np.abs(a), 0.05)
    dyb = np.gradient(bs, x) / np.maximum(np.abs(bs), 0.05)
    ya = dya / (1.0 + (dya * v0i) ** 2)
    yb = dyb / (1.0 + (dyb * v0i) ** 2)
    num = float(np.sum((ya - yb) ** 2))
    den = float(np.sum(ya * ya + yb * yb))
    r1 = float(np.sum(np.abs(a - bs)) / max(float(np.sum(np.abs(a))), 1e-30))
    r2 = float(np.sum((a - bs) ** 2) / max(float(np.sum(a * a)), 1e-30))
    corr = float(np.corrcoef(a, bs)[0, 1]) if np.std(a) > 0 and np.std(bs) > 0 else 0.0
    return {"R_P": num / max(den, 1e-30), "R_1": r1, "R_2": r2, "pearson_r": corr, "scale": scale}


def align_and_score_xanes(
    e_exp: np.ndarray,
    mu_exp: np.ndarray,
    e_kin: np.ndarray,
    mu_sim: np.ndarray,
    *,
    e0_guess: float,
    e_fit_rel: tuple[float, float],
    e_shift_bounds: tuple[float, float] = (-6.0, 14.0),
) -> dict[str, Any]:
    """Align simulated continuum threshold E_F,tr against experiment over the valid simulated overlap window."""
    shifts = np.linspace(e_shift_bounds[0], e_shift_bounds[1], 81)
    e_lo_req = max(float(e_exp[0]), e0_guess + e_fit_rel[0])
    e_hi_req = min(float(e_exp[-1]), e0_guess + e_fit_rel[1])

    best_score = 1e18
    best = {}
    for sh in shifts:
        e_edge = e0_guess + float(sh)
        e_abs = e_edge + e_kin
        e_lo = max(e_lo_req, float(e_abs[0]))
        e_hi = min(e_hi_req, float(e_abs[-1]))
        if e_hi - e_lo < 25.0:
            continue
        grid = np.linspace(e_lo, e_hi, 120)
        ref_g = np.interp(grid, e_exp, mu_exp)
        sim_g = np.interp(grid, e_abs, mu_sim)
        rf = compute_rfactors(grid, ref_g, sim_g, v0i=3.5)
        loss = rf["R_P"] + 0.5 * rf["R_2"]
        if loss < best_score:
            best_score = loss
            best = {
                "e_edge_ev": e_edge,
                "e_grid_ev": grid.tolist(),
                "exp_norm": ref_g.tolist(),
                "sim_norm": (sim_g * rf["scale"]).tolist(),
                "rfactors": {k: v for k, v in rf.items() if k != "scale"},
            }
    return best


def run_single_crystal_case(
    solver: ExactKKRSolver,
    *,
    key: str,
    title: str,
    element: str | list[str],
    crystal: str,
    a_ang: float,
    radius_ang: float,
    abs_sym: str,
    exp_e: np.ndarray,
    exp_mu: np.ndarray,
    e0_guess: float,
    e_fit_rel: tuple[float, float],
    e_kin_grid: np.ndarray,
    gamma_fwhm: float,
    sigma_gauss: float,
    q_list: list[float] | None = None,
) -> dict[str, Any]:
    print(f"\n=== Running {title} ===")
    b = bulk(element, crystal, a=a_ang, cubic=True)
    cl_base = taris.surface.carve_surface_cluster(
        b.repeat((3, 3, 3)),
        radius=radius_ang,
        shape="sphere",
        absorber="bulk",
        absorber_symbol=abs_sym,
        core_hole="1s",
        as_cluster=True,
    )
    print(f"  Cluster N_real={cl_base.n_atoms} atoms (absorber={abs_sym})")

    # Mode A Bayesian Optimization (first-principles 3D L2 muffin-tin error minimization)
    t0 = time.perf_counter()
    bo_a = taris.optimize_empty_spheres(
        cl_base, level="1s", max_empty_spheres=16, n_init=8, n_iter=12, xc="hl"
    )
    bo_a_time = time.perf_counter() - t0
    cl_a = bo_a.best_cluster
    print(
        f"  Mode A BO: N_ES={bo_a.best_metrics['n_es']}, "
        f"E_MT={bo_a.baseline_metrics['interstitial_std_ev']:.2f}->{bo_a.best_metrics['interstitial_std_ev']:.2f} eV "
        f"({bo_a_time:.2f}s)"
    )

    def _eval_cluster_xanes(cluster: taris.Cluster, v0_shift_ev: float = 0.0, e_grid: np.ndarray = e_kin_grid):
        res = taris.Calculator(
            spectroscopy="XAS", xc="hl", relativity="sr",
            lmax_mode="imposed", imposed_lmax=3, v0_shift_ev=v0_shift_ev,
        ).calculate(cluster, kinetic_energy=e_grid, level="1s")
        ldos = solver.solve_fms_ldos(cluster.positions_angstrom, res)
        mu_raw = np.maximum(ldos[:, 1], 0.05)
        mu_sm = lorentz_gauss_broaden(e_grid, mu_raw, gamma_fwhm=gamma_fwhm, sigma_gauss=sigma_gauss)
        return res, ldos, mu_sm

    res_no, ldos_no, mu_no = _eval_cluster_xanes(cl_base)
    res_a, ldos_a, mu_a = _eval_cluster_xanes(cl_a)

    fit_no = align_and_score_xanes(exp_e, exp_mu, e_kin_grid, mu_no, e0_guess=e0_guess, e_fit_rel=e_fit_rel)
    fit_a = align_and_score_xanes(exp_e, exp_mu, e_kin_grid, mu_a, e0_guess=e0_guess, e_fit_rel=e_fit_rel)

    # Mode B Experimental Callback BO (reusing res_t computed at e_coarse inside optimize_empty_spheres)
    e_coarse = np.linspace(float(e_kin_grid[0]), float(e_kin_grid[-1]), 22)

    def _cb_exp(aug_cluster: taris.Cluster, _params: dict[str, float], res_t: taris.TarisResult) -> float:
        try:
            ldos_c = solver.solve_fms_ldos(aug_cluster.positions_angstrom, res_t)
            mu_raw_c = np.maximum(ldos_c[:, 1], 0.05)
            mu_c = lorentz_gauss_broaden(e_coarse, mu_raw_c, gamma_fwhm=gamma_fwhm, sigma_gauss=sigma_gauss)
            best = align_and_score_xanes(exp_e, exp_mu, e_coarse, mu_c, e0_guess=e0_guess, e_fit_rel=e_fit_rel)
            return float(best["rfactors"]["R_P"] + 0.35 * best["rfactors"]["R_2"])
        except Exception:
            return 2.0

    t1 = time.perf_counter()
    bo_b = taris.optimize_empty_spheres(
        cl_base,
        spectroscopy="XAS",
        level="1s",
        energies_ev=e_coarse,
        bounds={"v0_shift_ev": (-5.0, 5.0)},
        max_empty_spheres=16,
        n_init=5,
        n_iter=8,
        xc="hl",
        callback=_cb_exp,
    )
    bo_b_time = time.perf_counter() - t1
    cl_b = bo_b.best_cluster
    v0_b = float(bo_b.best_params.get("v0_shift_ev", 0.0))
    res_b, ldos_b, mu_b = _eval_cluster_xanes(cl_b, v0_shift_ev=v0_b)
    fit_b = align_and_score_xanes(exp_e, exp_mu, e_kin_grid, mu_b, e0_guess=e0_guess, e_fit_rel=e_fit_rel)

    print(
        f"  XANES vs Exp: No ES R_P={fit_no['rfactors']['R_P']:.4f} (r={fit_no['rfactors']['pearson_r']:.3f}) | "
        f"Mode A (+{bo_a.best_metrics['n_es']} ES) R_P={fit_a['rfactors']['R_P']:.4f} (r={fit_a['rfactors']['pearson_r']:.3f}) | "
        f"Mode B (+{int(sum(s=='X' for s in cl_b.symbols))} ES, dV0={v0_b:+.2f} eV) R_P={fit_b['rfactors']['R_P']:.4f} (r={fit_b['rfactors']['pearson_r']:.3f}) [{bo_b_time:.2f}s]"
    )

    out: dict[str, Any] = {
        "key": key,
        "title": title,
        "lattice": crystal,
        "a_ang": a_ang,
        "n_real": int(cl_base.n_atoms),
        "n_es_mode_a": int(bo_a.best_metrics["n_es"]),
        "n_es_mode_b": int(sum(s == "X" for s in cl_b.symbols)),
        "emt_no_es_ev": float(bo_a.baseline_metrics["interstitial_std_ev"]),
        "emt_mode_a_ev": float(bo_a.best_metrics["interstitial_std_ev"]),
        "interstitial_frac_no_es": float(bo_a.baseline_metrics["interstitial_frac"]),
        "interstitial_frac_mode_a": float(bo_a.best_metrics["interstitial_frac"]),
        "mode_b_params": bo_b.best_params,
        "e0_guess_ev": float(e0_guess),
        "e_grid_ev": fit_a["e_grid_ev"],
        "exp_norm": fit_a["exp_norm"],
        "no_es": fit_no,
        "mode_a": fit_a,
        "mode_b": fit_b,
        "e_kin_ev": e_kin_grid.tolist(),
        "ldos_p_no_es": ldos_no[:, 1].tolist(),
        "ldos_p_mode_a": ldos_a[:, 1].tolist(),
    }

    if q_list:
        m2_no = compute_bessel_matrix_elements(res_no.muffintin.prototypes[0].z, res_no, q_list, lmax=3)
        m2_a = compute_bessel_matrix_elements(res_a.muffintin.prototypes[0].z, res_a, q_list, lmax=3)
        q_curves_no, q_curves_a, non_dipole_fracs = [], [], []
        mult_w = np.array([2 * l + 1 for l in range(4)], dtype=np.float64)[None, :]
        for iq in range(len(q_list)):
            # Normalized multipole channel weights w_l(q, E) = (2l+1)|M_l|^2 / sum_l'(2l'+1)|M_l'|^2
            w_no_raw = mult_w * m2_no[iq, :, :]
            w_no = w_no_raw / np.maximum(np.sum(w_no_raw, axis=1, keepdims=True), 1e-30)
            w_a_raw = mult_w * m2_a[iq, :, :]
            w_a = w_a_raw / np.maximum(np.sum(w_a_raw, axis=1, keepdims=True), 1e-30)

            s_no = np.sum(w_no * np.maximum(ldos_no, 0.05), axis=1)
            s_a = np.sum(w_a * np.maximum(ldos_a, 0.05), axis=1)
            s_no = lorentz_gauss_broaden(e_kin_grid, s_no, gamma_fwhm=gamma_fwhm, sigma_gauss=sigma_gauss)
            s_a = lorentz_gauss_broaden(e_kin_grid, s_a, gamma_fwhm=gamma_fwhm, sigma_gauss=sigma_gauss)
            q_curves_no.append(s_no.tolist())
            q_curves_a.append(s_a.tolist())
            non_dipole_fracs.append(float(1.0 - np.mean(w_a[:, 1])))
        out["q_eels"] = {
            "q_inv_angstrom": q_list,
            "s_no_es": q_curves_no,
            "s_mode_a_es": q_curves_a,
            "non_dipole_frac": non_dipole_fracs,
        }

    return out


def main() -> None:
    solver = ExactKKRSolver(lmax=3)

    # ------------------------------------------------------------------
    # Step 0: Self-Verification Oracle on R = 6.0 A Cu Dimer (l0 = 0,1,2)
    # ------------------------------------------------------------------
    R_ang = 6.0
    R_bohr = R_ang / BOHR_TO_ANGSTROM
    cl_dim = taris.Cluster(
        ["Cu", "Cu"],
        np.array([[0.0, 0.0, 0.0], [R_ang, 0.0, 0.0]]),
        core_hole_labels=["1s", None],
    )
    es_or = np.linspace(400.0, 800.0, 25)
    res_or = taris.Calculator(
        spectroscopy="XAS", xc="hl_real", relativity="sr", lmax_mode="imposed", imposed_lmax=3
    ).calculate(cl_dim, kinetic_energy=es_or, level="1s")
    ldos_or = solver.solve_fms_ldos(cl_dim.positions_angstrom, res_or)
    chi_fms_p = ldos_or[:, 1] - 1.0
    chi_ex_p = np.array([
        -np.imag(
            (1.0 + 2j * complex(res_or.tmatrix.get_t(ie, 0)[1]))
            * (sum(((-1) ** l) * (2 * l + 1) * complex(res_or.tmatrix.get_t(ie, 1)[l]) for l in range(4)) / complex(res_or.tmatrix.k_eff[ie]))
            * np.exp(2j * complex(res_or.tmatrix.k_eff[ie]) * R_bohr)
            / (complex(res_or.tmatrix.k_eff[ie]) * R_bohr * R_bohr)
        )
        for ie in range(len(es_or))
    ])
    oracle_r = float(np.corrcoef(chi_fms_p, chi_ex_p)[0, 1])
    oracle_amp = float(np.sqrt(np.mean(chi_fms_p ** 2)) / np.sqrt(np.mean(chi_ex_p ** 2)))
    print(f"FMS Dimer EXAFS Self-Verification Oracle: r={oracle_r:.6f}, rms_ratio={oracle_amp:.5f}")
    assert oracle_r > 0.985, f"Dimer oracle failed: r={oracle_r}"

    # ------------------------------------------------------------------
    # Parse & Normalize Open-Access Experimental Spectra
    # ------------------------------------------------------------------
    ec_raw, yc_raw = parse_msa(EXP_DIR / "diamond_C_K_eelsdb21541.msa")
    ec, mc, e0_c = normalize_spectrum(ec_raw, yc_raw, pre_win=(266.0, 281.0), post_win=(340.0, 366.0), eels_powerlaw=True)

    esi_raw, ysi_raw = parse_msa(EXP_DIR / "si_Si_K_eelsdb22050.msa")
    esi_m = ysi_raw > 0
    esi, msi, e0_si = normalize_spectrum(
        esi_raw[esi_m], ysi_raw[esi_m], pre_win=(1760.0, 1815.0), post_win=(1925.0, 2000.0), flat_pre=True
    )

    ega_raw, yga_raw = parse_xdi(EXP_DIR / "gaas_As_K_xaslib32.xdi")
    ega, mga, e0_ga = normalize_spectrum(ega_raw, yga_raw, pre_win=(11680.0, 11845.0), post_win=(11955.0, 12150.0))

    ezn_raw, yzn_raw = parse_xdi(EXP_DIR / "zns_Zn_K_xaslib265.xdi")
    ezn, mzn, e0_zn = normalize_spectrum(ezn_raw, yzn_raw, pre_win=(9480.0, 9635.0), post_win=(9745.0, 9950.0))

    print(f"Estimated exp thresholds: Diamond C K={e0_c:.2f}, Si K={e0_si:.2f}, GaAs As K={e0_ga:.2f}, ZnS Zn K={e0_zn:.2f} eV")

    results: dict[str, Any] = {
        "oracle_dimer_r": oracle_r,
        "oracle_dimer_amp_ratio": oracle_amp,
        "cases": {},
    }

    # 1. Diamond C K-edge (a=3.567 A, ~35 C atoms)
    results["cases"]["diamond_c"] = run_single_crystal_case(
        solver,
        key="diamond_c",
        title="Diamond C (C K-edge vs. EELSDB #21541)",
        element="C",
        crystal="diamond",
        a_ang=3.567,
        radius_ang=3.95,
        abs_sym="C",
        exp_e=ec,
        exp_mu=mc,
        e0_guess=e0_c,
        e_fit_rel=(2.0, 56.0),
        e_kin_grid=np.linspace(0.5, 62.0, 44),
        gamma_fwhm=0.8,
        sigma_gauss=0.8,
        q_list=[0.05, 3.0, 6.0, 9.0],
    )

    # 2. Diamond Si K-edge (a=5.431 A, ~35 Si atoms)
    results["cases"]["diamond_si"] = run_single_crystal_case(
        solver,
        key="diamond_si",
        title="Diamond Si (Si K-edge vs. EELSDB #22050)",
        element="Si",
        crystal="diamond",
        a_ang=5.431,
        radius_ang=6.0,
        abs_sym="Si",
        exp_e=esi,
        exp_mu=msi,
        e0_guess=e0_si,
        e_fit_rel=(2.0, 64.0),
        e_kin_grid=np.linspace(0.5, 70.0, 44),
        gamma_fwhm=0.9,
        sigma_gauss=0.9,
        q_list=[0.05, 5.0, 10.0, 15.0],
    )

    # 3. Zincblende GaAs As K-edge (a=5.653 A, ~35 Ga/As atoms)
    results["cases"]["zb_gaas"] = run_single_crystal_case(
        solver,
        key="zb_gaas",
        title="Zincblende GaAs (As K-edge vs. XASLIB #32, SSRL 4-1)",
        element="GaAs",
        crystal="zincblende",
        a_ang=5.653,
        radius_ang=6.2,
        abs_sym="As",
        exp_e=ega,
        exp_mu=mga,
        e0_guess=e0_ga,
        e_fit_rel=(2.0, 64.0),
        e_kin_grid=np.linspace(0.5, 70.0, 44),
        gamma_fwhm=1.8,
        sigma_gauss=1.0,
    )

    # 4. Zincblende ZnS Sphalerite Zn K-edge (a=5.409 A, ~35 Zn/S atoms)
    results["cases"]["zb_zns"] = run_single_crystal_case(
        solver,
        key="zb_zns",
        title="Zincblende ZnS (Zn K-edge vs. XASLIB #265, APS 13-BM-D)",
        element="ZnS",
        crystal="zincblende",
        a_ang=5.409,
        radius_ang=6.0,
        abs_sym="Zn",
        exp_e=ezn,
        exp_mu=mzn,
        e0_guess=e0_zn,
        e_fit_rel=(2.0, 64.0),
        e_kin_grid=np.linspace(0.5, 70.0, 44),
        gamma_fwhm=1.7,
        sigma_gauss=1.0,
    )

    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    pub_dz = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "v014_diamond_zincblende_xanes_eels.json"
    if pub_dz.parent.exists():
        pub_dz.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_JSON}")


if __name__ == "__main__":
    main()
