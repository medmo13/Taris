#include "taris/continuum.hpp"
#include "taris/gpu.hpp"
#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace taris::detail {
int complex_bessel_jy_impl(
    double z_re,
    double z_im,
    int lmax,
    double* out_j_re,
    double* out_j_im,
    double* out_y_re,
    double* out_y_im,
    double* out_dj_re,
    double* out_dj_im,
    double* out_dy_re,
    double* out_dy_im);
}  // namespace taris::detail

namespace taris::cont {

namespace {

using cd = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

cd matching_tan_delta(cd k_eff, cd log_deriv, cd j_l, cd y_l, cd dj_l, cd dy_l) {
    const cd num = k_eff * dj_l - log_deriv * j_l;
    const cd den = k_eff * dy_l - log_deriv * y_l;
    if (std::abs(den) < 1e-300 && std::abs(num) < 1e-300) {
        return cd(0.0, 0.0);
    }
    return num / den;
}

cd tan_delta_to_t(cd tan_d, cd* out_delta) {
    /* t_l = tan(delta) / (1 - i * tan(delta)) = exp(i * delta) * sin(delta) */
    const cd i_unit(0.0, 1.0);
    const cd t = tan_d / (1.0 - i_unit * tan_d);
    if (out_delta) {
        /* 2i * delta = ln(1 + 2i * t) */
        const cd s = 1.0 + 2.0 * i_unit * t;
        *out_delta = std::log(s) / (2.0 * i_unit);
    }
    return t;
}

/* 4-point O(h^4) cubic Lagrange interpolation of f(x) = r(x) V(x) at x = x_i + t*h, divided by r_target */
cd interp_v_cubic(
    const std::vector<double>& r,
    const std::vector<cd>& v,
    size_t i,
    size_t n_valid,
    double t,
    double r_target) {
    auto f = [&](size_t idx) -> cd { return r[idx] * v[idx]; };
    auto cubic4 = [&](size_t base, double s) -> cd {
        const double w0 = -(s - 1.0) * (s - 2.0) * (s - 3.0) / 6.0;
        const double w1 = s * (s - 2.0) * (s - 3.0) * 0.5;
        const double w2 = -s * (s - 1.0) * (s - 3.0) * 0.5;
        const double w3 = s * (s - 1.0) * (s - 2.0) / 6.0;
        return w0 * f(base) + w1 * f(base + 1) + w2 * f(base + 2) + w3 * f(base + 3);
    };
    cd rv;
    if (i >= 1 && i + 2 < n_valid) {
        rv = cubic4(i - 1, t + 1.0);
    } else if (i + 3 < n_valid) {
        rv = cubic4(i, t);
    } else if (i >= 2 && i + 1 < n_valid) {
        rv = cubic4(i - 2, t + 2.0);
    } else if (i + 1 < n_valid) {
        rv = (1.0 - t) * f(i) + t * f(i + 1);
    } else {
        rv = f(i);
    }
    return rv / r_target;
}

/* Solve complex NR Schrodinger equation on log mesh r[0..i_mt], then take a partial
 * final RK4 step from r[i_mt] to exact r_mt. Returns (log_deriv at r_mt, p_vec[0..nr-1],
 * p'(R_MT) normalized inside p_vec so P(R_MT) = p_mt).
 */
void integrate_nr_channel(
    int l,
    int z,
    double r_mt,
    size_t i_mt,
    size_t n_valid,
    double h,
    cd e_tot_ry,
    const std::vector<double>& r,
    const std::vector<cd>& v_ry,
    cd* out_log_deriv,
    std::vector<cd>& out_p,
    cd* out_p_mt) {
    const size_t nr = r.size();
    out_p.assign(nr, cd(0.0, 0.0));

    const double ll1 = static_cast<double>(l) * static_cast<double>(l + 1);
    const double r0 = r[0];
    cd y1(1.0, 0.0);
    cd y2(static_cast<double>(l + 1) - static_cast<double>(z) * r0 / static_cast<double>(l + 1), 0.0);
    out_p[0] = y1;

    for (size_t i = 0; i < i_mt; ++i) {
        const double ra = r[i];
        const double rb = r[i + 1];
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ry[i];
        const cd vb = v_ry[i + 1];
        const cd vm = interp_v_cubic(r, v_ry, i, n_valid, 0.5, rm);

        auto rhs = [&](double rr, cd vv, cd u1, cd u2, cd& du1, cd& du2) {
            du1 = u2;
            du2 = u2 + (ll1 + (rr * rr) * (vv - e_tot_ry)) * u1;
        };

        cd k1a, k1b, k2a, k2b, k3a, k3b, k4a, k4b;
        rhs(ra, va, y1, y2, k1a, k1b);
        rhs(rm, vm, y1 + 0.5 * h * k1a, y2 + 0.5 * h * k1b, k2a, k2b);
        rhs(rm, vm, y1 + 0.5 * h * k2a, y2 + 0.5 * h * k2b, k3a, k3b);
        rhs(rb, vb, y1 + h * k3a, y2 + h * k3b, k4a, k4b);

        y1 += (h / 6.0) * (k1a + 2.0 * k2a + 2.0 * k3a + k4a);
        y2 += (h / 6.0) * (k1b + 2.0 * k2b + 2.0 * k3b + k4b);

        const double mag = std::max(std::abs(y1), std::abs(y2));
        if (mag > 1e80) {
            const double inv = 1.0 / mag;
            y1 *= inv;
            y2 *= inv;
            for (size_t k = 0; k <= i; ++k) out_p[k] *= inv;
        }
        out_p[i + 1] = y1;
    }

    cd y1_mt = y1;
    cd y2_mt = y2;
    const double dx_rem = std::log(r_mt / r[i_mt]);
    if (dx_rem > 1e-12 && i_mt + 1 < nr) {
        const double ra = r[i_mt];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ry[i_mt];
        const double frac = dx_rem / h;
        const cd vb = interp_v_cubic(r, v_ry, i_mt, n_valid, frac, rb);
        const cd vm = interp_v_cubic(r, v_ry, i_mt, n_valid, 0.5 * frac, rm);

        auto rhs = [&](double rr, cd vv, cd u1, cd u2, cd& du1, cd& du2) {
            du1 = u2;
            du2 = u2 + (ll1 + (rr * rr) * (vv - e_tot_ry)) * u1;
        };
        cd k1a, k1b, k2a, k2b, k3a, k3b, k4a, k4b;
        rhs(ra, va, y1_mt, y2_mt, k1a, k1b);
        rhs(rm, vm, y1_mt + 0.5 * dx_rem * k1a, y2_mt + 0.5 * dx_rem * k1b, k2a, k2b);
        rhs(rm, vm, y1_mt + 0.5 * dx_rem * k2a, y2_mt + 0.5 * dx_rem * k2b, k3a, k3b);
        rhs(rb, vb, y1_mt + dx_rem * k3a, y2_mt + dx_rem * k3b, k4a, k4b);

        y1_mt += (dx_rem / 6.0) * (k1a + 2.0 * k2a + 2.0 * k3a + k4a);
        y2_mt += (dx_rem / 6.0) * (k1b + 2.0 * k2b + 2.0 * k3b + k4b);
    }

    *out_p_mt = y1_mt;
    *out_log_deriv = (y2_mt / y1_mt - 1.0) / r_mt;
}

/* Koelling-Harmon scalar-relativistic coupled (P, Phi) in Hartree atomic units */
void integrate_sr_channel(
    int l,
    int z,
    double c_au,
    double r_mt,
    size_t i_mt,
    size_t n_valid,
    double h,
    cd e_tot_ha,
    const std::vector<double>& r,
    const std::vector<cd>& v_ha,
    cd* out_log_deriv,
    std::vector<cd>& out_p,
    std::vector<cd>& out_q,
    cd* out_p_mt) {
    const size_t nr = r.size();
    out_p.assign(nr, cd(0.0, 0.0));
    out_q.assign(nr, cd(0.0, 0.0));

    const double ll1 = static_cast<double>(l) * static_cast<double>(l + 1);
    const double two_c2 = 2.0 * c_au * c_au;
    const double inv_2c2 = 1.0 / two_c2;
    const double zeta = static_cast<double>(z) / c_au;
    const double r0 = r[0];

    cd p(1.0, 0.0);
    cd phi(0.0, 0.0);
    if (z > 0) {
        const double gamma = std::sqrt(std::max(1e-12, ll1 + 1.0 - zeta * zeta));
        const double c2_over_z = (c_au * c_au) / static_cast<double>(z);
        phi = cd(c2_over_z * (gamma - 1.0), 0.0);
    } else {
        const cd m0 = 1.0 + (e_tot_ha - v_ha[0]) * inv_2c2;
        if (l == 0) {
            phi = r0 * (v_ha[0] - e_tot_ha) / 3.0;
        } else {
            phi = static_cast<double>(l) / (2.0 * r0 * m0);
        }
    }
    out_p[0] = p;
    out_q[0] = phi / c_au; /* small component scale Q ~ Phi / c */

    auto rhs = [&](double rr, cd vv, cd pp, cd ph, cd& dp, cd& dph) {
        const cd rM = rr * (1.0 + (e_tot_ha - vv) * inv_2c2);
        dp = pp + 2.0 * rM * ph;
        dph = (ll1 / (2.0 * rM) + rr * (vv - e_tot_ha)) * pp - ph;
    };

    for (size_t i = 0; i < i_mt; ++i) {
        const double ra = r[i];
        const double rb = r[i + 1];
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i];
        const cd vb = v_ha[i + 1];
        const cd vm = interp_v_cubic(r, v_ha, i, n_valid, 0.5, rm);

        cd k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(ra, va, p, phi, k1p, k1q);
        rhs(rm, vm, p + 0.5 * h * k1p, phi + 0.5 * h * k1q, k2p, k2q);
        rhs(rm, vm, p + 0.5 * h * k2p, phi + 0.5 * h * k2q, k3p, k3q);
        rhs(rb, vb, p + h * k3p, phi + h * k3q, k4p, k4q);

        p += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        phi += (h / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);

        const double mag = std::max(std::abs(p), std::abs(phi));
        if (mag > 1e80) {
            const double inv = 1.0 / mag;
            p *= inv;
            phi *= inv;
            for (size_t k = 0; k <= i; ++k) {
                out_p[k] *= inv;
                out_q[k] *= inv;
            }
        }
        out_p[i + 1] = p;
        out_q[i + 1] = phi / c_au;
    }

    cd p_mt = p;
    cd phi_mt = phi;
    cd v_mt = v_ha[i_mt];
    const double dx_rem = std::log(r_mt / r[i_mt]);
    if (dx_rem > 1e-12 && i_mt + 1 < nr) {
        const double ra = r[i_mt];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i_mt];
        const double frac = dx_rem / h;
        v_mt = interp_v_cubic(r, v_ha, i_mt, n_valid, frac, rb);
        const cd vm = interp_v_cubic(r, v_ha, i_mt, n_valid, 0.5 * frac, rm);

        cd k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(ra, va, p_mt, phi_mt, k1p, k1q);
        rhs(rm, vm, p_mt + 0.5 * dx_rem * k1p, phi_mt + 0.5 * dx_rem * k1q, k2p, k2q);
        rhs(rm, vm, p_mt + 0.5 * dx_rem * k2p, phi_mt + 0.5 * dx_rem * k2q, k3p, k3q);
        rhs(rb, v_mt, p_mt + dx_rem * k3p, phi_mt + dx_rem * k3q, k4p, k4q);

        p_mt += (dx_rem / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        phi_mt += (dx_rem / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);
    }

    const cd m_mt = 1.0 + (e_tot_ha - v_mt) * inv_2c2;
    *out_p_mt = p_mt;
    *out_log_deriv = (2.0 * m_mt * phi_mt) / p_mt;
}

/* Full Dirac coupled (P_kappa, Q_kappa) in Hartree atomic units */
void integrate_dirac_channel(
    int kappa,
    int z,
    double c_au,
    double r_mt,
    size_t i_mt,
    size_t n_valid,
    double h,
    cd e_tot_ha,
    const std::vector<double>& r,
    const std::vector<cd>& v_ha,
    cd v0_ha,
    cd* out_log_deriv,
    std::vector<cd>& out_p,
    std::vector<cd>& out_q,
    cd* out_p_mt) {
    const size_t nr = r.size();
    out_p.assign(nr, cd(0.0, 0.0));
    out_q.assign(nr, cd(0.0, 0.0));

    const double kap = static_cast<double>(kappa);
    const double zeta = static_cast<double>(z) / c_au;
    const double gamma = std::sqrt(std::max(1e-12, kap * kap - zeta * zeta));
    const double two_c = 2.0 * c_au;
    const double inv_c = 1.0 / c_au;
    const double r0 = r[0];

    cd p(0.0, 0.0), q(0.0, 0.0);
    if (z == 0) {
        const cd emv0 = e_tot_ha - v_ha[0];
        if (kappa < 0) {
            p = cd(1.0, 0.0);
            q = -r0 * (emv0 * inv_c) / (2.0 * std::abs(kap) + 1.0);
        } else {
            q = cd(1.0, 0.0);
            p = r0 * (two_c + emv0 * inv_c) / (2.0 * kap + 1.0);
        }
    } else if (kappa < 0) {
        p = cd(1.0, 0.0);
        q = -(cd(zeta, 0.0) + r0 * e_tot_ha * inv_c) / (gamma - kap);
    } else {
        q = cd(1.0, 0.0);
        p = (cd(zeta, 0.0) + r0 * (two_c + e_tot_ha * inv_c)) / (gamma + kap);
    }
    out_p[0] = p;
    out_q[0] = q;

    auto rhs = [&](double rr, cd vv, cd pp, cd qq, cd& dp, cd& dq) {
        const cd emv_c = (e_tot_ha - vv) * inv_c;
        dp = -kap * pp + rr * (two_c + emv_c) * qq;
        dq = kap * qq - rr * emv_c * pp;
    };

    for (size_t i = 0; i < i_mt; ++i) {
        const double ra = r[i];
        const double rb = r[i + 1];
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i];
        const cd vb = v_ha[i + 1];
        const cd vm = interp_v_cubic(r, v_ha, i, n_valid, 0.5, rm);

        cd k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(ra, va, p, q, k1p, k1q);
        rhs(rm, vm, p + 0.5 * h * k1p, q + 0.5 * h * k1q, k2p, k2q);
        rhs(rm, vm, p + 0.5 * h * k2p, q + 0.5 * h * k2q, k3p, k3q);
        rhs(rb, vb, p + h * k3p, q + h * k3q, k4p, k4q);

        p += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        q += (h / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);

        const double mag = std::max(std::abs(p), std::abs(q));
        if (mag > 1e80) {
            const double inv = 1.0 / mag;
            p *= inv;
            q *= inv;
            for (size_t k = 0; k <= i; ++k) {
                out_p[k] *= inv;
                out_q[k] *= inv;
            }
        }
        out_p[i + 1] = p;
        out_q[i + 1] = q;
    }

    cd p_mt = p;
    cd q_mt = q;
    const double dx_rem = std::log(r_mt / r[i_mt]);
    if (dx_rem > 1e-12 && i_mt + 1 < nr) {
        const double ra = r[i_mt];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i_mt];
        const double frac = dx_rem / h;
        const cd vb = interp_v_cubic(r, v_ha, i_mt, n_valid, frac, rb);
        const cd vm = interp_v_cubic(r, v_ha, i_mt, n_valid, 0.5 * frac, rm);

        cd k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(ra, va, p_mt, q_mt, k1p, k1q);
        rhs(rm, vm, p_mt + 0.5 * dx_rem * k1p, q_mt + 0.5 * dx_rem * k1q, k2p, k2q);
        rhs(rm, vm, p_mt + 0.5 * dx_rem * k2p, q_mt + 0.5 * dx_rem * k2q, k3p, k3q);
        rhs(rb, vb, p_mt + dx_rem * k3p, q_mt + dx_rem * k3q, k4p, k4q);

        p_mt += (dx_rem / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        q_mt += (dx_rem / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);
    }

    *out_p_mt = p_mt;
    *out_log_deriv = (-kap - 1.0) / r_mt + (two_c + (e_tot_ha - v0_ha) * inv_c) * (q_mt / p_mt);
}

}  // namespace

int choose_energy_lmax(
    const mt::PrototypePotential& proto,
    double k_re,
    const ContinuumOptions& opt) {
    const int cap = std::clamp(opt.max_tl, 0, 64);
    if (opt.lmax_mode == LmaxMode::Imposed) {
        return std::clamp(opt.imposed_lmax, 0, cap);
    }
    const int kr_int = static_cast<int>(std::ceil(std::max(0.5, k_re) * proto.r_mt_bohr));
    return std::clamp(kr_int + 8, 4, cap);
}

double imfp_bohr_to_vim_ry(
    double e_tot_ry,
    double v0_re_ry,
    double imfp_bohr,
    RelativisticMode mode) {
    if (imfp_bohr <= 0.0) return 0.0;
    const double k2_target = 0.5 / imfp_bohr;
    const double e_delta = e_tot_ry - v0_re_ry;
    const double k1_nr = std::sqrt(std::max(1e-16, e_delta + k2_target * k2_target));
    double v_im = 2.0 * k1_nr * k2_target;
    if (mode == RelativisticMode::NR) {
        return v_im;
    }
    const double c_au = TARIS_SPEED_OF_LIGHT_AU;
    const double inv_2c2 = 1.0 / (2.0 * c_au * c_au);
    const double inv_4c2 = 0.5 * inv_2c2;
    v_im /= std::max(1.0, 1.0 + std::max(0.0, e_delta) * inv_2c2);
    for (int it = 0; it < 6; ++it) {
        const cd de(e_delta, v_im);
        const cd k2 = de * (1.0 + de * inv_4c2);
        cd k = std::sqrt(k2);
        if (k.imag() < 0.0) k = -k;
        const double f = k.imag() - k2_target;
        if (std::abs(f) <= 1e-15 * std::max(1.0, k2_target)) break;
        const cd dk_dv = cd(0.0, 1.0) * (1.0 + de * inv_2c2) / (2.0 * k);
        const double df = dk_dv.imag();
        if (std::abs(df) < 1e-30) break;
        v_im = std::max(0.0, v_im - f / df);
    }
    return v_im;
}

PrototypeEnergyScattering solve_prototype_continuum(
    const mt::MuffinTinModel& mt,
    int proto_idx,
    int energy_idx,
    double e_kin_ry,
    const ContinuumOptions& opt,
    int lmax_override) {
    const auto& proto = mt.prototypes[static_cast<size_t>(proto_idx)];
    const size_t nr = proto.r.size();
    const double gamma = std::max(0.0, opt.gamma_ry);

    /* Locate last mesh index <= r_mt before evaluating V_opt(r) up to i_mt + 2 */
    size_t i_mt = 0;
    while (i_mt + 1 < nr && proto.r[i_mt + 1] <= proto.r_mt_bohr) {
        ++i_mt;
    }
    const size_t i_eval_max = std::min(nr, i_mt + 3);

    double v0_re_xc = 0.0, v0_im_xc = 0.0;
    mt::eval_exchange_correlation(mt.xc, mt.rs_int, e_kin_ry, mt.alpha_xalpha, &v0_re_xc, &v0_im_xc);
    double vx_static = 0.0;
    mt::eval_exchange_correlation(mt::XcType::XAlphaReal, mt.rs_int, 0.0, mt.alpha_xalpha, &vx_static, nullptr);

    const double v0_re_val = (mt.v_cons_ry - vx_static) + v0_re_xc + opt.v0_shift_ry;
    const double e_tot_val = e_kin_ry + mt.ef_tr_ry;
    const bool use_imfp_override =
        (energy_idx >= 0) &&
        (static_cast<size_t>(energy_idx) < opt.imfp_override_bohr.size()) &&
        (opt.imfp_override_bohr[static_cast<size_t>(energy_idx)] > 0.0);
    double v_im_total_ry = gamma + v0_im_xc;
    double v_im_override_ry = -1.0;
    if (use_imfp_override) {
        v_im_total_ry = imfp_bohr_to_vim_ry(
            e_tot_val, v0_re_val, opt.imfp_override_bohr[static_cast<size_t>(energy_idx)], opt.mode);
        v_im_override_ry = v_im_total_ry;
    }

    /* Evaluate optical potential V_opt(r) = V_re(r) - i * |V_im(r)| (e^{+ikr} absorption) */
    std::vector<cd> v_ry(nr, cd(0.0, 0.0));
    std::vector<cd> v_ha(nr, cd(0.0, 0.0));
    for (size_t i = 0; i < i_eval_max; ++i) {
        const double ri = proto.r[i];
        const double rho_i = std::max(1e-30, proto.rho_rad[i] / (4.0 * kPi * ri * ri));
        const double rs_i = std::cbrt(3.0 / (4.0 * kPi * rho_i));
        double vxc_re = 0.0, vxc_im = 0.0;
        mt::eval_exchange_correlation(mt.xc, rs_i, e_kin_ry, mt.alpha_xalpha, &vxc_re, &vxc_im);
        const double im_mag = use_imfp_override ? v_im_override_ry : (gamma + vxc_im);
        v_ry[i] = cd(proto.v_coul_ry[i] + vxc_re, -im_mag);
        v_ha[i] = 0.5 * v_ry[i];
    }

    const cd v0_ry(v0_re_val, -v_im_total_ry);
    const cd v0_ha = 0.5 * v0_ry;

    /* Internal energy relative to muffin-tin crystal reference */
    const cd e_tot_ry(e_tot_val, 0.0);
    const cd e_tot_ha = 0.5 * e_tot_ry;
    const cd de_ry = e_tot_ry - v0_ry;

    const double c_au = TARIS_SPEED_OF_LIGHT_AU;
    cd k2 = de_ry;
    if (opt.mode != RelativisticMode::NR) {
        const cd de_ha = 0.5 * de_ry;
        k2 = de_ry * (1.0 + de_ha / (2.0 * c_au * c_au));
    }
    cd k_eff = std::sqrt(k2);
    if (k_eff.imag() < 0.0) k_eff = -k_eff;
    if (std::abs(k_eff) < 1e-6) k_eff = cd(1e-6, 0.0);

    const int l_cap = (lmax_override >= 0)
        ? std::clamp(lmax_override, 0, 64)
        : choose_energy_lmax(proto, k_eff.real(), opt);

    /* Free spherical Bessel/Neumann functions at z = k_eff * R_MT */
    const cd z_mt = k_eff * proto.r_mt_bohr;
    std::vector<double> jr(l_cap + 1), ji(l_cap + 1), yr(l_cap + 1), yi(l_cap + 1);
    std::vector<double> djr(l_cap + 1), dji(l_cap + 1), dyr(l_cap + 1), dyi(l_cap + 1);
    detail::complex_bessel_jy_impl(
        z_mt.real(), z_mt.imag(), l_cap,
        jr.data(), ji.data(), yr.data(), yi.data(),
        djr.data(), dji.data(), dyr.data(), dyi.data());

    const double h = std::log(proto.r.back() / proto.r.front()) / static_cast<double>(nr - 1);

    PrototypeEnergyScattering out{};
    out.proto_idx = proto_idx;
    out.energy_idx = energy_idx;
    out.e_kin_ry = e_kin_ry;
    out.k_eff = k_eff;
    out.v0_ry = v0_ry;

    const cd i_unit(0.0, 1.0);
    int consecutive_small = 0;

    for (int l = 0; l <= l_cap; ++l) {
        const cd j_l(jr[l], ji[l]);
        const cd y_l(yr[l], yi[l]);
        const cd dj_l(djr[l], dji[l]);
        const cd dy_l(dyr[l], dyi[l]);
        const cd h_plus = j_l + i_unit * y_l;

        EnergyChannelResult ch{};
        ch.l = l;

        if (opt.mode == RelativisticMode::NR) {
            cd log_d, p_mt;
            integrate_nr_channel(l, proto.z, proto.r_mt_bohr, i_mt, i_eval_max, h, e_tot_ry, proto.r, v_ry,
                                 &log_d, ch.p_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_d, &ch.delta);
            if (opt.real_phases_only) {
                const double dre = ch.delta.real();
                ch.delta = cd(dre, 0.0);
                ch.t = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
            }
            ch.t_minus = ch.t;
            ch.delta_minus = ch.delta;

            const cd ext_mt = proto.r_mt_bohr * (j_l + i_unit * ch.t * h_plus);
            const cd norm = (std::abs(p_mt) > 1e-300) ? (ext_mt / p_mt) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) ch.p_plus[k] *= norm;
            ch.q_plus.assign(nr, cd(0.0, 0.0));
            ch.p_minus = ch.p_plus;
            ch.q_minus = ch.q_plus;
        } else if (opt.mode == RelativisticMode::SR) {
            cd log_d, p_mt;
            integrate_sr_channel(l, proto.z, c_au, proto.r_mt_bohr, i_mt, i_eval_max, h, e_tot_ha, proto.r, v_ha,
                                 &log_d, ch.p_plus, ch.q_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_d, &ch.delta);
            if (opt.real_phases_only) {
                const double dre = ch.delta.real();
                ch.delta = cd(dre, 0.0);
                ch.t = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
            }
            ch.t_minus = ch.t;
            ch.delta_minus = ch.delta;

            const cd ext_mt = proto.r_mt_bohr * (j_l + i_unit * ch.t * h_plus);
            const cd norm = (std::abs(p_mt) > 1e-300) ? (ext_mt / p_mt) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) {
                ch.p_plus[k] *= norm;
                ch.q_plus[k] *= norm;
            }
            ch.p_minus = ch.p_plus;
            ch.q_minus = ch.q_plus;
        } else {
            /* SO Dirac: kappa = -l - 1 (j = l + 1/2) and kappa = +l (j = l - 1/2 for l >= 1) */
            cd log_dp, p_mtp;
            integrate_dirac_channel(-(l + 1), proto.z, c_au, proto.r_mt_bohr, i_mt, i_eval_max, h, e_tot_ha,
                                    proto.r, v_ha, v0_ha, &log_dp, ch.p_plus, ch.q_plus, &p_mtp);
            const cd tan_dp = matching_tan_delta(k_eff, log_dp, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_dp, &ch.delta);
            if (opt.real_phases_only) {
                const double dre = ch.delta.real();
                ch.delta = cd(dre, 0.0);
                ch.t = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
            }
            const cd ext_p = proto.r_mt_bohr * (j_l + i_unit * ch.t * h_plus);
            const cd norm_p = (std::abs(p_mtp) > 1e-300) ? (ext_p / p_mtp) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) {
                ch.p_plus[k] *= norm_p;
                ch.q_plus[k] *= norm_p;
            }

            if (l >= 1) {
                cd log_dm, p_mtm;
                integrate_dirac_channel(l, proto.z, c_au, proto.r_mt_bohr, i_mt, i_eval_max, h, e_tot_ha,
                                        proto.r, v_ha, v0_ha, &log_dm, ch.p_minus, ch.q_minus, &p_mtm);
                const cd tan_dm = matching_tan_delta(k_eff, log_dm, j_l, y_l, dj_l, dy_l);
                ch.t_minus = tan_delta_to_t(tan_dm, &ch.delta_minus);
                if (opt.real_phases_only) {
                    const double dre = ch.delta_minus.real();
                    ch.delta_minus = cd(dre, 0.0);
                    ch.t_minus = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
                }
                const cd ext_m = proto.r_mt_bohr * (j_l + i_unit * ch.t_minus * h_plus);
                const cd norm_m = (std::abs(p_mtm) > 1e-300) ? (ext_m / p_mtm) : cd(1.0, 0.0);
                for (size_t k = 0; k <= i_mt; ++k) {
                    ch.p_minus[k] *= norm_m;
                    ch.q_minus[k] *= norm_m;
                }
            } else {
                ch.t_minus = cd(0.0, 0.0);
                ch.delta_minus = cd(0.0, 0.0);
                ch.p_minus.assign(nr, cd(0.0, 0.0));
                ch.q_minus.assign(nr, cd(0.0, 0.0));
            }
        }

        const double mag_t = std::max(std::abs(ch.t), std::abs(ch.t_minus));
        out.channels.push_back(std::move(ch));

        if (opt.lmax_mode == LmaxMode::TrueKe && lmax_override < 0) {
            if (static_cast<double>(l) > std::max(1.0, k_eff.real()) * proto.r_mt_bohr + 1.0 &&
                mag_t < opt.tl_threshold) {
                ++consecutive_small;
                if (consecutive_small >= 2) break;
            } else {
                consecutive_small = 0;
            }
        }
    }

    out.lmax_used = static_cast<int>(out.channels.size()) - 1;
    return out;
}

TMatrixSolution compute_tmatrix(
    const mt::MuffinTinModel& mt,
    const std::vector<double>& energies_ry,
    const ContinuumOptions& opt,
    int* out_err) {
    return compute_tmatrix_ex(
        mt, energies_ry, opt, 0 /* Cpu */, 0 /* Fp64 */,
        nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, out_err);
}

TMatrixSolution compute_tmatrix_ex(
    const mt::MuffinTinModel& mt,
    const std::vector<double>& energies_ry,
    const ContinuumOptions& opt,
    int backend,
    int precision,
    int* out_backend_used,
    int* out_precision_used,
    int* out_promoted_l_count,
    double* out_gpu_ms,
    double* out_peak_vram_mb,
    double* out_max_unitarity_err,
    int* out_err) {
    if (out_backend_used) *out_backend_used = 0;
    if (out_precision_used) *out_precision_used = precision;
    if (out_promoted_l_count) *out_promoted_l_count = 0;
    if (out_gpu_ms) *out_gpu_ms = 0.0;
    if (out_peak_vram_mb) *out_peak_vram_mb = 0.0;
    if (out_max_unitarity_err) *out_max_unitarity_err = 0.0;

    TMatrixSolution sol{};
    if (mt.prototypes.empty() || energies_ry.empty()) {
        if (out_err) *out_err = 1;
        return sol;
    }

    bool use_gpu = false;
    if (backend == 1 /* Gpu */) {
        if (!taris::gpu::is_available()) {
            if (out_err) *out_err = 90;
            return sol;
        }
        use_gpu = true;
    } else if (backend == 2 /* Auto */) {
        use_gpu = taris::gpu::is_available() &&
                  (energies_ry.size() * mt.prototypes.size() >= 16);
    }

    if (use_gpu) {
        taris::gpu::GpuTelemetry tel{};
        const int grc = taris::gpu::compute_tmatrix_gpu(mt, energies_ry, opt, precision, sol, &tel);
        if (out_err) *out_err = grc;
        if (grc != 0) return {};
        if (out_backend_used) *out_backend_used = 1;
        if (out_precision_used) *out_precision_used = tel.precision_used;
        if (out_promoted_l_count) *out_promoted_l_count = tel.promoted_l_count;
        if (out_gpu_ms) *out_gpu_ms = tel.cont_gpu_ms;
        if (out_peak_vram_mb) *out_peak_vram_mb = tel.peak_vram_mb;
        if (out_max_unitarity_err) *out_max_unitarity_err = tel.max_unitarity_err;
        return sol;
    }

    sol.options = opt;
    sol.energies_ry = energies_ry;
    sol.n_energies = static_cast<int>(energies_ry.size());
    sol.n_prototypes = static_cast<int>(mt.prototypes.size());
    sol.table.resize(static_cast<size_t>(sol.n_energies) * static_cast<size_t>(sol.n_prototypes));
    sol.k_eff_per_energy.resize(static_cast<size_t>(sol.n_energies));
    sol.v0_ry_per_energy.resize(static_cast<size_t>(sol.n_energies));

    int l_max_ke_override = -1;
    if (opt.lmax_mode == LmaxMode::MaxKe) {
        const double e_max = *std::max_element(energies_ry.begin(), energies_ry.end());
        double r_max_mt = 0.0;
        for (const auto& p : mt.prototypes) r_max_mt = std::max(r_max_mt, p.r_mt_bohr);
        const double k_approx = std::sqrt(std::max(1.0, e_max + mt.ef_tr_ry - (mt.v_cons_ry + opt.v0_shift_ry)));
        l_max_ke_override = std::clamp(
            static_cast<int>(std::ceil(k_approx * r_max_mt)) + 8,
            4,
            std::clamp(opt.max_tl, 0, 64));
    }

    const int total = sol.n_energies * sol.n_prototypes;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(total > 1)
#endif
    for (int idx = 0; idx < total; ++idx) {
        const int ie = idx / sol.n_prototypes;
        const int ip = idx % sol.n_prototypes;
        sol.table[static_cast<size_t>(idx)] = solve_prototype_continuum(
            mt, ip, ie, energies_ry[static_cast<size_t>(ie)], opt, l_max_ke_override);
    }

    int global_l = 0;
    for (int ie = 0; ie < sol.n_energies; ++ie) {
        for (int ip = 0; ip < sol.n_prototypes; ++ip) {
            const auto& res = sol.table[static_cast<size_t>(ie) * static_cast<size_t>(sol.n_prototypes) +
                                        static_cast<size_t>(ip)];
            global_l = std::max(global_l, res.lmax_used);
            if (ip == 0) {
                sol.k_eff_per_energy[static_cast<size_t>(ie)] = res.k_eff;
                sol.v0_ry_per_energy[static_cast<size_t>(ie)] = res.v0_ry;
            }
        }
    }
    sol.max_l_global = global_l;
    if (out_max_unitarity_err) {
        bool has_imfp_override = false;
        for (double lam : opt.imfp_override_bohr) {
            if (lam > 0.0) { has_imfp_override = true; break; }
        }
        const bool is_real_pot = opt.real_phases_only || ((!has_imfp_override) && (opt.gamma_ry <= 0.0) && (
            mt.xc == mt::XcType::XAlphaReal ||
            mt.xc == mt::XcType::DiracHaraReal ||
            mt.xc == mt::XcType::HedinLundqvistReal));
        double max_u = 0.0;
        for (const auto& entry : sol.table) {
            for (const auto& ch : entry.channels) {
                const double mag2 = std::norm(ch.t);
                const double err = is_real_pot ? std::abs(ch.t.imag() - mag2)
                                               : std::max(0.0, mag2 - ch.t.imag());
                max_u = std::max(max_u, err);
                if (opt.mode == RelativisticMode::SO && ch.l >= 1) {
                    const double mag2m = std::norm(ch.t_minus);
                    const double errm = is_real_pot ? std::abs(ch.t_minus.imag() - mag2m)
                                                    : std::max(0.0, mag2m - ch.t_minus.imag());
                    max_u = std::max(max_u, errm);
                }
            }
        }
        *out_max_unitarity_err = max_u;
    }
    if (out_err) *out_err = 0;
    return sol;
}

namespace {

cd gregory_loggrid_dipole(
    const double* bound_p,
    const double* bound_q,
    const std::vector<cd>& cont_p,
    const std::vector<cd>& cont_q,
    const std::vector<double>& r,
    size_t i_mt,
    double h,
    bool include_q) {
    const size_t n = i_mt + 1;
    std::vector<cd> g(n);
    for (size_t k = 0; k < n; ++k) {
        const double rk = r[k];
        cd val = bound_p[k] * cont_p[k];
        if (include_q && bound_q && k < cont_q.size()) {
            val += bound_q[k] * cont_q[k];
        }
        g[k] = val * (rk * rk);
    }
    if (n < 2) return cd(0.0, 0.0);
    if (n < 8) {
        cd s = 0.5 * (g.front() + g.back());
        for (size_t i = 1; i + 1 < n; ++i) s += g[i];
        return s * h;
    }
    cd sum(0.0, 0.0);
    sum += (9.0 / 24.0) * (g[0] + g[n - 1]);
    sum += (28.0 / 24.0) * (g[1] + g[n - 2]);
    sum += (23.0 / 24.0) * (g[2] + g[n - 3]);
    for (size_t i = 3; i + 3 < n; ++i) {
        sum += g[i];
    }
    return sum * h;
}

}  // namespace

int solve_custom_potential_continuum(
    size_t nr,
    const double* r_bohr,
    double r_mt_bohr,
    int z_cusp,
    const double* v_re_ry,
    const double* v_im_mag_ry,
    double e_tot_ry_val,
    double v0_re_ry_val,
    double v0_im_mag_ry_val,
    RelativisticMode mode,
    int lmax,
    int rad_l_target,
    const double* bound_p,
    const double* bound_q,
    cd* out_k_eff,
    double* out_t_re,
    double* out_t_im,
    double* out_t_minus_re,
    double* out_t_minus_im,
    double* out_delta_re,
    double* out_delta_im,
    double* out_delta_minus_re,
    double* out_delta_minus_im,
    cd* out_e1) {
    if (nr < 8 || !r_bohr || !v_re_ry || r_bohr[0] <= 0.0 ||
        r_mt_bohr <= r_bohr[0] || lmax < 0 || lmax > 64) {
        return 1;
    }

    std::vector<double> r(r_bohr, r_bohr + nr);
    std::vector<cd> v_ry(nr), v_ha(nr);
    for (size_t i = 0; i < nr; ++i) {
        const double vim = v_im_mag_ry ? -std::abs(v_im_mag_ry[i]) : 0.0;
        v_ry[i] = cd(v_re_ry[i], vim);
        v_ha[i] = 0.5 * v_ry[i];
    }

    size_t i_mt = 0;
    while (i_mt + 1 < nr && r[i_mt + 1] <= r_mt_bohr) {
        ++i_mt;
    }
    const double h = std::log(r.back() / r.front()) / static_cast<double>(nr - 1);

    const cd v0_ry(v0_re_ry_val, -std::abs(v0_im_mag_ry_val));
    const cd v0_ha = 0.5 * v0_ry;
    const cd e_tot_ry(e_tot_ry_val, 0.0);
    const cd e_tot_ha = 0.5 * e_tot_ry;
    const cd de_ry = e_tot_ry - v0_ry;

    const double c_au = TARIS_SPEED_OF_LIGHT_AU;
    cd k2 = de_ry;
    if (mode != RelativisticMode::NR) {
        const cd de_ha = 0.5 * de_ry;
        k2 = de_ry * (1.0 + de_ha / (2.0 * c_au * c_au));
    }
    cd k_eff = std::sqrt(k2);
    if (k_eff.imag() < 0.0) k_eff = -k_eff;
    if (std::abs(k_eff) < 1e-8) k_eff = cd(1e-8, 0.0);
    if (out_k_eff) *out_k_eff = k_eff;

    const cd z_mt = k_eff * r_mt_bohr;
    std::vector<double> jr(lmax + 1), ji(lmax + 1), yr(lmax + 1), yi(lmax + 1);
    std::vector<double> djr(lmax + 1), dji(lmax + 1), dyr(lmax + 1), dyi(lmax + 1);
    if (detail::complex_bessel_jy_impl(
            z_mt.real(), z_mt.imag(), lmax,
            jr.data(), ji.data(), yr.data(), yi.data(),
            djr.data(), dji.data(), dyr.data(), dyi.data()) != 0) {
        return 2;
    }

    const cd i_unit(0.0, 1.0);
    if (out_e1) *out_e1 = cd(0.0, 0.0);

    for (int l = 0; l <= lmax; ++l) {
        const cd j_l(jr[l], ji[l]);
        const cd y_l(yr[l], yi[l]);
        const cd dj_l(djr[l], dji[l]);
        const cd dy_l(dyr[l], dyi[l]);
        const cd h_plus = j_l + i_unit * y_l;

        cd t(0.0, 0.0), tm(0.0, 0.0), del(0.0, 0.0), delm(0.0, 0.0);
        std::vector<cd> p_plus, q_plus, p_minus, q_minus;

        if (mode == RelativisticMode::NR) {
            cd log_d, p_mt;
            integrate_nr_channel(l, z_cusp, r_mt_bohr, i_mt, nr, h, e_tot_ry, r, v_ry,
                                 &log_d, p_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            t = tan_delta_to_t(tan_d, &del);
            tm = t;
            delm = del;
            const cd ext_mt = r_mt_bohr * (j_l + i_unit * t * h_plus);
            const cd norm = (std::abs(p_mt) > 1e-300) ? (ext_mt / p_mt) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) p_plus[k] *= norm;
        } else if (mode == RelativisticMode::SR) {
            cd log_d, p_mt;
            integrate_sr_channel(l, z_cusp, c_au, r_mt_bohr, i_mt, nr, h, e_tot_ha, r, v_ha,
                                 &log_d, p_plus, q_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            t = tan_delta_to_t(tan_d, &del);
            tm = t;
            delm = del;
            const cd ext_mt = r_mt_bohr * (j_l + i_unit * t * h_plus);
            const cd norm = (std::abs(p_mt) > 1e-300) ? (ext_mt / p_mt) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) {
                p_plus[k] *= norm;
                q_plus[k] *= norm;
            }
        } else {
            cd log_dp, p_mtp;
            integrate_dirac_channel(-(l + 1), z_cusp, c_au, r_mt_bohr, i_mt, nr, h, e_tot_ha,
                                    r, v_ha, v0_ha, &log_dp, p_plus, q_plus, &p_mtp);
            const cd tan_dp = matching_tan_delta(k_eff, log_dp, j_l, y_l, dj_l, dy_l);
            t = tan_delta_to_t(tan_dp, &del);
            const cd ext_p = r_mt_bohr * (j_l + i_unit * t * h_plus);
            const cd norm_p = (std::abs(p_mtp) > 1e-300) ? (ext_p / p_mtp) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) {
                p_plus[k] *= norm_p;
                q_plus[k] *= norm_p;
            }
            if (l >= 1) {
                cd log_dm, p_mtm;
                integrate_dirac_channel(l, z_cusp, c_au, r_mt_bohr, i_mt, nr, h, e_tot_ha,
                                        r, v_ha, v0_ha, &log_dm, p_minus, q_minus, &p_mtm);
                const cd tan_dm = matching_tan_delta(k_eff, log_dm, j_l, y_l, dj_l, dy_l);
                tm = tan_delta_to_t(tan_dm, &delm);
            }
        }

        if (out_t_re) out_t_re[l] = t.real();
        if (out_t_im) out_t_im[l] = t.imag();
        if (out_t_minus_re) out_t_minus_re[l] = tm.real();
        if (out_t_minus_im) out_t_minus_im[l] = tm.imag();
        if (out_delta_re) out_delta_re[l] = del.real();
        if (out_delta_im) out_delta_im[l] = del.imag();
        if (out_delta_minus_re) out_delta_minus_re[l] = delm.real();
        if (out_delta_minus_im) out_delta_minus_im[l] = delm.imag();

        if (out_e1 && bound_p && l == rad_l_target) {
            *out_e1 = gregory_loggrid_dipole(
                bound_p, bound_q, p_plus, q_plus, r, i_mt, h, mode != RelativisticMode::NR);
        }
    }
    return 0;
}

}  // namespace taris::cont
