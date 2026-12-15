#include "taris/continuum.hpp"
#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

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

/* Solve complex NR Schrodinger equation on log mesh r[0..i_mt], then take a partial
 * final RK4 step from r[i_mt] to exact r_mt. Returns (log_deriv at r_mt, p_vec[0..nr-1],
 * p'(R_MT) normalized inside p_vec so P(R_MT) = p_mt).
 */
void integrate_nr_channel(
    int l,
    int z,
    double r_mt,
    size_t i_mt,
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
        const cd vm = 0.5 * (ra * va + rb * vb) / rm;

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
        const double r1 = r[i_mt + 1];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ry[i_mt];
        const cd v1 = v_ry[i_mt + 1];
        const double frac = dx_rem / h;
        const cd vb = (ra * va * (1.0 - frac) + r1 * v1 * frac) / rb;
        const cd vm = 0.5 * (ra * va + rb * vb) / rm;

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
        phi = static_cast<double>(l) / (2.0 * r0 * m0);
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
        const cd vm = 0.5 * (ra * va + rb * vb) / rm;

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
        const double r1 = r[i_mt + 1];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i_mt];
        const cd v1 = v_ha[i_mt + 1];
        const double frac = dx_rem / h;
        v_mt = (ra * va * (1.0 - frac) + r1 * v1 * frac) / rb;
        const cd vm = 0.5 * (ra * va + rb * v_mt) / rm;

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
    if (kappa < 0) {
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
        const cd vm = 0.5 * (ra * va + rb * vb) / rm;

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
        const double r1 = r[i_mt + 1];
        const double rb = r_mt;
        const double rm = std::sqrt(ra * rb);
        const cd va = v_ha[i_mt];
        const cd v1 = v_ha[i_mt + 1];
        const double frac = dx_rem / h;
        const cd vb = (ra * va * (1.0 - frac) + r1 * v1 * frac) / rb;
        const cd vm = 0.5 * (ra * va + rb * vb) / rm;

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

    /* Evaluate optical potential V_opt(r) = V_re(r) - i * |V_im(r)| (e^{+ikr} absorption) */
    std::vector<cd> v_ry(nr, cd(0.0, 0.0));
    std::vector<cd> v_ha(nr, cd(0.0, 0.0));
    for (size_t i = 0; i < i_eval_max; ++i) {
        const double ri = proto.r[i];
        const double rho_i = std::max(1e-30, proto.rho_rad[i] / (4.0 * kPi * ri * ri));
        const double rs_i = std::cbrt(3.0 / (4.0 * kPi * rho_i));
        double vxc_re = 0.0, vxc_im = 0.0;
        mt::eval_exchange_correlation(mt.xc, rs_i, e_kin_ry, mt.alpha_xalpha, &vxc_re, &vxc_im);
        v_ry[i] = cd(proto.v_coul_ry[i] + vxc_re, -(gamma + vxc_im));
        v_ha[i] = 0.5 * v_ry[i];
    }

    double v0_re_xc = 0.0, v0_im_xc = 0.0;
    mt::eval_exchange_correlation(mt.xc, mt.rs_int, e_kin_ry, mt.alpha_xalpha, &v0_re_xc, &v0_im_xc);
    double vx_static = 0.0;
    mt::eval_exchange_correlation(mt::XcType::XAlphaReal, mt.rs_int, 0.0, mt.alpha_xalpha, &vx_static, nullptr);

    const cd v0_ry((mt.v_cons_ry - vx_static) + v0_re_xc, -(gamma + v0_im_xc));
    const cd v0_ha = 0.5 * v0_ry;

    /* Internal energy relative to muffin-tin crystal reference */
    const cd e_tot_ry(e_kin_ry + mt.ef_tr_ry, 0.0);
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
            integrate_nr_channel(l, proto.z, proto.r_mt_bohr, i_mt, h, e_tot_ry, proto.r, v_ry,
                                 &log_d, ch.p_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_d, &ch.delta);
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
            integrate_sr_channel(l, proto.z, c_au, proto.r_mt_bohr, i_mt, h, e_tot_ha, proto.r, v_ha,
                                 &log_d, ch.p_plus, ch.q_plus, &p_mt);
            const cd tan_d = matching_tan_delta(k_eff, log_d, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_d, &ch.delta);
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
            integrate_dirac_channel(-(l + 1), proto.z, c_au, proto.r_mt_bohr, i_mt, h, e_tot_ha,
                                    proto.r, v_ha, v0_ha, &log_dp, ch.p_plus, ch.q_plus, &p_mtp);
            const cd tan_dp = matching_tan_delta(k_eff, log_dp, j_l, y_l, dj_l, dy_l);
            ch.t = tan_delta_to_t(tan_dp, &ch.delta);
            const cd ext_p = proto.r_mt_bohr * (j_l + i_unit * ch.t * h_plus);
            const cd norm_p = (std::abs(p_mtp) > 1e-300) ? (ext_p / p_mtp) : cd(1.0, 0.0);
            for (size_t k = 0; k <= i_mt; ++k) {
                ch.p_plus[k] *= norm_p;
                ch.q_plus[k] *= norm_p;
            }

            if (l >= 1) {
                cd log_dm, p_mtm;
                integrate_dirac_channel(l, proto.z, c_au, proto.r_mt_bohr, i_mt, h, e_tot_ha,
                                        proto.r, v_ha, v0_ha, &log_dm, ch.p_minus, ch.q_minus, &p_mtm);
                const cd tan_dm = matching_tan_delta(k_eff, log_dm, j_l, y_l, dj_l, dy_l);
                ch.t_minus = tan_delta_to_t(tan_dm, &ch.delta_minus);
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
    TMatrixSolution sol{};
    if (mt.prototypes.empty() || energies_ry.empty()) {
        if (out_err) *out_err = 1;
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
        const double k_approx = std::sqrt(std::max(1.0, e_max + mt.ef_tr_ry - mt.v_cons_ry));
        l_max_ke_override = std::clamp(
            static_cast<int>(std::ceil(k_approx * r_max_mt)) + 8,
            4,
            std::clamp(opt.max_tl, 0, 64));
    }

    int global_l = 0;
    for (int ie = 0; ie < sol.n_energies; ++ie) {
        for (int ip = 0; ip < sol.n_prototypes; ++ip) {
            auto res = solve_prototype_continuum(mt, ip, ie, energies_ry[static_cast<size_t>(ie)], opt, l_max_ke_override);
            global_l = std::max(global_l, res.lmax_used);
            if (ip == 0) {
                sol.k_eff_per_energy[static_cast<size_t>(ie)] = res.k_eff;
                sol.v0_ry_per_energy[static_cast<size_t>(ie)] = res.v0_ry;
            }
            sol.table[static_cast<size_t>(ie) * static_cast<size_t>(sol.n_prototypes) + static_cast<size_t>(ip)] =
                std::move(res);
        }
    }
    sol.max_l_global = global_l;
    if (out_err) *out_err = 0;
    return sol;
}

}  // namespace taris::cont
