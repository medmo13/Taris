#include "taris/atomic.hpp"
#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace taris::atomic {

namespace {

constexpr double kPi = 3.14159265358979323846;

/**
 * Integrate one radial Dirac eigenstate (P, Q) for trial energy eps (Hartree)
 * on the logarithmic mesh x_i = i * h (r_i = r0 * exp(x_i)).
 * Returns outward node count of P(r) up to turning point i_tp and, when
 * node_count == n_rad and inward matching succeeds, the perturbation update d_eps.
 */
struct DiracTrial {
    int nodes;
    int i_tp;
    double d_eps;
    bool valid_match;
    std::vector<double> p;
    std::vector<double> q;
};

DiracTrial integrate_dirac_orbital(
    int n,
    int l,
    int kappa,
    int z,
    double c_au,
    double eps,
    double h,
    const std::vector<double>& r,
    const std::vector<double>& v_ha,
    bool store_wf) {
    const size_t nr = r.size();
    const int n_rad = n - l - 1;
    DiracTrial res{};
    res.nodes = 0;
    res.d_eps = 0.0;
    res.valid_match = false;

    /* Locate classical turning point using effective orbital potential */
    const double l_lp1_half = 0.5 * static_cast<double>(l) * static_cast<double>(l + 1);
    int i_tp = -1;
    for (int i = static_cast<int>(nr) - 40; i >= 20; --i) {
        const double ri = r[static_cast<size_t>(i)];
        const double v_eff = v_ha[static_cast<size_t>(i)] + l_lp1_half / (ri * ri);
        if (v_eff < eps) {
            i_tp = i;
            break;
        }
    }
    if (i_tp < 20) {
        /* Try bare potential if centrifugal barrier shifts peak above eps */
        for (int i = static_cast<int>(nr) - 40; i >= 20; --i) {
            if (v_ha[static_cast<size_t>(i)] < eps) {
                i_tp = i;
                break;
            }
        }
    }
    if (i_tp < 20) {
        res.nodes = 0;
        res.i_tp = 20;
        return res;
    }
    res.i_tp = i_tp;

    /* Outward RK4 from i = 0 to i_tp */
    const double zeta = static_cast<double>(z) / c_au;
    const double kap = static_cast<double>(kappa);
    double gamma = std::sqrt(std::max(1e-12, kap * kap - zeta * zeta));

    double p_curr = (kappa < 0) ? 1.0 : (zeta / (gamma + kap));
    double q_curr = (kappa < 0) ? (-zeta / (gamma - kap)) : 1.0;

    std::vector<double> p_vec, q_vec;
    if (store_wf) {
        p_vec.resize(nr, 0.0);
        q_vec.resize(nr, 0.0);
        p_vec[0] = p_curr;
        q_vec[0] = q_curr;
    } else {
        p_vec.resize(static_cast<size_t>(i_tp) + 1);
        q_vec.resize(static_cast<size_t>(i_tp) + 1);
        p_vec[0] = p_curr;
        q_vec[0] = q_curr;
    }

    int nodes = 0;
    const double two_c = 2.0 * c_au;
    const double inv_c = 1.0 / c_au;

    for (int i = 0; i < i_tp; ++i) {
        const double r_a = r[static_cast<size_t>(i)];
        const double r_b = r[static_cast<size_t>(i + 1)];
        const double r_m = std::sqrt(r_a * r_b);
        const double v_a = v_ha[static_cast<size_t>(i)];
        const double v_b = v_ha[static_cast<size_t>(i + 1)];
        const double v_m = 0.5 * (r_a * v_a + r_b * v_b) / r_m;

        auto rhs = [&](double rr, double vv, double pp, double qq, double& dp, double& dq) {
            const double emv_c = (eps - vv) * inv_c;
            dp = -kap * pp + rr * (two_c + emv_c) * qq;
            dq = kap * qq - rr * emv_c * pp;
        };

        double k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(r_a, v_a, p_curr, q_curr, k1p, k1q);
        rhs(r_m, v_m, p_curr + 0.5 * h * k1p, q_curr + 0.5 * h * k1q, k2p, k2q);
        rhs(r_m, v_m, p_curr + 0.5 * h * k2p, q_curr + 0.5 * h * k2q, k3p, k3q);
        rhs(r_b, v_b, p_curr + h * k3p, q_curr + h * k3q, k4p, k4q);

        const double p_next = p_curr + (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        const double q_next = q_curr + (h / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);

        if ((p_curr > 0.0 && p_next < 0.0) || (p_curr < 0.0 && p_next > 0.0)) {
            ++nodes;
        }
        p_curr = p_next;
        q_curr = q_next;

        /* Rescale outward buffer cleanly if growing huge */
        const double mag = std::max(std::abs(p_curr), std::abs(q_curr));
        if (mag > 1e80) {
            const double inv = 1.0 / mag;
            p_curr *= inv;
            q_curr *= inv;
            for (int j = 0; j <= i; ++j) {
                p_vec[static_cast<size_t>(j)] *= inv;
                q_vec[static_cast<size_t>(j)] *= inv;
            }
        }
        p_vec[static_cast<size_t>(i + 1)] = p_curr;
        q_vec[static_cast<size_t>(i + 1)] = q_curr;
    }

    res.nodes = nodes;
    if (nodes != n_rad || std::abs(p_curr) < 1e-300) {
        return res;
    }

    /* Inward RK4 from safe asymptotic tail index i_max down to i_tp */
    const double rest_e = eps * (2.0 + eps / (c_au * c_au));
    const double lam = (rest_e < 0.0) ? std::sqrt(-rest_e) : 1e-4;
    int i_out = static_cast<int>(nr) - 1;
    const double r_tp = r[static_cast<size_t>(i_tp)];
    while (i_out > i_tp + 10 && lam * (r[static_cast<size_t>(i_out)] - r_tp) > 42.0) {
        --i_out;
    }

    double p_inw = 1.0;
    double q_inw = -lam / (two_c + eps * inv_c);
    std::vector<double> p_tail(static_cast<size_t>(i_out - i_tp + 1));
    std::vector<double> q_tail(static_cast<size_t>(i_out - i_tp + 1));
    p_tail[static_cast<size_t>(i_out - i_tp)] = p_inw;
    q_tail[static_cast<size_t>(i_out - i_tp)] = q_inw;

    for (int i = i_out; i > i_tp; --i) {
        const double r_a = r[static_cast<size_t>(i)];
        const double r_b = r[static_cast<size_t>(i - 1)];
        const double r_m = std::sqrt(r_a * r_b);
        const double v_a = v_ha[static_cast<size_t>(i)];
        const double v_b = v_ha[static_cast<size_t>(i - 1)];
        const double v_m = 0.5 * (r_a * v_a + r_b * v_b) / r_m;

        auto rhs = [&](double rr, double vv, double pp, double qq, double& dp, double& dq) {
            const double emv_c = (eps - vv) * inv_c;
            dp = -kap * pp + rr * (two_c + emv_c) * qq;
            dq = kap * qq - rr * emv_c * pp;
        };

        double k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        rhs(r_a, v_a, p_inw, q_inw, k1p, k1q);
        rhs(r_m, v_m, p_inw - 0.5 * h * k1p, q_inw - 0.5 * h * k1q, k2p, k2q);
        rhs(r_m, v_m, p_inw - 0.5 * h * k2p, q_inw - 0.5 * h * k2q, k3p, k3q);
        rhs(r_b, v_b, p_inw - h * k3p, q_inw - h * k3q, k4p, k4q);

        p_inw -= (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);
        q_inw -= (h / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q);

        const double mag = std::max(std::abs(p_inw), std::abs(q_inw));
        if (mag > 1e80) {
            const double inv = 1.0 / mag;
            p_inw *= inv;
            q_inw *= inv;
            for (size_t k = static_cast<size_t>(i - i_tp); k < p_tail.size(); ++k) {
                p_tail[k] *= inv;
                q_tail[k] *= inv;
            }
        }
        p_tail[static_cast<size_t>(i - 1 - i_tp)] = p_inw;
        q_tail[static_cast<size_t>(i - 1 - i_tp)] = q_inw;
    }

    if (std::abs(p_inw) < 1e-300) {
        return res;
    }

    /* Match continuous large component P at r_tp: scale both outward and inward so P(r_tp) = 1 */
    const double scale_out = 1.0 / p_vec[static_cast<size_t>(i_tp)];
    const double scale_inw = 1.0 / p_tail[0];
    for (int i = 0; i <= i_tp; ++i) {
        p_vec[static_cast<size_t>(i)] *= scale_out;
        q_vec[static_cast<size_t>(i)] *= scale_out;
    }
    for (size_t k = 0; k < p_tail.size(); ++k) {
        p_tail[k] *= scale_inw;
        q_tail[k] *= scale_inw;
    }

    /* Compute normalization integral int (P^2 + Q^2) dr = h * int (P^2 + Q^2) r dx via O(h^4) Gregory */
    auto gregory_w = [](int i, int n_pts) -> double {
        if (n_pts < 8) return (i == 0 || i == n_pts - 1) ? 0.5 : 1.0;
        if (i == 0 || i == n_pts - 1) return 3.0 / 8.0;
        if (i == 1 || i == n_pts - 2) return 7.0 / 6.0;
        if (i == 2 || i == n_pts - 3) return 23.0 / 24.0;
        return 1.0;
    };
    double norm_int = 0.0;
    for (int i = 0; i <= i_tp; ++i) {
        const double pi = p_vec[static_cast<size_t>(i)];
        const double qi = q_vec[static_cast<size_t>(i)];
        norm_int += gregory_w(i, i_tp + 1) * h * r[static_cast<size_t>(i)] * (pi * pi + qi * qi);
    }
    const int n_tail = i_out - i_tp + 1;
    for (int i = i_tp; i <= i_out; ++i) {
        const size_t k = static_cast<size_t>(i - i_tp);
        const double pi = p_tail[k];
        const double qi = q_tail[k];
        norm_int += gregory_w(static_cast<int>(k), n_tail) * h * r[static_cast<size_t>(i)] * (pi * pi + qi * qi);
    }
    /* Include analytic nuclear core [0, r0] integral: r0 * (P0^2+Q0^2) / (2*gamma + 1) */
    norm_int += r[0] * (p_vec[0] * p_vec[0] + q_vec[0] * q_vec[0]) / (2.0 * gamma + 1.0);

    const double q_out_m = q_vec[static_cast<size_t>(i_tp)];
    const double q_inw_m = q_tail[0];
    res.d_eps = c_au * 1.0 * (q_out_m - q_inw_m) / std::max(norm_int, 1e-30);
    res.valid_match = std::isfinite(res.d_eps);

    if (store_wf) {
        p_vec.resize(nr, 0.0);
        q_vec.resize(nr, 0.0);
        for (int i = i_tp + 1; i <= i_out; ++i) {
            const size_t k = static_cast<size_t>(i - i_tp);
            p_vec[static_cast<size_t>(i)] = p_tail[k];
            q_vec[static_cast<size_t>(i)] = q_tail[k];
        }
        const double inv_sqrt_n = 1.0 / std::sqrt(norm_int);
        for (size_t i = 0; i < nr; ++i) {
            p_vec[i] *= inv_sqrt_n;
            q_vec[i] *= inv_sqrt_n;
        }
        res.p = std::move(p_vec);
        res.q = std::move(q_vec);
    }
    return res;
}

double solve_eigenstate(
    int n,
    int l,
    int kappa,
    int z,
    double c_au,
    double eps_guess,
    double h,
    const std::vector<double>& r,
    const std::vector<double>& v_ha,
    std::vector<double>& out_p,
    std::vector<double>& out_q) {
    const int n_rad = n - l - 1;
    double eps_lo = -0.85 * static_cast<double>(z * z) / static_cast<double>(n * n) - 0.5;
    double eps_hi = -1e-6;
    double eps = std::clamp(eps_guess, 0.5 * eps_lo, 0.5 * eps_hi);

    for (int iter = 0; iter < 90; ++iter) {
        DiracTrial tr = integrate_dirac_orbital(n, l, kappa, z, c_au, eps, h, r, v_ha, false);
        if (tr.nodes > n_rad) {
            eps_hi = eps;
            eps = 0.5 * (eps_lo + eps_hi);
        } else if (tr.nodes < n_rad || !tr.valid_match) {
            eps_lo = eps;
            eps = 0.5 * (eps_lo + eps_hi);
        } else {
            if (tr.d_eps > 0.0) {
                eps_lo = std::max(eps_lo, eps);
            } else {
                eps_hi = std::min(eps_hi, eps);
            }
            if (std::abs(tr.d_eps) < 1e-11 * std::max(1.0, std::abs(eps))) {
                eps += tr.d_eps;
                break;
            }
            const double eps_next = eps + tr.d_eps;
            if (eps_next > eps_lo && eps_next < eps_hi) {
                eps = eps_next;
            } else {
                eps = 0.5 * (eps_lo + eps_hi);
            }
        }
        if (std::abs(eps_hi - eps_lo) < 1e-12 * std::max(1.0, std::abs(eps))) {
            break;
        }
    }

    DiracTrial final_tr = integrate_dirac_orbital(n, l, kappa, z, c_au, eps, h, r, v_ha, true);
    out_p = std::move(final_tr.p);
    out_q = std::move(final_tr.q);
    return eps;
}

void compute_coulomb_potential(
    int z,
    double h,
    const std::vector<double>& r,
    const std::vector<double>& rho_rad,
    std::vector<double>& v_coul_ha) {
    const size_t nr = r.size();
    v_coul_ha.resize(nr);

    /* Q_in(r) = int_0^r rho_rad(r') dr',   W_out(r) = int_r^infty rho_rad(r')/r' dr' */
    std::vector<double> q_in(nr, 0.0);
    std::vector<double> w_out(nr, 0.0);

    /* Compute Q_in(r) and W_out(r) on the log grid x = ln(r/r0) in O(nr) with 4th-order cubic quadrature */
    for (size_t i = 0; i + 1 < nr; ++i) {
        double step_c;
        if (i >= 1 && i + 2 < nr) {
            const double fm1 = r[i - 1] * rho_rad[i - 1];
            const double f0 = r[i] * rho_rad[i];
            const double f1 = r[i + 1] * rho_rad[i + 1];
            const double f2 = r[i + 2] * rho_rad[i + 2];
            step_c = (h / 24.0) * (-fm1 + 13.0 * f0 + 13.0 * f1 - f2);
        } else {
            step_c = 0.5 * h * (r[i] * rho_rad[i] + r[i + 1] * rho_rad[i + 1]);
        }
        q_in[i + 1] = q_in[i] + step_c;
    }
    for (size_t i = nr - 1; i > 0; --i) {
        double step_w;
        if (i >= 2 && i + 1 < nr) {
            step_w = (h / 24.0) * (-rho_rad[i - 2] + 13.0 * rho_rad[i - 1] + 13.0 * rho_rad[i] - rho_rad[i + 1]);
        } else {
            step_w = 0.5 * h * (rho_rad[i] + rho_rad[i - 1]);
        }
        w_out[i - 1] = w_out[i] + step_w;
    }

    const double z_d = static_cast<double>(z);
    for (size_t i = 0; i < nr; ++i) {
        v_coul_ha[i] = (-z_d + q_in[i]) / r[i] + w_out[i];
    }
}

}  // namespace

AtomSolution solve_atomic_scf(
    int z,
    const char* core_hole,
    bool charge_relaxation,
    double ionicity,
    bool relativistic,
    double alpha_xalpha,
    int* out_err,
    double core_hole_fraction) {
    AtomSolution sol{};
    if (z == 0) {
        if (core_hole && *core_hole) {
            if (out_err) *out_err = 2;
            return sol;
        }
        constexpr size_t nr = 900;
        const double r0 = 1e-4;
        const double r_max = 45.0;
        const double h = std::log(r_max / r0) / static_cast<double>(nr - 1);
        sol.z = 0;
        sol.symbol = "X";
        sol.relativistic = relativistic;
        sol.ionicity = 0.0;
        sol.converged = true;
        sol.iterations = 0;
        sol.max_dv_residual = 0.0;
        sol.total_charge = 0.0;
        sol.r.resize(nr);
        for (size_t i = 0; i < nr; ++i) {
            sol.r[i] = r0 * std::exp(static_cast<double>(i) * h);
        }
        sol.rho_rad.assign(nr, 0.0);
        sol.v_coul_ry.assign(nr, 0.0);
        sol.v_total_ry.assign(nr, 0.0);
        if (out_err) *out_err = 0;
        return sol;
    }

    int cfg_err = 0;
    const std::vector<OrbitalSpec> specs =
        build_configuration(z, core_hole, charge_relaxation, ionicity, &cfg_err, core_hole_fraction);
    if (cfg_err != 0 || specs.empty()) {
        if (out_err) *out_err = (cfg_err != 0) ? cfg_err : 5;
        return sol;
    }

    sol.z = z;
    sol.symbol = z_to_symbol(z);
    sol.relativistic = relativistic;
    sol.ionicity = ionicity;

    double total_e = 0.0;
    for (const auto& s : specs) total_e += s.occupation;
    const double net_charge = static_cast<double>(z) - total_e;
    sol.total_charge = total_e;

    constexpr size_t nr = 900;
    const double r0 = std::min(1e-4, 1e-5 / static_cast<double>(std::max(1, z)));
    const double r_max = 45.0;
    const double h = std::log(r_max / r0) / static_cast<double>(nr - 1);

    sol.r.resize(nr);
    for (size_t i = 0; i < nr; ++i) {
        sol.r[i] = r0 * std::exp(static_cast<double>(i) * h);
    }

    /* Effective c: exact CODATA 1/alpha for Dirac-Slater, 1e6 for non-relativistic limit */
    const double c_au = relativistic ? TARIS_SPEED_OF_LIGHT_AU : 1.0e6;

    /* Initial Green-Sellin-Zachor potential (Hartree) with Latter asymptotic floor */
    std::vector<double> v_ha(nr), v_new(nr), v_coul(nr);
    const double tail_z = std::max(0.0, net_charge) + 1.0;
    if (z == 1) {
        for (size_t i = 0; i < nr; ++i) {
            v_ha[i] = -1.0 / sol.r[i];
        }
    } else {
        const double d_gsz = 0.7;
        const double h_gsz = d_gsz * std::pow(static_cast<double>(z - 1), 0.4);
        for (size_t i = 0; i < nr; ++i) {
            const double ri = sol.r[i];
            const double z_eff = 1.0 + static_cast<double>(z - 1) / (h_gsz * (std::exp(ri / d_gsz) - 1.0) + 1.0);
            v_ha[i] = std::min(-z_eff / ri, -tail_z / ri);
        }
    }

    std::vector<double> eps_guesses(specs.size());
    for (size_t io = 0; io < specs.size(); ++io) {
        const double z_scr = std::max(1.0, static_cast<double>(z) - 0.5 * static_cast<double>(specs[io].n * specs[io].n));
        eps_guesses[io] = -0.5 * z_scr * z_scr / static_cast<double>(specs[io].n * specs[io].n);
    }

    std::vector<double> rho_rad(nr, 0.0);
    std::vector<std::vector<double>> orb_p(specs.size()), orb_q(specs.size());

    /* One-electron special case (e.g., neutral H when alpha_xalpha == 0): 1 step exact! */
    const double mix = 0.25;
    const int max_iters = 250;
    double dv_max = 1.0;
    bool converged = false;
    int iter_done = 0;

    const double xa_pref = -1.5 * alpha_xalpha * std::pow(3.0 / (4.0 * kPi * kPi), 1.0 / 3.0);
    /* Derivation check: V_x(Hartree) = -3/2 * alpha * (3 * rho / pi)^(1/3)
     * with rho = rho_rad / (4*pi*r^2) => (3 * rho_rad / (4*pi^2 * r^2))^(1/3).
     * Note (3 / (4 pi^2))^(1/3) matches above!
     */

    for (int iter = 0; iter < max_iters; ++iter) {
        ++iter_done;
        std::fill(rho_rad.begin(), rho_rad.end(), 0.0);
        for (size_t io = 0; io < specs.size(); ++io) {
            eps_guesses[io] = solve_eigenstate(
                specs[io].n, specs[io].l, specs[io].kappa, z, c_au,
                eps_guesses[io], h, sol.r, v_ha, orb_p[io], orb_q[io]);
            const double occ = specs[io].occupation;
            for (size_t i = 0; i < nr; ++i) {
                const double pi = orb_p[io][i];
                const double qi = orb_q[io][i];
                rho_rad[i] += occ * (pi * pi + qi * qi);
            }
        }

        compute_coulomb_potential(z, h, sol.r, rho_rad, v_coul);

        /* Special exact 1-electron Hydrogen limit (no self-interaction when alpha_xalpha == 0 & total_e <= 1) */
        for (size_t i = 0; i < nr; ++i) {
            const double ri = sol.r[i];
            if (total_e <= 1.0 + 1e-12 && alpha_xalpha == 0.0) {
                v_new[i] = -static_cast<double>(z) / ri;
            } else {
                const double dens_r2 = std::max(0.0, rho_rad[i] / (ri * ri));
                const double v_x = xa_pref * std::cbrt(dens_r2);
                const double v_tot = v_coul[i] + v_x;
                v_new[i] = (alpha_xalpha > 0.0) ? std::min(v_tot, -tail_z / ri) : v_tot;
            }
        }

        dv_max = 0.0;
        for (size_t i = 0; i < nr; ++i) {
            const double err = std::abs(sol.r[i] * (v_new[i] - v_ha[i]));
            if (err > dv_max) dv_max = err;
            v_ha[i] = (1.0 - mix) * v_ha[i] + mix * v_new[i];
        }

        if (dv_max < 1e-8) {
            converged = true;
            break;
        }
    }

    /* Final consistent eigenstates on converged potential */
    std::fill(rho_rad.begin(), rho_rad.end(), 0.0);
    sol.orbitals.resize(specs.size());
    for (size_t io = 0; io < specs.size(); ++io) {
        const double eps = solve_eigenstate(
            specs[io].n, specs[io].l, specs[io].kappa, z, c_au,
            eps_guesses[io], h, sol.r, v_ha, orb_p[io], orb_q[io]);
        const double occ = specs[io].occupation;
        for (size_t i = 0; i < nr; ++i) {
            const double pi = orb_p[io][i];
            const double qi = orb_q[io][i];
            rho_rad[i] += occ * (pi * pi + qi * qi);
        }
        sol.orbitals[io] = {
            specs[io].n,
            specs[io].l,
            specs[io].kappa,
            occ,
            2.0 * eps, /* Hartree -> Rydberg */
            std::move(orb_p[io]),
            std::move(orb_q[io]),
        };
    }

    compute_coulomb_potential(z, h, sol.r, rho_rad, v_coul);
    sol.rho_rad = std::move(rho_rad);
    sol.v_coul_ry.resize(nr);
    sol.v_total_ry.resize(nr);
    for (size_t i = 0; i < nr; ++i) {
        sol.v_coul_ry[i] = 2.0 * v_coul[i];
        sol.v_total_ry[i] = 2.0 * v_ha[i];
    }
    sol.converged = converged;
    sol.iterations = iter_done;
    sol.max_dv_residual = 2.0 * dv_max;

    if (out_err) *out_err = 0;
    return sol;
}

}  // namespace taris::atomic
