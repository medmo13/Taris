#include "taris/taris.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <thread>
#include <vector>

namespace {

using cd = std::complex<double>;

constexpr double kPi = 3.14159265358979323846;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

struct BesselCase {
    double x;
    int lmax;
    double wronskian_tol;
};

struct ComplexBesselCase {
    double z_re;
    double z_im;
    int lmax;
    double wronskian_tol;
};

int test_bessel_wronskian_recurrence_and_huge_z_errors() {
    const BesselCase real_cases[] = {
        {1e-4, 64, 1e-10},
        {1e-2, 64, 1e-11},
        {0.5, 64, 1e-11},
        {kPi, 64, 1e-11},
        {12.0, 64, 1e-11},
        {50.0, 64, 1e-11},
        {72.0, 64, 1e-11},
        {120.0, 64, 1e-11},
        {500.0, 64, 1e-10},
    };

    std::vector<double> j(65), y(65), dj(65), dy(65);
    int fails = 0;
    for (const auto& c : real_cases) {
        if (taris_spherical_bessel_jy(c.x, c.lmax, j.data(), y.data(), dj.data(), dy.data()) != 0) {
            std::fprintf(stderr, "FAIL: real bessel failed at x=%g lmax=%d\n", c.x, c.lmax);
            ++fails;
            continue;
        }
        const double inv_x = 1.0 / c.x;
        const double target = inv_x * inv_x;
        bool reported_w = false, reported_rj = false, reported_ry = false;
        for (int l = 0; l <= c.lmax; ++l) {
            if (!std::isfinite(j[l]) || !std::isfinite(dj[l]) ||
                !std::isfinite(y[l]) || !std::isfinite(dy[l])) {
                /* Tiny x with high l legitimately overflows y_l / underflows j_l. */
                if (c.x < 1.0 && l > 10) continue;
                std::fprintf(stderr, "FAIL: non-finite real bessel x=%g l=%d\n", c.x, l);
                ++fails;
                break;
            }
            if (std::abs(j[l]) < 1e-300 || std::abs(y[l]) > 1e290 || std::abs(dy[l]) > 1e290) {
                continue;
            }
            const double w = j[l] * dy[l] - dj[l] * y[l];
            const double w_rel = std::abs(w - target) / target;
            if (w_rel > c.wronskian_tol && !reported_w) {
                std::fprintf(stderr, "FAIL: real bessel Wronskian x=%g l=%d rel=%.3e\n", c.x, l, w_rel);
                ++fails;
                reported_w = true;
            }
            if (l >= 1 && l < c.lmax && std::isfinite(j[l + 1]) && std::abs(j[l + 1]) > 1e-300) {
                const double rj = j[l + 1] + j[l - 1] - static_cast<double>(2 * l + 1) * inv_x * j[l];
                const double rj_scale = std::max({std::abs(j[l + 1]), std::abs(j[l - 1]),
                                                  std::abs(static_cast<double>(2 * l + 1) * inv_x * j[l])});
                if (std::abs(rj) / rj_scale > 1e-11 && !reported_rj) {
                    std::fprintf(stderr, "FAIL: real j recurrence x=%g l=%d rel=%.3e\n",
                                 c.x, l, std::abs(rj) / rj_scale);
                    ++fails;
                    reported_rj = true;
                }
            }
            if (l >= 1 && l < c.lmax && std::isfinite(y[l + 1]) && std::abs(y[l + 1]) < 1e290) {
                const double ry = y[l + 1] + y[l - 1] - static_cast<double>(2 * l + 1) * inv_x * y[l];
                const double ry_scale = std::max({std::abs(y[l + 1]), std::abs(y[l - 1]),
                                                  std::abs(static_cast<double>(2 * l + 1) * inv_x * y[l])});
                if (std::abs(ry) / ry_scale > 1e-11 && !reported_ry) {
                    std::fprintf(stderr, "FAIL: real y recurrence x=%g l=%d rel=%.3e\n",
                                 c.x, l, std::abs(ry) / ry_scale);
                    ++fails;
                    reported_ry = true;
                }
            }
        }
    }

    const ComplexBesselCase cplx_cases[] = {
        {1e-4, 0.0, 20, 1e-10},
        {1e-4, 1e-6, 20, 1e-10},
        {0.5, 0.1, 64, 1e-11},
        {kPi, 0.0, 64, 1e-11},
        {12.0, -1.5, 64, 1e-11},
        {12.0, 1.5, 64, 1e-11},
        {50.0, 0.25, 64, 1e-11},
        {72.0, 0.99, 64, 1e-11},
        {72.0, 1.01, 64, 1e-11},
        {120.0, 5.0, 64, 1e-10},
        {500.0, 0.0, 64, 1e-10},
        {500.0, 0.5, 64, 1e-10},
        {500.0, 2.5, 64, 1e-10},
    };

    std::vector<double> jr(65), ji(65), yr(65), yi(65);
    std::vector<double> djr(65), dji(65), dyr(65), dyi(65);
    for (const auto& c : cplx_cases) {
        if (taris_complex_bessel_jy(
                c.z_re, c.z_im, c.lmax,
                jr.data(), ji.data(), yr.data(), yi.data(),
                djr.data(), dji.data(), dyr.data(), dyi.data()) != 0) {
            std::fprintf(stderr, "FAIL: complex bessel failed at z=(%g,%g) lmax=%d\n",
                         c.z_re, c.z_im, c.lmax);
            ++fails;
            continue;
        }
        const cd z(c.z_re, c.z_im);
        const cd inv_z = 1.0 / z;
        const cd target = inv_z * inv_z;
        bool reported_w = false, reported_rj = false, reported_ry = false;
        for (int l = 0; l <= c.lmax; ++l) {
            const cd jl(jr[l], ji[l]), yl(yr[l], yi[l]);
            const cd djl(djr[l], dji[l]), dyl(dyr[l], dyi[l]);
            if (!std::isfinite(jl.real()) || !std::isfinite(jl.imag()) ||
                !std::isfinite(yl.real()) || !std::isfinite(yl.imag())) {
                if (std::abs(z) < 1.0 && l > 10) continue;
                std::fprintf(stderr, "FAIL: non-finite complex bessel z=(%g,%g) l=%d\n",
                             c.z_re, c.z_im, l);
                ++fails;
                break;
            }
            if (std::abs(jl) < 1e-290 || std::abs(yl) > 1e280 || std::abs(dyl) > 1e280) {
                continue;
            }
            const cd w = jl * dyl - djl * yl;
            const double w_rel = std::abs(w - target) / std::abs(target);
            if (w_rel > c.wronskian_tol && !reported_w) {
                std::fprintf(stderr, "FAIL: complex bessel Wronskian z=(%g,%g) l=%d rel=%.3e\n",
                             c.z_re, c.z_im, l, w_rel);
                ++fails;
                reported_w = true;
            }
            if (l >= 1 && l < c.lmax) {
                const cd jp(jr[l + 1], ji[l + 1]), jm(jr[l - 1], ji[l - 1]);
                const cd yp(yr[l + 1], yi[l + 1]), ym(yr[l - 1], yi[l - 1]);
                if (std::abs(jp) > 1e-290 && std::isfinite(jp.real()) && std::isfinite(jp.imag())) {
                    const cd term = static_cast<double>(2 * l + 1) * inv_z * jl;
                    const double scale = std::max({std::abs(jp), std::abs(jm), std::abs(term)});
                    const double rj_rel = std::abs(jp + jm - term) / scale;
                    if (rj_rel > 1e-10 && !reported_rj) {
                        std::fprintf(stderr, "FAIL: complex j recurrence z=(%g,%g) l=%d rel=%.3e\n",
                                     c.z_re, c.z_im, l, rj_rel);
                        ++fails;
                        reported_rj = true;
                    }
                }
                if (std::abs(yp) < 1e280 && std::isfinite(yp.real()) && std::isfinite(yp.imag())) {
                    const cd term = static_cast<double>(2 * l + 1) * inv_z * yl;
                    const double scale = std::max({std::abs(yp), std::abs(ym), std::abs(term)});
                    const double ry_rel = std::abs(yp + ym - term) / scale;
                    if (ry_rel > 1e-10 && !reported_ry) {
                        std::fprintf(stderr, "FAIL: complex y recurrence z=(%g,%g) l=%d rel=%.3e\n",
                                     c.z_re, c.z_im, l, ry_rel);
                        ++fails;
                        reported_ry = true;
                    }
                }
            }
        }
    }

    /* Real vs complex parity at x = 500, Im(z) = 0, lmax = 64. */
    if (taris_spherical_bessel_jy(500.0, 64, j.data(), y.data(), dj.data(), dy.data()) != 0 ||
        taris_complex_bessel_jy(500.0, 0.0, 64, jr.data(), ji.data(), yr.data(), yi.data(),
                                djr.data(), dji.data(), dyr.data(), dyi.data()) != 0) {
        std::fprintf(stderr, "FAIL: real/complex parity call at x=500 failed\n");
        return 1;
    }
    for (int l = 0; l <= 64; ++l) {
        if (std::abs(jr[l] - j[l]) > 1e-12 * std::max(1.0, std::abs(j[l])) ||
            std::abs(yr[l] - y[l]) > 1e-12 * std::max(1.0, std::abs(y[l])) ||
            std::abs(ji[l]) > 1e-15 || std::abs(yi[l]) > 1e-15) {
            std::fprintf(stderr, "FAIL: real vs complex bessel mismatch at x=500 l=%d\n", l);
            return 1;
        }
    }

    /* Huge |z| entering Miller branch (|Im(z)| >= 1) and invalid args must return clean errors. */
    const struct {
        double zr;
        double zi;
        int lmax;
    } bad_cplx[] = {
        {2.0e6, 2.0, 10},
        {1.0e7, 1.5, 4},
        {0.0, 0.0, 4},
        {1.0, 0.0, -1},
        {1.0, 0.0, 65},
        {kNaN, 0.5, 4},
        {1.0, kInf, 4},
    };
    for (const auto& b : bad_cplx) {
        if (taris_complex_bessel_jy(
                b.zr, b.zi, b.lmax,
                jr.data(), ji.data(), yr.data(), yi.data(),
                djr.data(), dji.data(), dyr.data(), dyi.data()) == 0) {
            std::fprintf(stderr, "FAIL: complex bessel accepted invalid z=(%g,%g) lmax=%d\n",
                         b.zr, b.zi, b.lmax);
            return 1;
        }
    }
    if (taris_spherical_bessel_jy(0.0, 4, j.data(), y.data(), dj.data(), dy.data()) == 0 ||
        taris_spherical_bessel_jy(-1.0, 4, j.data(), y.data(), dj.data(), dy.data()) == 0 ||
        taris_spherical_bessel_jy(kNaN, 4, j.data(), y.data(), dj.data(), dy.data()) == 0 ||
        taris_spherical_bessel_jy(kInf, 4, j.data(), y.data(), dj.data(), dy.data()) == 0 ||
        taris_spherical_bessel_jy(1.0, 65, j.data(), y.data(), dj.data(), dy.data()) == 0 ||
        taris_spherical_bessel_jy(1.0, 4, nullptr, y.data(), dj.data(), dy.data()) == 0) {
        std::fprintf(stderr, "FAIL: real bessel accepted invalid input\n");
        ++fails;
    }
    return fails == 0 ? 0 : 1;
}

int test_xc_continuity_near_fermi_and_nonfinite_instant_return() {
    const double alpha_hl = std::cbrt(4.0 / (9.0 * kPi));
    const double rs_values[] = {1.0, 2.0, 4.0};
    const double etas[] = {1.0 - 1e-5, 1.0 - 1e-8, 1.0, 1.0 + 1e-8, 1.0 + 1e-5};

    for (double rs : rs_values) {
        const double kf = 1.0 / (alpha_hl * rs);
        const double ef = kf * kf;
        const double dh_fermi = -(2.0 * kf / kPi);

        double hl_at_zero_re = 0.0;
        double hl_prev_re = 0.0;
        bool have_hl_prev = false;

        for (double eta : etas) {
            const double e_above = ef * (eta * eta - 1.0);
            double dh_r = 0.0, dh_i = 0.0, dhc_r = 0.0, dhc_i = 0.0;
            double hl_r = 0.0, hl_i = 0.0, hlc_r = 0.0, hlc_i = 0.0;
            taris_eval_xc(TARIS_XC_DIRAC_HARA_REAL, rs, e_above, 2.0 / 3.0, &dh_r, &dh_i);
            taris_eval_xc(TARIS_XC_DIRAC_HARA_COMPLEX, rs, e_above, 2.0 / 3.0, &dhc_r, &dhc_i);
            taris_eval_xc(TARIS_XC_HEDIN_LUNDQVIST_REAL, rs, e_above, 2.0 / 3.0, &hl_r, &hl_i);
            taris_eval_xc(TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, rs, e_above, 2.0 / 3.0, &hlc_r, &hlc_i);

            if (!std::isfinite(dh_r) || !std::isfinite(dhc_r) || !std::isfinite(dhc_i) ||
                !std::isfinite(hl_r) || !std::isfinite(hlc_r) || !std::isfinite(hlc_i)) {
                std::fprintf(stderr, "FAIL: non-finite XC at rs=%g eta=%.12g\n", rs, eta);
                return 1;
            }
            if (dh_i != 0.0 || hl_i != 0.0 || dhc_i < 0.0 || hlc_i < 0.0) {
                std::fprintf(stderr, "FAIL: XC imag sign violation at rs=%g eta=%.12g\n", rs, eta);
                return 1;
            }
            if (std::abs(dh_r - dhc_r) > 1e-13 * std::abs(dh_r) ||
                std::abs(hl_r - hlc_r) > 1e-13 * std::abs(hl_r) ||
                std::abs(dhc_i - hlc_i) > 1e-13 * std::max(1.0, std::abs(hlc_i))) {
                std::fprintf(stderr, "FAIL: XC real/complex parity mismatch rs=%g eta=%.12g\n", rs, eta);
                return 1;
            }

            if (e_above <= 0.0) {
                const double rel = std::abs(dh_r - dh_fermi) / std::abs(dh_fermi);
                if (rel > 1e-12) {
                    std::fprintf(stderr, "FAIL: DH below/at Fermi mismatch rs=%g eta=%.12g rel=%.3e\n",
                                 rs, eta, rel);
                    return 1;
                }
            } else {
                const double d = eta - 1.0;
                const double exact_bracket = (d < 1e-7)
                    ? (0.5 + 0.5 * d * std::log(0.5 * d))
                    : (0.5 + ((1.0 - eta * eta) / (4.0 * eta)) *
                       std::log(std::abs((1.0 + eta) / (1.0 - eta))));
                const double dh_exact = -(4.0 * kf / kPi) * exact_bracket;
                const double rel = std::abs(dh_r - dh_exact) / std::abs(dh_exact);
                if (rel > 1e-6) {
                    std::fprintf(stderr, "FAIL: DH near-Fermi analytic mismatch rs=%g eta=%.12g rel=%.3e\n",
                                 rs, eta, rel);
                    return 1;
                }
            }

            if (eta == 1.0) {
                hl_at_zero_re = hl_r;
            }
            if (e_above <= 0.0 && have_hl_prev) {
                if (std::abs(hl_r - hl_prev_re) > 1e-12 * std::abs(hl_r)) {
                    std::fprintf(stderr, "FAIL: HL below-Fermi clamp mismatch rs=%g eta=%.12g\n", rs, eta);
                    return 1;
                }
            } else if (have_hl_prev) {
                const double jump = std::abs(hl_r - hl_prev_re) / std::abs(hl_prev_re);
                if (jump > 5e-3) {
                    std::fprintf(stderr, "FAIL: HL near-Fermi discontinuity rs=%g eta=%.12g jump=%.3e\n",
                                 rs, eta, jump);
                    return 1;
                }
            }
            if (hl_r >= 0.0 || (hl_at_zero_re != 0.0 && std::abs(hl_r - hl_at_zero_re) > 1e-2 * std::abs(hl_at_zero_re))) {
                std::fprintf(stderr, "FAIL: HL near-Fermi value out of band rs=%g eta=%.12g hl=%g\n",
                             rs, eta, hl_r);
                return 1;
            }
            hl_prev_re = hl_r;
            have_hl_prev = true;
        }

        /* Continuity across Dirac-Hara |eta - 1| = 1e-7 Taylor/log switch. */
        double dh_lo = 0.0, dh_hi = 0.0;
        const double eta_lo = 1.0 + 9.5e-8;
        const double eta_hi = 1.0 + 1.05e-7;
        taris_eval_xc(TARIS_XC_DIRAC_HARA_REAL, rs, ef * (eta_lo * eta_lo - 1.0), 2.0 / 3.0, &dh_lo, nullptr);
        taris_eval_xc(TARIS_XC_DIRAC_HARA_REAL, rs, ef * (eta_hi * eta_hi - 1.0), 2.0 / 3.0, &dh_hi, nullptr);
        if (std::abs(dh_hi - dh_lo) / std::abs(dh_lo) > 1e-6) {
            std::fprintf(stderr, "FAIL: DH Taylor/log seam discontinuity rs=%g lo=%g hi=%g\n", rs, dh_lo, dh_hi);
            return 1;
        }
    }

    /* Non-finite inputs must return NaN immediately without stalling adaptive quadrature. */
    const double bad_vals[] = {kNaN, kInf, -kInf};
    const auto t0 = std::chrono::steady_clock::now();
    for (int mode = TARIS_XC_XALPHA_REAL; mode <= TARIS_XC_HEDIN_LUNDQVIST_COMPLEX; ++mode) {
        for (double bv : bad_vals) {
            double re = 0.0, im = 0.0;
            const double args[3][3] = {
                {bv, 10.0, 2.0 / 3.0},
                {2.0, bv, 2.0 / 3.0},
                {2.0, 10.0, bv},
            };
            for (const auto& a : args) {
                re = 0.0;
                im = 0.0;
                taris_eval_xc(mode, a[0], a[1], a[2], &re, &im);
                if (!std::isnan(re) || !std::isnan(im)) {
                    std::fprintf(stderr, "FAIL: XC mode=%d non-finite input (%g,%g,%g) returned (%g,%g)\n",
                                 mode, a[0], a[1], a[2], re, im);
                    return 1;
                }
            }
        }
    }
    const auto elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - t0).count();
    if (elapsed_ms > 500) {
        std::fprintf(stderr, "FAIL: non-finite XC guard took %lld ms\n", static_cast<long long>(elapsed_ms));
        return 1;
    }
    return 0;
}

int test_lowdin_uniform_grid_zero_limit_yukawa_and_gemm_parity() {
    /* 1. Non-log uniform source grid: exact 1/r, Yukawa exp(-a*r)/r, and r=0 limit. */
    const size_t n_src = 1201;
    const double r_min = 0.01;
    const double r_max = 30.01;
    const double dr = (r_max - r_min) / static_cast<double>(n_src - 1);
    const double d = 4.5;
    const double yuk_a = 0.8;

    std::vector<double> r_src(n_src), f_inv(n_src), f_yuk(n_src), rho_yuk(n_src);
    for (size_t i = 0; i < n_src; ++i) {
        const double r = r_min + static_cast<double>(i) * dr;
        r_src[i] = r;
        f_inv[i] = -12.0 / r;
        f_yuk[i] = std::exp(-yuk_a * r) / r;
        rho_yuk[i] = r * std::exp(-yuk_a * r);
    }

    const std::vector<double> r_dst = {0.0, 0.25, 1.5, 4.49, 4.51, 6.0, 12.0};
    std::vector<double> out_inv(r_dst.size(), 0.0);
    std::vector<double> out_yuk(r_dst.size(), 0.0);
    std::vector<double> out_rho(r_dst.size(), 0.0);

    taris_lowdin_average(n_src, r_src.data(), f_inv.data(), d, r_dst.size(), r_dst.data(), 0, out_inv.data());
    taris_lowdin_average(n_src, r_src.data(), f_yuk.data(), d, r_dst.size(), r_dst.data(), 0, out_yuk.data());
    taris_lowdin_average(n_src, r_src.data(), rho_yuk.data(), d, r_dst.size(), r_dst.data(), 1, out_rho.data());

    /* r = 0 limits: f_src(d) for potential (O(dr^2) linear interp on non-log grid), 0 for rho_rad, and 0 beyond r_max. */
    if (std::abs(out_inv[0] - (-12.0 / d)) / (12.0 / d) > 1e-12 ||
        std::abs(out_yuk[0] - (std::exp(-yuk_a * d) / d)) / (std::exp(-yuk_a * d) / d) > 1e-4 ||
        out_rho[0] != 0.0) {
        std::fprintf(stderr, "FAIL: Lowdin r=0 limit mismatch inv=%g yuk=%g rho=%g\n",
                     out_inv[0], out_yuk[0], out_rho[0]);
        return 1;
    }
    const double r_zero_only = 0.0;
    double out_beyond = -1.0;
    taris_lowdin_average(n_src, r_src.data(), f_yuk.data(), r_max + 2.0, 1, &r_zero_only, 0, &out_beyond);
    if (out_beyond != 0.0) {
        std::fprintf(stderr, "FAIL: Lowdin r=0 beyond r_tail returned %g\n", out_beyond);
        return 1;
    }

    for (size_t i = 1; i < r_dst.size(); ++i) {
        const double r = r_dst[i];
        const double a = std::abs(d - r);
        const double b = std::min(d + r, r_max);
        const double exact_inv = (r < d) ? (-12.0 / d) : (-12.0 / r);
        const double int_yuk = (std::exp(-yuk_a * a) - std::exp(-yuk_a * b)) / yuk_a;
        const double exact_yuk = int_yuk / (2.0 * d * r);
        const double exact_rho = r * int_yuk / (2.0 * d);

        if (std::abs(out_inv[i] - exact_inv) / std::abs(exact_inv) > 1e-4) {
            std::fprintf(stderr, "FAIL: uniform-grid Lowdin 1/r r=%g got=%g exact=%g\n",
                         r, out_inv[i], exact_inv);
            return 1;
        }
        if (std::abs(out_yuk[i] - exact_yuk) / std::abs(exact_yuk) > 1e-4) {
            std::fprintf(stderr, "FAIL: uniform-grid Lowdin Yukawa r=%g got=%g exact=%g\n",
                         r, out_yuk[i], exact_yuk);
            return 1;
        }
        if (std::abs(out_rho[i] - exact_rho) / std::abs(exact_rho) > 1e-4) {
            std::fprintf(stderr, "FAIL: uniform-grid Lowdin Yukawa rho_rad r=%g got=%g exact=%g\n",
                         r, out_rho[i], exact_rho);
            return 1;
        }
    }

    /* 2. Direct vs OpenBLAS GEMM muffin-tin parity on symmetric 19-atom Cu FCC cluster.
     *    1 + 12 (1NN) + 6 (2NN) = 19 atoms => 342 pairs (>= 256) with all d >= 4.83 Bohr.
     *    use_prototypes=1 collapses to ng=3 (< 8, Direct Lowdin).
     *    use_prototypes=0 forces ng=19 (>= 8, GEMM W*B using OpenBLAS cblas_dgemm if linked).
     */
    const double a_half = (3.615 * 0.5) * TARIS_ANGSTROM_TO_BOHR;
    std::vector<int> z(19, 29), is_abs(19, 0), crelax(19, 1);
    std::vector<double> x(19, 0.0), y(19, 0.0), zp(19, 0.0), ion(19, 0.0);
    std::vector<const char*> holes(19, nullptr);
    is_abs[0] = 1;
    holes[0] = "2p";
    int idx = 1;
    for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
            x[idx] = sx * a_half; y[idx] = sy * a_half; zp[idx] = 0.0; ++idx;
            x[idx] = sx * a_half; y[idx] = 0.0; zp[idx] = sy * a_half; ++idx;
            x[idx] = 0.0; y[idx] = sx * a_half; zp[idx] = sy * a_half; ++idx;
        }
    }
    const double a_full = 2.0 * a_half;
    for (int s : {-1, 1}) {
        x[idx] = s * a_full; y[idx] = 0.0; zp[idx] = 0.0; ++idx;
        x[idx] = 0.0; y[idx] = s * a_full; zp[idx] = 0.0; ++idx;
        x[idx] = 0.0; y[idx] = 0.0; zp[idx] = s * a_full; ++idx;
    }

    int err_dir = 0, err_gemm = 0;
    taris_mt_t* mt_dir = taris_build_muffintin_v2(
        19, z.data(), x.data(), y.data(), zp.data(), is_abs.data(), ion.data(), crelax.data(),
        holes.data(), nullptr, nullptr, nullptr, TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, TARIS_MT_NORMAN,
        0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, 1 /* use_prototypes */, 1e-4,
        TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err_dir);
    taris_mt_t* mt_gemm = taris_build_muffintin_v2(
        19, z.data(), x.data(), y.data(), zp.data(), is_abs.data(), ion.data(), crelax.data(),
        holes.data(), nullptr, nullptr, nullptr, TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, TARIS_MT_NORMAN,
        0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, 0 /* force all 19 protos */, 1e-4,
        TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err_gemm);
    if (err_dir != 0 || err_gemm != 0 || !mt_dir || !mt_gemm) {
        std::fprintf(stderr, "FAIL: Cu19 Direct/GEMM build failed (%d, %d)\n", err_dir, err_gemm);
        taris_free_muffintin(mt_dir);
        taris_free_muffintin(mt_gemm);
        return 1;
    }
    if (taris_mt_n_prototypes(mt_dir) != 3 || taris_mt_n_prototypes(mt_gemm) != 19) {
        std::fprintf(stderr, "FAIL: unexpected Cu19 prototype counts dir=%zu gemm=%zu\n",
                     taris_mt_n_prototypes(mt_dir), taris_mt_n_prototypes(mt_gemm));
        taris_free_muffintin(mt_dir);
        taris_free_muffintin(mt_gemm);
        return 1;
    }

    const double v0_diff = std::abs(taris_mt_v_cons_ry(mt_dir) - taris_mt_v_cons_ry(mt_gemm));
    const double rho_diff = std::abs(taris_mt_rho_int(mt_dir) - taris_mt_rho_int(mt_gemm));
    const double rs_diff = std::abs(taris_mt_rs_int(mt_dir) - taris_mt_rs_int(mt_gemm));
    if (v0_diff > 1e-5 || rho_diff > 1e-7 || rs_diff > 1e-6) {
        std::fprintf(stderr, "FAIL: Cu19 Direct vs GEMM interstitial mismatch v0=%.3e rho=%.3e rs=%.3e\n",
                     v0_diff, rho_diff, rs_diff);
        taris_free_muffintin(mt_dir);
        taris_free_muffintin(mt_gemm);
        return 1;
    }

    double max_v_rel = 0.0;
    double max_rho_rel = 0.0;
    for (size_t i = 0; i < 19; ++i) {
        const int pd = taris_mt_atom_to_proto(mt_dir, i);
        const int pg = taris_mt_atom_to_proto(mt_gemm, i);
        const size_t nr = taris_mt_proto_nr(mt_dir, static_cast<size_t>(pd));
        const double r_ws = taris_mt_proto_r_ws(mt_dir, static_cast<size_t>(pd));
        const double* r = taris_mt_proto_r_ptr(mt_dir, static_cast<size_t>(pd));
        const double* vd = taris_mt_proto_v_coul_ry_ptr(mt_dir, static_cast<size_t>(pd));
        const double* vg = taris_mt_proto_v_coul_ry_ptr(mt_gemm, static_cast<size_t>(pg));
        const double* rd = taris_mt_proto_rho_rad_ptr(mt_dir, static_cast<size_t>(pd));
        const double* rg = taris_mt_proto_rho_rad_ptr(mt_gemm, static_cast<size_t>(pg));
        for (size_t k = 0; k < nr && r[k] <= r_ws; ++k) {
            max_v_rel = std::max(max_v_rel, std::abs(vd[k] - vg[k]) / std::max(1.0, std::abs(vd[k])));
            max_rho_rel = std::max(max_rho_rel, std::abs(rd[k] - rg[k]) / std::max(1e-6, std::abs(rd[k])));
        }
    }
    taris_free_muffintin(mt_dir);
    taris_free_muffintin(mt_gemm);
    if (max_v_rel > 1e-5 || max_rho_rel > 1e-5) {
        std::fprintf(stderr, "FAIL: Cu19 Direct vs GEMM radial mismatch max_v=%.3e max_rho=%.3e\n",
                     max_v_rel, max_rho_rel);
        return 1;
    }
    return 0;
}

int test_abi_adversarial_boundaries_and_fuzzing() {
    /* 1. Invalid enum ranges in build_muffintin_v2. */
    const int z1[1] = {29};
    const double zero1[1] = {0.0};
    const int bad_xc[] = {-1, 8, 99};
    for (int xc : bad_xc) {
        int err = 0;
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                xc, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4, TARIS_BACKEND_CPU, TARIS_PREC_FP64,
                nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid xc_mode=%d accepted\n", xc);
            return 1;
        }
    }
    for (int mt_m : {-1, 4, 99}) {
        int err = 0;
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, mt_m, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4, TARIS_BACKEND_CPU, TARIS_PREC_FP64,
                nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid mt_mode=%d accepted\n", mt_m);
            return 1;
        }
    }
    for (int be : {-1, 3, 99}) {
        int err = 0;
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4, be, TARIS_PREC_FP64,
                nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid mt backend=%d accepted\n", be);
            return 1;
        }
    }
    for (int prec : {-1, 4, 99}) {
        int err = 0;
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4, TARIS_BACKEND_CPU, prec,
                nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid mt precision=%d accepted\n", prec);
            return 1;
        }
    }

    /* 2. Non-finite / negative scalar & coordinate guards on build_muffintin_v2. */
    const double bad_ov[] = {-1.0, -1.5, kNaN, kInf, -kInf};
    for (double ov : bad_ov) {
        int err = 0;
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, ov, 1.7, 2.0 / 3.0, 1, 1e-4,
                TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid radius_overlapping=%g accepted\n", ov);
            return 1;
        }
    }
    const double bad_nf[] = {kNaN, kInf, -kInf};
    for (double bv : bad_nf) {
        int err = 0;
        const double bad_arr[1] = {bv};
        if (taris_build_muffintin_v2(
                1, z1, bad_arr, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4,
                TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: non-finite x_bohr=%g accepted\n", bv);
            return 1;
        }
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, bad_arr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4,
                TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: non-finite ionicity=%g accepted\n", bv);
            return 1;
        }
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, bad_arr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4,
                TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: non-finite core_hole_fraction=%g accepted\n", bv);
            return 1;
        }
        if (taris_build_muffintin_v2(
                1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                TARIS_XC_XALPHA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, bv, 1, 1e-4,
                TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: non-finite alpha_xalpha=%g accepted\n", bv);
            return 1;
        }
    }

    /* 3. Atom SCF adversarial boundaries: non-finite, negative alpha/fraction, invalid Z, invalid SO labels. */
    struct AtomBadCase {
        int z;
        const char* hole;
        double frac;
        double ion;
        double alpha;
    };
    const AtomBadCase bad_atoms[] = {
        {29, nullptr, kNaN, 0.0, 2.0 / 3.0},
        {29, nullptr, 1.0, kInf, 2.0 / 3.0},
        {29, nullptr, 1.0, -kInf, 2.0 / 3.0},
        {29, nullptr, 1.0, 0.0, kNaN},
        {29, "2p", -0.25, 0.0, 2.0 / 3.0},
        {29, "2p", 1.25, 0.0, 2.0 / 3.0},
        {29, nullptr, 1.0, 0.0, -0.5},
        {-1, nullptr, 1.0, 0.0, 2.0 / 3.0},
        {104, nullptr, 1.0, 0.0, 2.0 / 3.0},
        {0, "1s", 1.0, 0.0, 2.0 / 3.0},
        {29, "1s7/2", 1.0, 0.0, 2.0 / 3.0},
        {79, "4f1/2", 1.0, 0.0, 2.0 / 3.0},
        {29, "2p5/2", 1.0, 0.0, 2.0 / 3.0},
    };
    int fails = 0;
    for (const auto& c : bad_atoms) {
        int err = 0;
        taris_atom_t* atom = taris_solve_atom_ex(c.z, c.hole, c.frac, 1, c.ion, 1, c.alpha, &err);
        if (atom != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: solve_atom_ex accepted invalid z=%d hole=%s frac=%g ion=%g alpha=%g\n",
                         c.z, c.hole ? c.hole : "(null)", c.frac, c.ion, c.alpha);
            taris_free_atom(atom);
            ++fails;
        }
    }

    /* 4. Valid N=1 cluster, colliding atoms, and Z=0 empty sphere handling. */
    int err = 0;
    const char* cu_hole[1] = {"2p"};
    taris_mt_t* mt_single = taris_build_muffintin_v2(
        1, z1, zero1, zero1, zero1, nullptr, nullptr, nullptr, cu_hole, nullptr, nullptr, nullptr,
        TARIS_XC_DIRAC_HARA_REAL, TARIS_MT_NORMAN, 0.0, 1.7, 2.0 / 3.0, 1, 1e-4,
        TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err);
    if (err != 0 || !mt_single || !std::isfinite(taris_mt_v_cons_ry(mt_single))) {
        std::fprintf(stderr, "FAIL: N=1 Cu cluster failed err=%d\n", err);
        taris_free_muffintin(mt_single);
        return 1;
    }

    /* Colliding Cu-Cu pair at exact origin (0,0,0) must not crash or yield NaN. */
    const int z_col[2] = {29, 29};
    const double x_col[2] = {0.0, 0.0}, y_col[2] = {0.0, 0.0}, zp_col[2] = {0.0, 0.0};
    taris_mt_t* mt_col = taris_build_muffintin(
        2, z_col, x_col, y_col, zp_col, nullptr, nullptr, nullptr, nullptr, nullptr,
        TARIS_XC_XALPHA_REAL, 0.0, 1.7, 2.0 / 3.0, &err);
    if (err == 0 && mt_col) {
        if (!std::isfinite(taris_mt_v_cons_ry(mt_col)) || !std::isfinite(taris_mt_proto_r_mt(mt_col, 0))) {
            std::fprintf(stderr, "FAIL: colliding atoms produced non-finite MT\n");
            taris_free_muffintin(mt_col);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    taris_free_muffintin(mt_col);

    /* Z=0 empty sphere: valid non-absorber neighbor, rejected as absorber or with core hole. */
    const int z_es[2] = {29, 0};
    const double x_es[2] = {0.0, 4.5}, y_es[2] = {0.0, 0.0}, zp_es[2] = {0.0, 0.0};
    const int abs_ok[2] = {1, 0};
    taris_mt_t* mt_es = taris_build_muffintin(
        2, z_es, x_es, y_es, zp_es, abs_ok, nullptr, nullptr, nullptr, nullptr,
        TARIS_XC_XALPHA_REAL, 0.0, 1.7, 2.0 / 3.0, &err);
    if (err != 0 || !mt_es || taris_mt_proto_r_mt(mt_es, 1) <= 0.0 ||
        !std::isfinite(taris_mt_v_cons_ry(mt_es))) {
        std::fprintf(stderr, "FAIL: Cu + Z=0 empty sphere failed err=%d\n", err);
        taris_free_muffintin(mt_es);
        taris_free_muffintin(mt_single);
        return 1;
    }
    taris_free_muffintin(mt_es);

    const int abs_bad[2] = {1, 1};
    if (taris_build_muffintin(
            2, z_es, x_es, y_es, zp_es, abs_bad, nullptr, nullptr, nullptr, nullptr,
            TARIS_XC_XALPHA_REAL, 0.0, 1.7, 2.0 / 3.0, &err) != nullptr || err == 0) {
        std::fprintf(stderr, "FAIL: Z=0 empty sphere accepted as absorber\n");
        taris_free_muffintin(mt_single);
        return 1;
    }

    /* 5. Invalid enum ranges on compute_tmatrix_v2 and compute_radial_integrals. */
    const double e1[1] = {20.0};
    for (int rel : {-1, 3, 99}) {
        if (taris_compute_tmatrix_v2(
                mt_single, 1, e1, rel, TARIS_LMAX_IMPOSED, 4, 64, 1e-6, 0.0, nullptr,
                0.0, 0, 14, TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid rel_mode=%d accepted\n", rel);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    for (int lm : {-1, 3, 99}) {
        if (taris_compute_tmatrix_v2(
                mt_single, 1, e1, TARIS_REL_NR, lm, 4, 64, 1e-6, 0.0, nullptr,
                0.0, 0, 14, TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid lmax_mode=%d accepted\n", lm);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    for (int be : {-1, 3, 99}) {
        if (taris_compute_tmatrix_v2(
                mt_single, 1, e1, TARIS_REL_NR, TARIS_LMAX_IMPOSED, 4, 64, 1e-6, 0.0, nullptr,
                0.0, 0, 14, be, TARIS_PREC_FP64, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid tmatrix backend=%d accepted\n", be);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    for (int prec : {-1, 4, 99}) {
        if (taris_compute_tmatrix_v2(
                mt_single, 1, e1, TARIS_REL_NR, TARIS_LMAX_IMPOSED, 4, 64, 1e-6, 0.0, nullptr,
                0.0, 0, 14, TARIS_BACKEND_CPU, prec, nullptr, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid tmatrix precision=%d accepted\n", prec);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }

    /* 6. lmax=0 and lmax=64 (SO n_ch = 2*64 + 1 = 129) + bulk unpack stride guard. */
    taris_tmat_t* tm0 = taris_compute_tmatrix_v2(
        mt_single, 1, e1, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 0, 64, 1e-6, 0.0, nullptr,
        0.0, 0, 14, TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err);
    if (err != 0 || !tm0 || taris_tmat_entry_lmax(tm0, 0, 0) != 0) {
        std::fprintf(stderr, "FAIL: SO lmax=0 failed err=%d\n", err);
        taris_free_tmatrix(tm0);
        taris_free_muffintin(mt_single);
        return 1;
    }
    taris_free_tmatrix(tm0);

    taris_tmat_t* tm64 = taris_compute_tmatrix_v2(
        mt_single, 1, e1, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 64, 64, 0.0, 0.0, nullptr,
        0.0, 0, 14, TARIS_BACKEND_CPU, TARIS_PREC_FP64, nullptr, &err);
    if (err != 0 || !tm64 || taris_tmat_entry_lmax(tm64, 0, 0) != 64) {
        std::fprintf(stderr, "FAIL: SO lmax=64 failed err=%d\n", err);
        taris_free_tmatrix(tm64);
        taris_free_muffintin(mt_single);
        return 1;
    }
    std::vector<double> tre(65), tim(65), tmre(65), tmim(65);
    if (taris_tmatrix_unpack_bulk(tm64, 64, nullptr, nullptr, nullptr, nullptr, nullptr,
                                  tre.data(), tim.data(), nullptr, nullptr,
                                  nullptr, nullptr, nullptr, nullptr) == 0) {
        std::fprintf(stderr, "FAIL: tmatrix_unpack_bulk accepted stride=64 < lmax+1\n");
        taris_free_tmatrix(tm64);
        taris_free_muffintin(mt_single);
        return 1;
    }
    if (taris_tmatrix_unpack_bulk(tm64, 65, nullptr, nullptr, nullptr, nullptr, nullptr,
                                  tre.data(), tim.data(), tmre.data(), tmim.data(),
                                  nullptr, nullptr, nullptr, nullptr) != 0) {
        std::fprintf(stderr, "FAIL: tmatrix_unpack_bulk failed with stride=65\n");
        taris_free_tmatrix(tm64);
        taris_free_muffintin(mt_single);
        return 1;
    }
    for (int l = 0; l <= 64; ++l) {
        if (!std::isfinite(tre[l]) || !std::isfinite(tim[l]) ||
            !std::isfinite(tmre[l]) || !std::isfinite(tmim[l])) {
            std::fprintf(stderr, "FAIL: non-finite SO lmax=64 channel l=%d\n", l);
            taris_free_tmatrix(tm64);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }

    /* 7. Invalid spectroscopy, invalid SO core-hole labels, and partial-NULL pairs in rad_get_energy. */
    for (int spec : {-1, 5, 99}) {
        if (taris_compute_radial_integrals(mt_single, tm64, 0, "2p", spec, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid spectroscopy=%d accepted\n", spec);
            taris_free_tmatrix(tm64);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    for (const char* bad_lbl : {"1s7/2", "4f1/2", "2p5/2", "1p"}) {
        if (taris_compute_radial_integrals(mt_single, tm64, 0, bad_lbl, TARIS_SPEC_XAS, &err) != nullptr || err == 0) {
            std::fprintf(stderr, "FAIL: invalid radial core_hole_label=%s accepted\n", bad_lbl);
            taris_free_tmatrix(tm64);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }

    taris_rad_t* rad = taris_compute_radial_integrals(mt_single, tm64, 0, "2p3/2", TARIS_SPEC_PED, &err);
    if (err != 0 || !rad) {
        std::fprintf(stderr, "FAIL: valid radial integrals failed err=%d\n", err);
        taris_free_tmatrix(tm64);
        taris_free_muffintin(mt_single);
        return 1;
    }
    double e1r[2], e1i[2], e2r[3], e2i[3];
    const struct {
        double* a;
        double* b;
        double* c;
        double* d;
    } partial_nulls[] = {
        {e1r, nullptr, nullptr, nullptr},
        {nullptr, e1i, nullptr, nullptr},
        {nullptr, nullptr, e2r, nullptr},
        {nullptr, nullptr, nullptr, e2i},
    };
    for (const auto& p : partial_nulls) {
        if (taris_rad_get_energy(rad, 0, 0, p.a, p.b, p.c, p.d) == 0) {
            std::fprintf(stderr, "FAIL: rad_get_energy accepted partial-NULL pointer pair\n");
            taris_free_radial_integrals(rad);
            taris_free_tmatrix(tm64);
            taris_free_muffintin(mt_single);
            return 1;
        }
    }
    taris_free_radial_integrals(rad);
    taris_free_tmatrix(tm64);
    taris_free_muffintin(mt_single);
    return fails == 0 ? 0 : 1;
}

int test_multithreaded_scf_cache_mt_and_continuum_stress() {
    const double a_half = (3.615 * 0.5) * TARIS_ANGSTROM_TO_BOHR;
    const int z_pair[2] = {29, 29};
    const double x_pair[2] = {0.0, a_half};
    const double y_pair[2] = {0.0, a_half};
    const double z_pos[2] = {0.0, 0.0};
    const int is_abs[2] = {1, 0};
    const char* holes[2] = {"2p", nullptr};
    const double energies[2] = {12.0, 35.0};

    /* Single-threaded reference snapshot. */
    int ref_err = 0;
    taris_mt_t* ref_mt = taris_build_muffintin(
        2, z_pair, x_pair, y_pair, z_pos, is_abs, nullptr, nullptr, holes, nullptr,
        TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, 0.0, 1.7, 2.0 / 3.0, &ref_err);
    taris_tmat_t* ref_tm = ref_mt
        ? taris_compute_tmatrix(ref_mt, 2, energies, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 8, 40, 1e-5, 0.01, &ref_err)
        : nullptr;
    if (ref_err != 0 || !ref_mt || !ref_tm) {
        std::fprintf(stderr, "FAIL: reference MT/tmat failed err=%d\n", ref_err);
        taris_free_tmatrix(ref_tm);
        taris_free_muffintin(ref_mt);
        return 1;
    }
    const double ref_v0 = taris_mt_v_cons_ry(ref_mt);
    double ref_tre[9], ref_tim[9];
    taris_tmat_get_entry(ref_tm, 1, 0, ref_tre, ref_tim, nullptr, nullptr, nullptr, nullptr);
    taris_free_tmatrix(ref_tm);
    taris_free_muffintin(ref_mt);

    std::atomic<int> failures{0};
    const int n_threads = 6;
    const int zs[4] = {14, 26, 29, 47};
    std::vector<std::thread> workers;
    workers.reserve(n_threads);
    for (int tid = 0; tid < n_threads; ++tid) {
        workers.emplace_back([&, tid]() {
            for (int iter = 0; iter < 4; ++iter) {
                const int z_cur = zs[(tid + iter) % 4];
                const double ch_frac = 0.25 * static_cast<double>((tid + iter) % 4 + 1);
                int err = 0;
                taris_atom_t* atom = taris_solve_atom_ex(z_cur, "2p", ch_frac, 1, 0.0, 1, 2.0 / 3.0, &err);
                if (err != 0 || !atom || !std::isfinite(taris_atom_total_electrons(atom))) {
                    failures.fetch_add(1);
                }
                taris_free_atom(atom);

                taris_mt_t* mt = taris_build_muffintin(
                    2, z_pair, x_pair, y_pair, z_pos, is_abs, nullptr, nullptr, holes, nullptr,
                    TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, 0.0, 1.7, 2.0 / 3.0, &err);
                if (err != 0 || !mt || std::abs(taris_mt_v_cons_ry(mt) - ref_v0) > 1e-12) {
                    failures.fetch_add(1);
                    taris_free_muffintin(mt);
                    continue;
                }
                taris_tmat_t* tm = taris_compute_tmatrix(
                    mt, 2, energies, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 8, 40, 1e-5, 0.01, &err);
                if (err != 0 || !tm) {
                    failures.fetch_add(1);
                    taris_free_tmatrix(tm);
                    taris_free_muffintin(mt);
                    continue;
                }
                double tre[9], tim[9];
                taris_tmat_get_entry(tm, 1, 0, tre, tim, nullptr, nullptr, nullptr, nullptr);
                for (int l = 0; l <= 8; ++l) {
                    if (!std::isfinite(tre[l]) || !std::isfinite(tim[l]) ||
                        std::abs(tre[l] - ref_tre[l]) > 1e-12 ||
                        std::abs(tim[l] - ref_tim[l]) > 1e-12) {
                        failures.fetch_add(1);
                        break;
                    }
                }
                taris_rad_t* rad = taris_compute_radial_integrals(mt, tm, 0, "2p3/2", TARIS_SPEC_PED, &err);
                double e1r[2], e1i[2];
                if (err != 0 || !rad || taris_rad_get_energy(rad, 1, 0, e1r, e1i, nullptr, nullptr) != 0 ||
                    !std::isfinite(e1r[0]) || !std::isfinite(e1i[0])) {
                    failures.fetch_add(1);
                }
                taris_free_radial_integrals(rad);
                taris_free_tmatrix(tm);
                taris_free_muffintin(mt);
            }
        });
    }
    for (auto& w : workers) w.join();
    if (failures.load() != 0) {
        std::fprintf(stderr, "FAIL: concurrent SCF/MT/continuum stress recorded %d failure(s)\n",
                     failures.load());
        return 1;
    }
    return 0;
}

int test_tmatrix_device_ptrs_abi() {
    taris_tmat_device_view_t view{};
    if (taris_tmatrix_get_device_ptrs(nullptr, &view) == 0 ||
        taris_tmatrix_get_device_ptrs(nullptr, nullptr) == 0) {
        std::fprintf(stderr, "FAIL: null handle accepted by taris_tmatrix_get_device_ptrs\n");
        return 1;
    }

    const int z[2] = {29, 29};
    const double x[2] = {0.0, 2.556 * TARIS_ANGSTROM_TO_BOHR};
    const double y[2] = {0.0, 0.0};
    const double zp[2] = {0.0, 0.0};
    const int is_abs[2] = {1, 0};
    const double ion[2] = {0.0, 0.0};
    const int crelax[2] = {1, 1};
    const char* holes[2] = {"2p", nullptr};
    int err = 0;
    taris_mt_t* mt = taris_build_muffintin(
        2, z, x, y, zp, is_abs, ion, crelax, holes, nullptr,
        TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, 0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, &err);
    if (err != 0 || !mt) {
        std::fprintf(stderr, "FAIL: Cu2 build_muffintin failed (%d)\n", err);
        taris_free_muffintin(mt);
        return 1;
    }

    const double energies[2] = {80.0 * TARIS_EV_TO_RY, 200.0 * TARIS_EV_TO_RY};
    taris_tmat_t* tm = taris_compute_tmatrix(
        mt, 2, energies, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 5, 40, 1e-5, 0.0, &err);
    if (err != 0 || !tm) {
        std::fprintf(stderr, "FAIL: Cu2 compute_tmatrix failed (%d)\n", err);
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
        return 1;
    }

    if (taris_tmatrix_get_device_ptrs(tm, nullptr) == 0) {
        std::fprintf(stderr, "FAIL: null out_view accepted by taris_tmatrix_get_device_ptrs\n");
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
        return 1;
    }

    taris_tmat_device_view_t v1{}, v2{};
    const int rc1 = taris_tmatrix_get_device_ptrs(tm, &v1);
    const int rc2 = taris_tmatrix_get_device_ptrs(tm, &v2);
    if (taris_gpu_available()) {
        if (rc1 != 0 || rc2 != 0 || v1.n_energies != 2 || v1.n_prototypes != 2 ||
            v1.n_atoms != 2 || v1.stride != 6 ||
            !v1.d_k_eff || !v1.d_t_plus || !v1.d_t_minus ||
            !v1.d_delta_plus || !v1.d_delta_minus || !v1.d_lmax_used || !v1.d_atom_to_proto ||
            v1.d_k_eff != v2.d_k_eff || v1.d_t_plus != v2.d_t_plus ||
            v1.d_atom_to_proto != v2.d_atom_to_proto) {
            std::fprintf(stderr, "FAIL: GPU device ptrs invalid rc=(%d,%d) n=(%d,%d,%d) stride=%d\n",
                         rc1, rc2, v1.n_energies, v1.n_prototypes, v1.n_atoms, v1.stride);
            taris_free_tmatrix(tm);
            taris_free_muffintin(mt);
            return 1;
        }
    } else {
        if (rc1 != 90 || rc2 != 90 || v1.d_k_eff != nullptr || v1.d_t_plus != nullptr) {
            std::fprintf(stderr, "FAIL: CPU-only device ptrs expected rc=90 & NULL, got rc=(%d,%d)\n",
                         rc1, rc2);
            taris_free_tmatrix(tm);
            taris_free_muffintin(mt);
            return 1;
        }
    }

    taris_free_tmatrix(tm);
    taris_free_muffintin(mt);
    return 0;
}

int test_mpse_adversarial_abi() {
    /* 1. Invalid pole counts, NULL pointers, negative/NaN/Inf params */
    int err = 0;
    const double w_ok[1] = {1.0};
    const double g_ok[1] = {0.2};
    const double wt_ok[1] = {1.0};
    const double nan_v = std::numeric_limits<double>::quiet_NaN();
    const double inf_v = std::numeric_limits<double>::infinity();

    if (taris_poles_create(0, w_ok, g_ok, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    if (taris_poles_create(257, w_ok, g_ok, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    if (taris_poles_create(1, nullptr, g_ok, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    const double w_neg[1] = {-0.5};
    if (taris_poles_create(1, w_neg, g_ok, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    const double g_neg[1] = {-0.1};
    if (taris_poles_create(1, w_ok, g_neg, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    const double w_nan[1] = {nan_v};
    if (taris_poles_create(1, w_nan, g_ok, wt_ok, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    const double wt_inf[1] = {inf_v};
    if (taris_poles_create(1, w_ok, g_ok, wt_inf, 1.0, 0.0, &err) != nullptr || err == 0) return 1;
    if (taris_poles_create(1, w_ok, g_ok, wt_ok, -1.0, 0.0, &err) != nullptr || err == 0) return 1;
    if (taris_poles_create(1, w_ok, g_ok, wt_ok, 1.0, -0.1, &err) != nullptr || err == 0) return 1;

    taris_poles_t* ps = taris_poles_create(1, w_ok, g_ok, wt_ok, 1.0, 0.0, &err);
    if (!ps || err != 0) return 1;

    /* 2. Bad struct_size & NULL guards on query / tmatrix_v3 */
    taris_mpse_config_t bad_cfg{};
    taris_mpse_config_default(&bad_cfg);
    bad_cfg.struct_size = 4;
    const double e1[1] = {5.0};
    double re = 0.0, im = 0.0;
    if (taris_se_eval_batch(ps, &bad_cfg, 2.5, 0.0, 0.0, 0.0, TARIS_REL_SR, 1, e1,
                            &re, &im, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr) == 0) {
        taris_poles_free(ps);
        return 1;
    }
    if (taris_se_eval_offshell_ry(nullptr, nullptr, 2.5, 1.0, 1, e1, &re, &im) == 0) {
        taris_poles_free(ps);
        return 1;
    }

    /* 3. Contradictory TARIS_XC_PENN_COMPLEX + TARIS_DISP_LUNDQVIST must be rejected */
    const int z2[2] = {29, 0};  /* Cu + Z=0 empty sphere */
    const double x2[2] = {0.0, 2.0};
    const double y2[2] = {0.0, 0.0};
    const double zp2[2] = {0.0, 0.0};
    const int abs2[2] = {1, 0};
    taris_mt_t* mt_penn = taris_build_muffintin(
        2, z2, x2, y2, zp2, abs2, nullptr, nullptr, nullptr, nullptr,
        TARIS_XC_PENN_COMPLEX, 0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, &err);
    if (!mt_penn || err != 0) {
        taris_poles_free(ps);
        return 1;
    }
    taris_mpse_config_t bad_disp{};
    taris_mpse_config_default(&bad_disp);
    bad_disp.dispersion_mode = TARIS_DISP_LUNDQVIST;
    taris_tmat_options_t opt{};
    taris_tmat_options_default(&opt);
    opt.mpse_override = &bad_disp;
    if (taris_compute_tmatrix_v3(mt_penn, 1, e1, &opt, nullptr, &err) != nullptr || err == 0) {
        taris_free_muffintin(mt_penn);
        taris_poles_free(ps);
        return 1;
    }

    /* 4. OpenMP concurrent queries on immutable taris_mt_t* */
    int bad_omp = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : bad_omp)
#endif
    for (int t = 0; t < 8; ++t) {
        double r_o = 0.0, i_o = 0.0;
        const double e_t = (3.0 + t) * 1.0;
        if (taris_mt_query_self_energy(
                mt_penn, ps, nullptr, TARIS_REL_SR, 0.0, 0.0, 1, &e_t,
                &r_o, &i_o, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr) != 0 ||
            !std::isfinite(r_o) || !std::isfinite(i_o)) {
            bad_omp += 1;
        }
    }

    taris_free_muffintin(mt_penn);
    taris_poles_free(ps);
    return bad_omp == 0 ? 0 : 1;
}

}  // namespace

int main() {
    int failures = 0;
    auto run = [&](const char* name, int (*fn)()) {
        const auto t0 = std::chrono::steady_clock::now();
        const int rc = fn();
        const double ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();
        std::printf("[%s] %s (%.1f ms)\n", rc == 0 ? "PASS" : "FAIL", name, ms);
        if (rc != 0) ++failures;
    };
    run("bessel_wronskian_recurrence_and_huge_z_errors", test_bessel_wronskian_recurrence_and_huge_z_errors);
    run("xc_continuity_near_fermi_and_nonfinite_instant_return", test_xc_continuity_near_fermi_and_nonfinite_instant_return);
    run("lowdin_uniform_grid_zero_limit_yukawa_and_gemm_parity", test_lowdin_uniform_grid_zero_limit_yukawa_and_gemm_parity);
    run("abi_adversarial_boundaries_and_fuzzing", test_abi_adversarial_boundaries_and_fuzzing);
    run("multithreaded_scf_cache_mt_and_continuum_stress", test_multithreaded_scf_cache_mt_and_continuum_stress);
    run("tmatrix_device_ptrs_abi", test_tmatrix_device_ptrs_abi);
    run("mpse_adversarial_abi", test_mpse_adversarial_abi);
    if (failures != 0) {
        std::fprintf(stderr, "taris C++ adversarial ABI tests FAILED (%d/%d).\n", failures, 7);
        return 1;
    }
    std::printf("taris C++ adversarial ABI tests PASSED (7/7).\n");
    return 0;
}
