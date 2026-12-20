#include "taris/mpse.hpp"
#include "taris/continuum.hpp"
#include "taris/muffintin.hpp"
#include "taris/taris.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEvToRy = TARIS_EV_TO_RY;
constexpr double kAngToBohr = TARIS_ANGSTROM_TO_BOHR;

struct FailCounter {
    int n = 0;
    void check(bool cond, const char* msg) {
        if (!cond) {
            std::fprintf(stderr, "FAIL: %s\n", msg);
            ++n;
        }
    }
};

/* Helper: build a diamond Si cluster of ~35 atoms centered at (0,0,0) */
taris_mt_t* build_diamond_si_cluster(int xc_mode, int* out_err) {
    constexpr double a = 5.431 * kAngToBohr;
    const double basis[8][3] = {
        {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0},
        {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25},
    };
    std::vector<int> z;
    std::vector<double> x, y, zp;
    std::vector<int> is_abs;
    const double r_cut = 1.05 * a;
    for (int ix = -2; ix <= 2; ++ix) {
        for (int iy = -2; iy <= 2; ++iy) {
            for (int iz = -2; iz <= 2; ++iz) {
                for (int b = 0; b < 8; ++b) {
                    const double px = (ix + basis[b][0]) * a;
                    const double py = (iy + basis[b][1]) * a;
                    const double pz = (iz + basis[b][2]) * a;
                    const double r = std::sqrt(px * px + py * py + pz * pz);
                    if (r <= r_cut) {
                        z.push_back(14);
                        x.push_back(px);
                        y.push_back(py);
                        zp.push_back(pz);
                        is_abs.push_back(r < 1e-6 ? 1 : 0);
                    }
                }
            }
        }
    }
    return taris_build_muffintin(
        z.size(), z.data(), x.data(), y.data(), zp.data(),
        is_abs.data(), nullptr, nullptr, nullptr, nullptr,
        xc_mode, 0.0, 0.9 * kAngToBohr, 2.0 / 3.0, out_err);
}

/* Helper: build a 55-atom FCC Cu cuboctahedron */
taris_mt_t* build_cu55_cluster(int xc_mode, int* out_err) {
    constexpr double a = 3.615 * kAngToBohr;
    const double basis[4][3] = {
        {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0},
    };
    std::vector<int> z;
    std::vector<double> x, y, zp;
    std::vector<int> is_abs;
    const double r_cut = 1.45 * a;
    for (int ix = -2; ix <= 2; ++ix) {
        for (int iy = -2; iy <= 2; ++iy) {
            for (int iz = -2; iz <= 2; ++iz) {
                for (int b = 0; b < 4; ++b) {
                    const double px = (ix + basis[b][0]) * a;
                    const double py = (iy + basis[b][1]) * a;
                    const double pz = (iz + basis[b][2]) * a;
                    const double r = std::sqrt(px * px + py * py + pz * pz);
                    if (r <= r_cut) {
                        z.push_back(29);
                        x.push_back(px);
                        y.push_back(py);
                        zp.push_back(pz);
                        is_abs.push_back(r < 1e-6 ? 1 : 0);
                    }
                }
            }
        }
    }
    return taris_build_muffintin(
        z.size(), z.data(), x.data(), y.data(), zp.data(),
        is_abs.data(), nullptr, nullptr, nullptr, nullptr,
        xc_mode, 0.0, 0.9 * kAngToBohr, 2.0 / 3.0, out_err);
}

/* Helper: build a small single-atom MT for Z=1..103 passivity check */
taris_mt_t* build_single_atom_mt(int z_val, int* out_err) {
    const double zero = 0.0;
    const int is_abs = 1;
    return taris_build_muffintin(
        1, &z_val, &zero, &zero, &zero, &is_abs, nullptr, nullptr, nullptr, nullptr,
        TARIS_XC_MPSE_COMPLEX, 0.0, 0.9 * kAngToBohr, 2.0 / 3.0, out_err);
}

void test_1_single_pole_hl_reduction(FailCounter& fc) {
    using namespace taris::mpse;
    const double rs_vals[] = {0.5, 1.5, 2.669, 4.0, 6.0, 10.0};
    const double e_ev_vals[] = {1.0, 20.0, 80.0, 250.0, 1000.0, 2000.0};
    double max_err_cheb_vs_ana = 0.0;
    double max_err_vs_legacy = 0.0;

    for (double rs : rs_vals) {
        const double wp_ry = rs_to_wp_ry(rs);
        const double w1 = wp_ry, g1 = 0.0, wt1 = 1.0;
        PoleSet ps{};
        fc.check(create_pole_set(1, &w1, &g1, &wt1, wp_ry, 0.0, ps) == 0, "create single pole");

        MpseConfig cfg_cheb{};
        cfg_cheb.eval_mode = EvalMode::Chebyshev;
        MpseConfig cfg_ana{};
        cfg_ana.eval_mode = EvalMode::Analytic;

        for (double e_ev : e_ev_vals) {
            const double e_ry = e_ev * kEvToRy;
            const auto s_ch = eval_mpse_point(ps, cfg_cheb, rs, rs, e_ry, 0, false);
            const auto s_an = eval_mpse_point(ps, cfg_ana, rs, rs, e_ry, 0, false);
            max_err_cheb_vs_ana = std::max(max_err_cheb_vs_ana, std::abs(s_ch.re_ry - s_an.re_ry));
            max_err_cheb_vs_ana = std::max(max_err_cheb_vs_ana, std::abs(s_ch.im_mag_ry - s_an.im_mag_ry));

            double leg_re = 0.0, leg_im = 0.0;
            taris_eval_xc(TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, rs, e_ry, 2.0 / 3.0, &leg_re, &leg_im);
            max_err_vs_legacy = std::max(max_err_vs_legacy, std::abs(s_an.re_ry - leg_re));
            max_err_vs_legacy = std::max(max_err_vs_legacy, std::abs(s_an.im_mag_ry - leg_im));
        }
    }
    std::printf("[Test 1] Single-pole HL: max(cheb-ana)=%.3e Ry, max(ana-legacy)=%.3e Ry\n",
                max_err_cheb_vs_ana, max_err_vs_legacy);
    fc.check(max_err_cheb_vs_ana < 1e-8, "single-pole cheb vs analytic < 1e-8 Ry");
    fc.check(max_err_vs_legacy < 5e-4, "single-pole analytic vs legacy continuity < 5e-4 Ry");

    /* Continuous gamma -> 0+ convergence at Cu rs=2.669, E=100 eV */
    const double rs = 2.669;
    const double wp = rs_to_wp_ry(rs);
    const double e_ry = 100.0 * kEvToRy;
    MpseConfig cfg{};
    double prev_diff = 1e9;
    const double gammas[] = {0.2, 0.05, 0.01};
    double ref_re = 0.0, ref_im = 0.0;
    {
        const double g0 = 0.0, wt = 1.0;
        PoleSet p0{};
        create_pole_set(1, &wp, &g0, &wt, wp, 0.0, p0);
        const auto s0 = eval_mpse_point(p0, cfg, rs, rs, e_ry, 0, false);
        ref_re = s0.re_ry;
        ref_im = s0.im_mag_ry;
    }
    for (double g : gammas) {
        const double wt = 1.0;
        PoleSet pg{};
        create_pole_set(1, &wp, &g, &wt, wp, 0.0, pg);
        const auto sg = eval_mpse_point(pg, cfg, rs, rs, e_ry, 0, false);
        const double diff = std::hypot(sg.re_ry - ref_re, sg.im_mag_ry - ref_im);
        fc.check(diff < prev_diff, "gamma -> 0+ converges monotonically");
        prev_diff = diff;
    }
}

void test_2_regime_ii_viete_and_cutoff(FailCounter& fc) {
    using namespace taris::mpse;
    const double xk = 5.0;
    const double xkm = xk - 1.0;
    const double wt = std::sqrt(80.0);
    const double got = eval_spp_universal_im_viete(xk, xkm, wt);

    /* Exact reference value independently verified in 40-digit mpmath:
     * q1=2.643193979818758, q2=3.8588248456671117, I=0.02256995713700126 */
    constexpr double kRef = 0.02256995713700126;
    const double err = std::abs(got - kRef);
    std::printf("[Test 2] Regime-II Viète (xk=5, wt^2=80): got=%.15f, err=%.3e\n", got, err);
    fc.check(err < 1e-14, "Regime-II Viète matches 40-digit mpmath to < 1e-14");

    /* Bitwise 0.0 at and above exact two-branch cutoff */
    const double wt_max_b1 = lundqvist_wt_max(1.5, 0.5);
    const double wt_max_b2 = lundqvist_wt_max(5.0, 4.0);
    fc.check(eval_spp_universal_im_viete(1.5, 0.5, wt_max_b1) == 0.0, "bitwise 0 at Branch-1 cutoff");
    fc.check(eval_spp_universal_im_viete(1.5, 0.5, wt_max_b1 * 1.001) == 0.0, "bitwise 0 above Branch-1 cutoff");
    fc.check(eval_spp_universal_im_viete(5.0, 4.0, wt_max_b2) == 0.0, "bitwise 0 at Branch-2 cutoff");
    fc.check(eval_spp_universal_im_viete(5.0, 4.0, wt_max_b2 * 1.001) == 0.0, "bitwise 0 above Branch-2 cutoff");
}

void test_3_table_parity_and_dilute(FailCounter& fc) {
    using namespace taris::mpse;
    const double rs_int = 2.669;
    const double wp_ref = rs_to_wp_ry(rs_int);
    const double ws[3] = {0.7 * wp_ref, 1.3 * wp_ref, 4.5 * wp_ref};
    const double gs[3] = {0.15 * wp_ref, 0.25 * wp_ref, 0.8 * wp_ref};
    const double wts[3] = {0.45, 0.35, 0.20};
    PoleSet ps{};
    fc.check(create_pole_set(3, ws, gs, wts, wp_ref, 0.0, ps) == 0, "create 3-pole set");

    MpseConfig cfg{};
    const double e_ry = 150.0 * kEvToRy;
    const auto tbl = build_mpse_energy_table(ps, cfg, rs_int, e_ry, 0.05, 30.0, 1, false);
    double max_re_err = 0.0, max_im_err = 0.0;
    for (double rs : {0.05, 0.2, 0.8, 1.5, 2.669, 5.0, 12.0, 29.0}) {
        double re_t = 0.0, im_t = 0.0;
        eval_mpse_table_fast(tbl, rs, &re_t, &im_t);
        const auto pt = eval_mpse_point(ps, cfg, rs, rs_int, e_ry, 1, false);
        max_re_err = std::max(max_re_err, std::abs(re_t - pt.re_ry));
        max_im_err = std::max(max_im_err, std::abs(im_t - pt.im_mag_ry));
    }
    std::printf("[Test 3] 1D MpseEnergyTable vs pointwise: max_re=%.3e Ry, max_im=%.3e Ry\n",
                max_re_err, max_im_err);
    fc.check(max_re_err < 1e-6 && max_im_err < 1e-6, "MpseEnergyTable matches pointwise < 1e-6 Ry");

    /* Dilute empty-sphere limit rs = 30..1e6: finite, smooth linear density decay */
    double re_30 = 0.0, im_30 = 0.0, re_300 = 0.0, im_300 = 0.0, re_1e6 = 0.0, im_1e6 = 0.0;
    eval_mpse_table_fast(tbl, 30.0, &re_30, &im_30);
    eval_mpse_table_fast(tbl, 300.0, &re_300, &im_300);
    eval_mpse_table_fast(tbl, 1e6, &re_1e6, &im_1e6);
    fc.check(std::isfinite(re_300) && std::isfinite(im_300) && std::isfinite(re_1e6) && std::isfinite(im_1e6),
             "dilute rs up to 1e6 is finite");
    fc.check(im_300 < im_30 && im_1e6 < im_300 && im_1e6 >= 0.0, "dilute Im decays monotonically to 0");
    fc.check(std::abs(im_300 / std::max(1e-30, im_30) - 1e-3) < 1e-2, "dilute Im scales as (rs_cut/rs)^3");

    /* Near-Fermi eps = 1e-12 */
    const double ef = rs_to_ef_ry(rs_int);
    const auto nf = eval_mpse_point(ps, cfg, rs_int, rs_int, 1e-12 * ef, 0, false);
    fc.check(std::isfinite(nf.re_ry) && nf.im_mag_ry == 0.0, "near-Fermi finite and zero damping");
}

void test_4_causality_and_kk(FailCounter& fc) {
    using namespace taris::mpse;
    /* Bitwise zero Im for E <= E_F + E_g on metal (E_g=0) and MgO insulator (E_g=7.8 eV) */
    const double rs = 2.669;
    const double wp = rs_to_wp_ry(rs);
    const double ws[2] = {0.8 * wp, 2.0 * wp};
    const double gs[2] = {0.3 * wp, 0.5 * wp};
    const double wts[2] = {0.6, 0.4};
    MpseConfig cfg{};
    {
        PoleSet pm{};
        create_pole_set(2, ws, gs, wts, wp, 0.0, pm);
        const auto s0 = eval_mpse_point(pm, cfg, rs, rs, 0.0, 0, false);
        fc.check(s0.im_mag_ry == 0.0, "metal Luttinger bitwise Im(EF)==0");
    }
    {
        const double eg_mgo = 7.8 * kEvToRy;
        PoleSet pi{};
        create_pole_set(2, ws, gs, wts, wp, eg_mgo, pi);
        for (double e_ev : {0.0, 1.0, 4.0, 7.7}) {
            const auto si = eval_mpse_point(pi, cfg, rs, rs, e_ev * kEvToRy, 0, false);
            fc.check(si.im_mag_ry == 0.0, "insulator bitwise Im(E < EF+Eg)==0");
        }
    }

    /* q=0 dielectric f-sum conservation & L2 ELF fit check */
    const size_t ng = 400;
    std::vector<double> wgrid(ng), elf(ng);
    const double w0 = 1.2, g0 = 0.5;
    for (size_t i = 0; i < ng; ++i) {
        const double u = static_cast<double>(i) / static_cast<double>(ng - 1);
        wgrid[i] = 0.05 * std::pow(2000.0, u);
        const double w = wgrid[i];
        const double d = w * w - w0 * w0;
        elf[i] = (g0 * w) / (d * d + g0 * g0 * w * w);
    }
    taris_poles_diagnostics_t diag{};
    int err = 0;
    taris_poles_t* fp = taris_poles_fit_elf(
        ng, wgrid.data(), elf.data(), 0.0, 0.0, 12,
        TARIS_ELF_FIT_KAS_EQUAL_AREA, 1, 0.02, 1, &diag, &err);
    fc.check(err == 0 && fp != nullptr, "ELF fit succeeded");
    if (fp) {
        std::vector<double> u_w(diag.n_poles), u_g(diag.n_poles), u_wt(diag.n_poles);
        double u_wp = 0.0, u_eg = 0.0;
        fc.check(taris_poles_unpack(fp, diag.n_poles, u_w.data(), u_g.data(), u_wt.data(), &u_wp, &u_eg) == 0,
                 "poles unpack succeeded");
        double wsum = 0.0;
        for (double x : u_wt) wsum += x;
        fc.check(std::abs(wsum - 1.0) < 1e-13, "f-sum normalized to < 1e-13");
        taris_poles_free(fp);
    }

    /* Fixed-k off-shell retarded Kramers-Kronig check inside the Fermi gap (no PV pole!)
     * Re Sigma_c^R(k, E_F) = (1/pi) int_{-inf}^{inf} |Im Sigma_c^R(k, E')| / (E_F - E') dE' */
    {
        const double rs_t = 2.0;
        const double kf = 1.0 / (hl_alpha() * rs_t);
        const double ef = kf * kf;
        const double k_test = 2.0 * kf;
        const double wp_t = 1.0 * ef;  /* wt = wp_t / (2 ef) = 0.5 */
        const double g_t = 0.0, wt_t = 1.0;
        int cerr = 0;
        taris_poles_t* p1 = taris_poles_create(1, &wp_t, &g_t, &wt_t, wp_t, 0.0, &cerr);
        fc.check(cerr == 0 && p1 != nullptr, "create off-shell KK pole");
        if (p1) {
            double re_direct = 0.0, im_at_ef = 0.0;
            fc.check(taris_se_eval_offshell_ry(p1, nullptr, rs_t, k_test, 1, &ef, &re_direct, &im_at_ef) == 0,
                     "off-shell eval at E_F");
            fc.check(im_at_ef == 0.0, "off-shell Im(E_F) == 0");

            /* 32-pt Gauss-Legendre with t^4-graded endpoint mapping across exact hole/particle corners
             * (resolves the logarithmic singularity at e_half = 0.5*xk^2 + wt) plus [50, inf) tail. */
            static constexpr double kX32[16] = {
                0.99726386184948156, 0.98561151154526834, 0.96476225558750643, 0.93490607593773969,
                0.89632115576605212, 0.84936761373256997, 0.79448379596794241, 0.73218211874028968,
                0.66304426693021520, 0.58771575724076233, 0.50689990893222939, 0.42135127613063535,
                0.33186860228212765, 0.23928736225213707, 0.14447196158279649, 0.04830766568773832
            };
            static constexpr double kW32[16] = {
                0.00701861000947010, 0.01627439473090567, 0.02539206530926206, 0.03427386291302143,
                0.04283589802222668, 0.05099805926237618, 0.05868409347853555, 0.06582222277636185,
                0.07234579410884851, 0.07819389578707031, 0.08331192422694676, 0.08765209300440381,
                0.09117387869576388, 0.09384439908080457, 0.09563872007927486, 0.09654008851472780
            };
            const double wt_l = wp_t / (2.0 * ef);
            const double xk_l = k_test / kf;
            auto wq_l = [&](double q) {
                const double q2 = q * q;
                return std::sqrt(wt_l * wt_l + (1.0 / 3.0) * q2 + 0.25 * q2 * q2);
            };
            std::vector<double> e_pts, w_pts;
            auto add_graded_seg = [&](double a, double b) {
                const double m = 0.5 * (a + b);
                const double ha = m - a;
                const double hb = b - m;
                for (int side = 0; side < 2; ++side) {
                    const double span = (side == 0) ? ha : hb;
                    for (int i = 0; i < 16; ++i) {
                        for (int sgn : {-1, +1}) {
                            const double t = 0.5 * (1.0 + sgn * kX32[i]);
                            const double wt_t = 0.5 * kW32[i];
                            const double t2 = t * t;
                            const double u = t2 * t2;
                            const double du = 4.0 * t2 * t * wt_t;
                            const double eh = (side == 0) ? (a + span * u) : (b - span * u);
                            e_pts.push_back(2.0 * ef * eh);
                            w_pts.push_back((span * du) / (0.5 - eh));
                        }
                    }
                }
            };
            /* Hole segment */
            add_graded_seg(0.5 - wq_l(3.0), 0.5 - wq_l(1.0));
            /* Particle segments split at exact corners and log singularity */
            const double eh_p0 = 0.5 + wq_l(1.0);
            const double eh_ps = 0.5 * xk_l * xk_l + wt_l;
            const double eh_p1 = 0.5 + wq_l(3.0);
            const double eh_cut = 50.0;
            add_graded_seg(eh_p0, eh_ps);
            add_graded_seg(eh_ps, eh_p1);
            add_graded_seg(eh_p1, eh_cut);
            /* Tail [eh_cut, inf): e = eh_cut / y^2, y in (0, 1] */
            for (int i = 0; i < 16; ++i) {
                for (int sgn : {-1, +1}) {
                    const double y = 0.5 * (1.0 + sgn * kX32[i]);
                    const double wy = 0.5 * kW32[i];
                    const double y2 = y * y;
                    const double eh = eh_cut / y2;
                    const double de = (2.0 * eh_cut / (y2 * y)) * wy;
                    e_pts.push_back(2.0 * ef * eh);
                    w_pts.push_back(de / (0.5 - eh));
                }
            }
            std::vector<double> im_vals(e_pts.size());
            taris_se_eval_offshell_ry(
                p1, nullptr, rs_t, k_test, e_pts.size(), e_pts.data(), nullptr, im_vals.data());
            double kk_re = 0.0;
            for (size_t i = 0; i < e_pts.size(); ++i) {
                kk_re += im_vals[i] * w_pts[i];
            }
            kk_re /= kPi;
            const double kk_err = std::abs(kk_re - re_direct);
            std::printf("[Test 4] Fixed-k off-shell KK at E_F: direct=%.15f, KK=%.15f, diff=%.3e\n",
                        re_direct, kk_re, kk_err);
            fc.check(kk_err < 1e-10, "fixed-k off-shell KK (hole+particle) < 1e-10 Ry");
            taris_poles_free(p1);
        }
    }
}

void test_5_relativistic_high_e(FailCounter& fc) {
    const double rs = 2.669;
    const double wp = taris::mpse::rs_to_wp_ry(rs);
    const double g = 0.0, wt = 1.0;
    int err = 0;
    taris_poles_t* p = taris_poles_create(1, &wp, &g, &wt, wp, 0.0, &err);
    fc.check(err == 0 && p != nullptr, "create pole for rel test");
    if (!p) return;

    const double e5k = 5000.0 * kEvToRy;
    double lam_nr = 0.0, lam_sr = 0.0;
    taris_se_eval_batch(p, nullptr, rs, 0.0, 0.0, 0.0, TARIS_REL_NR, 1, &e5k,
                        nullptr, nullptr, &lam_nr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    taris_se_eval_batch(p, nullptr, rs, 0.0, 0.0, 0.0, TARIS_REL_SR, 1, &e5k,
                        nullptr, nullptr, &lam_sr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    const double ratio = lam_sr / lam_nr;
    std::printf("[Test 5] Relativistic 5 keV IMFP ratio (SR/NR): %.5f (target ~0.9855)\n", ratio);
    fc.check(ratio < 1.0 && std::abs(ratio - 0.9855) < 0.015,
             "5 keV relativistic IMFP matches Shinotsuka longitudinal scaling");
    taris_poles_free(p);
}

void test_6_voronoi_and_z_passivity(FailCounter& fc) {
    int err = 0;
    taris_mt_t* mt_si = build_diamond_si_cluster(TARIS_XC_MPSE_COMPLEX, &err);
    fc.check(err == 0 && mt_si != nullptr, "build diamond Si cluster");
    if (mt_si) {
        taris_poles_diagnostics_t diag{};
        taris_poles_t* ps = taris_poles_auto_from_mt(mt_si, 0.0, 0.0, 12, &diag, &err);
        fc.check(err == 0 && ps != nullptr, "auto poles for diamond Si");
        if (ps) {
            constexpr double a = 5.431 * kAngToBohr;
            const double exact_vol = (a * a * a) / 8.0;
            const double exact_wp_ry = 2.0 * std::sqrt(4.0 * kPi * (14.0 / exact_vol));
            const double rel_err = std::abs(diag.omega_p_ref_ry - exact_wp_ry) / exact_wp_ry;
            std::printf("[Test 6] Diamond Si Voronoi wp_ref=%.4f Ry (exact=%.4f Ry, err=%.3f%%, ps_sum=%.5f)\n",
                        diag.omega_p_ref_ry, exact_wp_ry, 100.0 * rel_err, diag.kk_ps_sum);
            fc.check(rel_err < 0.02, "Diamond Si Voronoi omega_p_ref matches exact a^3/8 to < 2%");
            fc.check(diag.kk_ps_sum <= 1.0 + 1e-10, "Diamond Si algebraic passivity sum g_j <= 1");
            taris_poles_free(ps);
        }
        taris_free_muffintin(mt_si);
    }

    const int z_list[] = {1, 2, 3, 6, 13, 14, 29, 47, 55, 74, 79, 92};
    for (int zv : z_list) {
        int aerr = 0;
        taris_mt_t* mt = build_single_atom_mt(zv, &aerr);
        fc.check(aerr == 0 && mt != nullptr, "build single atom MT for passivity check");
        if (!mt) continue;
        taris_poles_diagnostics_t diag{};
        taris_poles_t* ps = taris_poles_auto_from_mt(mt, 0.0, 0.0, 12, &diag, &aerr);
        fc.check(aerr == 0 && ps != nullptr, "auto poles for element");
        if (ps) {
            if (diag.kk_ps_sum > 1.0 + 1e-10) {
                std::fprintf(stderr, "FAIL: Z=%d ps_sum=%.12f > 1\n", zv, diag.kk_ps_sum);
                ++fc.n;
            }
            taris_poles_free(ps);
        }
        taris_free_muffintin(mt);
    }
}

void test_7_and_8_gpu_parity_and_speed(FailCounter& fc) {
    int err = 0;
    taris_mt_t* mt_cu = build_cu55_cluster(TARIS_XC_MPSE_COMPLEX, &err);
    fc.check(err == 0 && mt_cu != nullptr, "build Cu55 MPSE cluster");
    if (!mt_cu) return;

    const size_t np = 20;
    std::vector<double> ws(np), gs(np), wts(np);
    for (size_t j = 0; j < np; ++j) {
        ws[j] = (12.0 + 8.0 * j) * kEvToRy;
        gs[j] = (2.0 + 1.5 * j) * kEvToRy;
        wts[j] = 1.0 / (1.0 + 0.15 * j);
    }
    taris_poles_t* ps = taris_poles_create(np, ws.data(), gs.data(), wts.data(), 10.8 * kEvToRy, 0.0, &err);
    fc.check(err == 0 && ps != nullptr, "create 20-pole Cu set");

    const size_t ne = 37;
    std::vector<double> e_ry(ne);
    for (size_t i = 0; i < ne; ++i) e_ry[i] = (40.0 + 20.0 * i) * kEvToRy;

    /* Test 8: Speed check for CPU self-energy query / table build */
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> se_re(ne), se_im(ne);
    fc.check(taris_mt_query_self_energy(
                 mt_cu, ps, nullptr, TARIS_REL_SR, 0.0, 0.0, ne, e_ry.data(),
                 se_re.data(), se_im.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr) == 0,
             "taris_mt_query_self_energy succeeded");
    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::printf("[Test 8] Cu55 37E x 20-pole self-energy query: %.2f ms\n", ms);
    fc.check(ms < 500.0, "MPSE 37E query fast");

    /* Test 7: CPU vs GPU FP64 parity via taris_compute_tmatrix_v3 + device ptrs */
    taris_tmat_options_t opt_cpu{};
    taris_tmat_options_default(&opt_cpu);
    opt_cpu.rel_mode = TARIS_REL_SR;
    opt_cpu.lmax_mode = TARIS_LMAX_IMPOSED;
    opt_cpu.imposed_lmax = 8;
    opt_cpu.poles_override = ps;
    opt_cpu.backend = TARIS_BACKEND_CPU;
    opt_cpu.precision = TARIS_PREC_FP64;

    taris_telemetry_t tel_cpu{};
    taris_tmat_t* tm_cpu = taris_compute_tmatrix_v3(mt_cu, 8, e_ry.data(), &opt_cpu, &tel_cpu, &err);
    fc.check(err == 0 && tm_cpu != nullptr, "CPU MPSE tmatrix_v3 succeeded");

    if (taris_gpu_available() && tm_cpu) {
        taris_tmat_options_t opt_gpu = opt_cpu;
        opt_gpu.backend = TARIS_BACKEND_GPU;
        taris_telemetry_t tel_gpu{};
        taris_tmat_t* tm_gpu = taris_compute_tmatrix_v3(mt_cu, 8, e_ry.data(), &opt_gpu, &tel_gpu, &err);
        fc.check(err == 0 && tm_gpu != nullptr, "GPU MPSE tmatrix_v3 succeeded");
        if (tm_gpu) {
            const int stride = taris_tmat_max_l_global(tm_cpu) + 1;
            const size_t n_ent = static_cast<size_t>(taris_tmat_n_energies(tm_cpu)) *
                                 static_cast<size_t>(taris_tmat_n_prototypes(tm_cpu));
            std::vector<double> c_re(n_ent * stride), c_im(n_ent * stride);
            std::vector<double> g_re(n_ent * stride), g_im(n_ent * stride);
            taris_tmatrix_unpack_bulk(tm_cpu, stride, nullptr, nullptr, nullptr, nullptr, nullptr,
                                      c_re.data(), c_im.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
            taris_tmatrix_unpack_bulk(tm_gpu, stride, nullptr, nullptr, nullptr, nullptr, nullptr,
                                      g_re.data(), g_im.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
            double max_dt = 0.0;
            for (size_t i = 0; i < c_re.size(); ++i) {
                max_dt = std::max(max_dt, std::hypot(c_re[i] - g_re[i], c_im[i] - g_im[i]));
            }
            taris_tmat_device_view_t dview{};
            const int drc = taris_tmatrix_get_device_ptrs(tm_gpu, &dview);
            std::printf("[Test 7] GPU vs CPU FP64 MPSE max|dt|=%.3e, VRAM=%.2f MiB, dev_ptrs_rc=%d\n",
                        max_dt, tel_gpu.peak_vram_mb, drc);
            fc.check(max_dt < 1e-9, "GPU vs CPU FP64 MPSE parity < 1e-9");
            fc.check(drc == 0 && dview.d_t_plus != nullptr, "MPSE GPU device ptrs valid");
            taris_free_tmatrix(tm_gpu);
        }
    }
    if (tm_cpu) taris_free_tmatrix(tm_cpu);
    taris_poles_free(ps);
    taris_free_muffintin(mt_cu);
}

}  // namespace

int main() {
    FailCounter fc{};
    test_1_single_pole_hl_reduction(fc);
    test_2_regime_ii_viete_and_cutoff(fc);
    test_3_table_parity_and_dilute(fc);
    test_4_causality_and_kk(fc);
    test_5_relativistic_high_e(fc);
    test_6_voronoi_and_z_passivity(fc);
    test_7_and_8_gpu_parity_and_speed(fc);
    if (fc.n > 0) {
        std::fprintf(stderr, "test_taris_mpse: %d failure(s)\n", fc.n);
        return 1;
    }
    std::printf("PASS: test_taris_mpse\n");
    return 0;
}
