#include "taris/muffintin.hpp"
#include "taris/gpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace taris::mt {

namespace {

constexpr double kPi = 3.14159265358979323846;

double eval_g_on_log_grid(
    const std::vector<double>& r_src,
    const std::vector<double>& f_src,
    bool is_rho_rad,
    double s) {
    auto g_at = [&](size_t idx) -> double {
        return is_rho_rad ? (f_src[idx] / r_src[idx]) : (r_src[idx] * f_src[idx]);
    };
    const size_t n = r_src.size();
    if (s <= r_src.front()) return g_at(0);
    if (s >= r_src.back()) return 0.0;
    const double h = std::log(r_src.back() / r_src.front()) / static_cast<double>(n - 1);
    const double pos = std::log(s / r_src.front()) / h;
    const size_t idx = std::min(static_cast<size_t>(pos), n - 2);
    if (n < 4) {
        const double t = pos - static_cast<double>(idx);
        return (1.0 - t) * g_at(idx) + t * g_at(idx + 1);
    }
    /* 4-point cubic Lagrange in x = ln(r) for O(h^4) accuracy on s*V(s) and rho_rad(s)/s */
    size_t i0 = (idx == 0) ? 0 : idx - 1;
    if (i0 + 3 >= n) i0 = n - 4;
    const double u = pos - static_cast<double>(i0);
    const double u0 = u;
    const double u1 = u - 1.0;
    const double u2 = u - 2.0;
    const double u3 = u - 3.0;
    const double l0 = -(u1 * u2 * u3) / 6.0;
    const double l1 =  (u0 * u2 * u3) * 0.5;
    const double l2 = -(u0 * u1 * u3) * 0.5;
    const double l3 =  (u0 * u1 * u2) / 6.0;
    return l0 * g_at(i0) + l1 * g_at(i0 + 1) + l2 * g_at(i0 + 2) + l3 * g_at(i0 + 3);
}

/**
 * Integrate g(s) = s * f_src(s) (or rho_rad_src(s) / s) over [a, b]
 * cleanly using combined grid + Simpson sampling across the source log mesh.
 */
double integrate_segment(
    const std::vector<double>& r_src,
    const std::vector<double>& f_src,
    double a,
    double b,
    bool is_rho_rad) {
    if (b <= a) return 0.0;
    const double r_max = r_src.back();
    const double b_eff = std::min(b, r_max);
    const double a_eff = std::max(a, 0.0);
    if (b_eff <= a_eff) return 0.0;

    auto integrand = [&](double s) -> double {
        if (s <= 0.0) return is_rho_rad ? 0.0 : (r_src.front() * f_src.front());
        return eval_g_on_log_grid(r_src, f_src, is_rho_rad, s);
    };

    /* Collect source breakpoints strictly inside (a_eff, b_eff) */
    std::vector<double> pts;
    pts.reserve(128);
    pts.push_back(a_eff);
    auto it_lo = std::upper_bound(r_src.begin(), r_src.end(), a_eff);
    auto it_hi = std::lower_bound(r_src.begin(), r_src.end(), b_eff);
    /* Subdivide smoothly if huge gap */
    for (auto it = it_lo; it != it_hi; ++it) {
        pts.push_back(*it);
    }
    pts.push_back(b_eff);

    double total = 0.0;
    for (size_t i = 0; i + 1 < pts.size(); ++i) {
        const double x0 = pts[i];
        const double x1 = pts[i + 1];
        if (x1 <= x0) continue;
        const double xm = 0.5 * (x0 + x1);
        const double g0 = integrand(x0);
        const double gm = integrand(xm);
        const double g1 = integrand(x1);
        total += ((x1 - x0) / 6.0) * (g0 + 4.0 * gm + g1);
    }
    return total;
}

double loggrid_integrate_f(
    const std::vector<double>& r,
    const std::vector<double>& f,
    double r_lo,
    double r_hi) {
    /* Integrate f(r) dr across [r_lo, r_hi] on log grid using linear sub-segments */
    const double h = std::log(r.back() / r.front()) / static_cast<double>(r.size() - 1);
    auto eval_f = [&](double s) -> double {
        if (s <= r.front()) return f.front();
        if (s >= r.back()) return f.back();
        const double pos = std::log(s / r.front()) / h;
        const size_t idx = std::min(static_cast<size_t>(pos), r.size() - 2);
        const double t = pos - static_cast<double>(idx);
        return (1.0 - t) * f[idx] + t * f[idx + 1];
    };
    const int n_sub = 96;
    double acc = 0.0;
    const double dr = (r_hi - r_lo) / static_cast<double>(n_sub);
    for (int k = 0; k < n_sub; ++k) {
        const double a = r_lo + k * dr;
        const double b = a + dr;
        const double m = 0.5 * (a + b);
        acc += (dr / 6.0) * (eval_f(a) + 4.0 * eval_f(m) + eval_f(b));
    }
    return acc;
}

}  // namespace

void lowdin_spherical_average(
    const std::vector<double>& r_src,
    const std::vector<double>& f_src,
    double d_bohr,
    const std::vector<double>& r_dst,
    bool is_rho_rad,
    std::vector<double>& out_add) {
    if (d_bohr <= 1e-12 || r_src.empty() || f_src.size() != r_src.size()) {
        return;
    }
    out_add.resize(r_dst.size(), 0.0);
    const double r_tail = r_src.back();
    const double inv_2d = 0.5 / d_bohr;

    for (size_t i = 0; i < r_dst.size(); ++i) {
        const double r = r_dst[i];
        const double a = std::abs(d_bohr - r);
        if (a >= r_tail) continue;
        const double b = d_bohr + r;
        const double integral = integrate_segment(r_src, f_src, a, b, is_rho_rad);
        if (is_rho_rad) {
            out_add[i] += r * inv_2d * integral;
        } else {
            out_add[i] += (inv_2d / r) * integral;
        }
    }
}

MuffinTinModel build_muffintin_model(
    const std::vector<SiteSpec>& sites,
    XcType xc,
    double radius_overlapping,
    double hydrogen_radius_bohr,
    double alpha_xalpha,
    int* out_err) {
    return build_muffintin_model_ex(
        sites, xc, radius_overlapping, hydrogen_radius_bohr, alpha_xalpha,
        0 /* Cpu */, 0 /* Fp64 */, nullptr, nullptr, nullptr, nullptr, out_err);
}

MuffinTinModel build_muffintin_model_ex(
    const std::vector<SiteSpec>& sites,
    XcType xc,
    double radius_overlapping,
    double hydrogen_radius_bohr,
    double alpha_xalpha,
    int backend,
    int precision,
    int* out_backend_used,
    int* out_precision_used,
    double* out_gpu_ms,
    double* out_peak_vram_mb,
    int* out_err,
    int mt_mode,
    bool use_prototypes,
    double proto_tol_bohr) {
    if (out_backend_used) *out_backend_used = 0;
    if (out_precision_used) *out_precision_used = precision;
    if (out_gpu_ms) *out_gpu_ms = 0.0;
    if (out_peak_vram_mb) *out_peak_vram_mb = 0.0;
    MuffinTinModel model{};
    if (sites.empty()) {
        if (out_err) *out_err = 1;
        return model;
    }

    const size_t nat = sites.size();
    model.xc = xc;
    model.alpha_xalpha = alpha_xalpha;
    model.radius_overlapping = radius_overlapping;
    model.hydrogen_radius_bohr = hydrogen_radius_bohr;

    for (size_t i = 0; i < nat; ++i) {
        if (sites[i].z == 0 && (sites[i].is_absorber || !sites[i].core_hole.empty())) {
            if (out_err) *out_err = 8;
            return {};
        }
    }

    /* 1. Compute pairwise distance matrix (symmetric, Bohr) and real-atom NN distances */
    std::vector<std::vector<double>> dist(nat, std::vector<double>(nat, 0.0));
    std::vector<double> nn_dist(nat, 1e9);
    std::vector<double> real_nn_dist(nat, 1e9);
    for (size_t i = 0; i < nat; ++i) {
        for (size_t j = i + 1; j < nat; ++j) {
            const double dx = sites[i].x_bohr - sites[j].x_bohr;
            const double dy = sites[i].y_bohr - sites[j].y_bohr;
            const double dz = sites[i].z_bohr - sites[j].z_bohr;
            const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
            dist[i][j] = dist[j][i] = d;
            if (d > 1e-8) {
                if (d < nn_dist[i]) nn_dist[i] = d;
                if (d < nn_dist[j]) nn_dist[j] = d;
                if (sites[j].z > 0 && d < real_nn_dist[i]) real_nn_dist[i] = d;
                if (sites[i].z > 0 && d < real_nn_dist[j]) real_nn_dist[j] = d;
            }
        }
    }

    /* 2. Solve isolated atom once per unique electronic species */
    using SpeciesKey = std::tuple<int, bool, double, std::string, long long>;
    std::map<SpeciesKey, int> sp_map;
    std::vector<int> site_species(nat, 0);
    for (size_t i = 0; i < nat; ++i) {
        const double ch_frac = sites[i].is_absorber ? sites[i].core_hole_fraction : 1.0;
        const SpeciesKey key{
            sites[i].z,
            sites[i].charge_relaxation && sites[i].is_absorber,
            sites[i].ionicity,
            sites[i].is_absorber ? sites[i].core_hole : std::string(""),
            std::llround(ch_frac * 1e6)
        };
        auto it = sp_map.find(key);
        if (it == sp_map.end()) {
            int sp_err = 0;
            const char* hole_ptr = (sites[i].is_absorber && !sites[i].core_hole.empty())
                                   ? sites[i].core_hole.c_str()
                                   : nullptr;
            auto at = atomic::solve_atomic_scf(
                sites[i].z,
                hole_ptr,
                sites[i].charge_relaxation,
                sites[i].ionicity,
                true, /* always compute Dirac-Slater reference species density/Coulomb */
                alpha_xalpha,
                &sp_err,
                ch_frac);
            if (sp_err != 0) {
                if (out_err) *out_err = 10 + sp_err;
                return {};
            }
            const int sp_idx = static_cast<int>(model.species_atoms.size());
            sp_map[key] = sp_idx;
            model.species_atoms.push_back(std::move(at));
            site_species[i] = sp_idx;
        } else {
            site_species[i] = it->second;
        }
    }

    /* 3. Determine muffin-tin and Wigner-Seitz radii per site (Pass 1: real atoms, Pass 2: Z=0 empty spheres) */
    std::vector<double> r_mt_site(nat, 2.5);
    std::vector<double> r_ws_site(nat, 2.5);
    size_t n_real = 0;
    for (size_t i = 0; i < nat; ++i) {
        if (sites[i].z > 0) ++n_real;
    }

    auto resolve_eff_overlap = [&](size_t idx, double r_touch_val, double nn_ref) -> double {
        if (sites[idx].overlap_override >= 0.0) {
            return sites[idx].overlap_override;
        }
        if (mt_mode == 1 /* Touching */) {
            return 0.0;
        }
        if (mt_mode == 2 /* AFOLP */) {
            if (sites[idx].z == 0) {
                return 0.10;
            }
            if (sites[idx].z == 1 && hydrogen_radius_bohr > 0.0) {
                return 0.0;
            }
            const double r_ws_target = 0.56 * nn_ref;
            return std::clamp(r_ws_target / std::max(1e-6, r_touch_val) - 1.0, 0.0, 0.15);
        }
        return radius_overlapping;
    };

    /* Pass 1: real atoms (Z > 0) using only real-atom neighbor distances so empty spheres never shrink real radii */
    for (size_t i = 0; i < nat; ++i) {
        if (sites[i].z == 0) continue;
        if (n_real <= 1 || real_nn_dist[i] > 1e8) {
            const double r0 = (sites[i].r_mt_override_bohr > 0.0)
                              ? sites[i].r_mt_override_bohr
                              : ((sites[i].z == 1 && hydrogen_radius_bohr > 0.0) ? hydrogen_radius_bohr : 2.5);
            r_mt_site[i] = r0;
            r_ws_site[i] = 1.2 * r0;
        } else {
            double r_touch = 0.5 * real_nn_dist[i];
            if (sites[i].z == 1 && hydrogen_radius_bohr > 0.0) {
                r_touch = std::min(r_touch, hydrogen_radius_bohr);
            }
            if (sites[i].r_mt_override_bohr > 0.0) {
                r_mt_site[i] = sites[i].r_mt_override_bohr;
            } else {
                const double eff_ov = resolve_eff_overlap(i, r_touch, real_nn_dist[i]);
                r_mt_site[i] = r_touch * (1.0 + eff_ov);
            }
            r_ws_site[i] = std::max(r_mt_site[i] * 1.15, 0.56 * real_nn_dist[i]);
        }
    }

    /* Pass 2: empty spheres (Z == 0) sized to touching void clearance against Pass-1 real spheres */
    for (size_t i = 0; i < nat; ++i) {
        if (sites[i].z != 0) continue;
        if (sites[i].r_mt_override_bohr > 0.0) {
            r_mt_site[i] = sites[i].r_mt_override_bohr;
        } else {
            double r_touch_es = 1e9;
            for (size_t j = 0; j < nat; ++j) {
                if (i == j) continue;
                const double d = dist[i][j];
                if (sites[j].z > 0) {
                    r_touch_es = std::min(r_touch_es, d - r_mt_site[j]);
                } else {
                    r_touch_es = std::min(r_touch_es, 0.5 * d);
                }
            }
            if (r_touch_es > 1e8) r_touch_es = 2.0;
            r_touch_es = std::clamp(r_touch_es, 0.25, 4.5);
            const double eff_ov = resolve_eff_overlap(i, r_touch_es, 2.0 * r_touch_es);
            r_mt_site[i] = r_touch_es * (1.0 + eff_ov);
        }
        r_ws_site[i] = r_mt_site[i] * 1.08;
    }

    /* 4. Symmetry-equivalent prototype deduplication by (species, sorted neighbor-shell distances & Z) */
    using ProtoKey = std::tuple<int, bool, long long, std::vector<std::pair<int, long long>>>;
    std::map<ProtoKey, int> proto_map;
    std::vector<int> proto_rep_site;
    model.atom_to_proto.resize(nat, 0);

    if (!use_prototypes) {
        proto_rep_site.reserve(nat);
        for (size_t i = 0; i < nat; ++i) {
            proto_rep_site.push_back(static_cast<int>(i));
            model.atom_to_proto[i] = static_cast<int>(i);
        }
    } else {
        const double inv_tol = 1.0 / std::max(1e-8, proto_tol_bohr);
        const double inv_rmt_tol = 10.0 * inv_tol;
        for (size_t i = 0; i < nat; ++i) {
            std::vector<std::pair<int, long long>> nbr_sig;
            nbr_sig.reserve(nat);
            for (size_t j = 0; j < nat; ++j) {
                if (i == j) continue;
                const double d = dist[i][j];
                if (d <= 25.0) {
                    nbr_sig.push_back({sites[j].z, std::llround(d * inv_tol)});
                }
            }
            std::sort(nbr_sig.begin(), nbr_sig.end());
            const ProtoKey pkey{
                site_species[i],
                sites[i].is_absorber,
                std::llround(r_mt_site[i] * inv_rmt_tol),
                std::move(nbr_sig)
            };
            auto it = proto_map.find(pkey);
            if (it == proto_map.end()) {
                const int pid = static_cast<int>(proto_rep_site.size());
                proto_map[pkey] = pid;
                proto_rep_site.push_back(static_cast<int>(i));
                model.atom_to_proto[i] = pid;
            } else {
                model.atom_to_proto[i] = it->second;
            }
        }
    }

    /* Count multiplicity of each prototype across the cluster */
    std::vector<int> proto_mult(proto_rep_site.size(), 0);
    for (int pid : model.atom_to_proto) {
        ++proto_mult[static_cast<size_t>(pid)];
    }

    /* 5. Mattheiss superposition for each unique prototype (CPU OpenMP or Consumer CUDA sm_86 GPU) */
    const size_t n_proto = proto_rep_site.size();
    model.prototypes.resize(n_proto);
    std::vector<double> p_dvol(n_proto, 0.0);
    std::vector<double> p_vint(n_proto, 0.0);
    std::vector<double> p_qint(n_proto, 0.0);

    bool use_gpu = false;
    if (backend == 1 /* Gpu */) {
        if (!taris::gpu::is_available()) {
            if (out_err) *out_err = 90;
            return {};
        }
        use_gpu = true;
    } else if (backend == 2 /* Auto */) {
        use_gpu = taris::gpu::is_available() && (n_proto * nat >= 500);
    }

    if (use_gpu) {
        for (size_t pid = 0; pid < n_proto; ++pid) {
            const size_t rep = static_cast<size_t>(proto_rep_site[pid]);
            const int sp_idx = site_species[rep];
            const auto& at_self = model.species_atoms[static_cast<size_t>(sp_idx)];
            PrototypePotential& pot = model.prototypes[pid];
            pot.proto_index = static_cast<int>(pid);
            pot.z = sites[rep].z;
            pot.is_absorber = sites[rep].is_absorber;
            pot.species_index = sp_idx;
            pot.r_mt_bohr = r_mt_site[rep];
            pot.r_ws_bohr = r_ws_site[rep];
            pot.r = at_self.r;
            pot.rho_rad = at_self.rho_rad;
            pot.v_coul_ry = at_self.v_coul_ry;
        }
        taris::gpu::GpuTelemetry tel{};
        const int grc = taris::gpu::lowdin_superpose_gpu(
            model.species_atoms, site_species, proto_rep_site, dist, precision, model.prototypes, &tel);
        if (grc != 0) {
            if (out_err) *out_err = grc;
            return {};
        }
        if (out_backend_used) *out_backend_used = 1;
        if (out_precision_used) *out_precision_used = tel.precision_used;
        if (out_gpu_ms) *out_gpu_ms = tel.mt_gpu_ms;
        if (out_peak_vram_mb) *out_peak_vram_mb = tel.peak_vram_mb;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(n_proto > 1)
#endif
        for (size_t pid = 0; pid < n_proto; ++pid) {
            const auto& pot = model.prototypes[pid];
            const double rm = pot.r_mt_bohr;
            const double rw = std::max(pot.r_ws_bohr, rm + 0.05);
            const double dvol = (4.0 * kPi / 3.0) * (rw * rw * rw - rm * rm * rm);
            const double mult = static_cast<double>(proto_mult[pid]);
            std::vector<double> r2_v(pot.r.size());
            for (size_t k = 0; k < pot.r.size(); ++k) {
                r2_v[k] = 4.0 * kPi * pot.r[k] * pot.r[k] * pot.v_coul_ry[k];
            }
            const double vint = loggrid_integrate_f(pot.r, r2_v, rm, rw);
            const double qint = loggrid_integrate_f(pot.r, pot.rho_rad, rm, rw);
            p_dvol[pid] = mult * dvol;
            p_vint[pid] = mult * vint;
            p_qint[pid] = mult * qint;
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(n_proto > 1)
#endif
    for (size_t pid = 0; pid < n_proto; ++pid) {
        const size_t rep = static_cast<size_t>(proto_rep_site[pid]);
        const int sp_idx = site_species[rep];
        const auto& at_self = model.species_atoms[static_cast<size_t>(sp_idx)];

        PrototypePotential pot{};
        pot.proto_index = static_cast<int>(pid);
        pot.z = sites[rep].z;
        pot.is_absorber = sites[rep].is_absorber;
        pot.species_index = sp_idx;
        pot.r_mt_bohr = r_mt_site[rep];
        pot.r_ws_bohr = r_ws_site[rep];
        pot.r = at_self.r;
        pot.rho_rad = at_self.rho_rad;
        pot.v_coul_ry = at_self.v_coul_ry;

        for (size_t j = 0; j < nat; ++j) {
            if (j == rep || sites[j].z == 0) continue;
            const double d = dist[rep][j];
            if (d > 25.0) continue;
            const auto& at_nbr = model.species_atoms[static_cast<size_t>(site_species[j])];
            lowdin_spherical_average(at_nbr.r, at_nbr.v_coul_ry, d, pot.r, false, pot.v_coul_ry);
            lowdin_spherical_average(at_nbr.r, at_nbr.rho_rad, d, pot.r, true, pot.rho_rad);
        }

        /* Accumulate interstitial [R_MT, R_WS] averages for V_0 and rho_int */
        const double rm = pot.r_mt_bohr;
        const double rw = std::max(pot.r_ws_bohr, rm + 0.05);
        const double dvol = (4.0 * kPi / 3.0) * (rw * rw * rw - rm * rm * rm);
        const double mult = static_cast<double>(proto_mult[pid]);

        std::vector<double> r2_v(pot.r.size());
        for (size_t k = 0; k < pot.r.size(); ++k) {
            r2_v[k] = 4.0 * kPi * pot.r[k] * pot.r[k] * pot.v_coul_ry[k];
        }
        const double vint = loggrid_integrate_f(pot.r, r2_v, rm, rw);
        const double qint = loggrid_integrate_f(pot.r, pot.rho_rad, rm, rw);

        p_dvol[pid] = mult * dvol;
        p_vint[pid] = mult * vint;
        p_qint[pid] = mult * qint;

        model.prototypes[pid] = std::move(pot);
    }
    }

    double v_ws_excess_vol = 0.0;
    double v_inter_int = 0.0;
    double q_inter_int = 0.0;
    for (size_t pid = 0; pid < n_proto; ++pid) {
        v_ws_excess_vol += p_dvol[pid];
        v_inter_int += p_vint[pid];
        q_inter_int += p_qint[pid];
    }

    const double vcon_raw = (v_ws_excess_vol > 1e-12) ? (v_inter_int / v_ws_excess_vol) : 0.0;
    const double rocon = std::max(1e-7, (v_ws_excess_vol > 1e-12) ? (q_inter_int / v_ws_excess_vol) : 1e-3);
    model.rho_int = rocon;
    model.rs_int = std::cbrt(3.0 / (4.0 * kPi * rocon));

    double vx_int_re = 0.0;
    eval_exchange_correlation(XcType::XAlphaReal, model.rs_int, 0.0, alpha_xalpha, &vx_int_re, nullptr);
    model.v_cons_ry = vcon_raw + vx_int_re;

    for (auto& p : model.prototypes) {
        p.v0_coul_plus_x_ry = model.v_cons_ry;
    }

    if (xc == XcType::XAlphaReal) {
        model.ef_tr_ry = 0.5 * model.v_cons_ry;
    } else {
        const double kf_int = std::cbrt(3.0 * kPi * kPi * rocon);
        model.ef_tr_ry = model.v_cons_ry + kf_int * (kf_int - 2.16 / kPi);
    }

    if (out_err) *out_err = 0;
    return model;
}

}  // namespace taris::mt
