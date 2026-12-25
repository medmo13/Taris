#include "taris/radial_integrals.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace taris::rad {

namespace {

using cd = std::complex<double>;

int subshell_char_to_l(char ch) {
    switch (std::tolower(static_cast<unsigned char>(ch))) {
        case 's': return 0;
        case 'p': return 1;
        case 'd': return 2;
        case 'f': return 3;
        case 'g': return 4;
        default: return -1;
    }
}

const atomic::OrbitalSolution* find_orbital(
    const atomic::AtomSolution& atom,
    int n0,
    int l0,
    int kappa_want) {
    const atomic::OrbitalSolution* fallback = nullptr;
    for (const auto& orb : atom.orbitals) {
        if (orb.n == n0 && orb.l == l0) {
            if (kappa_want == 0 || orb.kappa == kappa_want) {
                return &orb;
            }
            if (!fallback) fallback = &orb;
        }
    }
    return fallback;
}

/* Single-pass 4th-order Gregory quadrature on uniform x = ln(r/r0) grid over [0, R_MT]
 * including analytic near-origin [0, r0] contribution and exact fractional [r[i_mt], R_MT] step.
 */
cd compute_multipole_overlap(
    const atomic::OrbitalSolution* orb,
    const std::vector<cd>& p_cont,
    const std::vector<cd>& q_cont,
    const std::vector<double>& r,
    size_t i_mt,
    double r_mt_bohr,
    double h,
    int lambda_pow,
    bool include_small_q,
    bool has_mt_endpoint,
    cd p_mt_cont,
    cd q_mt_cont) {
    if (!orb || p_cont.size() < i_mt + 1) return cd(0.0, 0.0);
    const size_t n = i_mt + 1;
    if (n < 2) return cd(0.0, 0.0);
    const bool use_q = include_small_q && !orb->q.empty();
    const size_t q_sz = q_cont.size();
    const double* p_orb = orb->p.data();
    const double* q_orb = use_q ? orb->q.data() : nullptr;
    const cd* p_c = p_cont.data();
    const cd* q_c = q_cont.data();
    const double* rp = r.data();

    auto eval_term = [&](size_t k) -> cd {
        const double rk = rp[k];
        const double rpow = (lambda_pow == 1) ? (rk * rk) : (rk * rk * rk); /* dr = r dx => r^lambda * r */
        cd integrand = p_orb[k] * p_c[k];
        if (q_orb && k < q_sz) {
            integrand += q_orb[k] * q_c[k];
        }
        return integrand * rpow;
    };

    /* Analytic power-law origin contribution over [0, r_0]: integrand(x) ~ exp((2+lambda)*x) */
    const cd core_term = eval_term(0) / static_cast<double>(lambda_pow + 2);

    cd grid_sum(0.0, 0.0);
    if (n < 8) {
        cd s = 0.5 * (eval_term(0) + eval_term(n - 1));
        for (size_t k = 1; k + 1 < n; ++k) s += eval_term(k);
        grid_sum = s * h;
    } else {
        cd sum = (9.0 / 24.0) * (eval_term(0) + eval_term(n - 1))
               + (28.0 / 24.0) * (eval_term(1) + eval_term(n - 2))
               + (23.0 / 24.0) * (eval_term(2) + eval_term(n - 3));
        for (size_t k = 3; k + 3 < n; ++k) {
            sum += eval_term(k);
        }
        grid_sum = sum * h;
    }

    /* Fractional upper-endpoint sub-interval [r[i_mt], R_MT] */
    cd rem_term(0.0, 0.0);
    const double dx_rem = (r_mt_bohr > rp[i_mt]) ? std::log(r_mt_bohr / rp[i_mt]) : 0.0;
    if (dx_rem > 1e-12 && i_mt + 1 < r.size()) {
        const double u = std::clamp(dx_rem / h, 0.0, 1.0);
        auto interp_orb = [&](const double* arr) -> double {
            if (i_mt >= 1 && i_mt + 2 < r.size()) {
                const double t = u;
                const double w0 = -t * (t - 1.0) * (t - 2.0) / 6.0;
                const double w1 = (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0;
                const double w2 = -(t + 1.0) * t * (t - 2.0) / 2.0;
                const double w3 = (t + 1.0) * t * (t - 1.0) / 6.0;
                return w0 * arr[i_mt - 1] + w1 * arr[i_mt] + w2 * arr[i_mt + 1] + w3 * arr[i_mt + 2];
            }
            return (1.0 - u) * arr[i_mt] + u * arr[i_mt + 1];
        };
        const double p_orb_mt = interp_orb(p_orb);
        const double q_orb_mt = q_orb ? interp_orb(q_orb) : 0.0;
        const cd p_c_mt = has_mt_endpoint ? p_mt_cont : p_c[i_mt];
        const cd q_c_mt = (has_mt_endpoint && q_orb) ? q_mt_cont : ((q_orb && i_mt < q_sz) ? q_c[i_mt] : cd(0.0, 0.0));
        const double rpow_mt = (lambda_pow == 1)
            ? (r_mt_bohr * r_mt_bohr)
            : (r_mt_bohr * r_mt_bohr * r_mt_bohr);
        const cd f_left = eval_term(i_mt);
        const cd f_right = (p_orb_mt * p_c_mt + q_orb_mt * q_c_mt) * rpow_mt;
        rem_term = 0.5 * dx_rem * (f_left + f_right);
    }

    return core_term + grid_sum + rem_term;
}

/* Statistical spin-averaged overlap when NR/SR is selected on a Dirac atom */
cd compute_spin_avg_multipole(
    const atomic::AtomSolution& atom,
    int n0,
    int l0,
    const std::vector<cd>& p_cont,
    const std::vector<cd>& q_cont,
    const std::vector<double>& r,
    size_t i_mt,
    double r_mt_bohr,
    double h,
    int lambda_pow,
    bool include_small_q,
    bool has_mt_endpoint,
    cd p_mt_cont,
    cd q_mt_cont) {
    const auto* orb_p = find_orbital(atom, n0, l0, -(l0 + 1));
    if (!orb_p) return cd(0.0, 0.0);
    if (l0 == 0) {
        return compute_multipole_overlap(
            orb_p, p_cont, q_cont, r, i_mt, r_mt_bohr, h, lambda_pow, include_small_q,
            has_mt_endpoint, p_mt_cont, q_mt_cont);
    }
    const auto* orb_m = find_orbital(atom, n0, l0, l0);
    if (!orb_m) {
        return compute_multipole_overlap(
            orb_p, p_cont, q_cont, r, i_mt, r_mt_bohr, h, lambda_pow, include_small_q,
            has_mt_endpoint, p_mt_cont, q_mt_cont);
    }
    /* Align signs of P_core(r) between j+ and j- near the peak before degeneracy weighting */
    const double wp = static_cast<double>(2 * l0 + 2);
    const double wm = static_cast<double>(2 * l0);
    cd val_p = compute_multipole_overlap(
        orb_p, p_cont, q_cont, r, i_mt, r_mt_bohr, h, lambda_pow, include_small_q,
        has_mt_endpoint, p_mt_cont, q_mt_cont);
    cd val_m = compute_multipole_overlap(
        orb_m, p_cont, q_cont, r, i_mt, r_mt_bohr, h, lambda_pow, include_small_q,
        has_mt_endpoint, p_mt_cont, q_mt_cont);

    double dot_pm = 0.0;
    for (size_t k = 0; k <= i_mt; ++k) dot_pm += orb_p->p[k] * orb_m->p[k];
    if (dot_pm < 0.0) val_m = -val_m;
    return (wp * val_p + wm * val_m) / (wp + wm);
}

}  // namespace

int parse_core_hole_spec(const char* label, CoreHoleSpec* out_spec) {
    if (!label || !label[0] || !out_spec) return 1;
    std::string s(label);
    /* Trim whitespace */
    s.erase(std::remove_if(s.begin(), s.end(), [](unsigned char c) { return std::isspace(c); }), s.end());
    if (s.size() < 2 || !std::isdigit(static_cast<unsigned char>(s[0]))) return 2;

    size_t idx = 0;
    int n = 0;
    while (idx < s.size() && std::isdigit(static_cast<unsigned char>(s[idx]))) {
        n = n * 10 + (s[idx] - '0');
        ++idx;
    }
    if (idx >= s.size()) return 3;
    const int l = subshell_char_to_l(s[idx]);
    if (l < 0 || n <= l) return 4;
    ++idx;

    int kappa_pref = 0;
    if (idx < s.size()) {
        std::string rest = s.substr(idx);
        if (rest == "1/2" && l == 0) kappa_pref = -1;
        else if (rest == "1/2" && l == 1) kappa_pref = 1;
        else if (rest == "3/2" && l == 1) kappa_pref = -2;
        else if (rest == "3/2" && l == 2) kappa_pref = 2;
        else if (rest == "5/2" && l == 2) kappa_pref = -3;
        else if (rest == "5/2" && l == 3) kappa_pref = 3;
        else if (rest == "7/2" && l == 3) kappa_pref = -4;
        else return 5;
    }
    out_spec->n = n;
    out_spec->l = l;
    out_spec->kappa_pref = kappa_pref;
    return 0;
}

RadialIntegralsSolution compute_radial_integrals(
    const mt::MuffinTinModel& mt,
    const cont::TMatrixSolution& tm,
    int absorber_proto_idx,
    const char* core_hole_label,
    SpectroscopyType spec,
    int* out_err) {
    RadialIntegralsSolution sol{};
    sol.spectroscopy = spec;
    sol.rel_mode = tm.options.mode;
    sol.proto_idx = absorber_proto_idx;
    sol.n_energies = tm.n_energies;

    if (absorber_proto_idx < 0 ||
        static_cast<size_t>(absorber_proto_idx) >= mt.prototypes.size() ||
        tm.n_prototypes != static_cast<int>(mt.prototypes.size()) ||
        tm.n_energies <= 0) {
        if (out_err) *out_err = 1;
        return sol;
    }

    if (spec == SpectroscopyType::LEED) {
        sol.level_label = "leed";
        sol.entries.resize(static_cast<size_t>(tm.n_energies));
        for (int ie = 0; ie < tm.n_energies; ++ie) {
            sol.entries[static_cast<size_t>(ie)].energy_idx = ie;
            sol.entries[static_cast<size_t>(ie)].e_kin_ry = tm.energies_ry[static_cast<size_t>(ie)];
            sol.entries[static_cast<size_t>(ie)].k_eff = tm.k_eff_per_energy[static_cast<size_t>(ie)];
        }
        if (out_err) *out_err = 0;
        return sol;
    }

    CoreHoleSpec hole{};
    const char* eff_label = (core_hole_label && core_hole_label[0]) ? core_hole_label : "1s";
    if (parse_core_hole_spec(eff_label, &hole) != 0) {
        if (out_err) *out_err = 2;
        return sol;
    }
    sol.core_hole = hole;
    sol.level_label = eff_label;

    const auto& proto = mt.prototypes[static_cast<size_t>(absorber_proto_idx)];
    /* Final-State Rule (von Barth & Grossmann 1982; PHAGEN COREWF ITYHOLE=0):
     * evaluate the initial bound core state in the unperturbed initial-state atomic potential,
     * while the outgoing continuum photoelectron scatters in the core-hole-relaxed MT potential.
     */
    const int init_sp_idx = (proto.initial_species_index >= 0 &&
                             static_cast<size_t>(proto.initial_species_index) < mt.species_atoms.size())
                            ? proto.initial_species_index
                            : proto.species_index;
    const auto& atom = mt.species_atoms[static_cast<size_t>(init_sp_idx)];
    const size_t nr = proto.r.size();
    size_t i_mt = 0;
    while (i_mt + 1 < nr && proto.r[i_mt + 1] <= proto.r_mt_bohr) ++i_mt;
    const double h = std::log(proto.r.back() / proto.r.front()) / static_cast<double>(nr - 1);

    const bool include_q = (tm.options.mode != cont::RelativisticMode::NR);
    const int l0 = hole.l;
    const int n0 = hole.n;

    if (!find_orbital(atom, n0, l0, hole.kappa_pref)) {
        if (out_err) *out_err = 3;
        return sol;
    }

    const atomic::OrbitalSolution* orb_plus = find_orbital(atom, n0, l0, -(l0 + 1));
    const atomic::OrbitalSolution* orb_minus = (l0 >= 1) ? find_orbital(atom, n0, l0, l0) : nullptr;

    sol.entries.resize(static_cast<size_t>(tm.n_energies));
    bool missing_stored_wf = false;

    for (int ie = 0; ie < tm.n_energies; ++ie) {
        const auto& sc = tm.table[static_cast<size_t>(ie) * static_cast<size_t>(tm.n_prototypes) +
                                  static_cast<size_t>(absorber_proto_idx)];
        EnergyRadialMatrix em{};
        em.energy_idx = ie;
        em.e_kin_ry = sc.e_kin_ry;
        em.k_eff = sc.k_eff;

        auto eval_channel = [&](int l_target, bool use_so_minus_core, bool use_so_minus_cont, int lambda_pow, cd* out_t) -> cd {
            if (l_target < 0 || l_target > sc.lmax_used) {
                if (out_t) *out_t = cd(0.0, 0.0);
                return cd(0.0, 0.0);
            }
            /* At l0 == 0 (1s), no j_c = l0 - 1/2 initial core subshell exists unless forced */
            if (use_so_minus_core && l0 == 0 && hole.kappa_pref == 0) {
                if (out_t) *out_t = cd(0.0, 0.0);
                return cd(0.0, 0.0);
            }
            const auto& ch = sc.channels[static_cast<size_t>(l_target)];
            /* At l_target == 0 (s_{1/2}), the unique relativistic continuum wave is kappa' = -1 (p_plus);
             * there is no kappa' = +0 state, so np_{1/2} -> eps s_{1/2} pairs orb_minus with ch.p_plus!
             */
            const bool cont_minus = use_so_minus_cont && (l_target > 0) && (tm.options.mode == cont::RelativisticMode::SO);
            if (use_so_minus_cont && l_target == 0 && !use_so_minus_core) {
                /* Delta j = 0 slot for l_target == 0 has no second s-wave continuum channel */
                if (out_t) *out_t = cd(0.0, 0.0);
                return cd(0.0, 0.0);
            }
            const auto& p_c = cont_minus ? ch.p_minus : ch.p_plus;
            const auto& q_c = cont_minus ? ch.q_minus : ch.q_plus;
            const cd p_mt_c = cont_minus ? ch.p_mt_minus : ch.p_mt_plus;
            const cd q_mt_c = cont_minus ? ch.q_mt_minus : ch.q_mt_plus;
            if (out_t) *out_t = cont_minus ? ch.t_minus : ch.t;

            if (p_c.size() < i_mt + 1) {
                missing_stored_wf = true;
                return cd(0.0, 0.0);
            }

            if (tm.options.mode == cont::RelativisticMode::SO) {
                const atomic::OrbitalSolution* orb_use =
                    use_so_minus_core ? (orb_minus ? orb_minus : orb_plus) : orb_plus;
                if (hole.kappa_pref != 0) {
                    const atomic::OrbitalSolution* forced = find_orbital(atom, n0, l0, hole.kappa_pref);
                    if (forced) orb_use = forced;
                }
                return compute_multipole_overlap(
                    orb_use, p_c, q_c, proto.r, i_mt, proto.r_mt_bohr, h, lambda_pow, true,
                    ch.has_mt_endpoint, p_mt_c, q_mt_c);
            }
            if (hole.kappa_pref != 0) {
                const auto* forced = find_orbital(atom, n0, l0, hole.kappa_pref);
                return compute_multipole_overlap(
                    forced, p_c, q_c, proto.r, i_mt, proto.r_mt_bohr, h, lambda_pow, include_q,
                    ch.has_mt_endpoint, p_mt_c, q_mt_c);
            }
            return compute_spin_avg_multipole(
                atom, n0, l0, p_c, q_c, proto.r, i_mt, proto.r_mt_bohr, h, lambda_pow, include_q,
                ch.has_mt_endpoint, p_mt_c, q_mt_c);
        };

        /* E1: l0 -> l0 - 1, l0 + 1 (primary Delta j = +/-1 branch, plus s_{1/2} at l'=0) */
        em.e1_minus = eval_channel(l0 - 1, false, false, 1, &em.t_e1_minus);
        em.e1_plus  = eval_channel(l0 + 1, false, false, 1, &em.t_e1_plus);
        /* E2: l0 -> l0 - 2, l0, l0 + 2 */
        em.e2_m2 = eval_channel(l0 - 2, false, false, 2, &em.t_e2_m2);
        em.e2_0  = eval_channel(l0,     false, false, 2, &em.t_e2_0);
        em.e2_p2 = eval_channel(l0 + 2, false, false, 2, &em.t_e2_p2);

        if (tm.options.mode == cont::RelativisticMode::SO) {
            /* Companion SO branch from j_c = l0 - 1/2 (kappa_c = +l0):
             *   l' = 0 (2p_{1/2} -> eps s_{1/2}): pairs orb_minus with ch[0].p_plus (kappa' = -1)!
             *   l' >= 1: pairs orb_minus with ch[l'].p_minus (kappa' = +l', j' = l' - 1/2).
             */
            em.e1_minus_so = eval_channel(l0 - 1, true, true, 1, &em.t_e1_minus_so);
            em.e1_plus_so  = eval_channel(l0 + 1, true, true, 1, &em.t_e1_plus_so);
            /* Relativistic Delta j = 0 dipole transitions:
             *   e1_minus_dj0: j_c = l0 - 1/2 -> j' = (l0 - 1) + 1/2 (allowed for l0 >= 2; at l0=1, l'=0 is already in e1_minus_so)
             *   e1_plus_dj0 : j_c = l0 + 1/2 -> j' = (l0 + 1) - 1/2 (allowed for all l0 >= 0, e.g. 1s_{1/2}->p_{1/2}, 2p_{3/2}->d_{3/2})
             */
            if (l0 >= 2) {
                em.e1_minus_dj0 = eval_channel(l0 - 1, true, false, 1, &em.t_e1_minus_dj0);
            }
            em.e1_plus_dj0 = eval_channel(l0 + 1, false, true, 1, &em.t_e1_plus_dj0);

            em.e2_m2_so = eval_channel(l0 - 2, true, true, 2, &em.t_e2_m2_so);
            em.e2_0_so  = eval_channel(l0,     true, true, 2, &em.t_e2_0_so);
            em.e2_p2_so = eval_channel(l0 + 2, true, true, 2, &em.t_e2_p2_so);
        } else {
            em.e1_minus_so = em.e1_minus;
            em.e1_plus_so  = em.e1_plus;
            em.e1_minus_dj0 = em.e1_minus;
            em.e1_plus_dj0  = em.e1_plus;
            em.e2_m2_so    = em.e2_m2;
            em.e2_0_so     = em.e2_0;
            em.e2_p2_so    = em.e2_p2;
            em.t_e1_minus_so = em.t_e1_minus;
            em.t_e1_plus_so  = em.t_e1_plus;
            em.t_e1_minus_dj0 = em.t_e1_minus;
            em.t_e1_plus_dj0  = em.t_e1_plus;
            em.t_e2_m2_so    = em.t_e2_m2;
            em.t_e2_0_so     = em.t_e2_0;
            em.t_e2_p2_so    = em.t_e2_p2;
        }

        if (missing_stored_wf) {
            if (out_err) *out_err = 6;
            return RadialIntegralsSolution{};
        }

        sol.entries[static_cast<size_t>(ie)] = em;
    }

    if (out_err) *out_err = 0;
    return sol;
}

}  // namespace taris::rad
