#include "taris/taris.h"
#include "taris/atomic.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <new>

struct taris_atom_s {
    taris::atomic::AtomSolution sol;
};

namespace taris::detail {
int spherical_bessel_jy_impl(
    double x, int lmax, double* out_j, double* out_y, double* out_dj, double* out_dy);
int square_well_phase_shifts_impl(
    double k_au, double v_well_ry, double radius_bohr, int lmax, double* out_delta);
int radial_phase_shifts_nr_impl(
    double k_au, size_t nr, const double* r_bohr, const double* v_ry, int lmax, double* out_delta);
}  // namespace taris::detail

extern "C" {

const char* taris_version_string(void) {
#ifdef TARIS_VERSION_STRING
    return TARIS_VERSION_STRING;
#else
    return "0.0.2";
#endif
}

int taris_spherical_bessel_jy(
    double x,
    int lmax,
    double* out_j,
    double* out_y,
    double* out_dj,
    double* out_dy) {
    return taris::detail::spherical_bessel_jy_impl(x, lmax, out_j, out_y, out_dj, out_dy);
}

int taris_square_well_phase_shifts(
    double k_au,
    double v_well_ry,
    double radius_bohr,
    int lmax,
    double* out_delta) {
    return taris::detail::square_well_phase_shifts_impl(
        k_au, v_well_ry, radius_bohr, lmax, out_delta);
}

void taris_phase_to_tmatrix(
    size_t n,
    const double* delta_re,
    const double* delta_im,
    double* out_t_re,
    double* out_t_im) {
    if (!delta_re || !out_t_re || !out_t_im) {
        return;
    }
    const std::complex<double> i_unit(0.0, 1.0);
    for (size_t idx = 0; idx < n; ++idx) {
        const double dr = delta_re[idx];
        const double di = delta_im ? delta_im[idx] : 0.0;
        const std::complex<double> delta(dr, di);
        const std::complex<double> t = (std::exp(2.0 * i_unit * delta) - 1.0) / (2.0 * i_unit);
        out_t_re[idx] = t.real();
        out_t_im[idx] = t.imag();
    }
}

double taris_unitarity_residual(
    size_t n,
    const double* t_re,
    const double* t_im) {
    if (!t_re || !t_im) {
        return 0.0;
    }
    double max_res = 0.0;
    for (size_t idx = 0; idx < n; ++idx) {
        const double tr = t_re[idx];
        const double ti = t_im[idx];
        const double mag2 = tr * tr + ti * ti;
        max_res = std::max(max_res, std::abs(ti - mag2));
    }
    return max_res;
}

int taris_radial_phase_shifts_nr(
    double k_au,
    size_t nr,
    const double* r_bohr,
    const double* v_ry,
    int lmax,
    double* out_delta) {
    return taris::detail::radial_phase_shifts_nr_impl(k_au, nr, r_bohr, v_ry, lmax, out_delta);
}

int taris_atomic_z_from_symbol(const char* symbol) {
    return taris::atomic::symbol_to_z(symbol);
}

const char* taris_atomic_symbol_from_z(int z) {
    return taris::atomic::z_to_symbol(z);
}

taris_atom_t* taris_solve_atom(
    int z,
    const char* core_hole,
    int charge_relaxation,
    double ionicity,
    int relativistic,
    double alpha_xalpha,
    int* out_err) {
    int err = 0;
    auto sol = taris::atomic::solve_atomic_scf(
        z, core_hole, charge_relaxation != 0, ionicity, relativistic != 0, alpha_xalpha, &err);
    if (out_err) *out_err = err;
    if (err != 0) {
        return nullptr;
    }
    auto* handle = new (std::nothrow) taris_atom_t{std::move(sol)};
    if (!handle && out_err) *out_err = -1;
    return handle;
}

void taris_free_atom(taris_atom_t* atom) {
    delete atom;
}

int taris_atom_z(const taris_atom_t* atom) { return atom ? atom->sol.z : -1; }
int taris_atom_converged(const taris_atom_t* atom) { return (atom && atom->sol.converged) ? 1 : 0; }
int taris_atom_iterations(const taris_atom_t* atom) { return atom ? atom->sol.iterations : 0; }
double taris_atom_residual(const taris_atom_t* atom) { return atom ? atom->sol.max_dv_residual : 0.0; }
double taris_atom_total_electrons(const taris_atom_t* atom) { return atom ? atom->sol.total_charge : 0.0; }

size_t taris_atom_nr(const taris_atom_t* atom) { return atom ? atom->sol.r.size() : 0; }
const double* taris_atom_r_ptr(const taris_atom_t* atom) { return atom ? atom->sol.r.data() : nullptr; }
const double* taris_atom_rho_rad_ptr(const taris_atom_t* atom) { return atom ? atom->sol.rho_rad.data() : nullptr; }
const double* taris_atom_v_coul_ry_ptr(const taris_atom_t* atom) { return atom ? atom->sol.v_coul_ry.data() : nullptr; }
const double* taris_atom_v_total_ry_ptr(const taris_atom_t* atom) { return atom ? atom->sol.v_total_ry.data() : nullptr; }

size_t taris_atom_n_orbitals(const taris_atom_t* atom) { return atom ? atom->sol.orbitals.size() : 0; }

int taris_atom_orbital_meta(
    const taris_atom_t* atom,
    size_t idx,
    int* out_n,
    int* out_l,
    int* out_kappa,
    double* out_occ,
    double* out_eigenvalue_ry) {
    if (!atom || idx >= atom->sol.orbitals.size()) return 1;
    const auto& orb = atom->sol.orbitals[idx];
    if (out_n) *out_n = orb.n;
    if (out_l) *out_l = orb.l;
    if (out_kappa) *out_kappa = orb.kappa;
    if (out_occ) *out_occ = orb.occupation;
    if (out_eigenvalue_ry) *out_eigenvalue_ry = orb.eigenvalue_ry;
    return 0;
}

const double* taris_atom_orbital_p_ptr(const taris_atom_t* atom, size_t idx) {
    if (!atom || idx >= atom->sol.orbitals.size()) return nullptr;
    return atom->sol.orbitals[idx].p.data();
}

const double* taris_atom_orbital_q_ptr(const taris_atom_t* atom, size_t idx) {
    if (!atom || idx >= atom->sol.orbitals.size()) return nullptr;
    return atom->sol.orbitals[idx].q.data();
}

}  // extern "C"
