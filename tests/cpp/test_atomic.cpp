#include "taris/taris.h"

#include <cmath>
#include <cstdio>

namespace {

double loggrid_integral(size_t n, const double* r, const double* y) {
    /* O(h^4) Gregory quadrature on log grid r_i = r0 * exp(i*h): int y(r) dr = h * int r*y dx */
    const double h = std::log(r[n - 1] / r[0]) / static_cast<double>(n - 1);
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double w = 1.0;
        if (i == 0 || i == n - 1) w = 3.0 / 8.0;
        else if (i == 1 || i == n - 2) w = 7.0 / 6.0;
        else if (i == 2 || i == n - 3) w = 23.0 / 24.0;
        s += w * h * r[i] * y[i];
    }
    return s;
}

int test_hydrogen_exact_limit() {
    int err = 0;
    taris_atom_t* h_nr = taris_solve_atom(1, nullptr, 0, 0.0, 0, 0.0, &err);
    if (err != 0 || !h_nr) {
        std::fprintf(stderr, "FAIL: H NR failed err=%d\n", err);
        return 1;
    }
    double e_nr = 0.0;
    taris_atom_orbital_meta(h_nr, 0, nullptr, nullptr, nullptr, nullptr, &e_nr);
    if (std::abs(e_nr - (-1.0)) > 1e-6) {
        std::fprintf(stderr, "FAIL: H NR 1s eigenvalue = %.10f Ry (expected -1.0)\n", e_nr);
        taris_free_atom(h_nr);
        return 1;
    }
    taris_free_atom(h_nr);

    taris_atom_t* h_rel = taris_solve_atom(1, nullptr, 0, 0.0, 1, 0.0, &err);
    if (err != 0 || !h_rel) {
        std::fprintf(stderr, "FAIL: H rel failed err=%d\n", err);
        return 1;
    }
    double e_rel = 0.0;
    taris_atom_orbital_meta(h_rel, 0, nullptr, nullptr, nullptr, nullptr, &e_rel);
    /* Exact Dirac 1s energy (Ry): 2*c^2 * (sqrt(1 - alpha^2) - 1) ~ -1.000013313 Ry */
    const double a2 = TARIS_FINE_STRUCTURE * TARIS_FINE_STRUCTURE;
    const double exact_rel_ry = 2.0 * (TARIS_SPEED_OF_LIGHT_AU * TARIS_SPEED_OF_LIGHT_AU) * (std::sqrt(1.0 - a2) - 1.0);
    if (std::abs(e_rel - exact_rel_ry) > 1e-6) {
        std::fprintf(stderr, "FAIL: H Dirac 1s = %.10f vs exact %.10f\n", e_rel, exact_rel_ry);
        taris_free_atom(h_rel);
        return 1;
    }
    taris_free_atom(h_rel);
    return 0;
}

int test_periodic_ladder_and_so() {
    const int zs[] = {1, 6, 8, 12, 14, 29, 47, 74, 79, 92};
    for (int z : zs) {
        int err = 0;
        taris_atom_t* at = taris_solve_atom(z, nullptr, 0, 0.0, 1, 2.0 / 3.0, &err);
        if (err != 0 || !at || !taris_atom_converged(at)) {
            std::fprintf(stderr, "FAIL: SCF did not converge for Z=%d (%s) iters=%d res=%g\n",
                         z, taris_atomic_symbol_from_z(z), taris_atom_iterations(at), taris_atom_residual(at));
            taris_free_atom(at);
            return 1;
        }
        const size_t nr = taris_atom_nr(at);
        const double* r = taris_atom_r_ptr(at);
        const double* rho = taris_atom_rho_rad_ptr(at);
        const double q_int = loggrid_integral(nr, r, rho);
        if (std::abs(q_int - static_cast<double>(z)) > 1e-6) {
            std::fprintf(stderr, "FAIL: Z=%d integrated charge=%.8f (expected %d)\n", z, q_int, z);
            taris_free_atom(at);
            return 1;
        }
        const size_t norb = taris_atom_n_orbitals(at);
        double e_2p12 = 0.0, e_2p32 = 0.0;
        double e_4f52 = 0.0, e_4f72 = 0.0;
        for (size_t io = 0; io < norb; ++io) {
            int n = 0, l = 0, kap = 0;
            double occ = 0.0, eig = 0.0;
            taris_atom_orbital_meta(at, io, &n, &l, &kap, &occ, &eig);
            if (z == 29 && n == 2 && l == 1) {
                if (kap == 1) e_2p12 = eig;
                if (kap == -2) e_2p32 = eig;
            }
            if ((z == 74 || z == 79) && n == 4 && l == 3) {
                if (kap == 3) e_4f52 = eig;
                if (kap == -4) e_4f72 = eig;
            }
        }
        if (z == 29) {
            const double split_ev = (e_2p32 - e_2p12) * TARIS_RY_TO_EV;
            std::printf("Cu 2p SO splitting = %.3f eV (iters=%d)\n", split_ev, taris_atom_iterations(at));
            if (split_ev < 17.0 || split_ev > 24.0) {
                std::fprintf(stderr, "FAIL: Cu 2p splitting unexpected: %.3f eV\n", split_ev);
                taris_free_atom(at);
                return 1;
            }
        }
        if (z == 79) {
            const double split_ev = (e_4f72 - e_4f52) * TARIS_RY_TO_EV;
            std::printf("Au 4f SO splitting = %.3f eV (iters=%d)\n", split_ev, taris_atom_iterations(at));
            if (split_ev < 2.8 || split_ev > 4.6) {
                std::fprintf(stderr, "FAIL: Au 4f splitting unexpected: %.3f eV\n", split_ev);
                taris_free_atom(at);
                return 1;
            }
        }
        taris_free_atom(at);
    }
    return 0;
}

}  // namespace

int main() {
    if (test_hydrogen_exact_limit() != 0) return 1;
    if (test_periodic_ladder_and_so() != 0) return 1;
    std::printf("taris C++ atomic SCF tests PASSED.\n");
    return 0;
}
