#include "taris/taris.h"

#include <cmath>
#include <cstdio>
#include <vector>

namespace {

double angular_diff(double a, double b) {
    /* Compare phase shifts modulo pi since tan(delta) is pi-periodic */
    constexpr double pi = 3.14159265358979323846;
    double d = std::fmod(a - b, pi);
    if (d > 0.5 * pi) d -= pi;
    if (d < -0.5 * pi) d += pi;
    return std::abs(d);
}

int test_bessel_wronskian() {
    const double x_vals[] = {0.02, 0.25, 1.5, 8.0, 25.0};
    const int lmax = 30;
    std::vector<double> j(lmax + 1), y(lmax + 1), dj(lmax + 1), dy(lmax + 1);

    for (double x : x_vals) {
        if (taris_spherical_bessel_jy(x, lmax, j.data(), y.data(), dj.data(), dy.data()) != 0) {
            std::fprintf(stderr, "FAIL: bessel evaluation failed at x=%g\n", x);
            return 1;
        }
        const double expected = 1.0 / (x * x);
        for (int l = 0; l <= lmax; ++l) {
            const double w = j[l] * dy[l] - dj[l] * y[l];
            const double rel = std::abs(w - expected) / expected;
            if (!std::isfinite(rel) || rel > 1e-12) {
                std::fprintf(stderr, "FAIL: Wronskian at x=%g l=%d rel=%g\n", x, l, rel);
                return 1;
            }
        }
    }
    return 0;
}

int test_square_well_and_ode_parity() {
    const double radius = 2.4;      /* Bohr */
    const double v_well = -1.8;     /* Ry (attractive) */
    const int lmax = 12;

    /* Radial grid starting near r=0 up to R=2.4 (fine enough for E=1200 eV RK4 <1e-9) */
    const size_t nr = 3600;
    const double r0 = 1e-4;
    const double dr = (radius - r0) / static_cast<double>(nr - 1);
    std::vector<double> r(nr), v(nr, v_well);
    for (size_t i = 0; i < nr; ++i) {
        r[i] = r0 + static_cast<double>(i) * dr;
    }

    const double energies_ev[] = {25.0, 150.0, 500.0, 1200.0};
    std::vector<double> d_ana(lmax + 1), d_ode(lmax + 1);
    std::vector<double> t_re(lmax + 1), t_im(lmax + 1);

    for (double e_ev : energies_ev) {
        const double k = std::sqrt(e_ev * TARIS_EV_TO_RY);
        if (taris_square_well_phase_shifts(k, v_well, radius, lmax, d_ana.data()) != 0) {
            std::fprintf(stderr, "FAIL: analytical square-well failed at E=%g\n", e_ev);
            return 1;
        }
        if (taris_radial_phase_shifts_nr(k, nr, r.data(), v.data(), lmax, d_ode.data()) != 0) {
            std::fprintf(stderr, "FAIL: radial ODE failed at E=%g\n", e_ev);
            return 1;
        }
        for (int l = 0; l <= lmax; ++l) {
            const double err = angular_diff(d_ode[l], d_ana[l]);
            if (err > 1e-9) {
                std::fprintf(stderr, "FAIL: ODE vs analytical mismatch E=%g l=%d err=%g\n",
                             e_ev, l, err);
                return 1;
            }
        }

        taris_phase_to_tmatrix(static_cast<size_t>(lmax + 1), d_ode.data(), nullptr, t_re.data(), t_im.data());
        const double u_res = taris_unitarity_residual(static_cast<size_t>(lmax + 1), t_re.data(), t_im.data());
        if (u_res > 1e-14) {
            std::fprintf(stderr, "FAIL: unitarity residual E=%g res=%g\n", e_ev, u_res);
            return 1;
        }
    }
    return 0;
}

}  // namespace

int main() {
    if (test_bessel_wronskian() != 0) return 1;
    if (test_square_well_and_ode_parity() != 0) return 1;
    std::printf("taris C++ v%s oracle tests PASSED.\n", taris_version_string());
    return 0;
}
