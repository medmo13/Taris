#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <complex>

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
    return "0.1.0";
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

}  // extern "C"
