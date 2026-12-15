#ifndef TARIS_TARIS_H
#define TARIS_TARIS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Fundamental CODATA 2018 / atomic-unit constants used throughout Taris */
#define TARIS_RY_TO_EV          13.605693122994
#define TARIS_EV_TO_RY          (1.0 / TARIS_RY_TO_EV)
#define TARIS_HARTREE_TO_EV     (2.0 * TARIS_RY_TO_EV)
#define TARIS_BOHR_TO_ANGSTROM  0.529177210903
#define TARIS_ANGSTROM_TO_BOHR  (1.0 / TARIS_BOHR_TO_ANGSTROM)
#define TARIS_FINE_STRUCTURE    7.2973525693e-3
#define TARIS_SPEED_OF_LIGHT_AU (1.0 / TARIS_FINE_STRUCTURE)

/**
 * Return the semantic version string of libtaris (e.g. "0.1.0").
 */
const char* taris_version_string(void);

/**
 * Compute regular spherical Bessel j_l(x), Neumann y_l(x), and derivatives
 * d j_l(x)/dx, d y_l(x)/dx for l = 0..lmax (lmax <= 64, x > 0).
 * Output buffers must each have length >= (lmax + 1).
 * Returns 0 on success, non-zero on invalid inputs.
 */
int taris_spherical_bessel_jy(
    double x,
    int lmax,
    double* out_j,
    double* out_y,
    double* out_dj,
    double* out_dy);

/**
 * Analytical phase shift delta_l(k) (radians, principal modulo pi branch)
 * for a spherical square well potential V(r) = v_well_ry (Ry) for r < radius_bohr,
 * V(r) = 0 for r >= radius_bohr, at momentum k_au = sqrt(E_ry) (Bohr^-1).
 * Note: v_well_ry < 0 denotes an attractive potential well.
 * out_delta must have length >= (lmax + 1).
 */
int taris_square_well_phase_shifts(
    double k_au,
    double v_well_ry,
    double radius_bohr,
    int lmax,
    double* out_delta);

/**
 * Convert complex (or real) phase shifts delta_l (radians) to the
 * dimensionless multiple-scattering t-matrix:
 *   t_l = (exp(2i * delta_l) - 1) / (2i) = exp(i * delta_l) * sin(delta_l).
 * Arrays store interleaved or split real/imag components of length n.
 */
void taris_phase_to_tmatrix(
    size_t n,
    const double* delta_re,
    const double* delta_im,
    double* out_t_re,
    double* out_t_im);

/**
 * Compute the maximum optical-theorem unitarity residual
 *   max_l | Im(t_l) - |t_l|^2 |
 * for dimensionless t_l = exp(i*delta_l)*sin(delta_l) under real potential.
 */
double taris_unitarity_residual(
    size_t n,
    const double* t_re,
    const double* t_im);

/**
 * Numerically integrate the general FP64 non-relativistic radial Schrodinger
 * equation on a uniform radial grid r[0..nr-1] with potential v_ry[0..nr-1]:
 *   u_l''(r) + (k^2 - V(r) - l(l+1)/r^2) u_l(r) = 0
 * and match at r[nr-1] = r_match against free-space spherical Bessel/Neumann waves
 * to extract phase shifts delta_l (wrapped to (-pi/2, pi/2] via atan2 of matching)
 * or continuous smooth delta_l. Uses 4th-order Runge-Kutta in FP64.
 * Expects r[0] > 0 uniformly spaced with dr = r[1] - r[0].
 */
int taris_radial_phase_shifts_nr(
    double k_au,
    size_t nr,
    const double* r_bohr,
    const double* v_ry,
    int lmax,
    double* out_delta);

#ifdef __cplusplus
}
#endif

#endif /* TARIS_TARIS_H */
