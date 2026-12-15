#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace taris::detail {

/**
 * Evaluate spherical Bessel j_l(x), y_l(x) and derivatives dj_l/dx, dy_l/dx
 * for l = 0..lmax at x > 0 using Miller downward recurrence for j_l and
 * stable upward recurrence for y_l.
 */
int spherical_bessel_jy_impl(
    double x,
    int lmax,
    double* out_j,
    double* out_y,
    double* out_dj,
    double* out_dy) {
    if (lmax < 0 || lmax > 64 || !std::isfinite(x) || x <= 0.0) {
        return 1;
    }
    if (!out_j || !out_y || !out_dj || !out_dy) {
        return 2;
    }

    /* Upward recurrence for spherical Neumann y_l(x) is unconditionally stable */
    const double inv_x = 1.0 / x;
    const double sin_x = std::sin(x);
    const double cos_x = std::cos(x);

    const double y0 = -cos_x * inv_x;
    out_y[0] = y0;
    if (lmax >= 1) {
        out_y[1] = (y0 - sin_x) * inv_x;
        for (int l = 1; l < lmax; ++l) {
            out_y[l + 1] = static_cast<double>(2 * l + 1) * inv_x * out_y[l] - out_y[l - 1];
        }
    }

    /* Miller downward recurrence for spherical Bessel j_l(x) */
    const double j0_exact = (x < 1e-4)
        ? (1.0 - (x * x) / 6.0 + (x * x * x * x) / 120.0)
        : (sin_x * inv_x);

    if (lmax == 0) {
        out_j[0] = j0_exact;
    } else if (x > static_cast<double>(lmax) + 8.0) {
        /* Safe upward region for well above turning point, normalized anyway via downward */
        const int extra = 32;
        const int m_start = lmax + extra;
        double f_next = 0.0;
        double f_curr = 1e-30;
        std::vector<double> tmp(static_cast<size_t>(lmax + 1), 0.0);
        for (int l = m_start; l >= 1; --l) {
            double f_prev = static_cast<double>(2 * l + 1) * inv_x * f_curr - f_next;
            if (std::abs(f_prev) > 1e150) {
                f_prev *= 1e-150;
                f_curr *= 1e-150;
                for (int k = l; k <= lmax; ++k) {
                    tmp[static_cast<size_t>(k)] *= 1e-150;
                }
            }
            if (l - 1 <= lmax) {
                tmp[static_cast<size_t>(l - 1)] = f_prev;
            }
            f_next = f_curr;
            f_curr = f_prev;
        }
        const double scale = j0_exact / tmp[0];
        for (int l = 0; l <= lmax; ++l) {
            out_j[l] = tmp[static_cast<size_t>(l)] * scale;
        }
    } else {
        /* Extra head-room when x <= lmax + 8 */
        const int extra = 48 + static_cast<int>(0.5 * x);
        const int m_start = lmax + extra;
        double f_next = 0.0;
        double f_curr = 1e-200;
        std::vector<double> tmp(static_cast<size_t>(lmax + 1), 0.0);
        for (int l = m_start; l >= 1; --l) {
            double f_prev = static_cast<double>(2 * l + 1) * inv_x * f_curr - f_next;
            if (std::abs(f_prev) > 1e150) {
                f_prev *= 1e-150;
                f_curr *= 1e-150;
                for (int k = l; k <= lmax; ++k) {
                    tmp[static_cast<size_t>(k)] *= 1e-150;
                }
            }
            if (l - 1 <= lmax) {
                tmp[static_cast<size_t>(l - 1)] = f_prev;
            }
            f_next = f_curr;
            f_curr = f_prev;
        }
        const double scale = j0_exact / tmp[0];
        for (int l = 0; l <= lmax; ++l) {
            out_j[l] = tmp[static_cast<size_t>(l)] * scale;
        }
    }

    /* Derivatives wrt argument x:
     *   j_0'(x) = -j_1(x),   y_0'(x) = -y_1(x)
     *   f_l'(x) = f_{l-1}(x) - (l + 1)/x * f_l(x)   for l >= 1
     */
    if (lmax == 0) {
        double j1_tmp[2], y1_tmp[2], dj_tmp[2], dy_tmp[2];
        spherical_bessel_jy_impl(x, 1, j1_tmp, y1_tmp, dj_tmp, dy_tmp);
        out_dj[0] = -j1_tmp[1];
        out_dy[0] = -y1_tmp[1];
    } else {
        out_dj[0] = -out_j[1];
        out_dy[0] = -out_y[1];
        for (int l = 1; l <= lmax; ++l) {
            const double lp1_x = static_cast<double>(l + 1) * inv_x;
            out_dj[l] = out_j[l - 1] - lp1_x * out_j[l];
            out_dy[l] = out_y[l - 1] - lp1_x * out_y[l];
        }
    }
    return 0;
}

int complex_bessel_jy_impl(
    double z_re,
    double z_im,
    int lmax,
    double* out_j_re,
    double* out_j_im,
    double* out_y_re,
    double* out_y_im,
    double* out_dj_re,
    double* out_dj_im,
    double* out_dy_re,
    double* out_dy_im) {
    const std::complex<double> z(z_re, z_im);
    const double az = std::abs(z);
    if (lmax < 0 || lmax > 64 || !std::isfinite(z_re) || !std::isfinite(z_im) || az <= 0.0) {
        return 1;
    }
    if (!out_j_re || !out_j_im || !out_y_re || !out_y_im ||
        !out_dj_re || !out_dj_im || !out_dy_re || !out_dy_im) {
        return 2;
    }

    const int n_out = lmax + 1;
    std::vector<std::complex<double>> j(static_cast<size_t>(n_out));
    std::vector<std::complex<double>> y(static_cast<size_t>(n_out));
    std::vector<std::complex<double>> dj(static_cast<size_t>(n_out));
    std::vector<std::complex<double>> dy(static_cast<size_t>(n_out));

    const std::complex<double> inv_z = 1.0 / z;
    const std::complex<double> sin_z = std::sin(z);
    const std::complex<double> cos_z = std::cos(z);

    /* Upward recurrence for y_l(z) */
    y[0] = -cos_z * inv_z;
    if (lmax >= 1) {
        y[1] = (y[0] - sin_z) * inv_z;
        for (int l = 1; l < lmax; ++l) {
            y[static_cast<size_t>(l + 1)] =
                static_cast<double>(2 * l + 1) * inv_z * y[static_cast<size_t>(l)] -
                y[static_cast<size_t>(l - 1)];
        }
    }

    /* Exact j0(z) and j1(z) avoiding sin(z) ~ 0 cancellation */
    const std::complex<double> z2 = z * z;
    const std::complex<double> j0_exact = (az < 1e-4)
        ? (1.0 - z2 / 6.0 + (z2 * z2) / 120.0)
        : (sin_z * inv_z);
    const std::complex<double> j1_exact = (az < 1e-4)
        ? (z * (1.0 / 3.0 - z2 / 30.0 + (z2 * z2) / 840.0))
        : ((j0_exact - cos_z) * inv_z);

    if (lmax == 0) {
        j[0] = j0_exact;
        dj[0] = -j1_exact;
        const std::complex<double> y1_val = (y[0] - sin_z) * inv_z;
        dy[0] = -y1_val;
    } else {
        const int extra = 64 + static_cast<int>(0.8 * az);
        const int m_start = lmax + extra;
        std::complex<double> f_next(0.0, 0.0);
        std::complex<double> f_curr(1e-200, 0.0);
        std::vector<std::complex<double>> tmp(static_cast<size_t>(n_out), std::complex<double>(0.0, 0.0));
        for (int l = m_start; l >= 1; --l) {
            std::complex<double> f_prev =
                static_cast<double>(2 * l + 1) * inv_z * f_curr - f_next;
            const double mag = std::abs(f_prev);
            if (mag > 1e150) {
                f_prev *= 1e-150;
                f_curr *= 1e-150;
                for (int k = l; k <= lmax; ++k) {
                    tmp[static_cast<size_t>(k)] *= 1e-150;
                }
            }
            if (l - 1 <= lmax) {
                tmp[static_cast<size_t>(l - 1)] = f_prev;
            }
            f_next = f_curr;
            f_curr = f_prev;
        }
        const std::complex<double> scale =
            (std::abs(j0_exact) >= std::abs(j1_exact))
                ? (j0_exact / tmp[0])
                : (j1_exact / tmp[1]);
        for (int l = 0; l <= lmax; ++l) {
            j[static_cast<size_t>(l)] = tmp[static_cast<size_t>(l)] * scale;
        }

        dj[0] = -j[1];
        dy[0] = -y[1];
        for (int l = 1; l <= lmax; ++l) {
            const std::complex<double> lp1_z = static_cast<double>(l + 1) * inv_z;
            dj[static_cast<size_t>(l)] = j[static_cast<size_t>(l - 1)] - lp1_z * j[static_cast<size_t>(l)];
            dy[static_cast<size_t>(l)] = y[static_cast<size_t>(l - 1)] - lp1_z * y[static_cast<size_t>(l)];
        }
    }

    for (int l = 0; l <= lmax; ++l) {
        const size_t idx = static_cast<size_t>(l);
        out_j_re[idx] = j[idx].real();
        out_j_im[idx] = j[idx].imag();
        out_y_re[idx] = y[idx].real();
        out_y_im[idx] = y[idx].imag();
        out_dj_re[idx] = dj[idx].real();
        out_dj_im[idx] = dj[idx].imag();
        out_dy_re[idx] = dy[idx].real();
        out_dy_im[idx] = dy[idx].imag();
    }
    return 0;
}

}  // namespace taris::detail
