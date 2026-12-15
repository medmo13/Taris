#include "taris/taris.h"

#include <cmath>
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

}  // namespace taris::detail
