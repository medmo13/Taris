#include "taris/muffintin.hpp"

#include <algorithm>
#include <cmath>

namespace taris::mt {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kOneThird = 1.0 / 3.0;
constexpr double kEtaSmall = 1.0e-5;

struct HlKernelParams {
    double wp2;
    double xk;
    double e_half;
    double eta2;
};

double f1_kernel(double x, const HlKernelParams& p) {
    const double yi = 1.0 / x;
    const double yi2 = yi * yi;
    const double wq = std::sqrt(p.wp2 + kOneThird * yi2 + 0.25 * yi2 * yi2);
    const double t1 = 0.5 * (p.xk + yi) * (p.xk + yi) - p.e_half + wq;
    const double t2 = 0.5 * (p.xk - yi) * (p.xk - yi) - p.e_half + wq;
    const double ratio = (t1 * t1 + p.eta2) / (t2 * t2 + p.eta2);
    return 0.5 * std::log(ratio) * yi / wq;
}

double f2_kernel(double x, const HlKernelParams& p) {
    const double x2 = x * x;
    const double wq = std::sqrt(p.wp2 + kOneThird * x2 + 0.25 * x2 * x2);
    const double t1 = 0.5 - p.e_half - wq;
    const double t2 = 0.5 * (p.xk - x) * (p.xk - x) - p.e_half - wq;
    const double t3 = t2 + 2.0 * wq;
    const double t4 = 0.5 - p.e_half + wq;
    const double ratio =
        ((t1 * t1 + p.eta2) * (t3 * t3 + p.eta2)) /
        ((t2 * t2 + p.eta2) * (t4 * t4 + p.eta2));
    return 0.5 * std::log(ratio) / (wq * x);
}

double f3_kernel(double x, const HlKernelParams& p) {
    const double x2 = x * x;
    const double wq = std::sqrt(p.wp2 + kOneThird * x2 + 0.25 * x2 * x2);
    const double t1 = 0.5 * (p.xk + x) * (p.xk + x) - p.e_half + wq;
    const double t2 = 0.5 * (p.xk - x) * (p.xk - x) - p.e_half + wq;
    const double ratio = (t1 * t1 + p.eta2) / (t2 * t2 + p.eta2);
    return 0.5 * std::log(ratio) / (wq * x);
}

template <typename Fn>
double adaptive_gauss8_16(Fn&& fn, double a, double b, const HlKernelParams& p, double tol = 1e-8) {
    /* Symmetric 8-point and 16-point Gauss-Legendre positive abscissae/weights on [-1, 1] */
    static constexpr double kW8[4] = {
        0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198
    };
    static constexpr double kX8[4] = {
        0.96028985649753623, 0.79666647741362674, 0.52553240991632899, 0.18343464249564980
    };
    static constexpr double kW16[8] = {
        0.02715245941175409, 0.06225352393864789, 0.09515851168249278, 0.12462897125553387,
        0.14959598881657673, 0.16915651939500254, 0.18260341504492359, 0.18945061045506850
    };
    static constexpr double kX16[8] = {
        0.98940093499164993, 0.94457502307323258, 0.86563120238783174, 0.75540440835500303,
        0.61787624440264375, 0.45801677765722739, 0.28160355077925891, 0.09501250983763744
    };

    if (std::abs(b - a) < 1e-15) return 0.0;
    const double min_sub = 1e-11 * std::abs(b - a);
    double acc = 0.0;

    auto eval_rec = [&](auto& self, double lo, double hi, int depth) -> double {
        const double mid = 0.5 * (lo + hi);
        const double half = 0.5 * (hi - lo);
        double s8 = 0.0;
        for (int i = 0; i < 4; ++i) {
            const double dx = half * kX8[i];
            s8 += kW8[i] * (fn(mid + dx, p) + fn(mid - dx, p));
        }
        s8 *= half;

        double s16 = 0.0;
        for (int i = 0; i < 8; ++i) {
            const double dx = half * kX16[i];
            s16 += kW16[i] * (fn(mid + dx, p) + fn(mid - dx, p));
        }
        s16 *= half;

        if (std::abs(s16 - s8) <= tol * (1.0 + std::abs(s16)) ||
            depth >= 24 || std::abs(half) <= min_sub) {
            return s16;
        }
        return self(self, lo, mid, depth + 1) + self(self, mid, hi, depth + 1);
    };

    acc = eval_rec(eval_rec, a, b, 0);
    return acc;
}

double eval_dirac_hara_real(double rs, double e_above_ef_ry) {
    const double alpha_hl = std::cbrt(4.0 / (9.0 * kPi));
    const double kf = 1.0 / (alpha_hl * rs);
    const double ef = kf * kf;
    const double eta = (e_above_ef_ry <= 0.0) ? 1.0 : std::sqrt(1.0 + e_above_ef_ry / ef);

    double bracket;
    if (std::abs(eta - 1.0) < 1e-7) {
        const double d = eta - 1.0;
        bracket = 0.5 - 0.5 * d * (std::log(0.5 * std::max(std::abs(d), 1e-15)) - 0.5);
    } else if (eta < 1e-5) {
        bracket = 1.0 - (eta * eta) / 3.0;
    } else {
        bracket = 0.5 + ((1.0 - eta * eta) / (4.0 * eta)) * std::log(std::abs((1.0 + eta) / (1.0 - eta)));
    }
    return -(4.0 * kf / kPi) * bracket;
}

void eval_hl_real_and_imag(
    double rs,
    double e_above_ef_ry,
    bool need_re,
    bool need_im,
    double* out_re,
    double* out_im) {
    const double alpha_hl = std::cbrt(4.0 / (9.0 * kPi));
    const double sqrt3 = std::sqrt(3.0);
    const double ef = 1.0 / ((alpha_hl * rs) * (alpha_hl * rs));
    const double xk = (e_above_ef_ry <= 0.0) ? 1.0 : std::sqrt(1.0 + e_above_ef_ry / ef);
    const double wp2 = 4.0 * alpha_hl * rs / (3.0 * kPi);
    const double wp = std::sqrt(wp2);
    const double xk2 = xk * xk;

    if (need_re) {
        const double eta2 = kEtaSmall * kEtaSmall;
        const double xkp = xk + 1.0;
        const double xkm = xk - 1.0;
        const double xkpi = 1.0 / xkp;
        const double flg = std::log((xkp + eta2) / (std::max(1e-14, xkm) + eta2));
        const double edxc = ((1.0 - xk2) / xk) * 0.5 * flg;
        const double vedx = 1.5 * wp2 * (1.0 + edxc);

        const HlKernelParams hp{wp2, xk, 0.5 * xk2, eta2};
        double vsex = 0.0;
        double vch = 0.0;
        if (xkp > xkm) {
            vsex = 0.75 * wp2 * wp2 / xk * adaptive_gauss8_16(f2_kernel, std::max(xkm, 1e-12), xkp, hp);
        }
        const double vch1 = adaptive_gauss8_16(f3_kernel, 1e-12, xkp, hp);
        const double vch2 = adaptive_gauss8_16(f1_kernel, 1e-12, xkpi, hp);
        vch = 0.75 * wp2 * wp2 / xk * (vch1 + vch2);
        *out_re = -ef * (vedx + vsex + vch);
    }

    if (need_im) {
        constexpr double ts2 = 729.0;
        constexpr double t2 = 32.0;
        double xkl = 0.0;
        if (wp2 < t2 / ts2) {
            const double c1 = ts2 * wp2 / 16.0;
            const double phi = std::acos(std::clamp(1.0 - c1, -1.0, 1.0));
            const double phit = phi * kOneThird;
            xkl = 1.0 + (2.0 / 9.0) * (-1.0 + std::cos(phit) + sqrt3 * std::sin(phit));
        } else {
            const double q = (16.0 - ts2 * wp2) / 54.0;
            const double del = (ts2 * wp2 - t2) * wp2 / 4.0;
            const double srdel = std::sqrt(std::max(0.0, del));
            const double v2 = -q - srdel;
            const double v1 = -q + srdel;
            xkl = 7.0 / 9.0 + kOneThird * (
                std::pow(std::max(0.0, v1), kOneThird) +
                std::copysign(std::pow(std::abs(v2), kOneThird), v2));
        }

        if (xk <= xkl) {
            *out_im = 0.0;
        } else {
            const double rad_m2 = 4.0 / 9.0 - 4.0 * wp2 + (xk2 - 1.0) * (xk2 - 1.0);
            const double xm2 = -2.0 * kOneThird + std::sqrt(std::max(0.0, rad_m2));
            const double denom = 2.0 * (xk2 - kOneThird) * (xk2 - kOneThird) * (xk2 - kOneThird);
            if (denom <= 1e-15 || xm2 <= 0.0) {
                *out_im = 0.0;
            } else {
                const double c1 = (27.0 * xk2 * wp2) / denom;
                const double phi = std::acos(std::clamp(1.0 - c1, -1.0, 1.0));
                const double phit = kOneThird * phi;
                const double xk1 = (1.0 - std::cos(phit) + sqrt3 * std::sin(phit)) *
                                   (xk2 - kOneThird) / (3.0 * xk);
                const double xk12 = xk1 * xk1;
                const double an = xm2 * (xk12 * (1.0 - 3.0 * wp) + 6.0 * wp * (wp + xk * xk1));
                const double ad = xk12 * (xm2 + 3.0 * wp * (xk2 - 1.0 + 2.0 * wp));
                if (an > 0.0 && ad > 0.0 && an > ad) {
                    *out_im = ef * (3.0 * kPi / 8.0 * (wp * wp * wp) / xk * std::log(an / ad));
                } else {
                    *out_im = 0.0;
                }
            }
        }
    }
}

}  // namespace

void eval_exchange_correlation(
    XcType xc,
    double rs,
    double e_above_ef_ry,
    double alpha_xalpha,
    double* out_re_ry,
    double* out_im_mag_ry) {
    const double rs_safe = std::max(rs, 1e-6);
    double re = 0.0;
    double im = 0.0;

    switch (xc) {
        case XcType::XAlphaReal: {
            const double alpha_hl = std::cbrt(4.0 / (9.0 * kPi));
            const double kf = 1.0 / (alpha_hl * rs_safe);
            re = -(3.0 * alpha_xalpha / kPi) * kf;
            im = 0.0;
            break;
        }
        case XcType::DiracHaraReal: {
            re = eval_dirac_hara_real(rs_safe, e_above_ef_ry);
            im = 0.0;
            break;
        }
        case XcType::DiracHaraComplex: {
            re = eval_dirac_hara_real(rs_safe, e_above_ef_ry);
            eval_hl_real_and_imag(rs_safe, e_above_ef_ry, false, true, &re, &im);
            /* Preserve Dirac-Hara real part above */
            re = eval_dirac_hara_real(rs_safe, e_above_ef_ry);
            break;
        }
        case XcType::HedinLundqvistReal: {
            eval_hl_real_and_imag(rs_safe, e_above_ef_ry, true, false, &re, &im);
            break;
        }
        case XcType::HedinLundqvistComplex: {
            eval_hl_real_and_imag(rs_safe, e_above_ef_ry, true, true, &re, &im);
            break;
        }
    }

    if (out_re_ry) *out_re_ry = re;
    if (out_im_mag_ry) *out_im_mag_ry = im;
}

}  // namespace taris::mt
