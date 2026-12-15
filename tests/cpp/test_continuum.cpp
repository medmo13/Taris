#include "taris/taris.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace {

int test_complex_bessel_wronskian() {
    const std::complex<double> zs[] = {
        {0.35, 0.02},
        {4.7, 0.35},
        {18.5, 1.2},
        {32.0, 2.5},
        {3.141592653589793, 0.0} /* near sin(z) == 0 check */
    };
    const int lmax = 45;
    std::vector<double> jr(lmax + 1), ji(lmax + 1), yr(lmax + 1), yi(lmax + 1);
    std::vector<double> djr(lmax + 1), dji(lmax + 1), dyr(lmax + 1), dyi(lmax + 1);

    for (const auto& z : zs) {
        if (taris_complex_bessel_jy(
                z.real(), z.imag(), lmax,
                jr.data(), ji.data(), yr.data(), yi.data(),
                djr.data(), dji.data(), dyr.data(), dyi.data()) != 0) {
            std::fprintf(stderr, "FAIL: complex_bessel_jy failed at z=(%g,%g)\n", z.real(), z.imag());
            return 1;
        }
        const std::complex<double> target = 1.0 / (z * z);
        for (int l = 0; l <= lmax; ++l) {
            const std::complex<double> j(jr[l], ji[l]), y(yr[l], yi[l]);
            const std::complex<double> dj(djr[l], dji[l]), dy(dyr[l], dyi[l]);
            const std::complex<double> w = j * dy - dj * y;
            const double rel = std::abs(w - target) / std::abs(target);
            if (rel > 1e-12) {
                std::fprintf(stderr, "FAIL: complex Wronskian z=(%g,%g) l=%d rel=%.3e\n",
                             z.real(), z.imag(), l, rel);
                return 1;
            }
        }
    }
    return 0;
}

taris_mt_t* make_fcc_mt(int z, double a_ang, int xc_mode) {
    const double a_half = (a_ang * 0.5) * TARIS_ANGSTROM_TO_BOHR;
    std::vector<int> zs(13, z), is_abs(13, 0), crelax(13, 1);
    std::vector<double> x(13, 0.0), y(13, 0.0), zp(13, 0.0), ion(13, 0.0);
    const char* holes[13] = {"2p", nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                             nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
    is_abs[0] = 1;
    int idx = 1;
    for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
            x[idx] = sx * a_half; y[idx] = sy * a_half; zp[idx] = 0.0; ++idx;
            x[idx] = sx * a_half; y[idx] = 0.0; zp[idx] = sy * a_half; ++idx;
            x[idx] = 0.0; y[idx] = sx * a_half; zp[idx] = sy * a_half; ++idx;
        }
    }
    int err = 0;
    return taris_build_muffintin(
        13, zs.data(), x.data(), y.data(), zp.data(), is_abs.data(), ion.data(), crelax.data(),
        holes, nullptr, xc_mode, 0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, &err);
}

int test_unitarity_passivity_and_relativity() {
    /* 1. Real XC (XAlphaReal) must satisfy unitarity |Im(t) - |t|^2| < 1e-13 across NR, SR, SO */
    taris_mt_t* mt_real = make_fcc_mt(29, 3.615, TARIS_XC_DIRAC_HARA_REAL);
    if (!mt_real) return 1;
    const double energies[] = {8.0, 40.0, 88.0}; /* ~109, 544, 1197 eV */
    for (int mode : {TARIS_REL_NR, TARIS_REL_SR, TARIS_REL_SO}) {
        int err = 0;
        taris_tmat_t* tm = taris_compute_tmatrix(
            mt_real, 3, energies, mode, TARIS_LMAX_TRUE_KE, 15, 40, 1e-5, 0.0, &err);
        if (err != 0 || !tm) {
            std::fprintf(stderr, "FAIL: real tmatrix mode=%d err=%d\n", mode, err);
            return 1;
        }
        for (int ie = 0; ie < 3; ++ie) {
            for (int ip = 0; ip < taris_tmat_n_prototypes(tm); ++ip) {
                const int lmax = taris_tmat_entry_lmax(tm, ie, ip);
                std::vector<double> tre(lmax + 1), tim(lmax + 1), tmre(lmax + 1), tmim(lmax + 1);
                std::vector<double> dre(lmax + 1), dim(lmax + 1);
                taris_tmat_get_entry(tm, ie, ip, tre.data(), tim.data(),
                                     tmre.data(), tmim.data(), dre.data(), dim.data());
                const double ures = taris_unitarity_residual(lmax + 1, tre.data(), tim.data());
                if (ures > 1e-13) {
                    std::fprintf(stderr, "FAIL: real XC unitarity mode=%d ie=%d ip=%d res=%.3e\n",
                                 mode, ie, ip, ures);
                    taris_free_tmatrix(tm);
                    taris_free_muffintin(mt_real);
                    return 1;
                }
                if (mode == TARIS_REL_SO && lmax >= 1) {
                    const double ures_m = taris_unitarity_residual(lmax, tmre.data() + 1, tmim.data() + 1);
                    if (ures_m > 1e-13) {
                        std::fprintf(stderr, "FAIL: SO t_minus unitarity res=%.3e\n", ures_m);
                        taris_free_tmatrix(tm);
                        taris_free_muffintin(mt_real);
                        return 1;
                    }
                }
            }
        }
        taris_free_tmatrix(tm);
    }
    taris_free_muffintin(mt_real);

    /* 2. Complex HL must satisfy passivity |1 + 2i*t| <= 1 and SO splitting in W > Cu */
    auto check_complex_element = [&](int z, double a, double* out_so_diff_p) -> int {
        taris_mt_t* mt = make_fcc_mt(z, a, TARIS_XC_HEDIN_LUNDQVIST_COMPLEX);
        if (!mt) return 1;
        const double e1[] = {35.0};
        int err = 0;
        taris_tmat_t* tm = taris_compute_tmatrix(
            mt, 1, e1, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 18, 40, 1e-4, 0.02, &err);
        if (err != 0 || !tm) return 1;
        const int lmax = taris_tmat_entry_lmax(tm, 0, 0);
        std::vector<double> tre(lmax + 1), tim(lmax + 1), tmre(lmax + 1), tmim(lmax + 1);
        std::vector<double> dre(lmax + 1), dim(lmax + 1);
        taris_tmat_get_entry(tm, 0, 0, tre.data(), tim.data(),
                             tmre.data(), tmim.data(), dre.data(), dim.data());
        for (int l = 0; l <= lmax; ++l) {
            const std::complex<double> tp(tre[l], tim[l]);
            const double smag = std::abs(1.0 + std::complex<double>(0.0, 2.0) * tp);
            if (smag > 1.0 + 1e-12) {
                std::fprintf(stderr, "FAIL: passivity violated Z=%d l=%d |S|=%.12f\n", z, l, smag);
                taris_free_tmatrix(tm);
                taris_free_muffintin(mt);
                return 1;
            }
        }
        *out_so_diff_p = std::abs(std::complex<double>(tre[1], tim[1]) -
                                  std::complex<double>(tmre[1], tmim[1]));
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
        return 0;
    };

    double cu_so = 0.0, w_so = 0.0;
    if (check_complex_element(29, 3.615, &cu_so) != 0) return 1;
    if (check_complex_element(74, 3.165, &w_so) != 0) return 1;
    if (!(w_so > cu_so && w_so > 1e-3)) {
        std::fprintf(stderr, "FAIL: expected W p-wave SO splitting > Cu (W=%.4g, Cu=%.4g)\n", w_so, cu_so);
        return 1;
    }
    std::printf("Continuum SO p-wave splitting: Cu |t+-t-|=%.5f, W |t+-t-|=%.5f\n", cu_so, w_so);
    return 0;
}

}  // namespace

int main() {
    if (test_complex_bessel_wronskian() != 0) return 1;
    if (test_unitarity_passivity_and_relativity() != 0) return 1;
    std::printf("taris C++ continuum (NR/SR/SO) tests PASSED.\n");
    return 0;
}
