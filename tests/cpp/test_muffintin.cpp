#include "taris/taris.h"

#include <cmath>
#include <cstdio>
#include <vector>

namespace {

int test_lowdin_inverse_r_exact() {
    /* Exact analytical Lowdin identity:
     * Spherical average of f(s) = -2Z/s around a point at distance d
     * must equal -2Z/d everywhere for r < d.
     */
    const size_t n = 900;
    const double r0 = 1e-4;
    const double r_max = 35.0;
    const double h = std::log(r_max / r0) / static_cast<double>(n - 1);
    std::vector<double> r(n), f(n), out(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        r[i] = r0 * std::exp(static_cast<double>(i) * h);
        f[i] = -20.0 / r[i];
    }

    const double d = 4.82; /* typical NN distance in Bohr (~2.55 A) */
    taris_lowdin_average(n, r.data(), f.data(), d, n, r.data(), 0, out.data());

    for (size_t i = 0; i < n; ++i) {
        if (r[i] < 0.90 * d) {
            const double exact = -20.0 / d;
            const double err = std::abs(out[i] - exact) / std::abs(exact);
            if (err > 1e-6) {
                std::fprintf(stderr, "FAIL: Lowdin 1/s identity at r=%.4f: got %.8f vs %.8f (rel=%.3e)\n",
                             r[i], out[i], exact, err);
                return 1;
            }
        }
    }
    return 0;
}

int test_xc_and_cu_fcc_shell() {
    double re = 0.0, im = 0.0;
    taris_eval_xc(TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, 2.0, 20.0, 2.0 / 3.0, &re, &im);
    if (!std::isfinite(re) || !std::isfinite(im) || re >= 0.0 || im <= 0.0) {
        std::fprintf(stderr, "FAIL: HL complex sign/value bad: re=%g im=%g\n", re, im);
        return 1;
    }

    /* 13-atom Cu cuboctahedron (absorber + 12 nearest neighbors, a = 3.615 A) */
    const double nn_a = 3.615 / std::sqrt(2.0);
    const double a_half = (3.615 * 0.5) * TARIS_ANGSTROM_TO_BOHR;
    std::vector<int> z(13, 29), is_abs(13, 0), crelax(13, 1);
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
    (void)nn_a;

    int err = 0;
    taris_mt_t* mt = taris_build_muffintin(
        13, z.data(), x.data(), y.data(), zp.data(), is_abs.data(), ion.data(), crelax.data(),
        holes, nullptr, TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, 0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR,
        2.0 / 3.0, &err);
    if (err != 0 || !mt) {
        std::fprintf(stderr, "FAIL: Cu13 muffintin failed err=%d\n", err);
        return 1;
    }

    /* Symmetry check: absorber (proto 0) + 12 equivalent NN atoms (proto 1) => 2 prototypes */
    if (taris_mt_n_prototypes(mt) != 2) {
        std::fprintf(stderr, "FAIL: Expected 2 prototypes on Cu13 cuboctahedron, got %zu\n",
                     taris_mt_n_prototypes(mt));
        taris_free_muffintin(mt);
        return 1;
    }

    const double v0_ev = taris_mt_v_cons_ry(mt) * TARIS_RY_TO_EV;
    const double r_mt0 = taris_mt_proto_r_mt(mt, 0);
    std::printf("Cu13 MT: n_proto=%zu r_mt=%.4f Bohr V0=%.3f eV rs_int=%.3f Bohr\n",
                taris_mt_n_prototypes(mt), r_mt0, v0_ev, taris_mt_rs_int(mt));
    if (v0_ev > -4.0 || v0_ev < -25.0) {
        std::fprintf(stderr, "FAIL: Unphysical Cu V0=%.3f eV\n", v0_ev);
        taris_free_muffintin(mt);
        return 1;
    }

    const size_t nr = taris_mt_proto_nr(mt, 0);
    std::vector<double> vr(nr), vi(nr);
    double v0r = 0.0, v0i = 0.0;
    taris_mt_eval_proto_potential(mt, 0, 297.0 * TARIS_EV_TO_RY, 0.0, vr.data(), vi.data(), &v0r, &v0i);
    if (!std::isfinite(vr[0]) || vr[0] >= -1000.0 || v0i <= 0.0) {
        std::fprintf(stderr, "FAIL: Cu potential sanity check bad: vr[0]=%g v0i=%g\n", vr[0], v0i);
        taris_free_muffintin(mt);
        return 1;
    }
    taris_free_muffintin(mt);
    return 0;
}

}  // namespace

int main() {
    if (test_lowdin_inverse_r_exact() != 0) return 1;
    if (test_xc_and_cu_fcc_shell() != 0) return 1;
    std::printf("taris C++ muffin-tin & XC tests PASSED.\n");
    return 0;
}
