#include "taris/taris.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace {

taris_mt_t* make_small_cluster(int z, double d_ang, const char* hole, int xc_mode) {
    const double d = d_ang * TARIS_ANGSTROM_TO_BOHR;
    std::vector<int> zs(2, z), is_abs{1, 0}, crelax{1, 1};
    std::vector<double> x{0.0, d}, y{0.0, 0.0}, zp{0.0, 0.0}, ion{0.0, 0.0};
    const char* holes[2] = {hole, nullptr};
    int err = 0;
    return taris_build_muffintin(
        2, zs.data(), x.data(), y.data(), zp.data(), is_abs.data(), ion.data(), crelax.data(),
        holes, nullptr, xc_mode, 0.0, 0.9 * TARIS_ANGSTROM_TO_BOHR, 2.0 / 3.0, &err);
}

int test_selection_rules_all_shells() {
    struct Case {
        int z;
        double d_ang;
        const char* hole;
        int n0;
        int l0;
        bool expect_e1_minus;
        bool expect_e2_m2;
    };
    const Case cases[] = {
        {8,  2.106, "1s", 1, 0, false, false}, /* MgO / O 1s */
        {14, 2.352, "2p", 2, 1, true,  false}, /* Si 2p */
        {29, 2.556, "3d", 3, 2, true,  true},  /* Cu 3d */
        {74, 2.741, "4f", 4, 3, true,  true},  /* W 4f */
    };

    const double energies[] = {25.0}; /* ~340 eV */
    for (const auto& c : cases) {
        taris_mt_t* mt = make_small_cluster(c.z, c.d_ang, c.hole, TARIS_XC_HEDIN_LUNDQVIST_COMPLEX);
        if (!mt) {
            std::fprintf(stderr, "FAIL: MT failed for Z=%d %s\n", c.z, c.hole);
            return 1;
        }
        int err = 0;
        taris_tmat_t* tm = taris_compute_tmatrix(
            mt, 1, energies, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 12, 40, 1e-4, 0.02, &err);
        if (err != 0 || !tm) return 1;

        taris_rad_t* rad = taris_compute_radial_integrals(mt, tm, 0, c.hole, TARIS_SPEC_PED, &err);
        if (err != 0 || !rad) {
            std::fprintf(stderr, "FAIL: rad failed for %s err=%d\n", c.hole, err);
            return 1;
        }
        if (taris_rad_n0(rad) != c.n0 || taris_rad_l0(rad) != c.l0) {
            std::fprintf(stderr, "FAIL: n0/l0 mismatch for %s\n", c.hole);
            return 1;
        }

        double e1r[2]{}, e1i[2]{}, e2r[3]{}, e2i[3]{};
        taris_rad_get_energy(rad, 0, 0, e1r, e1i, e2r, e2i);
        const double mag_e1_m = std::hypot(e1r[0], e1i[0]);
        const double mag_e1_p = std::hypot(e1r[1], e1i[1]);
        const double mag_e2_m2 = std::hypot(e2r[0], e2i[0]);
        const double mag_e2_0 = std::hypot(e2r[1], e2i[1]);
        const double mag_e2_p2 = std::hypot(e2r[2], e2i[2]);

        if (c.expect_e1_minus ? !(mag_e1_m > 1e-7) : !(mag_e1_m == 0.0)) {
            std::fprintf(stderr, "FAIL: E1(l0-1) rule violated for %s: %g\n", c.hole, mag_e1_m);
            return 1;
        }
        if (!(mag_e1_p > 1e-7)) {
            std::fprintf(stderr, "FAIL: E1(l0+1) too small for %s: %g\n", c.hole, mag_e1_p);
            return 1;
        }
        if (c.expect_e2_m2 ? !(mag_e2_m2 > 1e-8) : !(mag_e2_m2 == 0.0)) {
            std::fprintf(stderr, "FAIL: E2(l0-2) rule violated for %s: %g\n", c.hole, mag_e2_m2);
            return 1;
        }
        if (!(mag_e2_0 > 1e-8 && mag_e2_p2 > 1e-8)) {
            std::fprintf(stderr, "FAIL: E2(l0/l0+2) too small for %s: %g, %g\n",
                         c.hole, mag_e2_0, mag_e2_p2);
            return 1;
        }

        /* Check SO branch l0=1 -> l'=0 (2p_{1/2} -> eps s_{1/2}, kappa_c=+1 -> kappa'=-1, Delta j=0) is allowed and non-zero! */
        if (c.l0 == 1) {
            double se1r[2]{}, se1i[2]{}, se2r[3]{}, se2i[3]{};
            taris_rad_get_energy(rad, 0, 1, se1r, se1i, se2r, se2i);
            if (!(std::hypot(se1r[0], se1i[0]) > 1e-7)) {
                std::fprintf(stderr, "FAIL: 2p_{1/2} -> s_{1/2} SO minus branch must be non-zero, got %g\n",
                             std::hypot(se1r[0], se1i[0]));
                return 1;
            }
            double dj0_re[2]{}, dj0_im[2]{};
            if (taris_rad_get_energy_dj0(rad, 0, dj0_re, dj0_im) != 0 ||
                !(std::hypot(dj0_re[1], dj0_im[1]) > 1e-7)) {
                std::fprintf(stderr, "FAIL: 2p_{3/2} -> d_{3/2} Delta j=0 branch must be non-zero\n");
                return 1;
            }
        }

        std::printf("Shell %-3s: |E1-|=%9.3e |E1+|=%9.3e |E2-2|=%9.3e |E2_0|=%9.3e |E2+2|=%9.3e\n",
                    c.hole, mag_e1_m, mag_e1_p, mag_e2_m2, mag_e2_0, mag_e2_p2);

        taris_free_radial_integrals(rad);
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
    }
    return 0;
}

}  // namespace

int main() {
    if (test_selection_rules_all_shells() != 0) return 1;
    std::printf("taris C++ radial E1/E2 integral tests PASSED.\n");
    return 0;
}
