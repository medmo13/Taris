#include "taris/taris.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    const char* ver = taris_version_string();
    if (ver == NULL || strlen(ver) == 0) {
        fprintf(stderr, "FAIL: empty version string\n");
        return 1;
    }

    if (taris_atomic_z_from_symbol("Cu") != 29) {
        fprintf(stderr, "FAIL: Cu Z lookup\n");
        return 1;
    }

    taris_scf_cache_clear();
    taris_scf_cache_set_enabled(0);
    if (taris_scf_cache_is_enabled() != 0) {
        fprintf(stderr, "FAIL: scf cache disable\n");
        return 1;
    }
    taris_scf_cache_set_enabled(1);
    if (taris_scf_cache_is_enabled() != 1) {
        fprintf(stderr, "FAIL: scf cache enable\n");
        return 1;
    }

    const int z[2] = {29, 8};
    const double x[2] = {0.0, 3.68};
    const double y[2] = {0.0, 0.0};
    const double zp[2] = {0.0, 0.0};
    const int is_abs[2] = {1, 0};
    const char* holes[2] = {"2p", NULL};
    int err = 0;

    taris_mt_t* mt = taris_build_muffintin_v2(
        2, z, x, y, zp, is_abs, NULL, NULL, holes, NULL, NULL, NULL,
        TARIS_XC_HEDIN_LUNDQVIST_COMPLEX, TARIS_MT_NORMAN,
        0.0, 1.7, 2.0 / 3.0, 1, 1e-4,
        TARIS_BACKEND_CPU, TARIS_PREC_FP64, NULL, &err);
    if (err != 0 || mt == NULL) {
        fprintf(stderr, "FAIL: taris_build_muffintin_v2 err=%d\n", err);
        return 1;
    }

    const double e_ry[1] = {7.35};
    taris_tmat_t* tm = taris_compute_tmatrix(
        mt, 1, e_ry, TARIS_REL_SO, TARIS_LMAX_IMPOSED, 6, 40, 1e-4, 0.0, &err);
    if (err != 0 || tm == NULL) {
        fprintf(stderr, "FAIL: taris_compute_tmatrix err=%d\n", err);
        taris_free_muffintin(mt);
        return 1;
    }

    double tre[7], tim[7], tmre[7], tmim[7], dre[7], dim[7], dmre[7], dmim[7];
    if (taris_tmat_get_entry_so(tm, 0, 0, tre, tim, tmre, tmim, dre, dim, dmre, dmim) != 0) {
        fprintf(stderr, "FAIL: taris_tmat_get_entry_so\n");
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
        return 1;
    }

    /* Non-absorber prototype 1 has no stored continuum wavefunctions -> must return err == 6, not silent 0 */
    err = 0;
    taris_rad_t* bad_rad = taris_compute_radial_integrals(mt, tm, 1, "1s", TARIS_SPEC_XAS, &err);
    if (bad_rad != NULL || err != 6) {
        fprintf(stderr, "FAIL: expected err=6 on unstored non-absorber prototype, got err=%d\n", err);
        if (bad_rad) taris_free_radial_integrals(bad_rad);
        taris_free_tmatrix(tm);
        taris_free_muffintin(mt);
        return 1;
    }

    taris_free_tmatrix(tm);
    taris_free_muffintin(mt);
    printf("taris ISO C11 ABI test PASSED (v%s).\n", ver);
    return 0;
}
