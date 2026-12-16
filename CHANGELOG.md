# Changelog

All notable changes to `Taris` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning.

## [0.1.3] - 2026-12-16

### Added
- **Built-in Empirical IMFP & Custom Optical Damping (`imfp="tpp2m"` / custom $\lambda(E)$):** Added `imfp` and `imfp_params` options to `taris.Calculator`, C ABI `taris_compute_tmatrix_imfp`, C++20 continuum solver, and CUDA `eval_vopt_kernel`, preserving $\mathrm{Re}\,\Sigma_{\mathrm{xc}}(E)$ from the selected `xc` model while inverting $\lambda(E) = (2\,\mathrm{Im}\,k_{\mathrm{eff}})^{-1}$ to $\mathrm{Im}\,\Sigma(E)$ (`<= 3.55e-15` Å residual on Cu).
- Built-in TPP-2M material library (`taris.imfp.TPP2M_MATERIALS`, 16 materials) and custom scalar/array/callable $\lambda(E)$ support in `taris.imfp`.
- **Verification & Hardening Suite (`test_v013_hardening.py`):** Added full $Z=1\dots 103$ neutral Dirac–Slater SCF verification, rigid 3D $\mathrm{SO}(3)$/translation/atom-permutation invariances, batch vs. single-energy and OpenMP thread-count determinism, $N=1$ / extreme-energy ($5\text{--}3000\;\mathrm{eV}$) boundary coverage, eager option/input validation in `Calculator`/`Cluster`/`imfp`, repeated-call RSS/VRAM checks, and C++ `ASan/UBSan` (`5/5`) verification.

### Fixed
- Corrected Cu TPP-2M plasmon parameter ($E_p = 35.89\;\mathrm{eV}$, $N_v = 11$) in the validation suite.

## [0.1.2] - 2026-12-15

### Added
- **Optional CUDA GPU Backend:** Perturbation-split Mattheiss overlap (`V_at^FP64 + W*B`) across `fp64`, `fp32`, `mixed` (TF32), and `tensor_fp16` with automatic double-precision promotion for centrifugal channels $\ell > 14$, OpenMP CPU parallelization, and live telemetry.

## [0.1.1] - 2026-12-15

### Added
- Six analytical and Method of Manufactured Solutions (MMS) oracles (empirical $\mathcal{O}(h^{4.02})$ RK4 convergence) and cross-code validation benchmarks against external propagators (`MsSpec`, `EDAC`, `MSCD`, `FEFF6L`).

## [0.1.0] - 2026-12-15

### Added
- Initial release of the `Taris` C++20 (`libtaris` + C23 ABI `taris.h`) and Python (`import taris`) relativistic scattering & radial-integral engine (`NR`/`SR`/`SO`, 5 exchange–correlation/self-energy modes, Mattheiss Löwdin muffin-tin, $E1$/$E2$ radial integrals across `PED`/`XAS`/`LEED`/`AED`/`EIG`, and `MsSpec`/`EDAC`/`MSCD` adapters).

## [0.0.5] - 2026-12-15

### Added
- Electric dipole (`E1`: $\ell_0 \to \ell_0 \pm 1$) and electric quadrupole (`E2`: $\ell_0 \to \ell_0 \pm 2, \ell_0$) radial matrix elements for $1s\text{--}4f$ core shells across `NR`, `SR`, and `SO` Dirac modes using 4th-order logarithmic Gregory quadrature.
- `taris.Calculator` / `TarisResult` Python API and `export_msspec`, `export_edac`, and `export_mscd` adapters.

## [0.0.4] - 2026-12-15

### Added
- Complex spherical Bessel/Neumann evaluator `taris_complex_bessel_jy` (overflow-rescaled Miller downward recurrence up to `lmax = 45`) and coupled `NR`/`SR`/`SO` continuum radial ODE solvers on the logarithmic mesh.
