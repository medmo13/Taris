# Changelog

All notable changes to `Taris` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning.

## [0.1.3] - 2026-12-16

### Added
- **Built-in Empirical IMFP & Custom Optical Damping (`imfp="tpp2m"` / custom $\lambda(E)$):** Added `imfp` and `imfp_params` options to `taris.Calculator`, C ABI `taris_compute_tmatrix_imfp`, C++20 continuum solver, and CUDA `sm_86` `eval_vopt_kernel`, keeping $\mathrm{Re}\,\Sigma_{\mathrm{xc}}(E)$ from the selected `xc` model while inverting $\lambda(E) = (2\,\mathrm{Im}\,k_{\mathrm{eff}})^{-1}$ to $\mathrm{Im}\,\Sigma(E)$ (verified to $3.55\times 10^{-15}\;\text{\AA}$ on Cu with zero $\mathrm{Re}\,V_0$ perturbation).
- Built-in TPP-2M parameter library (`taris.imfp.TPP2M_MATERIALS`, 16 materials) plus custom scalar/array/callable $\lambda(E)$ support in `taris.imfp`.
- Publication 1 (`paper/pub1_cpc/`) updated cleanly for `v0.1.3` with Fig. 4(c) showing native Hedin--Lundqvist vs.\ built-in `imfp="tpp2m"` and `Cu(111) 3p` ARPEFS check.

### Fixed
- Corrected Cu TPP-2M plasmon energy ($E_p = 35.89\;\mathrm{eV}$, $N_v=11$) in the validation suite.

## [0.1.2] - 2026-12-15

### Added
- **Consumer-GPU CUDA (`sm_86`) Backend:** Perturbation-split Mattheiss overlap (`V_at^FP64 + W*B`) across `gpu_fp64`, `gpu_fp32`, `gpu_mixed` (TF32), and `gpu_tensor_fp16` with automatic double-precision promotion for centrifugal channels $\ell > 14$ and live accuracy/VRAM telemetry.

## [0.1.1] - 2026-12-15

### Added
- Six analytical and Method of Manufactured Solutions (MMS) oracles (empirical $\mathcal{O}(h^{4.02})$ RK4 convergence), OpenMP CPU parallelization, FEFF6L backscattering parity benchmark, and publication figure/CSV sidecar pipeline.

## [0.1.0] - 2026-12-15

### Added
- **Publication 1 Release:** Complete, self-contained `FP64` clean-sheet C++20 (`libtaris.so` + C ABI `taris.h`) and Python (`import taris`) relativistic scattering & radial-integral engine (`NR`/`SR`/`SO`, 5 XC/self-energy modes, Mattheiss Löwdin muffin-tin, $E1$/$E2$ radial integrals across `PED`/`XAS`/`LEED`/`AED`/`EIG`, universal `MsSpec`/`EDAC`/`MSCD` adapters).
- Fixed Fortran `fort.35`/`tmatrix.tl` header and formatting parity for direct ingestion by MsSpec `phddif_se`, fixed `EDAC` `k(A)` units tag + `"tl"` alias + `[l0+1, l0-1]` `rmat` channel order, and continuous phase unwrapping for `MSCD` interpolation.
- Added 4-tier validation & live drop-in diffraction ablation benchmark ([benchmarks/run_v010_validation.py](benchmarks/run_v010_validation.py), [tests/python/test_v010_cross_code.py](tests/python/test_v010_cross_code.py)) verifying analytical oracles (`<4e-15` Wronskian, `1.1e-16` unitarity), same-potential `EDAC Salvat::phases` parity (`2.9e-5` NR mean $|t_\ell|$ diff), and live drop-in diffraction (`EDAC` $R_P = 0.0017$, `MsSpec` $R_P = 0.0641$, `MSCD` $R_P = 0.1158$ phase / $0.2210$ full).

## [0.0.5] - 2026-12-15

### Added
- Clean-sheet `FP64` electric dipole (`E1`: $l_0 \to l_0 \pm 1$) and electric quadrupole (`E2`: $l_0 \to l_0 \pm 2, l_0$) radial matrix elements for $1s\dots 4f$ core shells across `NR`, `SR`, and `SO` Dirac modes using 4th-order logarithmic Gregory quadrature (`O(h^4)`).
- Full spectroscopy support (`PED`, `XAS`, `LEED`, `AED`, `EIG`) and high-level `taris.Calculator` / `TarisResult` Python API.
- Universal drop-in exporters (`export_msspec` writing `fort.35`/`tmatrix.tl`, `fort.55`/`tmatrix.rad`, and `cluster.clu`; `export_edac` writing `phases_proto_*`; `export_mscd` writing `datakind 711` and `721`).
- Verified dipole/quadrupole selection rules across `MgO O 1s`, `Si 2p`, `Cu 2p/3p`, `Ag 3d`, `W 4f SO`, `Cu XAS`, `Cu LEED`, and round-trip IO across all three external codes.

## [0.0.4] - 2026-12-15

### Added
- Complex spherical Bessel/Neumann evaluator `taris_complex_bessel_jy` (overflow-rescaled Miller downward recurrence + exact Wronskian accuracy `<1e-12` up to `lmax = 45`, including near zeros of `sin(z)`).
- Three clean-sheet `FP64` continuum radial ODE solvers on the stretched logarithmic mesh with exact partial-step matching to `R_MT`:
  - `NR`: complex radial Schrödinger equation.
  - `SR`: Koelling–Harmon scalar-relativistic coupled `(P, Phi)` equations.
  - `SO`: full Dirac coupled `(P_kappa, Q_kappa)` equations producing spin-orbit split `t_plus` (`j = l + 1/2`) and `t_minus` (`j = l - 1/2`).
- Energy-dependent `lmax_mode` (`true_ke`, `max_ke`, `imposed`), `tl_threshold`, `max_tl`, `gamma_ev`, C ABI `taris_compute_tmatrix`, and Python `taris.compute_tmatrix` / `complex_spherical_bessel_jy`.
- Verified real-XC unitarity `<1e-13` across `NR`/`SR`/`SO`, Hedin–Lundqvist complex passivity (`|S_l| <= 1`), and spin–orbit splitting strength (`W > Cu`).

## [0.0.3] - 2026-12-15

### Added
- Five exchange-correlation & optical self-energy modes (`XAlphaReal`, `DiracHaraReal`, `HedinLundqvistReal`, `DiracHaraComplex`, `HedinLundqvistComplex`) in clean-sheet `FP64` with adaptive 8/16-point Gauss-Legendre principal-value integration.
- Mattheiss cluster overlapping via Löwdin $\alpha_0$ spherical averaging (`O(h^4)` 4-point Lagrange on $s V(s)$ and $\rho_{\mathrm{rad}}(s)/s$), interstitial Fermi/constant potential evaluation (`v_cons_ry`, `rho_int`, `rs_int`, `ef_tr_ry`), touching/`radius_overlapping`/`hydrogen_radius` sphere radii, and geometric-shell prototype deduplication.
- C ABI (`taris_eval_xc`, `taris_lowdin_average`, `taris_build_muffintin`, `taris_mt_*`) and Python API (`Cluster`, `make_fcc_cluster`, `eval_exchange_correlation`, `lowdin_average`, `build_muffintin`, `MuffinTinResult`).
- Verified Löwdin exact `1/s` analytical identity (`<1e-6`), XC real/complex sign conventions, `Cu13` FCC symmetry deduplication, and `MgO` multi-element cluster build.

## [0.0.2] - 2026-12-15

### Added
- Built-in periodic table (`Z = 1..103`) with ground-state Aufbau configurations, optional core-hole creation (`charge_relaxation` on/off, statistical `nl` or spin-orbit `nlj`), and fractional `ionicity`.
- Clean-sheet self-consistent radial **Dirac-Slater** and non-relativistic Hartree-Fock-Slater (`FP64`) atomic solver on a logarithmic radial mesh (`O(h^4)` quadrature, exact `r*V(r)` midpoint interpolation, Latter tail correction).
- C ABI (`taris_atomic_z_from_symbol`, `taris_atomic_symbol_from_z`, `taris_solve_atom`, `taris_free_atom`) and Python `taris.solve_atom(...)` API returning `AtomResult` and `OrbitalResult`.
- Verified Hydrogen exact NR/Dirac limit (`<1e-6 Ry`), full `H..U` SCF convergence, relativistic spin-orbit splittings (`Cu 2p`, `Ag 3d`, `W 4f`, `Au 4f`), core-hole relaxation, and ionic charges.

## [0.0.1] - 2026-12-15

### Added
- Initial clean-sheet `C++20` (`libtaris.so` + `include/taris/taris.h` C ABI) and `Python` (`import taris`) repository skeleton with `CMake`/`CTest` and `unittest` CI workflow.
- High-accuracy `FP64` spherical Bessel/Neumann evaluator (`j_l`, `y_l`, `j'_l`, `y'_l` for `l = 0..40`) via Miller backward recurrence + upward recurrence.
- Exact analytical spherical square-well phase-shift oracle, Coulomb phase-shift oracle (`sigma_l`), optical-theorem unitarity residual metric, and general `FP64` non-relativistic radial Schrödinger integrator matching logarithmic derivatives.
- Cross-code I/O adapters (`taris.io`) supporting `MsSpec` (`tmatrix.tl`/`fort.35`, `tmatrix.rad`/`fort.55`, `cluster.clu`), `EDAC` (`phases` regular/ex/so/tmatrix), and `MSCD` (`ps*.txt` datakind 711, `rm*.txt` datakind 721).
