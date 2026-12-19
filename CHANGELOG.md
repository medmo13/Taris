# Changelog

All notable changes to `Taris` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning.

## [0.1.7] - 2026-12-19

### Added
- **Bulk contiguous `TMatrixResult` properties & inner-potential exports:** Exposed C-contiguous properties `k_tilde_angstrom`, `lmax_used`, `t_all`, `t_minus_all`, `delta_all`, `delta_minus_all`, `v0_snell_ev` (defined by $E_{\mathrm{int}} = E_{\mathrm{ext}} + V_{0,\mathrm{snell}}$), `v_mt0_ev`, `v0_ev`, and `ef_tr_ev`, populated zero-copy from `taris_tmatrix_unpack_bulk` and preserved through L3 disk caching and HDF5 I/O.
- **`korringa` native bundle adapter (`taris.io.korringa`):** Added `TarisResult.export_korringa(path, t_convention="edac"|"kkr")` and `load_korringa(path)` exporting self-describing `taris.korringa_bundle/v1` `.npz` archives with explicit wave, `t`-matrix, and radial phase-factor conventions (`e1`/`e2` in `Bohr`/`Bohr^2`), plus LEED (`has_radial=False`) support.
- **Optional surface & thermal metadata on `taris.Cluster`:** Added validated `z_surf_angstrom`, `temperature_K`, `debye_temp_K`, and `metadata` fields, auto-populated in `carve_surface_cluster` and preserved across ASE, `.json`/`.extxyz`, empty-sphere augmentation, HDF5, NOMAD, and `export_korringa`.
- **Handle-owned CUDA SoA device view (`taris_tmatrix_get_device_ptrs`):** Added an additive, thread-safe C23 ABI returning interleaved `complex128` device pointers (`d_k_eff`, `d_t_plus`, `d_t_minus`, `d_delta_plus`, `d_delta_minus`, `d_lmax_used`, `d_atom_to_proto`) for zero-copy downstream CUDA handoff, exposed in Python as `TMatrixResult.device_ptrs()`.
- **Expanded verification suite:** Added `test_adversarial_abi.cpp` (6th CTest target, verified under ASan+UBSan), `test_differential_gpu.py`, `test_properties_and_cache.py`, `test_surface_bo_viz_tui_fuzz.py`, and `test_korringa_interface.py` (109 total Python tests).

### Fixed
- Serialized `pathlib.Path` values cleanly in `TarisConfig.to_json()` (`default=str`) so HDF5 exports succeed when `CacheConfig.disk_dir` is a `Path`.
- Synchronized `schema_version` strings across `config.py`, `muffintin.py`, and `io/hdf5.py` to `v0.1.7`.
- Fixed `descriptors.py` neighbor Z sorting, `bessel.cpp` `j0` precision near $x=\pi$, negative `alpha_xalpha` validation in `atomic_scf.cpp`/`muffintin.cpp`, and `core_hole_fraction` preservation in `carve_surface_cluster`.

## [0.1.6] - 2026-12-18

### Added
- **NOMAD Metainfo pipeline (`taris.io.nomad`):** Added `taris.schema.archive.yaml` generation, `TarisNomadParser`, multi-run `.zip` bundling, and REST API v1 client (`taris nomad`).
- **Spin-orbit `delta_minus` parity:** Unpacked and preserved `delta_minus` end-to-end across `continuum.py`, `export_edac`, L3 cache, HDF5, and NOMAD exports.

### Fixed
- Broad numerical, boundary, and interface fixes across C++20/CUDA kernels and Python I/O modules.

## [0.1.5] - 2026-12-17

### Added
- Deep CPU/OpenMP/OpenBLAS, CUDA `sm_86`, and Tensor-Core (`fp32`/`mixed`/`tensor_fp16`) performance optimizations preserving exact FP64 physics.
- Optional interactive Textual terminal workbench (`taris tui`, `pip install "taris[tui]"`).

## [0.1.4] - 2026-12-16

### Added
- Typed `TarisConfig` presets, 3-level `TarisCache`, compressed NeXus HDF5 I/O, on-the-fly $\mathrm{SO}(3)$-invariant ML descriptors, ASE-native surface/defect/adsorbate builder (`taris.surface`), Voronoi + Bayesian Optimization $Z=0$ empty spheres (`taris.optimize`), and analytical 3D ray-traced cluster visualization (`taris.viz`).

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
