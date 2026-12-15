# Changelog

All notable changes to `Taris` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning.

## [0.1.0] - 2026-12-15

### Added
- Initial clean-sheet `C++20` (`libtaris.so` + `include/taris/taris.h` C ABI) and `Python` (`import taris`) repository skeleton with `CMake`/`CTest` and `unittest` CI workflow.
- High-accuracy `FP64` spherical Bessel/Neumann evaluator (`j_l`, `y_l`, `j'_l`, `y'_l` for `l = 0..40`) via Miller backward recurrence + upward recurrence.
- Exact analytical spherical square-well phase-shift oracle, Coulomb phase-shift oracle (`sigma_l`), optical-theorem unitarity residual metric, and general `FP64` non-relativistic radial Schrödinger integrator matching logarithmic derivatives.
- Cross-code I/O adapters (`taris.io`) supporting `MsSpec` (`tmatrix.tl`/`fort.35`, `tmatrix.rad`/`fort.55`, `cluster.clu`), `EDAC` (`phases` regular/ex/so/tmatrix), and `MSCD` (`ps*.txt` datakind 711, `rm*.txt` datakind 721).
