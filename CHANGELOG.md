# Changelog

All notable changes to `Taris` are documented in this file following [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning.

## [0.2.0] - 2026-12-15

### Added
- Built-in periodic table (`Z = 1..103`) with ground-state Aufbau configurations, optional core-hole creation (`charge_relaxation` on/off, statistical `nl` or spin-orbit `nlj`), and fractional `ionicity`.
- Clean-sheet self-consistent radial **Dirac-Slater** and non-relativistic Hartree-Fock-Slater (`FP64`) atomic solver on a logarithmic radial mesh (`O(h^4)` quadrature, exact `r*V(r)` midpoint interpolation, Latter tail correction).
- C ABI (`taris_atomic_z_from_symbol`, `taris_atomic_symbol_from_z`, `taris_solve_atom`, `taris_free_atom`) and Python `taris.solve_atom(...)` API returning `AtomResult` and `OrbitalResult`.
- Verified Hydrogen exact NR/Dirac limit (`<1e-6 Ry`), full `H..U` SCF convergence, relativistic spin-orbit splittings (`Cu 2p`, `Ag 3d`, `W 4f`, `Au 4f`), core-hole relaxation, and ionic charges.

## [0.1.0] - 2026-12-15

### Added
- Initial clean-sheet `C++20` (`libtaris.so` + `include/taris/taris.h` C ABI) and `Python` (`import taris`) repository skeleton with `CMake`/`CTest` and `unittest` CI workflow.
- High-accuracy `FP64` spherical Bessel/Neumann evaluator (`j_l`, `y_l`, `j'_l`, `y'_l` for `l = 0..40`) via Miller backward recurrence + upward recurrence.
- Exact analytical spherical square-well phase-shift oracle, Coulomb phase-shift oracle (`sigma_l`), optical-theorem unitarity residual metric, and general `FP64` non-relativistic radial Schrödinger integrator matching logarithmic derivatives.
- Cross-code I/O adapters (`taris.io`) supporting `MsSpec` (`tmatrix.tl`/`fort.35`, `tmatrix.rad`/`fort.55`, `cluster.clu`), `EDAC` (`phases` regular/ex/so/tmatrix), and `MSCD` (`ps*.txt` datakind 711, `rm*.txt` datakind 721).
