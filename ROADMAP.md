# Taris Agile Version-to-Publication Roadmap

## Phase 1: `v1.0.0` — Clean-Sheet `FP64` PHAGEN Replacement (Paper 1)

Strict rule: zero Fortran, zero copied legacy code, strict `FP64` only. Hold back all post-`v1.0.0` (`v1.0.1+`) algorithmic/SIMD/GPU/low-precision advances for their own standalone releases and papers.

| Version | Sprint Scope | Verification Gate |
|---|---|---|
| `v0.1.0` | CMake/CTest + C23/C11 ABI (`taris.h`), Python `ctypes` wrapper, spherical Bessel/Neumann (`l=0..40`), exact square-well & Coulomb oracles, general `FP64` radial ODE phase-shift integrator, universal `MsSpec` / `EDAC` / `MSCD` I/O adapters | CTest + `unittest` oracle & round-trip I/O parity (`<1e-13` Wronskian, `<1e-9` square-well ODE, `<1e-14` unitarity) |
| `v0.2.0` | Built-in self-consistent atomic Dirac–Slater & Hartree–Fock–Slater solver (`Z=1..103`), ground state, core-hole relaxation, ionicity, normalized bound core orbitals | Exact Hydrogen eigenvalue (`<1e-7 Ry`), neutrality charge conservation (`<1e-6`), heavy-atom SO splittings (`Cu 2p`, `Ag 3d`, `W 4f`, `Au 4f`) |
| `v0.3.0` | Symmetry prototypes, touching/Norman muffin-tin radii, Mattheiss Löwdin superposition, $V_0$, `X-alpha`, `Dirac-Hara`, and `Hedin-Lundqvist` optical potentials | Muffin-tin potential parity vs. `PHAGEN` and `EDAC` (`Mufpot`) |
| `v0.4.0` | Cluster continuum scattering (`NR`, `SR`, `SO`), phase shifts $\delta_\ell$, and $T$-matrices ($t_\ell$, $t_\ell^\pm$) | Unitarity + $t_\ell$ parity vs. `PHAGEN`, `EDAC` (`Salvat::phases`), and `MSCD` |
| `v0.5.0` | Radial dipole (`E1`) & quadrupole (`E2`) matrix elements ($1s, 2p, 3d, 4f$) + `MsSpec`/`EDAC`/`MSCD` end-to-end adapters | Radial integral & downstream diffraction scan parity |
| **`v1.0.0`** | **Four-Tier Multi-Code Validation & Drop-In Injection Suite (`Si`, `Cu`, `Ag`, `W`, `MgO`, `CO/Cu`, `PED`/`XAS`/`LEED`/`AED`)** | **Paper 1 submission** |

## Four-Tier Multi-Code Cross-Validation & Drop-In Injection Dataset

1. **Tier 1 (Exact Analytical Oracles):** Spherical square well, Coulomb, Yukawa, optical-theorem unitarity (`<1e-14`), Levinson/Friedel continuity, Cooper minima.
2. **Tier 2 (Same-Potential Solver Parity):** Inject identical $V(r)$ into `Taris`, `PHAGEN`, and `EDAC` (`Salvat::phases`).
3. **Tier 3 (Full-Pipeline Cross-Code Matrix):** Compare $t_\ell$ and radial integrals across `PHAGEN`, `EDAC`, and `MSCD` over `Z=1..92`, `20..1500 eV`, `NR/SR/SO`, and `1s/2p/3d/4f`.
4. **Tier 4 (Drop-In Injection Ablation):** Feed `Taris` outputs directly into `MsSpec` (`fort.35`/`fort.55`), `EDAC` (`phases` + radial matrix elements), and `MSCD` (`ps*.txt`/`rm*.txt`) to measure downstream Pendry $R_P, R_1, R_2$ sensitivity across 1D scans and 2D stereograms.

## Incremental Idea Releases (`v1.0.1+` — 1 Patch Version = 1 Idea = 1 Publication)

Following semantic versioning, `v1.0.0` establishes the stable public `Taris` API and physical baseline; subsequent compatible idea-papers increment the **third** version digit (`v1.0.1`, `v1.0.2`, ...), reserving `v2.0.0` strictly for a future major breaking architectural overhaul:

- **`v1.0.1` (Paper 2):** Analytic-singularity extraction + 2D Chebyshev/Minimax $\Sigma_{\mathrm{HL}}$ self-energy.
- **`v1.0.2` (Paper 3):** Core-shift invariance & Wronskian distorted-wave "core-jumping".
- **`v1.0.3` (Paper 4):** Centrifugally-deflated Riccati–Möbius & Wigner–Eisenbud spectral $R$-matrix.
- **`v1.0.4` (Paper 5):** $O(N)$ Morton/Barnes–Hut FMM, hybrid P+E work-stealing, & surgical `x86-64 AVX2+FMA3` ASM kernels.
- **`v1.0.5` (Paper 6):** Perturbation-split multi-precision (`FP64`/`df64`/`FP32`/`TF32`/`BF16`/`FP16`) & GPU Tensor Cores.
- **`v1.0.6` (Paper 7):** Siegel $S$-matrix, volumetric DFT (`CHGCAR`/`.cube`), full-potential $t_{LL'}$, & adjoint $\partial t/\partial \mathbf{R}_i$.
- **`v2.0.0+` (Major Breaking Overhaul):** Unified non-KKR Engine 2 / full-potential cluster architecture redesign.
