# Taris Agile Version-to-Publication Roadmap

## Phase 1: `v0.1.0` (Paper 1) — Clean-Sheet `FP64` Relativistic Scattering & Radial Engine

Strict rule: zero Fortran, zero copied legacy code, strict `FP64` only. Development sprints increment the **third** digit (`v0.0.1`, `v0.0.2`, ...). Hold back all post-`v0.1.0` (`v0.2.0+`) algorithmic/SIMD/GPU/low-precision advances for their own standalone releases and papers.

| Version | Sprint Scope | Verification Gate | Status |
|---|---|---|---|
| `v0.0.1` | CMake/CTest + C23/C11 ABI (`taris.h`), Python `ctypes` wrapper, spherical Bessel/Neumann (`l=0..40`), exact square-well & Coulomb oracles, general `FP64` radial ODE phase-shift integrator, universal `MsSpec` / `EDAC` / `MSCD` I/O adapters | CTest + `unittest` oracle & round-trip I/O parity (`<1e-13` Wronskian, `<1e-9` square-well ODE, `<1e-14` unitarity) | Done |
| `v0.0.2` | Built-in self-consistent atomic Dirac–Slater & Hartree–Fock–Slater solver (`Z=1..103`), ground state, core-hole relaxation, ionicity, normalized bound core orbitals | Exact Hydrogen eigenvalue (`<1e-7 Ry`), neutrality charge conservation (`<1e-6`), heavy-atom SO splittings (`Cu 2p`, `Ag 3d`, `W 4f`, `Au 4f`) | Done |
| `v0.0.3` | Symmetry prototypes, touching/Norman muffin-tin radii, Mattheiss Löwdin superposition, $V_0$, `X-alpha`, `Dirac-Hara`, and `Hedin-Lundqvist` optical potentials | Exact Löwdin `1/s` identity (`<1e-6`), 5 XC sign checks, `Cu13`/`MgO` builds | Done |
| `v0.0.4` | Cluster continuum scattering (`NR`, `SR`, `SO`), phase shifts $\delta_\ell$, and $T$-matrices ($t_\ell$, $t_\ell^\pm$) | Complex Bessel Wronskian (`<1e-12`), real-XC unitarity (`<1e-13`), HL optical passivity, W vs Cu SO splitting | Done |
| `v0.0.5` | Radial dipole (`E1`) & quadrupole (`E2`) matrix elements ($1s, 2p, 3d, 4f$) + `Calculator` + `MsSpec`/`EDAC`/`MSCD` end-to-end adapters | `MgO 1s`, `Si 2p`, `Ag 3d`, `W 4f SO`, `Cu XAS`/`LEED`, and universal round-trip exports | Done |
| **`v0.1.0`** | **Four-Tier Multi-Code Validation & Live Drop-In Injection Suite (`MsSpec`, `EDAC`, `MSCD`)** | **Paper 1 submission (`ctest 5/5`, full cross-code drop-in suite verified)** | **Done** |

## Four-Tier Multi-Code Cross-Validation & Drop-In Injection Dataset

1. **Tier 1 (Exact Analytical Oracles):** Spherical square well, Coulomb, Yukawa, optical-theorem unitarity (`<1e-14`), Levinson/Friedel continuity, Cooper minima.
2. **Tier 2 (Same-Potential Solver Parity):** Inject identical $V(r)$ into `Taris`, `MsSpec`, and `EDAC` (`Salvat::phases`).
3. **Tier 3 (Full-Pipeline Cross-Code Matrix):** Compare $t_\ell$ and radial integrals across `MsSpec`, `EDAC`, and `MSCD` over `Z=1..92`, `20..1500 eV`, `NR/SR/SO`, and `1s/2p/3d/4f`.
4. **Tier 4 (Drop-In Injection Ablation):** Feed `Taris` outputs directly into `MsSpec` (`fort.35`/`fort.55`), `EDAC` (`phases` + radial matrix elements), and `MSCD` (`ps*.txt`/`rm*.txt`) to measure downstream Pendry $R_P, R_1, R_2$ sensitivity across 1D scans and 2D stereograms.

## Subsequent Idea Publications (`v0.2.0+` — 1 Middle Version = 1 Idea = 1 Publication)

Publication 1 development runs through `v0.0.1, v0.0.2, ...` and publishes at **`v0.1.0`**. Subsequent idea-papers develop in the **middle** digit (`v0.2.0`, `v0.3.0`, ..., with intermediate dev sprints in `0.x.1, 0.x.2`). No major `v1.0.0+` release happens until the user explicitly decides:

- **`v0.2.0` (Paper 2):** Analytic-singularity extraction + 2D Chebyshev/Minimax $\Sigma_{\mathrm{HL}}$ self-energy.
- **`v0.3.0` (Paper 3):** Core-shift invariance & Wronskian distorted-wave "core-jumping".
- **`v0.4.0` (Paper 4):** Centrifugally-deflated Riccati–Möbius & Wigner–Eisenbud spectral $R$-matrix.
- **`v0.5.0` (Paper 5):** $O(N)$ Morton/Barnes–Hut FMM, hybrid P+E work-stealing, & surgical `x86-64 AVX2+FMA3` ASM kernels.
- **`v0.6.0` (Paper 6):** Perturbation-split multi-precision (`FP64`/`df64`/`FP32`/`TF32`/`BF16`/`FP16`) & GPU Tensor Cores.
- **`v0.7.0` (Paper 7):** Siegel $S$-matrix, volumetric DFT (`CHGCAR`/`.cube`), full-potential $t_{LL'}$, & adjoint $\partial t/\partial \mathbf{R}_i$.
- **`v1.0.0` (Major Release — User-Gated Only):** First major release milestone combining all mature subsystems when explicitly requested by the user.
