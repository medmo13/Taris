# Taris

![Taris Banner](assets/taris_banner.svg)

**Taris** (**T**-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy) is a relativistic single-site scattering library for electron and X-ray spectroscopies, including **Photoelectron Diffraction (PED/XPD)**, **X-ray Absorption Spectroscopy (XAS/XANES/EXAFS)**, **Low-Energy Electron Diffraction (LEED)**, and **Auger Electron Diffraction (AED)**.

## Scope & Architecture

In multiple-scattering spectroscopy, total scattering observables separate interatomic cluster geometry ($\mathbf{G}_0$) from single-site atomic scattering dynamics ($\mathbf{t}_i(E)$, $V_0(E)$, and core-to-continuum radial transition integrals). **Taris** provides the single-site scattering engine:

1. **Atomic Structure:** Self-consistent Dirac–Fock–Slater and Hartree–Fock–Slater solver ($Z = 1\dots 103$) supporting neutral atoms, Slater half-core-hole screening, $(Z+1)$ final-state relaxation, and fractional ionicity.
2. **Cluster Potentials:** Symmetry prototype grouping, Norman and touching muffin-tin radii, Löwdin $\alpha_0$ spherical overlapping, and perturbation-split nuclear cusp isolation.
3. **Optical Self-Energies & IMFP:** Slater $X\alpha$, Dirac–Hara (real and complex), Hedin–Lundqvist GW plasmon-pole self-energies, and built-in empirical **TPP-2M** or custom $\lambda(E)$ optical damping.
4. **Continuum & Transition Amplitudes:** Coupled first-order radial Dirac (`SO`), Koelling–Harmon scalar-relativistic (`SR`), and non-relativistic (`NR`) fourth-order Runge–Kutta integration on $\ln r$, plus electric dipole ($E1$) and quadrupole ($E2$) radial matrix elements.
5. **Interfaces & Exporters:** Direct in-memory C23 ABI (`libtaris`) and Python/NumPy arrays, OpenMP CPU and optional CUDA GPU execution, and built-in adapters for **MsSpec**, **EDAC**, and **MSCD**.
