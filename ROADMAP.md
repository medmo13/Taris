# Taris Technical Roadmap

## Released Capabilities (`v0.2.0`)

- Self-consistent relativistic Dirac–Fock–Slater and non-relativistic Hartree–Fock–Slater atomic solver ($Z = 1\dots 103$) with core-hole relaxation and fractional ionicity.
- Mattheiss–Löwdin spherical muffin-tin cluster potential assembly (`norman`, opt-in charge-proportional `norman_charge`, `touching`, `afolp`, or custom radii).
- Optical self-energy models (`XAlphaReal`, `DiracHaraReal`, `DiracHaraComplex`, `HedinLundqvistReal`, `HedinLundqvistComplex`), causal Many-Pole GW (`mpse`, `mpse_real`) and Full Penn (`penn`) self-energies with Kas $M_{-1}$ optical ELF loaders/presets (`Al`, `Cu`, `Au`, `Si`, `MgO`, `Diamond`), 3-tier Voronoi auto-pole estimation, off-shell Kramers–Kronig evaluation, and built-in empirical `TPP-2M` / custom $\lambda(E)$ IMFP damping.
- First-order coupled relativistic (`SO`), scalar-relativistic (`SR`), and non-relativistic (`NR`) radial RK4 continuum solvers on a logarithmic mesh with dipole ($E1$) and quadrupole ($E2$) radial integrals.
- Multi-threaded OpenMP CPU execution, optional CUDA GPU acceleration with bounded LRU MPSE table caching and automatic $\ell > 14$ double-precision promotion, C23 ABI (`libtaris`), Python API, `taris.viz` plotting (`plot_elf`, `plot_self_energy`, cluster/potential diagnostics), optional Textual TUI (`taris tui`), and `MsSpec` / `EDAC` / `MSCD` adapters.

---

## Planned Technical Extensions

- **Core-Jumping & Spectral $R$-Matrix Continuum Mechanics (`v0.3.x`):** Inner-core Wronskian transfer to restrict per-energy integration to outer valence regions, paired with centrifugally deflated Riccati–Möbius propagation and Chebyshev spectral $R$-matrix diagonalization for dense energy scans and high-energy regimes.
- **Linear-Scaling Spatial Clustering, PBC & SIMD Kernels (`v0.4.x`):** 3D Morton octree neighbor decomposition and hierarchical far-field electrostatics for large disordered ensembles, periodic boundary conditions (slabs and bulk crystals), hybrid core scheduling, and vectorized micro-kernels.
- **Spin Polarization, DFT Potentials & Full-Potential $\mathbf{t}_{LL'}$ (`v0.5.x`):** Spin-split Dirac channels (`XMCD`/`SP-PED`), direct ingestion of 3D DFT densities/potentials (`CHGCAR`, `LOCPOT`, `.cube`), anisotropic coupled-channel scattering matrices $\mathbf{t}_{LL'}$ restricted to the low-$\ell$ chemical subspace, and smooth core pseudization.
- **Multi-Precision Extensions, Siegel Wave-Ports & Analytical Site Derivatives (`v0.6.x`):** Pair-float (`df64`) emulation, spatially adaptive radial fidelity across coordination shells, flux-normalized Siegel $S$-matrix operators ($\|\mathbf{S}_i\|_2 \le 1$), and exact analytical derivatives $\partial \mathbf{t}_i / \partial \mathbf{R}_j$.
