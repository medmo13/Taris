<div align="center">
  <img src="docs/assets/taris_banner.svg" alt="Taris — Relativistic Scattering Engine" width="100%"/>
  <br/><br/>
  <a href="https://github.com/medmo13/Taris/actions/workflows/ci.yml"><img src="https://github.com/medmo13/Taris/actions/workflows/ci.yml/badge.svg" alt="CI"/></a>
  <a href="https://github.com/medmo13/Taris/actions/workflows/docs.yml"><img src="https://github.com/medmo13/Taris/actions/workflows/docs.yml/badge.svg" alt="Docs"/></a>
  <a href="https://github.com/medmo13/Taris/releases/tag/v0.1.7"><img src="https://img.shields.io/badge/release-v0.1.7-0ea5e9.svg" alt="Release v0.1.7"/></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-GPLv3-blue.svg" alt="License: GPL v3"/></a>
  <img src="https://img.shields.io/badge/C%2B%2B-20%20%7C%20C11%20ABI-00599C.svg" alt="C++20"/>
  <img src="https://img.shields.io/badge/CUDA-Optional%20GPU-76B900.svg" alt="CUDA Optional"/>
  <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB.svg" alt="Python 3.10+"/>
</div>

<br/>

<p align="center">
  <a href="https://medmo13.github.io/Taris/"><strong>Documentation Site</strong></a> &middot;
  <a href="https://github.com/medmo13/Taris/wiki"><strong>GitHub Wiki</strong></a> &middot;
  <a href="#quickstart"><strong>Quickstart</strong></a> &middot;
  <a href="#external-solver-adapters"><strong>Adapters</strong></a> &middot;
  <a href="#verification"><strong>Verification</strong></a> &middot;
  <a href="#citation"><strong>Citation</strong></a>
</p>

---

## Overview

**Taris** (**T**-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy) is a relativistic single-site scattering library for quantitative core-level electron and X-ray spectroscopies, including **Photoelectron Diffraction (PED/XPD)**, **X-ray Absorption Spectroscopy (XAS/XANES/EXAFS)**, **Low-Energy Electron Diffraction (LEED)**, and **Auger Electron Diffraction (AED)**.

It solves the Dirac–Fock–Slater atomic equations ($Z = 1\dots 103$), assembles Mattheiss–Löwdin cluster muffin-tin potentials, evaluates complex energy-dependent optical self-energies and empirical inelastic mean free paths (IMFP), integrates first-order coupled relativistic continuum equations on a unified fourth-order logarithmic mesh, and computes dipole ($E1$) and quadrupole ($E2$) radial transition matrix elements.

Results are returned directly in memory via a lightweight C11-compatible C ABI (`libtaris`) and Python/NumPy API, with optional multi-core OpenMP and CUDA GPU acceleration and built-in export adapters for **MsSpec**, **EDAC**, **MSCD**, and **korringa**.

---

## Key Capabilities

| Component | Physical & Numerical Features |
|---|---|
| **Atomic Structure** | Self-consistent Dirac–Fock–Slater & Hartree–Fock–Slater solver ($Z=1\dots 103$), neutral ground state, Slater half-core-hole & $Z+1$ relaxation, fractional ionicity |
| **Cluster Potential** | Symmetry-grouped scattering prototypes, Norman & AFOLP muffin-tin radii, Löwdin $\alpha_0$ & per-element overlaps, native $Z=0$ empty spheres, perturbation-split nuclear cusp isolation |
| **Optical Self-Energy & IMFP** | Slater $X\alpha$, Dirac–Hara (real & complex), Hedin–Lundqvist plasmon-pole GW, tunable $V_0$ shift, built-in **TPP-2M** & custom $\lambda(E)$ optical damping |
| **Relativistic Continuum** | Coupled $2\times 2$ first-order radial Dirac (`SO`), Koelling–Harmon scalar-relativistic (`SR`), and non-relativistic (`NR`) RK4 propagation on $\ln r$, optional `real_phases_only` |
| **Radial Matrix Elements** | Electric dipole ($E1$: $\ell_0 \to \ell_0 \pm 1$) and quadrupole ($E2$: $\ell_0 \to \ell_0 \pm 2, \ell_0$) integrals across $1s\text{--}4f$ core levels, $S_0^2$ amplitude scaling |
| **GPU & Mixed Precision** | Optional CUDA backend (`fp64`, `fp32`, `mixed` TF32, `tensor_fp16`) with automatic double-precision promotion for centrifugal channels $\ell \ge 14$ |
| **ASE Surface, BO & Visualization** | ASE-native slabs, hemispheres, defects, adsorbates (`taris.surface`), Voronoi/Delaunay + Mode A/B GP Bayesian Optimization (`taris.optimize`), `.extxyz`/`.json` cluster I/O, and interactive 3D viewer (`taris.viz`) with HPC enable/disable controls |
| **Caching, HDF5 & ML** | Typed `TarisConfig` presets, 3-level `TarisCache`, compressed NeXus HDF5 & NOMAD export, and $SO(3)$-invariant Steinhardt $q_4/q_6$ descriptors |
| **External Solver Adapters** | Direct export to **MsSpec** (`tmatrix.tl`/`fort.35`, `tmatrix.rad`/`fort.55`, `cluster.clu`), **EDAC** (`phases_proto_*`, `rmat_*`), **MSCD** (`711`/`721`), **korringa** (`.npz` bundle `taris.korringa_bundle/v1`), and device-resident CUDA SoA handoff (`taris_tmatrix_get_device_ptrs`) |

---

## Installation

### Prerequisites
- **C++20 compiler** (`g++` or `clang++`), **CMake >= 3.20**, **Ninja** (or `make`)
- **Python >= 3.10** with `numpy >= 1.24` (core package; optional extras `taris[ase]`, `taris[bo]`, `taris[viz]`, `taris[hdf5]`, `taris[tui]`, or `taris[all]`)
- Optional: **OpenMP** / **OpenBLAS** (enabled automatically when found) and **CUDA Toolkit** (auto-detected if present; disable explicitly with `-DTARIS_ENABLE_CUDA=OFF`)

### Install via `pip` (Compiles & Bundles `libtaris`)

```bash
pip install .                  # core NumPy-only Python API + C++20/CUDA libtaris
pip install ".[all]"           # include ASE, SciPy BO, Pillow/Matplotlib viz, HDF5, and Textual TUI
```

### Build C++ Library & Tests Directly with CMake

```bash
git clone https://github.com/medmo13/Taris.git
cd Taris
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

For CPU-only systems without CUDA:

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTARIS_ENABLE_CUDA=OFF
cmake --build build
```

---

## Quickstart

```python
import numpy as np
import taris

# Build an fcc copper cluster with a 2p core hole on the central absorber
cluster = taris.make_fcc_cluster("Cu", lattice_constant_angstrom=3.615, radius_angstrom=4.5, core_hole_label="2p")

# Configure scalar-relativistic scattering with Hedin-Lundqvist dispersion and TPP-2M IMFP damping
calc = taris.Calculator(
    spectroscopy="PED",
    relativity="sr",
    xc="hl",
    imfp="tpp2m",       # optional empirical IMFP or custom lambda(E) callable
    backend="auto",     # selects OpenMP CPU or CUDA GPU automatically
    precision="mixed",  # fp64 / fp32 / mixed / tensor_fp16
)

res = calc.calculate(cluster, kinetic_energy=[100.0, 400.0, 1200.0], level="2p")

print("Interstitial V0 (Ry):", res.tmatrix.v0_ry)
print("IMFP (Angstrom):    ", res.tmatrix.imfp_angstrom)
print("t_l at 400 eV:      ", res.tmatrix.get_t(energy_idx=1, proto_idx=0))
print("E1 dipole matrix:   ", res.radial.e1)
```

---

## Interactive Terminal UI (`taris[tui]`)

For SSH workstations and HPC login nodes, install the optional Python **Textual** extra and launch the interactive terminal workbench:

```bash
pip install "taris[tui]"
taris tui                      # or: python3 -m taris tui --preset ped
```

Features include a full general **Structure & Surface Builder** (any crystal or `.cif`/`.vasp`/`.extxyz`/`.json` atomic file, arbitrary `(h,k,l)` surface cleaving, all 5 cluster shapes — `hemisphere`, `lower_hemisphere`, `sphere`, `cylinder`, `cone` — general absorber selectors, stackable adsorbates/adatoms, vacancies, substitutionals, interstitials, layer relaxation, and Voronoi `Z=0` empty spheres with undo/reset), live 24-bit half-block ray-traced 3D cluster preview, prototype muffin-tin & BO empty-sphere Unicode Braille plots, T-matrix telemetry (`l_max`, `V0`, unitarity, GPU VRAM & promoted $\ell \ge 14$), and one-key export to exact reproducible `.py`, HDF5, `MsSpec`, `EDAC`, `MSCD`, `.extxyz`, and ray-traced `.png`.

---

## Surface Modeling, Empty Spheres & 3D Visualization

Build surface clusters cleanly from ASE slabs, pack Voronoi/Delaunay $Z=0$ empty spheres with Bayesian Optimization, save/load `.extxyz` or `.json`, and inspect structures visually (with global/context controls for headless batch jobs):

```python
import taris

# Build a 6-layer Si(001) surface cluster and add BO-optimized Z=0 empty spheres
slab = taris.make_surface_slab("Si", facet=(0, 0, 1), layers=6, a=5.431)
cl = taris.carve_surface_cluster(slab, radius=5.6, shape="hemisphere", absorber="surface", core_hole="2p")
bo = taris.optimize_empty_spheres(cl, level="2p", max_empty_spheres=12)
cl_es = bo.best_cluster

print(cl_es.summary())
cl_es.save("si_cluster.extxyz")                     # lossless ASE extxyz / json / cif
cl_es.plot(save_path="si_views.png", color_by="layer", show_mt_spheres=True)
cl_es.view(backend="matplotlib")                    # interactive 3D pop-up with layer toggles

with taris.viz.disabled():                          # silent no-op inside HPC / batch loops
    res = taris.Calculator.from_config(taris.TarisConfig.for_ped(level="2p")).calculate(cl_es, [100.0, 400.0])
res.plot_tmatrix(save_path="si_tmatrix.png")
```

---

## External Solver Adapters

`TarisResult` exports calibrated phase shifts, $t$-matrices, and core-to-continuum radial integrals directly into standard external multiple-scattering formats:

```python
res.export_msspec("out_msspec/")   # writes tmatrix.tl, fort.35, tmatrix.rad, fort.55, cluster.clu
res.export_edac("out_edac/")       # writes phases_proto_*.dat, rmat_*.dat
res.export_mscd("out_mscd/")       # writes ps_proto_*.txt (datakind 711), rm_*.txt (datakind 721)
res.export_korringa("bundle.npz")  # writes taris.korringa_bundle/v1 (.npz); tm.device_ptrs() for CUDA handoff
```

---

## Verification

Run the native C++ suite and full Python test suite (covering analytical square-well/Coulomb/Pöschl–Teller/MMS oracles, all $Z = 1\dots 103$ neutral Dirac–Fock–Slater atoms, rigid 3D rotation/translation/permutation invariances, and IMFP/GPU parity):

```bash
ctest --test-dir build --output-on-failure
PYTHONPATH=python python3 -m unittest discover -s tests/python -v
```

Tests requiring optional CUDA hardware or external third-party solvers (`MsSpec`, `EDAC`, `MSCD`, `FEFF6L`) automatically skip on CPU-only environments.

---

## Documentation

- **Full Documentation Site:** [https://medmo13.github.io/Taris/](https://medmo13.github.io/Taris/)
- **GitHub Wiki:** [https://github.com/medmo13/Taris/wiki](https://github.com/medmo13/Taris/wiki)
- **Contributing Guide:** [CONTRIBUTING.md](CONTRIBUTING.md)
- **Development Roadmap:** [ROADMAP.md](ROADMAP.md)

---

## Citation

If you use `Taris` in academic research, please cite [CITATION.cff](CITATION.cff):

```bibtex
@software{benaissa2026taris,
  author       = {Benaissa, Mohammed},
  title        = {Taris: Relativistic Scattering T-Matrix, Optical Self-Energy, and Radial Integral Engine},
  year         = {2026},
  version      = {0.1.7},
  url          = {https://github.com/medmo13/Taris},
  license      = {GPL-3.0-or-later}
}
```

---

## License

`Taris` is free software licensed under the **GNU General Public License v3.0 or later** ([LICENSE](LICENSE)).
