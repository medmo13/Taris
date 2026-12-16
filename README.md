# Taris

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

**T**\-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy engine.

`Taris` is a clean-sheet, zero-Fortran, zero-forced-I/O **C++20 (`libtaris.so` + C23 ABI)**, optional **CUDA (`sm_86`)**, and **Python** engine built from first principles for electron and X-ray spectroscopies (PED, XAS/EXAFS, LEED, AED).

## Release Status: `v0.1.3` (Publication 1 Ready)

- **Clean-sheet `FP64` single-site scattering core:** Relativistic Dirac–Slater & non-relativistic Hartree–Fock–Slater SCF (`Z = 1..103`, core holes, relaxation, ionicity), Mattheiss Löwdin $\alpha_0$ muffin-tin overlapping, 5 exchange-correlation/self-energy modes (`XAlphaReal`, `DiracHaraReal`, `HedinLundqvistReal`, `DiracHaraComplex`, `HedinLundqvistComplex`), optional empirical optical damping (`imfp="tpp2m"` or custom $\lambda(E)$ via $\lambda(E) = (2\,\mathrm{Im}\,k_{\mathrm{eff}})^{-1}$ preserving $\mathrm{Re}\,\Sigma_{\mathrm{xc}}$), complex spherical Bessel/Neumann evaluator, `NR`/`SR`/`SO` continuum $t$-matrices, and $E1$/$E2$ radial transition integrals.
- **Multi-core CPU & Consumer GPU (`sm_86`) Acceleration:** OpenMP parallelization plus perturbation-split Mattheiss overlap (`gpu_fp64`, `gpu_fp32`, `gpu_mixed` TF32, `gpu_tensor_fp16`) with automatic double-precision promotion for centrifugal channels $\ell > 14$.
- **Universal drop-in adapters:** `Calculator` exports natively to **MsSpec** (`fort.35`/`tmatrix.tl`, `fort.55`/`tmatrix.rad`, `cluster.clu`), **EDAC** (`phases_proto_*.dat`, `rmat_*.dat`), and **MSCD** (`ps_*.txt` datakind `711`, `rm_*.txt` datakind `721`).

## Quick Usage (Built-In `imfp="tpp2m"` & GPU)

```python
import taris

calc = taris.Calculator(
    relativity="sr",
    xc="hl",
    imfp="tpp2m",          # or custom lambda(E) in Angstrom / callable
    backend="auto",        # OpenMP CPU or CUDA sm_86 GPU
    precision="mixed",     # fp64 / fp32 / mixed / tensor_fp16
)
res = calc.compute_cluster("Cu", positions_ang, emitter_index=0,
                           energies_ev=[100.0, 400.0, 1200.0])
```

## One-Command Build, Test & Reproducibility Check (`v0.1.3`)

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build && ctest --test-dir build --output-on-failure && PYTHONPATH=python python3 -m unittest discover -s tests/python -v && PYTHONPATH=python python3 paper/pub1_cpc/scripts/run_pub1_imfp_check.py
```

Repository & Citation: `https://github.com/medmo13/Taris` (see [CITATION.cff](CITATION.cff) and [paper/pub1_cpc/](paper/pub1_cpc/)).

## Agile Release & Publication Philosophy (`1 Version = 1 Idea = 1 Publication`)

Every milestone of `Taris` follows strict pre-1.0 Agile semantic versioning (see [ROADMAP.md](ROADMAP.md)):

- **`v0.0.1`–`v0.0.5` (Paper 1 Dev Sprints):** Completed third-digit sprints leading to `v0.1.0`.
- **`v0.1.0`–`v0.1.3` (Publication 1):** Complete clean-sheet `FP64` relativistic scattering & radial-integral engine, analytical/MMS oracles, OpenMP CPU + consumer-GPU (`sm_86`) acceleration, FEFF6L parity, and built-in empirical `TPP-2M` IMFP damping (`v0.1.3`).
- **`v0.2.0`–`v0.7.0` (Future Publications):** Each subsequent idea and standalone paper increments the **middle** digit (`0.x.y`), with **`v1.0.0`** held strictly until explicitly approved by the author.
