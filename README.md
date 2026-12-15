# Taris

**T**\-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy engine.

`Taris` is a clean-sheet, zero-Fortran, zero-forced-I/O **C++20 (`libtaris.so` + C ABI)** and **Python** engine built from first principles for electron and X-ray spectroscopies (PED, XAS/EXAFS, LEED, AED).

## Agile Release & Publication Philosophy (`1 Version = 1 Idea = 1 Publication`)

Every major version of `Taris` implements one self-contained scientific milestone validated by analytical oracles and cross-code benchmarks:

- **`v1.0.0` (Publication 1 — Current Target):** Strict `FP64` clean-sheet C++20/Python replacement matching all legacy `PHAGEN` physical capabilities (`NR`/`SR`/`SO` T-matrices, `Hedin-Lundqvist`/`X-alpha`/`Dirac-Hara` optical potentials, `E1/E2` radial integrals, core-hole relaxation, ionicity, plus drop-in `MsSpec`, `EDAC`, and `MSCD` adapters for 4-tier cross-code benchmarking).
- **`v2.0.0+` (Future Publications):** Each subsequent acceleration and theoretical advance (2D Chebyshev self-energy, Wronskian core-jumping, spectral $R$-matrix, Morton/FMM + `AVX2` ASM, multi-precision Tensor Cores, Siegel $S$-matrix, DFT volumetric ingestion, full-potential $t_{LL'}$) is intentionally deferred to its own dedicated version and paper. See [ROADMAP.md](ROADMAP.md).

## Quick Build & Test (`v0.1.0`)

```bash
cmake -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
PYTHONPATH=python python3 -m unittest discover -s tests/python -v
```
