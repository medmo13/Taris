# Taris

**T**\-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy engine.

`Taris` is a clean-sheet, zero-Fortran, zero-forced-I/O **C++20 (`libtaris.so` + C ABI)** and **Python** engine built from first principles for electron and X-ray spectroscopies (PED, XAS/EXAFS, LEED, AED).

## Release Status: `v0.1.0` (Publication 1 Complete)

- **Clean-sheet `FP64` single-site scattering core:** Relativistic Dirac–Slater & non-relativistic Hartree–Fock–Slater SCF (`Z = 1..103`, core holes, relaxation, ionicity), Mattheiss Löwdin $\alpha_0$ muffin-tin overlapping, 5 exchange-correlation/self-energy modes (`XAlphaReal`, `DiracHaraReal`, `HedinLundqvistReal`, `DiracHaraComplex`, `HedinLundqvistComplex`), complex spherical Bessel/Neumann evaluator, `NR`/`SR`/`SO` continuum $t$-matrices, and $E1$/$E2$ radial transition integrals.
- **Universal drop-in adapters:** `Calculator` exports natively to **MsSpec** (`fort.35`/`tmatrix.tl`, `fort.55`/`tmatrix.rad`, `cluster.clu`), **EDAC** (`phases_proto_*.dat`, `rmat_*.dat`), and **MSCD** (`ps_*.txt` datakind `711`, `rm_*.txt` datakind `721`).

## Four-Tier Validation Summary (`v0.1.0`)

- **Tier 1 Oracles:** Complex Bessel Wronskian max rel. error (`l <= 45`) = `3.34e-15`; square-well NR vs exact = `2.93e-12 rad`; real-XC unitarity (`NR`/`SR`/`SO`) = `1.11e-16`; `Cu 3p -> d` Cooper dip/peak (`0.0064 -> 0.0828`).
- **Tier 2 Same-Potential Parity (`EDAC Salvat::phases`):** Max $|t_\ell^{\mathrm{NR}} - t_\ell^{\mathrm{EDAC}}|$ = `5.32e-5` (mean `2.88e-5`).
- **Tier 3 & Tier 4 Live Drop-In Diffraction Ablation:** See [benchmarks/v010_validation_report.md](benchmarks/v010_validation_report.md) (`EDAC` $R_P = 0.0017, r = 0.9997$; `MsSpec` $R_P = 0.0641, R_1 = 0.0125$; `MSCD` phase-only $R_P = 0.1158, r = 0.9719$).

## Agile Release & Publication Philosophy (`1 Version = 1 Idea = 1 Publication`)

Every milestone of `Taris` follows strict pre-1.0 Agile semantic versioning (see [ROADMAP.md](ROADMAP.md)):

- **`v0.0.1`–`v0.0.5` (Paper 1 Dev Sprints):** Completed third-digit sprints leading to `v0.1.0`.
- **`v0.1.0` (Publication 1):** Complete clean-sheet `FP64` relativistic scattering & radial-integral engine with 4-tier cross-code benchmark.
- **`v0.2.0`–`v0.7.0` (Future Publications):** Each subsequent idea and standalone paper increments the **middle** digit (`0.x.y`), with **`v1.0.0`** held strictly until explicitly approved by the author.

## Quick Build, Test & Benchmark (`v0.1.0`)

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
PYTHONPATH=python python3 -m unittest discover -s tests/python -v
python3 benchmarks/run_v010_validation.py
```
