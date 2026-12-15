# Taris

**T**\-matrix, **A**tomic **R**adial **I**ntegrals & **S**elf-energy engine.

`Taris` is a clean-sheet, zero-Fortran, zero-forced-I/O **C++20 (`libtaris.so` + C ABI)** and **Python** engine built from first principles for electron and X-ray spectroscopies (PED, XAS/EXAFS, LEED, AED).

## Agile Release & Publication Philosophy (`1 Version = 1 Idea = 1 Publication`)

Every milestone of `Taris` follows strict pre-1.0 Agile semantic versioning (see [ROADMAP.md](ROADMAP.md)):

- **`v0.0.1`, `v0.0.2`, ... (Paper 1 Dev Sprints):** Third-digit increments building the clean-sheet `FP64` `PHAGEN` replacement neck-and-neck (`NR`/`SR`/`SO`, `HL`/`X-alpha`/`DH`, `E1/E2`, `MsSpec`/`EDAC`/`MSCD` adapters).
- **`v0.1.0` (Publication 1):** Complete clean-sheet `PHAGEN` replacement & 4-tier cross-code benchmark.
- **`v0.2.0`–`v0.7.0` (Future Publications):** Each subsequent idea and standalone paper increments the **middle** digit (`0.x.y`), with **`v1.0.0`** held strictly until explicitly approved by the author.

## Quick Build & Test (`v0.0.2`)

```bash
cmake -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
PYTHONPATH=python python3 -m unittest discover -s tests/python -v
```
