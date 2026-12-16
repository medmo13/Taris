# API & ABI Reference

## Python High-Level API

### `taris.Cluster`
- `symbols: list[str]` — Atomic symbols (`"H"` through `"Lr"`).
- `positions_angstrom: np.ndarray` — `(N, 3)` Cartesian coordinates in Ångström (finite, non-overlapping).
- `absorber_index: int = 0` — Index of the absorbing emitter atom.
- `core_hole_labels: list[str | None] | None = None` — Per-site core-hole descriptor (`"1s"`, `"2p"`, `"3d"`, `"4f"`, etc.).
- `ionicity: np.ndarray | None = None` — Optional per-site ionic charges.
- `r_mt_angstrom: np.ndarray | None = None` — Optional manual muffin-tin radii in Ångström.
- Factory helpers: `taris.make_fcc_cluster(symbol, lattice_a, radius_angstrom, core_hole_label=...)`.

### `taris.Calculator`
```python
taris.Calculator(
    spectroscopy="PED",      # "PED", "XAS", "LEED", "AED", "EIG"
    xc="hl",                 # "xalpha_real", "dh_real", "hl_real", "dh_complex", "hl"
    relativity="sr",         # "nr", "sr", "so"
    lmax_mode="true_ke",     # "true_ke", "max_ke", "imposed"
    imposed_lmax=15,
    max_tl=40,
    tl_threshold=1e-4,
    gamma_ev=0.0,
    radius_overlapping=0.0,
    backend="cpu",           # "cpu", "gpu", "auto"
    precision="fp64",        # "fp64", "fp32", "mixed", "tensor_fp16"
    imfp=None,               # None, "tpp2m", scalar/array (A), or callable E -> lambda(E)
    imfp_params=None,        # optional dict for TPP-2M material overrides
)
```
Validates all string options eagerly at construction time and raises `ValueError` on invalid parameters or non-positive/non-finite inputs.

### `TarisResult`
Returned by `Calculator.calculate(cluster, kinetic_energy, level="2p")`:
- `muffintin: MuffinTinResult` — Prototype mapping, muffin-tin radii, and cluster potentials.
- `tmatrix: TMatrixResult` — `v0_ry`, `k_eff`, `imfp_angstrom`, `get_t(ie, proto_idx)`.
- `radial: RadialIntegralsResult | None` — `e1` (`[l0-1, l0+1]`), `e2` (`[l0-2, l0, l0+2]`), `e1_so`, `e2_so` (`None` for `LEED`).
- `telemetry: dict` — Backend used, precision used, promoted $\ell>14$ count, GPU timing, peak VRAM, unitarity residual.
- Exporters: `export_msspec(dir)`, `export_edac(dir)`, `export_mscd(dir)`.

## Atomic Solver & Custom Continuum

- `taris.solve_atom(symbol_or_z, core_hole=None, ionicity=0.0, charge_relaxation=True, relativistic=True)` — Standalone Dirac–Fock–Slater / Hartree–Fock–Slater SCF solver (`Z = 1..103`).
- `taris.solve_custom_continuum(...)` — Integrates an arbitrary radial potential array `(r_grid, v_re, v_im)` with selectable `relativity` and $E1$ overlap evaluation.
- `taris.tpp2m_imfp_angstrom(energies_ev, rho_g_cm3=..., n_valence=..., molar_mass=..., band_gap_ev=0.0)` — Direct TPP-2M evaluation.

## C23 ABI (`include/taris/taris.h`)

Zero-copy handles managed by `libtaris.so` (`taris_version`, `taris_solve_atom`, `taris_build_muffintin`, `taris_compute_tmatrix`, `taris_compute_tmatrix_imfp`, `taris_compute_radial_integrals`, `taris_free_*`), exposing direct host/device pointer accessors without intermediate file serialization.
