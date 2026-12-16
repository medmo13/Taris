# Quickstart

## 1. Define an Atomic Cluster

Built-in crystal helpers construct finite spherical clusters around an absorber site, or you can pass arbitrary coordinates via `taris.Cluster`:

```python
import taris

# Spherical fcc copper cluster (radius 4.5 A) with a Cu 2p core hole on the absorber
cluster = taris.make_fcc_cluster(
    "Cu",
    lattice_a=3.615,
    radius_angstrom=4.5,
    core_hole_label="2p",
)
print(f"Cluster atoms: {cluster.n_atoms}, absorber index: {cluster.absorber_index}")
```

For multi-element systems or disordered structures:

```python
import numpy as np
import taris

cluster = taris.Cluster(
    symbols=["O", "Mg", "Mg", "Mg", "Mg", "Mg", "Mg"],
    positions_angstrom=np.array([
        [0.0, 0.0, 0.0],
        [2.106, 0.0, 0.0], [-2.106, 0.0, 0.0],
        [0.0, 2.106, 0.0], [0.0, -2.106, 0.0],
        [0.0, 0.0, 2.106], [0.0, 0.0, -2.106],
    ]),
    absorber_index=0,
    core_hole_labels=["1s"] + [None] * 6,
)
```

## 2. Compute $t$-Matrices and Radial Integrals

```python
calc = taris.Calculator(
    spectroscopy="PED",
    relativity="sr",     # "nr", "sr", or "so"
    xc="hl",             # "xalpha_real", "dh_real", "hl_real", "dh_complex", "hl"
    imfp="tpp2m",        # optional empirical IMFP or custom lambda(E)
    backend="auto",      # "cpu", "gpu", or "auto"
    precision="mixed",   # "fp64", "fp32", "mixed", or "tensor_fp16"
)

res = calc.calculate(cluster, kinetic_energy=[100.0, 400.0, 1200.0], level="2p")
```

## 3. Inspect Tensors in Memory

```python
print("Unique scattering prototypes:", res.muffintin.n_prototypes)
print("Interstitial V0 (Ry):        ", res.tmatrix.v0_ry)
print("Effective k (Bohr^-1):       ", res.tmatrix.k_eff)
print("IMFP (Angstrom):             ", res.tmatrix.imfp_angstrom)

# Complex partial-wave t_l at 400 eV (ie=1) for prototype 0
tl_400 = res.tmatrix.get_t(ie=1, proto_idx=0)

# Complex E1 dipole [l0-1, l0+1] and E2 quadrupole [l0-2, l0, l0+2] integrals
print("E1 shape:", res.radial.e1.shape, "values:", res.radial.e1)
print("E2 shape:", res.radial.e2.shape, "values:", res.radial.e2)
print("Telemetry:", res.telemetry)
```
