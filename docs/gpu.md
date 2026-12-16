# GPU Acceleration & Precision Modes

## Perturbation-Split Architecture

Direct single- or half-precision conversion of spherical cluster potentials fails near nuclei because the $-2Z_i/r$ Coulomb singularity requires double-precision dynamic range, and continuum integration at high angular momentum ($\ell > 14$) suffers precision loss across the centrifugal barrier $\ell(\ell+1)/r^2$.

Taris resolves both effects without sacrificing accuracy:

1. **Perturbation Splitting:** Cluster Coulomb potentials are decomposed as
   $$\mathbf{V}_{\mathrm{C}} = \mathbf{V}_{\mathrm{at}}^{\mathrm{FP64}} + \mathbf{W}\mathbf{B},$$
   keeping exact atomic cusps in `FP64` while evaluating smooth Löwdin environmental overlaps ($\mathbf{W}\mathbf{B}$) in selectable arithmetic precision.
2. **Automatic Centrifugal $\ell$-Promotion:** In GPU continuum integration, every $(i, E, \ell)$ warp executes independently; channels with $\ell \le 14$ use fast native single precision under `fp32`/`mixed`/`tensor_fp16`, while channels with $\ell > 14$ automatically promote to `FP64`.

## Precision & Backend Options

| Argument | Options | Behavior |
|---|---|---|
| `backend` | `"cpu"`, `"gpu"`, `"auto"` | `"auto"` dispatches large prototype $\times$ energy workloads to CUDA when available |
| `precision` | `"fp64"` | Full IEEE-754 double precision on CPU or GPU |
| `precision` | `"fp32"` | Perturbation-split single precision (`V_at` in `FP64`, overlaps and $\ell \le 14$ continuum in `FP32`) |
| `precision` | `"mixed"` | TF32 matrix cores on overlaps + `FP32` ($\ell \le 14$) / auto-promoted `FP64` ($\ell > 14$) |
| `precision` | `"tensor_fp16"` | Half-precision Tensor-Core overlap accumulation (`FP32` accumulate) + auto $\ell > 14$ promotion |

## Inspecting Telemetry

```python
res = taris.Calculator(backend="auto", precision="mixed").calculate(cluster, [100.0, 1200.0], level="2p")
print(res.telemetry)
# {'mt_backend_used': 'gpu', 'cont_backend_used': 'gpu', 'precision_used': 'mixed',
#  'promoted_l_count': ..., 'peak_vram_mb': ..., 'max_unitarity_err': ...}
```
