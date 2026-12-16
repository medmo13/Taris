# External Solver Adapters

`TarisResult` translates canonical `Taris` tensors into the exact units, spherical-wave gauges, branch signs, and ASCII/binary file formats required by external multiple-scattering packages.

## Supported Targets

=== "MsSpec"

    ```python
    files = res.export_msspec("work_msspec/")
    # Returns paths for: tmatrix.tl, fort.35, tmatrix.rad, fort.55, cluster.clu
    ```

    - Translates prototype tables into MsSpec's four-column `lmax` block format (`tmatrix.tl` / `fort.35`).
    - Aligns $E1$/$E2$ radial matrix elements to MsSpec's principal-branch sign convention (`tmatrix.rad` / `fort.55`).
    - Writes cluster geometry and prototype mapping (`cluster.clu`).

=== "EDAC"

    ```python
    files = res.export_edac("work_edac/", comp="tmatrix")
    # Returns paths for: phases_proto_0_Cu.dat, ..., rmat_2p.dat
    ```

    - Exports complex $t_\kappa$ or $\delta_\kappa$ in `e^{+ikr}` gauge with `k(A)` units, supporting both regular (`n_c=1`) and spin–orbit (`n_c=2`) modes.
    - Orders dipole radial channels as `[l0 + 1, l0 - 1]` matching EDAC's radial-matrix parser.

=== "MSCD"

    ```python
    files = res.export_mscd("work_mscd/")
    # Returns paths for: ps_proto_0_Cu.txt (datakind 711), rm_2p.txt (datakind 721)
    ```

    - Continuously unwraps phase shifts $\delta_\ell(k)$ across kinetic energies to avoid $\pi$-branch jumps in MSCD cubic spline interpolation.
    - Exports radial amplitudes and unwrapped phases in `datakind 711` and `721` format.

## Convention & Gauge Dictionary

| Quantity | Taris Canonical | MsSpec | EDAC | MSCD |
|---|---|---|---|---|
| Wavefunction gauge | $\ee^{+\ii k r}$ | $\ee^{+\ii k r}$ | $\ee^{+\ii k r}$ | Phase shifts $\delta_\ell(k)$ |
| $t$-matrix convention | $t_\kappa = \frac{\ii}{2k}(\ee^{2\ii\delta_\kappa}-1)$ | $(\mathrm{Re}\,t_\ell, \mathrm{Im}\,t_\ell)$ in a.u. | Complex $t_\kappa$ (`n_c` 1 or 2) | Unwrapped $\delta_\ell$ (`711`) |
| Energy / momentum units | $\mathrm{eV}$ / $\mathrm{Ry}$ | $\mathrm{eV}$ / $\mathrm{Ry}$ | $k$ in $\text{\AA}^{-1}$ | $k$ in $\text{\AA}^{-1}$ |
| Radial channel branch | Complex Bohr / Bohr$^2$ | Principal branch ($\mathrm{Re}\ge 0$) | `[l0 + 1, l0 - 1]` | Magnitude & phase (`721`) |
