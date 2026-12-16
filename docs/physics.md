# Physics & Optical Potentials

## Relativistic Formalism (`nr`, `sr`, `so`)

Taris integrates the first-order coupled radial matrix system directly on the dimensionless logarithmic coordinate $x = \ln r$:

$$\frac{\mathrm{d}}{\mathrm{d}x}\begin{pmatrix} P_\kappa(x) \\ Q_\kappa(x) \end{pmatrix} = \begin{pmatrix} -\kappa & \dfrac{r(x)[E - V_{\mathrm{eff}}(x; E) + 2mc^2]}{\hbar c} \\[8pt] -\dfrac{r(x)[E - V_{\mathrm{eff}}(x; E)]}{\hbar c} & \kappa \end{pmatrix}\begin{pmatrix} P_\kappa(x) \\ Q_\kappa(x) \end{pmatrix}.$$

- **`so` (Dirac Spin–Orbit):** Integrates separate $\kappa = -(\ell+1)$ ($j = \ell + \tfrac12$, `t`) and $\kappa = +\ell$ ($j = \ell - \tfrac12$, `t_minus`) channels.
- **`sr` (Scalar-Relativistic):** Uses Koelling–Harmon mass-velocity and Darwin kinematics without spin–orbit splitting.
- **`nr` (Non-Relativistic):** Takes the exact $c \to \infty$ radial Schrödinger limit.

## Exchange–Correlation & Optical Self-Energies

Select any of five built-in models via `Calculator(xc=...)`:

| Key | Dispersive $\mathrm{Re}\,\Sigma_{\mathrm{xc}}$ | Absorptive $\mathrm{Im}\,\Sigma_{\mathrm{xc}}$ |
|---|---|---|
| `"xalpha"` (`"xalpha_real"`) | Energy-independent Slater $X\alpha$ | $0$ (elastic) |
| `"dh_real"` (`"dirac_hara_real"`) | Momentum-dependent Dirac–Hara exchange | $0$ (elastic) |
| `"hl_real"` | Hedin–Lundqvist real part | $0$ (elastic) |
| `"dh_complex"` | Dirac–Hara exchange | Hedin–Lundqvist plasmon-pole damping |
| `"hl"` (default) | Hedin–Lundqvist plasmon-pole GW | Hedin–Lundqvist plasmon-pole damping |

## Empirical IMFP & Custom $\lambda(E)$ Damping

Single-plasmon-pole homogeneous electron gas models evaluated at interstitial density underestimate $3d$-band and interband losses above $200\;\mathrm{eV}$ in noble and transition metals. Taris supports built-in **Tanuma–Powell–Penn (TPP-2M)** attenuation and arbitrary $\lambda(E)$ profiles while keeping $\mathrm{Re}\,\Sigma_{\mathrm{xc}}(E)$ intact from the chosen `xc` model:

```python
# 1. Built-in TPP-2M parameters (auto-detected for 16 elements/oxides)
calc_tpp = taris.Calculator(xc="hl", relativity="sr", imfp="tpp2m")

# 2. Custom TPP-2M material constants for an arbitrary compound
calc_custom = taris.Calculator(
    xc="hl",
    imfp="tpp2m",
    imfp_params={"rho_g_cm3": 7.87, "n_valence": 8.0, "molar_mass": 55.845, "band_gap_ev": 0.0},
)

# 3. Direct scalar, array, or callable lambda(E) in Angstrom
calc_fn = taris.Calculator(xc="dirac_hara_real", imfp=lambda e: 3.0 + 0.015 * e)
```

For any target $\lambda(E)$, Taris inverts $\lambda(E) = (2\,\mathrm{Im}\,k_{\mathrm{eff}})^{-1}$ cleanly to obtain $\mathrm{Im}\,V_0(E)$ without shifting $\mathrm{Re}\,V_0(E)$.
