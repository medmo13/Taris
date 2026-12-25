# Taris v0.1.7 — Round 2 Cross-Audit Reconciliation & Drop-In Verified LaTeX Formalism (`r2_theory_crosscheck.md`)

- **Author:** `theory-auditor` (Round 2)
- **Cross-Checked Reports:** `r1_theory.md` (`#99`), `r1_code.md` (`#102`), `r1_hostile_review.md` (`#95`), `r1_repro.md` (`#103`), `r2_prose_guide.md` (`#106`), and `r2_refs_verified.bib` / `r2_cite_map.md` (`#101`)
- **Notation & Macro Authority:** `/home/mohammed/Desktop/REAL-WORK/00000000000MST/MST_UNIFIED_CANON.md` and `mst_notation.sty` (grounded in D. Sébilleau, K. Hatada, and H. Ebert, Eds., *Multiple Scattering Theory for Spectroscopies*, Springer Proc. Phys. **204**, 2018)
- **Exclusive Scope:** Verified cross-audit reconciliation (`Section 1`) + exact, drop-in, compile-ready LaTeX replacements for:
  1. Complete `paper/pub1_cpc/s2_theory.tex` (`Section 2` — 0 `SciSlop` L1–L5 issues, 0 unreferenced labels, 0 reference-code bleeds, full `mst_notation.sty` compliance)
  2. Mathematical & physical patches for `paper/pub1_cpc/s3_architecture.tex` (`Section 3`)
  3. Analytical & physical patches for `paper/pub1_cpc/s4_validation.tex` (`Section 4`)
  4. Complete preamble + Sections `S1`, `S2` (Algorithms 1–6), and `S3` (Tier-0 Analytical & MMS Oracles) for `paper/pub1_cpc/supp.tex` (`Section 5`)

---

## 1. Round 1 Cross-Audit Reconciliation (`#99` $\times$ `#102` $\times$ `#95`)

Every mathematical, algorithmic, and physical finding across `r1_theory.md` (`#99`), `r1_code.md` (`#102`), and `r1_hostile_review.md` (`#95`) was cross-verified directly against `src/`, `python/`, `benchmarks/`, and upstream `phagen_scf_2.2_dp.f`. Table 1 records the exact resolution and code-to-LaTeX synchronization contract (already communicated to `@code-auditor` in `#105`).

| Item | Cross-Audit IDs | Verified Physics / Code Resolution | Drop-In LaTeX Target |
| :--- | :--- | :--- | :--- |
| **1. KKR free propagator $\Gz(E)$ & $t_\kappa^{\mathrm{FS}}$ gauge** | `#99 TH-CRIT-01`, `#96 CRIT-05`, `MST_UNIFIED_CANON.md` §3.3 | Two-center expansion of $G_0^+(\rvec,\rvec';E) = -\ee^{\ii k|\rvec-\rvec'|}/(4\pi|\rvec-\rvec'|)$ requires **both** factor $k$ and **conjugated** $Y_{L''}^*(\uvect{R}_{ij})$ when paired with $\mathcal{C}_{LL'}^{L''} = \int Y_L^* Y_{L'} Y_{L''}\,\dd\Omega = G(L' L'' \mid L)$ (verified to $3.6\times 10^{-15}$). Then $[\Gz^{ij}]_{LL'}$ has dimension $a_0^{-1}$ and pairs consistently with Faulkner--Stocks $t_\kappa^{\mathrm{FS}} = -t_\kappa / k$ ($a_0$, `export_korringa(..., t_convention="kkr")`). | `s2_theory.tex` `Eq. (eq:kkr_G0)`, `Eq. (eq:tau_resolvent)`, `Eq. (eq:t_matrix_def)` |
| **2. PED cross section without illegal $\taumat^*$ conjugation** | `#99 TH-CRIT-02`, `MST_UNIFIED_CANON.md` §3.4 | Direct outgoing Green's-function derivation (valid for non-Hermitian complex optical $\Veff$) yields $\frac{\dd\sigma}{\dd\uvect{k}} = 4\pi\alphaFS\hbar\omega_q k_1 \sum_{m_c,\sigma_c}\bigl|\sum_{L_0} M_{L_c\sigma_c;L_0}\sum_{j,L_j}[(\Ie-\Gz\Tm)^{-1}]_{0L_0;jL_j}\ii^{-\ell_j}Y_{L_j}^*(\uvect{k})\ee^{-\ii k_1\uvect{k}\cdot\Rvec_{j0} - k_2 d_{\mathrm{esc},j}(\uvect{k})}\bigr|^2$ where $[(\Ie-\Gz\Tm)^{-1}]_{0L_0;jL_j} = [t_{\ell_0}^{\mathrm{FS},(0)}]^{-1}\tau_{L_0 L_j}^{0j}$. Zero conjugation of $\taumat(E)$, constructive $\theta_j = 0^\circ$ forward-focusing phase $\ee^{+\ii k_1 R_{j0}(1-\cos\theta_j)}$ (verified to $2.8\times 10^{-17}$), exact isolated-atom $V\to 0$ limit, and 16-digit agreement with Bethe--Salpeter/Stobbe hydrogen photoionization ($6.304318\times 10^{-18}\;\mathrm{cm}^2$). | `s2_theory.tex` `Eq. (eq:ped_cross)` |
| **3. Radial integral units $a_0^{5/2}, a_0^{7/2}$ & continuum normalization** | `#99 TH-CRIT-03`, `korringa.py:18,134` | Bound spinors satisfy $\int_0^\infty (P_c^2+Q_c^2)\,\dd r = 1 \implies [P_c] = a_0^{-1/2}$; continuum spinors satisfy Eq. `(S3)` $P_\kappa(\Rmt)/\Rmt = j_\ell(k\Rmt) + \ii t_\kappa h_\ell^{(1)}(k\Rmt) \implies [P_\kappa] = a_0^1$ (`continuum.cpp:1502`, **not** energy-normalized $\pi^{-1/2}k^{1/2}$). Hence $[R^{(1)}] = a_0^{5/2}$ and $[R^{(2)}] = a_0^{7/2}$ (matching Stobbe $[|R^{(1)}|^2] = a_0^5$ in `run_tier0_analytical_oracles.py:273`). Update `korringa.py` (`"Bohr^(5/2)"`, `"Bohr^(7/2)"`). | `s2_theory.tex` `Eq. (eq:rad_integrals)`, `s3_architecture.tex`, `supp.tex` Table S1 & `Eq. (eq:si_korringa_norm)` |
| **4. True Norman electron-neutrality radii & removed `"voronoi"` $\Rmt$ claim** | `#99 TH-CRIT-04`, `#102 CRIT-01`, `MST_UNIFIED_CANON.md` §3.5 | Upstream `phagen_scf_2.2_dp.f:3270-3334` (`STDCRM`) integrates overlapped prototype radial charge density $\int_0^{\Rnorm^{(p)}} \rho_{\mathrm{rad,tot},p}(r)\,\dd r = Z_p$ ($Z_p > 0$) and sets $\Rmt^{(i)} = (1+\alpha_{\mathrm{ov},i})\min_{j\neq i, Z_j>0} d_{ij}\,\Rnorm^{(\pi(i))}/(\Rnorm^{(\pi(i))}+\Rnorm^{(\pi(j))})$, preserving $<10^{-14}$ $\mathrm{SO}(3)$/permutation invariance and zero overlap at $\alpha_{\mathrm{ov}}=0$. Unimplemented Voronoi $\Rmt$ mode removed from prose/Table 1 (Voronoi is used strictly for $Z=0$ empty-sphere site candidates). | `s2_theory.tex` `Eq. (eq:norman_rmt)`, `s3_architecture.tex` Table 1, `supp.tex` Alg. 2 |
| **5. Koelling--Harmon SR exterior mass $M_{\mathrm{ext}}(\Vzero)$ matching** | `#99 TH-CRIT-05` | All 3 SR matching points (`continuum.cpp:278,1373`, `taris_gpu.cu:1516`) must evaluate $L_\ell(\Rmt^+) = 2 M_{\mathrm{ext}}(\Vzero)\Phi_\ell(\Rmt)/P_\ell(\Rmt)$ with $M_{\mathrm{ext}}(\Vzero) = 1 + \frac{\alphaFS^2}{4}(E - \Vzero)$ instead of interior $M_{\mathrm{in}}(V(\Rmt^-))$, restoring exact $\ell=0$ equivalence between SR and Dirac $\kappa=-1$ (`< 10^{-13}`). | `s2_theory.tex` §2.4, `supp.tex` `Eq. (eq:si_kh_log)` & Alg. 3 |
| **6. Interstitial Fermi reference $E_{\mathrm{F,tr}}$ & positive Snell $\Vzero^{\mathrm{Snell}}$** | `#99 TH-CRIT-06` | Upstream `phagen_scf_2.2_dp.f:10025-10031` computes `eftr = vcint + kf**2 - 2.16*kf/pi` from pure Coulomb `vcint` (`vcon_raw`). Because `muffintin.cpp:1340` defines `v_cons_ry = vcon_raw + vx_int_re`, adding `kf*(kf - 2.16/pi)` double-subtracted exchange (`~7.3 eV` on Cu). Exact formula: $E_{\mathrm{F,tr}} = V_{\mathrm{C}}^{\mathrm{int}} + (k_{\mathrm{F}}^{\mathrm{int}})^2 - \frac{3\alpha_{\mathrm{X}\alpha}}{\pi}k_{\mathrm{F}}^{\mathrm{int}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ (`+7.3..+9.4 eV` Snell inner potential on Cu). | `supp.tex` §S1.1, §S1.4 & Alg. 2 |
| **7. Spin--orbit radial integrals & `MsSpec` (`PHAGEN`) Table S1 conjugation** | `#99 TH-CRIT-07`, `#102 CRIT-02/03`, `#102 MIN-04` | **(a)** Keep `np.conj(tm.k_eff)` and `np.conj(tm.table[ie][ip].t)` in `calculator.py:113,118` (**do not** negate `-tm.t_all`: `phagen_scf_2.2_dp.f:15065` defines `stmat = exp(-i*delta)*sin(delta) = conj(t_l^{Taris})` in the $\ee^{-\ii k^* r}$ convention!). Fix `ipot = 0` (real) / `1` (complex). **(b)** Fix `supp.tex` Table S1 to list $\ee^{-\ii k^* r}$ and $t_\ell^* = (\re\,t_\ell, -\im\,t_\ell)$ for `MsSpec (PHAGEN)`. **(c)** Fix `radial_integrals.cpp:231` so $np_{1/2}\to\varepsilon s_{1/2}$ (`l_target == 0`, $\kappa_f=-1$) uses `ch.p_plus`/`ch.q_plus` instead of returning `0`, and use neutral ground-state initial core spinors (Final-State Rule). | `s2_theory.tex` `Eq. (eq:rad_integrals)`, `s4_validation.tex`, `supp.tex` Table S1 |
| **8. Dirac--Sommerfeld $1s_{1/2}$ formula in Rydberg units** | `#99 TH-MAJ-01` | Under Rydberg $c = 2/\alphaFS$ (`supp.tex:51`), $2c^2 = 8/\alphaFS^2$ was off by $4\times$ (copied from Hartree $c_{\mathrm{Ha}} = 1/\alphaFS$ in `run_tier0_analytical_oracles.py:224`). Exact Rydberg formula: $E_{1s_{1/2}}^{\mathrm{Dirac}} = \frac{2}{\alphaFS^2}\bigl[\sqrt{1 - (Z\alphaFS)^2} - 1\bigr] = \tfrac{1}{2}c^2\bigl[\sqrt{1-(Z\alphaFS)^2}-1\bigr]\;\mathrm{Ry}$. | `supp.tex` §S3 Oracle 3 `Eq. (eq:si_sommerfeld)` |
| **9. Honest RK4 spinor rescaling (`hypot` / `max` vs `ldexp`)** | `#95 C5.1`, `#102 CRIT-08`, `#99 TH-MAJ-07` | v0.1.7 C++/CUDA rescales $(P_\kappa, Q_\kappa)$ by $1/\|\vect{y}_\kappa\|$ when magnitude exceeds $10^{80}$ (`FP64`) or $10^{10}$ (`FP32`) (`continuum.cpp:241,867`, `taris_gpu.cu:1487`), not $2^{\pm 64}$. Below we provide honest norm-rescaling prose/Alg. 3 **plus** a 1-line switch if `@code-auditor` upgrades `CRIT-08` to `std::ldexp(..., -64)`. | `s3_architecture.tex` §3.1, `supp.tex` Alg. 3 |
| **10. Honest centrifugal promotion ($\ell \ge 14$, `mixed`/`tensor_fp16` only)** | `#95 C5.4`, `#102 MAJ-01`, `#99 TH-MAJ-08` | Code promotes $\ell \ge 14$ ($\ell \in [0,13]$ in `FP32`, $\ell \ge 14$ in `FP64`) **only** in `mixed` and `tensor_fp16` modes (`taris_gpu.cu:2838,3032,3041`); pure `fp32` integrates all $\ell$ in `FP32`. | `s3_architecture.tex` §3.3, `supp.tex` Alg. 4 |
| **11. Single exact `max_unitarity_err` optical-theorem formula** | `#95 M7`, `#96 CRIT-03`, `#102 MAJ-03`, `#99 TH-MAJ-08` | Both `continuum.cpp:1825-1834` and `taris_gpu.cu:3180-3189` compute $\varepsilon_{\mathrm{unit}} = \max_{e,p,\kappa}|\im\,t_\kappa - |t_\kappa|^2| = \tfrac{1}{4}\max|1-|S_\kappa|^2|$ (real potential) and $\max_{e,p,\kappa}\max(0, |t_\kappa|^2 - \im\,t_\kappa) = \tfrac{1}{4}\max\max(0, |S_\kappa|^2 - 1)$ (absorptive potential). | `s3_architecture.tex` §3.3, `supp.tex` Alg. 4 |
| **12. Honest Mattheiss GEMM ($\mat{W}\mat{B}$ 6-pt CPU vs $\mat{B}_{\mathrm{gpu}}\mat{W}_{\mathrm{gpu}}$ 4-pt GPU)** | `#95 C5.2`, `#102 MAJ-02`, `#99 TH-MAJ-05` | CPU (`muffintin.cpp:1148-1267`): $\mat{C} = \mat{W}\mat{B}$ with 6-point quintic Lagrange weights $\mat{W} \in \mathbb{R}^{N_g \times M}$ ($M=192$) and Löwdin response basis $\mat{B} \in \mathbb{R}^{M \times 2N_r}$ (stacked $[V_{\mathrm{C}}, \rho_{\mathrm{rad}}]$), falling back to direct accumulation when $N_g < 8$ or $N_{\mathrm{smooth}} < 256$. GPU (`taris_gpu.cu:2218-2368`): transposed $\mat{C}^{\mathsf{T}} = \mat{B}_{\mathrm{gpu}}\mat{W}_{\mathrm{gpu}}$ ($\mat{B}_{\mathrm{gpu}} \in \mathbb{R}^{2N_r \times M}$, $\mat{W}_{\mathrm{gpu}} \in \mathbb{R}^{M \times N_g}$) with 4-point cubic Lagrange weights ($M \in [128, 448]$). | `s2_theory.tex` `Eq. (eq:perturbation_split)`, `s3_architecture.tex` §3.3, `supp.tex` Alg. 2 |
| **13. Honest empirical IMFP (`tpp2m` / custom $\lambda(E)$) uniform $-\Sigma_{\mathrm{im}}$ & non-KK behavior** | `#99 TH-MAJ-02/04`, `#102 MAJ-06` | Local HL wavevector in `exchange_corr.cpp:323` is $k(r) = \sqrt{E_{\mathrm{kin}} + k_{\mathrm{F}}^2(r)}$; empirical IMFP inversion (`continuum.cpp:1244,1632`) uses $\varepsilon = E_{\mathrm{ext}} + E_{\mathrm{F,tr}} - \re\,\Vzero - \ii\Sigma_{\mathrm{im}}$ (closed-form NR; 6 Newton steps SR/SO) and replaces $\im\,\Sigma_{\mathrm{xc}}(r; E)$ with spatially uniform $-\Sigma_{\mathrm{im}}(E)$ across $[0, \Rmt]$ without Kramers--Kronig modification of $\re\,\Sigma_{\mathrm{xc}}$. | `s2_theory.tex` §2.3, `supp.tex` `Eq. (eq:si_imfp_inv)` & Alg. 5 |
| **14. Exact 3D $L^2$ muffin-tin functional $E_{\mathrm{MT}}$ & Mode-A 4-term loss** | `#99 TH-MAJ-06`, `#102 MAJ-06`, `#95 C4` | Explicit definition of $E_{\mathrm{MT}}$ (`optimize.py:85-199`) over deterministic 3D Halton points in $\Omega_{\mathrm{eval}} = \{\rvec \in B(\rvec_{\mathrm{c}}, R_{\mathrm{core}}) : |\rvec-\Rvec_i| \ge 0.45\,\Rmt^{(i)}\ \forall Z_i>0\}$, plus exact 3-parameter Mode-A composite objective $\mathcal{L}_{\mathrm{A}}(\bm{\theta}_{\mathrm{A}})$ vs 4-parameter Mode-B with out-of-sample split-energy & $N_{\mathrm{ES}}=0$ controls. | `s2_theory.tex` `Eq. (eq:emt_functional)`, `s3_architecture.tex` §3.4, `supp.tex` Alg. 6 |

---

## 2. Complete Drop-In Replacement for `paper/pub1_cpc/s2_theory.tex`

*(Requires `\usepackage{mst_notation}` in `main.tex` as configured in `r2_prose_guide.md` §1. Verified properties: zero external reference-code names (`SciSlop` L4 = 0), zero bullet lists/theorem boxes, zero hype/API flags (`SciSlop` L1 = 0), all 12 equation labels explicitly referenced in prose (`SciSlop` L5 = 0), and all citations drawn strictly from `r2_refs_verified.bib`.)*

```latex
\section{Theoretical formulation}\label{sec:theory}

\subsection{Multiple-scattering formalism and observable dependence}

We work in atomic Rydberg units ($\hbar = 2m_e = 1$, $e^2 = 2$, energies in $\mathrm{Ry}$, lengths in $a_0$, speed of light $c = 2/\alphaFS$ with fine-structure constant $\alphaFS \approx 1/137.036$) unless explicitly noted in electron volts or \aa{}ngstr\"oms. An excited electron of external kinetic energy $E_{\mathrm{ext}}$ propagates inside an effective complex optical potential $\Veff(\rvec; E) = V_{\mathrm{C}}(\rvec) + \Sigma_{\mathrm{xc}}(\rvec; E)$ at total internal energy $E = E_{\mathrm{ext}} + E_{\mathrm{F,tr}}$, where $E_{\mathrm{F,tr}}$ denotes the interstitial Fermi reference level. Partitioning space into non-overlapping atomic (and optional interstitial empty-sphere) muffin-tin cells of radii $\Rmt^{(i)}$ centered at positions $\Rvec_i$ ($i=1,\dots,\Nat$) embedded in a uniform complex interstitial potential $\Vzero(E)$~\cite{Mattheiss1964,NatoliSebilleau2018} gives
\begin{equation}
  \Veff(\rvec; E) = \Vzero(E) + \sum_{i=1}^{\Nat} v_i\bigl(\rvec - \Rvec_i; E\bigr),
  \label{eq:cell_partition}
\end{equation}
where each localized cell potential $v_i(\rvec; E)$ vanishes for $|\rvec| > \Rmt^{(i)}$. Defining the complex interstitial wavevector $k(E) = k_1 + \ii k_2$ ($k_2 \ge 0$) by $k^2 = (E - \Vzero)\bigl[1 + \tfrac{1}{4}\alphaFS^2(E - \Vzero)\bigr]$ in relativistic kinematics (reducing to $k = \sqrt{E - \Vzero}$ in the non-relativistic limit $\alphaFS \to 0$), the Lippmann--Schwinger equation separates intra-atomic wave mechanics from interatomic propagation through the block-diagonal single-site scattering matrix $\Tm(E) = \bigoplus_{i=1}^{\Nat} \Tm_i(E)$ and the free-electron Korringa--Kohn--Rostoker (KKR) real-space structure-constant matrix $\Gz(E)$~\cite{Korringa1947,KohnRostoker1954,FaulknerStocks1980,Rehr2000,Sebilleau2018}. In the complex spherical-harmonic basis $|i L\rangle$ with Condon--Shortley multi-index $L = (\ell, m)$, $[\Gz^{ii}(E)]_{LL'} = 0$ and the off-site propagator block between sites $i \neq j$ separated by $\Rvec_{ij} = \Rvec_i - \Rvec_j$ reads
\begin{equation}
  \bigl[\Gz^{ij}(E)\bigr]_{LL'} = -4\pi\ii k(E) \sum_{L''} \ii^{\ell - \ell' + \ell''}\, \mathcal{C}_{LL'}^{L''}\, h_{\ell''}^{(1)}\!\bigl(k(E) R_{ij}\bigr)\, Y_{L''}^*(\uvect{R}_{ij}),
  \label{eq:kkr_G0}
\end{equation}
where $h_\ell^{(1)} = j_\ell + \ii y_\ell$ is the spherical Hankel function of the first kind and $\mathcal{C}_{LL'}^{L''} = \int Y_L^*(\uvect{r})\, Y_{L'}(\uvect{r})\, Y_{L''}(\uvect{r})\,\dd\Omega = G(L' L'' \mid L)$ is the Gaunt angular integral (nonzero only for $m'' = m - m'$, $|\ell - \ell'| \le \ell'' \le \ell + \ell'$, and $\ell + \ell' + \ell''$ even, preserving $\mathrm{SO}(3)$ azimuthal conservation). All-order interatomic multiple scattering is governed by the cluster scattering-path operator $\taumat(E)$ satisfying
\begin{equation}
  \taumat(E) = \bigl[\Tm(E)^{-1} - \Gz(E)\bigr]^{-1}
             = \bigl[\Ie - \Tm(E)\Gz(E)\bigr]^{-1} \Tm(E)
             = \sum_{n=0}^{\infty} \bigl[\Tm(E)\Gz(E)\bigr]^n \Tm(E),
  \label{eq:tau_resolvent}
\end{equation}
where the Neumann--Watson series on the right converges whenever the spectral radius satisfies $\rho\bigl(\Tm(E)\Gz(E)\bigr) < 1$.

For core-level photoemission of photon energy $\hbar\omega_q$ from an initial bound state $\varphi_{n_c L_c\sigma_c}(\rvec)$ localized on absorber site $0$ into asymptotic detector direction $\uvect{k}$, analytic continuation of the outgoing cluster Green's function for a general non-Hermitian optical potential ($\im\,\Veff \le 0$, so $\taumat(E)$ obeys complex-symmetric reciprocity without complex conjugation) yields the differential photoelectron diffraction cross section~\cite{Sebilleau2018,NatoliSebilleau2018}
\begin{equation}
  \begin{aligned}
    \frac{\dd\sigma}{\dd\uvect{k}} = 4\pi\,\alphaFS\,\hbar\omega_q\, k_1 \sum_{m_c,\sigma_c} \Biggl| &\sum_{L_0} M_{L_c\sigma_c;\,L_0}(E) \sum_{j=1}^{\Nat}\sum_{L_j} \bigl[\Tm_0(E)^{-1}\taumat^{0j}(E)\bigr]_{L_0 L_j} \\
    &\times \ii^{-\ell_j} Y_{L_j}^*(\uvect{k})\, \ee^{-\ii k_1\uvect{k}\cdot\Rvec_{j0} - k_2 d_{\mathrm{esc},j}(\uvect{k})} \Biggr|^2,
  \end{aligned}
  \label{eq:ped_cross}
\end{equation}
where $\Rvec_{j0} = \Rvec_j - \Rvec_0$, $\Tm_0(E)^{-1}\taumat^{0j}(E) = \bigl[(\Ie - \Gz(E)\Tm(E))^{-1}\bigr]^{0j}$ is the pole-free exciting-wave resolvent block (reducing to $\delta_{0j}\Ie$ in the isolated-atom limit $\Nat = 1$ and producing constructive forward-focusing phase $\ee^{+\ii k_1 R_{j0}(1 - \cos\theta_j)}$ along $\uvect{k} \parallel \Rvec_{j0}$), and $d_{\mathrm{esc},j}(\uvect{k}) = \max\bigl(0, (z_{\mathrm{surf}} - z_j)/\cos\theta_k\bigr)$ is the straight-line escape path from site $j$ through the crystal surface plane $z = z_{\mathrm{surf}}$. In Eq.~\eqref{eq:ped_cross}, the atomic transition matrix element $M_{L_c\sigma_c;\,L_0}(E)$ factors into Clebsch--Gordan angular selection weights and the relativistic electric dipole ($\lambda = 1$, $\ell_0 = \ell_c \pm 1$) and electric quadrupole ($\lambda = 2$, $\ell_0 = \ell_c, \ell_c \pm 2$, $\ell_c + \ell_0 \ge 2$) radial overlap integrals between neutral ground-state core spinors $(P_{n_c\kappa_c}, Q_{n_c\kappa_c})$ and continuum radial spinors $(P_\kappa, Q_\kappa)$:
\begin{equation}
  \begin{aligned}
    R_{n_c\kappa_c;\,\kappa}^{(1)}(E) &= \int_0^{\Rmt^{(0)}} \bigl[P_{n_c\kappa_c}(r)\, P_\kappa(r; E) + Q_{n_c\kappa_c}(r)\, Q_\kappa(r; E)\bigr]\, r\, \dd r, \\
    R_{n_c\kappa_c;\,\kappa}^{(2)}(E) &= \int_0^{\Rmt^{(0)}} \bigl[P_{n_c\kappa_c}(r)\, P_\kappa(r; E) + Q_{n_c\kappa_c}(r)\, Q_\kappa(r; E)\bigr]\, r^2\, \dd r.
  \end{aligned}
  \label{eq:rad_integrals}
\end{equation}
With bound core spinors normalized to $\int_0^\infty (P_{n_c\kappa_c}^2 + Q_{n_c\kappa_c}^2)\,\dd r = 1$ ($[P_{n_c\kappa_c}] = a_0^{-1/2}$) and regular continuum spinors matched at $r = \Rmt^{(0)}$ via $P_\kappa(\Rmt^{(0)}; E)/\Rmt^{(0)} = j_{\ell_0}(k\Rmt^{(0)}) + \ii t_\kappa(E) h_{\ell_0}^{(1)}(k\Rmt^{(0)})$ ($[P_\kappa] = a_0$, carrying the single-site phase factor $\ee^{\ii\delta_\kappa}$), the radial integrals of Eq.~\eqref{eq:rad_integrals} have dimensions $a_0^{5/2}$ and $a_0^{7/2}$, respectively, and reduce smoothly to $\int_0^{\Rmt^{(0)}} P_{n_c\ell_c}(r) P_{\ell_0}(r; E)\, r^\lambda\,\dd r$ as $Q \to 0$. Equations~\eqref{eq:cell_partition}, \eqref{eq:tau_resolvent}, \eqref{eq:ped_cross}, and \eqref{eq:rad_integrals} isolate the exact set of single-site dynamical quantities required by any downstream cluster multiple-scattering solver: site matrices $\Tm_i(E)$, interstitial baseline $\Vzero(E)$, and radial transition amplitudes $R_{n_c\kappa_c;\,\kappa}^{(1,2)}(E)$ in a consistent spherical-wave gauge.

\subsection{Non-self-consistent Mattheiss potential, Norman radii, and core--environment splitting}

Following the non-self-consistent overlapping-atom prescription of Mattheiss~\cite{Mattheiss1964,NatoliSebilleau2018}, isolated atomic radial charge densities $\rho_{\mathrm{rad},j}(r) = 4\pi r^2 \varrho_{\mathrm{at},j}(r)$ and electrostatic potentials $V_{\mathrm{at},j}^{\mathrm{C}}(r)$ are solved self-consistently within the relativistic Dirac--Fock--Slater approximation ($Z = 1\text{--}103$)~\cite{Slater1972,Desclaux1975,Ankudinov1996}. Around each cluster site $i$, neighbor tails at interatomic distances $d_{ij} = |\Rvec_i - \Rvec_j|$ are projected onto their spherically symmetric $\ell = 0$ component via L\"owdin's alpha-expansion~\cite{Lowdin1956}:
\begin{equation}
  \alpha_0[f](r, d_{ij}) = \frac{1}{2 r d_{ij}} \int_{|r - d_{ij}|}^{r + d_{ij}} \xi\, f(\xi)\, \dd\xi,
  \label{eq:lowdin_alpha0}
\end{equation}
accumulating both the overlapped electrostatic potential $V_i^{\mathrm{C}}(r)$ and the total spherically averaged radial electron density $\rho_{\mathrm{rad,tot},i}(r)$. From $\rho_{\mathrm{rad,tot},i}(r)$, atomic sphere radii $\Rmt^{(i)}$ follow either scaled half-nearest-neighbor touching spheres or the Norman electron-neutrality prescription~\cite{Norman1976,Zabinsky1995,NatoliSebilleau2018}, which determines each atomic neutrality radius $\Rnorm^{(i)}$ ($Z_i > 0$) and ratio-scaled muffin-tin radius $\Rmt^{(i)}$ from
\begin{equation}
  \int_0^{\Rnorm^{(i)}} \rho_{\mathrm{rad,tot},i}(r)\, \dd r = Z_i, \qquad
  \Rmt^{(i)} = (1 + \alpha_{\mathrm{at}})\,\min_{\substack{j \neq i \\ Z_j > 0}}\!\left[\, d_{ij}\,\frac{\Rnorm^{(i)}}{\Rnorm^{(i)} + \Rnorm^{(j)}} \,\right],
  \label{eq:norman_rmt}
\end{equation}
assigning unequal cation and anion radii in heteroatomic compounds while preserving strict three-dimensional rotational and site-permutation invariance. Averaging $V_i^{\mathrm{C}}(r)$ and $\rho_{\mathrm{rad,tot},i}(r)$ across the interstitial shell $[\Rmt^{(i)}, \Rws^{(i)}]$ weighted by prototype multiplicity defines the mean interstitial Coulomb level $V_{\mathrm{C}}^{\mathrm{int}}$, interstitial electron density $\varrho_{\mathrm{int}}$ (Wigner--Seitz parameter $r_s^{\mathrm{int}} = [3/(4\pi\varrho_{\mathrm{int}})]^{1/3}$ and Fermi wavevector $k_{\mathrm{F}}^{\mathrm{int}} = (3\pi^2\varrho_{\mathrm{int}})^{1/3}$), static muffin-tin zero $V_{\mathrm{MT,0}} = V_{\mathrm{C}}^{\mathrm{int}} - (3\alpha_{\mathrm{X}\alpha}/\pi)k_{\mathrm{F}}^{\mathrm{int}}$, and Fermi reference $E_{\mathrm{F,tr}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ ($\tfrac{1}{2}V_{\mathrm{MT,0}}$ in the pure static $X\alpha$ model)~\cite{NatoliSebilleau2018}.

To isolate the singular $-2Z_i/r$ nuclear attraction from smooth interatomic tail variations prior to numerical evaluation, the overlapped Coulomb and radial-density arrays across $N_g$ inequivalent prototypes sharing a radial mesh $\{r_p\}_{p=1}^{N_r}$ are decomposed as
\begin{equation}
  \mat{V}_{\mathrm{C}} = \mat{V}_{\mathrm{at}} + \Delta\mat{V}_{\mathrm{env}}, \qquad
  \bigl[\Delta\mat{V}_{\mathrm{env}},\, \Delta\bm{\rho}_{\mathrm{env}}\bigr] = \mat{W}\,\mat{B},
  \label{eq:perturbation_split}
\end{equation}
where $\mat{V}_{\mathrm{at}}$ retains the double-precision isolated-atom nuclear cusps, $\mat{B} \in \mathbb{R}^{M \times 2N_r}$ tabulates L\"owdin-averaged neighbor Coulomb and density profiles via Eq.~\eqref{eq:lowdin_alpha0} across $M$ logarithmic distance nodes per neighbor species, and $\mat{W} \in \mathbb{R}^{N_g \times M}$ accumulates polynomial Lagrange interpolation weights over smooth pair distances (evaluated as $\mat{W}\mat{B}$ with six-point quintic weights on CPU when $N_g \ge 8$, or in transposed column-oriented form $\mat{B}^{\mathsf{T}}\mat{W}^{\mathsf{T}}$ with four-point cubic weights on GPU). Because $|\Delta V_{\mathrm{env},i}(r_p)|$ remains bounded and free of $1/r$ singularities across $[r_0, \Rws^{(i)}]$, Eq.~\eqref{eq:perturbation_split} confines dynamic-range sensitivity to $\mat{V}_{\mathrm{at}}$ while casting multi-site environmental superposition into a dense matrix product.

For open covalent crystals such as diamond and zincblende, nuclear muffin-tin spheres leave over $60\%$ of the cluster volume in the flat interstitial region. Inserting zero-nuclear-charge ($Z = 0$) empty spheres~\cite{Keller1971,Andersen1975,Jarlborg1979,Glotzel1980} into bounded Voronoi interstitial voids captures local neighbor-tail variations through Eq.~\eqref{eq:lowdin_alpha0} (sized against Pass-1 atomic radii from Eq.~\eqref{eq:norman_rmt} with independent overlap factor $\alpha_{\mathrm{ES}}$) and reduces the three-dimensional root-mean-square muffin-tin potential error
\begin{equation}
  E_{\mathrm{MT}} = \left( \frac{1}{|\Omega_{\mathrm{eval}}|} \int_{\Omega_{\mathrm{eval}}} \bigl| V_{\mathrm{MT}}^{\mathrm{stat}}(\rvec) - V_{\mathrm{true}}^{\mathrm{stat}}(\rvec) \bigr|^2 \, \dd^3 r \right)^{1/2},
  \label{eq:emt_functional}
\end{equation}
where $V_{\mathrm{true}}^{\mathrm{stat}}(\rvec) = \sum_{j: Z_j > 0} V_{\mathrm{at},j}^{\mathrm{C}}(|\rvec - \Rvec_j|) + V_{\mathrm{X}\alpha}\!\bigl(\sum_{j: Z_j > 0}\varrho_{\mathrm{at},j}(|\rvec - \Rvec_j|)\bigr)$ is the unapproximated three-dimensional overlapped static potential, $V_{\mathrm{MT}}^{\mathrm{stat}}(\rvec)$ is its cell-partitioned muffin-tin approximation ($V_{\mathrm{MT,0}}$ outside all spheres), and the evaluation domain $\Omega_{\mathrm{eval}}$ spans all points inside the outer cluster ball $B(\rvec_{\mathrm{c}}, R_{\mathrm{core}})$ satisfying $|\rvec - \Rvec_i| \ge 0.45\,\Rmt^{(i)}$ for every nuclear site $Z_i > 0$. Because $E_{\mathrm{MT}}$ in Eq.~\eqref{eq:emt_functional} depends solely on static overlapped potentials and sphere geometry, it provides a data-free figure of merit for interstitial empty-sphere placement. Continuous fractional core-hole occupancy $q_{\mathrm{ch}} \in [0, 1]$ on the absorber interpolates between the neutral ground state ($q_{\mathrm{ch}} = 0$), the Slater transition state ($q_{\mathrm{ch}} = 0.5$)~\cite{Slater1972}, and full core-hole screening ($q_{\mathrm{ch}} = 1$), complemented by an optional inner-potential offset $\Delta\Vzero$, many-body amplitude factor $S_0^2$, and real-phase projection ($\im\,\Sigma_{\mathrm{xc}} = 0$).

\subsection{Excited-state optical self-energy and inelastic damping}

At kinetic energies above a few electron volts, static ground-state exchange omits dynamical polarization screening and inelastic electron-hole and plasmon losses. Incorporating an energy-dependent local self-energy $\Sigma_{\mathrm{xc}}(\rvec; E) = \re\,\Sigma_{\mathrm{xc}} + \ii\,\im\,\Sigma_{\mathrm{xc}}$ ($\im\,\Sigma_{\mathrm{xc}} \le 0$) transforms the cluster potential into an absorptive optical medium~\cite{Lee1977,MustreDeLeon1991,Natoli2003}. Five local models are supported: static Slater $X\alpha$ exchange~\cite{Slater1972}, real momentum-dependent Dirac--Hara exchange~\cite{Hara1967}, complex Dirac--Hara (pairing Dirac--Hara real exchange with plasmon-pole absorption), real Hedin--Lundqvist, and the complex single-plasmon-pole GW optical potential of Hedin and Lundqvist~\cite{Hedin1969,Lee1977,Natoli2003},
\begin{equation}
  \Sigma_{\mathrm{HL}}\bigl(k(r), r_s(r)\bigr) = \Sigma_{\mathrm{HL}}^{\mathrm{HF}}\bigl(k(r), r_s(r)\bigr) + \Sigma_{\mathrm{HL}}^{\mathrm{corr}}\bigl(k(r), r_s(r)\bigr),
  \label{eq:hl_sigma}
\end{equation}
evaluated at the local Wigner--Seitz radius $r_s(r) = [3/(4\pi\varrho_{\mathrm{tot},i}(r))]^{1/3}$ and local Fermi-sea wavevector $k(r) = \sqrt{E_{\mathrm{ext}} + k_{\mathrm{F}}^2(r)}$ with $k_{\mathrm{F}}(r) = (9\pi/4)^{1/3}/r_s(r)$, so that at fixed external energy $E_{\mathrm{ext}}$ the dispersive shift $\re\,\Sigma_{\mathrm{HL}}$ is a pure one-dimensional function of $r_s(r)$ amenable to piecewise Chebyshev interpolation across prototypes.

Because the homogeneous single-plasmon-pole self-energy of Eq.~\eqref{eq:hl_sigma} evaluated at the interstitial valence density $\varrho_{\mathrm{int}}$ turns on sharply at the single-plasmon threshold $\omega_p = \sqrt{3/(r_s^{\mathrm{int}})^3}$ and neglects semi-core interband excitations, it predicts smaller $|\im\,\Sigma_{\mathrm{HL}}|$---and thus longer inelastic mean free paths $\imfp(E) = (2 k_2)^{-1}$---above $200\;\mathrm{eV}$ than multi-pole dielectric models~\cite{Kas2007} or empirical optical-loss correlations such as TPP-2M~\cite{Tanuma1991a,Tanuma1991b,Tanuma1994,Tanuma2011}. When an empirical $\imfp(E)$ curve is prescribed ($E_{\mathrm{ext}} \ge 50\;\mathrm{eV}$ for TPP-2M), the solver retains $\re\,\Sigma_{\mathrm{xc}}(r; E)$ and $\re\,\Vzero(E)$ from the chosen exchange--correlation functional while replacing the absorptive part across $r \in [0, \Rmt^{(i)}]$ and in the interstitial baseline with the spatially uniform constant $-\Sigma_{\mathrm{im}}(E) \le 0$ satisfying $\im\,k(E) = [2\imfp(E)]^{-1}$ exactly. This hybrid prescription reproduces empirical attenuation lengths without shifting $\re\,\Vzero(E)$, though decoupling $\Sigma_{\mathrm{im}}(E)$ from $\re\,\Sigma_{\mathrm{xc}}(E)$ sacrifices strict Kramers--Kronig analyticity. Physically, $\imfp(E)$ sets the spatial horizon sampled by each technique: closed-loop X-ray absorption paths decay over an effective radius $\sim \imfp(E)$, whereas open photoelectron exit paths sample cluster radii up to $\sim 2\imfp(E)$~\cite{NatoliSebilleau2018}.

\subsection{First-order coupled relativistic radial equations and normalization gauges}

Rather than eliminating the small spinor component to form a second-order Wood--Boring equation containing numerical first and second radial derivatives of $\Veff(r; E)$~\cite{Wood1978}, we integrate the derivative-free first-order coupled $2\times 2$ radial system directly~\cite{Salvat1995,Salvat2019}. For relativistic spin--orbit quantum number $\kappa = -(\ell + 1)$ ($j = \ell + \tfrac{1}{2}$) or $\kappa = +\ell$ ($j = \ell - \tfrac{1}{2}$, $\ell \ge 1$), the reduced radial spinor $\vect{y}_\kappa(r) = \bigl[P_\kappa(r),\, Q_\kappa(r)\bigr]^{\mathsf{T}}$ satisfies in Rydberg atomic units ($c = 2/\alphaFS$)
\begin{equation}
  \frac{\dd}{\dd r}\vect{y}_\kappa(r) = \Amat_\kappa(r; E)\,\vect{y}_\kappa(r), \qquad
  \Amat_\kappa(r; E) = {\setlength{\arraycolsep}{4pt}\begin{pmatrix}
    -\dfrac{\kappa}{r} & c + \dfrac{E - \Veff(r; E)}{c} \\[8pt]
    -\dfrac{E - \Veff(r; E)}{c} & \dfrac{\kappa}{r}
  \end{pmatrix}}.
  \label{eq:dirac_first_order}
\end{equation}
Averaging spin--orbit splitting in Eq.~\eqref{eq:dirac_first_order} via the Koelling--Harmon transformation $\Phi_\ell(r) = \tfrac{1}{2}M(r)^{-1}\bigl[P_\ell'(r) - P_\ell(r)/r\bigr]$ with relativistic effective mass $M(r; E) = 1 + \tfrac{1}{4}\alphaFS^2\bigl[E - \Veff(r; E)\bigr]$~\cite{Koelling1977} yields an analogous derivative-free $2\times 2$ first-order system for $(P_\ell, \Phi_\ell)$, and taking $\alphaFS \to 0$ ($M \to 1$) recovers the exact non-relativistic radial Schr\"odinger system. At the sphere boundary $r = \Rmt^{(i)+}$ where $\Veff = \Vzero$, continuity of the radial components enforces the exterior logarithmic derivative $L_\kappa(\Rmt^{(i)+}) \equiv [P_\kappa'/P_\kappa - 1/r]_{r=\Rmt^{(i)+}}$, given by $-(\kappa+1)/\Rmt^{(i)} + c M_{\mathrm{ext}}(\Vzero)\,Q_\kappa(\Rmt^{(i)})/P_\kappa(\Rmt^{(i)})$ in full Dirac mode and by $2 M_{\mathrm{ext}}(\Vzero)\,\Phi_\ell(\Rmt^{(i)})/P_\ell(\Rmt^{(i)})$ in Koelling--Harmon mode with exterior mass $M_{\mathrm{ext}}(\Vzero) = 1 + \tfrac{1}{4}\alphaFS^2(E - \Vzero)$, guaranteeing exact machine-precision equivalence between scalar-relativistic $\ell = 0$ and Dirac $\kappa = -1$ ($s_{1/2}$) scattering. Matching $L_\kappa(\Rmt^{(i)+})$ to spherical Bessel and Neumann functions $j_\ell(k\Rmt^{(i)})$ and $y_\ell(k\Rmt^{(i)})$ yields $\tan\delta_\kappa = [k j_\ell'(k\Rmt^{(i)}) - L_\kappa j_\ell(k\Rmt^{(i)})]/[k y_\ell'(k\Rmt^{(i)}) - L_\kappa y_\ell(k\Rmt^{(i)})]$, complex partial-wave phase shifts $\delta_\kappa(E)$, and dimensionless single-site scattering amplitudes~\cite{Sebilleau2018}
\begin{equation}
  t_\kappa(E) = \frac{1}{2\ii}\bigl(\ee^{2\ii\delta_\kappa(E)} - 1\bigr) = \ee^{\ii\delta_\kappa(E)}\sin\delta_\kappa(E) = \frac{\tan\delta_\kappa(E)}{1 - \ii\tan\delta_\kappa(E)}.
  \label{eq:t_matrix_def}
\end{equation}

To prevent gauge mismatches when coupling single-site outputs to external cluster solvers, three standard $t$-matrix normalizations must be distinguished~\cite{FaulknerStocks1980,Sebilleau2018,NatoliSebilleau2018}: (i)~the dimensionless phase-shift amplitude $t_\kappa(E)$ of Eq.~\eqref{eq:t_matrix_def} emitted natively by \Taris{} (and conjugated to $t_\kappa^*(E)$ for propagators formulated in the $\ee^{-\ii k^* r}$ wave convention); (ii)~the Faulkner--Stocks KKR scattering-length matrix $[\Tm_i(E)]_{\Lambda\Lambda'} = t_\kappa^{\mathrm{FS},(i)}(E)\,\delta_{\Lambda\Lambda'}$ with $t_\kappa^{\mathrm{FS}}(E) = -t_\kappa(E)/k(E)$ entering Eqs.~\eqref{eq:kkr_G0} and \eqref{eq:tau_resolvent} so that $\Tm(E)\Gz(E)$ is dimensionless; and (iii)~the one-state-per-Rydberg Green's-function normalization $T_\kappa^{(1/\mathrm{Ry})}(E) = +t_\kappa(E)/k(E)$, under which $-\tfrac{1}{\pi}\im\,\taumat^{00}(E)$ yields the local density of states directly. Defining the single-site $S$-matrix eigenvalue $S_\kappa(E) = 1 + 2\ii t_\kappa(E) = \ee^{2\ii\delta_\kappa(E)}$, algebraic rearrangement gives $1 - |S_\kappa(E)|^2 = 4\bigl[\im\,t_\kappa(E) - |t_\kappa(E)|^2\bigr]$. Whenever the interstitial reference wavevector $k$ is real and $\im\,v_i(r; E) \le 0$, flux conservation enforces exact unitarity $|S_\kappa(E)| = 1$ ($\im\,t_\kappa = |t_\kappa|^2$) for real potentials and Siegel-disk passivity $|S_\kappa(E)| \le 1$ ($\im\,t_\kappa \ge |t_\kappa|^2$) for absorptive potentials; in complex-$k$ Hedin--Lundqvist calculations near the plasmon threshold, a larger local plasmon energy $\omega_p(r)$ inside dense atomic cores can produce $\im\bigl[\Veff(r; E) - \Vzero(E)\bigr] > 0$ relative to the interstitial medium, permitting $|S_\kappa(E)|$ referenced to complex $k(E)$ to exceed unity at low kinetic energy.
```

---

## 3. Verified Mathematical Patches for `paper/pub1_cpc/s3_architecture.tex`

`r2_prose_guide.md` (`#106`, Section 4) already integrates our Round-1 mathematical corrections cleanly into `s3_architecture.tex`. Below are the exact equation-level verification checkpoints confirming 1-to-1 agreement with `src/` and `python/` (including the 1-line switch if `@code-auditor` upgrades `CRIT-08` to binary `ldexp` rescaling):

1. **Section 3.1 — Spinor Rescaling & Continuum Radial Normalization (`s3_architecture.tex`, paragraph 2):**
   - **Verified drop-in text (matches current `continuum.cpp:241,867` & `taris_gpu.cu:1487` norm rescaling):**
     ```latex
     During outward integration at high angular momentum and low kinetic energy, where $P_\ell(r) \propto r^{\ell+1}$ grows across many orders of magnitude inside the centrifugal barrier, $\vect{y}_\kappa$ is dynamically rescaled by its norm whenever $\max(|P_\kappa|, |Q_\kappa|)$ exceeds floating-point guard thresholds ($10^{80}$ in double precision, $10^{10}$ in single precision); the scalar prefactor cancels in the boundary logarithmic derivative at $\Rmt^{(i)}$ and is applied consistently to stored absorber radial profiles. Matching the exterior logarithmic derivative to spherical Bessel and Neumann functions $j_\ell(k\Rmt^{(i)})$ and $y_\ell(k\Rmt^{(i)})$ fixes $\delta_\kappa(E)$, $t_\kappa(E)$, and the regular scattering normalization $P_\kappa(\Rmt^{(i)}; E)/\Rmt^{(i)} = j_\ell(k\Rmt^{(i)}) + \ii t_\kappa(E) h_\ell^{(1)}(k\Rmt^{(i)})$, after which Eq.~\eqref{eq:rad_integrals} evaluates electric dipole and quadrupole integrals ($a_0^{5/2}$ and $a_0^{7/2}$) by fourth-order Gregory quadrature on the same logarithmic mesh.
     ```
   - *(1-line `[R2-SYNC]` switch **only** if `@code-auditor` commits `std::ldexp(..., -64)` / `ldexpf(..., -32)` in Round 2):* replace `"by its norm whenever ... ($10^{80}$ in double precision, $10^{10}$ in single precision)"` with `"by exact binary powers ($2^{-64}$ in double precision, $2^{-32}$ in single precision via \code{ldexp}) whenever $\max(|P_\kappa|, |Q_\kappa|)$ exceeds the guard threshold"`.

2. **Section 3.3 — Single Unified Optical-Theorem / Passivity Telemetry Formula & $\ell \ge 14$ Promotion (`s3_architecture.tex`, paragraph 2):**
   ```latex
   Under mixed-precision profiles (\code{mixed} and \code{tensor\_fp16}), channels with $\ell < 14$ integrate in single precision while centrifugal channels with $\ell \ge 14$ promote automatically to double precision (whereas pure \code{fp32} and \code{fp64} profiles execute all channels uniformly in single or double precision). Per-call telemetry records promoted channel counts, peak device memory, and the maximum optical-theorem residual
   \begin{equation}
     \varepsilon_{\mathrm{unit}} =
     \begin{cases}
       \displaystyle\max_{e,p,\kappa} \bigl|\im\,t_\kappa(E_e) - |t_\kappa(E_e)|^2\bigr| = \tfrac{1}{4}\max_{e,p,\kappa}\bigl|1 - |S_\kappa(E_e)|^2\bigr|, & \text{real potential}, \\[6pt]
       \displaystyle\max_{e,p,\kappa} \max\!\bigl(0,\, |t_\kappa(E_e)|^2 - \im\,t_\kappa(E_e)\bigr) = \tfrac{1}{4}\max_{e,p,\kappa}\max\!\bigl(0,\, |S_\kappa(E_e)|^2 - 1\bigr), & \text{absorptive potential}.
     \end{cases}
     \label{eq:unitarity_telemetry}
   \end{equation}
   ```
   *(Reference `Eq.~\eqref{eq:unitarity_telemetry}` in the next sentence or keep inline as in `r2_prose_guide.md` §4 so zero unreferenced labels exist.)*

3. **Section 3.4 — Mode-A 3-Parameter Composite Loss vs. Mode-B 4-Parameter Callback (`s3_architecture.tex`, paragraph 2):**
   - Verified exact parameter vectors from `python/taris/optimize.py:216-221, 391-400`:
     - **Mode A (`callback=None`, 3 parameters):** $\bm{\theta}_{\mathrm{A}} = (r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}})$ ($\Delta\Vzero$ is excluded because static $E_{\mathrm{MT}}$ in Eq.~\eqref{eq:emt_functional} is invariant under dynamic inner-potential shifts!), minimizing
       $$\mathcal{L}_{\mathrm{A}}(\bm{\theta}_{\mathrm{A}}) = w_{\mathrm{MT}}\frac{E_{\mathrm{MT}}}{3\;\mathrm{eV}} + w_{\mathrm{frac}}\,f_{\mathrm{void}} + w_{\mathrm{ov}}\bigl(4\bar{\alpha}_{\mathrm{ov}}\bigr)^2 + w_{\mathrm{pars}}\frac{N_{\mathrm{ES}}}{N_{\mathrm{real}}},$$
       with default weights $(w_{\mathrm{MT}}, w_{\mathrm{frac}}, w_{\mathrm{ov}}, w_{\mathrm{pars}}) = (1.0, 0.35, 0.25, 0.15)$ initialized by a deterministic 3D Halton quasi-random sequence.
     - **Mode B (`callback` supplied, 4 parameters):** $\bm{\theta}_{\mathrm{B}} = (r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}}, \Delta\Vzero)$.

---

## 4. Verified Analytical & Physical Patches for `paper/pub1_cpc/s4_validation.tex`

Apply these five exact physical/equation corrections in `s4_validation.tex` (alongside `@repro-runner`'s regenerated `numbers.tex` macros):

1. **Section 4.1 (`s4_validation.tex:15-22`, Oracle 3 & Oracle 4 analytical descriptions):**
   - Replace *"Reflectionless P\"oschl--Teller wells satisfy Levinson's theorem within `\TFourMaxDelta{}\;\mathrm{rad}` across `5--1000\;\mathrm{eV}`"* (which misstated standard integer-$n_b\pi$ Levinson's theorem for a half-line zero-energy half-bound state!) with:
     ```latex
     On the smooth half-line P\"oschl--Teller potential $V(r) = -2/[a^2\cosh^2(r/a)]$, which supports a zero-energy $s$-wave half-bound state satisfying the generalized three-dimensional half-integer Levinson relation $\delta_0(0^+) - \delta_0(\infty) = \pi/2$, fourth-order integration reproduces the exact phase shift $\delta_0(k) = \arctan[1/(ka)]$ within $\TFourMaxDelta{}\;\mathrm{rad}$ across $5\text{--}1000\;\mathrm{eV}$, while numerical L\"owdin spherical averaging matches closed-form Slater overlaps to $\TFiveRelErr{}$. Finally, halving the logarithmic step size from $h$ down to $h/32$ on an exact non-relativistic manufactured potential (Fig.~\ref{fig:analytical}c, paired with fine-grid Richardson self-convergence in scalar-relativistic and Dirac modes) confirms fourth-order spatial convergence with empirical slope $\TSixOrderNR{}$ and finest phase error $\TSixFinestErr{}\;\mathrm{rad}$.
     ```

2. **Section 4.3 (`s4_validation.tex:31, 36, 59`, experimental ARPEFS provenance & Cu $2p \to d$ XAS comparison):**
   - Swap `\cite{Despont2006,Chen1998}` $\to$ `\cite{Huff1997,Chen1998}` in both prose (`line 31`) and `Fig. 3c` caption (`line 36`), and state the exact experimental wavevector range (`k = 5.16\text{--}11.86\;\text{\AA}^{-1}`) and single consistent cluster size.
   - Replace the apples-to-oranges `16.3%` Cu $2p\to d$ XAS sentence (`line 59`, which had compared 13-atom bulk fcc Cu in `\Taris{}` against a 5-atom surface pyramid + outer Watson sphere in `\MsSpec{}`) with the post-fix geometry-matched and subshell-matched (`2p_{1/2}`, neutral ground-state initial core spinor) comparison macro from `@repro-runner`, noting explicitly that full complex-potential XAS cross sections require both regular and irregular atomic Green's-function radial integrals~\cite{NatoliSebilleau2018}.

3. **Section 4.3 & Figure 4b (`s4_validation.tex:62, 69`, Kohn--Sham $\alpha_{\mathrm{X}\alpha} = 2/3$ vs. Slater $\alpha_{\mathrm{X}\alpha} = 1$):**
   - At $r_s^{\mathrm{int}} = 2.310\;a_0$, $V_{\mathrm{X}\alpha} = -3\alpha_{\mathrm{X}\alpha}(9/(4\pi^2))^{1/3}/r_s^{\mathrm{int}}$ gives **$-7.20\;\mathrm{eV}$ for Kohn--Sham $\alpha_{\mathrm{X}\alpha} = 2/3$** (whereas full Slater $\alpha_{\mathrm{X}\alpha} = 1$ is $-10.79\;\mathrm{eV}$!). Fix both `Fig. 4b` caption (`line 62`) and prose (`line 69`):
     ```latex
     % In Fig. 4 caption (line 62):
     (b)~copper interstitial real self-energy $\re\,\Sigma_{\mathrm{xc}}(E)$ ($r_s^{\mathrm{int}} = \MNineRsInt{}\;a_0$) contrasting energy-independent Kohn--Sham $X\alpha$ ($\alpha_{\mathrm{X}\alpha} = 2/3$), pure-exchange Dirac--Hara~\cite{Hara1967}, and Hedin--Lundqvist GW plasmon-pole screening~\cite{Hedin1969};
     % In prose (line 69):
     Kohn--Sham $X\alpha$ ($\alpha_{\mathrm{X}\alpha} = 2/3$) remains constant ($-7.20\;\mathrm{eV}$), Dirac--Hara decays monotonically from $-1.39$ to $-0.04\;\mathrm{eV}$, and Hedin--Lundqvist correlation deepens the dispersive shift from $-9.38$ to $-1.20\;\mathrm{eV}$.
     ```

4. **Section 4.3 (`s4_validation.tex:75`, transparent forward + backward `FEFF6L` single-site metrics — eliminates `C6` metric switching):**
   - Report **both** $R_P$ and Pearson $r$ for **both** backscattering $|f(\pi, E)|$ and forward scattering $|f(0, E)|$, explaining the physical low-energy threshold sensitivity honestly:
     ```latex
     Over a 37-energy $\mathrm{Cu}\;1s$ scan in a 55-atom fcc cluster (Fig.~\ref{fig:physics}d), \Taris{} Norman radii ($\MTenTarRmt{}\;\text{\AA}$) closely match \FEFF{}6L~\cite{Norman1976,Zabinsky1995} ($\MTenFeffRmt{}\;\text{\AA}$), reproducing the single-site backscattering amplitude $|f(\pi, E)|$ across $22.0\text{--}1524.0\;\mathrm{eV}$ ($R_P = \MTenBwdRP{}$, $r = \MTenBwdPear{}$), including the Ramsauer--Townsend minimum near $60\;\mathrm{eV}$; in forward scattering $|f(0, E)| = k^{-1}\bigl|\sum_\ell (2\ell+1)t_\ell(E)\bigr|$, coherent high-energy agreement ($r = \MTenFwdPear{}$) is accompanied by a larger Pendry residual ($R_P = 0.7675$) driven by near-threshold ($22\;\mathrm{eV}$) interstitial $r_s^{\mathrm{int}}$ and low-$\ell$ phase-shift differences between the two non-self-consistent muffin-tin implementations.
     ```

5. **Section 4.4 (`s4_validation.tex:77-84`, honest open-lattice Mode-A vs. Mode-B & out-of-sample / $N_{\mathrm{ES}}=0$ controls — eliminates `C4`):**
   - Distinguish the true physical $E_{\mathrm{MT}}$ in $\mathrm{eV}$ (`Eq. eq:emt_functional`) from the dimensionless composite loss $\mathcal{L}_{\mathrm{A}}$, cite `\cite{Ewels2016}` (`EELSDB #21541`, `#22050`) and `\cite{XASLIB}` (`XASLIB #32`, `#265`), disclose all four tetrahedral solids under parameter-free Mode A (improving GaAs As $K$-edge XANES from $0.0919 \to 0.0536$, while worsening static non-self-consistent near-edge $R_P$/$r$ on C, Si, and ZnS due to core-hole excitonic and charge-transfer effects absent from non-self-consistent Mattheiss potentials), and present Mode B strictly as *in-sample empirical parameter calibration* alongside `@repro-runner`'s $N_{\mathrm{ES}}=0$ nuisance-fit control and held-out split-energy out-of-sample results (with zero `--` suppression on Diamond C and zero `0`-ES `Cu(111)` empty-sphere misattribution).

---

## 5. Complete Drop-In Replacement for `paper/pub1_cpc/supp.tex` (Preamble + Sections `S1`, `S2` Algorithms 1–6, and `S3` Tier-0 Oracles)

*(Replaces lines `1–308` of `paper/pub1_cpc/supp.tex` verbatim. Loads `\usepackage{mst_notation}`, fixes every equation, unit, sign, conjugation, and algorithm pseudocode discrepancy identified in `#95`, `#96`, `#99`, `#101`, `#102`, and `#103`, removes all `[!htbp]`, and uses only verified keys from `r2_refs_verified.bib`. Also remember at the bottom of `supp.tex` (`lines 530–539`) to replace the manual 4-item `thebibliography` with `\bibliographystyle{elsarticle-num}\bibliography{refs}`!)*

```latex
% Supplementary Material for Taris Publication 1 (main.tex).
% Build order: supp -> main -> supp -> main (xr-hyper).
\documentclass[11pt,a4paper]{article}
\usepackage[margin=2.1cm]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{amsmath,amssymb,bm,graphicx,booktabs,tabularx,xcolor,longtable,array,placeins,enumitem}
\usepackage{mst_notation}
\usepackage{algorithm,algpseudocode}
\usepackage{xr-hyper}\externaldocument[M-]{main}
\usepackage[colorlinks=true,linkcolor=blue!60!black,citecolor=blue!60!black,urlcolor=blue!60!black]{hyperref}
\usepackage[font=small,labelfont=bf]{caption}
\graphicspath{{figures/}}

\renewcommand{\thesection}{S\arabic{section}}
\renewcommand{\thefigure}{S\arabic{figure}}
\renewcommand{\thetable}{S\arabic{table}}
\renewcommand{\theequation}{S\arabic{equation}}
\renewcommand{\thealgorithm}{S\arabic{algorithm}}

% Compatibility aliases onto mst_notation.sty
\newcommand{\code}[1]{\texttt{\small #1}}
\newcommand{\bvec}[1]{\vect{#1}}
\newcommand{\Taris}{\textsc{Taris}}
\newcommand{\MsSpec}{\textsc{MsSpec}}
\newcommand{\EDAC}{\textsc{EDAC}}
\newcommand{\MSCD}{\textsc{MSCD}}
\newcommand{\FEFF}{\textsc{FEFF}}
\newcommand{\Mref}[1]{\ref{M-#1}}
\newcommand{\Rws}{R_{\mathrm{WS}}}
\newcommand{\Vzero}{V_0}

\input{numbers.tex}

\title{Supplementary Material for ``Taris: A relativistic single-site scattering, optical self-energy, and radial matrix-element engine for electron and X-ray spectroscopies''}
\author{Mohammed Benaissa \\
\small Univ Rennes, CNRS, IPR (Institut de Physique de Rennes), UMR 6251, F-35000 Rennes, France}
\date{}
\setlength{\emergencystretch}{3em}
\setlength{\parskip}{0.38em}

\begin{document}
\maketitle
\tableofcontents

%==============================================================================
\section{Mathematical formalism and cross-code convention dictionary}\label{sec:si_conv}
%==============================================================================

\subsection{Logarithmic coordinate transformation, Koelling--Harmon matching, and Frobenius series}

All single-site radial integrations in \Taris{} operate on a unified logarithmic mesh $r_p = r_0 \ee^{p h}$ ($p = 0,\dots,N_r-1$) with dimensionless coordinate $x = \ln r$ ($\dd/\dd r = r^{-1}\,\dd/\dd x$). In atomic Rydberg units ($\hbar = 2m_e = 1$, $e^2 = 2$, $c = 2/\alphaFS \approx 274.072$, rest-mass energy $2m_e c^2 = c^2 = 4/\alphaFS^2$), applying the chain rule transforms the coupled first-order radial Dirac system of Main Eq.~\eqref{M-eq:dirac_first_order} into a derivative-free logarithmic system across core and valence shells:
\begin{equation}
  \frac{\dd}{\dd x}
  \begin{pmatrix} P_\kappa(x) \\ Q_\kappa(x) \end{pmatrix}
  =
  \begin{pmatrix}
    -\kappa & r(x)\!\left[c + \dfrac{E - \Veff(x; E)}{c}\right] \\[8pt]
    -\dfrac{r(x)\bigl[E - \Veff(x; E)\bigr]}{c} & \kappa
  \end{pmatrix}
  \begin{pmatrix} P_\kappa(x) \\ Q_\kappa(x) \end{pmatrix},
  \label{eq:si_dirac_log}
\end{equation}
where $E = E_{\mathrm{ext}} + E_{\mathrm{F,tr}}$ is the total internal energy in $\mathrm{Ry}$. In scalar-relativistic Koelling--Harmon mode~\cite{Koelling1977}, defining the relativistic effective mass $M(x; E) = 1 + \tfrac{1}{4}\alphaFS^2\bigl[E - \Veff(x; E)\bigr]$ and auxiliary radial momentum $\Phi_\ell(x) = \bigl[2 M(x; E) r(x)\bigr]^{-1}\bigl[\dd P_\ell/\dd x - P_\ell(x)\bigr]$ (with $Q_\ell = \tfrac{1}{2}\alphaFS\,\Phi_\ell$ in Rydberg scaling) yields the derivative-free $2\times 2$ scalar-relativistic logarithmic system
\begin{equation}
  \frac{\dd}{\dd x}
  \begin{pmatrix} P_\ell(x) \\ \Phi_\ell(x) \end{pmatrix}
  =
  \begin{pmatrix}
    1 & 2\, r(x)\, M(x; E) \\[8pt]
    \dfrac{\ell(\ell+1)}{2\, r(x)\, M(x; E)} + \dfrac{r(x)}{2}\bigl[\Veff(x; E) - E\bigr] & -1
  \end{pmatrix}
  \begin{pmatrix} P_\ell(x) \\ \Phi_\ell(x) \end{pmatrix},
  \label{eq:si_kh_log}
\end{equation}
which reduces to the exact non-relativistic Schr\"odinger system as $\alphaFS \to 0$ ($M \to 1$). Across the sphere boundary $r = \Rmt$ where $\Veff(r; E)$ steps from $\Veff(\Rmt^-; E)$ to the interstitial baseline $\Vzero(E)$, continuity of $(P_\kappa, Q_\kappa)$ in Eq.~\eqref{eq:si_dirac_log} and $(P_\ell, \Phi_\ell)$ in Eq.~\eqref{eq:si_kh_log} requires evaluating the exterior radial logarithmic derivative $L(\Rmt^+) \equiv \bigl[P'(r)/P(r) - 1/r\bigr]_{r=\Rmt^+}$ with the \emph{exterior} effective mass $M_{\mathrm{ext}}(\Vzero) = 1 + \tfrac{1}{4}\alphaFS^2(E - \Vzero)$:
\begin{equation}
  L_\kappa^{\mathrm{SO}}(\Rmt^+) = -\frac{\kappa + 1}{\Rmt} + c\, M_{\mathrm{ext}}(\Vzero)\,\frac{Q_\kappa(\Rmt)}{P_\kappa(\Rmt)},
  \qquad
  L_\ell^{\mathrm{SR}}(\Rmt^+) = 2\, M_{\mathrm{ext}}(\Vzero)\,\frac{\Phi_\ell(\Rmt)}{P_\ell(\Rmt)},
  \label{eq:si_boundary_logd}
\end{equation}
preserving exact algebraic equivalence between scalar-relativistic $\ell = 0$ and Dirac $\kappa = -1$ ($s_{1/2}$) partial waves.

Near a nuclear cusp $\Veff(r) = -2Z_i/r + V_0^{(i)} + \mathcal{O}(r)$ ($Z_i > 0$), initializing at $r_0 \sim 10^{-5}\;a_0$ from the regular Frobenius series with relativistic exponent $\gamma = \sqrt{\kappa^2 - (Z_i \alphaFS)^2}$ (or $\gamma_{\mathrm{SR}} = \sqrt{\ell(\ell+1) + 1 - (Z_i\alphaFS)^2}$ in Koelling--Harmon mode and $P_\ell(r_0) \propto r_0^{\ell+1}$ for $Z_i = 0$ empty spheres),
\begin{equation}
  P_\kappa(r_0) = r_0^{\gamma}\!\left(a_0 + a_1 r_0\right), \qquad
  Q_\kappa(r_0) = r_0^{\gamma}\!\left(b_0 + b_1 r_0\right),
  \label{eq:si_frobenius}
\end{equation}
with $b_0 / a_0 = -Z_i\alphaFS / (\gamma - \kappa)$ for $\kappa < 0$ and $a_0 / b_0 = Z_i\alphaFS / (\gamma + \kappa)$ for $\kappa > 0$, eliminates centrifugal-barrier cancellation at small radius~\cite{Salvat1995,Salvat2019}.

\subsection{Empirical optical IMFP inversion}

When empirical TPP-2M attenuation~\cite{Tanuma1991a,Tanuma1991b,Tanuma1994,Tanuma2011} or a custom inelastic mean-free-path curve $\imfp(E_{\mathrm{ext}})$ (in \AA{}) is requested alongside an exchange--correlation model, \Taris{} keeps $\re\,\Vzero(E)$ and $\re\,\Sigma_{\mathrm{xc}}(r; E)$ fixed from the underlying functional while solving for the uniform absorptive magnitude $\Sigma_{\mathrm{im}}(E) = -\im\,\Vzero(E) \ge 0$ (in $\mathrm{Ry}$) such that $k(E) = k_1 + \ii k_2$ (in $a_0^{-1}$) matches $k_2 = a_0 / \bigl[2\imfp(E_{\mathrm{ext}})\bigr]$ identically:
\begin{equation}
  \text{NR: }\;\Sigma_{\mathrm{im}} = 2 k_1 k_2, \quad k_1 = \sqrt{\bigl(E - \re\,\Vzero\bigr) + k_2^2},
  \qquad
  \text{SR/SO: }\;\im\!\left[\sqrt{\varepsilon + \frac{\alphaFS^2}{4}\varepsilon^2}\right] = k_2,
  \label{eq:si_imfp_inv}
\end{equation}
where $E = E_{\mathrm{ext}} + E_{\mathrm{F,tr}}$ and $\varepsilon = E - \re\,\Vzero + \ii\Sigma_{\mathrm{im}}$ ($\im\,k \ge 0$). Equation~\eqref{eq:si_imfp_inv} is solved in closed form in NR and to machine precision ($<10^{-14}$) in six Newton iterations initialized from the NR root in SR/SO, after which $\im\,\Veff(r; E)$ is set to the spatially uniform constant $-\Sigma_{\mathrm{im}}(E)$ across $r \in [0, \Rmt]$ (note that holding $\re\,\Sigma_{\mathrm{xc}}$ unchanged while overriding $\im\,\Sigma_{\mathrm{xc}}$ is an empirical optical decoupling rather than a Kramers--Kronig-consistent dispersion pair).

\subsection{Cross-code conventions and gauge dictionary}

Table~\ref{tab:si_conventions} documents the wave-function, $t$-matrix, conjugation, header-flag, and radial-integral conventions translated by \Taris{} adapters across external multiple-scattering packages.

\begin{table}[htbp]
  \centering\scriptsize
  \setlength{\tabcolsep}{3.5pt}
  \renewcommand{\arraystretch}{1.18}
  \caption{Cross-code phase-gauge, complex-conjugation, unit, and formatting dictionary across \Taris{} and external cluster propagators.}\label{tab:si_conventions}
  \begin{tabularx}{\textwidth}{@{} >{\raggedright\arraybackslash\bfseries}p{0.15\textwidth} >{\raggedright\arraybackslash}p{0.25\textwidth} >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X @{}}
    \toprule
    Quantity & \Taris{} Canonical & \MsSpec{} (\code{PHAGEN}) & \EDAC{} & \MSCD{} / \FEFF{}6L \\
    \midrule
    Energy & $\mathrm{eV}$ external / $\mathrm{Ry}$ internal & $\mathrm{eV}$ (\code{enunit=' ev'}) / $\mathrm{Ry}$ & $\mathrm{eV}$ / $\re\,k$ in $\text{\AA}^{-1}$ & $\re\,k$ in $\text{\AA}^{-1}$ / $\mathrm{eV}$ \\
    Radial grid & Unified $\ln r$, $a_0$ & 441-pt HS~\cite{HermanSkillman1963} + log-linear & Log mesh~\cite{Salvat1995,Salvat2019} & Log mesh \\
    Outgoing wave & $\ee^{+\ii k r}$, $\im\,k \ge 0$ ($|S_\kappa|\le 1$ for real $k$, $\im\,v_i\le 0$) & Conjugated $\ee^{-\ii k^* r}$ ($k_{\mathrm{PH}} = k^*$, \code{ipot=0} real / \code{1} complex) & $\ee^{+\ii k r}$ (\code{phases\_proto}) & $t_\ell$ / unwrapped $\re\,\delta_\ell$ (\code{ps\_*.txt}) \\
    $t$-matrix gauge & $t_\kappa = \ee^{\ii\delta_\kappa}\sin\delta_\kappa$ (dim.\ less);\newline FS KKR~\cite{FaulknerStocks1980}: $-t_\kappa / k_{\text{\AA}}$ (\AA) & Conjugated $t_\kappa^* = \ee^{-\ii\delta_\kappa^*}\sin\delta_\kappa^*$\newline $= (\re\,t_\kappa, -\im\,t_\kappa)$ (\code{fort.35}) & Complex $t_\kappa$ or $\delta_\kappa$, $n_c \in \{1,2\}$ (\code{delta\_minus} for $\kappa=+\ell$) & Unwrapped $\re\,\delta_\ell(k)$ (\code{711}) \\
    $E1/E2$ integrals & Complex $a_0^{5/2}$ ($E1$) / $a_0^{7/2}$ ($E2$); includes $\ee^{\ii\delta_\kappa}$ ($\times\sqrt{S_0^2}$) & $\bigl[(R^{(\lambda)}/t_\kappa)\sqrt{k/\pi}\bigr]^*$ ($\re\ge 0$ branch, \code{fort.55} regular row) & $[\ell_c+1, \ell_c-1]$ dipole order (\code{rmat}) & $|R^{(1)}|$ \& unwrapped $\arg(-R^{(1)})$ (\code{721}) \\
    \bottomrule
  \end{tabularx}
\end{table}

Table~\ref{tab:si_params} provides the crosswalk between configurable physical parameters in \Taris{} and their closest counterparts in \MsSpec{}~\cite{Sebilleau2011}, \EDAC{}~\cite{GarciaDeAbajo2001}, \MSCD{}~\cite{Chen1998}, and \FEFF{}6L~\cite{Zabinsky1995}.

\begin{table}[htbp]
  \centering\scriptsize
  \setlength{\tabcolsep}{3.0pt}
  \renewcommand{\arraystretch}{1.16}
  \caption{Cross-code adjustable parameter crosswalk across \Taris{} and established single-site generators.}\label{tab:si_params}
  \begin{tabularx}{\textwidth}{@{} >{\raggedright\arraybackslash\bfseries}l >{\raggedright\arraybackslash}l >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X >{\raggedright\arraybackslash}X @{}}
    \toprule
    \Taris{} Option & Physical Role & \MsSpec{} (\code{PHAGEN}) & \EDAC{} & \MSCD{} & \FEFF{}6L \\
    \midrule
    \code{mt\_mode} & Sphere radius law & \code{stdcrm} Norman / touch & Fixed / Norman & Auto touch & \code{RMULT} / Norman \\
    \code{at\_overlap} ($\alpha_{\mathrm{at}}$) & Atomic overlap & \code{ovlpfac} & \code{overlap} & Implicit & \code{FOLP} / \code{AFOLP} \\
    \code{es\_overlap} ($\alpha_{\mathrm{ES}}$) & $Z=0$ ES overlap & Manual radius & Manual ES & -- & -- \\
    \code{empty\_spheres} & Void $Z=0$ sites & Manual \code{Z=0} & Manual ES & -- & -- \\
    \code{core\_hole\_fraction} & $q_{\mathrm{ch}}\in[0,1]$ hole & Discrete ($0/0.5/1$) & Discrete ($0/1$) & Discrete ($0/1$) & \code{NOHOLE} / $1$ \\
    \code{v0\_shift\_ev} ($\Delta\Vzero$) & Inner-pot.\ shift & \code{vc0} / \code{eftri} offset & \code{V0} & \code{V0} shift & \code{VR} (\code{EXCHANGE}) \\
    \code{s02} ($S_0^2$) & Amp.\ reduction & Post-scale & Post-scale & \code{S02} & \code{S02} \\
    \code{real\_phases\_only} & $\im\,\Sigma_{\mathrm{xc}}=0$ & \code{ipot=0} + ext.\ $\lambda$ & \code{imfp} ext. & External $\lambda$ & \code{RPHASES} \\
    \code{imfp} & Empirical $\imfp(E)$ & \code{lambda} / \code{gamma} & Empirical IMFP & Empirical $\lambda$ & \code{VI} (\code{EXCHANGE}) \\
    \bottomrule
  \end{tabularx}
\end{table}

\subsection{Tensor bundle schema and staged CUDA device-pointer C ABI}

For direct interoperability with downstream real-space KKR and multiple-scattering solvers, \Taris{} exports self-describing compressed \code{.npz} archives (\code{taris.korringa\_bundle/v1} via \code{export\_korringa}). Each bundle stores complex partial-wave scattering amplitudes in either the dimensionless phase-shift gauge ($t_\kappa = \ee^{\ii\delta_\kappa}\sin\delta_\kappa$, \code{t\_convention="edac"}) or the Faulkner--Stocks KKR scattering-length gauge~\cite{FaulknerStocks1980} ($t_\kappa^{\mathrm{FS}} = -\ee^{\ii\delta_\kappa}\sin\delta_\kappa / k_{\text{\AA}}$ in \AA{}, \code{t\_convention="kkr"}), alongside spin--orbit partner arrays (\code{t\_minus}, \code{delta\_minus} for $\kappa = +\ell$). Because continuum radial wavefunctions are normalized at $\Rmt$ as
\begin{equation}
  \frac{P_\kappa(\Rmt; E)}{\Rmt}
  = j_\ell(k\Rmt) + \ii t_\kappa(E)\, h_\ell^{(1)}(k\Rmt)
  = \ee^{\ii\delta_\kappa(E)}\bigl[\cos\delta_\kappa(E)\,j_\ell(k\Rmt) - \sin\delta_\kappa(E)\,y_\ell(k\Rmt)\bigr],
  \label{eq:si_korringa_norm}
\end{equation}
we have $[P_\kappa] = a_0$ while bound core spinors carry $[P_{n_c\kappa_c}] = a_0^{-1/2}$; therefore the outgoing phase factor $\ee^{\ii\delta_\kappa(E)}$ is \emph{already included} in \code{e1}, \code{e1\_so} (in $a_0^{5/2}$, \code{Bohr\^{}(5/2)}) and \code{e2}, \code{e2\_so} (in $a_0^{7/2}$, \code{Bohr\^{}(7/2)}), scaled by $\sqrt{S_0^2}$ whenever $S_0^2 \neq 1$. Surface refraction alignment is recorded via \code{v0\_snell\_ev} $= \bigl(E_{\mathrm{F,tr}} - \re\,\Vzero(E)\bigr)\times(\mathrm{Ry}\!\to\!\mathrm{eV})$ with $E_{\mathrm{F,tr}} = V_{\mathrm{C}}^{\mathrm{int}} + (k_{\mathrm{F}}^{\mathrm{int}})^2 - (3\alpha_{\mathrm{X}\alpha}/\pi)k_{\mathrm{F}}^{\mathrm{int}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ (or $\tfrac{1}{2}V_{\mathrm{MT,0}}$ for static $X\alpha$), satisfying the non-relativistic dispersion identity $\re\bigl(k^2(E)\bigr)\times(\mathrm{Ry}\!\to\!\mathrm{eV}) = E_{\mathrm{ext}} + V_{0,\mathrm{snell}}(E)$ identically.

For in-memory device handoff from \code{libtaris} to external CUDA multiple-scattering solvers without disk or Python serialization, the C99/C11-compatible ABI provides the lazy, idempotent query \code{taris\_tmatrix\_get\_device\_ptrs(const taris\_tmat\_t* tm, taris\_tmat\_device\_view\_t* out\_view)}, staging handle-owned device buffers (\code{d\_k\_eff}, \code{d\_t\_plus}, \code{d\_t\_minus}, \code{d\_delta\_plus}, \code{d\_delta\_minus}, \code{d\_lmax\_used}, \code{d\_atom\_to\_proto}) together with array extents (\code{n\_energies}, \code{n\_prototypes}, \code{n\_atoms}, \code{stride}, \code{device\_id}). Return codes are \code{0} (success), \code{1} (invalid handle or \code{NULL} pointer), \code{90} (CUDA disabled or unavailable), and \code{91} (device allocation or transfer failure).

%==============================================================================
\section{Formal algorithmic specifications}\label{sec:si_alg}
%==============================================================================

Algorithms~\ref{alg:atomic_scf}--\ref{alg:bo_es} specify every numerical stage implemented in \Taris{} in exact correspondence with the compiled C++20/CUDA and Python modules.

\begin{algorithm}[htbp]
\caption{Relativistic Dirac--Fock--Slater Atomic SCF ($Z = 1\dots 103$)}\label{alg:atomic_scf}
\begin{algorithmic}[1]
\Require Atomic number $Z$, core-hole shell $(n_h, \kappa_h)$, hole occupancy $q_{\mathrm{ch}} \in [0,1]$, ionicity $q$, relaxation flag, exchange $\alpha_{\mathrm{X}\alpha}$, cache flag \code{use\_scf\_cache}
\Ensure Converged radial density $\rho_{\mathrm{rad}}(r) = 4\pi r^2\varrho_{\mathrm{at}}(r)$, Coulomb potential $V_{\mathrm{at}}^{\mathrm{C}}(r)$, bound spinors $\{P_a, Q_a, \varepsilon_a\}$
\If{\code{use\_scf\_cache} \textbf{and} key $(Z, \text{hole}, \text{relax}, q, \text{rel}, \alpha_{\mathrm{X}\alpha}, q_{\mathrm{ch}})$ in 256-entry thread-safe LRU cache}
  \State \Return deep copy of cached atomic solution
\EndIf
\State Initialize 900-point logarithmic mesh $r_p = r_0 \ee^{ph}$, finite-nucleus radius $R_{\mathrm{nuc}}(Z)$, and Green--Sellin--Zachor trial potential $V^{(0)}(r)$ ($d = 0.7$, $H = d(Z-1)^{0.4}$)
\For{iteration $m = 0, 1, \dots, M_{\max}$}
  \For{each occupied subshell $a = (n, \kappa, f_a)$ (OpenMP parallel when $n_{\mathrm{orb}} \ge 12$)}
    \State Bracket $\varepsilon_a$ via node-count bisection with adaptive tolerance $\mathrm{clamp}(\Delta V_{\max}\cdot 10^{-4}, 10^{-11}, 10^{-6})$; match outward Frobenius and inward exponential-tail log-RK4 solutions (linear midpoint potential) at classical turning point $r_{\mathrm{tp}}$
    \State Normalize $\int_0^\infty [P_a^2(r) + Q_a^2(r)]\,\dd r = 1$ via origin power-law correction plus fourth-order Gregory quadrature
  \EndFor
  \State Assemble $\rho_{\mathrm{rad}}^{(m)}(r) = \sum_a f_a [P_a^2(r) + Q_a^2(r)]$ (deterministic serial order), Hartree potential $V_{\mathrm{H}}^{(m)}(r)$ via symmetric 4-point cubic log-grid weights $(-1, 13, 13, -1)/24$, and Slater exchange $V_{\mathrm{X}\alpha}^{(m)}(r)$ with Latter asymptotic tail clamp $-2(q_{\mathrm{eff}}+1)/r$~\cite{Latter1955}
  \State Apply Anderson / Pulay DIIS subspace mixing~\cite{Anderson1965,Pulay1980} in $rV(r)$ space (history window $m_{\mathrm{hist}} \le 8$, regularized Gram system, damped linear fallback)
  \If{$\max_p |V_{\mathrm{new}}^{(m)}(r_p) - V^{(m)}(r_p)| < 10^{-8}\;\mathrm{Ry}$ \textbf{and} $\epsilon_{\mathrm{eig}} \le 10^{-11}$} \textbf{break} \EndIf
\EndFor
\State Execute final orbital polish at $10^{-11}$ tolerance; insert into 256-entry LRU cache if \code{use\_scf\_cache}
\State \Return $\{\rho_{\mathrm{rad}}, V_{\mathrm{at}}^{\mathrm{C}}, \{P_a, Q_a, \varepsilon_a\}\}$
\end{algorithmic}
\end{algorithm}

\begin{algorithm}[htbp]
\caption{Perturbation-Split Mattheiss--L\"owdin Assembly, Norman Radii \& Prototype Compression}\label{alg:mattheiss_split}
\begin{algorithmic}[1]
\Require Cluster $\{(\Rvec_i, Z_i, \text{hole}_i)\}_{i=1}^{\Nat}$, \code{mt\_mode}, overlaps $(\alpha_{\mathrm{at}}, \alpha_{\mathrm{ES}})$, \code{xc} mode, backend \& precision tier $\pi \in \{\code{fp64}, \code{fp32}, \code{mixed}, \code{tensor\_fp16}\}$
\Ensure Equivalence prototypes $\{p\}_{p=1}^{N_p}$, overlapped $\{V_{\mathrm{C},p}(r), \rho_{\mathrm{rad,tot},p}(r)\}$, radii $\{\Rmt^{(p)}, \Rws^{(p)}\}$, interstitial $\{r_s^{\mathrm{int}}, V_{\mathrm{MT,0}}, E_{\mathrm{F,tr}}\}$
\State Solve isolated ground-state and absorber core-hole species via Algorithm~\ref{alg:atomic_scf}; partition sites into equivalence prototypes $\{p\}$ by $(Z_i, \text{is\_absorber}, \text{sorted neighbor shell } \{(Z_j, d_{ij})\})$
\State Initialize double-precision isolated-atom arrays $\mat{V}_{\mathrm{at},p}(r)$ and $\bm{\rho}_{\mathrm{at},p}(r)$ ($V_{\mathrm{at},p}=0, \rho_{\mathrm{at},p}=0$ for $Z_p = 0$)
\If{CPU backend}
  \For{each radial-grid group of size $N_g$ and neighbor species $s$ ($Z_s > 0$)}
    \If{$N_g \ge 8$ \textbf{and} smooth pair count $N_{\mathrm{smooth}} \ge \max(256, 4N_g)$}
      \State Tabulate stacked L\"owdin response basis $\mat{B} \in \mathbb{R}^{M \times 2N_r}$ ($M = 192$ log-distance nodes) via Main Eq.~\eqref{M-eq:lowdin_alpha0} and 6-point quintic Lagrange weight matrix $\mat{W} \in \mathbb{R}^{N_g \times M}$
      \State Accumulate $[\Delta\mat{V}_{\mathrm{env}}, \Delta\bm{\rho}_{\mathrm{env}}] \mathrel{+}= \mat{W}\mat{B}$ via OpenBLAS~\cite{ZhangOpenBLAS2012} (OpenMP loop fallback) plus direct L\"owdin evaluation on close pairs $d_{ij} \le 1.05\,r_{\max}$
    \Else
      \State Accumulate exact L\"owdin antiderivative table differences directly in OpenMP parallel over $\{p\}$
    \EndIf
  \EndFor
\Else \Comment{CUDA GPU backend~\cite{Nickolls2008}}
  \State Tabulate transposed L\"owdin basis $\mat{B}_{\mathrm{gpu}} \in \mathbb{R}^{2N_r \times M}$ ($M \in [128, 448]$) and 4-point cubic Lagrange weights $\mat{W}_{\mathrm{gpu}} \in \mathbb{R}^{M \times N_p}$ on device; accumulate $\mat{B}_{\mathrm{gpu}}\mat{W}_{\mathrm{gpu}}$ in precision $\pi$ (row/column-equilibrated WMMA FP16 in \code{tensor\_fp16}) onto double-precision $\mat{V}_{\mathrm{at},p}, \bm{\rho}_{\mathrm{at},p}$
\EndIf
\State Compute Pass-1 atomic radii ($Z_i > 0$): in \code{norman} mode solve $\int_0^{\Rnorm^{(p)}} \rho_{\mathrm{rad,tot},p}(r)\,\dd r = Z_p$ and set Main Eq.~\eqref{M-eq:norman_rmt}; in \code{touching}/\code{afolp} modes scale $\tfrac{1}{2}d_{\mathrm{NN},i}$; then size Pass-2 empty spheres ($Z_i = 0$) to void clearance $\min_{j\neq i}(d_{ij} - \Rmt^{(j)})(1 + \alpha_{\mathrm{ES}})$
\State Integrate $4\pi r^2 V_{\mathrm{C},p}(r)$ and $\rho_{\mathrm{rad,tot},p}(r)$ over $[\Rmt^{(p)}, \Rws^{(p)}]$ weighted by prototype multiplicity to form $V_{\mathrm{C}}^{\mathrm{int}}$, $\varrho_{\mathrm{int}}$, $r_s^{\mathrm{int}}$, $V_{\mathrm{MT,0}} = V_{\mathrm{C}}^{\mathrm{int}} + V_{\mathrm{X}\alpha}(\varrho_{\mathrm{int}})$, and $E_{\mathrm{F,tr}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ ($\tfrac{1}{2}V_{\mathrm{MT,0}}$ for static $X\alpha$)
\end{algorithmic}
\end{algorithm}

\begin{algorithm}[htbp]
\caption{Logarithmic RK4 Continuum Propagator with Dynamic Norm Rescaling}\label{alg:rk4_continuum}
\begin{algorithmic}[1]
\Require Logarithmic grid $\{x_p = \ln r_p\}$, $\Veff(x; E)$, channel $(E, \kappa)$, sphere radius $\Rmt$, interstitial $\Vzero(E)$
\Ensure Partial-wave phase shift $\delta_\kappa(E)$, $t_\kappa(E)$, scattering-normalized continuum spinor $(P_\kappa, Q_\kappa)$
\State Precompute prototype $r_s(r_p)$ and expand $\re\,\Sigma_{\mathrm{HL}}(r_s; E)$ once per energy in a quadratically stretched Chebyshev basis split strictly at the plasmon-onset cusp ($<10^{-6}\;\mathrm{Ry}$)
\State Initialize $\vect{y}_\kappa(r_0) = [P_\kappa(r_0), Q_\kappa(r_0)]^{\mathsf{T}}$ (or $[P_\ell(r_0), \Phi_\ell(r_0)]^{\mathsf{T}}$ in SR) from regular Frobenius series Eq.~\eqref{eq:si_frobenius}
\For{$p = 0, \dots, i_{\mathrm{MT}}-1$ (CPU: 4-wide SoA SIMD-batched $\ell$ channels with 4-point cubic $(-1,9,9,-1)/16$ midpoint potential)}
  \State Advance $\vect{y}_\kappa(x_p) \to \vect{y}_\kappa(x_{p+1})$ via classical 4-stage Runge--Kutta on Eq.~\eqref{eq:si_dirac_log} (SO) or Eq.~\eqref{eq:si_kh_log} (SR/NR)
  \If{$\|\vect{y}_\kappa\| > \tau_{\mathrm{guard}}$ ($10^{80}$ in \code{FP64}, $10^{10}$ in \code{FP32})}
    \State Rescale $\vect{y}_\kappa(x_q) \gets \vect{y}_\kappa(x_q) / \|\vect{y}_\kappa(x_{p+1})\|$ for $q \le p+1$ \Comment{Scale cancels identically in $L_\kappa(\Rmt^+)$}
  \EndIf
\EndFor
\State Advance exact fractional step $\Delta x_{\mathrm{rem}} = \ln(\Rmt / r_{i_{\mathrm{MT}}})$ via 4-point cubic potential interpolation to $r = \Rmt$
\State Evaluate exterior logarithmic derivative $L_\kappa(\Rmt^+)$ via Eq.~\eqref{eq:si_boundary_logd} using $M_{\mathrm{ext}}(\Vzero)$; evaluate complex spherical $j_\ell(k\Rmt)$ (downward Miller recurrence) and $y_\ell(k\Rmt)$ (upward recurrence) to obtain $\tan\delta_\kappa$, $t_\kappa(E)$ via Main Eq.~\eqref{M-eq:t_matrix_def}, and normalize $(P_\kappa, Q_\kappa)$ on $[r_0, \Rmt]$ to Eq.~\eqref{eq:si_korringa_norm}
\end{algorithmic}
\end{algorithm}

\begin{algorithm}[htbp]
\caption{GPU Cooperative Dispatch with Centrifugal $\ell \ge 14$ Promotion}\label{alg:gpu_dispatch}
\begin{algorithmic}[1]
\Require Prototypes $\{p\}_{p=1}^{N_p}$, energies $\{E_e\}_{e=1}^{N_e}$, precision tier $\pi \in \{\code{fp64}, \code{fp32}, \code{mixed}, \code{tensor\_fp16}\}$, threshold $\ell_{\mathrm{prom}} = 14$
\Ensure Scattering tensors $\mat{t}_{e,p}$, telemetry (\code{promoted\_l\_count}, $\varepsilon_{\mathrm{unit}}$, peak VRAM)
\State Acquire device buffers from persistent grow-only \code{DeviceArena} and pinned host staging memory
\State Evaluate optical potential $\Veff(r_q; E_e)$ across all $(p, e, q)$ on device (\code{eval\_vopt\_kernel})
\If{$\pi \in \{\code{mixed}, \code{tensor\_fp16}\}$}
  \State Partition channels into \code{FP32} queue ($0 \le \ell < \ell_{\mathrm{prom}}$, i.e.\ $\ell \le 13$) and promoted \code{FP64} queue ($\ell \ge \ell_{\mathrm{prom}}$); increment \code{promoted\_l\_count}
\Else
  \State Assign all channels $0 \le \ell \le \lmax$ uniformly to \code{FP32} ($\pi = \code{fp32}$) or \code{FP64} ($\pi = \code{fp64}$)
\EndIf
\State Launch cooperative shared-memory thread blocks (\code{continuum\_rk4\_coop\_kernel}, one block per $(e, p)$ hoisting $\ell$-independent potential terms) executing outward log-RK4 propagation to $r = \Rmt$
\State Copy boundary $(P_\kappa(\Rmt), L_\kappa(\Rmt^+))$ to pinned host buffer; perform OpenMP-parallel complex spherical Bessel/Hankel matching and accumulate optical-theorem residual $\varepsilon_{\mathrm{unit}} = \max_{e,p,\kappa}|\im\,t_\kappa - |t_\kappa|^2|$ (real potential) or $\max_{e,p,\kappa}\max(0, |t_\kappa|^2 - \im\,t_\kappa) = \tfrac{1}{4}\max\max(0, |S_\kappa|^2 - 1)$ (absorptive potential)
\end{algorithmic}
\end{algorithm}

\begin{algorithm}[htbp]
\caption{Empirical Optical-IMFP Inversion with Fixed Dispersive Self-Energy}\label{alg:imfp_inv}
\begin{algorithmic}[1]
\Require External kinetic energies $\{E_{\mathrm{ext},e}\}$, target IMFP $\{\lambda_e\}$ (\AA{}), chosen \code{xc} model, relativity mode
\Ensure Optical potential $\Veff(r; E_e)$ matching $\imfp(E_{\mathrm{ext},e}) = \lambda_e$ with $\re\,\Vzero(E_e)$ unchanged
\State Evaluate dispersive real shift $\re\,\Sigma_{\mathrm{xc}}(r; E_e)$ and $\re\,\Vzero(E_e)$ from \code{xc}, and internal total energy $E_e = E_{\mathrm{ext},e} + E_{\mathrm{F,tr}}$
\For{each energy $E_e$}
  \State Set target decay wavevector $k_{2,e} = a_0 / (2 \lambda_e)$ in $a_0^{-1}$
  \State Solve Eq.~\eqref{eq:si_imfp_inv} for $\Sigma_{\mathrm{im},e} \ge 0$ (closed-form NR; 6 Newton iterations initialized from NR in SR/SO)
  \State Set $\im\,\Vzero(E_e) \gets -\Sigma_{\mathrm{im},e}$ and replace intra-sphere absorptive profile uniformly by $\im\,\Veff(r; E_e) \gets -\Sigma_{\mathrm{im},e}$ across $r \in [0, \Rmt]$
\EndFor
\end{algorithmic}
\end{algorithm}

\begin{algorithm}[htbp]
\caption{Voronoi--Bayesian Optimization of Open-Lattice $Z=0$ Empty Spheres}\label{alg:bo_es}
\begin{algorithmic}[1]
\Require Atomic cluster $\{(\Rvec_i, Z_i)\}_{i=1}^{N_{\mathrm{real}}}$, empty-sphere cap $M_{\mathrm{ES}}$, mode $\in \{\mathrm{A}, \mathrm{B}\}$, optional callback $\mathcal{L}_{\mathrm{obs}}$
\Ensure Augmented cluster $\mathcal{C}^*$ with $Z=0$ empty spheres~\cite{Keller1971,Andersen1975,Jarlborg1979,Glotzel1980}, optimal $\bm{\theta}^*$
\State Compute bounded 3D Voronoi tessellation of $\{\Rvec_i\}$ inside cluster envelope; discard vertices colliding with atomic spheres and deduplicate symmetry-equivalent void sites
\State Rank void candidates $\{\vect{v}_k\}$ by inscribed empty-sphere clearance $d_{\mathrm{clear}}(\vect{v}_k) = \min_i |\vect{v}_k - \Rvec_i| - \Rmt^{(i)}$
\State Select parameter box and objective $f(\bm{\theta})$:
  \begin{itemize}[leftmargin=1.2em,nosep]
    \item \emph{Mode~A (parameter-free potential quality, 3 variables $\bm{\theta}_{\mathrm{A}} = (r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}})$):} insert up to $M_{\mathrm{ES}}$ void candidates with $d_{\mathrm{clear}} \ge r_{\min}$, assemble Mattheiss potentials (Algorithm~\ref{alg:mattheiss_split}), sample $\Omega_{\mathrm{eval}}$ via a deterministic 3D Halton sequence to evaluate $E_{\mathrm{MT}}$ (Main Eq.~\eqref{M-eq:emt_functional}) and interstitial void fraction $f_{\mathrm{void}}$, and compute composite objective $\mathcal{L}_{\mathrm{A}}(\bm{\theta}_{\mathrm{A}}) = w_{\mathrm{MT}}(E_{\mathrm{MT}}/3\;\mathrm{eV}) + w_{\mathrm{frac}} f_{\mathrm{void}} + w_{\mathrm{ov}}(4\bar{\alpha}_{\mathrm{ov}})^2 + w_{\mathrm{pars}}(N_{\mathrm{ES}}/N_{\mathrm{real}})$.
    \item \emph{Mode~B (callback calibration, 4 variables $\bm{\theta}_{\mathrm{B}} = (r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}}, \Delta\Vzero)$):} run \Taris{} on $\mathcal{C}(\bm{\theta}_{\mathrm{B}})$ and evaluate user callback $\mathcal{L}_{\mathrm{obs}}\bigl(\mathcal{C}(\bm{\theta}_{\mathrm{B}}), \bm{\theta}_{\mathrm{B}}, \text{res}\bigr)$ on a designated calibration window (paired with $N_{\mathrm{ES}}=0$ nuisance controls and held-out test windows when fitting experimental spectra).
  \end{itemize}
\State Evaluate $n_{\mathrm{init}}$ deterministic Halton initial designs $\bm{\theta}_1, \dots, \bm{\theta}_{n_{\mathrm{init}}}$
\For{iteration $t = 1, \dots, n_{\mathrm{iter}}$}
  \State Fit standardized Mat\'ern-5/2 Gaussian-process surrogate $(\mu(\bm{\theta}), \sigma(\bm{\theta}))$ by marginal-likelihood Cholesky optimization
  \State Maximize Expected Improvement $\mathrm{EI}(\bm{\theta}) = (f_{\mathrm{best}} - \mu)\Phi(z) + \sigma\phi(z)$, $z = (f_{\mathrm{best}} - \mu)/\sigma$~\cite{Jones1998} over candidate batch
  \State Evaluate $f(\bm{\theta}_{\mathrm{next}})$, append to observation set, and update $(\mathcal{C}^*, \bm{\theta}^*)$ if improved
\EndFor
\State \Return $(\mathcal{C}^*, \bm{\theta}^*)$, physical $E_{\mathrm{MT}}$ ($\mathrm{eV}$), composite loss trace, and void diagnostics
\end{algorithmic}
\end{algorithm}

\FloatBarrier

%==============================================================================
\section{Analytical scattering oracles and Method of Manufactured Solutions}\label{sec:si_val}
%==============================================================================

To verify continuum integration, relativistic kinematics and boundary matching, bound-state eigenvalues, core-to-continuum dipole quadrature, L\"owdin spherical averaging, and spatial convergence order independently of cluster muffin-tin approximations, six closed-form benchmarks are executed in Table~\ref{tab:si_tier0} and Fig.~\ref{fig:si_oracles}:

\begin{enumerate}[leftmargin=1.5em]
  \item \textbf{Complex Optical Spherical Square Well:} Constant absorptive potential $V(r) = -V_{\mathrm{w}} - \ii W_0$ for $r \le \Rmt$ ($V_{\mathrm{w}} = 2.6\;\mathrm{Ry}$, $W_0 = 0.55\;\mathrm{Ry}$, $\Rmt = 2.4\;a_0$, exterior $\Vzero = 0$) across $50\text{--}1000\;\mathrm{eV}$ ($\ell \le 15$). Matching interior $j_\ell(q_{\mathrm{in}}\Rmt)$ ($q_{\mathrm{in}} = \sqrt{E + V_{\mathrm{w}} + \ii W_0}$) to exterior $j_\ell(k\Rmt), y_\ell(k\Rmt)$ ($k = \sqrt{E}$) yields exact complex partial waves $t_\ell(E)$, verifying complex-$k$ Bessel evaluation, Siegel-disk passivity $|S_\ell(E)| \le 1$ ($S_\ell = 1 + 2\ii t_\ell$), and total absorption cross section $\sigma_{\mathrm{abs}}(E) = \frac{\pi}{k^2}\sum_\ell (2\ell+1)\bigl(1 - |S_\ell(E)|^2\bigr)$.
  \item \textbf{Relativistic Dirac Spherical Square Well:} Deep step potential $V(r) = -100\;\mathrm{Ry}$ for $r \le \Rmt = 2.0\;a_0$ ($\Vzero = 0$) at $200\;\mathrm{eV}$ ($\ell = 0\text{--}8$). Exact analytical Dirac spinor matching with $Q_\kappa/P_\kappa = \mp\bigl[q_{\mathrm{in}}/(c + (E - V)/c)\bigr] j_{\ell\pm 1}(q_{\mathrm{in}}\Rmt)/j_\ell(q_{\mathrm{in}}\Rmt)$ for $\kappa = \mp(\ell + \tfrac{1}{2} \pm \tfrac{1}{2})$ determines $t_\ell^+$ ($\kappa = -\ell-1$) and $t_\ell^-$ ($\kappa = +\ell$), directly testing spin--orbit splittings $\delta_\ell^+ - \delta_\ell^-$ and exact $\ell = 0$ equivalence between Koelling--Harmon scalar-relativistic matching Eq.~\eqref{eq:si_boundary_logd} and Dirac $\kappa = -1$.
  \item \textbf{Hydrogenic Coulomb Bound, Cutoff-Continuum, and Stobbe Dipole:} (i)~Exact point-nucleus Dirac--Sommerfeld $1s_{1/2}$ eigenvalues in Rydberg atomic units ($c = 2/\alphaFS$, rest energy $\tfrac{1}{2}c^2 = 2/\alphaFS^2\;\mathrm{Ry}$),
  \begin{equation}
    E_{1s_{1/2}}^{\mathrm{Dirac}}(Z) = \frac{2}{\alphaFS^2}\!\left[\sqrt{1 - (Z\alphaFS)^2} - 1\right] = -Z^2 - \frac{\alphaFS^2 Z^4}{4} + \mathcal{O}(\alphaFS^4 Z^6)\;\mathrm{Ry},
    \label{eq:si_sommerfeld}
  \end{equation}
  across hydrogenic ions $Z \in \{1, 10, 29, 47, 79\}$; (ii)~pure Coulomb potential $V(r) = -2Z/r$ ($Z = 3$) truncated at $\Rmt = 10.0\;a_0$ ($P_{1s}(\Rmt) \sim 10^{-12}$) matched to arbitrary-precision regular Coulomb functions $F_\ell(\eta, k\Rmt)$ ($\eta = -Z/k$); and (iii)~after rescaling the continuum wave at $\Rmt$ from spherical-Bessel normalization Eq.~\eqref{eq:si_korringa_norm} to the asymptotic Coulomb gauge $F_1(\eta, kr)/k$, exact agreement with Stobbe's non-relativistic $K$-shell dipole formula~\cite{Stobbe1930} (in $a_0^5$, confirming $[R_{1s\to\varepsilon p}^{(1)}] = a_0^{5/2}$):
  \begin{equation}
    \bigl|R_{1s\to\varepsilon p}^{\mathrm{Stobbe}}(k)\bigr|^2 = \frac{128\pi Z^6}{k(Z^2 + k^2)^5}\,\frac{\exp\!\bigl[-4(Z/k)\arctan(k/Z)\bigr]}{1 - \exp(-2\pi Z/k)}.
    \label{eq:si_stobbe}
  \end{equation}
  \item \textbf{Half-Line P\"oschl--Teller Potential \& Half-Bound Levinson Limit:} Smooth $C^\infty$ potential $V(r) = -2/\bigl[a^2 \cosh^2(r/a)\bigr]$ ($a = 0.70\;a_0$, $\Rmt = 8.0\;a_0$) across $5\text{--}1000\;\mathrm{eV}$. On the radial half-line $r \ge 0$ ($P_0(0) = 0$), the odd parity continuation of the $\lambda_{\mathrm{PT}} = 1$ reflectionless sech$^2$ well possesses exact $s$-wave phase shift $\delta_0(k) = \arctan[1/(k a)] \in (0, \pi/2)$, supporting zero true bound states ($n_b = 0$) and one zero-energy $s$-wave half-bound state ($P_0(r) = \tanh(r/a) \to 1$) satisfying the three-dimensional generalized Levinson relation $\delta_0(0^+) - \delta_0(\infty) = \bigl(n_b + \tfrac{1}{2}\bigr)\pi = \pi/2$.
  \item \textbf{Analytical Slater-Exponential L\"owdin $\alpha_0$ Overlap:} Spherical average Eq.~\eqref{M-eq:lowdin_alpha0} of $f(r) = \ee^{-\alpha r}$ ($\alpha = 1.65\;a_0^{-1}$) at bond distance $d = 4.82\;a_0$ against the exact closed form $\bigl[\ee^{-\alpha s_-}(1+\alpha s_-) - \ee^{-\alpha s_+}(1+\alpha s_+)\bigr]/(2\alpha^2 r d)$ with $s_\pm = |d \pm r|$.
  \item \textbf{Method of Manufactured Solutions (MMS) Fourth-Order Convergence:} Enforcing the node-free radial solution $u(r) = \sin\!\bigl[\theta(r)\bigr]$ with $\theta(r) = k r + \delta_0 \tanh^3(\beta r)$ ($k = 0.85\;a_0^{-1}$, $\delta_0 = 0.62\;\mathrm{rad}$, $\beta = 6.5\;a_0^{-1}$, $\Rmt = 2.6\;a_0$) in the non-relativistic radial Schr\"odinger equation $-u''(r) + V_{\mathrm{MMS}}(r)u(r) = k^2 u(r)$ defines the smooth analytical potential
  \begin{equation}
    V_{\mathrm{MMS}}(r) = \bigl[k^2 - \theta'(r)^2\bigr] + \theta''(r)\cot\theta(r),
    \label{eq:si_mms}
  \end{equation}
  verifying $\mathcal{O}(h^{\TSixOrderNR{}})$ fourth-order RK4 phase convergence against exact $\delta_0$ across $N_r \in \{100, 200, 400, 800, 1600, 3200\}$ in NR mode, accompanied by $N_r = 3200$ fine-grid Richardson self-convergence in SR and SO modes.
\end{enumerate}

\input{data/si_tier0_table.tex}

\begin{figure}[htbp]
  \centering
  \includegraphics[width=0.90\textwidth]{figS1_analytical_oracles.pdf}
  \caption{Detailed error breakdown across exact analytical and MMS benchmarks: (a)~complex optical square-well $|t_\ell|$ and absorption cross-section $\sigma_{\mathrm{abs}}$ errors versus kinetic energy; (b)~Dirac $-100\;\mathrm{Ry}$ square-well errors per partial wave $\ell=1\text{--}8$ for $\kappa=-(\ell+1)$, $\kappa=+\ell$, and spin--orbit splittings; (c)~half-line P\"oschl--Teller phase-shift errors and Coulomb Stobbe $1s\to\varepsilon p$ dipole relative errors; (d)~MMS spatial step-refinement error showing empirical $\mathcal{O}(h^{\TSixOrderNR{}})$ RK4 convergence across NR (exact reference) and SR/SO (fine-grid Richardson reference) relative to $\mathcal{O}(h^2)$ scaling.}
  \label{fig:si_oracles}
\end{figure}

\FloatBarrier
```
