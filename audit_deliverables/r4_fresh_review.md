# Independent Cold CPiP Referee Report — Taris v0.1.7 (`fresh-referee-r4`)

**Journal:** *Computer Physics Communications* — Computer Programs in Physics (CPiP)  
**Manuscript Title:** *Taris: A relativistic single-site scattering, optical self-energy, and radial matrix-element engine for electron and X-ray spectroscopies*  
**Author:** Mohammed Benaissa  
**Software Version / Commit Audited:** `v0.1.7` (`audit/cpc-v017-bulletproof`, commit `601f544`)  
**Review Protocol:** Cold, memoryless, strictly independent audit of `paper/pub1_cpc/` (`main.pdf`, `supp.pdf`, LaTeX sources, `numbers.tex`, `data/*.tex`, `data/*.json`, `figures/*`, `refs.bib`, `cover_letter.txt`, `highlights.txt`, `REPRODUCE_ALL.sh`) and repository code (`include/`, `src/`, `python/`, `tests/`, `CMakeLists.txt`, `pyproject.toml`, `README.md`, `LICENSE`, `CITATION.cff`), including live read-only execution of all compiled C++ Release, C++ ASan+UBSan, and Python `pytest` suites.

---

## Executive Assessment

`Taris` v0.1.7 is a well-engineered, self-contained C++20, CUDA, and Python single-site relativistic scattering, optical self-energy, and radial matrix-element library addressing a genuine duplication bottleneck across electron and X-ray multiple-scattering spectroscopy codes (`MsSpec`, `EDAC`, `MSCD`, `FEFF`, `Korringa`). The mathematical formulation, unit conventions, complex-conjugation/gauge adapters, perturbation-split CPU/GPU numerical architecture, analytical/MMS verification oracles, cross-code speed and accuracy comparisons, out-of-sample leakage controls, and open-data packaging (NeXus/HDF5 and NOMAD Metainfo) are rigorous, candid about unfavorable regimes, and reproducibly backed by executable tests and archived JSON artifacts.

No `CRITICAL` or `MAJOR` scientific, mathematical, algorithmic, or reproducibility defects were found. Only **three genuine `MINOR` factual/editorial discrepancies** (two hardcoded stale void-fraction literals in SI Table S6 contradicting `v014_empty_spheres_results.json`, a physical unit-header mismatch in the optional Textual TUI radial table `|E1| (Bohr)` / `|E2| (Bohr²)` vs. canonical $a_0^{5/2}$ / $a_0^{7/2}$, and a misdirected figure cross-reference in the SI EDAC Jacobi-convergence note) require 1-line corrections prior to final production.

---

## Detailed Audit Across the Six Verification Areas

### 1. Equations, Units, Signs, Conjugation, `mst_notation.sty`, and Algorithms S1–S6 vs. Source Code

- **`mst_notation.sty` & Canonical MST Typography (`paper/pub1_cpc/mst_notation.sty:1-70`, `main.tex:16`, `supp.tex:17`):** Verified clean loading in both Main and SI without conflicting local redefinitions (`\Gz = \mathbf{G}_0`, `\Tm = \mathbf{T}`, `\taumat = \bm{\tau}`, `\ii`, `\ee`, `\dd`, `\lmax`, `\Rmt`, `\Rnorm`, `\imfp`, `\alphaFS`). Main-text prose contains zero itemized lists, zero theorem boxes, zero leaked benchmark tags, and zero hype terminology.
- **Rydberg vs. Internal Hartree Scaling (`paper/pub1_cpc/s2_theory.tex:54-95`, `supp.tex:28-69` vs. `src/core/atomic_scf.cpp`, `src/core/continuum.cpp`, `src/gpu/taris_gpu.cu`):**
  - Manuscript equations are written consistently in Rydberg atomic units ($\hbar = 2m_e = 1$, $e^2 = 2$, $c = 2/\alphaFS \approx 274.072$).
  - Internal solvers convert to Hartree energies (`e_tot_ha = 0.5 * e_tot_ry`, `v_ha = 0.5 * v_ry`, `c_au = 1/alpha`, `two_c = 2 * c_au = c_Ry`), so $(E_{\mathrm{Ha}} - V_{\mathrm{Ha}})/c_{\mathrm{Ha}} = (E_{\mathrm{Ry}} - V_{\mathrm{Ry}})/c_{\mathrm{Ry}}$ and $M(r) = 1 + (E_{\mathrm{Ry}} - \Veff(r))/c_{\mathrm{Ry}}^2$ match Main Eqs. (2)–(3) and SI Eqs. (S1)–(S3) identically.
- **Boundary Logarithmic Derivatives & $\ell=0$ SR/SO Equivalence (`s2_theory.tex:60-76`, `supp.tex:44-58` vs. `src/core/continuum.cpp:277,366`, `src/gpu/taris_gpu.cu:1505-1560`):**
  - Koelling–Harmon exterior logarithmic derivative $L_\ell^{\mathrm{SR}}(\Rmt^+) = 2 M_{\mathrm{ext}}(\Vzero)\Phi_\ell(\Rmt)/P_\ell(\Rmt)$ and Dirac spinor matching $L_\kappa^{\mathrm{SO}}(\Rmt^+) = -(\kappa+1)/\Rmt + c M_{\mathrm{ext}}(\Vzero) Q_\kappa(\Rmt)/P_\kappa(\Rmt)$ match C++ and CUDA implementations term-for-term, yielding machine-precision $\ell=0$ vs. $\kappa=-1$ agreement ($7.44 \times 10^{-16}$ in Table S2).
- **Radial Matrix-Element Normalization & Cross-Code Gauge Adapters (`s2_theory.tex:89-95`, `supp.tex:60-96` Table S1 vs. `src/core/radial_integrals.cpp`, `include/taris/taris.h:358`, `python/taris/radial.py:54-169`, `python/taris/io/{msspec,edac,mscd,korringa}.py`):**
  - Bound states satisfy $\int_0^\infty (P_{n_c\kappa_c}^2 + Q_{n_c\kappa_c}^2)\,\dd r = 1$ ($[P_{n_c\kappa_c}] = a_0^{-1/2}$) and continuum states are normalized at $\Rmt$ to $P_\kappa(\Rmt)/\Rmt = j_\ell(k\Rmt) + \ii t_\kappa h_\ell^{(1)}(k\Rmt)$ ($[P_\kappa] = a_0$), giving $[R^{(1)}] = a_0^{5/2}$ and $[R^{(2)}] = a_0^{7/2}$ (verified against Stobbe's exact hydrogenic $1s \to \varepsilon p$ dipole oracle to $7.60 \times 10^{-6}$ relative error).
  - Table S1 conjugation and gauge factors match code: `MsSpec` conjugates $k_{\mathrm{PH}} = k^*$, $t_\kappa^{\mathrm{PH}} = t_\kappa^*$, and `fort.55` $[(R/t)\sqrt{k/\pi}]^*$ (`re >= 0` principal branch); `EDAC` uses $\ee^{+\ii kr}$ with channel order $[\ell_c+1, \ell_c-1]$ and Bohr-to-\AA{} scaling; `MSCD` unwraps $\re\,\delta_\ell$ (`711`) and $|R^{(1)}|, \arg(-R^{(1)})$ (`721`); `Korringa` exports dimensionless `"edac"` or $-t/k$ (`"kkr"`, \AA) plus zero-copy GPU pointers (`taris_tmatrix_get_device_ptrs`, return codes `0, 1, 90, 91`).
  - *See `MINOR-2` below regarding the TUI radial table column header units in `python/taris/tui/app.py:553`.*
- **Optical-Theorem Passivity Diagnostic (`s3_architecture.tex:32-44` Eq. (13) vs. `include/taris/taris.h:454-457`, `src/core/continuum.cpp:1788-1801`, `src/gpu/taris_gpu.cu:3256-3260`):** Exact match for both real-potential unitarity $|\im\,t_\kappa - |t_\kappa|^2|$ and absorptive Siegel-disk passivity $\max(0, |t_\kappa|^2 - \im\,t_\kappa)$.
- **Algorithms S1–S6 (`supp.tex:116-298`):** All six algorithms (Dirac–Slater SCF with GSZ startup and Anderson/Pulay DIIS in $rV(r)$ space; perturbation-split Mattheiss–L\"owdin GEMM + Norman/touching radii; plasmon-cusp-split Chebyshev Hedin–Lundqvist + Dirac–Hara + $X\alpha$; coupled $2\times 2$ RK4 continuum solver with $\ell \ge 14$ FP64 promotion; empirical TPP-2M/custom IMFP uniform intra-sphere damping override; Voronoi–Bayesian $Z=0$ empty-sphere optimization) match the C++20, CUDA, and Python implementations faithfully.

### 2. Numerical Consistency Across `numbers.tex`, Tables, JSON Archives, Main/SI Prose, Cover Letter, and Highlights

- **Macro & Table Generation (`paper/pub1_cpc/numbers.tex`, `data/*.tex`, `scripts/make_pub1_artifacts.py`):** All 469 macros in `numbers.tex` and all 7 generated `.tex` tables (`main_perf_table.tex`, `main_crosscode_speed_table.tex`, `si_tier0_table.tex`, `si_crosscode_table.tex`, `si_warm_perf_table.tex`, `si_perf_table.tex`, `si_pure_upstream_table.tex`) match their backing `data/*.json` archives cleanly.
- **NOMAD Showcase Manifest (`data/taris_nomad_showcase_manifest.json`, `benchmarks/taris_nomad_showcase.zip`, `supp.tex:472-475` Table S7):** Exact byte-for-byte agreement across bundle size (`1,878,130` bytes) and all 4 material entries (`cu001_ped_42at`, `si_es_bo_45sites`, `w4f_dirac_so_34at`, `cu_disordered_100at`), with 55 `SO(3)`-invariant descriptors per entry.
- **Live Test Verification (Read-Only):**
  - C++ Release (`build_repro`): **7/7 native test executables passed** (`oracles`, `atomic`, `muffintin`, `continuum`, `radial`, `adversarial`, `c11_abi`).
  - C++ Sanitizers (`build_asan`, `-fsanitize=address,undefined`): **7/7 native test executables passed** with zero memory or UB errors.
  - Python regression suite (`tests/python`, 118 collected tests): **`pytest` exit code 0 (`117 passed, 1 skipped`)**, matching SI Table S5 (`supp.tex:355`) and commit `601f544` (`supp.tex:345`).
- **`cover_letter.txt` & `highlights.txt`:** All claims in `cover_letter.txt` are consistent with the manuscript and repository; all 5 bullets in `highlights.txt` satisfy Elsevier's $\le 85$-character cap (`70`–`77` characters excluding leading `- `, `72`–`79` total).
- *See `MINOR-1` below regarding two hardcoded stale void-fraction literals in SI Table S6 (`supp.tex:408-409`).*

### 3. Benchmark Fairness, Leakage Controls, Amdahl's-Law E2E Share, Negative Disclosures, and Reproducibility (`REPRODUCE_ALL.sh` & Table S15)

- **Cross-Code Fairness (`s5_perf.tex`, Table 3, Fig. 8, SI Table S11):** External codes (`PHAGEN`, `FEFF6L`, `FEFF10`, `MsSpec`, `EDAC`, `MSCD`) are benchmarked as `-O3` compiled binaries in fair single-invocation runs (plus 10-worker parallel `PHAGEN` on disordered ensembles) with SCF caches disabled (`cache=False`) and persistent vs. cold CUDA startup costs (`~119 ms`, SI Table S9) reported separately.
- **Unfavorable / Negative Regimes Candidly Disclosed:**
  - Single-core Fortran `FEFF6L` (`38.4 ms`) is faster than single-thread `Taris` (`115.6 ms`) and GPU `Taris` (`44.5 ms`) on small ordered 55-atom Cu (`s5_perf.tex`, `abstract.tex`, `s6_concl.tex`, `cover_letter.txt`).
  - `Taris` CPU 14-thread OpenMP (`6.9–7.1 ms` on 42–50 atom Cu; `159–192 ms` on disordered $N=200$, 10E) outperforms GPU offload (`21.6–24.1 ms`; `344–433 ms`), with GPU crossover occurring only on large thermally disordered ensembles ($N = 500\text{--}1000$, 10E: `GPU FP32 = 89.1 ms` vs. `CPU 14T = 112.1 ms`, $1.26\times$; `GPU FP64 = 123.5 ms`, $0.91\times$, slower than 14-core CPU on consumer Ada silicon with 1:64 FP64 throughput).
  - Parameter-free Mode-A empty spheres do **not** improve near-edge $R_P$ on non-self-consistent Mattheiss Si, GaAs, or ZnS XANES/EELS; forward-scattering $|f(0, E)|$ vs. `FEFF6L` exhibits $R_P = 0.5624$ due to near-threshold $r_s^{\mathrm{int}}$ differences; and regular-only XAS radial exports omit the irregular atomic Green's-function term (`s4_validation.tex:62,71,85`).
- **Leakage Controls (`data/mode_b_leakage_audit.json`, `s4_validation.tex:85`, SI Table S14):** Both the zero-empty-sphere ($N_{\mathrm{ES}}=0$, tuning $(\alpha_{\mathrm{at}}, \Delta\Vzero)$ alone) nuisance control and two-split frozen-alignment out-of-sample (low-$E$ $\leftrightarrow$ high-$E$) tests are reported transparently, demonstrating that in-sample Mode-B selects $N_{\mathrm{ES}}=0$ on Si/GaAs/ZnS and that Mode-A generalizes better out-of-sample on GaAs and Si.
- **Amdahl's-Law E2E Runtime Share (`data/e2e_ms_runtime_share.json`, `s5_perf.tex`, SI Table S12):** Explicitly quantifies that single-site `Taris` preparation accounts for `0.3–1.8%` of ordered 2D stereograms, `9.1–19.4%` (`1.84 s` $\to$ `0.21 s`) of 47-atom KKR FMS XANES scans, and `54–68%` of single-scattering MD snapshots.
- **`REPRODUCE_ALL.sh` & SI Table S15 (`paper/pub1_cpc/REPRODUCE_ALL.sh`, `supp.tex:530-564`):** CLI flags (`--from-archived`, `--live`/`--full`, `--no-pdf`, `--help`) parse cleanly; all 19 referenced live-benchmark and figure/table generator scripts exist and write directly to `paper/pub1_cpc/data/` and `paper/pub1_cpc/figures/`.

### 4. `refs.bib` Cleanliness and Citation Grounding

- **`paper/pub1_cpc/refs.bib` (73 entries):** Zero duplicate keys, zero uncited entries, zero missing citations, and zero BibTeX or `xr-hyper` warnings in `main.blg`/`supp.blg`/`main.log`/`supp.log`.
- Primary canonical references are properly cited throughout: Hedin & Lundqvist (*Solid State Phys.* **23**, 1, 1969) for the excited-state plasmon-pole optical self-energy, Mattheiss (1964) and L\"owdin (1956) for overlapping-atom spherical averaging, Norman (1976) for neutrality radii, Koelling & Harmon (1977) for scalar-relativistic reduction, Pendry (1980) for $R_P$, Stobbe (1930) for hydrogenic photoionization, Tanuma–Powell–Penn (1991, 1994, 2011) for TPP-2M IMFP, Keller (1971) / Andersen (1975) / Jarlborg & Freeman (1979) / Gl\"otzel et al. (1980) for open-lattice empty spheres, and Sébilleau, Hatada & Ebert (2018) for unified MST spectroscopy formalism.

### 5. Visual and Ordering Quality of `main.pdf` (28 pp.) and `supp.pdf` (27 pp.)

All 28 rendered pages of `main.pdf` and all 27 rendered pages of `supp.pdf` were inspected visually alongside all 19 figure files:
- **Table & Figure Numbering Order:** Monotonically ordered in both documents (Main Tables 1–3, Main Figs. 1–8; SI Tables S1–S15, including S7 on p. 16 $\to$ S8 on p. 20 $\to$ S9 on p. 20 $\to$ S10 on p. 21; SI Figs. S1–S11). Zero overfull boxes overflow margins and zero panels clip text or data.
- **Specific Visual Checks:**
  - **Main Fig. 6c (`fig6_v014_empty_spheres.png`):** Cleanly distinguishes experimental XANES dots, No-ES, parameter-free Mode-A (+16 ES), zero-ES nuisance control ($N_{\mathrm{ES}}=0$), and ZnS in-sample Mode-B (+0 ES).
  - **Main Fig. 8a (`fig8_cross_code_speed.png`):** Log-scale horizontal bars clearly display fair single-call `-O3` timings with `FEFF6L` (`38.4 ms`) visibly ahead on 55-atom ordered Cu.
  - **SI Fig. S8b (`figS9_cluster_gallery_raytraced.png` panel b):** High chromatic/luminance contrast between Ga (emerald green `#16A34A`) and As (violet `#7C3AED`), and explicit hollow-site O–Cu bonds in panel (c).
  - **SI Fig. S9f (`figS10_viz_and_diagnostics.png` panel f):** Plots $|t_\ell(E)|$ showing Si $\ell=2$ rising above unity below $\sim 60\;\mathrm{eV}$ (`Si l=1` peaks at `0.975`), physically explained in both `s2_theory.tex:100` and the Fig. S9 caption ($\im(\Veff - \Vzero) > 0$ inside the dense atomic core relative to the complex-$k$ interstitial reference).
  - **SI Fig. S10 (`figS11_tui_workbench.png`):** Headless Textual TUI renders `(l≥14:0)` cleanly without glyph corruption (*see `MINOR-2` for the `#tbl-radial` unit header*).
  - **SI Fig. S11b (`figS5_memory_and_promotion.png` panel b):** Plots `GPU Mixed / TC VRAM (MiB)` (`56.0 MiB` at $N=1000$) alongside `GPU FP64` (`49.1 MiB`), `GPU FP32` (`42.2 MiB`), and `Promoted l >= 14 channels` (`7,874`), matching Table S10.

### 6. CPC CPiP Program Summary, License Consistency, and Generative-AI Disclosure

- **CPC CPiP Program Summary (`paper/pub1_cpc/main.tex:59-74`):** Complete and compliant with Elsevier CPiP mandatory fields (Program title, CPC Library link, Developer's repository link, Licensing provisions, Programming languages, Nature of problem, Solution method, Restrictions/unusual features, External routines/libraries).
- **License Consistency (`GPL-3.0-or-later`):** Verified 100% consistent across `LICENSE` (GNU GPL v3, 674 lines), `pyproject.toml:10`, `CITATION.cff:6`, `README.md:7,197,205`, `main.tex:64,99`, `supp.tex:530`, and `cover_letter.txt:16`.
- **Declaration of Generative AI (`paper/pub1_cpc/main.tex:106-109`):** Present, transparent, and compliant with Elsevier's AI-assisted technologies policy.

---

## Classified Issues Requiring Correction

### `CRITICAL` Issues (0)
None.

### `MAJOR` Issues (0)
None.

### `MINOR` Issues (3)

1. **`[MINOR-1]` Hardcoded stale void-fraction percentages in SI Table S6 contradict archived JSON (`paper/pub1_cpc/supp.tex:408-409` vs. `paper/pub1_cpc/data/v014_empty_spheres_results.json`)**
   - **Evidence:** In Table S6 (`\label{tab:si_es}`), the first four rows (`supp.tex:403-406`) pull `Void (%)` from generated `numbers.tex` macros, whereas the 35-atom `Si 2p, 100 eV` (`supp.tex:408`) and 29-atom `GaAs 3d, 120 eV` (`supp.tex:409`) rows pull `E_MT`, `\mathcal{L}_A`, and all `R_P` shifts from `numbers.tex` (`5.18 \to 3.23`, `2.36 \to 1.63`; `4.41 \to 2.02`, `2.14 \to 1.07`) **but hardcode** `$62.4\to 27.7$` and `$65.8\to 19.6$` in the `Void (%)` column. In the backing archive `paper/pub1_cpc/data/v014_empty_spheres_results.json` (`si.baseline_metrics.interstitial_frac = 0.638333...`, `si.best_metrics.interstitial_frac = 0.304166...`; `gaas.baseline_metrics.interstitial_frac = 0.67`, `gaas.best_metrics.interstitial_frac = 0.226666...`), the actual void percentages for those exact runs are **`63.8 \to 30.4`** (Si) and **`67.0 \to 22.7`** (GaAs).
   - **Fix:** Export `\EsPedSiVoidBase`, `\EsPedSiVoidOpt`, `\EsPedGaAsVoidBase`, and `\EsPedGaAsVoidOpt` in `paper/pub1_cpc/scripts/make_pub1_artifacts.py` and use them in `supp.tex:408-409` (matching the claim in Table S15 `supp.tex:557` of zero hand-typed table metrics).

2. **`[MINOR-2]` Dimensional unit labels in the Textual TUI radial matrix-element table (`python/taris/tui/app.py:553` and rendered screenshot `paper/pub1_cpc/figures/figS11_tui_workbench.png` / SI Fig. S10b)**
   - **Evidence:** Under Taris's canonical bound-state ($[P_{n_c\kappa_c}] = a_0^{-1/2}$) and spherical-Bessel continuum ($[P_\kappa] = a_0$ from $P_\kappa(\Rmt)/\Rmt = j_\ell + \ii t_\kappa h_\ell^{(1)}$) normalizations, `RadialIntegralsResult.e1` and `e2` have exact dimensions $a_0^{5/2}$ and $a_0^{7/2}$, as documented in `include/taris/taris.h:358`, `python/taris/radial.py:54-55`, Main Eq. (5) (`paper/pub1_cpc/s2_theory.tex:93`), and SI Eq. (S6) / Table S1 (`paper/pub1_cpc/supp.tex:60-66,77`). In `python/taris/tui/app.py:1399-1414`, `#tbl-radial` displays `np.linalg.norm(e1[ie])` and `np.linalg.norm(e2[ie])` directly without rescaling, yet `python/taris/tui/app.py:553` labels the DataTable columns `"|E1| (Bohr)"` and `"|E2| (Bohr²)"` (visible in SI Fig. S10b).
   - **Fix:** Update the column labels at `python/taris/tui/app.py:553` to `"|E1| (a0^5/2)"` (or `"|E1| (Bohr^5/2)"`) and `"|E2| (a0^7/2)"` (or `"|E2| (Bohr^7/2)"`) and regenerate `figS11_tui_workbench.{pdf,png}` via `scripts/make_pub1_tui_figure.py`.

3. **`[MINOR-3]` Misdirected figure cross-reference in SI EDAC Jacobi-convergence note (`paper/pub1_cpc/supp.tex:422`)**
   - **Evidence:** `supp.tex:422` states: *"all `\EDAC{}` curves in Main Fig.`~\Mref{fig:empty_spheres}` and Fig.`~\ref{fig:si_es_scans}` use Jacobi-converged iteration."* Main Fig. 6 (`\label{fig:empty_spheres}`, `paper/pub1_cpc/s4_validation.tex:79-83`) contains no EDAC curves (its three panels show the ray-traced Si+10 ES cluster, Mode-A 3D $E_{\mathrm{MT}}$ / void bars, and full-multiple-scattering K-edge XANES spectra from `solve_fms_ldos`); the Jacobi-converged EDAC polar and azimuthal PED curves appear in **SI Fig. S5b (`\ref{fig:si_es_bo}`, `supp.tex:416-420`) and SI Fig. S6 (`\ref{fig:si_es_scans}`, `supp.tex:424-428`)**.
   - **Fix:** Replace `Main Fig.~\Mref{fig:empty_spheres}` with `Fig.~\ref{fig:si_es_bo}` at `paper/pub1_cpc/supp.tex:422`.

---

## Final Referee Verdict

- **Verdict:** `MINOR REVISION`
- **Issue Counts:** `CRITICAL: 0, MAJOR: 0, MINOR: 3`
