# Independent Referee Report (`fresh-referee-r2`) — *Computer Physics Communications* (CPiP)

**Manuscript Title:** *Taris: Standalone GPU-Accelerated Muffin-Tin Potentials, Relativistic Phase Shifts, and Multipole Matrix Elements for Multiple-Scattering Spectroscopies*  
**Program Version Reviewed:** `Taris` v0.1.7 (commit `bf89120`)  
**Scope Audited:** Main Manuscript (`main.pdf`, `main.tex`, `abstract.tex`, `s1_intro.tex`–`s6_concl.tex`, `mst_notation.sty`, `numbers.tex`, `refs.bib`, `cover_letter.txt`, `highlights.txt`), Supplementary Material (`supp.pdf`, `supp.tex`, `data/*.tex`, `REPRODUCE_ALL.sh`), all 19 Main + SI figures (`figures/*.png` and 140-DPI rendered PDF pages), and repository codebase (`CMakeLists.txt`, `pyproject.toml`, `README.md`, `LICENSE`, `include/`, `src/`, `python/`, `tests/`, `benchmarks/`).  

---

## Executive Assessment & Verdict

**Verdict:** **`MAJOR REVISION`**  
**Exact Issue Counts:** **`CRITICAL: 0`, `MAJOR: 7`, `MINOR: 8`**

### Summary of Technical Evaluation
`Taris` addresses a genuine software-engineering bottleneck in multiple-scattering electron and X-ray spectroscopies (PED/XPD, ARPEFS, LEED, XANES/EXAFS, EELS): decoupling single-site muffin-tin potential construction, relativistic continuum scattering ($t_\ell, t_\kappa$), and multipole radial matrix elements ($R^{E1}, R^{E2}$) from monolithic legacy Fortran suites (`MsSpec`/`PHAGEN`, `EDAC`, `MSCD`, `FEFF`) into a standalone, zero-Fortran C++17/C11-ABI/CUDA/Python library.

Cold read-only verification confirms that the **core numerical library, mathematical physics, and fairness disclosures are sound (`CRITICAL: 0`)**:
1. **Live test execution:** All C++ unit and adversarial tests pass under both Release (`ctest --test-dir build`: **7/7 passed** in 1.03 s) and AddressSanitizer + UndefinedBehaviorSanitizer (`ctest --test-dir build_asan`: **7/7 passed** in 2.74 s). The Python suite passes **117/118 tests** (172 subtests passed; 1 test legitimately skipped when external `FEFF6L` input is absent).
2. **Core MST & relativistic formalism:** The KKR free-electron propagator $\mathbf{G}_0(\tilde{k})$ (`s2_theory.tex:20`, Eq. 2), scattering path operator $\bm{\tau} = (\mathbf{I} - \mathbf{T}\mathbf{G}_0)^{-1}\mathbf{T}$ (`s2_theory.tex:23`, Eq. 3), photoemission cross section (`s2_theory.tex:25`, Eq. 4), $E1/E2$ continuum radial integral dimensions $a_0^{5/2}, a_0^{7/2}$ (`s2_theory.tex:27`, Eq. 5), $2\times 2$ radial Dirac system in Rydberg atomic units (`s2_theory.tex:48`, Eq. 11), $S$-matrix convention $t_\kappa = \mathrm{e}^{\mathrm{i}\delta_\kappa}\sin\delta_\kappa$ with Faulkner–Stocks mapping $t_\kappa^{\mathrm{FS}} = -t_\kappa/k$ (`s2_theory.tex:50–51`, Eq. 12), and relativistic exterior mass jump $M_{\mathrm{ext}}(V_0)$ across $R_{\mathrm{MT}}$ (`supp.tex:75–92`, Eqs. S1–S3; `src/core/continuum.cpp:414–431`; `src/gpu/taris_gpu.cu:1563–1647`) are mathematically consistent and verified against Tier-0 analytical oracles (spherical square well, 2-site MMS, Dirac square well, Dirac–Sommerfeld + Gordon–Stobbe hydrogenic photoionization, Pöschl–Teller Levinson continuity, and analytical Slater–Löwdin overlap).
3. **Benchmarking honesty & anti-leakage controls:** The manuscript transparently reports where native single-core Fortran `FEFF6L` (`0.038 s`) and 14-core CPU OpenMP (`26.6 ms` warm / `96.1 ms` cold) outperform GPU offload on small 55-atom ordered Cu (`s5_perf.tex:29–35`), separates non-SCF (`0.162 s`) from iterative SCF (`10.22 s`) `FEFF10`, benchmarks single-call `-O3` `PHAGEN` (`1.224 s`), reports both backward (`R_P = 0.0182`) and forward (`R_P = 0.9411`) `FEFF6L` agreement, quantifies Amdahl's-law end-to-end runtime share (`0.58%–1.23%` in 2D EDAC; `1.7%` in 63-site KKR FMS), discloses host load and one-time CUDA context initialization (`97–120 ms`), and includes $N_{\mathrm{ES}}=0$ nuisance controls plus 2-split frozen-alignment out-of-sample tests showing where Mode-B empty-sphere calibration does not generalize.

Nevertheless, **seven `MAJOR` discrepancies** in manuscript reporting, figure generation, code-to-paper synchronization, and SI reproducibility scripts must be corrected prior to publication. Every `MAJOR` finding below is localized to manuscript text, plotting/table scripts, or a single code/equation convention and requires no redesign of the C++/CUDA/Python engine.

---

## Detailed Audit by Checklist Category

### 1. Theory & Equations
- **Verified sound:**
  - `mst_notation.sty` macros (`\Gz`, `\Tm`, `\taumat`, `\Smat`, `\Hankel`, `\BesselJ`, `\BesselN`, `\Gaunt`, `\Rmt`, `\Vmtz`, `\imfp`, `\lmax`, `\alphaFS`) are used consistently across `s2_theory.tex` and `supp.tex` without conflicting local redefinitions.
  - Sign and conjugation of $\mathbf{G}_0(\tilde{k})$ (`s2_theory.tex:20`, Eq. 2) for $\mathbf{R}_{ij} = \mathbf{R}_i - \mathbf{R}_j$ and exciting-wave projection $[\mathbf{T}_0^{-1}\bm{\tau}^{0j}]$ (`s2_theory.tex:25`, Eq. 4) were independently verified numerically against the 2-site analytical s-wave multiple-scattering resolvent (`1.39e-17` residual).
  - Dirac and Koelling–Harmon exterior boundary matching with $M_{\mathrm{ext}} = 1 + (E_{\mathrm{Ha}} - V_0^{\mathrm{Ha}})/(2c^2)$ (`supp.tex:75–92`, Eqs. S1–S3) matches `src/core/continuum.cpp:414–431` and `src/gpu/taris_gpu.cu:1563, 1641–1646`, guaranteeing exact $\ell=0$ agreement between `sr` and `so` modes (`so_vs_sr_l0_diff = 3.60e-16`).
  - Norman neutral-sphere radii (`s2_theory.tex:29`, Eq. 6) with overlap scaling $R_{\mathrm{MT},i} = (1+\alpha_{\mathrm{ov}})\min(R_{\mathrm{N},i}, R_{\mathrm{cap},i})$ and `r_ws_max_bohr = 5.0` cap match `src/core/muffintin.cpp:1022–1077`.
  - Muffin-tin flatness metric $E_{\mathrm{MT}}$ (`s2_theory.tex:31`, Eq. 7) matches the midpoint shell-variance estimator in `src/core/muffintin.cpp:1463–1492` (`coulomb_var` + `v_tot_var`).
  - Decoupling between internal Hedin–Lundqvist / Dirac–Hara complex optical absorption $-\mathrm{i}W(r;E)$ (`src/core/exchange_corr.cpp:365–512`, Quinn–Lundqvist + Penn single-pole quadrature) and external empirical/tabulated TPP-2M $\lambda_{\mathrm{IMFP}}(E)$ (`python/taris/imfp.py:61–158`; `s2_theory.tex:36–46`, Eqs. 9–10) is accurately described.
- **Discrepancy found:** See **`MAJOR-4`** (`E_{\mathrm{F,tr}}` in static $X\alpha$).

### 2. Code-to-Paper Exactness
- **Verified sound:**
  - Table 1 (`s3_architecture.tex:12–34`): zero-Fortran pure C++17/C11-ABI core (`include/taris/taris.h`, tested in `tests/cpp/test_c11_abi.c` with `-std=c11`), `pybind11` bindings, persistent device arena + CUDA streams (`src/gpu/taris_gpu.cu:62–215`), symmetry prototype deduplication (`src/core/muffintin.cpp:748–924`), and export adapters (`MsSpec` `fort.24`/`fort.55`, `EDAC` `.pot`/`.ps`, `MSCD` `.ps`, `FEFF` `phase.bin`/`pot.bin`, `Korringa`, `NOMAD` JSON/HDF5, Textual TUI).
  - High-$\ell$ promotion and dynamic RK4 norm rescaling: `src/gpu/taris_gpu.cu:1203` uses `rescale_thresh = 1e10f` in `FP32` and `1e80` in `FP64` (CPU `src/core/continuum.cpp` uses `1e80`), and `src/gpu/taris_gpu.cu:2736` promotes channels with `l >= 14` (`l_promote_thresh = 14`) from `FP32` to `FP64`, matching `s3_architecture.tex:9, 52` and SI Algorithms S3–S4 (`supp.tex:195–245`).
  - `max_unitarity_err` (`include/taris/taris.h:291`, `src/core/continuum.cpp:1985–2010`, `src/gpu/taris_gpu.cu:2885–2910`): enforces $|S_\ell| = |1 + 2\mathrm{i}t_\ell| = 1$ for real potentials (`<= 3.33e-16` in `FP64`, `<= 8.11e-7` in `gpu_mixed`) and $|S_\ell| \le 1$ for absorptive optical potentials.
  - Absorber final-state core-hole relaxation (`ipot=0` relaxed vs `ipot>=1` unrelaxed ground-state bulk sites) and thread-safe LRU `ScfCache` (capacity 256, keyed by `(Z, q, rel, alpha, hole_n, hole_l, hole_q)` in `src/core/taris_api.cpp:36–105`) match `s3_architecture.tex:38–44`.
  - 55-dimensional $\mathrm{SO}(3)$-invariant site descriptor (`python/taris/descriptors.py:19–195`: $12 + 8 + 10 + 20 + 5 = 55$ features) matches SI Section S4 (`supp.tex:251–258`).
- **Discrepancies found:** See **`MAJOR-4`**, **`MAJOR-5`**, **`MAJOR-6`**, and **`MINOR-7`**.

### 3. Numbers, Fairness, Leakage & Negative Results
- **Verified sound:**
  - All 469 macros in `paper/pub1_cpc/numbers.tex` match `scripts/make_pub1_artifacts.py` and underlying JSON archives (`warm_scaling_results.json`, `pure_upstream_speed_results.json`, `e2e_ms_runtime_share.json`, `mode_b_leakage_audit.json`, `tier0_analytical_results.json`, `v011_bulletproof_results.json`, `v014_diamond_zincblende_xanes_eels.json`).
  - All numerical claims in `cover_letter.txt` and `abstract.tex` (`26.6 ms` warm 14-core CPU / `50.9 ms` GPU on 55-atom Cu; `0.038 s` `FEFF6L`; `0.162 s` non-SCF vs `10.22 s` SCF `FEFF10`; `1.224 s` single-call `-O3` `PHAGEN`; `103.5 ms` GPU vs `1511.7 ms` 14-core CPU = `14.6x` warm and `205.7 ms` vs `1857.2 ms` = `9.0x` cold on 1000-atom disordered Cu; `0.58%–1.23%` and `1.7%` Amdahl shares; `97–120 ms` cold CUDA init) match `numbers.tex` and Main Tables 2–3 / SI Tables S8–S13 verbatim.
- **Discrepancies found:** See **`MAJOR-1`**, **`MAJOR-2`**, and **`MINOR-2`**.

### 4. Citations & Novelty
- **Verified sound:**
  - All 74 BibTeX entries in `paper/pub1_cpc/refs.bib` were checked for duplicates (`0` duplicates), missing keys (`0` missing), and bibliographic accuracy. Specifically verified: `Sebilleau2006` (*J. Phys.: Condens. Matter* **18** (2006) R175–R230), `Sebilleau2011` (*Comput. Phys. Commun.* **182** (2011) 2567–2579), `Sebilleau2018` (*Springer Proc. Phys.* **204** (2018) 3–34), `Huff1997` (*Phys. Rev. B* **56** (1997) 1540–1550), `Stobbe1930` (*Ann. Phys.* **399** (1930) 661–715), `Tanuma1991a/1991b/1994/2011`, `Wood1978` (*Phys. Rev. B* **18** (1978) 2701–2711), `Kas2021` (*J. Synchrotron Radiat.* **28** (2021) 1801–1810), `Ewels2016` (*Microsc. Microanal.* **22** (2016) 717–724), `XASLIB`, `Draxl2019` (*J. Phys. Mater.* **2** (2019) 036001), and `Scheidgen2023` (*J. Open Source Softw.* **8** (2023) 5388).
  - Novelty claims in `abstract.tex`, `s1_intro.tex:29–39`, `s6_concl.tex`, and `cover_letter.txt` are appropriately bounded as a standalone non-self-consistent Mattheiss single-site library (explicitly distinguishing full SCF codes such as `FEFF9/10`, `SPR-KKR`, `JuKKR`, `MuST`, and `FDMNES` as out-of-scope upstream levels of theory).
- **Discrepancy found:** See **`MINOR-8`** (`refs.bib` internal header comment and uncited `Tanuma1993`).

### 5. Visual & Layout Check
- **Verified sound:**
  - `main.log` and `supp.log` compile with **0 Overfull `\hbox`**, **0 undefined citations/references**, and **0 BibTeX warnings**.
  - `fig0_architecture_overview.png`, `fig1_tier0_oracles.png`, `fig3_ped_arpefs_validation.png`, `fig8_tui_workbench.png`, `figS1`–`figS4`, `figS7`, `figS8`, `figS10`, and `figS11` have legible typography, clean axes, no debug strings, and zero floating/clipped atoms.
- **Discrepancies found:** See **`MAJOR-2`** (Fig. 6c legend/control), **`MAJOR-3`** (SI Fig. S5 / `figS6` panel-vs-caption mismatch), and **`MINOR-1` through `MINOR-6`**.

### 6. CPC CPiP Program Summary & Editorial Standards
- **Verified sound:**
  - CPC Program Summary (`main.tex:46–60`) includes all standard CPiP metadata fields (Program Title, Licensing provisions, Programming language, External routines/libraries, Nature of problem, Solution method, Restrictions & unusual features).
  - `highlights.txt` contains 5 bullet lines of lengths `79, 77, 76, 72, 75` characters (all strictly $\le 85$ characters including bullet prefix).
  - License `GPL-3.0-or-later` is consistent across `LICENSE`, `pyproject.toml:9`, `README.md:198,205`, `main.tex:50,98`, `supp.tex:526`, and `cover_letter.txt:20`.
  - Declaration of Generative AI and AI-assisted technologies (`main.tex:93–95`) is present and compliant with Elsevier policy.
- **Discrepancy found:** See **`MAJOR-7`** (broken CLI commands and nonexistent script in SI Section S9 reproducibility instructions).

---

## Enumerated Findings (`CRITICAL` / `MAJOR` / `MINOR`)

### CRITICAL Issues (`0`)
None.

---

### MAJOR Issues (`7`)

#### `MAJOR-1` — Single-Energy Radial Matrix Elements Mislabeled as Cluster-Propagated Pendry $R_P$ in Main Text
- **Location:** `paper/pub1_cpc/s4_validation.tex:48` (`main.pdf` p. 15, Section 4.4); cf. `paper/pub1_cpc/scripts/make_pub1_artifacts.py:150–151` and `paper/pub1_cpc/data/v011_bulletproof_results.json` (`M8_xas_and_leed`).
- **Evidence:** `s4_validation.tex:48` states:
  > *"For $\mathrm{Cu}\;2p\to d$ dipole X-ray absorption at $100\;\mathrm{eV}$ using the ground-state initial core orbital (Final-State Rule), substituting \Taris{} into \MsSpec{} yields $R_P = \MEightXasTarD{}$ versus $\MEightXasMsD{}$ for native \code{PHAGEN}..."* (rendering as *"yields $R_P = 0.1705$ versus $0.1326$ for native `PHAGEN`"*).
  
  In `scripts/make_pub1_artifacts.py:150–151`, `\MEightXasTarD` (`0.1705`) is `abs(m8['xas_taris_fort55_e1_at_100ev'][1])` and `\MEightXasMsD` (`0.1326`) is `abs(m8['xas_msspec_e1_at_100ev'][1])`. These quantities are **not** Pendry reliability factors $R_P$ (which cannot be defined at a single energy point $100\;\mathrm{eV}$), nor are they multiple-scattering XAS spectra obtained by substituting `Taris` into `MsSpec`; they are the single-site `fort.55`-converted $|R_{2p\to\varepsilon d}^{E1}|$ dipole radial matrix-element magnitudes at $100\;\mathrm{eV}$.
- **Required Fix:** Rewrite `s4_validation.tex:48` to report these values accurately as single-site `fort.55` dipole radial matrix-element magnitudes $|R_{2p\to\varepsilon d}^{E1}|$ (with their `fort.55` units/convention and the physical reason for the ground-state vs. relaxed-potential amplitude difference), removing the false `$R_P =$` attribution.

#### `MAJOR-2` — Open-Lattice Tetrahedral Cluster Atom Count Misstated (`47` Real Atoms vs. `63` Total Sites) and False `+16 ES` Legend / Missing Zero-ES Control in Main Fig. 6c & SI Table S6
- **Location:** `paper/pub1_cpc/s4_validation.tex:61, 66`, `paper/pub1_cpc/supp.tex:323, 332–336, 365`, `paper/pub1_cpc/figures/fig6_v014_empty_spheres.png` (`main.pdf` p. 16, panel c), and `paper/pub1_cpc/scripts/make_pub1_v014_figure.py:165`; cf. `paper/pub1_cpc/data/v014_diamond_zincblende_xanes_eels.json` and `paper/pub1_cpc/figures/fig6_v014_empty_spheres.csv`.
- **Evidence:**
  1. **Atom count (`47` vs. `63`):** In `data/v014_diamond_zincblende_xanes_eels.json` and `figures/fig6_v014_empty_spheres.csv`, all four tetrahedral clusters (`diamond_c`, `diamond_si`, `zb_gaas`, `zb_zns`) have **`n_real = 47` nuclear sites** (`47` real atoms + `16` interstitial empty spheres = `63` total scattering sites, matching `data/e2e_ms_runtime_share.json` `"kkr_fms_63site_42e_xanes_e2e": {"n_sites": 63}`). However, `s4_validation.tex:61` describes the unaugmented clusters as *"63-atom clusters"*, `s4_validation.tex:66` says *"(+16 $Z=0$ spheres) across four 63-atom tetrahedral solids"*, and SI Table S6 (`supp.tex:332–336`, `\label{tab:si_es}`) lists **`$N_{\mathrm{real}} = 63$`** alongside **`$N_{\mathrm{ES}}$ (A/B) = `16 / 16` and `16 / 0`** (falsely implying $63 + 16 = 79$ total sites).
  2. **False `+16 ES` legend on ZnS Mode-B curve in Main Fig. 6c:** In `scripts/make_pub1_v014_figure.py:165` (`figures/fig6_v014_empty_spheres.png` panel c), the hardcoded legend string labels the orange Mode-B ZnS curve **`In-sample calibrated (+16 ES)`**, directly contradicting `s4_validation.tex:77` (*"Mode B selects $N_{\mathrm{ES}} = 0$ on Si, GaAs, and ZnS"*), SI Table S6 (`16 / 0`), SI Fig. S7d (`Calibrated +0 ES`), and `v014_diamond_zincblende_xanes_eels.json` (`zb_zns.n_es_mode_b == 0`).
  3. **Unplotted zero-ES nuisance control claimed in captions:** `s4_validation.tex:66` (*"alongside zero-empty-sphere nuisance controls"*) and `supp.tex:365` (*"including $N_{\mathrm{ES}}=0$ nuisance controls"*) claim $N_{\mathrm{ES}}=0$ nuisance-control curves are plotted in Fig. 6c and SI Fig. S7, whereas neither script plots `nuisance_only_0_empty_spheres` (on ZnS/Si/GaAs Mode B happens to select $0$ ES, while on Diamond C in SI Fig. S7a only `No ES`, `Physics-only +16 ES`, and `Calibrated +16 ES` appear).
- **Required Fix:** Correct `63-atom` / `$N_{\mathrm{real}} = 63$` to `47-atom` (`47` real atoms, `63` total sites with `+16` empty spheres) in `s4_validation.tex:61, 66` and `supp.tex:323, 332–336`; fix the ZnS Mode-B legend in `scripts/make_pub1_v014_figure.py:165` dynamically using `n_es_mode_b` (`+0 ES`); and either plot the `nuisance_only_0_empty_spheres` curve in Fig. 6c / SI Fig. S7 or align both captions with the curves actually plotted.

#### `MAJOR-3` — SI Figure S5 (`figS6_empty_spheres_bo.png`) Prose and Caption Describe a Different Figure Than Plotted
- **Location:** `paper/pub1_cpc/supp.tex:321–322, 346–352` (`supp.pdf` p. 13, Figure S5) vs. `paper/pub1_cpc/figures/figS6_empty_spheres_bo.png` and `paper/pub1_cpc/scripts/make_pub1_si_showcase_figures.py:157–182`.
- **Evidence:** In `figures/figS6_empty_spheres_bo.png`:
  - Panel (a) plots three systems (`Si (35 at.)`, `GaAs (29 at.)`, `S/Ni(001) (33 at.)`) and contains **no** `Cu(111)` bar.
  - Panel (c) is titled **`(c) Zero-ES control & held-out generalization`** and plots 4-bar out-of-sample XANES/EELS $R_P$ comparisons across `Diamond C`, `Diamond Si`, `ZB GaAs`, and `ZB ZnS`.
  
  However, `supp.tex:321–322` and caption `supp.tex:348–352` still describe a superseded figure layout: they state that panel (a) includes *"with close-packed $\mathrm{Cu}(111)$ control ($N_{\mathrm{ES}}=0$)"* and that panel (c) shows *"in-sample $(\alpha_{\mathrm{at}}, \Delta V_0)$ calibration in MSCD ($N_{\mathrm{ES}}=0$) for $\mathrm{Cu}(111)\;3p$ [25, 12] and $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)\;1s$ [28, 29, 12]"*.
- **Required Fix:** Update `supp.tex:321–322` and the caption at `supp.tex:348–352` so that panels (a), (b), and (c) accurately describe the plotted bars and held-out generalization panel in `figS6_empty_spheres_bo.png`.

#### `MAJOR-4` — Unimplemented Static-$X\alpha$ Branch Claimed for Internal Fermi Reference $E_{\mathrm{F,tr}}$
- **Location:** `paper/pub1_cpc/s2_theory.tex:30`, `paper/pub1_cpc/supp.tex:119`, and `paper/pub1_cpc/supp.tex:182` (Algorithm S2, line 17) vs. `src/core/muffintin.cpp:1526–1528`.
- **Evidence:** All three manuscript/SI passages state that the internal Fermi reference $E_{\mathrm{F,tr}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ reduces to *"$\tfrac{1}{2}V_{\mathrm{MT,0}}$ in the pure static $X\alpha$ model"*. Inspection of `src/core/muffintin.cpp:1528` (`model.ef_tr_ry = model.v_cons_ry + kf_int * kf_int;` with no `XcType::XAlphaReal` conditional anywhere in `src/` or `python/`) and live execution of `taris.muffintin.build_muffintin(..., xc="xalpha")` on fcc Cu confirm `ef_tr_ry = -0.2761 Ry` (identical to `hl`), whereas $\tfrac{1}{2}V_{\mathrm{MT,0}} = -0.4970\;\mathrm{Ry}$ (a $\sim 3.0\;\mathrm{eV}$ difference).
- **Required Fix:** Remove the parenthetical claim that `Taris` sets $E_{\mathrm{F,tr}} = \tfrac{1}{2}V_{\mathrm{MT,0}}$ in static $X\alpha$ mode across `s2_theory.tex:30`, `supp.tex:119`, and `supp.tex:182` (noting instead that legacy `PHAGEN` uses $\tfrac{1}{2}V_{\mathrm{MT,0}}$ under `ixc=1` while `Taris` uniformly uses $V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$, unless an explicit legacy flag is added).

#### `MAJOR-5` — Mode-A Empty-Sphere Regularizer Weights in Section 3.4 Differ From Implemented Code and Benchmark Scripts
- **Location:** `paper/pub1_cpc/s3_architecture.tex:55` vs. `python/taris/optimize.py:134, 390`, `benchmarks/run_v014_diamond_zincblende_xanes_eels.py:424`, and `paper/pub1_cpc/scripts/make_pub1_v014_figure.py:92`.
- **Evidence:** `s3_architecture.tex:55` states that Mode-A minimizes
  $$\mathcal{L}_{\mathrm{A}}(\bm{\theta}_{\mathrm{A}}) = w_{\mathrm{MT}}\frac{E_{\mathrm{MT}}}{3\;\mathrm{eV}} + w_{\mathrm{frac}} f_{\mathrm{void}} + w_{\mathrm{ov}}(4\bar{\alpha}_{\mathrm{ov}})^2 + w_{\mathrm{pars}}\frac{N_{\mathrm{ES}}}{N_{\mathrm{real}}}$$
  *"with weights $(1.0, 0.35, 0.25, 0.15)$"*. In `python/taris/optimize.py:134` (`evaluate_muffin_tin_loss`) and `python/taris/optimize.py:390` (`optimize_empty_spheres`), the actual default weights—called without override in all v0.1.4/v0.1.7 benchmark and figure scripts—are **`(1.0, 1.0, 0.35, 0.35)`**.
- **Required Fix:** Update `s3_architecture.tex:55` to state the exact weights `(1.0, 1.0, 0.35, 0.35)` used in `python/taris/optimize.py` and in all reported Mode-A benchmarks.

#### `MAJOR-6` — Algorithm S1 Claims a Finite-Nucleus Radius $R_{\mathrm{nuc}}(Z)$ Whereas `atomic_scf.cpp` Implements a Point Nucleus
- **Location:** `paper/pub1_cpc/supp.tex:137` (Algorithm S1, line 4) vs. `src/core/atomic_scf.cpp:193–199, 427, 555–586` and `paper/pub1_cpc/supp.tex:278` (Eq. S7).
- **Evidence:** Algorithm S1 line 4 reads: *"Initialize 900-point logarithmic mesh $r_p = r_0 \mathrm{e}^{ph}$, **finite-nucleus radius $R_{\mathrm{nuc}}(Z)$**, and Green–Sellin–Zachor trial potential"*. Direct inspection of `src/core/atomic_scf.cpp` (and repository-wide search across `include/` and `src/`) shows no finite-nucleus model anywhere in `Taris`: `atomic_scf.cpp:197` evaluates the point-nucleus Coulomb potential `(-z_d + q_in[i]) / r[i] + w_out[i]`, and `atomic_scf.cpp:427` uses the point-nucleus relativistic origin exponent $\gamma = \sqrt{\kappa^2 - (Z\alpha_{\mathrm{FS}})^2}$ (which is why Tier-0 Oracle 3 in `supp.tex:278` Eq. S7 matches the analytical point-nucleus Dirac–Sommerfeld eigenvalue to $3.86\times 10^{-7}$).
- **Required Fix:** Replace *"finite-nucleus radius $R_{\mathrm{nuc}}(Z)$"* in `supp.tex:137` with the actual point-nucleus Coulomb boundary condition ($\gamma = \sqrt{\kappa^2 - (Z\alpha_{\mathrm{FS}})^2}$).

#### `MAJOR-7` — Broken CLI Option (`--full`), En-Dash Ligature Corruption of CLI Commands, and Nonexistent Script in SI Section S9
- **Location:** `paper/pub1_cpc/supp.tex:528–532, 543, 546` (`supp.pdf` p. 23, Section S9 & Table S15) vs. `paper/pub1_cpc/REPRODUCE_ALL.sh:25–38` and `paper/pub1_cpc/scripts/`.
- **Evidence:**
  1. **Invalid `--full` flag:** `supp.tex:529` instructs users to run `./paper/pub1_cpc/REPRODUCE_ALL.sh --from-archived (or --full to rerun live benchmarks)`, whereas `REPRODUCE_ALL.sh:27, 35` accepts `--live` (default `--from-archived`) and exits with code `2` (`Unknown option: --full`) if `--full` is passed.
  2. **TeX `--` ligature corruption in PDF commands:** Because `supp.tex:528–532` typesets shell commands inside `\begin{quote}\scriptsize\ttfamily` under `\usepackage[T1]{fontenc}` (Latin/CM roman-style ligatures active in `\ttfamily` unless `verbatim`/`\verb` is used), every double hyphen `--` renders in `supp.pdf` p. 23 as a single en-dash `–` (`–from-archived`, `–full`, `cmake –build build`, `ctest –test-dir build –output-on-failure`), breaking copy-paste execution.
  3. **Nonexistent / misattributed generator scripts in Table S15:** `supp.tex:543` lists `scripts/run_mode_b_leakage_audit.py` as the generator for `data/mode_b_leakage_audit.json`, but no such file exists in the repository (`data/mode_b_leakage_audit.json` is generated by `scripts/run_fair_crosscode_and_e2e_benchmark.py`, as invoked in `REPRODUCE_ALL.sh:66`). In addition, `supp.tex:546` lists `scripts/make_pub1_si_figures.py` as the generator for `data/pub1_z103_audit.json`, whereas `scripts/run_pub1_z103_audit.py` generates that JSON (`REPRODUCE_ALL.sh:70`) and `make_pub1_si_figures.py` only reads it.
- **Required Fix:** Change `--full` to `--live` in `supp.tex:529` (or accept `--full` as an alias in `REPRODUCE_ALL.sh`), typeset the Section S9 shell block with `\begin{verbatim}` (or `{-}{-}`) so `--` renders as two ASCII hyphens, and update lines `543` and `546` of Table S15 to `scripts/run_fair_crosscode_and_e2e_benchmark.py` and `scripts/run_pub1_z103_audit.py`.

---

### MINOR Issues (`8`)

#### `MINOR-1` — Panel Label `(c)` Collides With Y-Axis Unit `(Å)` in Main Figure 5
- **Location:** `paper/pub1_cpc/figures/fig4_relativistic_and_optical.png` (`main.pdf` p. 15, Figure 5c; generated by `paper/pub1_cpc/scripts/make_pub1_figures.py:424`).
- **Evidence:** Visual inspection of `fig4_relativistic_and_optical.png` and rendered `main.pdf` p. 15 shows the bold `(c)` panel tag overlapping the `(Å)` unit at the top of the rotated y-axis label `Inelastic mean free path \lambda(E) (Å)`.
- **Recommendation:** Shift the `(c)` panel tag slightly left/up (`x=-0.16, y=1.06`) or shorten the y-axis label to `IMFP \lambda(E) (Å)`.

#### `MINOR-2` — Hardcoded $\ell_{\max}=25$ X-Tick Labels in Main Figure 7b Contradict Table 3 ($\ell_{\max}=26, 27$)
- **Location:** `paper/pub1_cpc/figures/fig5_gpu_precision_and_scaling.png` (`main.pdf` p. 18, Figure 7b; `paper/pub1_cpc/scripts/make_pub1_fig5_warm.py:141–142`) vs. `paper/pub1_cpc/data/main_perf_table.tex` (Table 3) and `paper/pub1_cpc/s5_perf.tex:24`.
- **Evidence:** `make_pub1_fig5_warm.py:141–142` hardcodes `Disord. N=500 (10E, \ell_{max}=25)` and `Disord. N=1000 (20E, \ell_{max}=25)`, whereas `data/warm_scaling_results.json`, Main Table 3, and `s5_perf.tex:24` show $\ell_{\max}=26$ for disordered $N=500$ (`10E`) and $\ell_{\max}=27$ for disordered $N=1000$ (`10E` and `20E`).
- **Recommendation:** Read `lmax` dynamically from `warm_scaling_results.json` (or update the strings to `26` and `27`) in `make_pub1_fig5_warm.py`.

#### `MINOR-3` — SI Figure S11b Plots `FP32` VRAM (`42.2 MiB`) Under Legend `"GPU FP32 / Mixed VRAM"` While Omitting `gpu_mixed` (`56.0 MiB`)
- **Location:** `paper/pub1_cpc/figures/figS5_memory_and_promotion.png` (`supp.pdf` p. 23, Figure S11b; `paper/pub1_cpc/scripts/make_pub1_si_figures.py:362`) vs. `paper/pub1_cpc/supp.tex:516` and Table S10 (`data/si_perf_table.tex`).
- **Evidence:** `make_pub1_si_figures.py:362` plots only `v_fp32` (`42.2 MiB` at $N=1000$) labeled `"GPU FP32 / Mixed VRAM (MiB)"`, omitting `gpu_mixed` (`56.0 MiB` at $N=1000$, which exceeds `GPU FP64`'s `49.1 MiB` because mixed precision allocates both `FP32` and `FP64` potential buffers when $\ell \ge 14$ promotes), even though the caption (`supp.tex:516`) quotes `<= 56.0 MiB`.
- **Recommendation:** Plot `gpu_mixed` as a separate curve in `make_pub1_si_figures.py:362` so the `56.0 MiB` peak cited in the caption and Table S10 is visible on the chart.

#### `MINOR-4` — Main Figure 3 Caption Writes Modulus `$|\cdot|$` for Signed Diverging Stereogram Residuals
- **Location:** `paper/pub1_cpc/s4_validation.tex:30` (`main.pdf` p. 11, Figure 3 caption) vs. `paper/pub1_cpc/figures/fig2_stereograms.png` (`scripts/make_pub1_figures.py`).
- **Evidence:** `s4_validation.tex:30` defines Column 3 as *"normalized residuals $|\mathrm{norm}(\mathrm{Taris}) - \mathrm{norm}(\mathrm{Native})|$"*, whereas Column 3 of `fig2_stereograms.png` plots the signed diverging residual $\Delta(I/I_{\max}) = \mathrm{norm}(\mathrm{Taris}) - \mathrm{norm}(\mathrm{Native})$ on $[-0.31, +0.31]$.
- **Recommendation:** Replace `|\mathrm{norm}(\mathrm{Taris}) - \mathrm{norm}(\mathrm{Native})|` with `\Delta(I/I_{\max}) = \mathrm{norm}(\mathrm{Taris}) - \mathrm{norm}(\mathrm{Native})` in `s4_validation.tex:30`.

#### `MINOR-5` — SI Figure Filename/Numbering Inversion (`figS5` Placed as Fig. S11), Raw LaTeX Label Strings in Table S12 Caption, and Oversized `\code` Font in Dense SI Tables
- **Location:** `paper/pub1_cpc/supp.tex:23, 511, 548` and `paper/pub1_cpc/data/si_pure_upstream_table.tex:89` (`scripts/make_pub1_artifacts.py`, `supp.pdf` pp. 21–23).
- **Evidence:**
  1. `figS5_memory_and_promotion.pdf` is included at `supp.tex:511` after `figS6`–`figS11`, causing `figS6..figS11` to render as **Figures S5–S10** and `figS5` to render as **Figure S11**.
  2. `data/si_pure_upstream_table.tex:89` (Table S12 caption on `supp.pdf` p. 22) contains raw internal LaTeX label identifiers in reader-facing prose: `(Suite D; labeled tab:si_e2e_scf / tab:si_scf)`.
  3. `supp.tex:23` defines `\newcommand{\code}[1]{\texttt{\small #1}}` with hardcoded `\small` (`10pt`), making monospace tokens (`PHAGEN`, `-O3`, `pot+xsph`, `SCF 4.0`) render nearly twice as large as surrounding `6.3pt` text inside Tables S11 and S12 (`supp.pdf` pp. 21–22).
- **Recommendation:** Use `\texttt{#1}` (relative to active font size) for `\code` in `supp.tex:23`, replace `labeled tab:si_e2e_scf / tab:si_scf` in `make_pub1_artifacts.py` with `Table~\ref{tab:si_e2e_scf}`, and optionally rename `figS5`–`figS11` in display order.

#### `MINOR-6` — Low Color Contrast Between `Ga` and `As` Spheres in SI Figure S8b (`figS9_cluster_gallery_raytraced.png`)
- **Location:** `paper/pub1_cpc/figures/figS9_cluster_gallery_raytraced.png` (`supp.pdf` p. 16, Figure S8b; `paper/pub1_cpc/scripts/make_pub1_si_showcase_figures.py:394`).
- **Evidence:** `Ga` (`#8B5CF6`) and `As` (`#6D28D9`) are both medium-dark violet tones that become nearly indistinguishable under 3D specular shading and in the legend of panel (b) (note also that panel (b) centers on a Ga absorber whereas Table S7 row `gaas_zb_3d_bo_es` uses an As absorber `As16Ga13X10`).
- **Recommendation:** Assign distinct hues to `Ga` and `As` in `make_pub1_si_showcase_figures.py:394` and note the central site in the caption.

#### `MINOR-7` — Off-by-One Promotion Threshold Label (`l > 14` vs. `l >= 14`) in TUI Status String and `README.md`
- **Location:** `python/taris/tui/app.py:1349` (visible in `figures/fig8_tui_workbench.png` / `figS11_tui_workbench_gallery.png` as `(l>14:0)`) and `README.md:127` vs. `src/gpu/taris_gpu.cu:2736` (`l >= l_promote_thresh` with `l_promote_thresh = 14`).
- **Evidence:** The CUDA dispatcher promotes all partial waves with $\ell \ge 14$ (as stated in `s3_architecture.tex:52` and SI Algorithm S4), whereas the TUI label (`app.py:1349`) and `README.md:127` display `l>14` / `\ell > 14`.
- **Recommendation:** Change `l>14` to `l>=14` in `python/taris/tui/app.py:1349` and `\ell > 14` to `\ell \ge 14` in `README.md:127`.

#### `MINOR-8` — Internal Audit Workflow Header and Uncited `Tanuma1993` Entry in `refs.bib`
- **Location:** `paper/pub1_cpc/refs.bib:1–9` and `paper/pub1_cpc/refs.bib:342–350`.
- **Evidence:** Lines 1–9 of `refs.bib` contain internal audit notes (`Round-2 Deliverable: audit_deliverables/r2_refs_verified.bib`, `Prepared by: lit-auditor`, `Despont2006 intentionally removed...`) unsuitable for public journal source upload, and `Tanuma1993` (`refs.bib:342–350`) is uncited anywhere in `main.tex` or `supp.tex`.
- **Recommendation:** Strip lines 1–9 of `refs.bib` and either cite or remove `Tanuma1993`.

---

## Final Recommendation
**Verdict:** **`MAJOR REVISION`** (`CRITICAL: 0`, `MAJOR: 7`, `MINOR: 8`).  
The `Taris` software package is clean, fast, well-tested, and scientifically well-scoped for *Computer Physics Communications*. Addressing `MAJOR-1` through `MAJOR-7` (and the `MINOR` polish items) requires only straightforward manuscript, figure-script, and reproducibility-table updates, after which the paper will be ready for acceptance.
