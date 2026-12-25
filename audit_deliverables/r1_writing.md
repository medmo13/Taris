# Round 1 Independent Scientific Style, Prose, Canon & Visual Audit — `Taris v0.1.7` (*Computer Physics Communications*, CPiP)

**Auditor:** `style-writer` (Round 1 — Read-Only Audit)  
**Target Manuscript:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/paper/pub1_cpc/` (`main.tex`, `abstract.tex`, `s1_intro.tex`–`s6_concl.tex`, `numbers.tex`, `data/*.tex`, `supp.tex`, `cover_letter.txt`, `highlights.txt`)  
**Scanner Artifact:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/audit_deliverables/r1_scislop.json`  
**Rendered Visual Inspection Archive:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/audit_deliverables/fig_inspect/` (all 19 figure PDFs + 22 `main.pdf` pages + 24 `supp.pdf` pages rendered at 140 DPI and inspected visually)

---

## 1. Executive Summary

| Severity | Count | Key Themes |
| :--- | :---: | :--- |
| **CRITICAL** | **8** | (1) Anachronistic/misaligned experimental citation `Despont2006` for 1995 LBL `excupk01.txt` ARPEFS data; (2) Code-vs-paper off-by-one centrifugal promotion cutoff (`\ell > 14` claimed everywhere vs. `\ell \ge 14` executed in C++/CUDA, plus broken `fp32` rule in SI Algorithm 4); (3) Four mutually inconsistent formulas for `max_unitarity_err` telemetry across prose, Fig. 1, SI Algorithm 4, and C++ code; (4) Conflicting `Cu 55-atom (37E)` timings on the same page (`17.3 ms` in Table 3 vs. `30 ms` in Table 4 / Fig. 8a) due to undisclosed `\lmax=30` vs. `\lmax \le 12` mismatch; (5) Missing `mst_notation.sty` & dimensionally inconsistent `(\Tm, \Gz)` normalization note in Sec. 2; (6) Reference-code & legacy-filename bleed in Abstract, Program Summary, Intro, Architecture Fig. 1/Sec. 3, and Conclusions (14 `SciSlop` Critical L4 hits); (7) SI Table S6 / Fig. S5a / Table S7 conflating dimensionless BO composite `loss` with physical `E_MT (eV)` + hiding Diamond C Mode-B degradation (`R_P = 0.238` vs. `0.1883`); (8) Disconnected red O atom floating unbonded in mid-air in ray-traced gallery `Fig. S8(c)` (`figS9_cluster_gallery_raytraced.pdf`). |
| **MAJOR** | **8** | (1) Heavy C/CUDA/Python API, enum, CLI-flag, and filename dumps in main prose; (2) Promotional multiplier headlines (`807x`, `1398x` — especially misleading when `FEFF6L potph` runs in `39 ms` vs. `Taris` GPU `62 ms`) + AI-slop/sports terms (`beats`, `intricate`, `underscoring`, `Turnkey`, `adoption-ready`, `showcase`); (3) Main-figure visual & plot-hygiene defects across `Figs. 1–8` (`(a.u.)` on dimensionless `t_\ell`, white annotation box clipping `\ell=4` marker in `Fig. 2b`, unsigned non-uniform residual colorbars in `Fig. 3`, selective omission of `R_P = 0.510` in `Fig. 4c`, `imfp='tpp2m'` code string in `Fig. 5c`, colliding bar labels & Title-Case suptitles in `Fig. 6`); (4) SI figure visual & red-flag defects (`R_P = 0.777 -> 0.767`, `r = 0.21` failed `S/Ni(001)` scan in `Fig. S5c`, method-call titles in `Fig. S9`, conflicted `Cu(111)` `R_P` values); (5) Unexplained physics/protocol gaps (`16.3%` Cu `2p->d` XAS dipole gap, `50-at/297 eV` EDAC vs. `42-at/300 eV` MsSpec on `Cu(001)`, Mode-B in-sample fitting framing, `21.9–1524` vs. `22–1524 eV`); (6) Mis-cited SI table `\STab{tab:si_pure_acc}` (Table S14) instead of unreferenced `tab:si_scf` (Table S13) for atomic SCF timings + 15 other unreferenced labels; (7) Repo/metadata drift (`.zenodo.json` & `ROADMAP.md` stuck at `v0.1.3`, `docs/verification.md` & PR template stuck at `5` CTest targets vs. `6/6`, `GPLv3` vs. `GPL-3.0-or-later`, `v0.1.4`-era cached figures); (8) Pre-2023 CPC macro-redundancy (`v0.1.7` repeated 19× across prose/captions; 5-item ecosystem list repeated 6× in `main.pdf`; digit-by-digit Table 3 recitation in Sec. 5). |
| **MINOR** | **5** | (1) `main.log` `hyperref` Unicode PDF-string warnings (4) & `Underfull \hbox` warnings (7 across `main.log`/`supp.log`); (2) Banned `[!htbp]` float specifiers & font-distorting `\resizebox{\textwidth}{!}` in main/SI tables; (3) `highlights.txt` sports verb `beats` & run shorthand `Cu500x10E`; (4) Out-of-order figure filenames (`fig0..fig8` missing `fig7`, `fig5` = Fig. 7, two `figS1_*` files, missing `figS3`, `v013`/`v014` filename tags); (5) Minor math/unit typography (`\rho_i` volume vs. radial density, `\hbar c` in Eq. 9 after Rydberg units declaration, `\TOneMaxS = 1.000000` false precision, CRediT roles). |

---

## 2. Deterministic `audit_scislop.py` 5-Layer Scanner Breakdown

Command executed:
```bash
python3 /home/mohammed/.gemini/config/skills/scislop-manuscript-auditor/scripts/audit_scislop.py \
  /home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/paper/pub1_cpc \
  --main main.tex --si supp.tex \
  --json /home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/audit_deliverables/r1_scislop.json
```

- **Raw scanner counts:** `41 Critical`, `0 High`, `2 Medium`, `11 Low` (`L1: 5`, `L2: 0`, `L3: 0`, `L4: 15`, `L5: 34`).
- **Verification note on 26 L5 `Missing bibliography entry` hits:** `audit_scislop.py` checks for inline `\bibitem` declarations inside `main.tex`, whereas `main.tex` uses external BibTeX (`\bibliography{refs}` $\to$ `main.bbl`). Cross-checking `main.bbl`, `refs.bib`, `main.blg`, and `main.log` confirms all 26 keys in `refs.bib` are cited and compiled cleanly with zero BibTeX or undefined-citation warnings (and all 4 `\cite{...}` keys in `supp.tex` match its 4 inline `\bibitem` entries). **However**, manual Layer-3 verification uncovered a **CRITICAL citation-to-data provenance error on `Despont2006`** (`CRITICAL-01`).
- **All remaining 28 deterministic hits are 100% genuine:**
  - **L4 Critical (15):** Missing `\usepackage{mst_notation}` (`main.tex`); 13 reference-code bleeds in `abstract.tex:1` (`EDAC`, `MsSpec`), `main.tex:74,76` (`MsSpec`, `EDAC`, `FEFF`, `MsSpec-1.0`), `s1_intro.tex:9` (`MsSpec`, `EDAC`, `FEFF`), and `s6_concl.tex:3,5` (`MsSpec`, `EDAC`, `FEFF` ×2); 1 legacy filename leak `tmatrix.tl` in `s3_architecture.tex:20`.
  - **L1 Medium (2):** AI-slop terms `intricate` (`s4_validation.tex:27`) and `underscoring` (`s4_validation.tex:84`).
  - **L1 Low (3):** Exclamation marks in `\begin{table}[!htbp]` (`data/main_perf_table.tex:1`), `\resizebox{\textwidth}{!}{` (`data/main_perf_table.tex:6`), and `\begin{figure}[!htbp]` (`s5_perf.tex:22`). (Manual scan of `supp.tex` + `data/si_*.tex` caught 5 more: `supp.tex:281,361`, `data/si_warm_perf_table.tex:1,62`, `data/si_pure_upstream_table.tex:5`.)
  - **L5 Low (8):** Unreferenced labels in main text (`sec:intro`, `eq:kkr_G0`, `eq:ped_cross`, `eq:hl_sigma`, `eq:t_matrix_def`, `sec:arch_flow`, `sec:arch_ecosystem`, `sec:val_es`). Manual scan of `supp.tex` caught 8 additional unreferenced SI labels (`eq:si_korringa_norm`, `alg:gpu_dispatch`, `alg:imfp_inv`, `sec:si_val`, `sec:si_crosscode`, `tab:si_scf`, `sec:si_perf`, `sec:si_repro`), revealing that `s5_perf.tex:19` mis-cites `\STab{tab:si_pure_acc}` instead of `tab:si_scf` (`MAJOR-06`).

---

## 3. Panel-by-Panel Visual Inspection of Main & SI Figures

Every PDF in `paper/pub1_cpc/figures/` plus compiled pages of `main.pdf` (pp. 1–22) and `supp.pdf` (pp. 1–24) was rendered to PNG at 140 DPI in `audit_deliverables/fig_inspect/` and visually inspected:

| Compiled Fig. (Source File) | Visual & Scientific Assessment | Severity |
| :--- | :--- | :---: |
| **Fig. 1** (`fig0_architecture.pdf`) | Clean layout and legible typography, **but**: (1) Box 3 & Controller Box state `\ell <= 14: FP32 / FP64` and `\ell > 14: auto FP64`, contradicting C++/CUDA code (`\ell < 14` vs. `\ell >= 14`, `CRITICAL-02`); (2) Controller Box states `Optical-theorem passivity (1 - |S_i|_2)` (wrong sign & norm notation vs. code, `CRITICAL-03`); (3) Box 4 names external codes (`MsSpec`, `EDAC`, `MSCD`, `FEFF`) inside Section 3 (`CRITICAL-06`); (4) Outer banner claims `Zero Disk I/O`, contradicting opt-in disk cache `taris.cache` and file export adapters; (5) Boxes leak hardware/ABI jargon (`FP64`, `FP32, TF32, FP16`, `C23 / NumPy`). | **CRITICAL / MAJOR** |
| **Fig. 2** (`fig1_analytical_convergence.pdf`) | (1) **Overlapping/clipped marker in panel (b):** At `\ell = 4`, the white bounding box behind `max|\Delta t_\ell^\pm| <= 1.38 x 10^{-7}` clips the bottom-right half of the `\ell = 4` data point (`~1.3e-6 rad`); (2) **Wrong unit `(a.u.)` in panel (a):** y-axis reads `|t_\ell(E)| (a.u.)`, whereas `t_\ell = e^{i\delta_\ell}\sin\delta_\ell` is strictly dimensionless; (3) Panel (a) connects only 5 coarse points across `50–1000 eV` with straight segments (`\ell=6` jumps steeply from `8e-3` to `5e-1`); (4) Missing descriptive panel titles (inconsistent with Figs. 4, 5, 6, 8). | **MAJOR** |
| **Fig. 3** (`fig2_stereograms.pdf`) | True stereographic `r = \tan(\theta/2)` projection and continuous smooth rendering (no scatter dots), shared `0.0–1.0` greyscale across Columns 1–2. **Defects:** (1) Column 3 plots **unsigned** `|norm(Taris) - norm(Native)|` rather than signed residuals `\Delta(I/I_{\max})` on a symmetric diverging scale; (2) Column 3 colorbar `vmax` changes on every row (`~0.18, 0.24, 0.18, 0.22, 0.36`), obscuring that row (e) `W(001) 4f` reaches `>0.35` (`35%` local error); (3) Row (a) `Cu(001)` uses `50 at., 297 eV` (EDAC) while Row (b) `Cu(001)` uses `42 at., 300 eV` (MsSpec) without explanation; (4) Small `34–51` atom legacy clusters. | **MAJOR** |
| **Fig. 4** (`fig3_1d_and_arpefs.pdf`) | **Red-flag gate triggered in panel (c) (`Cu(111) 3p ARPEFS`):** `R_P = 0.5097 > 0.45` and `r = 0.6267 < 0.70`, with severe amplitude miss at `k = 7.2–7.8 Å^{-1}` (`\chi_{exp} \approx -0.52` vs. calc `-0.18`). Worse, panels (a) and (b) annotate `R_P = 0.1046` and `R_P = 0.0762`, whereas **panel (c) omits `R_P = 0.510` and switches to annotating `r = 0.627 (vs exp.)`** (selective metric presentation). Legends also leak internal routine names `(PHAGEN)` and `(phase/radma)`. | **MAJOR** |
| **Fig. 5** (`fig4_relativistic_and_optical.pdf`) | (1) **Code-flag leak in panel (c) legend:** `Taris imfp='tpp2m' (built-in)`; (2) Hand-holding text callout inside panel (c) (`Single-pole HEG omits / 3d^{10} losses (E > 200 eV)`); (3) Panel (a) y-axis labels dimensionless `|\Delta t_\ell|` as `(a.u.)`, and `>55%` of the x-axis (`\ell = 5..12`) is flat zero (`0.0`). | **MAJOR** |
| **Fig. 6** (`fig6_v014_empty_spheres.pdf`) | (1) **Colliding text in panel (b):** Percentage labels `-48.5%`, `-47.5%`, `-47.6%` overlap the right vertical border of the adjacent grey `No ES` bars; (2) **Inconsistent typography:** Bold serif Title-Case suptitles (`(a) Diamond Si + 10 BO Z=0 Spheres`, etc.) clash with sentence-case titles in all other main figures; (3) Panel (a) ray-traced 3D cluster is unclipped and high-quality, but legend uses internal jargon `Absorber (Si #0)` and `Z=0 ES glass (n=10)` and workflow terms `Mode A` / `Mode B`; (4) Panel (c) plots `Mode A` for GaAs alongside `Mode B` for ZnS while omitting `ZnS Mode A` (`R_P = 0.481, r = 0.348`), masking that Mode A failed on ZnS (`No ES` also fails gate: `R_P = 0.523 > 0.45, r = 0.550 < 0.70`). | **MAJOR** |
| **Fig. 7** (`fig5_gpu_precision_and_scaling.pdf`) | Clean axes/error bars, **but**: (1) Source filename `fig5_*` compiles as **Figure 7**; (2) Promotional callouts/boxes (`GPU FP32: 2.1x vs 14c`, `2.13x vs 14c`, `1.85x vs 14c`); (3) Legend labels `(+auto-\ell)` correspond to `\ell >= 14` in code, not `\ell > 14` in caption; (4) Panel (b) `Cu 55-at (37E)` bars (`4.7x` OMP = `17.3 ms`, `1.0x` TF32 = `78.3 ms`) contradict `Fig. 8a` (`30 ms` OMP, `64 ms` TF32). | **CRITICAL / MAJOR** |
| **Fig. 8** (`fig8_cross_code_speed.pdf`) | Panel (a) shows `FEFF6L potph` at `39 ms` beating every `Taris` GPU profile (`62–66 ms`) and `Taris 1T` (`86 ms`), while `Taris 14c = 30 ms` conflicts with `Table 3` / `Fig. 7b` (`17.3 ms`). | **CRITICAL / MAJOR** |
| **Fig. S1** (`figS1_analytical_oracles.pdf`) | Clean layout and legible ticks. Minor: panel (c) mixes dimensional phase error `(rad)` and dimensionless dipole relative error on the same y-axis (`Absolute / relative error`). | **MINOR** |
| **Fig. S2** (`figS2_periodic_table_z103.pdf`) | Clean layout; legend uses Python/Pascal range syntax `(Z = 1..103)` instead of `$Z = 1\text{--}103$`. | **MINOR** |
| **Fig. S3** (`figS1_leed_and_cdad.pdf`) | Compiles as **Figure S3** despite filename `figS1_leed_and_cdad.pdf`. Clean curves; leaks `(Mufpot/Salvat)` in legends and lacks experimental LEED $I(V)$ reference data. | **MINOR** |
| **Fig. S4** (`figS4_arpefs_imfp_v013.pdf`) | Filename leaks `v013`. Panel (a) `Cu(111) 3p ARPEFS` has `R_P = 0.5097 / 0.5063 > 0.45` and `r = 0.627 / 0.633 < 0.70` (transparently annotated here, unlike Main Fig. 4c!). | **MAJOR** |
| **Fig. S5** (`figS6_empty_spheres_bo.pdf`) | Compiles as **Figure S5** from `figS6_*`. (1) **Panel (a) conflicts directly with Table S6 right above it on page 12:** plots `5.10 -> 3.22 eV` (Si) and `4.54 -> 1.97 eV` (GaAs) while Table S6 reports `2.32 -> 1.62` and `2.17 -> 1.03` (dimensionless `loss`, `CRITICAL-07`); (2) **Panel (c) bottom curve `c(2x2)S/Ni(001)-1s` fails red-flag gate catastrophically:** `R_P = 0.777 -> 0.767` (`MSCD 0.795`), `r = 0.216 << 0.70`, visibly anti-correlated with experiment; (3) **Panel (c) top curve `Cu(111)-3p`** reports `R_P = 0.534 -> 0.477 (MSCD 0.470)`, contradicting Main Table 2 (`0.5097` and `0.4650`). | **CRITICAL / MAJOR** |
| **Fig. S6** (`figS7_msspec_edac_es_scans.pdf`) | Compiles as **Figure S6**. Clean curves, but all 6 bold serif titles use informal `@` notation (`Diamond Si 2p @ 100 eV: MsSpec \theta-Scan`) and internal `Mode A` jargon. | **MINOR** |
| **Fig. S7** (`figS8_diamond_zincblende_xanes_eels.pdf`) | Compiles as **Figure S7**. (1) **Panel (a) `Diamond C` exposes `Mode B +0 ES (R_P = 0.238)`** — worse than `No ES (R_P = 0.188)`, contradicting `Table S6` (`--`) and `s4_validation.tex:84` (`CRITICAL-07`); (2) Red-flag gate failures on `Si Mode A` (`R_P = 0.446, r = 0.602`) and `ZnS No ES / Mode A` (`R_P = 0.523 / 0.481`, `r = 0.550 / 0.348`); (3) Panels (c, f) plot finite-$q$ multiple-scattering EELS $S(q, E)$ without stating which external MS solver generated the spectra. | **CRITICAL / MAJOR** |
| **Fig. S8** (`figS9_cluster_gallery_raytraced.pdf`) | Compiles as **Figure S8**. **CRITICAL VISUAL DEFECT in panel (c) (`Cu(111) Hemisphere + O Adsorbate + NN Vacancy`):** Shows **three** red O spheres (caption says singular *"O fcc adsorbate"*), two with vertical single-atom sticks and **one middle/rear red O sphere floating completely disconnected in empty space above the slab with zero bonds** (`CRITICAL-08`). Legends also use `#0` and `Z=0 ES glass`. | **CRITICAL** |
| **Fig. S9** (`figS10_viz_and_diagnostics.pdf`) | Compiles as **Figure S9**. Panel titles dump raw Python method calls (`(d) EmptySphereOptResult.plot() Trace`, `(e) TarisResult.plot_potentials() Preview`, `(f) TarisResult.plot_tmatrix(): Si vs. Z=0 ES`) and informal labels (`Gold Cage + Z=0 Glass`, `Chair View [110] (Dual Bonds + AO Shadows)`). Panel (d) baseline `2.175` introduces yet another `Si` loss number vs. `Table S6` (`2.32`) and `Table S7` (`2.19 eV`). | **MAJOR** |
| **Fig. S10** (`figS11_tui_workbench.pdf`) | Compiles as **Figure S10**. Panel (a) terminal half-block preview is heavily pixelated (inherent to terminal cells, acceptable if qualified), while panel (b) telemetry header prints `(l>14:0)` vs. code `l >= 14`. | **MINOR** |
| **Fig. S11** (`figS5_memory_and_promotion.pdf`) | Compiles as **Figure S11** (at p. 20, out of order from `figS5_*`). Panel (b) title & axis say `\ell > 14` whereas plotted data (`7747` at `N=1000`, `80` at `N=10`) actually counts `\ell >= 14`. | **CRITICAL** |

---

## 4. Detailed Findings & Concrete Rewrite Proposals

### 4.1 `CRITICAL` Issues (Must Fix Before Any Submission)

#### `CRITICAL-01` — Misaligned / Anachronistic Experimental Citation (`Despont2006`) for 1995 LBL `Cu(111) 3p` ARPEFS Dataset
- **Locations:** `s4_validation.tex:31`, `s4_validation.tex:36` (Fig. 4c caption), `refs.bib:98–107`.
- **Exact passage:** `reproduces experimental path-length oscillations~\cite{Despont2006,Chen1998} across $k = 5.3\text{--}11.9\;\text{\AA}^{-1}$`
- **Evidence:** Inspection of `benchmarks/run_v011_bulletproof_suite.py:480` and `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/thirdparty/mscd/build/run1/excupk01.txt` proves the experimental curve comes from MSCD v1.00's bundled file `excupk01.txt` (*"angle-resolved photoemission extended fine structure (ARPEFS) experimental data of Cu(111)-3p provided by Tony Huff (LBL) on March 10, 1995; sample temperature = 80 K; Copyright (c) Van Hove Group 1997"*). `Despont2006` (*Surf. Sci.* **600**, 380, 2006) is a room-temperature monochromatic $\mathrm{Mg}\;K\alpha$ angle-scanned XPD stereogram study published **11 years after** the 1995 synchrotron energy-scanned ARPEFS dataset.
- **Concrete rewrite proposal:** Delete `Despont2006` from `refs.bib` and replace `\cite{Despont2006,Chen1998}` in `s4_validation.tex:31, 36` with the actual MSCD reference dataset attribution:
  > `and tracks the 80~K $\mathrm{Cu}(111)\;3p$ experimental ARPEFS oscillations distributed with the \MSCD{} benchmark suite~\cite{Chen1998} across $k = 5.3\text{--}11.9\;\text{\AA}^{-1}$`

#### `CRITICAL-02` — Off-by-One Contradiction Between Code (`\ell \ge 14` Promoted) and Manuscript/Figures (`\ell > 14` Claimed) + False `fp32` Promotion Rule in SI Algorithm 4
- **Locations:** `abstract.tex:1`, `main.tex:72`, `s3_architecture.tex:23, 26`, `figures/fig0_architecture.pdf`, `s4_validation.tex:90`, `s5_perf.tex:15`, `s6_concl.tex:5`, `supp.tex:209, 212, 463, 474, 485`, `figures/figS5_memory_and_promotion.pdf`, `figures/figS11_tui_workbench.pdf`, `cover_letter.txt:12` vs. `include/taris/continuum.hpp:36–37` and `src/gpu/taris_gpu.cu:2708, 2736, 3026, 3035`.
- **Evidence:**
  1. `include/taris/continuum.hpp:36–37` defines `int l_promote_cutoff = 14;` with comment `for l >= l_promote_cutoff`, and `src/gpu/taris_gpu.cu:2736, 3026, 3035` runs `0 .. l_promote_thresh - 1` (`\ell \le 13`) in FP32 and promotes `l >= 14` (`\ell \ge 14`) to FP64. The paper's own `\GpuAPromMix = 180` count (`s4_validation.tex:90`, 10 prototypes across `100 eV` [$\lmax=20 \implies \ell=14..20$, 7 channels] and `1200 eV` [$\lmax=24 \implies \ell=14..24$, 11 channels]) equals `10 * (7 + 11) = 180`, proving `\ell = 14` is promoted!
  2. In `supp.tex:212` (Algorithm 4, line 3):
     `Partition channels (p, e, \ell) into fast FP32 queue (\ell \le \ell_{\mathrm{cut}} when \pi \ne \code{fp64}) and promoted FP64 queue (\ell > \ell_{\mathrm{cut}} or \pi = \code{fp64})`
     falsely states that `\pi = \code{fp32}` (`\ne \code{fp64}`) promotes high-$\ell$ channels to FP64, directly contradicting `taris_gpu.cu:2736` (`precision == 2 || precision == 3`, so `fp32` has `promoted_l_count = 0`) and `s5_perf.tex:15`!
- **Concrete rewrite proposal:** Replace `\ell > 14` / `\ell \le 14` with `\ell \ge 14` / `\ell < 14` across all manuscript files, figures (`fig0`, `figS5`), and `cover_letter.txt`, and rewrite `supp.tex:212` (Algorithm 4, line 3) as:
  > `\State Partition channels $(p, e, \ell)$ by precision tier $\pi$: execute all $\ell$ in \code{FP64} when $\pi = \code{fp64}$, all $\ell$ in \code{FP32} when $\pi = \code{fp32}$, and split $\ell < \ell_{\mathrm{cut}}$ (\code{FP32}) from $\ell \ge \ell_{\mathrm{cut}}$ (promoted \code{FP64}, $\ell_{\mathrm{cut}} = 14$) when $\pi \in \{\code{mixed}, \code{tensor\_fp16}\}$`

#### `CRITICAL-03` — Four Mutually Inconsistent Definitions of Unitarity/Passivity Telemetry Across Main Prose, Fig. 1, SI Algorithm 4, and C++ Code
- **Locations:** `s3_architecture.tex:26`, `figures/fig0_architecture.pdf`, `supp.tex:210`, `supp.tex:215` vs. `src/core/continuum.cpp:1824–1827` and `src/core/taris_api.cpp:128–129`.
- **Exact passages:**
  - `s3_architecture.tex:26` & `fig0_architecture.pdf`: `optical-theorem passivity (1 - |\mat{S}_i|_2)`
  - `supp.tex:210` (Alg. 4 `\Ensure`): `\max_l(1 - |\mat{S}_l|_2)` (maximizing `1 - |S_l|` maximizes absorption, the opposite sign of passivity violation, and mixes single bars `|.|` with matrix 2-norm `_2`)
  - `supp.tex:215` (Alg. 4, line 5): `\max(0, |1+2\ii t_\kappa| - 1)`
  - Actual C++ code (`continuum.cpp:1825`): `is_real_pot ? std::abs(ch.t.imag() - mag2) : std::max(0.0, mag2 - ch.t.imag())`, i.e., `|\mathrm{Im}\,t_\kappa - |t_\kappa|^2|` (elastic) or `\max(0, |t_\kappa|^2 - \mathrm{Im}\,t_\kappa) = \tfrac{1}{4}\max(0, |S_\kappa|^2 - 1)` (absorptive).
- **Concrete rewrite proposal:** In `s3_architecture.tex:26`, `fig0_architecture.pdf`, and `supp.tex:210, 215`, state the exact implemented residual:
  > `Built-in telemetry records the maximum optical-theorem residual ($\max_\kappa |\mathrm{Im}\,t_\kappa - |t_\kappa|^2|$ for real potentials and $\max_\kappa \max(0, |t_\kappa|^2 - \mathrm{Im}\,t_\kappa) = \tfrac{1}{4}\max_\kappa \max(0, |S_\kappa|^2 - 1)$ for absorptive potentials), promoted channel counts, and peak device memory on every call.`

#### `CRITICAL-04` — Conflicting `Cu 55-atom (37 energies)` Wall Times on the Same Page (`Table 3` vs. `Table 4` / `Fig. 8a` / `s5_perf.tex`)
- **Locations:** `s5_perf.tex:3, 11–13` & `data/main_perf_table.tex:11–16` (Table 3, Fig. 7b) vs. `s5_perf.tex:18–19`, `data/main_crosscode_speed_table.tex:13` (Table 4), `figures/fig8_cross_code_speed.pdf` (panel a), `cover_letter.txt:12`.
- **Evidence:** Both tables appear on p. 18 (`main_page-18.png`) and label the row `Cu 55-at (37E, ordered)` / `Cu 55 (37E, 5p)`, yet report conflicting warm-arena medians:
  - CPU 1T: `81.1 ms` (Table 3) vs. `86 ms` (Table 4)
  - CPU OMP 14c: **`17.3 ms` `[16.4, 17.7] ms`** (Table 3) vs. **`30 ms` `[15.8, 65.2] ms`** (Table 4 — `1.73x` discrepancy!)
  - GPU FP64 / FP32: `49.8 / 51.0 ms` (Table 3) vs. `71 / 62 ms` (Table 4)
  - GPU TF32 / FP16: **`78.3 / 78.5 ms`** (`1110` promoted channels at `\lmax=30`, slower than FP32 in Table 3) vs. **`64 / 66 ms`** (`0` promoted channels because `\lmax \le 12` in Table 4 / SI Table S14 — disclosed only in SI Table S14 caption!).
- **Concrete rewrite proposal:** Explicitly label the angular-momentum cutoff in both tables and in `s5_perf.tex:18`: e.g., `Cu 55-at (37E, \lmax=30)` in Table 3 vs. `Cu 55-at (37E, \lmax=12 upstream-matched)` in Table 4 / Fig. 8a (and ideally re-time Suite A on an idle host so 14-core OpenMP at `\lmax=12` does not suffer a `65 ms` load-spike outlier making `\lmax=12` appear slower than `\lmax=30`!).

#### `CRITICAL-05` — Missing `\usepackage{mst_notation}` & Dimensional Inconsistency Between `Eq. (2)`, `Eq. (3)`, and `Eq. (10)`
- **Locations:** `main.tex:14–27`, `supp.tex:18–29`, `s2_theory.tex:12–23, 76–81`.
- **Evidence:**
  1. Neither `main.tex` nor `supp.tex` loads `\usepackage{mst_notation}` (`[L4] Critical` in `audit_scislop.py`), defining local overrides (`\btau` instead of `\taumat`, `\Rmt = r_{\mathrm{MT}}` instead of `R_{\mathrm{MT}}`, raw `\mat{G}_0, \mat{T}, \mat{I}, \mat{S}`).
  2. `s2_theory.tex:13` Eq. (2) defines dimensionless structure constants `[\mat{G}_0^{ij}]_{LL'} = 4\pi \sum_{L''} \mathcal{C}_{LL'}^{L''} \ii^{\ell-\ell'+\ell''} [-\ii h_{\ell''}^{(1)}(k R_{ij}) Y_{L''}(\hat{\bvec{R}}_{ij})]` (no prefactor of `k`), which pairs directly with dimensionless `t_\kappa = \ee^{\ii\delta_\kappa}\sin\delta_\kappa` (Eq. 10) inside `\btau = [\mat{I} - \mat{T}\mat{G}_0]^{-1}\mat{T}` (Eq. 3). Yet `s2_theory.tex:81` states `(related to the scattering-length amplitude entering Eq. (3) by t_\kappa^{\mathrm{KKR}} = -t_\kappa / k ...)` — if `-t_\kappa / k` (units of length) entered Eq. (3) alongside dimensionless `\mat{G}_0` of Eq. (2), `\mat{I} - \mat{T}\mat{G}_0` would subtract length from a dimensionless identity matrix! It also omits the 1-state-per-Rydberg convention (`T_\ell = +k^{-1}\sin\delta_\ell \ee^{\ii\delta_\ell}`, `MST_UNIFIED_CANON.md` §3.3).
- **Concrete rewrite proposal:** Copy `mst_notation.sty` into `paper/pub1_cpc/`, load `\usepackage{mst_notation}` in `main.tex` and `supp.tex`, use `\Gz, \Tm, \Ie, \Sm, \taumat` throughout, and rewrite `s2_theory.tex:80–81` to reconcile all three canonical MST gauges cleanly without breaking dimensional homogeneity of Eqs. (2)–(3):
  > `In the dimensionless Sébilleau Ch.~1 gauge~\cite{Sebilleau2018}, $t_\kappa(E)$ enters Eq.~\eqref{eq:tau_resolvent} directly alongside the dimensionless propagator $\Gz(E)$ of Eq.~\eqref{eq:kkr_G0}; rescaling to the Faulkner--Stocks KKR scattering-length convention ($t_\kappa^{\mathrm{FS}} = -k^{-1}\ee^{\ii\delta_\kappa}\sin\delta_\kappa$, paired with $-k\Gz$) or the one-state-per-Rydberg Green's-function convention ($T_\kappa = +k^{-1}\ee^{\ii\delta_\kappa}\sin\delta_\kappa$, paired with $+k\Gz$) leaves $\Tm\Gz$ invariant.`

#### `CRITICAL-06` — Reference-Code & Legacy-Filename Bleed Outside Validation/SI (`abstract.tex`, `main.tex`, `s1_intro.tex`, `s3_architecture.tex`, `Fig. 1`, `s6_concl.tex`)
- **Locations:** `abstract.tex:1` (`\EDAC{}`, `\MsSpec{}`), `main.tex:74, 76` (`\MsSpec{}`, `\EDAC{}`, `\MSCD{}`, `\FEFF{}`, `MsSpec-1.0`), `s1_intro.tex:9` (`\MsSpec{}, \EDAC{}, \MSCD{}, and \FEFF{}6L`), `s3_architecture.tex:20` (`\code{tmatrix.tl}, \code{tmatrix.rad}, and \code{fort.55} for \MsSpec{}, prototype phase and radial \code{rmat} tables for \EDAC{}, phase/radial tables for \MSCD{}`), `figures/fig0_architecture.pdf` (Box 4), `s6_concl.tex:3, 5` (`\MsSpec{}, \EDAC{}, \MSCD{}, \FEFF{}6L`, `\code{PHAGEN} and \FEFF{}10`).
- **Concrete rewrite proposal:**
  - `abstract.tex:1`: Replace `Holding external propagators fixed yields $R_P = 0.0099$ on 2D $\mathrm{Cu}(001)$ in \EDAC{}, $0.0452$ on $\mathrm{MgO}(001)$ in \MsSpec{}, and $0.0069$ on LEED.` $\to$ `Injecting single-site tensors into fixed external cluster multiple-scattering propagators reproduces native two-dimensional $\mathrm{Cu}(001)$ and $\mathrm{MgO}(001)$ photoelectron diffraction stereograms ($R_P = 0.0099\text{--}0.0452$) and $\mathrm{Cu}(001)$ low-energy electron diffraction reflectivity ($R_P = 0.0069$).`
  - `main.tex:74`: Replace `modular adapters for \MsSpec{}, \EDAC{}, \MSCD{}, and \FEFF{} comparisons` $\to$ `modular gauge and format adapters for external path-expansion, recursion, curved-wave, and Green's-function multiple-scattering solvers` (and drop the unnecessary `[1]` `MsSpec-1.0` Program Summary reference list since Taris is standalone, not a new version of MsSpec-1.0!).
  - `s1_intro.tex:9`: Replace `across fixed external cluster propagators (\MsSpec{}, \EDAC{}, \MSCD{}, and \FEFF{}6L)` $\to$ `across four independent external cluster multiple-scattering propagators`.
  - `s3_architecture.tex:20` & `fig0_architecture.pdf`: Replace legacy file/code list with `Lightweight format adapters translate these canonical tensors into the phase-gauge, energy-origin, and table conventions expected by external cluster path-expansion, Haydock-recursion, curved-wave, and real-space KKR propagators (\SM{sec:si_conv}).`
  - `s6_concl.tex:3, 5`: Replace named external codes with `four independent external multiple-scattering propagators` and `legacy single-site generators`.

#### `CRITICAL-07` — SI `Table S6` / `Fig. S5(a)` / `Table S7` Metric Conflation (`loss` vs. `E_MT (eV)`) + Omitted Diamond C Mode-B Regression (`R_P = 0.238 > 0.1883`)
- **Locations:** `supp.tex:355, 359–361` (Table S6), `figures/figS6_empty_spheres_bo.pdf` (Fig. S5a), `supp.tex:435–436` (Table S7), `figures/figS8_diamond_zincblende_xanes_eels.pdf` (Fig. S7a), `s4_validation.tex:84`.
- **Evidence:**
  1. In `benchmarks/v014_empty_spheres_results.json`, `si.baseline_metrics.loss = 2.3237 -> 1.6180` (dimensionless composite BO loss), while `interstitial_std_ev = 5.0986 -> 3.2194` eV; for `gaas`, `loss = 2.1701 -> 1.0307` while `interstitial_std_ev = 4.5353 -> 1.9663` eV; for `cu_arpefs`, `mode_a_base_loss = 0.8269 -> 0.6920`. `Table S6` places `2.32 -> 1.62`, `2.17 -> 1.03`, and `0.83 -> 0.69` inside the `E_MT No-ES -> Mode A` column alongside `4.91 -> 2.53 eV` (47-atom Si), while `Fig. S5(a)` right below Table S6 plots `5.10 -> 3.22` and `4.54 -> 1.97` as `E_MT (eV)`, and `Table S7` (`supp.tex:435–436`) calls `2.19 -> 1.14 eV` and `2.17 -> 1.03 eV` `E_MT`!
  2. For Diamond C `1s` EELS, `Fig. S7(a)` explicitly plots `Mode B +0 ES (R_P = 0.238)`, showing that Mode B changed `(\alpha_{\mathrm{at}}, \Delta V_0)` to `(0.16, +0.80 eV)` and **degraded** `R_P` from `0.1883` (`No ES`) to `0.238`, whereas `Table S6` prints `--` and `s4_validation.tex:84` implies Mode B retained `0.1883`.
- **Concrete rewrite proposal:** In `Table S6` and `Table S7`, label dimensionless BO composite objective values explicitly as `BO loss` (dimensionless) and report actual `E_MT` in `eV` (`5.10 -> 3.22 eV` on 35-at Si, `4.54 -> 1.97 eV` on 29-at GaAs) so `Table S6` matches `Fig. S5(a)`. In `Table S6` row 1 and `s4_validation.tex:84`, report `Mode B = 0.238` (`0` empty spheres) honestly:
  > `On diamond~C, where localized $1s$ core-exciton screening lies outside the non-self-consistent Mattheiss approximation, Mode~B selects zero empty spheres ($R_P = 0.238$ vs.\ $0.1883$ default No-ES and $0.2741$ Mode~A), confirming that muffin-tin radius/shift tuning alone cannot substitute for excitonic screening.`

#### `CRITICAL-08` — Disconnected Oxygen Atom Floating in Mid-Air in Ray-Traced Cluster Gallery `Fig. S8(c)` (`figS9_cluster_gallery_raytraced.pdf`)
- **Locations:** `figures/figS9_cluster_gallery_raytraced.pdf` panel (c), `supp.tex:443–446`.
- **Evidence:** Visual inspection of `figS9_cluster_gallery_raytraced-1.png` panel (c) shows three red O atoms above the `Cu(111)` hemisphere (caption says singular *"with O fcc adsorbate"*), two connected by vertical single bonds directly atop single Cu atoms and **the third highest red O sphere floating completely unbonded in empty space**.
- **Concrete rewrite proposal:** Regenerate `figS9_cluster_gallery_raytraced.pdf` panel (c) with a physically relaxed `O/Cu(111)` fcc-hollow chemisorption height ($z \approx 1.25\;\text{\AA}$ above surface Cu plane, $d_{\mathrm{Cu-O}} \approx 1.95\;\text{\AA}$) so every O adsorbate displays its three `O–Cu` coordination bonds with zero detached floating atoms, and match the caption's adsorbate multiplicity to the structure.

---

### 4.2 `MAJOR` Issues

#### `MAJOR-01` — Extensive C/CUDA/Python API, Enum, CLI-Flag, and Filename Dumps in Main-Text Prose
- **Locations:** `abstract.tex:1` (`\code{FP32}`), `main.tex:74`, `s3_architecture.tex:20, 26, 30, 55–61`, `s4_validation.tex:16, 23, 27, 31, 36, 67, 71, 79, 88–90`, `s5_perf.tex:3, 8, 11–25`, `data/main_perf_table.tex:3`, `cover_letter.txt:12, 14`.
- **Evidence:** Main-text prose contains raw C/cuBLAS enum identifiers (`cblas_dgemm`, `cublasDgemm`, `cublasSgemm`, `CUBLAS_COMPUTE_32F_FAST_TF32`, `CUBLAS_COMPUTE_32F_FAST_16F`, `taris_tmatrix_get_device_ptrs`, `DeviceArena`, `sm_86`), Python syntax (`imfp="tpp2m"`, `cache=False`, `TARIS_NO_VIZ=1`, `taris.viz.disable()`, `pip install "taris[tui]"`), NOMAD class inheritance (`TarisCalculation` inheriting from `EntryData` and `PlotSection`, `MatchingParser`, `TarisNomadParser`), and legacy adapter filenames (`tmatrix.tl`, `fort.55`, `phase/radma`, `potph`).
- **Concrete rewrite proposal:** Replace code identifiers in main prose with concise mathematical/architectural terms (e.g., *"dense BLAS/cuBLAS matrix multiplication across IEEE-754 double-, single-, TensorFloat-32, and dynamically scaled half-precision Tensor-Core arithmetic"*; *"empirical TPP-2M optical attenuation"* instead of `\code{imfp="tpp2m"}`; *"persistent device memory pool with caching disabled"* instead of `\code{DeviceArena}` / `\code{cache=False}`), confining all API symbols and CLI commands to `Table 1` and Supplementary Sections S1, S2, and S7.

#### `MAJOR-02` — Promotional Speedup Multipliers (`807x`, `1398x`) and AI-Slop / Sports Slang (`beats`, `intricate`, `underscoring`, `Turnkey`, `adoption-ready`, `showcase`)
- **Locations:** `s5_perf.tex:18–19`, `data/main_crosscode_speed_table.tex:13–23`, `s6_concl.tex:5`, `cover_letter.txt:12, 14`, `highlights.txt:3`, `s4_validation.tex:27, 84`, `s3_architecture.tex:48`, `supp.tex:411, 413, 526, 528`.
- **Evidence:** Claiming `807x` and `1398x` headlines against disk-bound single-process Fortran `PHAGEN` while `Table 4` itself shows unmodified single-threaded `FEFF6L potph` running in `39 ms` (faster than `Taris` 1T `86 ms` and `Taris` GPU `62–71 ms`, and within `9 ms` of 14-core `Taris` `30 ms`) invites hostile referee pushback. Also flagged: `intricate` (`s4_validation.tex:27`), `underscoring` (`s4_validation.tex:84`), `Turnkey` (`s3_architecture.tex:48`), `streamline(s)` (3×: `main.tex:72`, `s1_intro.tex:7`, `s6_concl.tex:5`), `beats` (`cover_letter.txt:12`, `highlights.txt:3`), `adoption-ready` (`cover_letter.txt:14`), `showcase(s)` (`supp.tex:411, 413, 526, 528`).
- **Concrete rewrite proposal:** Report absolute wall-clock times neutrally in prose (noting why `FEFF6L`'s 2-prototype `potph` takes `39 ms` on ordered Cu whereas `PHAGEN` and `FEFF10` incur disk/SCF overhead), and replace `beats` $\to$ `accelerates over` / `outperforms`, `intricate` $\to$ `concentric`, `underscoring` $\to$ `demonstrating`, `Turnkey` $\to$ `Automated`, `adoption-ready` $\to$ `modular`, `showcase` $\to$ `reference` / `illustrates`.

#### `MAJOR-03` — Main-Figure Visual & Plot-Slop Remediation (`Figs. 1–8`)
- **Locations:** `figures/fig0_architecture.pdf` through `figures/fig8_cross_code_speed.pdf`.
- **Concrete fixes required per figure:**
  1. `Fig. 1` (`fig0`): Fix `\ell < 14` / `\ell \ge 14`, fix telemetry expression, replace `Zero Disk I/O` with `In-Memory Tensor Default`, and replace named external codes in Box 4 with generic MS solver classes.
  2. `Fig. 2` (`fig1`): Remove `(a.u.)` from dimensionless `|t_\ell(E)|` in (a); shift `max|\Delta t_\ell^\pm|` annotation in (b) so its white box no longer clips the `\ell = 4` marker; add denser energy curve in (a) and consistent sentence-case panel titles `(a)–(c)`.
  3. `Fig. 3` (`fig2`): Plot **signed** normalized residuals `\Delta(I/I_{\max})` in Column 3 with a symmetric diverging colormap and consistent scale (or explicitly justify row-wise scaling and discuss why `W(001) 4f` reaches `0.35`).
  4. `Fig. 4` (`fig3`): Annotate **both** `R_P = 0.510` and `r = 0.627` honestly in panel (c) (do not hide `R_P > 0.45` while panels a–b show `R_P`), and remove `(phase/radma)` / `(PHAGEN)` routine strings from legends.
  5. `Fig. 5` (`fig4`): Replace `Taris imfp='tpp2m' (built-in)` in (c) legend with `Taris (empirical TPP-2M)` and remove the inline grey callout text; remove `(a.u.)` from dimensionless `|\Delta t_\ell|` in (a) and trim `\ell` x-axis to `0..8` to eliminate the `>50%` empty zero span.
  6. `Fig. 6` (`fig6`): Unify font/title style with Figs. 2–5 (drop bold serif Title-Case suptitles); reposition percentage labels in (b) directly centered above each blue bar so they stop colliding with adjacent grey bars; clean debug labels `Si #0` / `Z=0 ES glass (n=10)` / `Mode A/B` to physical labels; include `Mode A` curve on ZnS in (c) or clarify why physics-only vs. fitted curves are shown.
  7. `Fig. 7` (`fig5`): Remove promotional callout boxes/arrows (`2.1x vs 14c`, `2.13x vs 14c`, `1.85x vs 14c`) and hand-holding tolerance callouts.

#### `MAJOR-04` — SI Figure Remediation & Removal/Qualification of Failed `R_P = 0.78` `S/Ni(001)` Scan (`Figs. S5, S6, S7, S9`)
- **Locations:** `figures/figS6_empty_spheres_bo.pdf`, `figS7_msspec_edac_es_scans.pdf`, `figS8_diamond_zincblende_xanes_eels.pdf`, `figS10_viz_and_diagnostics.pdf`, `supp.tex:362–385, 448–451`.
- **Evidence:**
  1. `Fig. S5(c)` bottom curve (`c(2x2)S/Ni(001)-1s`) exhibits `R_P = 0.777 -> 0.767` (`MSCD 0.795`) and `r = 0.207 -> 0.216` — a non-fitting, anti-correlated 33-atom calculation that fails every spectroscopic fit gate (`R_P > 0.45`, `r < 0.70`).
  2. `Fig. S5(c)` top curve (`Cu(111)-3p`) reports `R_P = 0.534 -> 0.477 (MSCD 0.470)`, conflicting with Main Table 2 (`0.5097` and `0.4650`).
  3. `Fig. S9(d–f)` panel titles print raw Python method calls (`EmptySphereOptResult.plot()`, `TarisResult.plot_potentials()`, `TarisResult.plot_tmatrix()`) and informal slang (`Gold Cage + Z=0 Glass`, `Chair View [110] (Dual Bonds + AO Shadows)`).
  4. `Fig. S7(c, f)` plots finite-$q$ EELS $S(q, E)$ without stating anywhere in `supp.tex` which cluster MS propagator computed the absorption/EELS spectra from `Taris`'s single-site tensors!
- **Concrete rewrite proposal:** Remove the unconverged `S/Ni(001)` curve from `Fig. S5(c)` and `Table S6` (or move to a clearly labeled limitation note once cluster geometry/adsorption site is fixed), unify the `Cu(111) 3p` baseline setup between Main Fig. 4c and SI Fig. S5c, state explicitly how XANES/EELS spectra in `Fig. 6c` and `Fig. S7` were propagated from `Taris` single-site outputs, and replace Python method calls in `Fig. S9` panel titles with clean sentence-case scientific labels.

#### `MAJOR-05` — Unexplained Validation Discrepancies, In-Sample Mode-B Overfitting Risk, and `21.9–1524 eV` vs. `22–1524 eV` Drift
- **Locations:** `s4_validation.tex:23, 27, 47–48, 57, 62, 67, 84`, `s5_perf.tex:3`, `supp.tex:473`.
- **Evidence & concrete proposals:**
  1. **`16.3%` Cu `2p -> d` XAS dipole discrepancy (`s4_validation.tex:62`):** State the exact physical/numerical cause of `0.1542` vs. `0.1326` (e.g., core-hole relaxation state, logarithmic grid vs. 441-pt Herman–Skillman grid near the `2p` core, or muffin-tin cutoff radius) instead of leaving a `16.3%` single-site error unexplained.
  2. **`Cu(001) 2p` setup mismatch (`s4_validation.tex:23, 47–48`):** Explain why `EDAC` used a `50-atom` cluster at `297 eV` (`39x60` grid, `R_P = 0.0099`) whereas `MsSpec` used a `42-atom` cluster at `300 eV` (`31x90` grid, `R_P = 0.1095`), or run both codes on the identical 50-atom `300 eV` cluster so the `11x` `R_P` gap (`0.0099` vs. `0.1095`) is isolated cleanly to `PHAGEN`'s Herman–Skillman potential grid rather than confounded by cluster size and energy!
  3. **Mode-B in-sample fitting (`s3_architecture.tex:55`, `s4_validation.tex:84`):** Explicitly qualify Mode B as *empirical potential-parameter calibration* (4 parameters fit directly to the target spectrum) and caution against overfitting without held-out energy windows or independent edges, keeping Mode A (`E_MT` minimization) clearly distinguished as the parameter-free prediction benchmark.
  4. **Energy-range rounding (`21.9–1524 eV` vs. `22–1524 eV`):** `data/warm_scaling_results.json` shows `E_min = 21.946 eV`; standardize `22\text{--}1524\;\mathrm{eV}` in `s4_validation.tex:57, 67` to `21.9\text{--}1524\;\mathrm{eV}` to match `s5_perf.tex:3` and `supp.tex:473`.

#### `MAJOR-06` — Mis-Cited Supplementary Table `\STab{tab:si_pure_acc}` Instead of Unreferenced `tab:si_scf` + 15 Unreferenced Labels
- **Locations:** `s5_perf.tex:19`, `data/si_pure_upstream_table.tex:97` (`tab:si_scf`), `s1_intro.tex:1`, `s2_theory.tex:13, 26, 61, 79`, `s3_architecture.tex:9, 28`, `s4_validation.tex:73`, `supp.tex:139, 208, 220, 258, 323, 468, 491`.
- **Evidence:** `s5_perf.tex:19` points atomic SCF cold/LRU timings to `\STab{tab:si_e2e_scf} and \STab{tab:si_pure_acc}` (Tables S12 and S14), skipping **Table S13 (`tab:si_scf`)**, which actually holds the atomic SCF cold/LRU timings and is never referenced anywhere!
- **Concrete rewrite proposal:**
  - In `s5_perf.tex:19`, change `\STab{tab:si_e2e_scf} and \STab{tab:si_pure_acc}` $\to$ `\STab{tab:si_e2e_scf} and \STab{tab:si_scf}` (and cite `\STab{tab:si_pure_acc}` one sentence earlier at `with \max|\Delta t_\ell| \le \WarmAccTcMaxDt{}`).
  - Reference `eq:kkr_G0` and `eq:t_matrix_def` in the normalization reconciliation sentences (`s2_theory.tex:80`), reference `alg:gpu_dispatch` in `s3_architecture.tex:26` and `alg:imfp_inv` in `supp.tex:76`, and drop unused section labels (`sec:intro`, `sec:arch_flow`, `sec:arch_ecosystem`, `sec:val_es`, `sec:si_val`, `sec:si_crosscode`, `sec:si_perf`, `sec:si_repro`) rather than inserting artificial filler pointers.

#### `MAJOR-07` — Repository, Documentation & License Metadata Drift (`v0.1.3`, `5/5` CTest, `GPLv3` vs. `GPL-3.0-or-later`, `v0.1.4`-Era Cached Figures)
- **Locations:** `.zenodo.json:3`, `ROADMAP.md:3`, `docs/verification.md:30`, `.github/PULL_REQUEST_TEMPLATE.md:8`, `main.tex:69, 106`, `supp.tex:493, 519–526`, `cover_letter.txt:16`.
- **Evidence:**
  1. `.zenodo.json:3` still states `"version": "0.1.3"` and `ROADMAP.md:3` states `v0.1.3`, whereas the manuscript, `CMakeLists.txt`, `pyproject.toml`, and `CITATION.cff` state `0.1.7`.
  2. `docs/verification.md:30` states `C++ CTest (5 targets)` and `.github/PULL_REQUEST_TEMPLATE.md:8` says `5/5`, contradicting `CMakeLists.txt` (`6` targets), `supp.tex:305` (`6/6 Passed`), and `cover_letter.txt:16` (`6/6 CTest`). (Verified: `CMakeLists.txt` has 6 C++ `add_test` targets and `tests/python/` has 109 `def test_*` methods across 18 files, matching `6/6` and `109/109` in `supp.tex` and `cover_letter.txt`.)
  3. `pyproject.toml:10`, `CITATION.cff:6`, `.zenodo.json:5`, and `README.md:190, 198` specify **`GPL-3.0-or-later`**, whereas `main.tex:69` (Program Summary), `main.tex:106`, `supp.tex:493`, and `cover_letter.txt:16` write **`GPLv3`**.
  4. `supp.tex:519, 520, 524, 526` (Table S15) notes that empty-sphere figures/JSONs (`fig6`, `figS6–S10`) are **`v0.1.4`-era** exports rather than freshly verified under `v0.1.7`.
- **Concrete rewrite proposal:** Update `.zenodo.json` and `ROADMAP.md` to `0.1.7`, update `docs/verification.md` to `6` CTest targets + `109` Python tests, standardize license text in `main.tex:69, 106`, `supp.tex:493`, and `cover_letter.txt:16` to `GPL-3.0-or-later (GNU General Public License v3.0 or later)`, and re-verify/regenerate the `v0.1.4` empty-sphere JSONs/figures under `v0.1.7`.

#### `MAJOR-08` — Version-Tag Repetition (`v0.1.7` 19×), Six-Fold Ecosystem Feature-List Redundancy, and Table-3 Digit Recitation in Sec. 5
- **Locations:** `main.tex:59, 74, 106`, `abstract.tex:1`, `s1_intro.tex:7`, `s3_architecture.tex:30, 38`, `s4_validation.tex:79`, `s5_perf.tex:8, 15, 18, 25`, `s6_concl.tex:3, 5, 7`, `supp.tex` (10×).
- **Concrete rewrite proposal:**
  1. State `v0.1.7` strictly **once** in Program Summary (`main.tex:59`) and Data Availability (`main.tex:106`), deleting `v\TarisVer{}` from `abstract.tex`, `s3_architecture.tex`, `s4_validation.tex`, `s5_perf.tex`, `s6_concl.tex`, and all figure/table captions.
  2. Trim the repeated 5-item workflow list (*Voronoi/BO empty spheres, ASE surface builder, 3-level cache, HDF5/NOMAD ML descriptors, 3D ray-tracing & TUI*) to one concise sentence in Intro (`s1_intro.tex:7`), detailed exposition in Sec. 3.4 + Table 1, and a half-line summary in Conclusions (`s6_concl.tex` is currently ~250 words — tighten to ~190 words without code names or version numbers).
  3. Compress `s5_perf.tex:15` from a row-by-row numeric readout of Table 3 into 3–4 analytical sentences explaining asymptotic slope, CPU-vs-GPU crossover, and why `\ell \ge 14` FP64 promotion bounds `TF32`/`FP16` on `1:64` consumer Ampere hardware while `FP32` scales cleanly to `171.6 ms` (`N=1000, 10E`).

---

### 4.3 `MINOR` Issues

#### `MINOR-01` — `hyperref` PDF-String Warnings (4) & `Underfull \hbox` Warnings (7) in `main.log` and `supp.log`
- **Locations:** `main.log:544, 549–562, 576, 582`; `supp.log:565, 651, 657, 674`.
- **Evidence & Fix:**
  - `main.log:549–562`: `\author[ipr]{Mohammed Benaissa\corref{cor}}` triggers 4 `hyperref` `Token not allowed in a PDF string` warnings on `\maketitle` (`main.tex:84`). Add `\hypersetup{pdfauthor={Mohammed Benaissa}}` or `\pdfstringdefDisableCommands{\def\corref#1{}}` after `\usepackage{hyperref}`.
  - `main.log:544`: `Underfull \hbox (badness 10000)` at `main.tex:65–75` from consecutive `\\` line breaks in Program Summary; end lines with `\par\noindent` instead of `\\`.
  - `main.log:576, 582` & `supp.log:565, 651, 657, 674`: Eliminate long inline `\code{...}` identifiers in prose or add `\allowbreak`.

#### `MINOR-02` — Banned `[!htbp]` Float Specifiers & `\resizebox{\textwidth}{!}{...}` Font Scaling
- **Locations:** `data/main_perf_table.tex:1, 6`, `s5_perf.tex:22`, `supp.tex:281, 361`, `data/si_warm_perf_table.tex:1, 62`, `data/si_pure_upstream_table.tex:5`.
- **Concrete Fix:** Replace `[!htbp]` with `[tbp]` / `[htbp]`; replace `\resizebox{\textwidth}{!}{...}` in `Table 3`, `Table S6`, and `Table S11` with `\scriptsize`, compact column headers, and `\setlength{\tabcolsep}{3.2pt}` so font metrics remain consistent across tables.

#### `MINOR-03` — `highlights.txt` Sports Slang (`beats`), Shorthand `Cu500x10E`, and Version Tag
- **Location:** `highlights.txt:1–5` (current lengths: 80, 81, 78, 76, 75 chars excluding `- `, all $\le 85$ chars).
- **Concrete Drop-In Replacement (`<= 83` chars each, zero hype/sports slang):**
  ```text
  - Standalone C++20, CUDA, and Python relativistic single-site scattering engine
  - Coupled 2x2 Dirac RK4 achieves O(h^4) convergence across Z=1-103 atoms
  - Perturbation-split GPU FP32 runs 500 disordered sites x 10 energies in 70 ms
  - Voronoi-Bayesian Z=0 empty spheres cut open-lattice potential error by ~48%
  - ASE cluster builder, caching, HDF5/NOMAD ML schema, 3D ray-tracer, and TUI
  ```

#### `MINOR-04` — Non-Sequential & Version-Tagged Figure Filenames
- **Locations:** `paper/pub1_cpc/figures/` (`fig0_architecture.pdf` = Fig. 1 .. `fig6_v014_empty_spheres.pdf` = Fig. 6, `fig5_gpu_precision_and_scaling.pdf` = Fig. 7, no `fig7`, `fig8` = Fig. 8; two `figS1_*` files, no `figS3`, `figS5` = Fig. S11, `v013`/`v014` in filenames).
- **Concrete Fix:** Rename figure files sequentially (`fig1_...`–`fig8_...`, `figS1_...`–`figS11_...`) without internal version tags (`v013`, `v014`) before assembling the CPC submission tarball.

#### `MINOR-05` — Minor Math/Physics Typography & Front/Back-Matter Polishes
- **Locations:**
  - `s2_theory.tex:48` vs. `supp.tex:157`: Use $n_i(r)$ (3D electron number density) vs. $\rho_{\mathrm{rad},i}(r) = 4\pi r^2 n_i(r)$ consistently so $\rho$ does not switch between volume and radial density.
  - `s2_theory.tex:66` Eq. (9): Clarify explicit $\hbar c$ and $2 m_e c^2$ factors vs. the Rydberg atomic units ($\hbar = 2m_e = 1, c = 2/\alpha_{\mathrm{FS}}$) declared at `s2_theory.tex:5` (matching `supp.tex:66`).
  - `s4_validation.tex:5` / `numbers.tex:18`: Replace `$|S_\ell| \le 1.000000$` (`\TOneMaxS`) with exact `$|S_\ell| \le 1$` (avoiding 7-digit false precision on an exact unit-disk bound).
  - `main.tex:92` (CRediT): Add `Software, Validation, Visualization, Writing -- review & editing` for completeness on a single-author software paper.
