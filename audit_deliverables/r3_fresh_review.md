# Independent Referee Report (`fresh-referee-r3`) — *Computer Physics Communications* (CPiP)

**Manuscript:** *Taris: A relativistic single-site scattering, optical self-energy, and radial matrix-element engine for electron and X-ray spectroscopies*  
**Author:** Mohammed Benaissa  
**Software Version Audited:** `Taris v0.1.7`  
**Review Protocol:** Cold, independent, memoryless inspection of `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/paper/pub1_cpc/` (`main.pdf`, `supp.pdf`, LaTeX sources, `refs.bib`, `numbers.tex`, `data/*`, `figures/*`, `cover_letter.txt`, `highlights.txt`, `REPRODUCE_ALL.sh`) and the compiled C++20/CUDA/Python codebase (`include/`, `src/`, `python/`, `tests/`, `CMakeLists.txt`, `pyproject.toml`, `README.md`, `LICENSE`), including full PDF page rendering and read-only execution of CTest (`build` Release + `build_asan` ASan/UBSan) and `pytest`.

---

## Executive Summary & Verdict

**Verdict:** **`MINOR REVISION`**  
**Exact Issue Counts:** **`CRITICAL: 0, MAJOR: 0, MINOR: 5`**

`CRITICAL == 0` and `MAJOR == 0`. This is a well-engineered, mathematically rigorous, and unusually transparent *Computer Programs in Physics* submission. All core equations in the main text and Supplementary Material match the C++20, CUDA, and Python implementation line-for-line; all 7 native C++/ISO-C11 test binaries pass under both Release and Address/UndefinedBehavior Sanitizers (`build` in `1.08 s`, `build_asan` in `2.54 s`); all 117 Python tests pass (`1 skipped` for optional external `feff6l`); and every performance, cross-code, and empty-sphere claim is bounded honestly with negative results, nuisance-parameter controls, out-of-sample energy splits, and Amdahl's-law end-to-end runtime shares.

Five genuine, localized **MINOR** discrepancies in cross-references, figure captions/CSV sidecars, Supplementary table metadata/float ordering, and `refs.bib` header comments were identified during cold verification and can be resolved in a single brief pass.

---

## Audit Checklist Evaluation

### 1. Theory, Equations & Algorithms (`PASS` — 0 Critical, 0 Major)
- **Unified MST notation & units (`main.tex:8`, `supp.tex:8`, `mst_notation.sty`, `s2_theory.tex:3-35`):** Matrix/vector macros (`\Tm`, `\Gz`, `\taumat`, `\Ie`, `\Amat`), Condon–Shortley Gaunt integrals, complex-symmetric non-Hermitian reciprocity in Eq. (4) (no spurious conjugation of $\taumat$ when $\mathrm{Im}\,\Veff \le 0$), radial dipole/quadrupole dimensions ($a_0^{5/2}$ and $a_0^{7/2}$ carrying $\mathrm{e}^{\mathrm{i}\delta_\kappa}$ in Eq. 5 and Eq. S6), and the three $t$-matrix gauges ($t_\kappa = \mathrm{e}^{\mathrm{i}\delta_\kappa}\sin\delta_\kappa$, Faulkner–Stocks $-t_\kappa/k$, and $+t_\kappa/k$, plus conjugated $t_\kappa^*$ for $\mathrm{e}^{-\mathrm{i}k^* r}$ propagators) are exact and mutually consistent. Internal Rydberg-to-Hartree conversions (`0.5 * v_ry` with `c_au = 1 / alpha_FS` in `src/core/continuum.cpp:259-297` and `src/gpu/taris_gpu.cu:1232-1236`) match Main Eq. (11) and Supplementary Eqs. (S1)–(S2) identically.
- **Interstitial Fermi reference $E_{\mathrm{F,tr}}$ (`s2_theory.tex:48`, `supp.tex:129, 195`, `src/core/muffintin.cpp:1517-1527`):** $V_{\mathrm{MT,0}} = V_{\mathrm{C}}^{\mathrm{int}} - (3\alpha_{\mathrm{X}\alpha}/\pi)k_{\mathrm{F}}^{\mathrm{int}}$ and $E_{\mathrm{F,tr}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$ match across prose, Algorithm S2, `v0_snell_ev`, and C++ source without double-subtracting exchange.
- **Koelling–Harmon exterior mass $M_{\mathrm{ext}}(V_0)$ (`s2_theory.tex:89`, `supp.tex:66`, `src/core/continuum.cpp:249-251`, `src/gpu/taris_gpu.cu:1489, 1603-1604`):** Boundary logarithmic derivatives use $M_{\mathrm{ext}}(V_0) = 1 + \frac{1}{4}\alpha_{\mathrm{FS}}^2(E - V_0)$ on both CPU and GPU, achieving $7.44\times 10^{-16}$ equivalence between scalar-relativistic $\ell=0$ and Dirac $\kappa=-1$ (`data/tier0_analytical_results.json`).
- **Point-nucleus SCF boundary condition (`supp.tex:73, 151`, `src/core/atomic_scf.cpp:166-171`):** Consistently documented and implemented with point-nucleus relativistic Frobenius exponent $\gamma = \sqrt{\kappa^2 - (Z\alpha_{\mathrm{FS}})^2}$ across $Z=1\text{--}103$.
- **Norman neutrality radii & Pass-1/Pass-2 empty-sphere sizing (`s2_theory.tex:44`, `supp.tex:194`, `src/core/muffintin.cpp:855-1065`):** Overlapped radial charge densities are integrated in IEEE-754 double precision to $\int_0^{R_{\mathrm{Norm}}^{(i)}} \rho_{\mathrm{rad,tot},i}(r)\,\mathrm{d}r = Z_i$ over real atoms ($Z_i > 0$) before sizing $Z=0$ empty spheres to void clearance.
- **Mode-A BO objective & weights (`s3_architecture.tex:67`, `supp.tex:251`, `python/taris/optimize.py:134, 241-247`):** Exact match on $\mathcal{L}_{\mathrm{A}} = w_{\mathrm{MT}}(E_{\mathrm{MT}}/3\;\mathrm{eV}) + w_{\mathrm{frac}} f_{\mathrm{void}} + w_{\mathrm{ov}}(4\bar{\alpha}_{\mathrm{ov}})^2 + w_{\mathrm{pars}}(N_{\mathrm{ES}}/N_{\mathrm{real}})$ with weights $(1.0, 1.0, 0.35, 0.35)$ and evaluation domain $|\mathbf{r}-\mathbf{R}_i| \ge 0.45\,R_{\mathrm{MT}}^{(i)}$ inside $R_{\mathrm{core}} = 0.85\,R_{\mathrm{env}}$.
- **Empirical `TPP-2M` optical decoupling (`s2_theory.tex:73-74`, `supp.tex:82-90, 233-243`, `src/core/continuum.cpp:1619-1648`, `python/taris/imfp.py:44-66`):** Closed-form NR and 6-step Newton SR/SO inversion match $\mathrm{Im}\,k(E) = [2\lambda_{\mathrm{IMFP}}(E)]^{-1}$ to $3.55\times 10^{-15}\;\text{\AA}$ (`E_ext >= 50 eV` domain and loss of strict Kramers–Kronig analyticity stated explicitly).
- **Tier-0 analytical oracles & Algorithms S1–S6:** All six analytical/MMS benchmarks and Algorithms S1–S6 match the compiled implementation and archived JSON outputs.

### 2. Code-to-Paper Exactness (`PASS` — 0 Critical, 0 Major)
- **Packaging, dependencies & license:** `pyproject.toml` (`numpy>=1.24` sole required dependency; optional extras `ase`, `bo`, `viz`, `hdf5`, `tui`, `all`), `CMakeLists.txt` (`CMAKE_C_STANDARD 11`, `CMAKE_CXX_STANDARD 20`, `CMAKE_CUDA_STANDARD 17`, no `-ffast-math`), `LICENSE`, `README.md`, `main.tex`, `supp.tex`, and `cover_letter.txt` all specify `v0.1.7` and `GPL-3.0-or-later`.
- **Centrifugal $\ell \ge 14$ promotion & dynamic norm rescaling:** `src/gpu/taris_gpu.cu:1236, 1395, 2704, 2979-2998` and `src/core/continuum.cpp:568-580` match the paper: guard thresholds $10^{80}$ (`FP64`) and $10^{10}$ (`FP32`), and under `mixed`/`tensor_fp16` channels $\ell < 14$ ($\ell \le 13$) run in `FP32` while $\ell \ge 14$ promote to `FP64` (pure `fp32` and `fp64` run all channels uniformly).
- **Telemetry, adapters, caching & descriptors:** `max_unitarity_err` (`include/taris/taris.h:471-475`, `src/core/continuum.cpp:1790-1812`, Main Eq. 13), `MsSpec` `ipot=0/1` (`python/taris/calculator.py:127-139`), `fort.35`/`fort.55` conjugation (`python/taris/io/msspec.py:240-248`), `taris.korringa_bundle/v1` and `taris_tmatrix_get_device_ptrs` (`include/taris/taris.h:675-705`, `python/taris/io/korringa.py`), thread-safe 256-entry C++ `ScfCache` bypassed when `cache=False` (`src/core/atomic_scf.cpp:25, 439-461`, `python/taris/calculator.py:756-779`), and 55 $\mathrm{SO}(3)$-invariant descriptors (`python/taris/descriptors.py:113-191`) all match the manuscript and SI descriptions.

### 3. Numbers, Fairness, Leakage & Negative Results (`PASS` with Minor Cross-Ref/SI Table Notes)
- All 469 macros in `numbers.tex` agree with `data/*.json`, `data/*.tex`, `abstract.tex`, `cover_letter.txt`, and `highlights.txt`.
- Tetrahedral open-lattice cluster counts (`47` real atoms, `63` total sites with `+16` $Z=0$ empty spheres), single-energy `fort.55` $|R_{2p\to\varepsilon d}^{E1}|$ (`0.1705` vs `0.1326` at `100 eV` without a single-point $R_P$), `FEFF6L` backward (`R_P = 0.0182`) and forward (`R_P = 0.9411`) metrics, single-core `FEFF6L` speed leadership on ordered 55-atom Cu (`0.038 s` vs `0.071–0.209 s` Taris GPU and `0.096 s` OpenMP), matched 55-atom non-SCF (`0.567 s`) vs iterative SCF (`17.943 s`) `FEFF10`, single-invocation `-O3 -march=native` `PHAGEN`, Amdahl's-law end-to-end MS shares (`0.58%–1.23%` in 2D `EDAC`, `1.7%` in 63-site 42E KKR FMS), and `N_ES = 0` nuisance controls + two-split frozen-alignment out-of-sample XANES/EELS tests are all transparently and accurately reported. (See **MINOR-1** and **MINOR-2** below for two localized SI cross-reference/metadata mismatches.)

### 4. Citations & Novelty (`PASS` with Minor `.bib` Comment Cleanup)
- All 73 BibTeX keys in `refs.bib` are unique, all 73 are cited across `main.tex` (70 entries) and `supp.tex` (38 entries) with **zero uncited entries** and **zero BibTeX warnings** (`main.blg`, `supp.blg`), and DOIs/pages/authors are verified (only the 1963 Herman–Skillman and 1967 Loucks monographs and the `XASLIB`/`Textual` web/software entries lack journal DOIs, explicitly noted).
- Prior art (`RADIAL` Salvat 1995/2019, Desclaux/Ankudinov Dirac–Fock, `ES2MS` Xu 2016, `AiiDA-KKR`, `Corvus`/`FEFF10`, `LSMS` GPU Eisenbach 2017, `FPMS` Hatada 2010 / `FDMNES` Joly 2001) is cited and bounded fairly without overclaiming. (See **MINOR-5** for a leftover internal revision comment on `refs.bib:4`.)

### 5. Visual & Layout Check (`PASS` with Minor Caption/Plot Alignment Notes)
- Inspected all main and SI figures (`fig0`–`fig6`, `fig8`, `figS1`–`figS11`) directly via `read_file` and rendered all 28 pages of `main.pdf` and 27 pages of `supp.pdf` via `pdftoppm`: typography is crisp, axes and units are clear, zero overlapping labels, zero floating unbonded atoms in `figS9c` (3-fold fcc-hollow $\mathrm{O}\text{--}\mathrm{Cu}$ bonds clearly rendered), and zero LaTeX overfull-box or undefined-reference warnings. (See **MINOR-3** and **MINOR-4** for minor caption-vs-panel and `longtable` float-ordering items.)

### 6. CPC (CPiP) Program Summary & Editorial Standards (`PASS`)
- Structured CPC Program Summary is complete and accurate (`main.tex:55-67`).
- `highlights.txt` has 5 bullets of `79, 77, 76, 72, 75` characters (all $\le 85$ characters including the leading `- `).
- CRediT statement, competing-interest declaration, funding acknowledgement, Generative-AI disclosure (`main.tex:93-95`), and `GPL-3.0-or-later` data/code availability statement meet all Elsevier CPC editorial policies.

---

## Classified Findings (`CRITICAL: 0, MAJOR: 0, MINOR: 5`)

### `MINOR-1` — Mismatched NOMAD showcase bundle metrics in Supplementary Table S7 vs archived manifest
- **Location:** `paper/pub1_cpc/supp.tex:428, 441-444` vs `paper/pub1_cpc/data/taris_nomad_showcase_manifest.json` and `benchmarks/taris_nomad_showcase.zip`.
- **Evidence:**
  1. `supp.tex:428` reports `benchmarks/taris_nomad_showcase.zip, 1,866,429 bytes`, whereas the actual archive on disk and `data/taris_nomad_showcase_manifest.json` (`"zip_bytes": 1878130`) measure `1,878,130 bytes` (and `cu001_2p_ped` in `supp.tex:441` is `618,819 B` / `1,519,524 B` vs hardcoded `617 KB` / `1,515 KB`).
  2. `supp.tex:443` lists `si_diamond_2p_bo_es` (`Si29X10`, `39` sites = 29 real Si + 10 BO ES) with `$E_{\mathrm{MT}}$ $5.18\!\to\!3.23\;\mathrm{eV}$`. Those values belong to the **35-atom** Si PED cluster (`45` total sites) in Table S6 (`v014_empty_spheres_results.json`), whereas `data/taris_nomad_showcase_manifest.json` (`bo_emt_ev.si_diamond_2p_bo_es`) records `4.58 -> 2.31 eV` (`4.5837 -> 2.3104 eV`) for `Si29X10` (and `4.41 -> 1.92 eV` vs `4.41 -> 2.02 eV` for `gaas_zb_3d_bo_es` in `supp.tex:444`).
- **Recommendation:** Populate Table S7's byte counts and $E_{\mathrm{MT}}$ values directly from `data/taris_nomad_showcase_manifest.json` via `numbers.tex` macros.

### `MINOR-2` — Wrong Supplementary Table cross-reference for 2D stereogram GPU precision parity in Section 4.5
- **Location:** `paper/pub1_cpc/s4_validation.tex:88` (Main Section 4.5, p. 17).
- **Evidence:** Section 4.5 states: *"benchmarking every 2D stereogram against MsSpec fed with CPU double-precision tensors (Fig. 7c and Supplementary Table S10)."* `\STab{tab:si_perf}` resolves to **Supplementary Table S10** (`data/si_perf_table.tex`, `supp.pdf` pp. 19–20), which tabulates cold-subprocess wall times, Host RSS, GPU VRAM, and promoted-$\ell$ counts for the 55-atom and disordered Cu speed campaigns—it contains no 42-atom $\mathrm{Cu}(001)$ 2D stereogram $R_P$ or $\max|\Delta t_\ell|$ data (and Supplementary Table S13 `tab:si_pure_acc` covers single-site parity across the six speed suites rather than the 42-atom 2D stereogram suite `v012_gpu_results.json:suite_a_stereogram`).
- **Recommendation:** Either add a compact 4-row Supplementary table for `v012_gpu_results.json:suite_a_stereogram` or update the pointer to `\STab{tab:si_pure_acc}` while clarifying that the 2D stereogram $R_P$ values are shown in Fig. 7c.

### `MINOR-3` — Localized caption-vs-panel and CSV sidecar discrepancies in Main Fig. 8a, Supplementary Fig. S9f (`figS10`), and Main Fig. 6c
- **Location:** `paper/pub1_cpc/s5_perf.tex:29` (`figures/fig8_cross_code_speed.png`), `paper/pub1_cpc/supp.tex:454` (`figures/figS10_viz_and_diagnostics.png` & `.csv`, `scripts/make_pub1_si_showcase_figures.py:539`), and `scripts/make_pub1_v014_figure.py:165-179, 219` (`figures/fig6_v014_empty_spheres.png` & `.csv`).
- **Evidence:**
  1. **Main Fig. 8a (`s5_perf.tex:29`):** The caption claims panel (a) compares `unmodified PHAGEN (1T, 14p), FEFF6L, matched non-SCF FEFF10 (Seq, MPI-8), and Taris`, but the bar chart in panel (a) plots only `PHAGEN 1T` and `FEFF10 Seq (pot+xsph)` (the `14p` and `MPI-8` timings appear in Main Sec. 5 prose and Supplementary Table S11, not in Fig. 8a).
  2. **Supplementary Fig. S9f (`supp.tex:454`, file `figS10_viz_and_diagnostics`):** The caption writes *"In panel (f), $\mathrm{Si}\;\ell=1,2$ exceed $1.0$ below $\sim 70\;\mathrm{eV}$"*, whereas over the plotted $25\text{--}260\;\mathrm{eV}$ grid **only $\mathrm{Si}\;\ell=2$** exceeds $1.0$ ($\approx 1.15$ at $25\;\mathrm{eV}$, crossing $1.0$ near $60\;\mathrm{eV}$), while $\mathrm{Si}\;\ell=1$ starts at $0.9750 < 1.0$ (`figS10_viz_and_diagnostics.csv:15`). Furthermore, `make_pub1_si_showcase_figures.py:539` writes only 3 of the 5 plotted curves (`Si l=0`, `Si l=1`, `Z=0 l=0`) to `figS10_viz_and_diagnostics.csv`, omitting `Si l=2` and `Z=0 l=1`.
  3. **Main Fig. 6c (`make_pub1_v014_figure.py:165-179`):** The shared panel legend includes `In-sample calibrated (+0 ES)`, which is plotted on the lower ZnS curve (`cal. (+0 ES) 0.306`) but omitted from the upper GaAs curve and its CSV sidecar rows (whereas Supplementary Fig. S7c `figS8` plots all five curves on both systems).
- **Recommendation:** Trim `(1T, 14p)` / `(Seq, MPI-8)` to `(1T)` / `(Seq)` in the Fig. 8a caption (pointing to Table S11 for multi-process runs); change `$\mathrm{Si}\;\ell=1,2$` to `$\mathrm{Si}\;\ell=2$` in `supp.tex:454` and export all 5 curves in `figS10_viz_and_diagnostics.csv`; and either plot or note the overlapping GaAs `Mode B (+0 ES, R_P = 0.0825)` curve in Fig. 6c.

### `MINOR-4` — Out-of-order table placement (`Table S10` before `Tables S8–S9`) in `supp.pdf` and orphaned `figS1_leed_and_cdad.*` files
- **Location:** `paper/pub1_cpc/supp.tex:487-495` (`supp.pdf` pp. 19–21), `paper/pub1_cpc/supp.tex:535` (Table S15), and `paper/pub1_cpc/figures/figS1_leed_and_cdad.{pdf,png,csv}`.
- **Evidence:**
  1. In Section S8.1, `data/si_warm_perf_table.tex` defines floating `table[htbp]` environments **Table S8** and **Table S9**, immediately followed by `data/si_perf_table.tex` which uses a non-floating `\begin{longtable}` (**Table S10**). Consequently, `supp.pdf` renders **Table S10** on pp. 19–20 *before* **Tables S8 and S9** on p. 21.
  2. `paper/pub1_cpc/figures/` contains an unreferenced duplicate file `figS1_leed_and_cdad.{pdf,png,csv}` identical to `figS3_leed_and_cdad.{pdf,png,csv}`, and Table S15 (`supp.tex:535`) lists `figures/fig0--fig8` even though no `fig7_*` file exists (`fig0`–`fig6` + `fig8` = 8 main figures).
- **Recommendation:** Add `\FloatBarrier` before `\input{data/si_perf_table.tex}` in `supp.tex`, delete the orphaned `figS1_leed_and_cdad.*` files, and write `figures/fig0--fig6, fig8` in Table S15.

### `MINOR-5` — Leftover internal revision comment in `refs.bib` and commit-hash provenance tag in Table S4
- **Location:** `paper/pub1_cpc/refs.bib:4` and `paper/pub1_cpc/supp.tex:304`.
- **Evidence:**
  1. `refs.bib:4` contains the internal workflow comment `% I. Verified & Corrected Entries from Original refs.bib (25 kept entries)`.
  2. `supp.tex:304` (Table S4 caption) cites `(commit \code{bf89120})`, whereas `HEAD` is now `601f544` (`bf89120` is `HEAD~1`) with uncommitted regenerated benchmark outputs in `benchmarks/`.
- **Recommendation:** Replace the internal comment on `refs.bib:4` with a neutral topical header (e.g., `% I. Core Multiple-Scattering Theory and Radial Solvers`) and synchronize the commit hash or release tag (`v0.1.7`) upon final git commit.
