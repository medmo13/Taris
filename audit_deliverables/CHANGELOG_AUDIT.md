# Taris v0.1.7 CPC Audit — Change Log

## Round 1 -> Round 2 (Comprehensive Independent Audit + Fixes)

### A. C++ / CUDA / C11 ABI / Python / Packaging Fixes (Commit `bf89120` on `audit/cpc-v017-bulletproof`)
- **Koelling–Harmon SR exterior mass matching (`src/core/continuum.cpp`, `src/gpu/taris_gpu.cu`):** Switched all 3 SR `m_mt` boundary-matching points from interior `M_in(r_MT^-)` to exterior `M_ext(V0)`. Oracle 2 `|t_0^{SO} - t_0^{SR}|` dropped `2.90e-4 -> 7.44e-16` (fresh rerun).
- **Interstitial Fermi reference `ef_tr_ry` (`src/core/muffintin.cpp`):** Removed double-subtracted interstitial exchange so `ef_tr_ry = v_cons_ry + kf_int^2`. Restored positive Cu `v0_snell_ev` (`+8.073, +5.787 eV` on HL) and improved MgO 2D `R_P` (`0.0488 -> 0.0266`) and Ag 2D `R_P` (`0.0680 -> 0.0475`).
- **Genuine Norman charge-neutrality radii (`src/core/muffintin.cpp`):** Implemented overlapped radial density charge integration `\int_0^{R_N} rho(r) dr = Z` and `SO(3)`/permutation-invariant ratio scaling `d_ij R_i/(R_i+R_j)` for `norman`/`afolp`, separating equal-sphere `touching` and `overlap`.
- **Final-State-Rule core orbital & SO dipole integrals (`src/core/radial_integrals.cpp`, `src/core/continuum.cpp`, `src/gpu/taris_gpu.cu`):** Fixed zeroed `np_{1/2} -> eps s_{1/2}` (`0 -> 8.028e-3 a_0^{5/2}`), added `Delta j = 0` (`e1_dj0`), used unperturbed ground-state initial core spinor, raised GPU stored-wave cap `l <= 6 -> l <= 8`, and returned explicit error `rc=6` instead of silent `0+0j` for unstored continuum waves.
- **`export_msspec` `ipot` & `taris_tmat_get_entry_so` (`python/taris/calculator.py`, `src/core/taris_api.cpp`):** Fixed `ipot` from relativity code (`1/2/3`) to real/complex potential flag (`0/1`), keeping verified `np.conj(k_eff)` and `np.conj(t)`.
- **Explicit C++ `ScfCache` control (`src/core/atomic_scf.cpp`, `include/taris/taris.h`, `python/taris/calculator.py`):** Added `clear_scf_cache()` / `set_scf_cache_enabled(bool)` wired to `Calculator(cache=False)`.
- **Units, ML descriptors, IMFP, visualization, NOMAD & packaging:** Updated `korringa.py` radial units to `Bohr^(5/2)` / `Bohr^(7/2)`; fixed `descriptors.py` `surface_exposure` to exact `SO(3)` invariance (`0.5556 -> <1e-15`); stoichiometry- & phase-aware `TPP-2M` (`imfp.py`); 3-fold hollow-site `O-Cu` bonds (`viz.py`); loopback proxy bypass (`nomad.py`); `TarisConfig.for_haxpes`; pure ISO C11 ABI test (`7/7` CTest Release+CUDA & ASan+UBSan, `117 passed, 1 skipped` pytest); lazy optional imports + `CMakeBuildPy` wheel packaging + `testpaths=["tests"]` + `-O3` Debug guard + `README.md` fixes.

### B. Fair Benchmarks, Out-of-Sample Leakage Controls & Artifact Regeneration (`repro-runner`)
- Rebuilt unmodified upstream comparators (`PHAGEN`, `FEFF6L`, `FEFF10` Seq/MPI, `EDAC`, `MSCD`) with `-O3 -march=native` (`OPENBLAS_NUM_THREADS=1`).
- Replaced rigged 37-subprocess Ry-bug `PHAGEN` benchmark (`807x`) with single native `' ev'` multi-energy `PHAGEN` (`1.224 s` on Cu 55-at 37E, `27.757 s` on disordered Cu 200-at 10E).
- Separated matched 55-atom non-SCF `FEFF10` (`0.567 s` Seq) from iterative 55-atom `SCF 4.0` (`17.943 s` Seq); reported `FEFF6L potph` (`0.038 s`) winning honestly on ordered 55-at Cu.
- Reran truly uncached (`cache=False` incl. C++ `ScfCache`) 5-rep warm scaling, fresh `v0.1.7` GPU Suite-A stereograms (replacing stale `v0.1.2`), cold CUDA init (`97-120 ms`), and real end-to-end MS runtime share (`0.58%-1.23%` on 2D `EDAC`, `1.70%` on 63-site KKR FMS XANES).
- Disclosed `FEFF6L` forward `R_P = 0.9411` (`r = 0.9710`) alongside backward `R_P = 0.0182` (`r = 0.9982`).
- Separated physical `E_MT` (eV) from dimensionless BO `loss`; fixed `0`-ES `MSCD` misattribution on `Cu(111)` and `S/Ni(001)`; executed `$N_{\mathrm{ES}}=0$` nuisance controls + 2-split frozen-alignment out-of-sample tests across all four 63-atom tetrahedral solids.
- Rebuilt all 469 `numbers.tex` macros, 7 `.tex` table files, 19 Main+SI PDF/PNG/CSV figure sets (fixing `Fig. S8c` / `figS9(c)` floating O atom, `Fig. 2`, `Fig. 4c`, `Fig. 5`, `Fig. 6b`), and portable `./paper/pub1_cpc/REPRODUCE_ALL.sh`.

### C. Theory, Citations, Prose & Layout Fixes (Coordinator Master Draft)
- Installed `/home/mohammed/Desktop/REAL-WORK/00000000000MST/mst_notation.sty` in both `main.tex` and `supp.tex`; fixed `eq:kkr_G0` (`k` and `Y_{L''}^*`), `eq:ped_cross` (removed illegal `\tau^*` conjugation, added `z_surf`), `eq:rad_integrals` (`a_0^{5/2}, a_0^{7/2}`), `eq:norman_rmt`, `eq:perturbation_split`, `eq:emt_functional`, `eq:hl_sigma`, `eq:dirac_first_order`, `eq:unitarity_telemetry`, `eq:si_sommerfeld`, `eq:si_imfp_inv`, `Table S1` `MsSpec` conjugation, and Algorithms S1-S6.
- Replaced `refs.bib` with 74 verified entries (`r2_refs_verified.bib`): fixed `Sebilleau2006`, `Stobbe1930`, `Larsen2017`, `Hedin1969`; swapped `Despont2006 -> Huff1997` and `Koelling1977 -> Wood1978` where inverted; added `FEFF10`, `NOMAD`, `XASLIB`, `EELSDB`, `Barton1986`/`Huff1994`, `Tanuma1991a/1991b/2011`, `Norman1976`, `Anderson1965`, `Pulay1980`, `Slater1972`, `Latter1955`, `Keller1971`, `Glotzel1980`, `Jarlborg1979`, `ES2MS`, `PMSCO`, `AiiDA-KKR`, `SPR-KKR`, `FDMNES`, `FPMS`, `LSMS-3`, `CONTINUUM`, `Salvat1995`, `Ankudinov1996`, `Steinhardt1983`, and switched `supp.tex` to `\bibliography{refs}`.
- Eliminated all `SciSlop` L1-L4 findings (`0/0/0/0`), all unreferenced labels (`0/30`), all reference-code bleeds outside validation/cross-code/SI, all legacy filename leaks, all promotional multipliers, all `[!htbp]` and `\resizebox`, and all LaTeX warnings/overfull boxes (`main.log`: NONE, `supp.log`: NONE).

## Round 2 -> Round 3 (All 7 MAJOR + 8 MINOR from `fresh-referee-r2` Resolved)
- **MAJOR-1 (`s4_validation.tex`):** Clarified `0.1705` vs `0.1326` as single-energy (100 eV) `fort.55` radial matrix-element magnitudes $|R_{2p\to\varepsilon d}^{E1}|$, not Pendry $R_P$.
- **MAJOR-2 (`s4_validation.tex`, `supp.tex`, `fig6`, `figS8`, `mode_b_leakage_audit.json`):** Corrected cluster sizes from `63-atom` to `47 real atoms` (`63` total sites with `+16` ES); updated `fig6(c)` ZnS Mode-B legend dynamically (`+0 ES`); archived exact 120-pt `nuisance_only_0_empty_spheres` curves and plotted `Zero-ES control (N_ES=0)` on both `fig6(c)` and all 4 panels of `figS8`.
- **MAJOR-3 (`supp.tex`):** Synced Section S5 prose and `figS6_empty_spheres_bo` caption to the actual 3-bar panel (a) and 4-system held-out generalization panel (c).
- **MAJOR-4 (`s2_theory.tex`, `supp.tex`):** Removed unimplemented static-$X\alpha$ `1/2 V_{MT,0}` claim; documented uniform $E_{\mathrm{F,tr}} = V_{\mathrm{MT,0}} + (k_{\mathrm{F}}^{\mathrm{int}})^2$.
- **MAJOR-5 (`s3_architecture.tex`):** Updated Mode-A BO weights to exact code default `(1.0, 1.0, 0.35, 0.35)`.
- **MAJOR-6 (`supp.tex` Alg. S1):** Replaced `finite-nucleus radius R_nuc(Z)` with the actual point-nucleus Coulomb boundary condition ($\gamma = \sqrt{\kappa^2 - (Z\alpha_{\mathrm{FS}})^2}$).
- **MAJOR-7 (`supp.tex` Sec. S9, Table S15, `REPRODUCE_ALL.sh`):** Changed `--full` to `--live` (and added `--full` alias in `REPRODUCE_ALL.sh`), wrapped shell commands in `\begin{verbatim}` so `--` never turns into en-dash `–`, and fixed Table S15 generator scripts (`run_fair_crosscode_and_e2e_benchmark.py`, `run_pub1_z103_audit.py`).
- **MINOR-1..8:** Fixed `fig4(c)` `(c)` tag overlap; `fig5(b)` dynamic `lmax=26, 27`; `figS5(b)` separate `GPU Mixed / TC VRAM (MiB)` curve (`56.0 MiB`); `fig2` caption signed diverging residual `\Delta(I/I_{\max})`; `supp.tex` relative `\code` font & Table S12 caption label cleanup; `figS9(b)` distinct emerald/violet `Ga`/`As` colors; `601f544` `l>=14` in `app.py:1349` and `README.md:122` (+ regenerated `figS11`); stripped internal header and uncited `Tanuma1993` from `refs.bib`.

## Round 3 -> Round 4 (5 Objective Minor Items from `fresh-referee-r3` Resolved)
- **MINOR-1 (`supp.tex` Table S7):** Updated `taris_nomad_showcase.zip` exact size (`1,878,130 B`), entry byte counts, and `Si29X10`/`As16Ga13X10` `E_MT` values (`4.58 -> 2.31 eV`, `4.41 -> 1.92 eV`) directly from `data/taris_nomad_showcase_manifest.json`.
- **MINOR-2 (`s4_validation.tex`):** Clarified Fig. 7c vs `\STab{tab:si_pure_acc}` (single-site speed-suite parity) instead of `\STab{tab:si_perf}`.
- **MINOR-3 (`s5_perf.tex`, `supp.tex`):** Trimmed Fig. 8a caption to plotted `(1T)`/`(Seq)` pointing to Table S11 for multi-process runs; corrected Fig. S9f caption (`Si l=2` exceeds `1.0` below `~60 eV`, `l=1` peaks at `0.975`).
- **MINOR-4 (`supp.tex`, `figures/`):** Added `\FloatBarrier` before `si_perf_table.tex` so Tables S8-S9 render before non-floating Table S10; removed orphaned `figS1_leed_and_cdad.*`; updated Table S15 to `figures/fig0--fig6, fig8`.
- **MINOR-5 (`refs.bib`, `supp.tex`):** Neutralized `refs.bib:4` header comment and updated Table S4 commit tag to `601f544`.

## Final Confirmation (`fresh-referee-r4`: `CRITICAL: 0, MAJOR: 0, MINOR: 3`)
Two consecutive cold, memoryless CPC referee rounds returned **`CRITICAL: 0, MAJOR: 0`**:
- `fresh-referee-r3`: `CRITICAL: 0, MAJOR: 0, MINOR: 5` (`r3_fresh_review.md`).
- `fresh-referee-r4`: `CRITICAL: 0, MAJOR: 0, MINOR: 3` (`r4_fresh_review.md`).
All 3 final Minor items were resolved immediately:
- **MINOR-1 (`supp.tex` Table S6):** Updated hardcoded `Void (%)` for Si 2p (35 at) and GaAs 3d (29 at) to exact JSON values `63.8 -> 30.4` and `67.0 -> 22.7`.
- **MINOR-2 (`python/taris/tui/app.py:789`, commit `aab0cae`, `figS11`):** Updated `|E1|`/`|E2|` units to canonical `Bohr^5/2` and `Bohr^7/2` (`6 passed` in `test_tui.py`).
- **MINOR-3 (`supp.tex`):** Fixed EDAC Jacobi-convergence cross-ref to `Fig.~\ref{fig:si_es_bo}b` (SI Fig. S5b).

## Post-R4 Author Correction — Flat-Top `(hkl)` Surface Hemispheres & Conventional Cubic Miller Indices
- **`python/taris/surface.py` (`carve_surface_cluster`):** Centered `shape="hemisphere"` radial cutoff on `(x_abs, y_abs, z_surf_slab)` so the wide flat `(hkl)` crystal surface plane sits at `z = z_surf` and the curved hemispherical bowl hangs underneath (`||r - r_hemi_center|| <= R + 1e-7`), retaining tagged adsorbates within `R`, validating emitter depth `<= R`, and preserving `taris_facet`.
- **`python/taris/surface.py` (`make_surface_slab`):** Fixed critical orientation bug where `ase_build.bulk(symbol)` defaulted to `cubic=False` (primitive rhombohedral cell), causing `facet=(0,0,1)` on `"Si"`, `"GaAs"`, `"Cu"`, and `"Ni"` to cleave `(111)` planes instead of conventional `(001)` planes. Now calls `cubic=True` with `ValueError` fallback for non-cubic (e.g., hcp) elements.
- **TUI presets & tests (`python/taris/tui/{builder,app}.py`, `tests/python/{test_v014_ecosystem,test_tui,test_surface_bo_viz_tui_fuzz}.py`):** Replaced `"Diamond Si"` / `"Zincblende GaAs"` bulk-sphere defaults with `"Si(001) Hemisphere"` and `"GaAs(001) Hemisphere"` (with `PRESET_ALIASES`), updated oracle/fuzz tests, and added a flat-top + `z_surf == a/4` regression test (`117 passed, 1 skipped, 172 subtests passed`).
- **Fresh PED benchmark, figures & PDFs:** Re-ran `benchmarks/run_v014_empty_spheres_study.py` on oriented flat-top hemispheres (`layers=8, R=7.5 Å`: `Si(001)`: `52` at., `+18` ES, `E_MT: 8.29 -> 6.02 eV`, void `76.6% -> 55.0%`; `GaAs(001)`: `40` at., `+18` ES, `E_MT: 7.64 -> 5.42 eV`, void `78.2% -> 58.4%`; `S/Ni(001)`: `37` at. true `Ni(100)`, `+0` ES, `E_MT: 5.82 -> 5.15 eV`), regenerated `numbers.tex`, `fig6`, `figS6`, `figS7`, `figS9`, `figS10`, `figS11`, updated `s4_validation.tex` & `supp.tex` (explicitly distinguishing surface PED hemispheres from 47-atom bulk XANES/EELS cells), and recompiled `main.pdf` (28 pp) and `supp.pdf` (27 pp) with `0` warnings/overfulls/errors.

