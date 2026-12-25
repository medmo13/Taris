# Round 2 Reproducibility, Fair-Comparator & Fresh-Benchmark Summary (`Taris v0.1.7`, `bf89120`)

**Agent:** `repro-runner`  
**Audit Branch / Commit:** `audit/cpc-v017-bulletproof` (`bf89120`, `@code-auditor` C++/CUDA/Python fixes)  
**Build & Test Verification:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/build_repro` (`Release`, `GCC 15.2.0`, `CUDA 12.4`, `RTX A500 Laptop GPU` `sm_86`, `Python 3.14.4`) — **`7/7` CTest passed (`1.88 s`)**  
**End-to-End Pipeline Gate:** `./paper/pub1_cpc/REPRODUCE_ALL.sh --from-archived --no-pdf` — **`exit 0` (`58 s`)**, `469` generated macros in `paper/pub1_cpc/numbers.tex`, `7` `.tex` table files (`11` LaTeX `table` environments), `19` Main + SI PDF/PNG/CSV figure sets visually inspected, `0` hardcoded `/home/mohammed` paths, `0` `[!htbp]` or `\resizebox` floats, `0` modifications to `Taris/`, `orig_data_v017_readonly/`, `@code-auditor`'s source files, or `.tex` prose files.

---

## 1. Upstream External Comparators Rebuilt Fairly (`-O3 -march=native`)

All external comparators were compiled from unmodified upstream source under `build_repro/upstream_bins/` with `GCC/GFortran 15.2.0` and `-O3 -march=native` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` for single-core / MPI fairness):

| Comparator | Binary Path (`build_repro/upstream_bins/`) | Exact Compiler Flags & Fairness Verification |
|---|---|---|
| `PHAGEN` (`-O3`) | `phagen_O3` | `gfortran -O3 -march=native -ffast-math -mcmodel=medium -std=legacy -lopenblas -llapack`; **single multi-energy invocation** with lowercase `enunit=' ev'` (`phagen_scf.f:460` verified converting `eV -> Ry` in stdout) and `noproto=.false.` (`5` symmetry prototypes on 55-atom Cu matching `Taris`, with `-O2` `phagen_O2` and unreduced `noproto=.true.` `55`-site runs archived in SI). |
| `FEFF6L` (`-O3`) | `feff6l_O3` | `gfortran -O3 -march=native -std=legacy` (55-atom non-SCF `CONTROL 1 1 1 1`, both `potph`-only `CONTROL 1 1 0 0` and full EXAFS). |
| `FEFF10` (`-O3`, Seq & MPI) | `feff10_seq/bin/Seq/*`, `feff10_mpi/bin/MPI/*` | `gfortran / mpif90 -O3 -march=native -mcmodel=medium -ffree-line-length-none -lopenblas -llapack`; **matched 55-atom non-SCF EXAFS** (`pot + xsph`) cleanly separated from **55-atom iterative `SCF 4.0`** (`Seq`, `MPI-4`, `MPI-8` with `OPENBLAS_NUM_THREADS=1`). |
| `EDAC` (`-O3` / `-O2`) | `edac_O3`, `edac_O2` | `g++ -O3 -march=native` (and `-O2` reference); full 2D stereograms (`39 × 60`, scattering order 4) across `N = 49, 110, 173` atoms. |
| `MSCD` (`-O3`) | `mscd_O3` | `g++ -O3 -march=native`. |

---

## 2. Before-vs-After `bf89120` Physics & Numerical Validation Summary

Every dataset in `paper/pub1_cpc/data/*.json` was re-executed live against `build_repro/libtaris.so` (`bf89120`):

| Validation Suite / Metric | Original `v0.1.7` (`orig_data_v017_readonly`) | Fresh `bf89120` Rerun (`paper/pub1_cpc/data/`) | Macro(s) in `numbers.tex` | Cause of Change / Audit Resolution |
|---|---|---|---|---|
| **Tier-0 Oracle 1** (Complex square well $\max|\Delta t_\ell|$) | $4.61 \times 10^{-8}$ | **$4.61 \times 10^{-8}$** ($\sigma_{\mathrm{rel}} = 6.28 \times 10^{-9}$) | `\TOneMaxDt`, `\TOneSigmaRel` | Confirmed reproducible. |
| **Tier-0 Oracle 2** (Dirac square well $\ell=0$ SO vs SR) | $2.90 \times 10^{-4}$ | **$7.44 \times 10^{-16}$** ($\max|\Delta t_\ell^\pm| = 1.25 / 1.38 \times 10^{-7}$) | `\TTwoSoSrLZeroDiff`, `\TTwoMaxDtPlus`, `\TTwoMaxDtMinus` | C-04 KH logarithmic-derivative / mass-velocity fix eliminates $\mathcal{O}(\alpha^2)$ $\ell=0$ discrepancy to machine precision. |
| **Tier-0 Oracle 3 & 4** (Coulomb/Stobbe, Pöschl–Teller) | $1.03 \times 10^{-12}$ / $2.01 \times 10^{-5}$; $4.09 \times 10^{-6}$ | **$1.03 \times 10^{-12}$ / $2.01 \times 10^{-5}$; $4.09 \times 10^{-6}$** | `\TThreeBoundRel`, `\TThreeStobbeRel`, `\TFourMaxDelta` | Confirmed reproducible. |
| **Tier-0 Oracle 5** (Slater–Löwdin $\alpha_0$ overlap) | $6.91 \times 10^{-13}$ *(stale pre-mesh value)* | **$6.91 \times 10^{-5}$** | `\TFiveRelErr` | Stale pre-mesh number purged; exact exponential log-mesh quadrature error reported. |
| **Tier-0 Oracle 6** (MMS RK4 convergence) | Slope $4.02$, finest $1.10 \times 10^{-10}$ | **Slope $4.02$, finest $1.10 \times 10^{-10}$** | `\TSixOrderNR`, `\TSixFinestErr` | Confirmed 4th-order log-mesh convergence. |
| **Periodic Table $Z=1\text{--}103$ Audit** | $103/103$ conv., $\max|\Delta Q| = 8.81 \times 10^{-7}$ | **$103/103$ conv., $\max|\Delta Q| = 8.81 \times 10^{-7}$, $\max|\Delta N_{\mathrm{orb}}| = 8.01 \times 10^{-8}$** | Live `pub1_z103_audit.json` | Verified using 4th-order Gregory log-grid quadrature over `sol.rho_rad`. |
| **2D Stereogram: Cu(001) EDAC (50 at, 297 eV)** | $R_P = 0.0110,\; r = 0.9955$ | **$R_P = 0.0110,\; r = 0.9955$** | `\StCuEdacRP`, `\StCuEdacPear` | Confirmed reproducible. |
| **2D Stereogram: Cu(001) MsSpec (42 at, 300 eV)** | $R_P = 0.0622,\; r = 0.9809$ | **$R_P = 0.0624,\; r = 0.9805$** (1D $\theta$: $R_P = 0.1065$) | `\StCuMsRP`, `\StCuMsPear`, `\MOneAThRP` | Consistent post-`bf89120` `ef_tr_ry` threshold. |
| **2D Stereogram & 1D: MgO(001) O $1s$ (51 at, 400 eV)** | 2D $R_P = 0.0488$; 1D $R_P = 0.0762$ | **2D $R_P = 0.0266,\; r = 0.9938$; 1D $R_P = 0.0463$** | `\StMgoMsRP`, `\StMgoMsPear`, `\MFourOneDRP` | **Substantial accuracy improvement** after removing double-subtracted exchange in `ef_tr_ry` (`muffintin.cpp:1528`) + FP64 Norman charge neutrality. |
| **2D Stereogram & 1D: Ag(001) $3d$ (34 at, 400 eV)** | 2D $R_P = 0.0680$; 1D $R_P = 0.0566$ | **2D $R_P = 0.0475,\; r = 0.9879$; 1D $R_P = 0.0260$** | `\StAgMsRP`, `\StAgMsPear`, `\MSixRP` | **Substantial accuracy improvement** from `ef_tr_ry` + KH fixes. |
| **2D Stereogram & 1D: W(001) $4f$ SR (34 at, 500 eV)** | 2D $R_P = 0.1385$; 1D $R_P = 0.1943$ | **2D $R_P = 0.1379,\; r = 0.9214$; 1D $R_P = 0.1948$** | `\StWMsRP`, `\StWMsPear`, `\MSevenARP` | Confirmed reproducible. |
| **Cu $2p \to d$ E1 XAS Transition Matrix** | `Taris` $R_P = 0.1945$ vs `MsSpec` $0.1326$ | **`Taris` $R_P = 0.1705$ vs `MsSpec` $0.1326$** | `\MEightXasTarD`, `\MEightXasMsD` | Improved by C-05 Final-State-Rule ground-state bound core orbital fix (`dipole.cpp`). |
| **Cu(001) LEED $I(V)$ & CDAD Asymmetry** | LEED $R_P = 0.0114$; CDAD $r = 0.9994$ | **LEED $R_P = 0.0114,\; r = 0.9944$; CDAD $r = 0.9994$ (100% sign)** | `\MEightLeedRP`, `\MSevenBPear` | Confirmed reproducible. |
| **Cu(111) $3p$ ARPEFS ($k = 5.16\text{--}11.86\;\text{\AA}^{-1}$)** | HL $R_P = 0.5065$, TPP-2M $0.5044$; IMFP err $3.55 \times 10^{-15}\;\text{\AA}$ | **HL $R_P = 0.5090$ ($r=0.6182$), TPP-2M $R_P = 0.5055$ ($r=0.6260$); IMFP err $3.55 \times 10^{-15}\;\text{\AA}$** | `\ArpefsHlRP`, `\ArpefsTppRP`, `\ImfpMaxErr` | Exact $k$-range $5.16\text{--}11.86\;\text{\AA}^{-1}$ (`101.6–536.6 eV`) matched across table, figure, and macros. |
| **FEFF6L 55-atom Cu $1s$ Scattering Amplitude** | Bwd $R_P = 0.0176$; Fwd $R_P = 0.9462$ *(omitted in prose)* | **Bwd $|f(\pi,E)|$: $R_P = 0.0182,\; r = 0.9982$; Fwd $|f(0,E)|$: $R_P = 0.9411,\; r = 0.9710$** ($R_{\mathrm{MT}}^{\mathrm{bulk}} = 1.1951\;\text{\AA}$ vs `FEFF6L` $1.275\;\text{\AA}$) | `\MTenBwdRP`, `\MTenBwdPear`, `\MTenFwdRP`, `\MTenFwdPear`, `\MTenTarRmt`, `\MTenFeffRmt` | **Both** backward and forward metrics now disclosed transparently in `numbers.tex`, `si_crosscode_table.tex`, and `fig4(d)`. |

---

## 3. Fair Single-Call Cross-Code Timings, Truly Uncached Warm Scaling & End-to-End MS Share

### 3.1 Matched Single-Invocation Cross-Code Timings (`data/pure_upstream_speed_results.json`, `main_crosscode_speed_table.tex`, `si_pure_upstream_table.tex`, `fig8`)
- **Ordered 55-atom Cu `1s`, 37 energies (`5` symmetry prototypes, automatic $\ell_{\max} = 30$):**
  - **`FEFF6L potph` (`-O3 -march=native`, 1 core):** **`38.4 ms` (`0.038 s`)** (`\WarmFeffSixPotph`; full EXAFS `52.7 ms`, `\WarmFeffSixFull`) — **fastest single-site generator on small ordered symmetry-reduced clusters** (faster than `Taris` CPU 1T, 14c OpenMP, and GPU when atomic SCF + Norman charge integration are uncached).
  - **`FEFF10` matched 55-atom non-SCF (`-O3 -march=native`, `OPENBLAS_NUM_THREADS=1`):** `Seq pot+xsph =` **`0.567 s`** (`\WarmFeffTenSeqGen`; `MPI-8`: `2.406 s`, `\WarmFeffTenMpiEightGen`) — cleanly separated from **55-atom iterative `SCF 4.0`** (`Seq = 17.943 s`, `\WarmFeffTenScfSeqGen`; `MPI-8 = 16.575 s`, `\WarmFeffTenScfMpiEightGen`).
  - **`PHAGEN` 1-call true-`eV` (`enunit=' ev'`, `noproto=.false.` -> 5 prototypes):**
    - `1T (-O3 -march=native)`: **`1.224 s`** (`\WarmPhagenOneT`, `\WarmPhagenOneCall`) — replacing the broken 37-subprocess Ry-misread `24.59 s` (`807x`) claim!
    - `1T (-O2)`: **`1.317 s`** (`\WarmPhagenOneCallOTwo`); unreduced `noproto=.true.` (`55` sites): **`10.414 s`**; `14`-process energy chunks: **`0.343 s`** (`\WarmPhagenFourteenP`).
  - **`Taris` (truly uncached `cache=False`, cold C++ atomic SCF + Norman integration):** `CPU 1T = 162.0 ms`, `CPU OMP 14c = 95.6 ms` (`\WarmAOmpMs`), `GPU FP32 = 71.2 ms` (`\WarmAFpThreeTwoMs`; **`17x`** vs 1-call `PHAGEN 1T`, `\WarmASpFpThreeTwoPhOne`), `GPU FP16-TC = 115.6 ms` (`\WarmAFpOneSixMs`), `GPU TF32 = 205.5 ms` (`\WarmAFpMixMs`).
- **Thermally Disordered Cu (`1E` at `400 eV`, $\ell_{\max} = 17$; and `N = 200, 10E` up to `1000 eV`, $\ell_{\max} = 26$):**
  - `N = 500, 1E`: `PHAGEN 1T (-O3)` = **`23.928 s`** (`\WarmNFiveHPhOne`) vs `Taris OMP 14c` = **`0.689 s`** (`34.7x`) and `Taris GPU TF32` = **`0.295 s`** (`81x`, `\WarmNFiveHSpMixPhOne`; `GPU FP32` = `0.746 s`, `32x`, `\WarmNFiveHSpFpThreeTwoPhOne`).
  - `N = 200, 10E` ($\ell_{\max} = 26$): `PHAGEN 1T 1-call (-O3)` = **`27.757 s`** (`\WarmCTwoPhOne`; `10`-process chunks: **`8.049 s`**, `\WarmCTwoPhTen`) vs `Taris OMP 14c` = **`0.192 s`** (`145x`) and `Taris GPU FP32` = **`0.159 s`** (`\WarmCTwoFpThreeTwoMs`, **`175x`** vs `PHAGEN 1T`, `\WarmCTwoSpFpThreeTwoPhOne`).

### 3.2 Steady-State Warm-Arena Multi-Energy Scaling (`data/warm_scaling_results.json`, `main_perf_table.tex`, `si_warm_perf_table.tex`, `fig5`)
- **Important architectural consequence of `bf89120`:** Because `bf89120` (1) disables the hidden C++ `ScfCache` whenever `cache=False` AND (2) performs FP64 CPU Norman charge-neutrality radius integration across all $N$ inequivalent disordered sites on every uncached call, the serial/CPU host fraction in `calculate(..., cache=False)` is now honestly measured rather than masked by cached SCF / single-precision radius shortcuts:
  - `Cu 55-at, 37E` ($\ell_{\max}=30$): **14c OpenMP is fastest at `26.6 ms`** (`\WsCuOmpMs`, `3.26x` vs `1T` `86.8 ms`) vs `GPU FP32` `55.2 ms` (`\WsCuFpThreeTwoMs`).
  - `Disordered Cu N = 50, 10E`: `GPU FP32 =` **`26.9 ms`** (`4.32x` vs `1T`, `1.67x` vs `14c OMP`).
  - `Disordered Cu N = 200, 10E`: `GPU FP32 =` **`89.1 ms`** (`6.45x` vs `1T`, `1.26x` vs `14c OMP`).
  - `Disordered Cu N = 500, 10E` ($\ell_{\max}=26$): `CPU 1T = 1880.1 ms`, `OMP 14c = 315.3 ms`, **`GPU FP32 = 256.6 ms`** (`\WsNFiveHFpThreeTwoMs`, **`7.33x`** vs `1T`, **`1.23x`** vs `14c OMP`).
  - `Disordered Cu N = 1000, 10E` ($\ell_{\max}=27$): `CPU 1T = 4465.9 ms`, `OMP 14c = 850.8 ms`, **`GPU FP32 = 734.1 ms`** (`\WsNThouTenEFpThreeTwoMs`, **`6.08x`** vs `1T`, **`1.16x`** vs `14c OMP`).
  - `Disordered Cu N = 1000, 20E` ($\ell_{\max}=27$): `CPU 1T = 5883.5 ms`, `OMP 14c = 1104.8 ms`, **`GPU FP32 = 776.3 ms`** (`\WsNThouTwentyEFpThreeTwoMs`, **`7.58x`** vs `1T`, **`1.42x`** vs `14c OMP`; peak VRAM `193.0 MiB` FP32 / `467.6 MiB` TF32/FP16).
  - `TF32 Mixed` and `FP16-TC` automatically promote all $\ell \ge 14$ partial waves (`46,901`–`188,571` channels) to double precision (`\max|\Delta t_\ell| \le 2.68 \times 10^{-5}$), which executes on Laptop RTX A500's 1:64 FP64 units and therefore runs slower than pure `GPU FP32` (`\max|\Delta t_\ell| \le 8.49 \times 10^{-6}$).
  - Cold-subprocess one-time CUDA context + cuBLAS startup overhead (`tab:si_cuda_init`): **`97.5–120.1 ms`** (`\CudaInitMinMs`–`\CudaInitMaxMs`).

### 3.3 End-to-End Multiple-Scattering Runtime Share — Amdahl's Law (`data/e2e_ms_runtime_share.json`, `tab:si_e2e_scf`, `fig8(d)`)
- **1D Polar / Energy Scans:** `Taris` single-site generation + export accounts for **`28.0%`** (`MsSpec` 42-at 1D $\theta$, `0.034 s` of `0.120 s`, down from `79.4%` with native `PHAGEN`), **`13.3%`** (`MSCD` 26E ARPEFS, `0.079 s` of `0.595 s`), and **`4.2%`** (`EDAC` 50-at 1D $\theta$, `0.040 s` of `0.940 s`).
- **Full 2D `EDAC` Stereograms (`39 × 60` angles, order 4, `-O3 -march=native`):** Single-site `Taris GPU FP32` share is **`1.23%`** (`N = 49`, `0.047 s` of `3.794 s`), **`0.61%`** (`N = 110`, `0.058 s` of `9.563 s`), and **`0.58%`** (`N = 173`, `0.141 s` of `24.175 s`) (`\ETwoEEdacStereoMinPct`–`\ETwoEEdacStereoMaxPct`).
- **Real-Space KKR Full-Multiple-Scattering XANES (`63` sites, `42` energies):** Single-site `Taris OMP` share is **`1.70%`** (`0.161 s` of `9.459 s`, `\ETwoEKkrFmsPct`).

---

## 4. Open-Lattice Empty Spheres (`E_MT` vs BO `loss`) & Out-of-Sample Leakage Audit

### 4.1 True Physical 3D $L^2$ Muffin-Tin Error $E_{\mathrm{MT}}$ (eV) vs Dimensionless BO Objective (`data/v014_empty_spheres_results.json`, `fig6`, `figS6`)
- Separated `interstitial_std_ev` ($E_{\mathrm{MT}}$ in eV) from dimensionless `best_loss` in `numbers.tex` and all figures:
  - **PED / LEED Clusters (`figS6(a)`):**
    - `Si (35 at., +10 ES)`: $E_{\mathrm{MT}} = \mathbf{5.18 \to 3.23\;\mathrm{eV}}$ (`\EsPedSiEmtBase` $\to$ `\EsPedSiEmtOpt`; dimensionless loss `2.36 -> 1.63`, `\EsPedSiLossBase` $\to$ `\EsPedSiLossOpt`).
    - `GaAs (29 at., +10 ES)`: $E_{\mathrm{MT}} = \mathbf{4.41 \to 2.02\;\mathrm{eV}}$ (`\EsPedGaAsEmtBase` $\to$ `\EsPedGaAsEmtOpt`; dimensionless loss `2.14 -> 1.07`).
    - `S/Ni(001) (33 at., +3 ES)`: $E_{\mathrm{MT}} = \mathbf{9.00 \to 4.64\;\mathrm{eV}}$ (`\EsSNiEmtBase` $\to$ `\EsSNiEmtOpt`).
  - **63-Atom Tetrahedral XANES/EELS Clusters (`+16 ES`, `fig6(b)`):**
    - `Diamond C`: $E_{\mathrm{MT}} = 7.26 \to 3.91\;\mathrm{eV}$ (`-46.2%`, void fraction `68.5% -> 39.3%`).
    - `Diamond Si`: $E_{\mathrm{MT}} = 4.91 \to 2.54\;\mathrm{eV}$ (`-48.2%`, void fraction `68.6% -> 38.5%`).
    - `Zincblende GaAs`: $E_{\mathrm{MT}} = 4.62 \to 2.35\;\mathrm{eV}$ (`-49.0%`, void fraction `68.3% -> 37.2%`).
    - `Zincblende ZnS`: $E_{\mathrm{MT}} = 4.37 \to 2.21\;\mathrm{eV}$ (`-49.3%`, void fraction `67.9% -> 37.2%`).
- **Fixed `Cu(111)` ARPEFS & `S/Ni(001)` LEED `MSCD` Callback (`max_empty_spheres=0`):**
  - Eliminated double-applied `v0_shift_ev` and eliminated attributing `0`-empty-sphere $(\alpha_{\mathrm{at}}, \Delta V_0)$ calibration to empty spheres: `Cu(111)` ARPEFS default $R_P = 0.5363 \to 0.4978$ (`\EsArpefsDefRP` $\to$ `\EsArpefsModeBRP`, $r = 0.605 \to 0.695$) is explicitly a 2-parameter $(\alpha_{\mathrm{at}}, \Delta V_0)$ inner-potential/overlap calibration with $N_{\mathrm{ES}} = 0$.

### 4.2 Zero-Empty-Sphere ($N_{\mathrm{ES}}=0$) Nuisance Control & 2-Split Held-Out Generalization (`data/mode_b_leakage_audit.json`, `tab:si_modeb_oos`, `figS6(c)`)
- Scoring strictly on valid un-padded energy overlap (`e_kin_grid >= 0.5 eV`, zero `left=0.0` padding) and freezing $(\Delta E_{\mathrm{edge}}, a)$ on the training half-window before scoring the held-out half-window reveals the exact physical truth:

| System (Edge) | No ES (In-Sample) | **$N_{\mathrm{ES}}=0$ BO Control** (`(\alpha_{at}, \Delta V_0)` only) | **Mode A** (`+16 ES`, parameter-free $E_{\mathrm{MT}}$) | **Mode B** (In-Sample BO) | Split 1 Held-Out $R_P$ (Mode A / Mode B) | Split 2 Held-Out $R_P$ (Mode A / Mode B) |
|---|---|---|---|---|---|---|
| **Diamond C ($K$ EELS)** | `0.2002` | `0.1964` | **`0.1608`** | `0.1456` (`+16 ES`) | `0.2813` / **`0.2352`** | **`0.3833`** / `0.4266` |
| **Diamond Si ($K$ EELS)** | `0.3837` | `0.3887` | `0.4831` | `0.3987` (`+0 ES` selected) | **`0.5573`** / `0.5606` | **`0.6355`** / `0.6974` |
| **GaAs (As $K$ XANES)** | `0.2116` | **`0.0835`** | `0.2668` ($r=0.938$) | `0.0825` (`+0 ES` selected) | **`0.3728`** / `0.3959` | **`0.2752`** / `0.4203` |
| **ZnS (Zn $K$ XANES)** | `0.4252` | **`0.3060`** | `0.4704` | `0.3056` (`+0 ES` selected) | `0.5169` / **`0.3194`** | `0.7583` / **`0.3109`** |

- **Key scientific takeaway for Round-3 prose (`s5.tex` / `s6.tex`):**
  1. Parameter-free Mode A ($E_{\mathrm{MT}}$ minimization) halves the 3D interstitial potential RMS error (`-46%` to `-49%`) across all four tetrahedral semiconductors and improves **Diamond C $K$-edge EELS** from $R_P = 0.2002 \to 0.1608$ without fitting any experimental spectrum (`N_ES = 0` nuisance tuning alone only reaches `0.1964`).
  2. On **Si, GaAs, and ZnS**, the non-self-consistent Mattheiss + Hedin–Lundqvist real-space FMS approximation does **not** automatically yield lower $K$-edge $R_P$ under parameter-free empty spheres (`Mode A` $R_P = 0.267\text{--}0.483$ vs `No ES` $0.212\text{--}0.425$), and almost all of `Mode B`'s in-sample $R_P$ drop on GaAs (`0.2116 -> 0.0825`) and ZnS (`0.4252 -> 0.3056`) comes from the **2 nuisance parameters $(\alpha_{\mathrm{at}}, \Delta V_0)$ + per-candidate edge-shift alignment** ($N_{\mathrm{ES}} = 0$ BO control already achieves `0.0835` on GaAs and `0.3060` on ZnS!). Furthermore, on GaAs and Si, parameter-free Mode A generalizes **better** out-of-sample under frozen alignment (`0.373 / 0.275` vs `0.396 / 0.420` on GaAs) than in-sample Mode B calibration. Both `fig6(c)` and `tab:si_modeb_oos` present this transparently.

---

## 5. Complete List of Regenerated Artifacts Ready for Round-3 Prose Integration

1. **`paper/pub1_cpc/numbers.tex` (`469` macros, 100% script-generated by `scripts/make_pub1_artifacts.py`):**
   - Retains **100% backward macro-name compatibility** with existing `paper/pub1_cpc/*.tex` and `@style-writer` / `@theory-auditor` guides, plus adds clean new macros:
     - Fair comparators: `\WarmPhagenOneCall` (`1.224`), `\WarmPhagenOneCallOTwo` (`1.317`), `\WarmPhagenFourteenP` (`0.343`), `\WarmFeffSixPotph` (`0.038`), `\WarmFeffSixFull` (`0.053`), `\WarmFeffTenSeqGen` (`0.567`), `\WarmFeffTenMpiEightGen` (`2.406`), `\WarmFeffTenScfSeqGen` (`17.943`), `\WarmFeffTenScfMpiEightGen` (`16.575`).
     - Steady-state uncached warm scaling: `\Ws*` (`\WsCuOmpMs`, `\WsNFiveHFpThreeTwoMs`, `\WsNThouTwentyEFpThreeTwoMs`, `\WsNThouTwentyEFpThreeTwoSpOneT`, `\WsNThouTwentyEFpThreeTwoSpOmp`, `\CudaInitMinMs`, `\CudaInitMaxMs`, etc.).
     - End-to-end MS share: `\ETwoEEdacStereoMinPct` (`0.58`), `\ETwoEEdacStereoMaxPct` (`1.23`), `\ETwoEKkrFmsPct` (`1.7`).
     - Separated $E_{\mathrm{MT}}$ (eV) vs BO loss: `\EsPedSiEmtBase`/`Opt` (`5.18`/`3.23`), `\EsPedGaAsEmtBase`/`Opt` (`4.41`/`2.02`), `\EsSNiEmtBase`/`Opt` (`9.00`/`4.64`), plus `\EsPedSiLossBase`/`Opt` (`2.36`/`1.63`).
     - Out-of-sample & $N_{\mathrm{ES}}=0$ ablation: `\LeakZeroEs{C,Si,GaAs,ZnS}RP`, `\LeakOos{One,Two}Mode{A,B}{C,Si,GaAs,ZnS}RP`.
2. **Generated `.tex` Tables in `paper/pub1_cpc/data/` (`0` `[!htbp]`, `0` `\resizebox`):**
   - `main_perf_table.tex` (`\label{tab:perf}`)
   - `main_crosscode_speed_table.tex` (`\label{tab:crosscode_speed}`)
   - `si_warm_perf_table.tex` (`\label{tab:si_warm_perf}`, `\label{tab:si_cuda_init}`)
   - `si_pure_upstream_table.tex` (`\label{tab:si_pure_upstream}`, `\label{tab:si_e2e_scf}` / `\label{tab:si_scf}`, `\label{tab:si_pure_acc}`, `\label{tab:si_modeb_oos}`)
   - `si_crosscode_table.tex` (`\label{tab:si_cross}`)
   - `si_perf_table.tex` (`\label{tab:si_perf}`)
   - `si_tier0_table.tex` (`\label{tab:si_tier0}`)
3. **Generated Main & SI Figures (`paper/pub1_cpc/figures/`, `.pdf` + `.png` + `.csv` sidecars, all visually verified):**
   - Main: `fig0_architecture`, `fig1_tier0_analytical`, `fig2_stereograms_2d`, `fig3_1d_and_arpefs`, `fig4_relativistic_and_optical`, `fig5_gpu_precision_and_scaling`, `fig6_v014_empty_spheres`, `fig8_cross_code_speed`.
   - SI: `figS1_analytical_oracles`, `figS2_periodic_table_z103`, `figS3_leed_and_cdad`, `figS4_arpefs_imfp_v013`, `figS5_memory_and_promotion`, `figS6_empty_spheres_bo`, `figS7_msspec_edac_es_scans`, `figS8_diamond_zincblende_xanes_eels`, `figS9_cluster_gallery_raytraced` (3-fold chemisorbed fcc-hollow O verified with `assert n_bonds_o == 3`), `figS10_viz_and_diagnostics`, `figS11_tui_workbench`.
4. **End-to-End Driver:** `paper/pub1_cpc/REPRODUCE_ALL.sh` (`--from-archived` or `--full`, `--no-pdf`, portable relative paths, auto-detects `build/libtaris.so` or `build_repro/libtaris.so`).
