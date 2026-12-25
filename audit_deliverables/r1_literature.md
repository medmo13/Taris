# Round 1 Independent Literature, Provenance & Novelty Audit — Taris v0.1.7 (CPC CPiP)

- **Auditor:** `lit-auditor` (Round 1, independent read-only audit)
- **Target Manuscript:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/paper/pub1_cpc/` (`main.tex`, `abstract.tex`, `s1_intro.tex`–`s6_concl.tex`, `supp.tex`, `refs.bib`, `cover_letter.txt`, `highlights.txt`)
- **Primary Reference Grounding:**
  1. Local PDF: D. Sébilleau, K. Hatada, and H. Ebert (Eds.), *Multiple Scattering Theory for Spectroscopies*, Springer Proc. Phys. **204** (2018) (`/home/mohammed/Desktop/REAL-WORK/Didier Sebilleau Multiple Scattering Theory for Spectroscopies 2018.pdf`)
  2. Local PDF: F. J. García de Abajo, M. A. Van Hove, and C. S. Fadley, *Phys. Rev. B* **63** (2001) 075404 (`garciadeabajo2001.pdf`)
  3. Local Canon: `/home/mohammed/Desktop/REAL-WORK/00000000000MST/MST_UNIFIED_CANON.md`
  4. Local Experimental Data Headers & Benchmark Scripts: `benchmarks/expdata_open/*`, `review/work/thirdparty/mscd/expdata/{excupk01.txt,exsnisk1.txt}`, `python/taris/imfp.py`, `benchmarks/run_v011_bulletproof_suite.py`, `benchmarks/run_v014_empty_spheres_study.py`, `benchmarks/run_v014_diamond_zincblende_xanes_eels.py`
  5. Live DOI & Bibliographic Registry Verification (`search_web` against APS, Elsevier/CPC, IOP, ACS, Springer, IUCr, Wiley, ACM, IEEE, JOSS, EELSDB, XASLIB)

---

## 1. Executive Summary & Issue Counts

- **Total Issues Identified:** **18** (**7 CRITICAL**, **6 MAJOR**, **5 MINOR**)
- **Entries in `refs.bib` Audited:** **26 / 26** (100% metadata + sentence-level claim verification)
- **Literature Claim Ledger Rows:** **50** (`L-001` to `L-050`)

### Top Findings Requiring Mandatory Correction Before CPC Submission

1. **`CRITICAL-1` — Fabricated/Corrupted Entry `Sebilleau2006` (`refs.bib:4-12`, `main.bbl:23-27`):** Both the title (*"Theory of electron spectroscopies in solids"*) and the 6-author list (copied verbatim from `Sebilleau2011`) are **false** for `doi:10.1088/0953-8984/18/9/R01` (*J. Phys.: Condens. Matter* **18**, R175–R230, 2006). The actual paper is **D. Sébilleau, R. Gunnella, Z.-Y. Wu, S. Di Matteo, and C. R. Natoli**, *"Multiple-scattering approach with complex potential in the interpretation of electron and photon spectroscopies"*. Because D. Sébilleau is at the author's own institute (`IPR, Univ Rennes, UMR 6251`), this LLM-style citation corruption would be an immediate editorial/referee red flag.
2. **`CRITICAL-2` — Wrong Experimental Source `Despont2006` Cited for $\mathrm{Cu}(111)\;3p$ ARPEFS (`s4_validation.tex:31,36`, `refs.bib:84-92`):** The experimental $\mathrm{Cu}(111)\;3p$ ARPEFS $\chi(k)$ curve ($k = 5.3\text{--}11.9\;\text{\AA}^{-1}$, $T = 80\;\mathrm{K}$) comes directly from `MSCD v1.00`'s `expdata/excupk01.txt` (*"provided by Tony Huff (LBL) on March 10, 1995"*), published in **W. R. A. Huff, Y. Chen, S. A. Kellar, E. J. Moler, Z. Hussain, D. A. Shirley, and C. S. Fadley**, *Phys. Rev. B* **56** (1997) 1540–1550 (`doi:10.1103/PhysRevB.56.1540`). `Despont2006` (*Surf. Sci.* **600**, 380–385, 2006) is a fixed-energy $\mathrm{Mg}\;K\alpha$ angular XPD study published 11 years after the data file and contains **zero** energy-scanned ARPEFS data.
3. **`CRITICAL-3` — Five Experimental Reference Datasets Plotted/Scored With Zero Citations (`s4_validation.tex:80-84`, `supp.tex:355-395`):** Zincblende GaAs As $K$-edge (`XASLIB #32`, SSRL 4-1), ZnS sphalerite Zn $K$-edge (`XASLIB #265`, APS 13-BM-D), diamond C $K$-edge EELS (`EELSDB #21541`, V. Serin), diamond Si $K$-edge EELS (`EELSDB #22050`), and $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)\;1s$ ARPEFS (`exsnisk1.txt`, `Barton1986` / `Huff1994`) are quantitatively scored for $R_P$ without a single bibliographic citation to `EELSDB` (`Ewels2016`), `XASLIB`, `Barton1986`, or `Huff1994`.
4. **`CRITICAL-4` & `CRITICAL-5` — Uncited Primary Peer Code `FEFF10` and Platform `NOMAD`:** `FEFF10` is benchmarked directly in Main Sec. 5, Main Table 3, Main Fig. 7, and SI Table S7 with zero citation to **Kas et al. (2021)** (*J. Synchrotron Radiat.* **28**, 1801–1810), while `NOMAD` (`taris.io.nomad`, Metainfo schema, parser, showcase bundle, REST API v1) is featured across Abstract, Program Summary, Intro, Sec. 3.4, Table 1, Highlights, and SI Table S5 with zero citation to **Draxl & Scheffler (2019)** or **Scheidgen et al. (2023)**.
5. **`CRITICAL-6` — Backwards Attribution of `Koelling1977` vs `Wood1978` (`s1_intro.tex:5`, `s2_theory.tex:67`):** `s2_theory.tex:67` cites `\cite{Koelling1977}` as an example of *"eliminating the small Dirac component to form a second-order Schrödinger-like equation requiring numerical first and second radial derivatives of $V_{\mathrm{eff}}(r;E)$"*. In fact, **Koelling & Harmon (1977)** introduced a *first-order* coupled $2\times 2$ system $(P, \phi)$ specifically to **avoid** $\mathrm{d}V/\mathrm{d}r$ Darwin derivative singularities; it is **Wood & Boring (1978)** (*Phys. Rev. B* **18**, 2701–2711, used in `PHAGEN` — uncited!) that forms the second-order Numerov equation containing $\mathrm{d}V/\mathrm{d}r$ and $\mathrm{d}^2(rV)/\mathrm{d}r^2$.
6. **`CRITICAL-7` — Unqualified Novelty Claims Omit Direct CPC/MST Prior Art (`ES2MS`, `PMSCO`, `AiiDA-KKR`, `Salvat1995`, `Ankudinov1996`, `LSMS-3`):** Claims that existing single-site generators remain trapped inside monolithic disk-based codes or linear/Herman–Skillman second-order integrators overlook `ES2MS` (`Xu et al., CPC 203, 331, 2016`), `PMSCO` (`Muntwiler et al., 2017`), `AiiDA-KKR` (`Rüßmann et al., 2021`), `Ankudinov et al. (CPC 98, 359, 1996)` logarithmic-grid DFS, `Salvat et al. (CPC 90, 151, 1995)` coupled Dirac `RADIAL` (embedded in `EDAC` 2001), and `LSMS-3` GPU KKR (`Eisenbach et al., CPC 211, 2, 2017`).

---

## 2. Detailed Issue Catalog (`CRITICAL` / `MAJOR` / `MINOR`)

### 2.1 CRITICAL Issues

- **`CRITICAL-1` — Corrupted/Hallucinated `Sebilleau2006` Metadata (`refs.bib:4-12`, `s1_intro.tex:3`, `main.bbl:23-27`)**
  - *Current entry:* Lists authors `{Sébilleau, Didier and Natoli, Calogero and Gavaza, George M. and Zhao, Haifeng and Da Pieve, Fabiana and Hatada, Keisuke}` and title `{{Theory of electron spectroscopies in solids}}` for `J. Phys.: Condens. Matter 18 (2006) R175--R230`, `doi:10.1088/0953-8984/18/9/R01`.
  - *Evidence:* Verified against IOP DOI `10.1088/0953-8984/18/9/R01` and `Sebilleau 2018.pdf` Ch. 1 Ref. [17] (p. 33) and Ch. 2 Ref. [2] (p. 64). The real authors are **D. Sébilleau, R. Gunnella, Z.-Y. Wu, S. Di Matteo, and C. R. Natoli**, and the real title is **"Multiple-scattering approach with complex potential in the interpretation of electron and photon spectroscopies"**. Once corrected, the review does support `s1_intro.tex:3` (separation of $\mathbf{G}_0$ and single-site $\mathbf{T}$/radial amplitudes in MST spectroscopies).

- **`CRITICAL-2` — False Experimental Citation `Despont2006` for $\mathrm{Cu}(111)\;3p$ ARPEFS (`s4_validation.tex:31`, `s4_validation.tex:36`, `refs.bib:84-92`)**
  - *Current claim:* *"reproduces experimental path-length oscillations~\cite{Despont2006,Chen1998} across $k = 5.3\text{--}11.9\;\text{\AA}^{-1}$"* (and Fig. 3c caption: *"$\mathrm{Cu}(111)\;3p$ ARPEFS $\chi(k)$ comparing experiment~\cite{Despont2006,Chen1998}..."*).
  - *Evidence:* `benchmarks/run_v011_bulletproof_suite.py:480` loads `review/work/thirdparty/mscd/expdata/excupk01.txt`, whose header reads: `"angle-resolved photoemission extended fine structure (ARPEFS) experimental data of Cu(111)-3p provided by Tony Huff (LBL) on March 10, 1995 ... photon polarization angle (polar,azimuth) = (10.0, 0.0) (deg), sample temperature = 80 K"`. `Despont2006` (*Surf. Sci.* **600**, 380–385, 2006, `doi:10.1016/j.susc.2005.10.038`) is a 2006 laboratory $\mathrm{Mg}\;K\alpha$ XPD angular-map study of $\mathrm{Cu}(111)$ from Fribourg (P. Aebi's group) and contains no synchrotron $k$-scanned ARPEFS data. The actual experimental paper for `excupk01.txt` is **W. R. A. Huff, Y. Chen, S. A. Kellar, E. J. Moler, Z. Hussain, D. A. Shirley, and C. S. Fadley**, *Phys. Rev. B* **56** (1997) 1540–1550 (`doi:10.1103/PhysRevB.56.1540`). Replace `\cite{Despont2006,Chen1998}` with `\cite{Huff1997,Chen1998}` and delete `Despont2006` unless angular $\mathrm{Cu}(111)$ XPD is actually discussed.

- **`CRITICAL-3` — Five Experimental Validation Spectra Used Without Citations (`s4_validation.tex:80-84`, `supp.tex:355-395`)**
  - *Locations:* Main Fig. 5c & `s4_validation.tex:80-84`; SI Table S4 (`supp.tex:360-370`), SI Fig. S6c (`supp.tex:378`), SI Fig. S8 (`supp.tex:393`).
  - *Evidence from local data files (`benchmarks/expdata_open/*` & `mscd/expdata/exsnisk1.txt`):*
    1. `gaas_As_K_xaslib32.xdi` (`XASLIB #32`): GaAs powder As $K$-edge transmission XAS measured at `SSRL 4-1` (`Si(111)` mono, `1997-01-19`), distributed by the International X-ray Absorption Society **XAS Data Library (`XASLIB`)** (`https://xaslib.xrayabsorption.org`, curated by M. Newville).
    2. `zns_Zn_K_xaslib265.xdi` (`XASLIB #265`): Sphalerite $\mathrm{ZnS}$ powder Zn $K$-edge transmission XAS measured at `APS 13-BM-D` (`Si(111)` mono, `2006-12-17`), distributed via `XASLIB` (`https://xaslib.xrayabsorption.org`).
    3. `diamond_C_K_eelsdb21541.msa` (`EELSDB #21541`, `#TITLE: C_C_K_V_Serin_17`) and `si_Si_K_eelsdb22050.msa` (`EELSDB #22050`, `#TITLE: HL_ Si`, `200 kV`): Distributed by **The Electron Energy Loss Spectroscopy Database (`eelsdb.eu`)**, which explicitly requests citing **P. Ewels, T. Sikora, V. Serin, C. P. Ewels, and L. Lajaunie**, *Microsc. Microanal.* **22** (2016) 717–724 (`doi:10.1017/S1431927616000179`), plus dataset IDs and contributors. (Note: Main Sec. 4.4 line 84 mentions *"$\mathrm{Si}\;K$-edge EELS"* and *"diamond~C"* without even naming `EELSDB` in the main text!)
    4. `exsnisk1.txt` (`supp.tex:369,378`, $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)\;1s$ ARPEFS at $T = 300\;\mathrm{K}$): Bundled with `MSCD v1.00` (`Chen1998`) from LBL (`"provided by Tony Huff (LBL) on March 10, 1995"`), corresponding to **J. J. Barton, C. C. Bahr, S. W. Robey, Z. Hussain, E. Umbach, and D. A. Shirley**, *Phys. Rev. B* **34** (1986) 3807–3819 (`doi:10.1103/PhysRevB.34.3807`) and **W. R. A. Huff, Y. Zheng, Z. Hussain, and D. A. Shirley**, *J. Phys. Chem.* **98** (1994) 9182–9186 (`doi:10.1021/j100088a016`).

- **`CRITICAL-4` — Uncited Primary Peer Comparator `FEFF10` (`s5_perf.tex:20,25`, `data/main_crosscode_speed_table.tex`, `supp.tex:486,491`, `cover_letter.txt:15`)**
  - *Evidence:* `s5_perf.tex:20`, Main Table 3, Main Fig. 7a, and SI Table S7 benchmark unmodified `FEFF10` (`Seq`, `MPI-4`, `MPI-8`) directly against `Taris`, but `refs.bib` cites only `FEFF6` (`Zabinsky1995`) and `FEFF9` (`Rehr2010`). Must cite **J. J. Kas, F. D. Vila, C. D. Pemmaraju, T. S. Tan, and J. J. Rehr**, *"Advanced calculations of X-ray spectroscopies with FEFF10 and Corvus"*, *J. Synchrotron Radiat.* **28** (2021) 1801–1810 (`doi:10.1107/S1600577521008614`).

- **`CRITICAL-5` — Uncited `NOMAD` Repository, Metainfo & Oasis Architecture (`abstract.tex:1`, `main.tex:73`, `s1_intro.tex:7`, `s3_architecture.tex:49,59`, `supp.tex:403,414`, `highlights.txt:5`, `cover_letter.txt:16`)**
  - *Evidence:* `taris.io.nomad` implements a `NOMAD` Metainfo YAML schema (`EntryData`, `PlotSection`), `MatchingParser`, bundle packager, and REST API v1 uploader, yet neither foundational `NOMAD` paper is cited. Must cite **C. Draxl and M. Scheffler**, *J. Phys. Mater.* **2** (2019) 036001 (`doi:10.1088/2515-7639/ab13bb`) and **M. Scheidgen et al.**, *J. Open Source Softw.* **8**(90) (2023) 5388 (`doi:10.21105/joss.05388`).

- **`CRITICAL-6` — Backwards Citation of `Koelling1977` Instead of `Wood1978` for Second-Order Potential-Derivative Radial Equations (`s1_intro.tex:5`, `s2_theory.tex:67`)**
  - *Current text (`s2_theory.tex:67`):* *"Rather than eliminating the small Dirac component to form a second-order Schr\"odinger-like equation requiring numerical first and second radial derivatives of $V_{\mathrm{eff}}(r;E)$~\cite{Koelling1977}, we integrate the exact first-order coupled radial matrix system directly~\cite{Salvat2019}."* (And `s1_intro.tex:5`: *"second-order Numerov or Wood--Boring equations, where numerical radial derivatives of the muffin-tin potential near the nuclear cusp can introduce discretization sensitivity~\cite{Koelling1977,Salvat2019}"*.)
  - *Evidence:* **D. D. Koelling and B. N. Harmon** (*J. Phys. C* **10**, 3107–3114, 1977, `doi:10.1088/0022-3719/10/16/019`) famously retained a **first-order coupled $2\times 2$ radial ODE** in $(P, \phi)$ specifically to **avoid** $\mathrm{d}V/\mathrm{d}r$ Darwin derivative terms! The second-order pseudo-Schrödinger Numerov equation requiring $\mathrm{d}V/\mathrm{d}r$ and $\mathrm{d}^2(rV)/\mathrm{d}r^2$ (used in `MsSpec`/`PHAGEN`, see `Natoli & Sébilleau 2018`, Ch. 2, Eqs. 2.92–2.93 & Ref. [20], pp. 58–59, 65) is **J. H. Wood and A. M. Boring**, *"Improved Pauli Hamiltonian for local-potential problems"*, *Phys. Rev. B* **18** (1978) 2701–2711 (`doi:10.1103/PhysRevB.18.2701`). Citing `Koelling1977` for the second-order derivative-laden Wood–Boring equation is factually inverted; cite `Wood1978` at `s1_intro.tex:5` and `s2_theory.tex:67`, and reserve `Koelling1977` strictly for the scalar-relativistic limit at `s2_theory.tex:76`.

- **`CRITICAL-7` — Overstated Novelty Claims Against Published CPC / MST / GPU Prior Art (`abstract.tex:1`, `main.tex:71`, `s1_intro.tex:5-7`, `s3_architecture.tex:3-35`, `s6_concl.tex:3`)**
  - *Evidence:* See Section 4 below for full claim-by-claim deconstruction. In brief, the manuscript must cite and position itself honestly relative to:
    1. **`ES2MS`** (**J. Xu, C. R. Natoli, P. Krüger, K. Hayakawa, D. Sébilleau, L. Song, and K. Hatada**, *Comput. Phys. Commun.* **203**, 331–338, 2016, `doi:10.1016/j.cpc.2016.02.031`), which already decoupled electronic-structure potentials/densities and radial-grid conversions (`Table 11.1` of `Sebilleau 2018`, showing logarithmic meshes in `SPR-KKR` and `WIEN2k`) for multiple-scattering spectroscopy codes (`MsSpec`, `FPMS`, `CONTINUUM`);
    2. **`PMSCO`** (**M. Muntwiler et al.**, *J. Synchrotron Radiat.* **24**, 354–366, 2017, `doi:10.1107/S1600577516018646`), which already couples standalone `PHAGEN` phase shifts to `EDAC` in a Python optimization framework;
    3. **`AiiDA-KKR` / `JuKKR`** (**P. Rüßmann, F. Bertoldo, and S. Blügel**, *npj Comput. Mater.* **7**, 13, 2021, `doi:10.1038/s41524-020-00482-5`), which already provides Python-automated FAIR/provenance-tracked KKR workflows (`Voronoi` starting potentials $\to$ KKR scattering/spectroscopy) for ML databases;
    4. **`Ankudinov, Zabinsky, and Rehr (1996)`** (*Comput. Phys. Commun.* **98**, 359–364, `doi:10.1016/0010-4655(96)00097-5`) and **`Desclaux (1975)`** (*Comput. Phys. Commun.* **9**, 31–45, `doi:10.1016/0010-4655(75)90054-5`), which already solve relativistic Dirac–Fock(–Slater) atoms on a single logarithmic radial grid across the periodic table inside `FEFF` and `phagen_scf.f`;
    5. **`Salvat, Fernández-Varea, and Williamson (1995)`** (`RADIAL`, *Comput. Phys. Commun.* **90**, 151–168, `doi:10.1016/0010-4655(95)00039-I`), already embedded inside `EDAC` (2001) to solve the first-order $2\times 2$ coupled Dirac equations without potential-derivative discretization sensitivity;
    6. **`LSMS-3`** (**M. Eisenbach, J. Larkin, J. Lutjens, S. Rennich, and J. H. Rogers**, *Comput. Phys. Commun.* **211**, 2–7, 2017, `doi:10.1016/j.cpc.2016.07.013`), which already demonstrated GPU-accelerated real-space multiple-scattering KKR calculations across thousands of inequivalent sites in CPC.

---

### 2.2 MAJOR Issues

- **`MAJOR-1` — `Tanuma1994` (14 Organic Compounds, Paper V) Alone Does Not Support Elemental Copper $N_v = 11, E_p = 35.9\;\mathrm{eV}$ or Inorganic Oxides (`s1_intro.tex:7`, `s2_theory.tex:63`, `s4_validation.tex:67,71`, `python/taris/imfp.py:11-30`)**
  - *Verification:* `Tanuma1994` (*Surf. Interface Anal.* **21**, 165–176, 1994, `doi:10.1002/sia.740210302`) is **Paper V** (*"Data for 14 organic compounds over the 50–2000 eV range"*). It is the correct primary reference for the **TPP-2M algebraic formula itself** (`python/taris/imfp.py:48-55` matches Paper V's TPP-2M coefficients $\beta, \gamma, U, C, D$ verbatim). **However**, Paper V only tabulates 14 organic compounds; it does **not** tabulate elemental Cu ($\rho = 8.96\;\mathrm{g\,cm^{-3}}$, $N_v = 11$, $M = 63.546\;\mathrm{g\,mol^{-1}} \implies E_p = 35.92\;\mathrm{eV}$) or the other 12 elements and 3 oxides (`MgO`, `TiO2`, `SiO2`) hardcoded in `TPP2M_MATERIALS` (`python/taris/imfp.py:13-30`)! Elemental Cu IMFPs and $N_v = 11$ come from **Paper II (`Tanuma1991a`, *Surf. Interface Anal.* 17, 911–926, 1991, `doi:10.1002/sia.740171304`)** and **Paper IX (`Tanuma2011`, *Surf. Interface Anal.* 43, 689–713, 2011, `doi:10.1002/sia.3522`)**, while inorganic oxides come from **Paper III (`Tanuma1991b`, *Surf. Interface Anal.* 17, 927–939, 1991, `doi:10.1002/sia.740171305`)**. Cite `\cite{Tanuma1991a,Tanuma1994,Tanuma2011}` for Cu TPP-2M (and `Tanuma1991b` when referencing oxides).

- **`MAJOR-2` — `Andersen1975` Mis-Attributed for Open-Lattice $Z=0$ Empty Spheres & Automated Voronoi Placement (`s1_intro.tex:7`, `s2_theory.tex:54`, `s3_architecture.tex:55`, `supp.tex:237`)**
  - *Verification:* O. K. Andersen (*Phys. Rev. B* **12**, 3060–3083, 1975) introduced the linear LAPW and LMTO-ASA methods on close-packed spheres; interstitial/modified muffin-tin spheres for open tetrahedral semiconductors were pioneered by **J. Keller** (*J. Phys. C* **4**, L85–L87, 1971, `doi:10.1088/0022-3719/4/5/003`), applied to zincblende $\mathrm{GaAs}$ by **T. Jarlborg and A. J. Freeman** (*Phys. Lett. A* **74**, 349–351, 1979, `doi:10.1016/0375-9601(79)90161-5`), and established for diamond, Si, and Ge in LMTO-ASA by **D. Glötzel, B. Segall, and O. K. Andersen** (*Solid State Commun.* **36**, 403–406, 1980, `doi:10.1016/0038-1098(80)90920-5`). Moreover, automated geometric/Voronoi interstitial empty-sphere finding (`findes`/`lmhart`) has long been standard in Stuttgart `TB-LMTO-ASA` (Jepsen & Andersen), while `Natoli & Sébilleau (2018)` Ch. 2 p. 53 also notes empty spheres in spectroscopy MT construction. Cite `Keller1971,Jarlborg1979,Glotzel1980` alongside `Andersen1975` and distinguish classical geometric/Voronoi void filling from Taris's Bayesian GP-EI optimization of $(r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}}, \Delta V_0)$ on 3D Mattheiss $E_{\mathrm{MT}}$ or experimental $R_P$.

- **`MAJOR-3` — `Sebilleau2018` Cites Only Chapter 1 (Hermitian Potentials) Where Chapter 2 (`NatoliSebilleau2018`) or Chapter 21 Is Required (`refs.bib:68-82`, `s1_intro.tex:5`, `s2_theory.tex:5,40,45,65`)**
  - *Verification in local PDF (`Sebilleau 2018.pdf`):*
    - Chapter 1 (D. Sébilleau, pp. 3–34, `doi:10.1007/978-3-319-73811-6_1`) explicitly assumes **real Hermitian potentials** (§1.1, p. 3). It contains **no** complex optical potential $V_0(E)$, **no** Mattheiss/Löwdin potential superposition, **no** Norman radii or interstitial volume averaging, and **no** $\lambda(E)$ (XAS) vs $2\lambda(E)$ (PED) probing-horizon derivation.
    - All of those derivations live in **Chapter 2: C. R. Natoli and D. Sébilleau**, *"Generating Phase-Shifts and Radial Integrals for Multiple Scattering Codes"*, pp. 35–65 (`doi:10.1007/978-3-319-73811-6_2`, specifically §2.3.3.1 p. 52 for $\lambda$ vs $2\lambda$, and §2.4.1 pp. 53–55 for Mattheiss/Löwdin Eqs. 2.72–2.77 and Norman radii Eqs. 2.78–2.79).
    - Similarly, `s1_intro.tex:5` cites `Sebilleau2018` (Ch. 1) for *"thermally disordered ensembles, amorphous interfaces, and dilute defect structures abandon crystalline point-group symmetry"*, which is not in Ch. 1 (thermal displacements/alloy analogy are in **Ch. 21, H. Ebert et al., pp. 339–344**, `doi:10.1007/978-3-319-73811-6_21`, or **Ch. 7, M. Benfatto et al., MXAN + MD, pp. 197–220**).
    - Add `NatoliSebilleau2018` (Ch. 2) — which is literally the closest book chapter in the entire literature to Taris's exact problem domain!

- **`MAJOR-4` — Wrong Page Range on `Stobbe1930` (`661--691` Instead of `661--715`) in Both `refs.bib` and `supp.tex` (`refs.bib:233`, `main.bbl:165`, `supp.tex:531`)**
  - *Verification:* M. Stobbe, *"Zur Quantenmechanik photoelektrischer Prozesse"*, *Annalen der Physik* **399** (5. Folge, Band 7, Issue 6), **661–715** (1930), `doi:10.1002/andp.19303990604`. Change `661--691` to `661--715` in both `refs.bib` and `supp.tex` (or switch `supp.tex` to BibTeX).

- **`MAJOR-5` — Eight Named Physical & Numerical Methods Invoked by Proper Name Without Primary Citations**
  1. **Norman electron-neutrality / overlapping-sphere radii** (`s2_theory.tex:45,54`, `s3_architecture.tex:43`, `s4_validation.tex:75`, `supp.tex:93,183`) $\to$ **J. G. Norman, Jr.**, *Mol. Phys.* **31** (1976) 1191–1198 (`doi:10.1080/00268977600100921`). *(Note: `Natoli & Sébilleau 2018` p. 65 Ref. 14 contains a print typo `Mol. Phys. 81, 1191 (1974)`; verified Taylor & Francis metadata is Vol. **31**, Issue 4, pp. 1191–1198, **1976**.)*
  2. **Anderson mixing** (`abstract.tex:1`, `s3_architecture.tex:31`, `supp.tex:170`) $\to$ **D. G. Anderson**, *J. ACM* **12** (1965) 547–560 (`doi:10.1145/321296.321305`).
  3. **Pulay DIIS** (`abstract.tex:1`, `s3_architecture.tex:31`, `cover_letter.txt:11`, `supp.tex:170`) $\to$ **P. Pulay**, *Chem. Phys. Lett.* **73** (1980) 393–398 (`doi:10.1016/0009-2614(80)80396-4`).
  4. **Wood–Boring relativistic equation** (`s1_intro.tex:5`) $\to$ **J. H. Wood and A. M. Boring**, *Phys. Rev. B* **18** (1978) 2701–2711 (`doi:10.1103/PhysRevB.18.2701`).
  5. **Herman–Skillman 441-point atomic mesh / DFS code** (`s3_architecture.tex:5`, `s4_validation.tex:27`, `supp.tex:73`) $\to$ **F. Herman and S. Skillman**, *Atomic Structure Calculations* (Prentice-Hall, Englewood Cliffs, NJ, 1963).
  6. **Slater $X\alpha$ exchange & half-ionized Slater transition-state core hole** (`s2_theory.tex:40,56,60`, `s4_validation.tex:67,71`) $\to$ **J. C. Slater**, *Adv. Quantum Chem.* **6** (1972) 1–92 (`doi:10.1016/S0065-3276(08)60541-9`).
  7. **Latter–Thomas–Fermi trial potential & Latter $-2(q+1)/r$ tail clamp** (`supp.tex:163,169`) $\to$ **R. Latter**, *Phys. Rev.* **99** (1955) 510–515 (`doi:10.1103/PhysRev.99.510`).
  8. **Steinhardt $q_4, q_6$ bond-orientational order descriptors** (`supp.tex:404,425`) $\to$ **P. J. Steinhardt, D. R. Nelson, and M. Ronchetti**, *Phys. Rev. B* **28** (1983) 784–805 (`doi:10.1103/PhysRevB.28.784`).

- **`MAJOR-6` — Omission of Major Contemporary MST/XANES Peer Packages (`FDMNES`, `FPMS`, `SPR-KKR`, `CONTINUUM`) and Named Core Software Libraries (`OpenBLAS`, `HDF5`, `NeXus`, `CUDA`, `Textual`)**
  - *Peer spectroscopy codes missing from Intro / Sec. 4.4 / Sec. 6:*
    - **`FDMNES`**: **Y. Joly**, *Phys. Rev. B* **63** (2001) 125120 (`doi:10.1103/PhysRevB.63.125120`) and **O. Bunău and Y. Joly**, *J. Phys.: Condens. Matter* **21** (2009) 345501 (`doi:10.1088/0953-8984/21/34/345501`) — essential context when discussing open-lattice XANES muffin-tin errors (Sec. 4.4) and non-self-consistent vs SCF potentials (Sec. 6).
    - **`FPMS`**: **K. Hatada, K. Hayakawa, M. Benfatto, and C. R. Natoli**, *J. Phys.: Condens. Matter* **22** (2010) 185501 (`doi:10.1088/0953-8984/22/18/185501`) — essential context for space-filling full-potential $T_{LL'}$ scattering on open diamond/semiconductor lattices (Sec. 4.4 & Sec. 6).
    - **`SPR-KKR`**: **H. Ebert, D. Ködderitzsch, and J. Minár**, *Rep. Prog. Phys.* **74** (2011) 096501 (`doi:10.1088/0034-4885/74/9/096501`) — standard fully relativistic $4\times 4$ Dirac KKR spectroscopy code.
    - **`CONTINUUM`**: **C. R. Natoli, D. K. Misemer, S. Doniach, and F. W. Kutzler**, *Phys. Rev. A* **22** (1980) 1104–1108 (`doi:10.1103/PhysRevA.22.1104`).
  - *Core software/format dependencies named in prose/tables without citations:*
    - **`OpenBLAS`** (`abstract.tex:1`, `s3_architecture.tex:31`, `s5_perf.tex:5`, `s6_concl.tex:5`, `supp.tex:181,462`): **X. Zhang, Q. Wang, and Y. Zhang**, *IEEE ICPADS 2012*, pp. 684–691 (`doi:10.1109/ICPADS.2012.97`).
    - **`HDF5`** (`abstract.tex:1`, `main.tex:73`, `s1_intro.tex:7`, `s3_architecture.tex:49,59`, `supp.tex:403`): **M. Folk, G. Heber, Q. Koziol, E. Pourmal, and D. Robinson**, *Proc. EDBT/ICDT 2011 Workshop on Array Databases*, pp. 36–47 (`doi:10.1145/1966895.1966900`).
    - **`NeXus` (`NXroot`/`NXentry` claimed in `s3_architecture.tex:59` & `supp.tex:403`)**: **M. Könnecke et al.**, *J. Appl. Crystallogr.* **48** (2015) 301–305 (`doi:10.1107/S1600576714027575`).
    - **`CUDA`** (`abstract.tex:1`, `main.tex:69`, `s3_architecture.tex:25`, `s5_perf.tex:5`): **J. Nickolls, I. Buck, M. Garland, and K. Skadron**, *ACM Queue* **6**(2) (2008) 40–53 (`doi:10.1145/1365490.1365500`).
    - **`Textual`** (`s3_architecture.tex:61`, `supp.tex:406`, `highlights.txt:5`, `cover_letter.txt:16`): Software URL citation (`https://github.com/Textualize/textual`, W. McGugan / Textualize; no journal DOI exists).

---

### 2.3 MINOR Issues

- **`MINOR-1` — `Larsen2017` Misplaces Nordic Given Middle Names Before the Surname Comma (`refs.bib:246`, `main.bbl:140-145`, `supp.tex:537`)**
  - *Details:* `Hjorth Larsen, Ask`, `J{\o}rgen Mortensen, Jens`, `Bjerre Jensen, Peter`, `Leonhard Kolsbjerg, Esben`, and `Bergmann Maronsson, J{\'o}n` place middle names (`Hjorth`, `Jørgen`, `Bjerre`, `Leonhard`, `Bergmann`) into the BibTeX surname token, rendering `A. Hjorth Larsen, J. Jørgen Mortensen, ...` instead of `A. H. Larsen, J. J. Mortensen, P. B. Jensen, E. L. Kolsbjerg, J. B. Maronsson` (`Larsen, Ask Hjorth and Mortensen, Jens J{\o}rgen ...`).
- **`MINOR-2` — `supp.tex` Hardcodes a 4-Item `\begin{thebibliography}{4}` Causing `bibtex supp` Build Errors and Duplicating the `Stobbe1930` Page Bug (`supp.tex:530-539`, `supp.blg:4-5`)**
  - *Details:* `build.sh` runs `bibtex supp`, which errors out (`I found no \bibdata command`, `I found no \bibstyle command`) because `supp.tex` hardcodes 4 manual `\bibitem` entries. Switching `supp.tex` to `\bibliographystyle{elsarticle-num}\bibliography{refs}` fixes `supp.blg`, deduplicates `Stobbe1930`, and lets SI sections properly cite `Ewels2016`, `XASLIB`, `Barton1986`, `Huff1994`, `Kas2021`, `Draxl2019`, `Scheidgen2023`, `Latter1955`, `Anderson1965`, `Pulay1980`, `Steinhardt1983`, and `Konnecke2015`.
- **`MINOR-3` — `Lowdin1956` Attribution Precision (`s1_intro.tex:7`, `s2_theory.tex:40-44`)**
  - *Details:* P.-O. Löwdin (*Adv. Phys.* **5**, 1–171, 1956, `doi:10.1080/00018735600101155`) introduced the general multi-center spherical-harmonic $\alpha$-expansion ($\alpha_\ell$ for all $\ell \ge 0$) of atomic wavefunctions/potentials in cohesive-energy theory, whereas **Mattheiss (`Mattheiss1964`)** and **T. L. Loucks (*Augmented Plane Wave Method*, W. A. Benjamin, 1967)** popularized applying the $\ell=0$ spherical average to both atomic Coulomb potentials and superimposed atomic charge densities inside non-self-consistent muffin-tin spheres. Citing `Mattheiss1964,Lowdin1956,Loucks1967` makes this attribution airtight.
- **`MINOR-4` — `Hedin1969` Author Initial, Missing `Natoli2003` Working Formulas, and Internal Dossier Drift (`refs.bib:112`, `references/related_articles/README.md:15`)**
  - *Details:* `refs.bib` and `s2_theory.tex:60` **correctly** cite the excited-state plasmon-pole GW review `Hedin1969` (*Solid State Phys.* **23**, 1–181, 1969, `doi:10.1016/S0081-1947(08)60615-3`) rather than the 1971 ground-state DFT potential (`J. Phys. C` **4**, 2064, 1971 — note `references/related_articles/README.md:15` still erroneously lists `Hedin1971`). On the 1969 title page, Stig Lundqvist is printed as `S. Lundqvist` (`Lundqvist, S.`). In addition, **C. R. Natoli, M. Benfatto, S. Della Longa, and K. Hatada**, *J. Synchrotron Radiat.* **10** (2003) 26–42 (`doi:10.1107/S0909049502017247`, Appendix B) is the canonical spectroscopy source for the closed-form excited-state Hedin–Lundqvist working equations used in `PHAGEN` and `Taris`.
- **`MINOR-5` — `Hara1967` ("Complex Optical Dirac–Hara") and `Zabinsky1995` ($\alpha_{\mathrm{ES}}$ Empty-Sphere Overlap) Citation Precision (`s2_theory.tex:54,60`)**
  - *Details:* (a) `Hara1967` (*J. Phys. Soc. Jpn.* **22**, 710–718, 1967) derives *real* free-electron-gas momentum-dependent exchange (extending **P. A. M. Dirac**, *Proc. Cambridge Philos. Soc.* **26**, 376–385, 1930); combining real Dirac–Hara exchange with $\mathrm{Im}\,\Sigma_{\mathrm{HL}}$ to form `"complex optical Dirac--Hara"` is the FEFF/MsSpec prescription (`MustreDeLeon1991`, `Rehr2000`, `Natoli2003`), which `s2_theory.tex:60` should state explicitly as `s4_validation.tex:71` later does. (b) At `s2_theory.tex:54`, `\cite{Zabinsky1995}` supports atomic Norman overlap (`FOLP` / $\alpha_{\mathrm{at}}$), but `FEFF6` (`Zabinsky1995`) has **no** separate empty-sphere overlap parameter $\alpha_{\mathrm{ES}}$ (`supp.tex` Table S2 line 95 explicitly puts `--` under `FEFF6L` for `es_overlap` and `empty_spheres`!); move `\cite{Zabinsky1995}` right after $\alpha_{\mathrm{at}}$ so it does not falsely attribute $\alpha_{\mathrm{ES}}$ to `Zabinsky1995`.

---

## 3. Complete Verification of All 26 Entries in `refs.bib`

| # | BibTeX Key | Metadata & DOI Verification | Cited Locations (`main` / `supp`) | Claim-Support Verdict |
| :- | :--- | :--- | :--- | :--- |
| 1 | `Sebilleau2006` | **CORRUPTED (`CRITICAL-1`):** DOI `10.1088/0953-8984/18/9/R01`, *J. Phys.: Condens. Matter* **18** (2006) R175–R230 are real, **but** both authors and title in `refs.bib` are wrong (copied from `Sebilleau2011` + fabricated title). Real: D. Sébilleau, R. Gunnella, Z.-Y. Wu, S. Di Matteo, C. R. Natoli, *"Multiple-scattering approach with complex potential in the interpretation of electron and photon spectroscopies"*. | `s1_intro.tex:3` | **FAIL (Metadata corrupted)**; real paper **SUPPORTS** MST separation of $\mathbf{G}_0$ and $\mathbf{T}$. |
| 2 | `Sebilleau2011` | **VERIFIED:** D. Sébilleau, C. Natoli, G. M. Gavaza, H. Zhao, F. Da Pieve, K. Hatada, *Comput. Phys. Commun.* **182** (2011) 2567–2579, `doi:10.1016/j.cpc.2011.07.012`. | `main.tex:80` (`[1]`), `s1_intro.tex:3,5` | **SUPPORTS** `MsSpec-1.0` & embedded Fortran `PHAGEN` text-file workflow. |
| 3 | `GarciaDeAbajo2001` | **VERIFIED** (against local `garciadeabajo2001.pdf`): F. J. García de Abajo, M. A. Van Hove, C. S. Fadley, *Phys. Rev. B* **63** (2001) 075404, `doi:10.1103/PhysRevB.63.075404`. | `s1_intro.tex:3` | **SUPPORTS** `EDAC` cluster MS approach & modified Haydock recursion. |
| 4 | `Chen1998` | **VERIFIED:** Y. Chen, F. J. García de Abajo, A. Chassé, R. X. Ynzunza, A. P. Kaduwela, M. A. Van Hove, C. S. Fadley, *Phys. Rev. B* **58** (1998) 13121–13131, `doi:10.1103/PhysRevB.58.13121`. | `s1_intro.tex:5`, `s4_validation.tex:18,31,36` | **PARTIAL (`CRITICAL-2`):** Supports `MSCD` & Rehr–Albers PD reliability studies, **NOT** the primary experimental source for `Cu(111) 3p` ARPEFS (`Huff1997`). |
| 5 | `Rehr1990` | **VERIFIED:** J. J. Rehr, R. C. Albers, *Phys. Rev. B* **41** (1990) 8139–8149, `doi:10.1103/PhysRevB.41.8139`. | `s1_intro.tex:3` | **SUPPORTS** separable curved-wave scattering-matrix MS formulation. |
| 6 | `Zabinsky1995` | **VERIFIED:** S. I. Zabinsky, J. J. Rehr, A. Ankudinov, R. C. Albers, M. J. Eller, *Phys. Rev. B* **52** (1995) 2995–3009, `doi:10.1103/PhysRevB.52.2995`. | `s1_intro.tex:5`, `s2_theory.tex:45,54`, `s4_validation.tex:67,75` | **PARTIAL (`MINOR-5`):** Supports `FEFF6`, Norman overlap `FOLP` ($\alpha_{\mathrm{at}}$), and interstitial $V_0$; does **not** define empty-sphere overlap $\alpha_{\mathrm{ES}}$ (`s2_theory.tex:54`). |
| 7 | `Rehr2000` | **VERIFIED:** J. J. Rehr, R. C. Albers, *Rev. Mod. Phys.* **72** (2000) 621–654, `doi:10.1103/RevModPhys.72.621`. | `s1_intro.tex:3`, `s2_theory.tex:10` | **SUPPORTS** XAFS MS review and $(\mathbf{T}, \mathbf{G}_0)$ Lippmann–Schwinger separation. |
| 8 | `Rehr2010` | **VERIFIED:** J. J. Rehr, J. J. Kas, F. D. Vila, M. P. Prange, K. Jorissen, *Phys. Chem. Chem. Phys.* **12** (2010) 5503–5513, `doi:10.1039/b926434e`. | `s1_intro.tex:5` (twice) | **SUPPORTS** `FEFF9` X-ray spectroscopy & disorder context (does **not** cover `FEFF10` in Sec. 5 — `CRITICAL-4`). |
| 9 | `Sebilleau2018` | **VERIFIED (Ch. 1 only):** D. Sébilleau, Ch. 1, pp. 3–34 in *Multiple Scattering Theory for Spectroscopies*, Springer Proc. Phys. **204** (2018), `doi:10.1007/978-3-319-73811-6_1`. | `s1_intro.tex:3,5`, `s2_theory.tex:5,10,23,40,45,65` | **MIS-ATTRIBUTED CHAPTER (`MAJOR-3`):** Ch. 1 is strictly Hermitian/real; `s2_theory.tex:5,40,45,65` require **Ch. 2 (`NatoliSebilleau2018`, pp. 35–65)**, and `s1_intro.tex:5` disorder requires Ch. 21/Ch. 7. |
| 10 | `Fadley1993` | **VERIFIED:** C. S. Fadley, *Surf. Sci. Rep.* **19** (1993) 231–264, `doi:10.1016/0167-5729(93)90012-E`. | `s1_intro.tex:3` | **SUPPORTS** PED/AED diffraction & surface structure review. |
| 11 | `Despont2006` | **VERIFIED METADATA / WRONG EXPERIMENT (`CRITICAL-2`):** L. Despont et al., *Surf. Sci.* **600** (2006) 380–385, `doi:10.1016/j.susc.2005.10.038`. | `s4_validation.tex:31,36` | **FAIL (Does NOT contain `Cu(111) 3p` ARPEFS $k$-scan)** — fixed-KE XPD angular study; replace with `Huff1997`. |
| 12 | `Salvat2019` | **VERIFIED:** F. Salvat, J. M. Fernández-Varea, *Comput. Phys. Commun.* **240** (2019) 165–177, `doi:10.1016/j.cpc.2019.02.011`. | `s1_intro.tex:5,7`, `s2_theory.tex:67` | **SUPPORTS** exact first-order $2\times 2$ coupled radial Dirac system (add `Salvat1995` for the original `RADIAL` package embedded in `EDAC`). |
| 13 | `Mattheiss1964` | **VERIFIED:** L. F. Mattheiss, *Phys. Rev.* **133** (1964) A1399–A1403, `doi:10.1103/PhysRev.133.A1399`. | `s1_intro.tex:7`, `s2_theory.tex:5,40` | **SUPPORTS** non-self-consistent overlapping-atom muffin-tin potential superposition. |
| 14 | `Hedin1969` | **VERIFIED** (minor initial `S. Lundqvist`): L. Hedin, S. Lundqvist, *Solid State Phys.* **23** (1969) 1–181, `doi:10.1016/S0081-1947(08)60615-3`. | `s1_intro.tex:7`, `s2_theory.tex:60`, `s4_validation.tex:67,71` | **SUPPORTS** excited-state single-plasmon-pole GW electron-gas self-energy (recommend adding `Natoli2003` for explicit working formulas). |
| 15 | `Lee1977` | **VERIFIED:** P. A. Lee, G. Beni, *Phys. Rev. B* **15** (1977) 2862–2883, `doi:10.1103/PhysRevB.15.2862`. | `s1_intro.tex:7`, `s2_theory.tex:58,60` | **SUPPORTS** extending complex Hedin–Lundqvist electron-gas self-energy to local-density atomic phase shifts. |
| 16 | `MustreDeLeon1991` | **VERIFIED:** J. Mustre de Leon, J. J. Rehr, S. I. Zabinsky, R. C. Albers, *Phys. Rev. B* **44** (1991) 4146–4156, `doi:10.1103/PhysRevB.44.4146`. | `s1_intro.tex:7`, `s2_theory.tex:58` | **SUPPORTS** *ab initio* curved-wave XAFS complex optical self-energy implementation. |
| 17 | `Kas2007` | **VERIFIED:** J. J. Kas, A. P. Sorini, M. P. Prange, L. W. Campbell, J. A. Soininen, J. J. Rehr, *Phys. Rev. B* **76** (2007) 195116, `doi:10.1103/PhysRevB.76.195116`. | `s2_theory.tex:63`, `s4_validation.tex:71`, `s6_concl.tex:7` | **SUPPORTS** many-pole dielectric-loss model capturing semi-core/$d$-band damping beyond single-plasmon-pole HL. |
| 18 | `Koelling1977` | **VERIFIED METADATA / PARTIAL MIS-CITATION (`CRITICAL-6`):** D. D. Koelling, B. N. Harmon, *J. Phys. C: Solid State Phys.* **10** (1977) 3107–3114, `doi:10.1088/0022-3719/10/16/019`. | `s1_intro.tex:5`, `s2_theory.tex:67,76` | **SUPPORTS** scalar-relativistic limit at `s2_theory.tex:76`; **CONTRADICTS** `s1_intro.tex:5` & `s2_theory.tex:67` (which describe `Wood1978`'s second-order $\mathrm{d}V/\mathrm{d}r$ equation, NOT Koelling–Harmon's derivative-free coupled ODE!). |
| 19 | `Pendry1980` | **VERIFIED:** J. B. Pendry, *J. Phys. C: Solid State Phys.* **13** (1980) 937–944, `doi:10.1088/0022-3719/13/5/024`. | `s4_validation.tex:18` | **SUPPORTS** Pendry logarithmic-derivative reliability factor $R_P$. |
| 20 | `Lowdin1956` | **VERIFIED:** P.-O. Löwdin, *Adv. Phys.* **5** (1956) 1–171, `doi:10.1080/00018735600101155`. | `s1_intro.tex:7`, `s2_theory.tex:40` | **SUPPORTS** multi-center spherical-harmonic $\alpha$-expansion (paired with `Mattheiss1964` for $\ell=0$ muffin-tin superposition; see `MINOR-3`). |
| 21 | `Tanuma1994` | **VERIFIED METADATA / INCOMPLETE (`MAJOR-1`):** S. Tanuma, C. J. Powell, D. R. Penn, *Surf. Interface Anal.* **21** (1994) 165–176, `doi:10.1002/sia.740210302`. | `s1_intro.tex:7`, `s2_theory.tex:63`, `s4_validation.tex:67` | **PARTIAL:** Introduces TPP-2M formula (on 14 organic compounds), **NOT** elemental Cu ($N_v=11, E_p=35.9\;\mathrm{eV}$); add `Tanuma1991a` & `Tanuma2011`. |
| 22 | `Stobbe1930` | **PAGE ERROR (`MAJOR-4`):** M. Stobbe, *Ann. Phys.* **399** (1930) **661–715** (NOT `661--691`!), `doi:10.1002/andp.19303990604`. | `s4_validation.tex:14`, `supp.tex:266,531` | **SUPPORTS** closed-form hydrogenic $K$-shell photoionization dipole cross section once page range is fixed to `661--715`. |
| 23 | `Hara1967` | **VERIFIED:** S. Hara, *J. Phys. Soc. Jpn.* **22** (1967) 710–718, `doi:10.1143/JPSJ.22.710`. | `s2_theory.tex:60` | **SUPPORTS** real momentum-dependent free-electron-gas exchange (clarify `Dirac1930` + HL imaginary part for complex mode; `MINOR-5`). |
| 24 | `Larsen2017` | **VERIFIED (Name-format bug `MINOR-1`):** A. H. Larsen et al., *J. Phys.: Condens. Matter* **29** (2017) 273002, `doi:10.1088/1361-648X/aa680e`. | `s1_intro.tex:7`, `s3_architecture.tex:46,57`, `supp.tex:408,537` | **SUPPORTS** Atomic Simulation Environment (`ASE`) structure representation & I/O; fix Nordic middle-name comma placement. |
| 25 | `Jones1998` | **VERIFIED:** D. R. Jones, M. Schonlau, W. J. Welch, *J. Global Optim.* **13** (1998) 455–492, `doi:10.1023/A:1008306431147`. | `s1_intro.tex:7`, `s3_architecture.tex:55`, `supp.tex:248,535` | **SUPPORTS** Efficient Global Optimization (EGO) Gaussian-process Expected-Improvement algorithm. |
| 26 | `Andersen1975` | **VERIFIED METADATA / MIS-ATTRIBUTED (`MAJOR-2`):** O. K. Andersen, *Phys. Rev. B* **12** (1975) 3060–3083, `doi:10.1103/PhysRevB.12.3060`. | `s1_intro.tex:7`, `s2_theory.tex:54`, `s3_architecture.tex:55`, `supp.tex:237,533` | **PARTIAL/FAIL:** Establishes linear LAPW/LMTO-ASA band theory, **NOT** $Z=0$ empty spheres in diamond/zincblende; add `Keller1971`, `Jarlborg1979`, `Glotzel1980`. |

---

## 4. Challenge of Every Novelty Claim Against Published Literature

| Novelty Claim in Manuscript | Exact Location(s) | Prior-Art Challenge & Reality Check | Required Re-Framing |
| :--- | :--- | :--- | :--- |
| **N-1:** *"Existing single-site generators remain embedded in monolithic codes using disk exchange... Here we present Taris, a standalone relativistic potential, optical self-energy, and continuum radial solver dedicated strictly to single-site tensor generation for direct in-memory coupling with external cluster propagators."* | `abstract.tex:1`, `main.tex:71`, `s1_intro.tex:5,7`, `s6_concl.tex:3` | 1. **`ES2MS` (`Xu et al., CPC 203, 331–338, 2016`)** already decoupled electronic-structure charge densities/potentials and radial-grid conversions across external MS propagators (`MsSpec`, `FPMS`, `CONTINUUM`).<br>2. **`PMSCO` (`Muntwiler et al., 2017`)** already decoupled `PHAGEN` single-site scattering from `EDAC` cluster propagation inside a Python workflow.<br>3. **`RADIAL` (`Salvat et al., CPC 90, 151, 1995`; `CPC 240, 165, 2019`)** is already a standalone radial Schrödinger/Dirac scattering & phase-shift library.<br>4. **`AiiDA-KKR` (`Rüßmann et al., 2021`)** already provides modular Python workflows coupling `Voronoi` starting potentials to KKR/spectroscopy solvers. | Acknowledge `ES2MS`, `PMSCO`, `RADIAL`, and `AiiDA-KKR` explicitly; specify that Taris's novelty is **combining self-contained relativistic Mattheiss–Löwdin cluster potentials, excited-state optical self-energies, and E1/E2 radial integrals behind a zero-copy C23/NumPy/CUDA in-memory tensor ABI with gauge-verified multi-code spectroscopy adapters** (`MsSpec`, `EDAC`, `MSCD`, `Korringa`). |
| **N-2:** *"Classical continuum integrators frequently evaluate densities on coarse non-uniform atomic meshes before transferring them onto linear or piecewise radial grids for second-order Numerov or Wood–Boring equations... Formulated from first principles on a single smooth logarithmic radial mesh, Taris integrates self-consistent DFS atomic potentials... and the exact first-order $2\times 2$ coupled radial Dirac system."* | `abstract.tex:1`, `s1_intro.tex:5,7`, `s2_theory.tex:67`, `s3_architecture.tex:3-15`, `s6_concl.tex:3` | 1. **`Ankudinov, Zabinsky, and Rehr (CPC 98, 359, 1996)`** (adapting `Desclaux, CPC 9, 31, 1975`, used inside `FEFF` and `phagen_scf.f`) already solves relativistic Dirac–Fock(–Slater) atoms on a single exponential/logarithmic grid $r_i = r_0 \exp((i-1)h)$ across the periodic table.<br>2. **`SPR-KKR` (`Ebert et al., 2011`)** and **`WIEN2k`** already operate natively on pure logarithmic radial grids $r_i = r_{\min}\exp((i-1)d)$ (`Sebilleau 2018`, Table 11.1, p. 280), solving the coupled $4\times 4$ / $2\times 2$ first-order Dirac equations without Wood–Boring $\mathrm{d}V/\mathrm{d}r$ elimination.<br>3. **`EDAC` (`GarciaDeAbajo2001`)** already embeds `Salvat1995` (`RADIAL`) for first-order coupled Dirac integration on a log-adapted mesh (which is why Table 2 shows $R_P = 0.0099$ between `EDAC` Mufpot/Salvat and `Taris`!). | Stop implying that existing spectroscopy/KKR codes lack logarithmic meshes or first-order coupled Dirac solvers. Frame the unified log-mesh RK4 + Gregory quadrature accurately as **eliminating the 441-point Herman–Skillman-to-linear spline resampling and second-order Wood–Boring derivative noise present specifically in legacy `PHAGEN`-type pipelines**, while matching `Salvat`/`SPR-KKR` relativistic fidelity in a SIMD/GPU-batched fixed-step RK4 formulation. |
| **N-3:** *"Perturbation-split Mattheiss–Löwdin factorization keeping $-2Z_i/r$ nuclear cusps in double precision while mapping smooth overlaps onto OpenBLAS CPUs and consumer GPUs with automatic $\ell>14$ double-precision promotion."* | `abstract.tex:1`, `s1_intro.tex:7`, `s2_theory.tex:47-52`, `s3_architecture.tex:27-37`, `s6_concl.tex:5` | While GPU KKR (`LSMS-3`, `Eisenbach et al., CPC 211, 2, 2017`) and mixed-precision dense linear algebra exist, **algebraically splitting Mattheiss–Löwdin potential superposition into an exact `FP64` nuclear core $\mathbf{V}_{\mathrm{at}}$ plus a low-rank quintic-Lagrange `GEMM` environmental tail $\Delta\mathbf{V}_{\mathrm{env}} = \mathbf{W}\mathbf{B}$ paired with $\ell > 14$ centrifugal promotion on consumer `1:64` `FP64:FP32` GPUs** is **genuinely novel** (subject to properly noting the $\ell > 14$ `FP64` fallback on `gpu_mixed`/`gpu_tensor_fp16` at high $\ell_{\max}$). | **Retain as a primary algorithmic contribution**, while citing `Eisenbach2017` (`LSMS-3`) for prior GPU KKR acceleration and clearly stating why `gpu_fp32` (not `gpu_mixed`) is the fast path when $\ell_{\max} > 14$ on `1:64` consumer GPUs. |
| **N-4:** *"Automated Voronoi/Bayesian $Z=0$ empty spheres halving 3D potential error on open tetrahedral lattices."* | `abstract.tex:1`, `s1_intro.tex:7`, `s3_architecture.tex:55`, `s4_validation.tex:77-84`, `highlights.txt:4` | 1. $Z=0$ empty spheres in diamond/Si/GaAs date back to `Keller1971`, `Jarlborg1979`, and `Glotzel1980`.<br>2. Automated geometric/Voronoi empty-sphere placement has been standard in Stuttgart `TB-LMTO-ASA` (`Jepsen & Andersen`) for 30+ years.<br>3. Furthermore, full-potential MST (`FPMS`, `Hatada2010`) and finite-difference XANES (`FDMNES`, `Joly2001`) eliminate the muffin-tin interstitial error altogether without artificial empty spheres, and Mode B fits parameters *in-sample* to the target spectrum. | Credit `Keller1971`, `Jarlborg1979`, `Glotzel1980`, and Stuttgart `TB-LMTO-ASA` for interstitial/Voronoi empty spheres, contrast candidly against full-potential alternatives (`FPMS`, `FDMNES`), and frame `taris.optimize` specifically as **automating muffin-tin void-radius and overlap tuning via GP-EI Bayesian optimization (`Mode A` physics-only 3D Mattheiss $L^2$ residual $E_{\mathrm{MT}}$; `Mode B` empirical parameter calibration)** for legacy muffin-tin MS propagators. |
| **N-5:** *"Two to three orders of magnitude speedup ($384\times\text{--}1398\times$) over unmodified `PHAGEN` and `FEFF10`."* | `s5_perf.tex:20-23`, `s6_concl.tex:5`, `cover_letter.txt:13` | Look at `numbers.tex:355` (`\WarmFeffSixPotph` = `0.039 s` = **`39 ms`** on ordered 55-atom 37-energy Cu!) vs `Taris` 14c OMP (`30 ms`) and `Taris` GPU FP32 (`62 ms`)! Legacy `PHAGEN` (`24.5 s`) is slow due to unmemoized per-energy disk/SCF overhead and `FEFF10` (`5.73 s` with `COREHOLE FSR`) solves additional self-consistent/screened stages, whereas single-site non-SCF `FEFF6L potph` runs in **`39 ms`** ($1.3\times$ slower than Taris 14c OMP and **$1.6\times$ faster** than Taris GPU `62 ms` on ordered Cu!). | Temper the Conclusions (`s6_concl.tex:5`) and Cover Letter so they do not present $384\times\text{--}1398\times$ without stating the exact baseline differences (process/disk overhead in `PHAGEN`, `COREHOLE FSR` pipeline in `FEFF10`, vs `39 ms` in non-SCF 2-prototype `FEFF6L potph`) and the disordered $N$-site regime where Taris genuinely shines. |
| **N-6:** *"FAIR HDF5/NOMAD machine-learning descriptor export, ASE surface builder, 3-level caching, analytical 3D ray-traced visualization, and Textual TUI."* | `abstract.tex:1`, `s1_intro.tex:7`, `s3_architecture.tex:40-61` | Useful software engineering integration, **not** methodological novelty in physics; `AiiDA-KKR` (`Russmann2021`) and `Corvus`/`FEFF10` (`Kas2021`) already provide automated/FAIR spectroscopy workflows. | Present cleanly as **practical software usability and FAIR data interoperability** (citing `Draxl2019`, `Scheidgen2023`, `Folk2011`, `Konnecke2015`, `Steinhardt1983`, `Russmann2021`, `Kas2021`), not as first-of-its-kind theoretical breakthroughs. |

---

## 5. Verified Exact BibTeX Entries (Fixes + Missing References)

> **Verification Policy:** Every DOI, volume, page/article number, year, title, and author list below has been cross-checked against publisher metadata and/or local PDFs. Items that are software repositories or web spectral libraries without a registered Crossref journal DOI (`XASLIB`, `Textual`) are explicitly formatted as `@misc` with verified URLs and zero invented DOIs.

### 5.1 Corrected Replacement Entries for Existing Errors in `refs.bib`

```bibtex
% FIX CRITICAL-1: Correct authors and title for doi:10.1088/0953-8984/18/9/R01
@article{Sebilleau2006,
  author  = {S\'ebilleau, D. and Gunnella, R. and Wu, Z.-Y. and Di Matteo, S. and Natoli, C. R.},
  title   = {{Multiple-scattering approach with complex potential in the interpretation of electron and photon spectroscopies}},
  journal = {J. Phys.: Condens. Matter},
  volume  = {18},
  number  = {9},
  pages   = {R175--R230},
  year    = {2006},
  doi     = {10.1088/0953-8984/18/9/R01}
}

% FIX MAJOR-4: Correct ending page 715 (not 691) for Stobbe (1930)
@article{Stobbe1930,
  author  = {Stobbe, M.},
  title   = {{Zur Quantenmechanik photoelektrischer Prozesse}},
  journal = {Ann. Phys.},
  volume  = {399},
  number  = {6},
  pages   = {661--715},
  year    = {1930},
  doi     = {10.1002/andp.19303990604}
}

% FIX MINOR-4: Exact printed author initial S. Lundqvist on 1969 Solid State Phys. review
@article{Hedin1969,
  author  = {Hedin, L. and Lundqvist, S.},
  title   = {{Effects of Electron--Electron and Electron--Phonon Interactions on the One-Electron States of Solids}},
  journal = {Solid State Phys.},
  volume  = {23},
  pages   = {1--181},
  year    = {1969},
  doi     = {10.1016/S0081-1947(08)60615-3}
}

% FIX MINOR-1: Place Nordic given middle names after comma so BibTeX initials render properly
@article{Larsen2017,
  author  = {Larsen, Ask Hjorth and Mortensen, Jens J{\o}rgen and Blomqvist, Jakob and Castelli, Ivano E. and Christensen, Rune and Du{\l}ak, Marcin and Friis, Jesper and Groves, Michael N. and Hammer, Bj{\o}rk and Hargus, Cory and Hermes, Eric D. and Jennings, Paul C. and Jensen, Peter Bjerre and Kermode, James and Kitchin, John R. and Kolsbjerg, Esben Leonhard and Kubal, Joseph and Kaasbjerg, Kristen and Lysgaard, Steen and Maronsson, J{\'o}n Bergmann and Maxson, Tristan and Olsen, Thomas and Pastewka, Lars and Peterson, Andrew and Rostgaard, Carsten and Schi{\o}tz, Jakob and Sch{\"u}tt, Ole and Strange, Mikkel and Thygesen, Kristian S. and Vegge, Tejs and Vilhelmsen, Lasse and Walter, Michael and Zeng, Zhenhua and Jacobsen, Karsten W.},
  title   = {{The atomic simulation environment---a Python library for working with atoms}},
  journal = {J. Phys.: Condens. Matter},
  volume  = {29},
  number  = {27},
  pages   = {273002},
  year    = {2017},
  doi     = {10.1088/1361-648X/aa680e}
}
```

### 5.2 Verified Missing BibTeX Entries to Add to `refs.bib`

```bibtex
% --- Experimental Datasets & Spectral Databases (CRITICAL-2, CRITICAL-3) ---

@article{Huff1997,
  author  = {Huff, W. R. A. and Chen, Y. and Kellar, S. A. and Moler, E. J. and Hussain, Z. and Shirley, D. A. and Fadley, C. S.},
  title   = {{Angle-resolved photoemission extended fine structure of the Ni $3p$, Cu $3s$, and Cu $3p$ core levels of the respective clean (111) surfaces}},
  journal = {Phys. Rev. B},
  volume  = {56},
  number  = {3},
  pages   = {1540--1550},
  year    = {1997},
  doi     = {10.1103/PhysRevB.56.1540}
}

@article{Barton1986,
  author  = {Barton, J. J. and Bahr, C. C. and Robey, S. W. and Hussain, Z. and Umbach, E. and Shirley, D. A.},
  title   = {{Adsorbate-geometry determination by measurement and analysis of angle-resolved-photoemission extended-fine-structure data: Application to $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)$}},
  journal = {Phys. Rev. B},
  volume  = {34},
  number  = {6},
  pages   = {3807--3819},
  year    = {1986},
  doi     = {10.1103/PhysRevB.34.3807}
}

@article{Huff1994,
  author  = {Huff, W. R. A. and Zheng, Yanhai and Hussain, Zahid and Shirley, D. A.},
  title   = {{Final-State Effects in the Angle-Resolved Photoemission Extended Fine Structure of $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)$}},
  journal = {J. Phys. Chem.},
  volume  = {98},
  number  = {37},
  pages   = {9182--9186},
  year    = {1994},
  doi     = {10.1021/j100088a016}
}

@article{Ewels2016,
  author  = {Ewels, Philip and Sikora, Thierry and Serin, Virginie and Ewels, Chris P. and Lajaunie, Luc},
  title   = {{A Complete Overhaul of the Electron Energy-Loss Spectroscopy and X-Ray Absorption Spectroscopy Database: eelsdb.eu}},
  journal = {Microsc. Microanal.},
  volume  = {22},
  number  = {3},
  pages   = {717--724},
  year    = {2016},
  doi     = {10.1017/S1431927616000179}
}

@misc{XASLIB,
  author       = {{International X-ray Absorption Society} and Newville, Matthew},
  title        = {{XAS Data Library (XASLIB): Entries \#32 (GaAs As $K$-edge, SSRL 4-1) and \#265 (ZnS sphalerite Zn $K$-edge, APS 13-BM-D)}},
  howpublished = {\url{https://xaslib.xrayabsorption.org}},
  note         = {No journal DOI; accessed via XASLIB open archive}
}

% --- FEFF10 & NOMAD (CRITICAL-4, CRITICAL-5) ---

@article{Kas2021,
  author  = {Kas, J. J. and Vila, F. D. and Pemmaraju, C. D. and Tan, T. S. and Rehr, J. J.},
  title   = {{Advanced calculations of X-ray spectroscopies with FEFF10 and Corvus}},
  journal = {J. Synchrotron Radiat.},
  volume  = {28},
  number  = {6},
  pages   = {1801--1810},
  year    = {2021},
  doi     = {10.1107/S1600577521008614}
}

@article{Draxl2019,
  author  = {Draxl, Claudia and Scheffler, Matthias},
  title   = {{The NOMAD laboratory: from data sharing to artificial intelligence}},
  journal = {J. Phys. Mater.},
  volume  = {2},
  number  = {3},
  pages   = {036001},
  year    = {2019},
  doi     = {10.1088/2515-7639/ab13bb}
}

@article{Scheidgen2023,
  author  = {Scheidgen, Markus and Himanen, Lauri and Ladines, Alvin Noe and Sikter, David and Nakhaee, Mohammad and Fekete, {\'A}d{\'a}m and Chang, Theodore and Golparvar, Amir and M{\'a}rquez, Jos{\'e} A. and Brockhauser, Sandor and Br{\"u}ckner, Sebastian and Ghiringhelli, Luca M. and Dietrich, Felix and Lehmberg, Daniel and Denell, Thea and Albino, Andrea and N{\"a}sstr{\"o}m, Hampus and Shabih, Sherjeel and Dobener, Florian and K{\"u}hbach, Markus and Mozumder, Rubel and Rudzinski, Joseph F. and Daelman, Nathan and Pizarro, Jos{\'e} M. and Kuban, Martin and Salazar, Cuauhtemoc and Ondra{\v{c}}ka, Pavel and Bungartz, Hans-Joachim and Draxl, Claudia},
  title   = {{NOMAD: A distributed web-based platform for managing materials science research data}},
  journal = {J. Open Source Softw.},
  volume  = {8},
  number  = {90},
  pages   = {5388},
  year    = {2023},
  doi     = {10.21105/joss.05388}
}

% --- Sebilleau et al. (2018) Ch. 2 & Wood-Boring (CRITICAL-6, MAJOR-3) ---

@incollection{NatoliSebilleau2018,
  author    = {Natoli, Calogero R. and S\'ebilleau, Didier},
  title     = {{Generating Phase-Shifts and Radial Integrals for Multiple Scattering Codes}},
  booktitle = {Multiple Scattering Theory for Spectroscopies},
  editor    = {S\'ebilleau, Didier and Hatada, Keisuke and Ebert, Hubert},
  series    = {Springer Proceedings in Physics},
  volume    = {204},
  chapter   = {2},
  pages     = {35--65},
  publisher = {Springer},
  address   = {Cham},
  year      = {2018},
  doi       = {10.1007/978-3-319-73811-6_2}
}

@article{Wood1978,
  author  = {Wood, J. H. and Boring, A. M.},
  title   = {{Improved Pauli Hamiltonian for local-potential problems}},
  journal = {Phys. Rev. B},
  volume  = {18},
  number  = {6},
  pages   = {2701--2711},
  year    = {1978},
  doi     = {10.1103/PhysRevB.18.2701}
}

% --- TPP-2M Elemental & Inorganic Papers (MAJOR-1) ---

@article{Tanuma1991a,
  author  = {Tanuma, S. and Powell, C. J. and Penn, D. R.},
  title   = {{Calculations of electron inelastic mean free paths. II. Data for 27 elements over the 50--2000 eV range}},
  journal = {Surf. Interface Anal.},
  volume  = {17},
  number  = {13},
  pages   = {911--926},
  year    = {1991},
  doi     = {10.1002/sia.740171304}
}

@article{Tanuma1991b,
  author  = {Tanuma, S. and Powell, C. J. and Penn, D. R.},
  title   = {{Calculations of electron inelastic mean free paths. III. Data for 15 inorganic compounds over the 50--2000 eV range}},
  journal = {Surf. Interface Anal.},
  volume  = {17},
  number  = {13},
  pages   = {927--939},
  year    = {1991},
  doi     = {10.1002/sia.740171305}
}

@article{Tanuma1993,
  author  = {Tanuma, S. and Powell, C. J. and Penn, D. R.},
  title   = {{Calculations of electron inelastic mean free paths (IMFPs). IV. Evaluation of calculated IMFPs and of the predictive IMFP formula TPP-2 for electron energies between 50 and 2000 eV}},
  journal = {Surf. Interface Anal.},
  volume  = {20},
  number  = {1},
  pages   = {77--89},
  year    = {1993},
  doi     = {10.1002/sia.740200112}
}

@article{Tanuma2011,
  author  = {Tanuma, S. and Powell, C. J. and Penn, D. R.},
  title   = {{Calculations of electron inelastic mean free paths. IX. Data for 41 elemental solids over the 50 eV to 30 keV range}},
  journal = {Surf. Interface Anal.},
  volume  = {43},
  number  = {3},
  pages   = {689--713},
  year    = {2011},
  doi     = {10.1002/sia.3522}
}

% --- Open-Lattice Empty Spheres Prior Art (MAJOR-2) ---

@article{Keller1971,
  author  = {Keller, J.},
  title   = {{Modified muffin tin potentials for the band structure of semiconductors}},
  journal = {J. Phys. C: Solid State Phys.},
  volume  = {4},
  number  = {5},
  pages   = {L85--L87},
  year    = {1971},
  doi     = {10.1088/0022-3719/4/5/003}
}

@article{Jarlborg1979,
  author  = {Jarlborg, T. and Freeman, A. J.},
  title   = {{Self-consistent LMTO approach to the electronic structure of semiconductors: GaAs}},
  journal = {Phys. Lett. A},
  volume  = {74},
  number  = {5},
  pages   = {349--351},
  year    = {1979},
  doi     = {10.1016/0375-9601(79)90161-5}
}

@article{Glotzel1980,
  author  = {Gl{\"o}tzel, D. and Segall, B. and Andersen, O. K.},
  title   = {{Self-consistent electronic structure of Si, Ge and diamond by the LMTO-ASA method}},
  journal = {Solid State Commun.},
  volume  = {36},
  number  = {5},
  pages   = {403--406},
  year    = {1980},
  doi     = {10.1016/0038-1098(80)90920-5}
}

% --- Foundational Atomic, Radial, Mixing & Descriptor Methods (CRITICAL-7, MAJOR-5) ---

@article{Norman1976,
  author  = {Norman, Jr., Joe G.},
  title   = {{Non-empirical versus empirical choices for overlapping-sphere radii ratios in SCF-$X\alpha$-SW calculations on $\mathrm{ClO}_4^-$ and $\mathrm{SO}_2$}},
  journal = {Mol. Phys.},
  volume  = {31},
  number  = {4},
  pages   = {1191--1198},
  year    = {1976},
  doi     = {10.1080/00268977600100921}
}

@article{Ankudinov1996,
  author  = {Ankudinov, A. L. and Zabinsky, S. I. and Rehr, J. J.},
  title   = {{Single configuration Dirac-Fock atom code}},
  journal = {Comput. Phys. Commun.},
  volume  = {98},
  number  = {3},
  pages   = {359--364},
  year    = {1996},
  doi     = {10.1016/0010-4655(96)00097-5}
}

@article{Desclaux1975,
  author  = {Desclaux, J. P.},
  title   = {{A multiconfiguration relativistic Dirac-Fock program}},
  journal = {Comput. Phys. Commun.},
  volume  = {9},
  number  = {1},
  pages   = {31--45},
  year    = {1975},
  doi     = {10.1016/0010-4655(75)90054-5}
}

@article{Salvat1995,
  author  = {Salvat, F. and Fern\'andez-Varea, J. M. and Williamson, Jr., W.},
  title   = {{Accurate numerical solution of the radial Schr\"odinger and Dirac wave equations}},
  journal = {Comput. Phys. Commun.},
  volume  = {90},
  number  = {1},
  pages   = {151--168},
  year    = {1995},
  doi     = {10.1016/0010-4655(95)00039-I}
}

@book{HermanSkillman1963,
  author    = {Herman, Frank and Skillman, Sherwood},
  title     = {{Atomic Structure Calculations}},
  publisher = {Prentice-Hall},
  address   = {Englewood Cliffs, NJ},
  year      = {1963}
}

@book{Loucks1967,
  author    = {Loucks, Terry L.},
  title     = {{Augmented Plane Wave Method}},
  publisher = {W. A. Benjamin},
  address   = {New York},
  year      = {1967}
}

@article{Slater1972,
  author  = {Slater, J. C.},
  title   = {{Statistical Exchange-Correlation in the Self-Consistent Field}},
  journal = {Adv. Quantum Chem.},
  volume  = {6},
  pages   = {1--92},
  year    = {1972},
  doi     = {10.1016/S0065-3276(08)60541-9}
}

@article{Latter1955,
  author  = {Latter, Richard},
  title   = {{Atomic Energy Levels for the Thomas-Fermi and Thomas-Fermi-Dirac Potential}},
  journal = {Phys. Rev.},
  volume  = {99},
  number  = {2},
  pages   = {510--515},
  year    = {1955},
  doi     = {10.1103/PhysRev.99.510}
}

@article{Anderson1965,
  author  = {Anderson, Donald G.},
  title   = {{Iterative Procedures for Nonlinear Integral Equations}},
  journal = {J. ACM},
  volume  = {12},
  number  = {4},
  pages   = {547--560},
  year    = {1965},
  doi     = {10.1145/321296.321305}
}

@article{Pulay1980,
  author  = {Pulay, P\'eter},
  title   = {{Convergence acceleration of iterative sequences. The case of SCF iteration}},
  journal = {Chem. Phys. Lett.},
  volume  = {73},
  number  = {2},
  pages   = {393--398},
  year    = {1980},
  doi     = {10.1016/0009-2614(80)80396-4}
}

@article{Steinhardt1983,
  author  = {Steinhardt, Paul J. and Nelson, David R. and Ronchetti, Marco},
  title   = {{Bond-orientational order in liquids and glasses}},
  journal = {Phys. Rev. B},
  volume  = {28},
  number  = {2},
  pages   = {784--805},
  year    = {1983},
  doi     = {10.1103/PhysRevB.28.784}
}

@article{Natoli2003,
  author  = {Natoli, C. R. and Benfatto, M. and Della Longa, S. and Hatada, K.},
  title   = {{X-ray absorption spectroscopy: state-of-the-art analysis}},
  journal = {J. Synchrotron Radiat.},
  volume  = {10},
  number  = {1},
  pages   = {26--42},
  year    = {2003},
  doi     = {10.1107/S0909049502017247}
}

% --- Missing MST, Decoupled-Interface, FAIR-KKR & GPU Prior Art (CRITICAL-7, MAJOR-6) ---

@article{Xu2016,
  author  = {Xu, Junqing and Natoli, Calogero R. and Kr{\"u}ger, Peter and Hayakawa, Kuniko and S\'ebilleau, Didier and Song, Li and Hatada, Keisuke},
  title   = {{ES2MS: An interface package for passing self-consistent charge density and potential from Electronic Structure codes to Multiple Scattering codes}},
  journal = {Comput. Phys. Commun.},
  volume  = {203},
  pages   = {331--338},
  year    = {2016},
  doi     = {10.1016/j.cpc.2016.02.031}
}

@article{Hatada2010,
  author  = {Hatada, Keisuke and Hayakawa, Kuniko and Benfatto, Maurizio and Natoli, Calogero R.},
  title   = {{Full-potential multiple scattering theory with space-filling cells for bound and continuum states}},
  journal = {J. Phys.: Condens. Matter},
  volume  = {22},
  number  = {18},
  pages   = {185501},
  year    = {2010},
  doi     = {10.1088/0953-8984/22/18/185501}
}

@article{Joly2001,
  author  = {Joly, Y.},
  title   = {{X-ray absorption near-edge structure calculations beyond the muffin-tin approximation}},
  journal = {Phys. Rev. B},
  volume  = {63},
  number  = {12},
  pages   = {125120},
  year    = {2001},
  doi     = {10.1103/PhysRevB.63.125120}
}

@article{Bunau2009,
  author  = {Bun{\u{a}}u, O. and Joly, Y.},
  title   = {{Self-consistent aspects of x-ray absorption calculations}},
  journal = {J. Phys.: Condens. Matter},
  volume  = {21},
  number  = {34},
  pages   = {345501},
  year    = {2009},
  doi     = {10.1088/0953-8984/21/34/345501}
}

@article{Ebert2011,
  author  = {Ebert, H. and K{\"o}dderitzsch, D. and Min{\'a}r, J.},
  title   = {{Calculating condensed matter properties using the KKR-Green's function method---recent developments and applications}},
  journal = {Rep. Prog. Phys.},
  volume  = {74},
  number  = {9},
  pages   = {096501},
  year    = {2011},
  doi     = {10.1088/0034-4885/74/9/096501}
}

@article{Russmann2021,
  author  = {R{\"u}{\ss}mann, Philipp and Bertoldo, Fabian and Bl{\"u}gel, Stefan},
  title   = {{The AiiDA-KKR plugin and its application to high-throughput impurity embedding into a topological insulator}},
  journal = {npj Comput. Mater.},
  volume  = {7},
  pages   = {13},
  year    = {2021},
  doi     = {10.1038/s41524-020-00482-5}
}

@article{Muntwiler2017,
  author  = {Muntwiler, Matthias and Zhang, Jun and Stania, Roland and Matsui, Fumihiko and Oberta, Peter and Flechsig, Uwe and Patthey, Luc and Quitmann, Christoph and Glatzel, Thilo and Widmer, Roland and Meyer, Ernst and Jung, Thomas A. and Aebi, Philipp and Fasel, Roman and Greber, Thomas},
  title   = {{Surface science at the PEARL beamline of the Swiss Light Source}},
  journal = {J. Synchrotron Radiat.},
  volume  = {24},
  number  = {1},
  pages   = {354--366},
  year    = {2017},
  doi     = {10.1107/S1600577516018646}
}

@article{Natoli1980,
  author  = {Natoli, C. R. and Misemer, D. K. and Doniach, S. and Kutzler, F. W.},
  title   = {{First-principles calculation of x-ray absorption-edge structure in molecular clusters}},
  journal = {Phys. Rev. A},
  volume  = {22},
  number  = {3},
  pages   = {1104--1108},
  year    = {1980},
  doi     = {10.1103/PhysRevA.22.1104}
}

@article{Eisenbach2017,
  author  = {Eisenbach, Markus and Larkin, Jeff and Lutjens, Justin and Rennich, Steven and Rogers, James H.},
  title   = {{GPU acceleration of the Locally Selfconsistent Multiple Scattering code for first principles calculation of the ground state and statistical physics of materials}},
  journal = {Comput. Phys. Commun.},
  volume  = {211},
  pages   = {2--7},
  year    = {2017},
  doi     = {10.1016/j.cpc.2016.07.013}
}

% --- Core Software & Data-Format Dependencies (MAJOR-6) ---

@inproceedings{ZhangOpenBLAS2012,
  author    = {Zhang, Xianyi and Wang, Qian and Zhang, Yunquan},
  title     = {{Model-driven Level 3 BLAS Performance Optimization on Loongson 3A Processor}},
  booktitle = {2012 IEEE 18th International Conference on Parallel and Distributed Systems (ICPADS)},
  pages     = {684--691},
  year      = {2012},
  doi       = {10.1109/ICPADS.2012.97}
}

@inproceedings{Folk2011,
  author    = {Folk, Mike and Heber, Gerd and Koziol, Quincey and Pourmal, Elena and Robinson, Dana},
  title     = {{An overview of the HDF5 technology suite and its applications}},
  booktitle = {Proceedings of the EDBT/ICDT 2011 Workshop on Array Databases},
  publisher = {ACM},
  pages     = {36--47},
  year      = {2011},
  doi       = {10.1145/1966895.1966900}
}

@article{Konnecke2015,
  author  = {K{\"o}nnecke, Mark and Akeroyd, Frederick A. and Bernstein, Herbert J. and Brewster, Aaron S. and Campbell, Stuart I. and Clausen, Bj{\"o}rn and Cottrell, Stephen and Hoffmann, Jens Uwe and Jemian, Pete R. and M{\"a}nnicke, David and Osborn, Raymond and Peterson, Peter F. and Richter, Tobias and Suzuki, Jiro and Watts, Benjamin and Wintersberger, Eugen and Wuttke, Joachim},
  title   = {{The NeXus data format}},
  journal = {J. Appl. Crystallogr.},
  volume  = {48},
  number  = {1},
  pages   = {301--305},
  year    = {2015},
  doi     = {10.1107/S1600576714027575}
}

@article{Nickolls2008,
  author  = {Nickolls, John and Buck, Ian and Garland, Michael and Skadron, Kevin},
  title   = {{Scalable parallel programming with CUDA}},
  journal = {ACM Queue},
  volume  = {6},
  number  = {2},
  pages   = {40--53},
  year    = {2008},
  doi     = {10.1145/1365490.1365500}
}

@misc{McGuganTextual,
  author       = {McGugan, Will and {Textualize}},
  title        = {{Textual: Rapid Application Development framework for Python terminal user interfaces}},
  howpublished = {\url{https://github.com/Textualize/textual}},
  note         = {Open-source software; no journal DOI}
}
```

---

## 6. Literature Claim Ledger (`L-001` – `L-050`)

| ID | Claim | Location | Evidence (DOI / Passage / Web Check) | Status | Checked By |
| :- | :--- | :--- | :--- | :--- | :--- |
| `L-001` | PED, EXAFS, and LEED resolve local atomic geometry via multi-atom cluster electron interference (`Fadley1993,Rehr2000,Sebilleau2018`). | `s1_intro.tex:3` | `10.1016/0167-5729(93)90012-E`, `10.1103/RevModPhys.72.621`, `Sebilleau 2018.pdf` Ch. 1 §1.5 pp. 29–33 (`10.1007/978-3-319-73811-6_1`). | `VERIFIED` | `lit-auditor` |
| `L-002` | `Sebilleau2006` metadata & MST separation of $\mathbf{G}_0(E)$ from single-site $\mathbf{T}(E)$ and radial amplitudes. | `refs.bib:4-12`, `s1_intro.tex:3` | DOI `10.1088/0953-8984/18/9/R01` is D. Sébilleau, R. Gunnella, Z.-Y. Wu, S. Di Matteo, C. R. Natoli, *JPCM* **18**, R175–R230 (2006), *"Multiple-scattering approach with complex potential..."*; `refs.bib` has fabricated title & copied 2011 authors (`CRITICAL-1`). | `CORRUPTED_METADATA` | `lit-auditor` |
| `L-003` | Advances in cluster MS algorithms (`Rehr1990,GarciaDeAbajo2001,Sebilleau2011`). | `s1_intro.tex:3`, `main.tex:80` | `10.1103/PhysRevB.41.8139`, `garciadeabajo2001.pdf` (`10.1103/PhysRevB.63.075404`), `10.1016/j.cpc.2011.07.012`. | `VERIFIED` | `lit-auditor` |
| `L-004` | Existing single-site generators remain embedded in monolithic codes using fixed-column disk exchange (`Zabinsky1995,Sebilleau2011`). | `abstract.tex:1`, `main.tex:71`, `s1_intro.tex:5` | True for `FEFF6` and `MsSpec-1.0`/`PHAGEN`, **but** omits `ES2MS` (`Xu et al., CPC 203, 331, 2016`), `PMSCO` (`Muntwiler2017`), `RADIAL` (`Salvat1995/2019`), and `AiiDA-KKR` (`Russmann2021`) (`CRITICAL-7`). | `OVERSTATED_NOVELTY` | `lit-auditor` |
| `L-005` | Second-order Numerov or Wood–Boring equations have potential-derivative discretization sensitivity near the nuclear cusp (`Koelling1977,Salvat2019`). | `s1_intro.tex:5`, `s2_theory.tex:67` | **Backwards citation (`CRITICAL-6`):** `Koelling1977` (`10.1088/0022-3719/10/16/019`) formulated a *first-order* coupled $(P,\phi)$ system avoiding $\mathrm{d}V/\mathrm{d}r$; the second-order Numerov equation with $\mathrm{d}V/\mathrm{d}r, \mathrm{d}^2(rV)/\mathrm{d}r^2$ is **Wood & Boring (1978)** (`10.1103/PhysRevB.18.2701`), uncited! | `MISCITED` | `lit-auditor` |
| `L-006` | Classical integrators evaluate densities on coarse non-uniform atomic meshes (441-pt Herman–Skillman) before spline resampling to linear continuum meshes. | `s1_intro.tex:5`, `s3_architecture.tex:5`, `s4_validation.tex:27` | Accurate for legacy `PHAGEN` (`HermanSkillman1963` uncited, `MAJOR-5`), **but** `FEFF`/`phagen_scf` (`Ankudinov1996`, `10.1016/0010-4655(96)00097-5`), `SPR-KKR` (`Ebert2011`), and `EDAC` (`Salvat1995`) already use logarithmic/exponential meshes (`Sebilleau 2018.pdf` Table 11.1, p. 280; `CRITICAL-7`). | `OVERSTATED_NOVELTY` | `lit-auditor` |
| `L-007` | Thermally disordered ensembles, amorphous interfaces, and dilute defects abandon point-group symmetry (`Rehr2010,Sebilleau2018`). | `s1_intro.tex:5` | Supported by `Rehr2010` (`10.1039/b926434e`), **not** by `Sebilleau2018` Ch. 1 (real-crystal scattering basics; thermal disorder is Ch. 21 by Ebert et al. or Ch. 7 by Benfatto et al. in `Sebilleau 2018.pdf`; `MAJOR-3`). | `WRONG_CHAPTER` | `lit-auditor` |
| `L-008` | Non-self-consistent Mattheiss overlapping-atom potential & uniform complex interstitial baseline $V_0(E)$ (`Mattheiss1964,Sebilleau2018`). | `s1_intro.tex:7`, `s2_theory.tex:5,40` | `Mattheiss1964` (`10.1103/PhysRev.133.A1399`) verified; complex $V_0(E)$ and Mattheiss prescription in the 2018 book are in **Ch. 2 (`Natoli & Sébilleau`, pp. 53–55, `10.1007/978-3-319-73811-6_2`)**, not Hermitian Ch. 1 (`MAJOR-3`). | `WRONG_CHAPTER` | `lit-auditor` |
| `L-009` | Spherical averaging of neighbor tails via Löwdin's $\ell=0$ $\alpha$-expansion (`Lowdin1956`, Eq. 6). | `s1_intro.tex:7`, `s2_theory.tex:40-44` | `10.1080/00018735600101155` (*Adv. Phys.* **5**, 1–171, 1956) defines the general $\alpha_\ell$ expansion; matches `Natoli & Sébilleau 2018` Ch. 2 Eq. (2.72) p. 53–54 (`MINOR-3`: optionally add `Loucks1967`). | `VERIFIED` | `lit-auditor` |
| `L-010` | Relativistic Dirac–Fock–Slater atomic SCF ($Z=1\text{--}103$) with neutral, half-ionized Slater core-hole, or $(Z+1)$ screening. | `s2_theory.tex:40,56`, `supp.tex:161-175` | Missing primary citations for DFS atomic codes (`Desclaux1975`, `10.1016/0010-4655(75)90054-5`; `Ankudinov1996`, `10.1016/0010-4655(96)00097-5`), Slater $X\alpha$/transition state (`Slater1972`, `10.1016/S0065-3276(08)60541-9`), and Latter tail (`Latter1955`, `10.1103/PhysRev.99.510`) (`MAJOR-5`). | `UNCITED_PRIOR_ART` | `lit-auditor` |
| `L-011` | Norman electron-neutrality sphere-radius criterion $\int_0^{R_{\mathrm{Norm}}} \rho_{\mathrm{rad}}(r)\,\mathrm{d}r = Z$. | `s2_theory.tex:45,54`, `s4_validation.tex:75`, `supp.tex:183` | Named repeatedly without citing **J. G. Norman, Jr.**, *Mol. Phys.* **31** (1976) 1191–1198 (`10.1080/00268977600100921`) (`MAJOR-5`). | `UNCITED_METHOD` | `lit-auditor` |
| `L-012` | Interstitial $V_0(E)$ volume averaging and atomic overlap factor $\alpha_{\mathrm{at}}$ (`Zabinsky1995,Sebilleau2018`). | `s2_theory.tex:45,54` | `Zabinsky1995` (`10.1103/PhysRevB.52.2995`) supports `FOLP` ($\alpha_{\mathrm{at}}$) and $V_{\mathrm{int}}$, **not** empty-sphere overlap $\alpha_{\mathrm{ES}}$ (`MINOR-5`); book derivation is Ch. 2 Eqs. (2.76)–(2.77), pp. 54–55 (`NatoliSebilleau2018`, `MAJOR-3`). | `PARTIAL` | `lit-auditor` |
| `L-013` | Lippmann–Schwinger $(\mathbf{T}, \mathbf{G}_0)$ separation, real-space KKR propagator Eq. (2), SPO Eq. (3), and PED bilinear cross section Eq. (4) (`Rehr2000,Sebilleau2018`). | `s2_theory.tex:10-28` | Verified against `Rehr2000` (`10.1103/RevModPhys.72.621`) and `Sebilleau 2018.pdf` Ch. 1 Eqs. (1.82), (1.86), (1.95) & Ch. 2 Eqs. (2.35), (2.42), (2.44). | `VERIFIED` | `lit-auditor` |
| `L-014` | Introducing $Z=0$ empty spheres in diamond or zincblende tetrahedral/octahedral voids (`Andersen1975`). | `s1_intro.tex:7`, `s2_theory.tex:54`, `s3_architecture.tex:55`, `supp.tex:237` | `Andersen1975` (`10.1103/PhysRevB.12.3060`) introduces linear LAPW/LMTO-ASA methods, **not** open-semiconductor $Z=0$ empty spheres; must cite `Keller1971` (`10.1088/0022-3719/4/5/003`), `Jarlborg1979` (`10.1016/0375-9601(79)90161-5`), and `Glotzel1980` (`10.1016/0038-1098(80)90920-5`) (`MAJOR-2`). | `MISATTRIBUTED` | `lit-auditor` |
| `L-015` | Real momentum-dependent Dirac–Hara exchange (`Hara1967`). | `s2_theory.tex:60` | Verified: S. Hara, *J. Phys. Soc. Jpn.* **22** (1967) 710–718 (`10.1143/JPSJ.22.710`); clarify that `"complex optical Dirac--Hara"` adds $\mathrm{Im}\,\Sigma_{\mathrm{HL}}$ (`MINOR-5`). | `VERIFIED` | `lit-auditor` |
| `L-016` | Complex single-plasmon-pole GW self-energy of Hedin & Lundqvist extended locally to atomic phase shifts (`Hedin1969,Lee1977,MustreDeLeon1991`). | `s1_intro.tex:7`, `s2_theory.tex:58-62` | Verified: `10.1016/S0081-1947(08)60615-3` (excited-state 1969 review!), `10.1103/PhysRevB.15.2862`, `10.1103/PhysRevB.44.4146` (recommend also citing `Natoli2003`, `10.1107/S0909049502017247` Appendix B; `MINOR-4`). | `VERIFIED` | `lit-auditor` |
| `L-017` | Single-plasmon-pole HL underestimates multi-channel semi-core/$3d^{10}$ losses relative to empirical TPP-2M (`Tanuma1994`) and many-pole models (`Kas2007`). | `s2_theory.tex:63`, `s4_validation.tex:71`, `s6_concl.tex:7` | `Kas2007` (`10.1103/PhysRevB.76.195116`) verified (see also `Natoli & Sébilleau 2018` Ch. 2 §2.4.2 p. 57). `Tanuma1994` gives TPP-2M formula on 14 organics; Cu 11-electron data requires `Tanuma1991a` & `Tanuma2011` (`MAJOR-1`). | `PARTIAL` | `lit-auditor` |
| `L-018` | Closed-loop XAS probes effective radius $\sim \lambda(E)$ whereas open-path PED interference probes $\sim 2\lambda(E)$ (`Sebilleau2018`). | `s2_theory.tex:65` | Derived in `Sebilleau 2018.pdf` **Ch. 2 (`Natoli & Sébilleau`, §2.3.3.1, p. 52)**, **NOT** in Ch. 1 (`Sebilleau2018` in `refs.bib` is Ch. 1 only; `MAJOR-3`). | `WRONG_CHAPTER` | `lit-auditor` |
| `L-019` | Exact first-order $2\times 2$ coupled radial Dirac ODE Eq. (9) (`Salvat2019`) and Koelling–Harmon scalar-relativistic limit (`Koelling1977`). | `s2_theory.tex:67-76`, `supp.tex:48-55` | `Salvat2019` (`10.1016/j.cpc.2019.02.011`) and `Koelling1977` (`10.1088/0022-3719/10/16/019`) verified for Eq. (9) and SR limit (also cite `Salvat1995`, `10.1016/0010-4655(95)00039-I`). | `VERIFIED` | `lit-auditor` |
| `L-020` | Anderson / Pulay DIIS potential mixing in $rV(r)$ space reducing atomic SCF from $\sim 60$ to $13\text{--}14$ iterations. | `abstract.tex:1`, `s3_architecture.tex:31`, `supp.tex:170` | Named explicitly without citing **D. G. Anderson (1965)** (`10.1145/321296.321305`) or **P. Pulay (1980)** (`10.1016/0009-2614(80)80396-4`) (`MAJOR-5`). | `UNCITED_METHOD` | `lit-auditor` |
| `L-021` | Stacked `OpenBLAS` `cblas_dgemm` CPU and `CUDA` / `cuBLAS` GPU execution. | `abstract.tex:1`, `s3_architecture.tex:31-35`, `s5_perf.tex:5` | Neither `OpenBLAS` (`ZhangOpenBLAS2012`, `10.1109/ICPADS.2012.97`) nor `CUDA` (`Nickolls2008`, `10.1145/1365490.1365500`) nor prior GPU KKR (`Eisenbach2017`, `10.1016/j.cpc.2016.07.013`) is cited (`CRITICAL-7`, `MAJOR-6`). | `UNCITED_SOFTWARE` | `lit-auditor` |
| `L-022` | Gaussian-process surrogate with Expected Improvement (GP-EI) Bayesian optimization (`Jones1998`). | `s1_intro.tex:7`, `s3_architecture.tex:55`, `supp.tex:248` | Verified: D. R. Jones, M. Schonlau, W. J. Welch, *J. Global Optim.* **13** (1998) 455–492 (`10.1023/A:1008306431147`), exact EGO Expected Improvement formula. | `VERIFIED` | `lit-auditor` |
| `L-023` | Automated Voronoi empty-sphere candidate generation presented without prior LMTO-ASA Voronoi empty-sphere attribution. | `s3_architecture.tex:55`, `supp.tex:239-240` | Automated interstitial/Voronoi empty-sphere placement has been standard in Stuttgart `TB-LMTO-ASA` (`Jepsen & Andersen`) since the 1990s (`MAJOR-2`, `CRITICAL-7`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-024` | Native integration with Atomic Simulation Environment (`ASE`) structures and file formats (`Larsen2017`). | `s1_intro.tex:7`, `s3_architecture.tex:46,57`, `supp.tex:408` | Verified (`10.1088/1361-648X/aa680e`); fix Nordic middle-name comma bug in `refs.bib:246` (`MINOR-1`). | `VERIFIED_WITH_FORMAT_FIX` | `lit-auditor` |
| `L-025` | Compressed `NeXus`-style (`NXroot`/`NXentry`) `HDF5` archive export (`taris.io.hdf5`). | `s3_architecture.tex:49,59`, `supp.tex:403` | Neither `HDF5` (`Folk2011`, `10.1145/1966895.1966900`) nor `NeXus` (`Konnecke2015`, `10.1107/S1600576714027575`) is cited (`MAJOR-6`). | `UNCITED_STANDARD` | `lit-auditor` |
| `L-026` | `NOMAD` Metainfo YAML schema, `MatchingParser`, `NOMAD Oasis`, and REST API v1 upload (`taris.io.nomad`). | `abstract.tex:1`, `main.tex:73`, `s3_architecture.tex:49,59`, `supp.tex:403,414` | Zero citation to `NOMAD` (`Draxl2019`, `10.1088/2515-7639/ab13bb`; `Scheidgen2023`, `10.21105/joss.05388`) (`CRITICAL-5`). | `UNCITED_PLATFORM` | `lit-auditor` |
| `L-027` | 55 $\mathrm{SO}(3)$-invariant ML features incorporating Steinhardt $q_4, q_6$ bond-orientational order parameters (`taris.descriptors`). | `s3_architecture.tex:59`, `supp.tex:404,425` | Zero citation to **Steinhardt, Nelson, and Ronchetti (1983)** (`10.1103/PhysRevB.28.784`) (`MAJOR-5`). | `UNCITED_METHOD` | `lit-auditor` |
| `L-028` | Optional interactive `Textual` terminal workbench (`taris tui`). | `s3_architecture.tex:61`, `supp.tex:406,453` | Uncited (`McGuganTextual`, `https://github.com/Textualize/textual`; no journal DOI exists; `MAJOR-6`). | `UNCITED_SOFTWARE` | `lit-auditor` |
| `L-029` | Hydrogenic $K$-shell photoionization dipole amplitude matches Stobbe's closed-form formula (`Stobbe1930`). | `s4_validation.tex:14`, `supp.tex:266,531` | Formula verified; page range in `refs.bib:233` & `supp.tex:531` is wrong (`661--691` instead of `661--715`, `10.1002/andp.19303990604`; `MAJOR-4`). | `PAGE_ERROR` | `lit-auditor` |
| `L-030` | Controlled single-site substitution protocol holding MS cluster propagators fixed (`Chen1998`) and scoring via Pendry $R_P$ (`Pendry1980`). | `s4_validation.tex:18` | Verified: `10.1103/PhysRevB.58.13121` and `10.1088/0022-3719/13/5/024`. | `VERIFIED` | `lit-auditor` |
| `L-031` | Experimental $\mathrm{Cu}(111)\;3p$ ARPEFS $\chi(k)$ across $k = 5.3\text{--}11.9\;\text{\AA}^{-1}$ attributed to `\cite{Despont2006,Chen1998}`. | `s4_validation.tex:31,36` | **FALSE (`CRITICAL-2`):** Data is `mscd/expdata/excupk01.txt` (Tony Huff, LBL, 1995, 80 K), published in **Huff et al. (1997)** (`10.1103/PhysRevB.56.1540`); `Despont2006` (`10.1016/j.susc.2005.10.038`) is fixed-KE angular XPD. | `FALSE_PROVENANCE` | `lit-auditor` |
| `L-032` | TPP-2M correlation target for copper with $E_p = 35.9\;\mathrm{eV}, N_v = 11, E \ge 50\;\mathrm{eV}$ attributed solely to `\cite{Tanuma1994}`. | `s4_validation.tex:67,71`, `python/taris/imfp.py:13` | `Tanuma1994` (`10.1002/sia.740210302`) introduces TPP-2M on **14 organic compounds**; elemental Cu ($N_v=11, \rho=8.96, M=63.546 \implies E_p=35.92\;\mathrm{eV}$) comes from `Tanuma1991a` (`10.1002/sia.740171304`) and `Tanuma2011` (`10.1002/sia.3522`) (`MAJOR-1`). | `INCOMPLETE_CITATION` | `lit-auditor` |
| `L-033` | Copper $1s$ single-site backscattering amplitude $|f(\pi, E)|$ and Norman radii compared against `FEFF6L` (`potph`) (`Zabinsky1995`). | `s4_validation.tex:67,75`, `Table 2` | Verified (`10.1103/PhysRevB.52.2995`); add `Norman1976` (`10.1080/00268977600100921`) for Norman radii. | `VERIFIED` | `lit-auditor` |
| `L-034` | Experimental zincblende $\mathrm{GaAs}$ As $K$-edge XANES (`XASLIB #32`) used in Fig. 5c, Sec. 4.4, and SI Table S4 / Fig. S8. | `s4_validation.tex:80-83`, `supp.tex:367,393` | Verified in `benchmarks/expdata_open/gaas_As_K_xaslib32.xdi` (`SSRL 4-1`, `1997-01-19`), **uncited** in `refs.bib` & `supp.tex` (`CRITICAL-3`; add `XASLIB`). | `UNCITED_DATA` | `lit-auditor` |
| `L-035` | Experimental zincblende $\mathrm{ZnS}$ sphalerite Zn $K$-edge XANES (`XASLIB #265`) used in Fig. 5c, Sec. 4.4, and SI Table S4 / Fig. S8. | `s4_validation.tex:80,83`, `supp.tex:368,393` | Verified in `benchmarks/expdata_open/zns_Zn_K_xaslib265.xdi` (`APS 13-BM-D`, `2006-12-17`), **uncited** (`CRITICAL-3`; add `XASLIB`). | `UNCITED_DATA` | `lit-auditor` |
| `L-036` | Experimental diamond $\mathrm{C}$ $K$-edge EELS (`EELSDB #21541`, `C_C_K_V_Serin_17`) used in Sec. 4.4 and SI Table S4 / Fig. S8. | `s4_validation.tex:84`, `supp.tex:365,393` | Verified in `benchmarks/expdata_open/diamond_C_K_eelsdb21541.msa`, **uncited** (`CRITICAL-3`; must cite `Ewels2016`, `10.1017/S1431927616000179`, and name `EELSDB #21541` in main text). | `UNCITED_DATA` | `lit-auditor` |
| `L-037` | Experimental diamond $\mathrm{Si}$ $K$-edge EELS (`EELSDB #22050`, `HL_ Si`, 200 kV) used in Sec. 4.4 and SI Table S4 / Fig. S8. | `s4_validation.tex:84`, `supp.tex:366,393` | Verified in `benchmarks/expdata_open/si_Si_K_eelsdb22050.msa`, **uncited** (`CRITICAL-3`; must cite `Ewels2016`, `10.1017/S1431927616000179`, and name `EELSDB #22050` in main text). | `UNCITED_DATA` | `lit-auditor` |
| `L-038` | Experimental $c(2\times 2)\mathrm{S}/\mathrm{Ni}(001)\;1s$ ARPEFS (`exsnisk1.txt`, 300 K) scored in SI Table S4 & SI Fig. S6c. | `supp.tex:369,378` | Verified in `mscd/expdata/exsnisk1.txt` (Tony Huff, LBL, 1995), **completely uncited** (`CRITICAL-3`; must cite `Barton1986`, `10.1103/PhysRevB.34.3807`, `Huff1994`, `10.1021/j100088a016`, and `Chen1998`). | `UNCITED_DATA` | `lit-auditor` |
| `L-039` | Open-lattice diamond/Si/GaAs/ZnS XANES/EELS muffin-tin study omits full-potential / finite-difference XANES peer codes. | `s4_validation.tex:77-84`, `s6_concl.tex:7` | Missing `FDMNES` (`Joly2001`, `10.1103/PhysRevB.63.125120`; `Bunau2009`, `10.1088/0953-8984/21/34/345501`) and `FPMS` (`Hatada2010`, `10.1088/0953-8984/22/18/185501`) (`MAJOR-6`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-040` | Direct wall-clock speed comparison against unmodified `FEFF10` (`COREHOLE FSR`, Seq / MPI-4 / MPI-8). | `s5_perf.tex:20,25`, `Table 3`, `Fig. 7`, `supp.tex:486` | **Zero citation** to `FEFF10` (`Kas2021`, *J. Synchrotron Radiat.* **28**, 1801–1810, 2021, `10.1107/S1600577521008614`; `CRITICAL-4`). | `UNCITED_PEER_CODE` | `lit-auditor` |
| `L-041` | Claim that Taris outperforms unmodified upstream single-site generators by "two to three orders of magnitude". | `s6_concl.tex:5`, `cover_letter.txt:13` | True vs disk/SCF-unmemoized `PHAGEN` (`24.5 s`) and `FEFF10` (`5.73 s`), **false** vs unmodified 2-prototype `FEFF6L potph` (`39 ms` in `numbers.tex:355` vs Taris OMP `30 ms` / Taris GPU `62 ms` on ordered Cu; Section 4 `N-5`). | `OVERSTATED_CLAIM` | `lit-auditor` |
| `L-042` | Future extensions to self-consistent DFT potentials and non-spherical $t_{LL'}$ scattering matrices. | `s6_concl.tex:7` | Should cite existing `ES2MS` (`Xu2016`), `FPMS` (`Hatada2010`), `FDMNES` (`Bunau2009`), and `SPR-KKR` (`Ebert2011`) where these already operate (`CRITICAL-7`, `MAJOR-6`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-043` | `supp.tex` bibliography build & cross-reference integrity. | `supp.tex:530-539`, `supp.blg:4-5` | Manual 4-entry `thebibliography` causes 2 `bibtex supp` errors, duplicates `Stobbe1930` `661--691` typo, and omits 10+ SI citations (`MINOR-2`). | `BUILD_DEFECT` | `lit-auditor` |
| `L-044` | `references/related_articles/README.md` cites ground-state `Hedin1971` (*J. Phys. C* **4**, 2064) instead of excited-state `Hedin1969`. | `references/related_articles/README.md:15` | Internal dossier drift (`main.tex`/`refs.bib` rightly uses `Hedin1969`; update dossier to `Hedin1969` + `Natoli2003`; `MINOR-4`). | `DOSSIER_DRIFT` | `lit-auditor` |
| `L-045` | `SPR-KKR` fully relativistic $4\times 4$ Dirac KKR spectroscopy prior art. | `s1_intro.tex:3-7`, `s2_theory.tex:67` | Omitted from relativistic MST survey (`Ebert2011`, `10.1088/0034-4885/74/9/096501`; `MAJOR-6`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-046` | `AiiDA-KKR` / `JuKKR` high-throughput FAIR KKR + Voronoi workflow prior art. | `s1_intro.tex:7`, `s3_architecture.tex:57-59` | Omitted from high-throughput/FAIR MST workflow positioning (`Russmann2021`, `10.1038/s41524-020-00482-5`; `CRITICAL-7`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-047` | `CONTINUUM` foundational cluster MS XANES prior art. | `s1_intro.tex:3` | Omitted (`Natoli1980`, `10.1103/PhysRevA.22.1104`; `MAJOR-6`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-048` | `PMSCO` Python decoupled `PHAGEN`+`EDAC` global optimization workflow prior art. | `s1_intro.tex:5,7`, `s3_architecture.tex:25,55` | Omitted (`Muntwiler2017`, `10.1107/S1600577516018646`; `CRITICAL-7`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-049` | `LSMS-3` GPU-accelerated real-space multiple-scattering KKR prior art in CPC. | `s1_intro.tex:7`, `s3_architecture.tex:27`, `s5_perf.tex:3` | Omitted (`Eisenbach2017`, *CPC* **211**, 2–7, `10.1016/j.cpc.2016.07.013`; `CRITICAL-7`). | `MISSING_PRIOR_ART` | `lit-auditor` |
| `L-050` | Inorganic oxide (`MgO`, `TiO2`, `SiO2`) TPP-2M parameters bundled in `python/taris/imfp.py:27-29`. | `python/taris/imfp.py:27-29`, `s2_theory.tex:63` | Requires `Tanuma1991b` (Paper III, 15 inorganic compounds, `10.1002/sia.740171305`) alongside `Tanuma1994` (`MAJOR-1`). | `INCOMPLETE_CITATION` | `lit-auditor` |
