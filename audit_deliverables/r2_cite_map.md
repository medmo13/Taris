# Round 2 Citation Swap & Insertion Map — `r2_refs_verified.bib`

- **Prepared by:** `lit-auditor`
- **Companion BibTeX file:** `audit_deliverables/r2_refs_verified.bib` (66 verified entries; ready to copy straight over `paper/pub1_cpc/refs.bib`)
- **Build note for `supp.tex`:** Replace the manual 4-item `\begin{thebibliography}{4}...\end{thebibliography}` at the bottom of `supp.tex` (`supp.tex:530-539`) with `\bibliographystyle{elsarticle-num}\bibliography{refs}`. That eliminates the 2 `bibtex supp` errors in `supp.blg`, deduplicates `Stobbe1930`, and resolves all SI `\cite{...}` keys automatically.

---

## 1. Mandatory In-Place Metadata Fixes (Automatic Upon Replacing `refs.bib`)

| Existing Key | Bug Fixed in `r2_refs_verified.bib` | Action Needed in `.tex` |
| :--- | :--- | :--- |
| `Sebilleau2006` | Replaced hallucinated title (*"Theory of electron spectroscopies in solids"*) and copied 2011 authors with real IOP metadata: D. Sébilleau, R. Gunnella, Z.-Y. Wu, S. Di Matteo, C. R. Natoli, *"Multiple-scattering approach with complex potential in the interpretation of electron and photon spectroscopies"*, *JPCM* **18** (2006) R175–R230 (`10.1088/0953-8984/18/9/R01`). | None (same key `Sebilleau2006`). |
| `Stobbe1930` | Fixed ending page from `661--691` to `661--715` (*Ann. Phys.* **399** (1930) 661–715, `10.1002/andp.19303990604`). | Remove duplicate hardcoded `\bibitem{Stobbe1930}` in `supp.tex:531` by switching `supp.tex` to `\bibliography{refs}`. |
| `Larsen2017` | Moved Danish/Nordic middle names (`Hjorth`, `Jørgen`, `Bjerre`, `Leonhard`, `Bergmann`) after surname comma so `elsarticle-num.bst` formats `A. H. Larsen, J. J. Mortensen, ...` properly. | None (same key `Larsen2017`). |
| `Hedin1969` | Matched printed author initial `S. Lundqvist` (`Lundqvist, S.`) on the 1969 *Solid State Phys.* **23**, 1–181 review. | None (same key `Hedin1969`). |

> **Important Note on `Huff1997` vs `r1_hostile_review.md:95`:** Note that `r1_hostile_review.md:95` casually mentioned `Phys. Rev. B 55 (1997) 10830` — do **NOT** use `PRB 55, 10830` (that paper is $c(2\times 2)\mathrm{P}/\mathrm{Fe}(100)$!). The exact paper for `excupk01.txt` ($\mathrm{Cu}(111)\;3p$ ARPEFS at $80\;\mathrm{K}$) is **`Huff1997`** in `r2_refs_verified.bib`: **W. R. A. Huff, Y. Chen, S. A. Kellar, E. J. Moler, Z. Hussain, D. A. Shirley, and C. S. Fadley**, *"Angle-resolved photoemission extended fine structure of the Ni $3p$, Cu $3s$, and Cu $3p$ core levels of the respective clean (111) surfaces"*, *Phys. Rev. B* **56** (1997) 1540–1550 (`doi:10.1103/PhysRevB.56.1540`). (`Despont2006` has been removed from `r2_refs_verified.bib` so no stale `\cite{Despont2006}` can compile silently.)

---

## 2. Exact File-by-File Citation Swap & Addition Table

### A. `s1_intro.tex`

| Line | Current Text / Citation | Replacement Citation / Context Update |
| :- | :--- | :--- |
| `3` | `free-electron Korringa--Kohn--Rostoker (KKR) propagator matrix $\mat{G}_0(E)$ ...~\cite{Sebilleau2006,Sebilleau2018}` | `\cite{Korringa1947,KohnRostoker1954,Sebilleau2006,Sebilleau2018}` (adds foundational KKR citations per `TH-MAJ-11`) |
| `3` | `steady advances in cluster multiple-scattering algorithms~\cite{Rehr1990,GarciaDeAbajo2001,Sebilleau2011}` | `\cite{Natoli1980,Rehr1990,GarciaDeAbajo2001,Joly2001,Hatada2010,Sebilleau2011,Ebert2011,Kas2021}` (covers `CONTINUUM`, `FDMNES`, `FPMS`, `SPR-KKR`, `FEFF10`) |
| `5` | `exchange fixed-column text files ...~\cite{Zabinsky1995,Sebilleau2011}` | Acknowledge prior decoupled/workflow interfaces: cite `\cite{Xu2016,Muntwiler2017,Russmann2021}` (`ES2MS`, `PMSCO`, `AiiDA-KKR`) alongside `\cite{Zabinsky1995,Sebilleau2011}` |
| `5` | `second-order Numerov or Wood--Boring equations, where numerical radial derivatives ...~\cite{Koelling1977,Salvat2019}` | **SWAP** `\cite{Koelling1977,Salvat2019}` $\to$ `\cite{Wood1978,NatoliSebilleau2018}` (Wood & Boring 1978 is the 2nd-order derivative-laden equation; `Koelling1977` was backwards!) and cite `\cite{HermanSkillman1963,Desclaux1975,Ankudinov1996,Salvat1995}` when contrasting legacy 441-pt Herman–Skillman meshes with logarithmic radial solvers |
| `5` | `thermally disordered ensembles, amorphous interfaces, and dilute defect structures abandon crystalline point-group symmetry~\cite{Rehr2010,Sebilleau2018}` | **SWAP** `\cite{Rehr2010,Sebilleau2018}` $\to$ `\cite{Rehr2010,Eisenbach2017,Ebert2018Ch21}` (Ch. 21 covers thermal disorder, and `Eisenbach2017` `LSMS-3` covers multi-site disordered GPU KKR) |
| `7` | `Mattheiss--L\"owdin cluster overlap~\cite{Mattheiss1964,Lowdin1956}` | `\cite{Lowdin1956,Mattheiss1964,Loucks1967,NatoliSebilleau2018}` |
| `7` | `complex plasmon-pole and empirical optical self-energies~\cite{Hedin1969,Lee1977,MustreDeLeon1991,Tanuma1994}` | **SWAP** $\to$ `\cite{Hedin1969,Lee1977,MustreDeLeon1991,Natoli2003,Tanuma1991a,Tanuma1994,Tanuma2011}` |
| `7` | `exact first-order $2\times 2$ coupled radial Dirac system~\cite{Salvat2019}` | `\cite{Salvat1995,Salvat2019}` |
| `7` | `automated Voronoi/Bayesian empty-sphere placement for open lattices~\cite{Andersen1975,Jones1998}` | **SWAP** $\to$ `\cite{Keller1971,Andersen1975,Jarlborg1979,Glotzel1980,Jones1998}` |
| `7` | `FAIR HDF5/NOMAD machine-learning descriptor export` | Append `\cite{Folk2011,Draxl2019,Scheidgen2023}` |

### B. `s2_theory.tex`

| Line | Current Text / Citation | Replacement Citation |
| :- | :--- | :--- |
| `5` | `uniform complex interstitial baseline $\Vzero(E)$~\cite{Mattheiss1964,Sebilleau2018}` | **SWAP** $\to$ `\cite{Mattheiss1964,NatoliSebilleau2018}` (Ch. 2 covers complex $V_0$; Ch. 1 is Hermitian) |
| `10` | `free-electron KKR structure matrix $\mat{G}_0(E)$~\cite{Rehr2000,Sebilleau2018}` | `\cite{Korringa1947,KohnRostoker1954,FaulknerStocks1980,Rehr2000,Sebilleau2018}` |
| `40` | `non-self-consistent Mattheiss overlapping-atom prescription~\cite{Mattheiss1964,Sebilleau2018} ... half-ionized Slater core-hole ... Dirac--Fock--Slater approximation` | **SWAP/ADD** $\to$ `Mattheiss prescription~\cite{Mattheiss1964,NatoliSebilleau2018}`, `Slater core-hole~\cite{Slater1972}`, `Dirac--Fock--Slater approximation~\cite{Desclaux1975,Ankudinov1996}` |
| `45` | `Norman electron-neutrality criterion ... interstitial potential $\Vzero(E)$ ...~\cite{Zabinsky1995,Sebilleau2018}` | Add `\cite{Norman1976}` on Norman criterion (when referencing Norman radii) and **SWAP** `Sebilleau2018` $\to$ `\cite{Zabinsky1995,NatoliSebilleau2018}` |
| `54` | `scaled by independent overlap factors $\alpha_{\mathrm{at}}$ (atomic spheres) and $\alpha_{\mathrm{ES}}$ (interstitial spheres)~\cite{Zabinsky1995}` | Move `\cite{Norman1976,Zabinsky1995}` immediately after `(atomic spheres)` so $\alpha_{\mathrm{ES}}$ is not falsely attributed to `FEFF6` |
| `54` | `zero-nuclear-charge ($Z=0$) empty spheres~\cite{Andersen1975}` | **SWAP** $\to$ `\cite{Keller1971,Andersen1975,Jarlborg1979,Glotzel1980}` |
| `56` | `Slater transition state ($q_{\mathrm{ch}}=0.5$)` | Add `\cite{Slater1972}` |
| `60` | `real Slater $X\alpha$ exchange, real momentum-dependent Dirac--Hara exchange~\cite{Hara1967}, ... Hedin and Lundqvist~\cite{Hedin1969,Lee1977}` | Add `\cite{Slater1972}` after `Slater $X\alpha$ exchange` and `\cite{Hedin1969,Lee1977,Natoli2003}` on Hedin–Lundqvist |
| `63` | `empirical optical-loss parameterizations such as TPP-2M~\cite{Tanuma1994}` | **SWAP** $\to$ `\cite{Tanuma1991a,Tanuma1991b,Tanuma1994,Tanuma2011}` |
| `65` | `closed-loop X-ray absorption paths probe an effective radius $\sim \lambda(E)$, whereas elastic photoelectron diffraction interference samples open exit paths extending to $\sim 2\lambda(E)$~\cite{Sebilleau2018}` | **SWAP** `\cite{Sebilleau2018}` $\to$ `\cite{NatoliSebilleau2018}` (derived in Ch. 2 §2.3.3.1, p. 52) |
| `67` | `second-order Schr\"odinger-like equation requiring numerical first and second radial derivatives of $V_{\mathrm{eff}}(r;E)$~\cite{Koelling1977}, we integrate the exact first-order coupled radial matrix system directly~\cite{Salvat2019}` | **SWAP** `\cite{Koelling1977}` $\to$ `\cite{Wood1978}` and `\cite{Salvat2019}` $\to$ `\cite{Salvat1995,Salvat2019}` (`Koelling1977` stays at line 76 for the scalar-relativistic limit!) |
| `78` | `standard KKR convention` ($t_\kappa^{\mathrm{KKR}} = -t_\kappa / k$) | Add `\cite{FaulknerStocks1980,Sebilleau2018}` |

### C. `s3_architecture.tex`

| Line | Current Text / Citation | Replacement Citation |
| :- | :--- | :--- |
| `5` | `441-point Herman--Skillman grids` | Add `\cite{HermanSkillman1963}` |
| `25` | `NumPy memory views, and a handle-owned CUDA ...` | Add `NumPy~\cite{Harris2020}` and `CUDA~\cite{Nickolls2008}` |
| `31` | `Anderson/Pulay DIIS potential mixing ... OpenBLAS` | Add `Anderson/Pulay DIIS~\cite{Anderson1965,Pulay1980}` and `OpenBLAS~\cite{ZhangOpenBLAS2012}` |
| `55` | `zero-nuclear-charge ($Z=0$) empty spheres~\cite{Andersen1975}. A Gaussian-process surrogate with Expected Improvement Bayesian optimization~\cite{Jones1998}` | **SWAP** `\cite{Andersen1975}` $\to$ `\cite{Keller1971,Jarlborg1979,Glotzel1980}` and add `SciPy~\cite{Virtanen2020}` if referencing optional SciPy GP/ConvexHull backend |
| `59` | `NOMAD Metainfo schema, parser, packager, and REST API v1 uploader ... compressed NeXus-style .h5 archives ... 55 on-the-fly SO(3)-invariant ML descriptors` | Add `NOMAD~\cite{Draxl2019,Scheidgen2023}`, `NeXus/HDF5~\cite{Folk2011,Konnecke2015}`, and `Steinhardt descriptors~\cite{Steinhardt1983}` |
| `61` | `optional Textual terminal workbench` | Add `\cite{McGuganTextual}` |

### D. `s4_validation.tex`

| Line | Current Text / Citation | Replacement Citation |
| :- | :--- | :--- |
| `27` | `legacy 441-point Herman--Skillman grid` | Add `\cite{HermanSkillman1963}` |
| `31` | `reproduces experimental path-length oscillations~\cite{Despont2006,Chen1998} across $k = 5.3\text{--}11.9\;\text{\AA}^{-1}$` | **SWAP** `\cite{Despont2006,Chen1998}` $\to$ `\cite{Huff1997,Chen1998}` |
| `36` | `Fig. 3(c) caption: comparing experiment~\cite{Despont2006,Chen1998}` | **SWAP** `\cite{Despont2006,Chen1998}` $\to$ `\cite{Huff1997,Chen1998}` |
| `67` | `Fig. 4(c) caption: TPP-2M correlation target~\cite{Tanuma1994} ($E_p = 35.9\;\mathrm{eV}$, $N_v=11$, $E \ge 50\;\mathrm{eV}$)` | **SWAP** `\cite{Tanuma1994}` $\to$ `\cite{Tanuma1991a,Tanuma1994,Tanuma2011}` |
| `71` | `11-electron TPP-2M curve~\cite{Hedin1969,Kas2007}` | `\cite{Hedin1969,Tanuma1991a,Kas2007,Tanuma2011}` |
| `75` | `Norman radii ... track \FEFF{}6L~\cite{Zabinsky1995}` | Add `\cite{Norman1976}` when discussing Norman radii |
| `77-84` | `Open-lattice empty-sphere optimization and experimental XANES/EELS validation` (`XASLIB #32`, `XASLIB #265`, `Si K-edge EELS`, `diamond C`) | Add `\cite{Joly2001,Bunau2009,Hatada2010}` for open-lattice XANES/full-potential context; add `\cite{XASLIB}` on `XASLIB #32` and `XASLIB #265` (`Fig. 5c` caption & prose); explicitly name `EELSDB #22050` (Si) and `EELSDB #21541` (diamond C) in prose and cite `\cite{Ewels2016}`! |

### E. `s5_perf.tex` & `s6_concl.tex`

| File:Line | Current Text / Citation | Replacement Citation |
| :- | :--- | :--- |
| `s5_perf.tex:20` | `\FEFF{}6L (\code{potph} and full EXAFS), and \FEFF{}10` | Add `\FEFF{}6L~\cite{Zabinsky1995}` and **`\FEFF{}10~\cite{Kas2021}`** |
| `s5_perf.tex:25` | `Fig. 7 caption: \FEFF{}10 ... \FEFF{}6L` | Add `\FEFF{}10~\cite{Kas2021}` and `\FEFF{}6L~\cite{Zabinsky1995}` |
| `s6_concl.tex:5` | `outperforms unmodified PHAGEN and FEFF10 ...` | Cite `\cite{Sebilleau2011,Kas2021}` (and qualify against `FEFF6L potph`~\cite{Zabinsky1995} per Round-1 findings) |
| `s6_concl.tex:7` | `self-consistent DFT potentials, many-pole GW self-energies~\cite{Kas2007}, and non-spherical $t_{LL'}$ extensions` | Add `self-consistent DFT potentials~\cite{Bunau2009,Xu2016}`, `many-pole GW self-energies~\cite{Kas2007}`, and `non-spherical $t_{LL'}$ extensions~\cite{Hatada2010,Ebert2011}` |

### F. `supp.tex`

| Line(s) | Item in `supp.tex` | Citation(s) to Insert |
| :- | :--- | :--- |
| `73` | Table S1 `441-pt HS + spline` / `Log mesh (Salvat)` | `\cite{HermanSkillman1963}` / `\cite{Salvat1995,Salvat2019}` |
| `163, 169` | Algorithm 1 `Latter--Thomas--Fermi trial potential` & `Latter tail clamp` | `\cite{Latter1955}` |
| `170` | Algorithm 1 `Anderson / Pulay DIIS mixing` | `\cite{Anderson1965,Pulay1980}` |
| `181` | Algorithm 2 `OpenBLAS` / `cuBLAS` | `\cite{ZhangOpenBLAS2012,Nickolls2008}` |
| `237` | Algorithm 6 `Z=0 empty spheres~\cite{Andersen1975}` | **SWAP** $\to$ `\cite{Keller1971,Andersen1975,Jarlborg1979,Glotzel1980}` |
| `337` | Sec. S5 `experimental Cu(111) 3p ARPEFS` & `FEFF6L` | `\cite{Huff1997,Chen1998}` & `\cite{Zabinsky1995}` |
| `365-369, 378, 393` | Table S4, Fig. S6(c), Fig. S8: `EELSDB #21541/#22050`, `XASLIB #32/#265`, `Cu(111) 3p`, `c(2x2)S/Ni(001) 1s` | `EELSDB~\cite{Ewels2016}`, `XASLIB~\cite{XASLIB}`, `Cu(111)~\cite{Huff1997,Chen1998}`, `S/Ni(001)~\cite{Barton1986,Huff1994,Chen1998}` |
| `403-406` | Sec. S6 `NeXus-style HDF5`, `NOMAD Metainfo`, `Steinhardt q4, q6`, `Textual` | `HDF5/NeXus~\cite{Folk2011,Konnecke2015}`, `NOMAD~\cite{Draxl2019,Scheidgen2023}`, `Steinhardt~\cite{Steinhardt1983}`, `Textual~\cite{McGuganTextual}` |
| `486` | Sec. S7 `PHAGEN, EDAC, MSCD, FEFF6L, FEFF10` | `\cite{Sebilleau2011,GarciaDeAbajo2001,Chen1998,Zabinsky1995,Kas2021}` |
| `530-539` | Manual `\begin{thebibliography}{4}...\end{thebibliography}` | **REPLACE** with `\bibliographystyle{elsarticle-num}\bibliography{refs}` |
