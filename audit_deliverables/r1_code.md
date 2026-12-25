# Taris v0.1.7 — Round 1 Independent Code, Build, Sanitizer & Equation-to-Source Audit (`r1_code.md`)

- **Auditor:** `code-auditor`
- **Target Repository & Commit:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit` — branch `audit/cpc-v017-bulletproof`, tag `v0.1.7` (`b76773e7eb972931309d5a93eba38b46b6f66fc6`)
- **Manuscript Audited:** `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/paper/pub1_cpc/{main.tex,abstract.tex,s1_intro.tex,s2_theory.tex,s3_architecture.tex,s4_validation.tex,s5_perf.tex,s6_concl.tex,supp.tex,cover_letter.txt,highlights.txt}` + `README.md`, `CMakeLists.txt`, `pyproject.toml`, `LICENSE`
- **Upstream Reference Code Inspected:** `/home/mohammed/Desktop/REAL-WORK/phagen&msspec/standard/msspec_python3/src/msspec/{phagen/fortran/phagen_2.2_dp/phagen_scf_2.2_dp.f, spec/fortran/phd_se_noso_nosp_nosym/{do_main.f,phddif_se.f}}`
- **Audit Mode:** Strictly read-only on all tracked source/test/paper files; builds executed exclusively in `build/` (Release + CUDA) and `build_asan/` (CPU ASan+UBSan).
- **Summary Counts:** **9 `CRITICAL`**, **10 `MAJOR`**, **7 `MINOR`** findings; **48 Code Claim Ledger entries (`C-001`–`C-048`)**.

---

## 1. Build, Sanitizer & Test Execution Record

### 1.1 Toolchain & Hardware Environment
| Component | Exact Verified Version / Path |
| :--- | :--- |
| Host OS / Kernel | Linux (`Ubuntu 25.10`-class toolchain, x86_64) |
| C++ Compiler (`g++`) | `g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0` |
| CUDA Compiler (`nvcc`) | `Cuda compilation tools, release 12.4, V12.4.131` (`cuda_12.4.r12.4/compiler.34097967_0`, host compiler `/usr/bin/g++-13` GNU `13.4.0`) |
| Build System (`cmake`) | `cmake version 4.2.3` |
| BLAS / OpenMP | `/usr/lib/x86_64-linux-gnu/libopenblas.so`, OpenMP `4.5` (`-fopenmp`) |
| Python / Pytest | `Python 3.14.4`, `pytest-9.0.3` |
| GPU Device | `NVIDIA RTX A500 Laptop GPU` (Compute Capability `8.6` Ampere, `4 GiB` VRAM) |

### 1.2 Release + CUDA Build & CTest (`Taris_cpc_audit/build`)
- **Exact Command:**
  ```bash
  cd /home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit && \
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && \
  cmake --build build -j$(nproc) && \
  ctest --test-dir build --output-on-failure
  ```
- **Exit Code:** `0`
- **Compiler Warnings:** `0` (compiled with `-O3 -Wall -Wextra -Wpedantic` on C++20 and `-O3 --use_fast_math` on CUDA C++17 `CMAKE_CUDA_ARCHITECTURES="75;80;86;89;90"`).
- **CTest Output (`6/6` passed in `3.28 s`):**
  1. `taris_oracles` (`test_oracles`) — Passed (`0.38 s`)
  2. `taris_atomic` (`test_atomic`) — Passed (`0.08 s`)
  3. `taris_muffintin` (`test_muffintin`) — Passed (`0.21 s`)
  4. `taris_continuum` (`test_continuum`) — Passed (`0.22 s`)
  5. `taris_radial` (`test_radial_integrals`) — Passed (`0.14 s`)
  6. `taris_adversarial` (`test_adversarial_abi`) — Passed (`2.25 s`)

### 1.3 CPU ASan + UBSan Build & CTest (`Taris_cpc_audit/build_asan`)
- **Exact Command:**
  ```bash
  cd /home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit && \
  cmake -S . -B build_asan -DCMAKE_BUILD_TYPE=Debug -DTARIS_ENABLE_CUDA=OFF \
    -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -g" \
    -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined" \
    -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined" && \
  cmake --build build_asan -j$(nproc) && \
  ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
  UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 \
  ctest --test-dir build_asan --output-on-failure
  ```
- **Exit Code:** `0`
- **Compiler Warnings:** `0` (Note defect `MAJ-04`: `CMakeLists.txt:79` appends hardcoded `-O3` after `CMAKE_CXX_FLAGS`, overriding `-DCMAKE_BUILD_TYPE=Debug` optimization level).
- **CTest Output (`6/6` passed in `3.14 s` default / `4.10 s` with `detect_leaks=1`, zero ASan/LSan/UBSan errors across all 6 binaries).**

### 1.4 Python Test Suite Execution vs. Claimed `"109/109 Python tests passing"`
- **Run A — Exact Canonical Brief Command (`PYTHONPATH=python pytest -q`):**
  - **Exit Code:** `2` (**COLLECTION FAILURE**)
  - **Failure Output:** `ERROR collecting audit_deliverables/repro_r1/test_phagen_1call_fairness.py` -> `ModuleNotFoundError: No module named 'msspec'`.
  - **Cause:** `pyproject.toml` omits `[tool.pytest.ini_options] testpaths = ["tests"]`, so `pytest` crawls untracked subdirectories in the working tree.
- **Run B — Scoped Repository Tests (`PYTHONPATH=python pytest tests -q`):**
  - **Exit Code:** `1` (**FAILED** — **NOT `109/109 passing`**)
  - **Exact Result:** `1 failed, 107 passed, 1 skipped, 1 warning, 172 subtests passed in 171.75s (0:02:51)` (total `109` test items collected: `107` passed, `1` failed, `1` skipped):
    1. **FAILED (`tests/python/test_nomad.py:201`, `TestNomadSchemaAndParser::test_upload_to_nomad_mock_rest_api`):** `RuntimeError: NOMAD API HTTP 400 at http://127.0.0.1:<port>/api/v1/uploads?upload_name=Taris+Mock+Upload: Direct IP access is not allowed` because `python/taris/io/nomad.py:1025` uses default `urllib.request.urlopen`, routing `127.0.0.1` loopback traffic through the host HTTP proxy. Re-running with `NO_PROXY=127.0.0.1,localhost no_proxy=127.0.0.1,localhost PYTHONPATH=python pytest tests/python/test_nomad.py -q` gives `4 passed in 2.79s`.
    2. **SKIPPED (`tests/python/test_v011_analytical_oracles.py:121-125`, `TestTier0AnalyticalAndMMS::test_9_feff6l_cu_55atom_parity`):** Skips whenever `build/feff6l` or `/home/mohammed/Desktop/REAL-WORK/med_spec/spec_CODES/Feff6ldist/feff.inp` is absent. Because `CMakeLists.txt` does **not** compile `feff6l` into `build/` and `feff.inp` is an external absolute path on the author's machine, this test **always skips (`1 skipped`)** on every clean build.

---

## 2. Ranked Defect & Equation-vs-Code Audit (`CRITICAL` / `MAJOR` / `MINOR`)

### 2.1 `CRITICAL` Findings (9)

#### `CRIT-01` — Unimplemented / Fake "Norman Electron-Neutrality Criterion" (`mt_mode="norman"`) & Missing `"voronoi"` / `"custom"` Modes
- **Code Locations:** `src/core/muffintin.cpp:817-868`, `include/taris/taris.h:68-71`, `python/taris/config.py:20-35`, `python/taris/io/nomad.py:55`
- **Paper Claims Violated:** `paper/pub1_cpc/s2_theory.tex:48` (*"via the Norman electron-neutrality criterion [Norman 1974]"*), `s3_architecture.tex:54` Table 1 (*"Norman neutrality, touching, auto-overlap (AFOLP), custom/Voronoi"*), `s4_validation.tex:67` (*"independent Taris Norman radii ($1.2763\;\text{\AA}$) track FEFF6L ($1.275\;\text{\AA}$)"*), `supp.tex:125` Algorithm 2 line 6 (*"Determine $\Rmt^{(p)}$ via Norman neutrality ($\int_0^{\Rmt^{(p)}} \rho_{\mathrm{rad},p}(r)\,\dd r = Z_p$) or scaled touching radii"*).
- **Evidence:**
  1. Searching the entire C++, CUDA, and Python codebase confirms **zero Norman charge-neutrality radius solver exists anywhere in Taris**.
  2. In `src/core/muffintin.cpp:854-863`, `mt_mode == 0` (`TARIS_MT_NORMAN`, `"norman"`) executes:
     ```cpp
     const double r_touch = 0.5 * real_nn_dist[i];
     if (mt_mode == 1) { r_mt_site[i] = r_touch; }
     else { r_mt_site[i] = r_touch * (1.0 + ov); }
     ```
     When `radius_overlapping == 0.0` (the default), `"norman"` and `"touching"` (`mt_mode == 1`) are **bit-for-bit identical**, assigning equal half-bond radii $0.5\,d_{\mathrm{NN}}$ even to heteroatomic ionic/covalent crystals (`MgO`, `GaAs`, `ZnS`) where true Norman neutrality assigns unequal anion/cation radii! For fcc Cu ($a = 3.61\;\text{\AA}$), $0.5 \times 3.61/\sqrt{2} = 1.276328\;\text{\AA}$ is trivially half the nearest-neighbor distance, not an integrated Norman radius.
  3. `parse_mt_mode` (`python/taris/config.py:20-35`) accepts only `norman`/`overlap`, `touching`, and `afolp`/`auto_overlap`; passing `"voronoi"` or `"custom"` (advertised in Table 1 and `nomad.py:55`) raises `ValueError`.
- **Concrete Fix Plan (Round 2):** Implement the true Norman charge-neutrality solver in `src/core/muffintin.cpp` by integrating the spherically averaged total superimposed radial charge density $\int_0^{R_{\mathrm{N},i}} \rho_{\mathrm{tot},i}(r)\,\dd r = Z_i$ via monotone root-finding/interpolation on the log grid, scaling the resulting ratio-preserving Norman radii $R_{\mathrm{N},i}$ so nearest-neighbor spheres touch (or overlap by `1 + radius_overlapping`, matching Norman 1974 / PHAGEN `stdcrm` / FEFF `potph`), and add a unit test on heteroatomic `MgO` and `GaAs` verifying $R_{\mathrm{MT}}(\mathrm{O}) \neq R_{\mathrm{MT}}(\mathrm{Mg})$. Either support `"custom"` (when `r_mt_overrides` is supplied) in `parse_mt_mode` or remove `"voronoi"` from Table 1 and `nomad.py`.

#### `CRIT-02` — `export_msspec` Writes Corrupt `ipot` Header Flag (`1/2/3` for Relativity Instead of `0/1` for Real/Complex Potential)
- **Code Locations:** `python/taris/calculator.py:124`, `python/taris/io/msspec.py:72`
- **Upstream Reference:** `phagen_scf_2.2_dp.f:554-573` and `phddif_se.f:293` (plus `do_main.f:225,546`, `phddif_mi.f:266`, `phddif_ce.f:271`, `eigdif_mi.f:55`)
- **Evidence:**
  1. `calculator.py:124` computes:
     ```python
     ipot = 1 if self.relativity.lower() == "nr" else (2 if self.relativity.lower() == "sr" else 3)
     ```
     and writes `ipot` as the 4th integer on line 1 of `tmatrix.tl` (`fort.35`).
  2. In upstream `phagen_scf_2.2_dp.f:554-573`, `ipot` has nothing to do with relativity:
     ```fortran
     C  ipot     0 for real potential and 1 for complex potential
           ipot = 0
           if (potype.eq.'hedin' .or. potype.eq.'dhcmp') ipot = 1
     ```
  3. Downstream MsSpec multiple-scattering drivers read this 4th integer into `IPOTC` (`do_main.f:225`) and execute (`phddif_se.f:293-295`):
     ```fortran
           GAMMA = 1./(2.*XLPM1)
           IF (IPOTC.EQ.0) THEN
             VK(JE) = VK(JE) + IC*GAMMA
           ENDIF
     ```
     Because Taris writes `ipot` $\in \{1, 2, 3\}$ (never `0`), **every real-potential MsSpec export** (`xc="xalpha"`, `"dh"`, `"hl_real"`, or `real_phases_only=True`) has $\mathrm{Im}(k_{\mathrm{eff}}) = 0$ in `tmatrix.tl` *and* `IPOTC != 0`, silently disabling MsSpec's empirical inelastic mean-free-path damping `+ i*GAMMA`! Additionally, `write_tmatrix_tl` defaults to `ipot: int = 2` (`io/msspec.py:72`).
- **Concrete Fix Plan (Round 2):** Set `is_complex_pot = (not self.real_phases_only) and (self.xc.lower() in {"hl", "hedin_lundqvist", "hedin_lundqvist_complex", "dh_complex", "dirac_hara_complex"} or self.gamma_ev > 0.0 or self.imfp is not None)` and set `ipot = 1 if is_complex_pot else 0` in `calculator.py:124` (and default `ipot: int = 1` in `io/msspec.py:72`). Add a regression test verifying `ipot == 0` for `xc="xalpha"`/`"dh"`/`"hl_real"` and `ipot == 1` for `xc="hl"`/`"dh_complex"`/`imfp="tpp2m"`.

#### `CRIT-03` — Incomplete `export_msspec` for `spectroscopy="XAS"` (Missing Irregular Atomic Cross-Section Matrix Elements) & Misdiagnosed `16.3%` Cu `2p -> d` XAS Discrepancy
- **Code Locations:** `python/taris/io/msspec.py:196-279`, `src/core/radial_integrals.cpp:199-214`, `benchmarks/run_v011_bulletproof_suite.py:642-674`
- **Paper Locations:** `paper/pub1_cpc/s4_validation.tex:59` (*"100 eV Cu $2p\to d$ XAS dipole magnitudes remain within $16.3\%$ of MsSpec PHAGEN ($0.1542$ vs. $0.1326$)"*), `s3_architecture.tex` Table 1 (*"XAS"* export parity).
- **Evidence:** See **Section 3** below for the full mathematical and numerical derivation. In summary:
  1. Upstream `phagen_scf_2.2_dp.f:6478-6575` writes both `regular` (`sqrt(dmxx*xe/pi/l_fac)`) **and** `irregular` Green's-function double-integral rows (`dmxx1/l0i`, `dmxx1/(l0i+1)`, `qmxx1`, `irr_type`) plus the `off-diagonal irregular E1-E2 interference terms` block to `fort.55` (`tmatrix.rad`) when `calctype.eq.'xas'`. Taris `write_tmatrix_rad` (`io/msspec.py:211-279`) writes only the single PED `regular` row (merely swapping `"PED "` to `"XAS "` in the banner), making `tmatrix.rad` unusable for actual MsSpec XAS cross-section runs!
  2. The `16.3%` difference (`0.15424` vs. `0.13263`) in `run_v011_bulletproof_suite.py:642-674` comes from **four compounding bugs/mismatches**, **none** of which is relativistic small-component $Q_{n_c\ell_c}Q_{\ell_0}$ overlap (which changes $|R_{2p\to d}|$ by only `0.03%`, `0.034897` vs. `0.034908`):
     - **(i) Apples-to-oranges clusters in the benchmark script (`run_v011_bulletproof_suite.py:642-663`):** Taris ran on a 13-atom bulk sphere ($a = 3.615\;\text{\AA}$, fake-Norman $\Rmt = 2.4153\;a_0$, $V_0 = -13.06\;\mathrm{eV}$, $k_{\mathrm{eff}} = 5.081\;\text{\AA}^{-1}$ -> `0.15424`), whereas MsSpec PHAGEN ran on a 5-atom 2-plane $\mathrm{Cu}(001)$ pyramid ($a = 3.610\;\text{\AA}$) with an outer Watson sphere ($R_{\mathrm{OS}} = 5.82\;a_0$) and true Norman neutrality radii ($\Rmt^{\mathrm{abs}} = 2.50\;a_0$, $k_{\mathrm{eff}} = 5.231\;\text{\AA}^{-1}$ -> `0.13263`); running current Taris on that *same* 5-atom cluster yields `0.17079` (`28.8%` off PHAGEN!).
     - **(ii) Initial core state solved in the ionized core-hole potential instead of the ground-state atom (`src/core/radial_integrals.cpp:199-200` vs. `phagen_scf_2.2_dp.f:9658`):** `radial_integrals.cpp:200` takes `orb` from `mt.species_atoms[proto.species_index]` (the $2p^5$-relaxed final-state atom, $\langle r\rangle_{2p_{3/2}} = 0.20455\;a_0$), violating the Final-State Rule / sudden approximation used by PHAGEN (`COREWF` with `ITYHOLE = 0`, unrelaxed $2p^6$ initial state $\langle r\rangle_{2p_{3/2}} = 0.20770\;a_0$).
     - **(iii) Subshell mismatch (`2p1/2` vs. spin-averaged `2p`):** MsSpec `get_theta_scan(level="2p")` selects `edge = l2` ($2p_{1/2}$, $\kappa = +1$), whereas Taris `level="2p"` spin-averages $2p_{1/2}$ (weight $2$) and $2p_{3/2}$ (weight $4$).
     - **(iv) Sensitivity of `fort.55` division by $t_2$ near $100\;\mathrm{eV}$:** Because `io/msspec.py:235` converts via `(raw / t_l) * sqrt(k / pi)`, the fake-Norman $\Rmt$ and missing outer sphere shift $|t_2|$ from `0.23444` (PHAGEN) to `0.20970` (Taris), amplifying the discrepancy by `~12%`.
- **Concrete Fix Plan (Round 2):** (1) Store/solve the neutral ground-state (`hole_n=0`) atomic core orbital for the initial state $|i\rangle$ in `radial_integrals.cpp` (Final-State Rule); (2) implement the irregular continuum solution & double integral `dmxx1`/`qmxx1` in `radial_integrals.cpp` and `write_tmatrix_rad` when `spectroscopy == "XAS"`; (3) compare Taris and PHAGEN on the **identical** cluster geometry and subshell (`"2p1/2"` vs. `edge="l2"`, using true Norman radii from `CRIT-01`).

#### `CRIT-04` — Broken Clean-Environment `pip install .` & Falsified `"Zero-Dependency"` Claims
- **Code Locations:** `pyproject.toml:1-27`, `python/taris/__init__.py:65-67`, `python/taris/optimize.py:11`, `python/taris/viz.py:25-26`, `python/taris/muffintin.py:582`, `python/taris/_lib.py:16-35`
- **Paper Claims Violated:** `s3_architecture.tex:45,49` (*"zero-dependency analytical 3D ray-tracing"*, *"depends solely on NumPy"*), `supp.tex:388,392`, `cover_letter.txt:32`.
- **Evidence:**
  1. `pyproject.toml:1-3` uses `build-backend = "setuptools.build_meta"` with `[tool.setuptools.packages.find] where = ["python"]` and **no CMake build hook**. Running `pip install .` neither compiles nor bundles `libtaris.so`, so `_lib.py:16-35` raises `RuntimeError` outside an in-tree manual `build/` checkout.
  2. `pyproject.toml:15` declares `dependencies = ["numpy>=1.24"]` (and `tui = ["textual>=0.85"]`, omitting `scipy` and `Pillow` even from `optional-dependencies.all`!).
  3. Yet `python/taris/__init__.py:65-67` unconditionally executes `from .optimize import ...` and `from .viz import ...` at package import time, where `optimize.py:11` runs top-level `from scipy.linalg import cho_factor, cho_solve` and `viz.py:25-26` runs top-level `from PIL import Image, ImageDraw` and `from scipy.spatial import ConvexHull`. Thus **`import taris` and `taris tui` immediately crash with `ModuleNotFoundError` in any clean Python environment matching `pyproject.toml`!**
- **Concrete Fix Plan (Round 2):** (1) Guard/lazy-import `scipy` and `PIL` inside `optimize.py` and `viz.py` (with pure-NumPy Cholesky `np.linalg.cholesky` / triangular solve fallback in `optimize.py` so GP BO genuinely requires only NumPy, and pure-stdlib PNG encoding or lazy `Pillow` import in `viz.py`), (2) wire `scikit-build-core` (or a custom setuptools CMake `build_ext`) in `pyproject.toml` so `pip install .` compiles and bundles `libtaris.so`, and (3) tone down `"zero-dependency"` claims in the manuscript to accurately state required vs. optional dependencies.

#### `CRIT-05` — Claimed `"109/109 Python Tests Passing"` Fails in Practice (`exit 2` Unscoped / `exit 1` Scoped: `1 failed, 1 skipped`)
- **Code Locations:** `pyproject.toml`, `python/taris/io/nomad.py:1025`, `tests/python/test_nomad.py:201`, `tests/python/test_v011_analytical_oracles.py:121-125`
- **Paper Claims Violated:** `s3_architecture.tex:50` (*"109 Python tests"*), `supp.tex:327` & Table S2 (*"109/109 Py"*).
- **Evidence:** Documented in Section 1.4 above:
  - Missing `testpaths = ["tests"]` in `pyproject.toml` breaks `PYTHONPATH=python pytest -q` (exit `2`).
  - `nomad.py:1025` fails `test_upload_to_nomad_mock_rest_api` on hosts with an HTTP proxy configured because `urllib.request.urlopen(req, timeout=timeout_s)` sends `http://127.0.0.1:<port>` to the proxy (`HTTP 400: Direct IP access is not allowed`).
  - `test_9_feff6l_cu_55atom_parity` requires an unbuilt binary `build/feff6l` and hardcoded author path `/home/mohammed/Desktop/REAL-WORK/med_spec/spec_CODES/Feff6ldist/feff.inp`, permanently skipping (`1 skipped`) on clean builds.
- **Concrete Fix Plan (Round 2):** (1) Add `[tool.pytest.ini_options] testpaths = ["tests"]` to `pyproject.toml`; (2) in `nomad.py:1025`, bypass proxies when `urllib.parse.urlparse(url).hostname in {"127.0.0.1", "localhost", "::1"}` using `urllib.request.build_opener(urllib.request.ProxyHandler({}))`; (3) archive the reference FEFF6L Cu 55-atom output JSON inside `tests/data/` (or build `feff6l` only as an optional external parity script) and report the exact deterministic test count honestly.

#### `CRIT-06` — Unconditional C++ Global `static ScfCache` Silently Defeats `Calculator(..., cache=False)` in Performance Benchmarks
- **Code Locations:** `src/core/atomic_scf.cpp:80-86, 969`, `python/taris/calculator.py:389-393`, `python/taris/cache.py:42-55`, `paper/pub1_cpc/scripts/run_warm_scaling_benchmark.py:5,163`, `benchmarks/run_pure_upstream_speed_benchmark.py:186`
- **Paper Claims Violated:** `paper/pub1_cpc/s5_perf.tex:3` (*"with all L1/L2/L3 caches disabled (`cache=False`) so every timed call executes the full pipeline"*), `supp.tex:371` (*"three-level cache"*).
- **Evidence:**
  1. `src/core/atomic_scf.cpp:80-86` defines a process-global 256-entry LRU cache:
     ```cpp
     ScfCache& scf_cache() {
         static ScfCache cache;
         return cache;
     }
     ```
     and `solve_atomic_scf` (`atomic_scf.cpp:969`) queries and populates `scf_cache()` **unconditionally** — there is **no parameter, C API call, or `Calculator(cache=False)` hook** to bypass or clear it!
  2. When `run_warm_scaling_benchmark.py:163` (and `run_pure_upstream_speed_benchmark.py:186`) runs its untimed warm-up call `_ = calc.calculate(cl, energies, level=level)` with `cache=False`, Python's L2/L3 cache is disabled, **but C++ `scf_cache()` caches both neutral Cu and core-hole Cu**. Every subsequent timed repetition skips the Dirac--Slater SCF solver (`~11.6–18.8 ms` -> `~0.12 ms`), inflating warm-arena single-species speedups!
  3. Conversely, Python's `TarisCache.get_scf` / `put_scf` (`python/taris/cache.py:42-55`) is **never called** by `Calculator.calculate()` or `build_muffintin()`.
- **Concrete Fix Plan (Round 2):** Expose `taris_clear_scf_cache(void)` and `taris_set_scf_cache_enabled(int enabled)` in `include/taris/taris.h` / `taris_api.cpp`, wire `Calculator(cache=False)` to disable (or clear before each call) the C++ `ScfCache`, and re-measure all `cache=False` warm-arena and cold-vs-warm timings cleanly.

#### `CRIT-07` — Non-Existent `TarisConfig.for_haxpes` Preset & All Three `README.md` Code Examples Crash on Execution
- **Code Locations:** `python/taris/config.py:204-286`, `python/taris/muffintin.py:452`, `python/taris/continuum.py:138`, `python/taris/surface.py:179-214`, `python/taris/__init__.py`, `README.md:97,114,150`
- **Paper Claims Violated:** `paper/pub1_cpc/s3_architecture.tex:23` & Table 1 (`s3_architecture.tex:42`: `\code{TarisConfig.for\_ped}, \code{for\_xas}, \code{for\_leed}, \code{for\_haxpes}`).
- **Evidence:**
  1. `TarisConfig` (`config.py:204-286`) implements `for_ped`, `for_xas`, `for_leed`, and `for_aed`. Calling `TarisConfig.for_haxpes(...)` raises `AttributeError: type object 'TarisConfig' has no attribute 'for_haxpes'`.
  2. Every code block in `README.md` crashes when executed verbatim:
     - `README.md:97`: `taris.make_fcc_cluster("Cu", lattice_a=3.615, ...)` -> `TypeError: make_fcc_cluster() got an unexpected keyword argument 'lattice_a'` (actual parameter in `muffintin.py:452` is `lattice_constant_angstrom`).
     - `README.md:114`: `res.tmatrix.get_t(ie=1, proto_idx=0)` -> `TypeError: TMatrixResult.get_t() got an unexpected keyword argument 'ie'` (actual parameter in `continuum.py:138` is `energy_idx`).
     - `README.md:150`: `carve_surface_cluster(..., absorber="top", ...)` -> `ValueError: Unknown absorber selector 'top'` (`surface.py:179-214` accepts `'surface'`, `'subsurface'`, `'adsorbate'`, `'layer:<n>'`, `'bulk'`).
- **Concrete Fix Plan (Round 2):** Add `TarisConfig.for_haxpes(...)` (e.g., high-energy PED preset with `relativity="so"`/`"sr"`, `imfp="tpp2m"`, E1+E2 enabled) or update `s3_architecture.tex` to `for_aed`; fix all three `README.md` snippets and add a `pytest` doctest/smoke test executing every `README.md` Python block.

#### `CRIT-08` — Fabricated `"Exact Powers-of-Two ($2^{\pm 64}$) Mantissa-Preserving Rescaling"` in Continuum RK4 Integrators
- **Code Locations:** `src/core/continuum.cpp:128-133, 241-248, 353-360, 495, 650-665`, `src/gpu/taris_gpu.cu:1487-1495`
- **Paper Claims Violated:** `paper/pub1_cpc/s3_architecture.tex:8` (*"dynamically rescales the spinor by exact powers of two ($2^{\pm 64}$) whenever its norm approaches IEEE-754 limits, preserving mantissa bits identically because the scale cancels in the logarithmic derivative"*), `supp.tex:166-171` Algorithm 3 lines 5–7 (`y_kappa <- 2^{-64} y_kappa`, `y_kappa <- 2^{+64} y_kappa`).
- **Evidence:**
  - Actual C++ code (`continuum.cpp:241-247`) executes:
    ```cpp
    const double mag = std::hypot(std::abs(y.p), std::abs(y.q));
    if (mag > 1e80) {
        const double inv = 1.0 / mag;
        y.p *= inv;
        y.q *= inv;
    }
    ```
    and GPU CUDA (`taris_gpu.cu:1487-1495`) rescales by `1.0 / mag` when `mag > 1e80` (FP64) or `mag > 1e10f` (FP32).
  - Neither `std::ldexp(..., -64)` nor power-of-two exponent extraction (`frexp`) nor any underflow `< 2^{-64}` branch exists anywhere in `src/`. Dividing by `std::hypot(...)` is a general irrational floating-point division that rounds mantissa bits.
- **Concrete Fix Plan (Round 2):** Either implement true IEEE-754 power-of-two rescaling (`std::ldexp(val, -64)` / `ldexpf(val, -32)` when $\max(|P|, |Q|) > 2^{64}$ or $< 2^{-64}$) in `continuum.cpp` and `taris_gpu.cu` (faster than `hypot` + division and genuinely exact in IEEE-754!), or revise `s3_architecture.tex:8` and SI Algorithm 3 to match the actual norm-rescaling threshold. Implementing `ldexp` is 6 lines of C++/CUDA and strictly improves speed and precision.

#### `CRIT-09` — Silent All-Zero `0+0j` Radial Integrals on Non-Absorber Prototypes (CPU & GPU) and for $\ell > 6$ (GPU)
- **Code Locations:** `src/core/continuum.cpp:1323`, `src/gpu/taris_gpu.cu:2835-2845`, `src/core/radial_integrals.cpp:44-55, 174-245`
- **Evidence:**
  1. On CPU (`continuum.cpp:1323`), `const bool store_wf = proto.is_absorber;` discards radial continuum wavefunctions (`p_plus`, `q_plus`, `p_minus`, `q_minus`) for every prototype except `cluster.absorber_index`'s prototype.
  2. On GPU (`taris_gpu.cu:2836,2841`), `const bool keep_wf_proto = is_abs_p || (n_p <= 8);` and `if (keep_wf_proto && l <= 6)` discards wavefunctions whenever `n_prototypes > 8` (for non-absorber prototypes) **and unconditionally truncates stored wavefunctions at $\ell \le 6$**.
  3. Yet `taris_compute_radial_integrals(mt, tm, absorber_proto_idx, ...)` (`radial.py:compute_radial_integrals(..., absorber_proto_idx=p)`) accepts an arbitrary `absorber_proto_idx` (e.g., multi-emitter surface/oxide XPD or XAS over inequivalent sites!). When `p_cont` is empty (`radial_integrals.cpp:54`: `if (!orb || p_cont.size() < i_mt + 1) return cd(0.0, 0.0);`), it **sets `*out_err = 0` and silently returns all-zero `0+0j` E1/E2 matrix elements!**
  4. Numerically reproduced: on a `Cu-O` cluster (`absorber_index=0`), `compute_radial_integrals(mt, tm, "1s", absorber_proto_idx=1)` returns `0j` with zero error on both CPU (`n_p=2`) and GPU (`n_p=9`).
- **Concrete Fix Plan (Round 2):** (1) In `radial_integrals.cpp`, if `sc.channels[l_target].p_plus.empty()`, either return a non-zero error code (`*out_err = 6`, raising `RuntimeError` in Python instead of silent `0j`) or re-integrate that single prototype's $\ell_{\mathrm{target}}$ channels on demand; (2) on GPU (`taris_gpu.cu:2841`), raise the stored wavefunction cap from `l <= 6` to at least `l <= 8` (covering all physical $s..f$ E1/E2 channels plus $g\to i$ E2 $\ell=6$) and document/error cleanly if exceeded.

---

### 2.2 `MAJOR` Findings (10)

#### `MAJ-01` — Off-by-One Centrifugal Promotion Threshold ($\ell \ge 14$ in Code vs. $\ell > 14$ Everywhere in Manuscript & SI Algorithm 4; Plus False Pure-`fp32` Promotion in Alg. 4)
- **Code Locations:** `include/taris/continuum.hpp:39`, `src/gpu/taris_gpu.cu:2820,2838,3032,3041`
- **Paper Locations:** `main.tex:82`, `abstract.tex`, `s3_architecture.tex:20`, `s4_validation.tex`, `s5_perf.tex`, `supp.tex:212-220` Algorithm 4, `cover_letter.txt`.
- **Evidence:**
  - `continuum.hpp:39`: `/* Mixed-precision GPU centrifugal promotion cutoff for l >= l_promote_cutoff (<0 uses 14). */`
  - `taris_gpu.cu:3032,3041`: FP32 integrates `0 .. l_promote_thresh - 1` ($\ell \in [0, 13]$) and FP64 integrates `l_promote_thresh .. 64` ($\ell \ge 14$).
  - Every manuscript mention and Algorithm 4 states $\ell \le 14$ runs in FP32 and $\ell > 14$ promotes to FP64. Moreover, `supp.tex:212` Algorithm 4 writes `if precision in {fp32, mixed, tensor_fp16} and l > l_prom`, falsely claiming pure `fp32` promotes to FP64 (`taris_gpu.cu:2838,3023` promotes only when `precision == 2 || precision == 3`).
- **Concrete Fix Plan (Round 2):** Align code and manuscript consistently (either set default threshold to `l > 14`, i.e. promote starting at `15`, or update all prose/equations/figures/Alg. 4 to $\ell \ge 14$ and remove `fp32` from the promotion branch in SI Alg. 4).

#### `MAJ-02` — CPU vs. GPU Mattheiss Löwdin GEMM Divergence (6-Point Quintic `W*B` vs. 4-Point Cubic `B*W`, Plus Skipped `cblas_dgemm` for `ng < 8`)
- **Code Locations:** `src/core/muffintin.cpp:1182-1267`, `src/gpu/taris_gpu.cu:2241-2376`
- **Paper Locations:** `s2_theory.tex:54` Eq. (7), `s3_architecture.tex:19`, `supp.tex:118-123` Algorithm 2.
- **Evidence:**
  1. Manuscript Eq. (7) writes $\Delta\mat{V}_{\mathrm{env}} = \mat{W}\mat{B}$ with $\mat{W} \in \mathbb{R}^{N_{\mathrm{pt}} \times N_{\mathrm{aux}}}$, $\mat{B} \in \mathbb{R}^{N_{\mathrm{aux}} \times N}$, claiming 6-point quintic Lagrange stencil weights ($N_{\mathrm{aux}} = 192$) across both OpenBLAS and cuBLAS/WMMA.
  2. CPU `muffintin.cpp:1182-1267` actually builds $\mat{W} \in \mathbb{R}^{N_{\mathrm{pairs}} \times 192}$ (6-point quintic) and $\mat{B} \in \mathbb{R}^{192 \times 2N_{\mathrm{pt}}}$ ($\mat{C} = \mat{W}\mat{B}$), **and skips `cblas_dgemm` altogether when `ng < 8` (`muffintin.cpp:1244`)** — meaning ordered 55-atom Cu (`ng = 4` neighbor distance shells!) never calls `cblas_dgemm`.
  3. GPU `taris_gpu.cu:2241-2299` uses a **4-point cubic** Lagrange stencil (`M = 128..448` adaptive, NOT 6-point quintic `M = 192`) with transposed factors $\mat{C} = \mat{B}\mat{W}$ (`2*nr_pad x ng_pad`).
- **Concrete Fix Plan (Round 2):** Either upgrade GPU `taris_gpu.cu` to the same 6-point quintic stencil as CPU (eliminating the CPU/GPU potential discretization discrepancy) or document the exact CPU (6-pt quintic, `ng >= 8` GEMM threshold) and GPU (4-pt cubic / 6-pt quintic) dimensions accurately in Eq. (7) and Algorithm 2.

#### `MAJ-03` — Inaccurate `"Zero-Copy"` GPU Continuum Matching Description & Four Conflicting Unitarity Defect Formulas
- **Code Locations:** `src/gpu/taris_gpu.cu:2678-2910`, `src/core/continuum.cpp:1380`
- **Paper Locations:** `s3_architecture.tex:13,20,26`, `supp.tex:210,215` Algorithm 4.
- **Evidence:**
  1. `compute_tmatrix_gpu` (`taris_gpu.cu:2678-2855`) copies boundary values $(P, Q, P', Q')$ from GPU to CPU (`DtoH`), evaluates spherical Bessel/Hankel functions `bessel::spherical_jl_nl_hl1` and $t_\ell$ matching **on the host CPU**, and only when `export_device_views` is requested allocates new device buffers via `cudaMalloc` + `cudaMemcpyHostToDevice` (`taris_gpu.cu:2892-2905`). Thus `taris_tmatrix_export_device_views` exposes a valid device pointer for downstream GPU consumers, **not** a zero-copy in-place view of the GPU continuum kernel's internal workspace.
  2. `max_unitarity_err` has 4 conflicting definitions: `s3_architecture.tex:26` writes $1 - |\mat{S}_i|_2$; `supp.tex:210` writes $\max(1 - |\mat{S}_\ell|_2)$; `supp.tex:215` writes $\max(0, |1 + 2\ii t_\ell| - 1) = \max(0, |S_\ell| - 1)$; actual C++/CUDA (`continuum.cpp:1380`, `taris_gpu.cu:2808`) computes `std::max(0.0, std::norm(t) - std::imag(t))` $= \max\bigl(0, (|S_\ell|^2 - 1)/4\bigr)$ (Siegel passivity violation).
- **Concrete Fix Plan (Round 2):** State accurately that `taris_tmatrix_export_device_views` stages packed device-resident `(n_energies, n_prototypes, max_l+1)` `cuDoubleComplex` arrays avoiding disk/Python round-trips, and unify all prose/SI formulas for `max_unitarity_err` to $\max_{\ell}\max\bigl(0, |t_\ell|^2 - \mathrm{Im}\,t_\ell\bigr) = \max_{\ell}\max\bigl(0, (|S_\ell|^2 - 1)/4\bigr)$.

#### `MAJ-04` — Unsubstantiated `"C23 ABI"` Claim & Unconditional `-O3` Overriding CMake Build Types
- **Code Locations:** `CMakeLists.txt:2,8,79`, `include/taris/taris.h`
- **Paper Locations:** `main.tex:75` (Program Summary: *"C++20, C23 ABI, CUDA C++17, Python 3"*), `s3_architecture.tex:13`, `README.md:9`.
- **Evidence:**
  - `CMakeLists.txt:2` specifies `project(taris VERSION 0.1.7 LANGUAGES CXX)` (`CMAKE_CXX_STANDARD 20`) and optional `enable_language(CUDA)` (`CMAKE_CUDA_STANDARD 17`). No C compiler is enabled, no `-std=c23` flag or C23 feature (`_BitInt`, `nullptr` in C, `<stdbit.h>`) is used in `include/taris/taris.h` (which is a standard C99/C11 `<stddef.h>`/`<stdint.h>` `extern "C"` header), and no test compiles `taris.h` with a C compiler.
  - `CMakeLists.txt:79` hardcodes `target_compile_options(taris PRIVATE -O3 -Wall -Wextra -Wpedantic)` unconditionally, forcing `-O3` even in `Debug` / sanitizer builds.
- **Concrete Fix Plan (Round 2):** Replace `"C23 ABI"` with `"C99/C11-compatible C ABI"` in Program Summary, `s3_architecture.tex`, and `README.md`, add a tiny C99 compile check on `taris.h` in `CMakeLists.txt`, and apply `-O3` via generator expression `$<$<CONFIG:Release,RelWithDebInfo>:-O3>` instead of unconditionally overriding `Debug`.

#### `MAJ-05` — Non-$\mathrm{SO}(3)$-Invariant `"surface_exposure"` Feature & Variable-Length (`20`/`50`/`55`) ML Descriptors
- **Code Locations:** `python/taris/descriptors.py:84-86, 121-189`, `python/taris/io/hdf5.py:478`
- **Paper Claims Violated:** `s3_architecture.tex:48` (*"55 $\mathrm{SO}(3)$-invariant structural and scattering descriptors"*), `supp.tex:386`, `cover_letter.txt:31`.
- **Evidence:**
  1. `descriptors.py:85` computes `n_above = float(np.sum(rel_cut[:, 2] > 0.25))` directly from the laboratory $+z$ coordinate! Rotating a $\mathrm{Cu}(001)$ hemispherical cluster by $90^\circ$ around the $x$-axis changes `surface_exposure` (`feature_vector[11]`) from **`1.000000` to `0.444444` (`|\Delta| = 0.555556`)**, failing $\mathrm{SO}(3)$ rotational invariance by `55.6%`!
  2. `extract_descriptors()` returns `20` features for a `Cluster`, `50` features for a LEED `TarisResult` (`radial is None`), and `55` features only when `radial is not None`.
- **Concrete Fix Plan (Round 2):** Replace Cartesian `rel_cut[:, 2] > 0.25` in `descriptors.py:85` with an $\mathrm{SO}(3)$-invariant local asymmetry metric (e.g., norm of the first-shell center-of-mass shift $\|\frac{1}{N_1}\sum_{j\in\text{shell 1}} \hat{\mathbf{r}}_j\| \in [0, 1]$, which equals `0` in centrosymmetric bulk and `> 0` at a surface in *any* 3D orientation!), pad `radial=None` LEED results with `5` deterministic zeros (or `NaN`s) if fixed length `55` is promised, and add an $\mathrm{SO}(3)$ rotation invariance assertion on `extract_descriptors(res)` in `tests/python/test_properties_and_cache.py`.

#### `MAJ-06` — Discrepancies Between SI Algorithms 1, 5, and 6 Pseudocode and Actual C++/CUDA/Python Code
- **Code Locations:** `src/core/atomic_scf.cpp:427-470, 693-707`, `src/core/continuum.cpp:1285, 1632`, `src/gpu/taris_gpu.cu:1164`, `python/taris/optimize.py:38, 216-221, 391-400, 447`
- **Paper Locations:** `supp.tex` Algorithm 1 (`lines 75-100`), Algorithm 5 (`lines 230-248`), Algorithm 6 (`lines 250-272`), and `s3_architecture.tex:44`.
- **Evidence:**
  1. **Algorithm 1 (`atomic_scf.cpp`):** Line 2 claims *"screened Latter--Thomas--Fermi trial potential"*, whereas `atomic_scf.cpp:693-707` initializes with the **Green--Sellin--Zachor (GSZ)** potential ($d=0.7$, $H = d(Z-1)^{0.4}$). Line 8 claims *"Hartree $V_{\mathrm{H}}^{(m)}(r)$ (nested Simpson integrals)"*, whereas `atomic_scf.cpp:427-470` uses symmetric 4-point cubic weights `(-1, 13, 13, -1)/24` on the log grid.
  2. **Algorithm 5 (`continuum.cpp` / `taris_gpu.cu`):** Line 4 claims 4 Newton steps (`continuum.cpp:1632` uses `6`). Line 5 claims *"scale $\mathrm{Im}\,\Sigma(r; E_e)$ consistently on $[0, \Rmt]$"*, whereas `continuum.cpp:1285` and `taris_gpu.cu:1164` **replace** $\mathrm{Im}\,\Sigma(r; E_e)$ with a spatially constant uniform value `im_mag = v_im_override_ry` across the entire radial mesh $[0, \Rmt]$.
  3. **Algorithm 6 (`optimize.py`):** `s3_architecture.tex:44` and Alg. 6 line 3 claim Mode A optimizes 4 variables $(r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}}, \Delta\Vzero)$ minimizing $E_{\mathrm{MT}}$ using Latin-hypercube / Sobol initial sampling. In reality, `optimize.py:391-400` optimizes only **3** variables in Mode A (`v0_shift_ev` is excluded unless `callback is not None` in Mode B, because static $E_{\mathrm{MT}}$ is independent of $\Delta\Vzero$!), minimizes a 4-term composite heuristic loss `w_mt*(E_MT/3) + w_frac*void_frac + w_ov*(4*mean_ov)^2 + w_pars*(n_es/n_real)` (`optimize.py:216-221`), and initializes via a deterministic **Halton** sequence (`_halton_sequence`, `optimize.py:38,447`).
- **Concrete Fix Plan (Round 2):** Update Algorithms 1, 5, and 6 in `supp.tex` (and `s3_architecture.tex:44`) to match the exact implemented GSZ starter, 4-point cubic Hartree quadrature, 6-step Newton constant-$\Sigma_{\mathrm{im}}$ override, 3-parameter Mode-A composite loss, and Halton sequence.

#### `MAJ-07` — `"Opt-In"` Cache Claim Contradicts Default `cache=True` (`mt_cache_mb=512`) in `Calculator`
- **Code Locations:** `python/taris/calculator.py:338, 389-393`, `python/taris/config.py:129-135`
- **Paper Claims Violated:** `s3_architecture.tex:45` (*"An opt-in three-level cache"*), `supp.tex:371` (*"Caching is disabled by default unless enabled explicitly via `CacheConfig`"*).
- **Evidence:** `Calculator.__init__` defaults to `cache: TarisCache | CacheConfig | bool = True` (`calculator.py:338`), constructing `TarisCache(CacheConfig())` with `scf_cache=True, mt_cache_mb=512, disk_dir=None` (`config.py:131-134`). Only L3 disk caching (`disk_dir=None`) is off by default; RAM caching is **enabled by default**.
- **Concrete Fix Plan (Round 2):** Either change `Calculator.__init__` default to `cache: TarisCache | CacheConfig | bool = False` (matching the manuscript's reproducibility-first opt-in claim) or update `s3_architecture.tex:45` and `supp.tex:371` to state that in-memory caching is enabled by default while L3 disk persistence is opt-in.

#### `MAJ-08` — `export_edac` and `export_mscd` Discard $\mathrm{Im}(k_{\mathrm{eff}})$ and Spin-Orbit `e1_so` / `e2_so` Radial Channels
- **Code Locations:** `python/taris/calculator.py:194-267`, `python/taris/io/edac.py:111-155`, `python/taris/io/mscd.py:85-160`
- **Evidence:**
  1. Both `export_edac` (`calculator.py:198`) and `export_mscd` (`calculator.py:238`) strip the imaginary optical damping part of $k_{\mathrm{eff}}$: `k_angs = np.real(tm.k_eff) / BOHR_TO_ANGSTROM`. (While EDAC/MSCD phase/rmat tables index columns by real $k$ or $E$, complex $t_\ell$ retains intra-sphere damping if `xc="hl"` unless `real_phases_only=True` is enforced, creating potential double-damping if EDAC's internal IMFP is also active.)
  2. `edac.py:111` (`write_rmat`) accepts only `e1` (`(ne, 2)`) and writes a single dipole transition block, silently discarding `rad.e1_so` ($j = \ell - 1/2$ initial/final spin-orbit split radial matrix elements) even when `relativity == "so"` (whereas `export_edac` *does* export 2-column SO phase shifts `delta` and `delta_minus` via `ent.delta_minus` at `calculator.py:209`!).
- **Concrete Fix Plan (Round 2):** Document or export SO radial channels (`rmat_jplus` / `rmat_jminus` or spin-weighted sum) consistently in `export_edac`, and warn when complex `xc="hl"` is exported to EDAC/MSCD without `real_phases_only=True` if external IMFP damping will be applied downstream.

#### `MAJ-09` — C API `taris_tmat_get_entry` Omits `out_delta_minus_re/im` Spin-Orbit Phase Shifts
- **Code Locations:** `include/taris/taris.h:318-327`, `src/core/taris_api.cpp:587-611`, `python/taris/continuum.py:486`
- **Evidence:** `taris_tmat_get_entry` outputs `t`, `t_minus`, and `delta`, **omitting `delta_minus`** ($\delta_\ell^-$ for $\kappa = +\ell$). While `taris_tmatrix_unpack_bulk` (`taris.h:351`) does unpack `delta_minus`, any C/Fortran consumer of `taris_tmat_get_entry` (or Python's single-entry fallback `continuum.py:486`) cannot retrieve continuous unwrapped $\delta_\ell^-(E)$ and falls back to principal-branch `-0.5j * log(1 + 2j * t_minus)` with $\pm\pi$ branch jumps.
- **Concrete Fix Plan (Round 2):** Add `taris_tmat_get_entry_ex` (or append `out_delta_minus_re/im` to `taris_tmat_get_entry` before v0.1.8 ABI freeze) returning the stored unwrapped `ch.delta_minus`.

#### `MAJ-10` — Empty-Sphere Insertion (`insert_empty_spheres`) Depends on Undeclared `scipy.spatial.Voronoi` Inside Core `muffintin.py`
- **Code Locations:** `python/taris/muffintin.py:553-702` (Note: no `python/taris/empty_spheres.py` file exists; empty-sphere logic resides inside `muffintin.py`).
- **Evidence:** `find_empty_spheres` (`muffintin.py:582`) imports `scipy.spatial.Voronoi`. Because `scipy` is omitted from `pyproject.toml` `dependencies` (and even from `optional-dependencies.all`!), calling `taris.find_empty_spheres` or `taris.insert_empty_spheres` fails with `ImportError: find_empty_spheres requires scipy` in a default installation despite open-lattice empty-sphere placement being a headline feature of the paper (Abstract, Fig. 6, Sec. 4.3).
- **Concrete Fix Plan (Round 2):** Declare `scipy>=1.10` explicitly in `pyproject.toml` (`dependencies` or `optional-dependencies.bo` + `all`) and/or provide a pure-NumPy grid-based maximum-empty-ball fallback for small clusters ($N \le 200$).

---

### 2.3 `MINOR` Findings (7)

1. **`MIN-01` — Stale Version Literals in C Header & Fallback Macros (`include/taris/taris.h:20`, `src/core/taris_api.cpp:52`, `python/taris/_lib.py:92`):** `taris.h:20` comment says `"0.1.2"`, `taris_api.cpp:52` fallback `#define TARIS_VERSION_STR "0.1.0"`, and `_lib.py:92` comment says `(v0.2.0)` instead of `0.1.7`.
2. **`MIN-02` — Radial Integral Upper-Bound Log-Grid Index Truncation (`src/core/radial_integrals.cpp:44-81, 202`):** `compute_multipole_overlap` integrates over grid indices `0 .. i_mt` (`r[i_mt] <= r_mt_bohr < r[i_mt+1]`) without interpolating the fractional sub-step `[r[i_mt], r_mt_bohr]` (up to `h * R_MT ≈ 1.45%` of $\Rmt$, whereas `continuum.cpp` integrates an exact fractional RK4 step `dx_rem = ln(R_MT / r[i_mt])`) and omits the `[0, r[0]]` origin power-law term included in `atomic_scf.cpp:259`. Add linear/Hermite fractional endpoint quadrature over `[r[i_mt], R_MT]`.
3. **`MIN-03` — Silent TPP-2M Extrapolation Below `50 eV` (`src/core/exchange_corr.cpp:367-420`, `python/taris/imfp.py:130-175`):** TPP-2M is calibrated for $E \ge 50\;\mathrm{eV}$ (`s2_theory.tex:96`), yet `tpp2m_imfp_angstrom` silently extrapolates down to `1.5 eV` without emitting a warning when near-edge XANES/LEED energies ($< 50\;\mathrm{eV}$) are supplied.
4. **`MIN-04` — Sign-Convention Documentation Between `export_msspec` and `export_korringa` (`python/taris/calculator.py:121` vs. `python/taris/io/korringa.py:84`):** Taris internally defines dimensionless $t_\ell = +\ee^{\ii\delta_\ell}\sin\delta_\ell$; `export_msspec` negates `-tm.t_all` to match MsSpec `stmat` ($-\ee^{\ii\delta_\ell}\sin\delta_\ell$), whereas `export_korringa` exports `+tm.t_all` with `k_eff_bohr` in $a_0^{-1}$ and `positions_angstrom` in $\text{\AA}$. Verify and explicitly document the sign/unit relationship $t_\ell^{\mathrm{KKR}} = -t_\ell^{\mathrm{Taris}} / k_{\mathrm{eff}}$ in `korringa.py`.
5. **`MIN-05` — Hardcoded Author Workstation Paths (`tests/python/test_v011_analytical_oracles.py:124`, `benchmarks/run_*.py`):** Hardcoded `/home/mohammed/Desktop/REAL-WORK/...` and `.gemini/antigravity/...` paths must be replaced by environment variables (`FEFF6L_DIR`, `MSSPEC_DIR`, `EDAC_DIR`) or packaged test fixtures before CPiP archiving.
6. **`MIN-06` — Global Mutex Serialization of `DeviceArena` (`src/gpu/taris_gpu.cu:218-295, 2970`):** Single static `g_arena` guarded by `g_gpu_mutex` is thread-safe against data races and showed zero leaks in repeated runs, but serializes multi-threaded host callers onto one CUDA stream; document single-stream thread-safety semantics explicitly.
7. **`MIN-07` — Deprecated PEP 639 License Table + Classifier Combination (`pyproject.toml:10,21`):** `LICENSE` is valid GNU GPLv3 (`GPL-3.0-or-later`, matching Program Summary), but `setuptools` emits deprecation warnings when `license = {text = "GPL-3.0-or-later"}` is paired with license trove classifiers.

---

## 3. Root-Cause Diagnosis: Why Cu `2p -> d` XAS Differs by `16.3%` (`0.1542` vs. `0.1326`) & `export_msspec` Wave Normalization Audit

We traced the complete chain from `src/core/continuum.cpp` + `src/core/radial_integrals.cpp` + `python/taris/io/msspec.py` against upstream `phagen_scf_2.2_dp.f` (`pgenll1m`, `COREWF`, `RADIALX`, and unit `55` output):

1. **Continuum Wave Normalization & `exp(i delta)` Convention (Verified Consistent for PED Regular Row):**
   - In Taris (`src/core/continuum.cpp:415-465`, `760-835`), the regular radial solution is matched to spherical Bessel/Neumann functions at $\Rmt$ and normalized so that outside $\Rmt$:
     $$P_\ell^{\mathrm{Taris}}(r) = r\bigl[j_\ell(kr)\cos\delta_\ell - n_\ell(kr)\sin\delta_\ell\bigr]\ee^{\ii\delta_\ell}, \qquad t_\ell^{\mathrm{Taris}} = +\ee^{\ii\delta_\ell}\sin\delta_\ell.$$
   - Therefore `raw` $= R_\ell^{\mathrm{Taris}} = \int_0^{\Rmt} \bigl(P_c P_\ell^{\mathrm{Taris}} + Q_c Q_\ell^{\mathrm{Taris}}\bigr) r^\lambda\,\dd r$ carries the phase factor $\ee^{\ii\delta_\ell}$, and dividing by $t_\ell^{\mathrm{Taris}}$ yields $R_\ell^{\mathrm{Taris}} / t_\ell^{\mathrm{Taris}} \propto 1/\sin\delta_\ell$.
   - In upstream PHAGEN (`pgenll1m`, `phagen_scf_2.2_dp.f:15248-15254` and `RADIALX`, `17066-17071`), the unnormalized outward solution $p(r)$ is divided by `ramf = ramff * ps * rs^2 * xe` (the Wronskian with $j_\ell$ at $\Rmt$, which is proportional to $\sin\delta_\ell$, real for a real potential!), and `fort.55` (`phagen_scf_2.2_dp.f:6400-6401`) writes:
     $$R_{\mathrm{fort.55}}^{\mathrm{PHAGEN}} = \sqrt{\frac{\texttt{dmxx}(i)\,k}{\pi\,\ell_{\mathrm{fac}}}} = \frac{\int_0^{\Rmt} P_c(r)\,p_\ell(r)\,r\,\dd r}{\texttt{ramf}} \sqrt{\frac{k}{\pi}}.$$
   - Algebraically, for **identical** $V(r)$, $\Rmt$, $k_{\mathrm{eff}}$, and $P_c(r)$, $(R_\ell^{\mathrm{Taris}} / t_\ell^{\mathrm{Taris}})\sqrt{k/\pi}$ matches PHAGEN's regular `fort.55` entry up to complex conjugation convention (note `io/msspec.py:235` applies `np.conj((raw / tv) * sqrt(k / pi))` and flips sign if `Re < 0`; for complex optical potentials $V_0 \in \mathbb{C}$, `np.conj` conjugates the absorptive imaginary phase of the integral rather than preserving holomorphic continuation in complex $k$!).

2. **Why `run_v011_bulletproof_suite.py:642-674` Measured `0.15424` (Taris) vs. `0.13263` (MsSpec PHAGEN) = `+16.3%`:**
   - **False Hypothesis Refuted ($Q_{n_c\ell_c} Q_{\ell_0}$ Small-Component Overlap):** Running Taris on the benchmark's 13-atom Cu cluster at $100\;\mathrm{eV}$ with `relativity="sr"` (`include_q = true`) vs. `relativity="nr"` (`include_q = false`) gives raw $|R_{2p\to d}| = 0.034897$ (`sr`) vs. $0.034908$ (`nr`) — a **`0.03%`** difference (`||Q_{2p}||^2 = 2.02 \times 10^{-3}`). Small-component inclusion does **not** explain `16.3%`.
   - **True Cause A — Mismatched Cluster Geometry & Missing Norman/Outer-Sphere Potential (`run_v011_bulletproof_suite.py:642-663`):** The benchmark ran Taris on a **13-atom bulk fcc sphere** ($a = 3.615\;\text{\AA}$, fake-Norman $\Rmt = 2.4153\;a_0$, $k_{\mathrm{eff}} = 5.0812 + 0.1027\ii\;\text{\AA}^{-1}$, $|t_2| = 0.20970$, giving `|r_d| = 0.15424`), while running PHAGEN on a **5-atom 2-plane $\mathrm{Cu}(001)$ surface pyramid** ($a = 3.610\;\text{\AA}$) where PHAGEN added an outer Watson sphere ($R_{\mathrm{OS}} = 5.82\;a_0$) and true Norman neutrality radii ($\Rmt^{\mathrm{abs}} = 2.50\;a_0$, $k_{\mathrm{eff}} = 5.2311 - 0.0732\ii\;\text{\AA}^{-1}$, $|t_2| = 0.23444$, giving `|r_d| = |(0.13146, 0.01757)| = 0.13263`). Running Taris on that *exact same* 5-atom cluster gives `|r_d| = 0.17079` (`+28.8%` vs. PHAGEN) with `charge_relaxation=True` and `0.11647` (`-12.2%`) with `charge_relaxation=False`!
   - **True Cause B — Initial Core State Solved in Core-Hole Potential Instead of Ground-State Potential (`src/core/radial_integrals.cpp:199-200` vs. `phagen_scf_2.2_dp.f:9658`) & `2p1/2` vs. Spin-Averaged `2p`:** PHAGEN `COREWF` always solves the initial core orbital in the neutral ground-state potential (`ITYHOLE = 0`) for `edge = l2` ($2p_{1/2}$), whereas Taris uses the $2p^5$-ionized SCF orbital from `mt.species_atoms` and spin-averages $2p_{1/2}$ and $2p_{3/2}$, while also differing strongly in the core-hole Mattheiss potential inside the 5-atom/13-atom cluster (note toggling `charge_relaxation` in Taris swings `|r_d|` from `0.15424` to `0.38627` on `bulk13` because $t_2$ at $100\;\mathrm{eV}$ sits on the steep Cu $3d$ centrifugal barrier shoulder).
   - **True Cause C — Missing Irregular XAS Matrix Elements (`io/msspec.py:211-279`):** For true MsSpec `calctype='xas'` runs, `write_tmatrix_rad` completely omits the irregular atomic Green's function block (`dmxx1`, `qmxx1`, `irr_type`) and `E1-E2` interference block (`phagen_scf_2.2_dp.f:6478-6575`).

---

## 4. Code Claim Ledger (`C-001` – `C-048`)

| ID | Claim | Location | Evidence (`file:line`) | Status | Checked By |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `C-001` | Programming languages/standards: `C++20, C23 ABI, CUDA C++17, Python 3` | `main.tex:75`, `s3_architecture.tex:13`, `README.md:9` | `CMakeLists.txt:2-8,14` enables `CXX` (`C++20`) and `CUDA` (`C++17`); **no** C compiler or `-std=c23` exists (`include/taris/taris.h` is C99/C11 `extern "C"`). | **FAIL (`MAJ-04`)** | `code-auditor` |
| `C-002` | License: `GNU General Public License v3 (GPL-3.0-or-later)` | `main.tex:66`, `cover_letter.txt` | `LICENSE:1-674` is full GNU GPLv3 text; `pyproject.toml:10` states `GPL-3.0-or-later` (with minor PEP 639 table+classifier deprecation warning `MIN-07`). | **PASS** | `code-auditor` |
| `C-003` | `6/6` native C++ CTest executables pass in Release + CUDA build | `s3_architecture.tex:50`, `supp.tex:326` | Verified in `Taris_cpc_audit/build`: `6/6` CTest passed (`3.28 s`), `0` compiler warnings (`g++ 15.2.0`, `nvcc 12.4.131`). | **PASS** | `code-auditor` |
| `C-004` | `6/6` native C++ tests pass with zero defects under `-fsanitize=address,undefined` | `supp.tex:326`, Table S2 | Verified in `Taris_cpc_audit/build_asan` with `ASAN_OPTIONS=detect_leaks=1`: `6/6` passed (`4.10 s`), `0` memory/UB errors (`CMakeLists.txt:79` forces `-O3`). | **PASS (note `MAJ-04`)** | `code-auditor` |
| `C-005` | `109/109` automated Python verification tests pass | `s3_architecture.tex:50`, `supp.tex:327`, Table S2 | `PYTHONPATH=python pytest -q` exits `2` (missing `testpaths`); `pytest tests -q` exits `1` (`107 passed, 1 failed, 1 skipped`: `test_nomad.py:201` proxy HTTP 400 + `test_9_feff6l` unbuilt `build/feff6l`). | **FAIL (`CRIT-05`)** | `code-auditor` |
| `C-006` | Clean `pip install .` depends solely on `NumPy` (`numpy>=1.24`) | `s3_architecture.tex:45`, `supp.tex:388`, `pyproject.toml:15` | `pyproject.toml` has no CMake builder for `libtaris.so`, and `taris/__init__.py:65-67` eagerly imports `scipy` (`optimize.py:11`, `viz.py:26`) and `PIL` (`viz.py:25`), crashing `import taris`. | **FAIL (`CRIT-04`)** | `code-auditor` |
| `C-007` | Full periodic-table Dirac--Fock--Slater SCF across $Z = 1\text{--}103$ (`H`–`Lr`) | `s2_theory.tex:12`, `s3_architecture.tex:15`, `supp.tex:333` | `src/core/periodic_table.cpp:15-130` & `src/core/atomic_scf.cpp:680-995` cover $Z=1\text{--}103$ on $N_{\mathrm{pt}}=900$ log mesh with finite-nucleus ball $R_{\mathrm{nuc}}$ and Pulay DIIS ($m=6$). | **PASS** | `code-auditor` |
| `C-008` | Trial atomic potential uses screened Latter--Thomas--Fermi starter & nested Simpson Hartree integrals | `supp.tex:82,91` Alg. 1 lines 2, 8 | `src/core/atomic_scf.cpp:693-707` uses Green--Sellin--Zachor (GSZ) starter (`d=0.7`); `atomic_scf.cpp:427-470` uses 4-point cubic `(-1,13,13,-1)/24` log quadrature, not Simpson. | **FAIL (`MAJ-06`)** | `code-auditor` |
| `C-009` | Fractional core-hole occupancy $q_{\mathrm{ch}} \in [0, 1]$, relaxed/frozen modes, and fractional ionicity | `s2_theory.tex:29`, `s3_architecture.tex` Table 1 | Implemented in `src/core/atomic_scf.cpp:740-810` (`hole_fraction`, `charge_relaxation`, valence outer-shell ionicity adjustment) and `src/core/muffintin.cpp:750-805`. | **PASS** | `code-auditor` |
| `C-010` | Thread-safe 256-entry LRU atomic SCF cache | `s3_architecture.tex:16` | `src/core/atomic_scf.cpp:35-86` implements 256-entry LRU guarded by `std::mutex`, **but** it is process-global and cannot be disabled by `Calculator(cache=False)`! | **PARTIAL (`CRIT-06`)** | `code-auditor` |
| `C-011` | Muffin-tin radii via Norman electron-neutrality criterion ($\int_0^{\Rmt} \rho_{\mathrm{rad}}\,\dd r = Z_p$) | `s2_theory.tex:48`, `s3_architecture.tex` Table 1, `s4_validation.tex:67`, `supp.tex:125` Alg. 2 | **Unimplemented!** `src/core/muffintin.cpp:855-862` sets `r_mt_site[i] = 0.5 * real_nn_dist[i] * (1 + ov)` (equal half-NN spheres, identical to `touching` when `ov=0`). | **FAIL (`CRIT-01`)** | `code-auditor` |
| `C-012` | `mt_mode` supports `"norman"`, `"touching"`, `"afolp"`, and `"voronoi"` / `"custom"` | `s3_architecture.tex:54` Table 1, `python/taris/io/nomad.py:55` | `python/taris/config.py:20-35` (`parse_mt_mode`) only accepts `norman`/`overlap`, `touching`, and `afolp`/`auto_overlap`; `"voronoi"` and `"custom"` raise `ValueError`. | **FAIL (`CRIT-01`)** | `code-auditor` |
| `C-013` | Auto-overlap (`afolp`) bounding sphere overlap (`15%–30%` / `afolp_max = 0.30`) | `s3_architecture.tex` Table 1 | Implemented in `src/core/muffintin.cpp:829-853` (clamps adaptive overlap factor up to `0.30` while respecting pairwise non-penetration bounds). | **PASS** | `code-auditor` |
| `C-014` | Perturbation-split Löwdin spherical averaging with 6-point quintic Lagrange stencil GEMM $\Delta\mat{V} = \mat{W}\mat{B}$ across CPU & GPU | `s2_theory.tex:40-56` Eq. (7), `s3_architecture.tex:18-19`, `supp.tex:118` Alg. 2 | Perturbation split is implemented (`muffintin.cpp:1080-1275`), **but** CPU skips `cblas_dgemm` when `ng < 8` (`muffintin.cpp:1244`) and GPU (`taris_gpu.cu:2241-2299`) uses **4-pt cubic** stencil (`B*W`). | **FAIL (`MAJ-02`)** | `code-auditor` |
| `C-015` | OpenBLAS fallback to cache-blocked OpenMP loop when OpenBLAS is absent | `s3_architecture.tex:19` | Verified in `CMakeLists.txt:39-51` (`TARIS_HAS_OPENBLAS`) and `src/core/muffintin.cpp:1243-1267` (`#if TARIS_HAS_OPENBLAS` / `#else` OpenMP loop). | **PASS** | `code-auditor` |
| `C-016` | $Z = 0$ empty-sphere Mattheiss sites receive pure environmental tail superposition ($Z=0$ nucleus) | `s2_theory.tex:50`, `s4_validation.tex:72` | Verified in `src/core/muffintin.cpp:745-770, 920-975` (`z == 0` skips self-atom SCF and accumulates neighbor Coulomb + density tails cleanly) and `taris_gpu.cu:2180-2390`. | **PASS** | `code-auditor` |
| `C-017` | Five XC / optical models: Slater $X\alpha$, real Dirac--Hara, complex Dirac--Hara, real HL, complex Hedin--Lundqvist | `s2_theory.tex:84-94`, `s3_architecture.tex` Table 1 | Verified in `src/core/exchange_corr.cpp:15-365` and `src/gpu/taris_gpu.cu:985-1135`: exact $X\alpha$, $k_F(r)$ Dirac--Hara $F_{\mathrm{DH}}(x)$ with small-$x$ Taylor guard, and von Barth--Hedin + Quinn--Ferrell HL plasmon-pole $\mathrm{Im}\,\Sigma_{\mathrm{HL}}$. | **PASS** | `code-auditor` |
| `C-018` | Cusp-split Chebyshev HL parametrization matches exact numerical Quinn--Ferrell/HL quadrature | `s2_theory.tex:92`, `src/core/exchange_corr.cpp` | Verified in `src/core/exchange_corr.cpp:95-275` (piecewise Chebyshev approximation split strictly at plasmon threshold cusp $\omega = \omega_p(r_s)$) and differential GPU parity tests. | **PASS** | `code-auditor` |
| `C-019` | Built-in TPP-2M empirical IMFP (`imfp="tpp2m"`) and exact Newton inversion $\lambda(E) \mapsto \mathrm{Im}\,\Sigma(E)$ | `s2_theory.tex:95-102`, `supp.tex:230` Alg. 5 | Tanuma--Powell--Penn formula implemented in `src/core/exchange_corr.cpp:367-460` & `python/taris/imfp.py`; Newton solver in `continuum.cpp:1614-1648` uses **6** steps and sets **uniform constant** $\mathrm{Im}\,\Sigma$ on $[0,\Rmt]$ (vs. Alg. 5 "4 steps" & "scaled radial profile"; no $<50\;\mathrm{eV}$ warning). | **PARTIAL (`MAJ-06`, `MIN-03`)** | `code-auditor` |
| `C-020` | Coupled radial Dirac (SO), Koelling--Harmon (SR), and Schrödinger (NR) continuum equations on log mesh $x = \ln(r/r_0)$ | `s2_theory.tex:59-75` Eqs. (8)–(9), `supp.tex:155` Alg. 3 | Verified in `src/core/continuum.cpp:75-690` and `src/gpu/taris_gpu.cu:1330-1690`: exact 4-stage classic RK4 weights `(1, 2, 2, 1)/6` with midpoint half-step log-potential interpolation and exact fractional last step `dx_rem = ln(R_MT / r[i_mt])`. | **PASS** | `code-auditor` |
| `C-021` | Exact powers-of-two ($2^{\pm 64}$) mantissa-preserving spinor rescaling during outward RK4 integration | `s3_architecture.tex:8`, `supp.tex:166-171` Alg. 3 | **False!** `src/core/continuum.cpp:128,241,353,650` and `taris_gpu.cu:1487` check `mag > 1e80` (`1e10f` in FP32), compute `1.0 / std::hypot(...)`, and have no underflow branch or `ldexp` power-of-two shift. | **FAIL (`CRIT-08`)** | `code-auditor` |
| `C-022` | Complex-$k$ spherical Bessel / Hankel matching $t_\ell = \ee^{\ii\delta_\ell}\sin\delta_\ell$ and optical-theorem / Siegel passivity check | `s2_theory.tex:76-82` Eqs. (10)–(11) | Verified in `src/core/bessel.cpp:15-210` (upward/Miller downward recurrence in complex $z = k_{\mathrm{eff}}\Rmt$) and `src/core/continuum.cpp:760-835, 1380`; note 4 conflicting text formulas for `max_unitarity_err`. | **PARTIAL (`MAJ-03`)** | `code-auditor` |
| `C-023` | Relativistic E1 and E2 radial transition integrals include small-component overlap $Q_{n_c\kappa_c}(r)Q_\kappa(r)$ | `s2_theory.tex:104-113` Eq. (13) | `src/core/radial_integrals.cpp:66-68, 206` includes `q_orb[k] * q_c[k]` for SR/SO; **however**, initial core state is taken from core-hole-relaxed `species_atoms` instead of neutral ground state (`CRIT-03`), non-absorber prototypes & GPU $\ell>6$ silently return `0j` (`CRIT-09`), and `[r[i_mt], R_MT]` fractional step is omitted (`MIN-02`). | **PARTIAL (`CRIT-03`, `CRIT-09`, `MIN-02`)** | `code-auditor` |
| `C-024` | Cu `2p -> d` XAS `16.3%` (`0.1542` vs `0.1326`) parity & MsSpec `XAS` `fort.55` export | `s4_validation.tex:59`, `s3_architecture.tex` Table 1 | `write_tmatrix_rad` (`io/msspec.py:211-279`) omits irregular XAS blocks (`dmxx1`, `qmxx1`, `E1-E2`); `16.3%` arises from mismatched 13-atom sphere vs. 5-atom pyramid+Watson outer sphere+true Norman radii in `run_v011_bulletproof_suite.py:642-674` plus core-hole initial orbital & `2p1/2` vs spin-avg `2p`. | **FAIL (`CRIT-03`)** | `code-auditor` |
| `C-025` | Persistent GPU `DeviceArena` eliminates per-call `cudaMalloc`/`cudaFree` steady-state churn | `s3_architecture.tex:17-20`, `s5_perf.tex` | Verified in `src/gpu/taris_gpu.cu:218-295` (`DeviceArena::ensure` grows high-water mark monotonically; `test_differential_gpu.py` verifies bounded VRAM over 25 cycles), except `export_device_views` (`taris_gpu.cu:2892`) still calls standalone `cudaMalloc`/`cudaFree`. | **PARTIAL (`MAJ-03`)** | `code-auditor` |
| `C-026` | Mixed-precision GPU centrifugal promotion: $\ell \le 14$ in FP32 and $\ell > 14$ promoted to FP64 | `main.tex:82`, `abstract.tex`, `s3_architecture.tex:20`, `supp.tex:212` Alg. 4 | Off-by-one: `include/taris/continuum.hpp:39` and `src/gpu/taris_gpu.cu:2838,3032,3041` run $\ell \le 13$ in FP32 and promote **$\ell \ge 14$** to FP64; also Alg. 4 wrongly lists `fp32` as promoting to FP64. | **FAIL (`MAJ-01`)** | `code-auditor` |
| `C-027` | `tensor_fp16` dynamic row/column equilibration scaling for WMMA FP16 Tensor-Core Muffin-Tin GEMM | `s3_architecture.tex:19` | Verified in `src/gpu/taris_gpu.cu:2315-2368`: per-row max-norm scaling of `d_B` and per-column max-norm scaling of `d_W` before `__double2half` conversion and `wmma::mma_sync` FP32 accumulation, followed by exact rescaling (`precision == 3`). | **PASS** | `code-auditor` |
| `C-028` | TF32 cuBLAS Tensor-Core path (`CUBLAS_COMPUTE_32F_FAST_TF32`) in `mixed` / `fp32` modes | `s3_architecture.tex:19`, `s5_perf.tex` | Verified in `src/gpu/taris_gpu.cu:2306-2314` (`cublasGemmEx` with `CUDA_R_32F` and `CUBLAS_COMPUTE_32F_FAST_TF32`). | **PASS** | `code-auditor` |
| `C-029` | Zero-copy GPU device pointer handoff (`taris_tmatrix_export_device_views`) | `s3_architecture.tex:13,20`, `supp.tex` Table S2 | `taris_tmatrix_export_device_views` (`taris_gpu.cu:2875-2915`, `taris_api.cpp:695-745`) works and passes round-trip tests, **but** copies CPU-matched $t_\ell$ back via fresh `cudaMalloc` + `HtoD` rather than zero-copy in-place GPU matching. | **PARTIAL (`MAJ-03`)** | `code-auditor` |
| `C-030` | `export_msspec` writes PHAGEN-compatible `tmatrix.tl` (`fort.35`), `tmatrix.rad` (`fort.55`), and `cluster.clu` | `s3_architecture.tex:29-31` Table 1 | `cluster.clu` and `tmatrix.tl` 4-column `lmax` layout match Fortran `do_main.f`, **EXCEPT** `calculator.py:124` writes wrong `ipot = 1/2/3` (breaking real-potential IMFP damping) and `XAS` `tmatrix.rad` omits irregular blocks. | **FAIL (`CRIT-02`, `CRIT-03`)** | `code-auditor` |
| `C-031` | `export_edac` writes EDAC phase-shift / $t$-matrix files (with SO `delta_minus`) and `rmat` | `s3_architecture.tex:29-31` Table 1 | `calculator.py:194-229` & `io/edac.py` export `delta` and `delta_minus` (`ent.delta_minus` populated via bulk unpack), **but** drop `Im(k_eff)` and `write_rmat` (`edac.py:111`) ignores SO `e1_so`. | **PARTIAL (`MAJ-08`)** | `code-auditor` |
| `C-032` | `export_mscd` writes MSCD `phase.dat` and `radma.dat` | `s3_architecture.tex:29-31` Table 1 | Verified in `calculator.py:231-267` and `python/taris/io/mscd.py:1-190` (matches Chen/Van Hove MSCD headers and Bohr/eV units; uses `Re(k_eff)` and spin-averaged `e1`). | **PASS (note `MAJ-08`)** | `code-auditor` |
| `C-033` | `export_korringa` writes `taris.korringa_bundle/v1` `.npz` bundle | `s3_architecture.tex:29-31` Table 1, `supp.tex` Table S2 | Verified in `python/taris/io/korringa.py:1-145` (schema `taris.korringa_bundle/v1`, positions, prototypes, $k_{\mathrm{eff}}$, $t_\ell$, radial E1/E2; note sign/unit documentation `MIN-04`). | **PASS** | `code-auditor` |
| `C-034` | Presets `TarisConfig.for_ped`, `for_xas`, `for_leed`, `for_haxpes` | `s3_architecture.tex:23,42` Table 1 | `python/taris/config.py:204-286` defines `for_ped`, `for_xas`, `for_leed`, `for_aed`; **`for_haxpes` does not exist** (`AttributeError`). | **FAIL (`CRIT-07`)** | `code-auditor` |
| `C-035` | `README.md` Quickstart and surface carving examples execute as documented | `README.md:94-160` | All 3 examples crash (`lattice_a` -> `TypeError`; `ie=1` -> `TypeError`; `absorber="top"` -> `ValueError`). | **FAIL (`CRIT-07`)** | `code-auditor` |
| `C-036` | Surface slab/hemisphere/cylinder carver with adsorbate decoration & $Z=0$ empty-sphere Voronoi placement | `s3_architecture.tex:43` Table 1 | `python/taris/surface.py:1-310` works with `ase`; empty spheres live in `python/taris/muffintin.py:553-702` (no `empty_spheres.py` file) and require undeclared `scipy.spatial.Voronoi`. | **PARTIAL (`MAJ-10`)** | `code-auditor` |
| `C-037` | GP Bayesian optimizer (`optimize_muffintin`): Mode A optimizes 4 params $(r_{\min}, \alpha_{\mathrm{ES}}, \alpha_{\mathrm{at}}, \Delta\Vzero)$ on $E_{\mathrm{MT}}$ with LHS/Sobol init; Mode B uses callback | `s3_architecture.tex:44`, `supp.tex:250` Alg. 6 | `python/taris/optimize.py:216-221,391-400,447`: Mode A optimizes **3** params (no $\Delta\Vzero$), minimizes 4-term composite loss (not pure $E_{\mathrm{MT}}$), uses **Halton** sequence (not LHS/Sobol), and imports undeclared `scipy.linalg`. | **FAIL (`CRIT-04`, `MAJ-06`)** | `code-auditor` |
| `C-038` | Opt-in 3-level content-addressed SHA-256 cache (disabled by default; `cache=False` runs full uncached pipeline) | `s3_architecture.tex:45`, `s5_perf.tex:3`, `supp.tex:371` | `Calculator` defaults to `cache=True` (`MAJ-07`); Python L1 `_l1_scf` is unused in `Calculator`; and C++ `static ScfCache` stays **always on** even when `cache=False` (`CRIT-06`)! | **FAIL (`CRIT-06`, `MAJ-07`)** | `code-auditor` |
| `C-039` | Zero-dependency analytical 3D ray-tracing (`taris.viz`) with Fresnel glass empty spheres & 2D projections | `s3_architecture.tex:49`, `cover_letter.txt:32`, `supp.tex:388` | Analytical ray-sphere/cylinder solver is in `python/taris/viz.py:420-890`, **but** `viz.py:25-26` unconditionally imports third-party `PIL` (`Pillow`) and `scipy.spatial.ConvexHull` at top level! | **FAIL (`CRIT-04`)** | `code-auditor` |
| `C-040` | Interactive Textual TUI workbench (`taris tui`) with 6 tabs, Unicode Braille plots, half-block 3D preview & script export | `s3_architecture.tex:49`, `supp.tex:390-405` | Verified in `python/taris/tui/{app.py,builder.py,renderers.py}` (6 tabs, pure-Python `builder.py` script generator, Braille/half-block renderers), **but** `pip install "taris[tui]"` crashes without `scipy`+`Pillow` due to `CRIT-04`. | **PARTIAL (`CRIT-04`)** | `code-auditor` |
| `C-041` | 55 fixed-length $\mathrm{SO}(3)$-invariant structural and scattering ML descriptors | `s3_architecture.tex:48`, `supp.tex:386`, `cover_letter.txt:31` | `python/taris/descriptors.py:85` (`surface_exposure`) uses raw Cartesian `rel_cut[:, 2] > 0.25`, changing by **`55.6%`** (`1.0 -> 0.4444`) under a $90^\circ$ rotation! Feature count is `20` (Cluster), `50` (LEED), `55` (PED/XAS). | **FAIL (`MAJ-05`)** | `code-auditor` |
| `C-042` | NeXus / `NXxas`-compatible HDF5 archive export & batch aggregation (`taris.io.hdf5`) | `s3_architecture.tex:47`, `supp.tex:378-385` | Verified in `python/taris/io/hdf5.py:1-515` (`NXentry`/`NXinstrument`/`NXsample`/`NXdata` hierarchy, round-trip load, batch aggregator; `h5py` lazily imported). | **PASS** | `code-auditor` |
| `C-043` | NOMAD `entry_data` / `.archive.json` schema, parser plugin, and REST upload helper (`taris.io.nomad`) | `s3_architecture.tex:47`, `supp.tex:380-387` | Implemented in `python/taris/io/nomad.py:1-1065`, **except** `nomad.py:1025` fails loopback REST upload behind HTTP proxies (`CRIT-05`) and `nomad.py:55` advertises unsupported `mt_mode="voronoi"` (`CRIT-01`). | **PARTIAL (`CRIT-05`, `CRIT-01`)** | `code-auditor` |
| `C-044` | Six Tier-0 exact analytical and MMS convergence oracles (`src/core/oracles.cpp`, `benchmarks/run_tier0_analytical_oracles.py`) | `s4_validation.tex:3-23`, `supp.tex:260-318` | Verified in `src/core/oracles.cpp` & `test_oracles.cpp`: all 6 closed-form oracles (complex optical well, Dirac $-100\;\mathrm{Ry}$ well, hydrogenic Dirac+Stobbe, Pöschl--Teller, Slater Löwdin $\alpha_0$, RK4 $\mathcal{O}(h^4)$ MMS) are genuine independent analytical formulas and pass `< 10^{-4}..10^{-10}`. | **PASS** | `code-auditor` |
| `C-045` | 3D $\mathrm{SO}(3)$ rotation, translation, and atom-permutation invariance of $\Rmt, \Vzero, t_\ell, E_1$ to $< 10^{-12}$ | `supp.tex` Table S2 (`sec:si_hardening`) | Core C++ `build_muffintin` + `compute_tmatrix` + `compute_radial_integrals` are genuinely $\mathrm{SO}(3)$/translation/permutation invariant (`< 10^{-12}`), whereas `descriptors.py:85` breaks $\mathrm{SO}(3)$ invariance (`MAJ-05`). | **PASS (core) / FAIL (`descriptors.py`)** | `code-auditor` |
| `C-046` | Multi-thread OpenMP determinism (`OMP_NUM_THREADS=1` vs `4` / `14`, `< 10^{-13}`) | `supp.tex` Table S2 | Verified in `src/core/{atomic_scf.cpp,muffintin.cpp,continuum.cpp}` (prototype/energy index-partitioned OpenMP loops with deterministic per-slot writes, zero race conditions under ASan/UBSan). | **PASS** | `code-auditor` |
| `C-047` | Negative/adversarial C ABI & Python input guards (null pointers, $Z \notin [0,103]$, colliding atoms, $E \le 0$, NaN/Inf) | `supp.tex` Table S2 | Verified in `src/core/taris_api.cpp` and `tests/cpp/test_adversarial_abi.cpp` (clean error codes / `ValueError` without segfault or leak under ASan+UBSan), **except** non-absorber `absorber_proto_idx` silently returns `0+0j` (`CRIT-09`). | **PARTIAL (`CRIT-09`)** | `code-auditor` |
| `C-048` | Portable benchmark and test suite free of developer-local filesystem paths | CPiP Program Library standards | `tests/python/test_v011_analytical_oracles.py:124` and 5 `benchmarks/run_*.py` scripts hardcode `/home/mohammed/Desktop/...` and `.gemini/antigravity/...` paths. | **FAIL (`MIN-05`)** | `code-auditor` |

---

## 5. Prioritized Round-2 Engineering Fix Checklist (Dependency-Ordered)

1. **`CRIT-01` (True Norman Radii):** Implement radial charge-neutrality integration $\int_0^{R_{\mathrm{N},i}} \rho_{\mathrm{tot},i}(r)\,\dd r = Z_i$ in `src/core/muffintin.cpp` for `TARIS_MT_NORMAN`, and align `parse_mt_mode` / Table 1 / `nomad.py`.
2. **`CRIT-02` & `CRIT-03` (MsSpec `ipot` & XAS Radial Integrals):** Fix `ipot = 0` (real) vs. `1` (complex) in `calculator.py:124`; use the neutral ground-state initial core orbital (`hole_n=0`) in `radial_integrals.cpp` (Final-State Rule) + fractional `[r[i_mt], R_MT]` endpoint quadrature (`MIN-02`); implement irregular XAS double integrals (`dmxx1`, `qmxx1`) in `radial_integrals.cpp` and `io/msspec.py`; re-benchmark Cu `2p` XAS on identical cluster geometry & subshell.
3. **`CRIT-06` & `MAJ-07` (Honest Cache Control):** Add `taris_clear_scf_cache()` / `taris_set_scf_cache_enabled(int)` to C API so `Calculator(cache=False)` genuinely disables C++ `ScfCache`, and align default `cache` behavior with manuscript text.
4. **`CRIT-08`, `CRIT-09`, `MAJ-01`, `MAJ-02`, `MAJ-03` (Continuum & GPU Fidelity):** Replace `1/hypot` rescaling with exact IEEE-754 `ldexp` power-of-two rescaling (`CRIT-08`); fix non-absorber prototype / GPU $\ell > 6$ silent zeroing in `radial_integrals.cpp` & `taris_gpu.cu` (`CRIT-09`); unify $\ell \ge 14$ vs. $\ell > 14$ promotion cutoff, CPU/GPU Lagrange stencil order, device-view staging wording, and `max_unitarity_err` formula.
5. **`CRIT-04`, `CRIT-05`, `CRIT-07`, `MAJ-04`, `MAJ-05`, `MAJ-06`, `MAJ-08`–`MAJ-10`, `MIN-01`–`MIN-07` (Packaging, Tests, API & Docs):** Wire CMake build in `pyproject.toml`, lazy-import `scipy`/`PIL` (with pure-NumPy GP Cholesky fallback), add `testpaths = ["tests"]`, bypass loopback proxy in `nomad.py:1025`, fix `surface_exposure` to be truly $\mathrm{SO}(3)$-invariant, add `TarisConfig.for_haxpes` + fix all 3 `README.md` snippets, replace `"C23 ABI"` with `"C99/C11 ABI"`, guard `-O3` by CMake config, add `delta_minus` to C entry getter, remove hardcoded `/home/mohammed/...` paths, and sync SI Algorithms 1–6 verbatim with the code.
