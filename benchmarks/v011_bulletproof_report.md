# Taris `v0.1.1` Bulletproof Validation & Cross-Code Drop-In Report

## Cross-Code Drop-In Matrix (`Native` vs. `Taris` Drop-In)

| Case | System & Mode | Observable | `R_P` (I) | `R_P` (chi) | `R_1` | Pearson `r` |
|---|---|---|---|---|---|---|
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`order=3`) | 1D theta (0-76) | `0.1065` | `0.0446` | `0.1394` | `0.9691` |
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`theta=45`) | 1D phi (0-90) | `0.0281` | `0.0470` | `0.1116` | `0.9878` |
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV | **2D Stereogram (20x60)** | `0.0650` | — | `0.0992` | `0.9808` |
| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV (`cu4.ms`) | 1D theta (0-76) | `0.0188` | `0.0213` | `0.0237` | `0.9933` |
| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV | **2D Stereogram (20x60)** | `0.0043` | — | `0.0149` | `0.9990` |
| **M2 (MSCD phases only)** | `Cu(111) 3p` ARPEFS (`k=5.16..11.86`) | 1D `k`-scan | `0.1185` | `0.1218` | `0.0479` | `0.9102` (`chi`) |
| **M2 (MSCD full)** | `Cu(111) 3p` ARPEFS | 1D `k`-scan | `0.2512` | `0.1363` | `0.5083` | `0.8837` (`chi`) |
| **M3 (MsSpec)** | 42-at `Cu(001) 2p` @ **1200 eV** (`lmax=24`) | 1D theta (0-76) | `0.0299` | `0.0164` | `0.0752` | `0.9942` |
| **M4 (MsSpec)** | `MgO(001) O 1s` @ 400 eV (oxide, E1+E2) | 1D theta / **2D Stereo** | `0.0463` / `0.0231` | `0.0251` | `0.1082` / `0.0812` | `0.9791` / `0.9945` |
| **M5 (MsSpec)** | `Si(001) Si 2p` @ **100 eV** (low KE) | 1D theta (0-76) | `0.2141` | `0.1346` | `0.1848` | `0.9583` |
| **M6 (MsSpec)** | `Ag(001) Ag 3d` @ 400 eV (`d -> p,f`) | 1D theta (0-76) | `0.0260` | `0.0251` | `0.0879` | `0.9855` |
| **M7A (MsSpec)** | `W(001) W 4f` @ 500 eV (`f -> d,g`) | 1D theta (0-76) | `0.1948` | `0.0885` | `0.1598` | `0.9739` |
| **M7B (EDAC CDAD)** | 50-at `Cu(001) 2p` (`LCP - RCP`) | Phase-sign asym `A_CDAD` | — | — | sign=1.00 | **`0.9994`** |
| **M8 (EDAC LEED)** | 14-at `Cu(001)` (0,0) beam (`50..250 eV`) | `I(V)` curve | `0.0114` | — | `0.0362` | `0.9944` |
| **M10 (FEFF6L)** | 55-at `Cu(fcc) 1s` (`21.9..1524 eV`) | Backscatter `|f(180)|` / Fwd `|f(0)|` | `0.0182` / `0.9411` | — | `0.0231` / `0.0954` | `0.9982` / `0.9710` |

## M2 Experimental ARPEFS Anchor (`excupk01.txt` $\chi_{\mathrm{exp}}$)
- `MSCD Native` vs `Exp`: `R_P(chi) = 0.4650`, `r = 0.7180`
- `MSCD + Taris Phases` vs `Exp`: `R_P(chi) = 0.5046`, `r = 0.6384`
- `MSCD + Taris Full` vs `Exp`: `R_P(chi) = 0.5090`, `r = 0.6182`

## M9 Thermally Disordered Cluster Scaling & Peak Host RSS (`400 eV`)

| `N` Atoms | Unique Prototypes | Cold Wall Time (s) | Warm Wall Time (s) | Peak RSS (MB) | Determinism max |dt| |
|---|---|---|---|---|---|
| `10` | `10` | `0.060` | `0.031` | `477.2` | `0.00e+00` |
| `50` | `50` | `0.080` | `0.018` | `477.2` | `0.00e+00` |
| `200` | `200` | `0.117` | `0.163` | `477.2` | `0.00e+00` |
| `500` | `500` | `0.513` | `0.508` | `477.2` | `0.00e+00` |
| `1000` | `1000` | `1.717` | `1.236` | `477.2` | `0.00e+00` |
