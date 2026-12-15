# Taris `v0.1.1` Bulletproof Validation & Cross-Code Drop-In Report

## Cross-Code Drop-In Matrix (`Native` vs. `Taris` Drop-In)

| Case | System & Mode | Observable | `R_P` (I) | `R_P` (chi) | `R_1` | Pearson `r` |
|---|---|---|---|---|---|---|
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`order=3`) | 1D theta (0-76) | `0.1046` | `0.0631` | `0.1817` | `0.9497` |
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV (`theta=45`) | 1D phi (0-90) | `0.0469` | `0.0446` | `0.0818` | `0.9936` |
| **M1A (MsSpec)** | 42-at `Cu(001) 2p` @ 300 eV | **2D Stereogram (20x60)** | `0.0806` | — | `0.1473` | `0.9590` |
| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV (`cu4.ms`) | 1D theta (0-76) | `0.0188` | `0.0222` | `0.0279` | `0.9925` |
| **M1B (EDAC)** | 50-at `Cu(001) 2p` @ 297 eV | **2D Stereogram (20x60)** | `0.0049` | — | `0.0159` | `0.9989` |
| **M2 (MSCD phases only)** | `Cu(111) 3p` ARPEFS (`k=5.16..11.86`) | 1D `k`-scan | `0.1149` | `0.1183` | `0.0468` | `0.9134` (`chi`) |
| **M2 (MSCD full)** | `Cu(111) 3p` ARPEFS | 1D `k`-scan | `0.2242` | `0.1326` | `0.4400` | `0.8884` (`chi`) |
| **M3 (MsSpec)** | 42-at `Cu(001) 2p` @ **1200 eV** (`lmax=24`) | 1D theta (0-76) | `0.0388` | `0.0162` | `0.0759` | `0.9938` |
| **M4 (MsSpec)** | `MgO(001) O 1s` @ 400 eV (oxide, E1+E2) | 1D theta / **2D Stereo** | `0.0762` / `0.0381` | `0.1125` | `0.1432` / `0.0895` | `0.9541` / `0.9924` |
| **M5 (MsSpec)** | `Si(001) Si 2p` @ **100 eV** (low KE) | 1D theta (0-76) | `0.3188` | `0.2614` | `0.2322` | `0.9214` |
| **M6 (MsSpec)** | `Ag(001) Ag 3d` @ 400 eV (`d -> p,f`) | 1D theta (0-76) | `0.0337` | `0.0341` | `0.0815` | `0.9799` |
| **M7A (MsSpec)** | `W(001) W 4f` @ 500 eV (`f -> d,g`) | 1D theta (0-76) | `0.2515` | `0.1139` | `0.1552` | `0.9690` |
| **M7B (EDAC CDAD)** | 50-at `Cu(001) 2p` (`LCP - RCP`) | Phase-sign asym `A_CDAD` | — | — | sign=1.00 | **`0.9992`** |
| **M8 (EDAC LEED)** | 14-at `Cu(001)` (0,0) beam (`50..250 eV`) | `I(V)` curve | `0.0069` | — | `0.0378` | `0.9948` |
| **M10 (FEFF6L)** | 55-at `Cu(fcc) 1s` (`21.9..1524 eV`) | Backscatter `|f(180)|` / Fwd `|f(0)|` | `0.0570` / `0.7675` | — | `0.0944` / `0.0819` | `0.9676` / `0.9801` |

## M2 Experimental ARPEFS Anchor (`excupk01.txt` $\chi_{\mathrm{exp}}$)
- `MSCD Native` vs `Exp`: `R_P(chi) = 0.4650`, `r = 0.7180`
- `MSCD + Taris Phases` vs `Exp`: `R_P(chi) = 0.5037`, `r = 0.6409`
- `MSCD + Taris Full` vs `Exp`: `R_P(chi) = 0.5097`, `r = 0.6267`

## M9 Thermally Disordered Cluster Scaling & Peak Host RSS (`400 eV`)

| `N` Atoms | Unique Prototypes | Cold Wall Time (s) | Warm Wall Time (s) | Peak RSS (MB) | Determinism max |dt| |
|---|---|---|---|---|---|
| `10` | `10` | `0.356` | `0.294` | `188.1` | `0.00e+00` |
| `50` | `50` | `1.508` | `1.449` | `188.1` | `0.00e+00` |
| `200` | `200` | `13.199` | `14.189` | `343.4` | `0.00e+00` |
| `500` | `500` | `53.001` | `46.593` | `798.9` | `0.00e+00` |
