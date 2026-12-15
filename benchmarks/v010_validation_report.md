# Taris `v0.1.0` Validation & Multi-Code Drop-In Report

## Tier 1 — Analytical & Conservation Oracles
- Complex Bessel Wronskian max rel. error (`l <= 45`): `3.338e-15`
- Square-well NR RK4 vs analytical max phase error: `2.927e-12 rad`
- Real-XC optical-theorem unitarity (`NR`/`SR`/`SO`) max residual: `1.110e-16`
- `Cu 3p -> d` Cooper minimum ratio (peak / low-k dip): `0.08284 / 0.00640`

## Tier 2 — Same-Potential Parity (`EDAC Salvat::phases`)
- Executed: `True` | Summary: `{"executed": true, "max_abs_t_diff_sr": 0.049272233894943195, "mean_abs_t_diff_sr": 0.007872755536656948, "max_abs_t_diff_nr": 5.319464154782533e-05, "mean_abs_t_diff_nr": 2.8793754436143685e-05, "l0_taris_sr": [0.41192445433099667, 0.216595264817063], "l0_edac": [0.38203, 0.177428], "l2_taris_sr": [-0.19902407327662813, 0.04131773714653041], "l2_edac": [-0.206205, 0.0445007]}`

## Tier 3 & Tier 4 — Cross-Code Parity & Live Drop-In Diffraction Ablation

| Target Code | Case | Tier 3 Phase / T-Mat Metric | Pendry `R_P` | `R_1` | `R_2` | Pearson `r` |
|---|---|---|---|---|---|---|
| **MsSpec** (`PHAGEN` vs `Taris`) | Cu 2p @ 400 eV (`theta=0..70`) | mean `|dt|=0.0280` | `0.0641` | `0.0125` | `0.0002` | `0.8498` |
| **EDAC** (`native MT` vs `Taris`) | Cu 2p @ 297 eV (`cu3.ms`) | live `phases` + `rmat` injection | `0.0017` | `0.0074` | `0.0001` | `0.9997` |
| **MSCD** (`native` vs `Taris ps` + `MSCD rm`) | Cu(111)-3p ARPEFS (`k=5..12`) | mean `|d delta|=0.6839 rad` | `0.1158` | `0.0462` | `0.0056` | `0.9719` |
| **MSCD** (`native` vs full `Taris ps`+`rm`) | Cu(111)-3p ARPEFS (`k=5..12`) | core-hole relaxed `0..R_MT` | `0.2210` | `0.3943` | `0.3105` | `0.7692` |
