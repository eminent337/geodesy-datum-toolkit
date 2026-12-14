# 📐 Geodetic Survey Network Adjustment Report
**Project:** Synthetic Benchmark 3D Geodetic Network (Demo Fixture)  
**Execution Timestamp:** 2026-10-18 08:13:00  
**Software Engine:** `geodesy-datum-toolkit v1.0.0` (Rigorous Gauss-Markov Least-Squares Engine)  

---

## 1. Executive Adjustment Summary
| Metric | Value | Reference / Notes |
| :--- | :--- | :--- |
| **Convergence Status** | `CONVERGED` | Sub-millimeter position stabilization (3 iterations) |
| **Total Observations (n)** | `30` | Distance baselines, azimuths, leveling differences |
| **Unknown Parameters (u)** | `12` | Coordinate state vector dimensions |
| **Degrees of Freedom (r = n - u)** | `18` | Network redundancy index |
| **Weighted Residuals Sum ($V^T P V$)** | `12.1282` | Quadratic form of observational residuals |
| **A Posteriori Variance Factor ($\hat{\sigma}_0^2$)** | `0.6738` | Ratio to a priori variance ($\sigma_0^2 = 1.0$) |
| **Standard Error of Unit Weight ($\hat{\sigma}_0$)** | `0.8208` | Dispersion scale factor |


## 2. Global Chi-Square ($\chi^2$) Goodness-of-Fit Test
- **Significance Level ($\alpha$):** 5.0% (Two-tailed)
- **Test Statistic ($T = V^T P V$):** `12.1282`
- **Critical Acceptance Range:** `[8.2307, 31.5264]`
- **Global Test Verdict:** **PASSED (Accept Null Hypothesis $H_0$)**
- **Statistical Conclusion:** The observational errors are statistically consistent with a priori stochastic models.

## 3. Geodetic Reference Frame & Projection Specifications
- **Reference Ellipsoid:** WGS 84 (EPSG:7030) / War Office Accra (EPSG:7029)
- **Coordinate Projection:** Universal Transverse Mercator (UTM Zone 30N) & Ghana National Grid
- **Vertical Datum / Geoid Model:** EGM2008 Calibrated West Africa / Ghana Regional Grid
- **Orthometric Elevation Relation:** $H = h - N$ (Leveling benchmark calibrated)

## 4. Adjusted Station Coordinates & Empirical Precision
| Station | Status | Easting (m) | Northing (m) | Ellips. h (m) | Geoid N (m) | Ortho. H (m) | $\sigma_E$ (mm) | $\sigma_N$ (mm) | $\sigma_H$ (mm) | Latitude (deg) | Longitude (deg) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `GHA_P01` | **FIXED** | `810250.000` | `620500.000` | ` 65.450` | `19.851` | ` 45.599` | `  0.0` | `  0.0` | `  0.0` | `  5.606973` | ` -0.199649` |
| `GHA_P02` | **FIXED** | `825400.000` | `635100.000` | `142.800` | `20.244` | `122.556` | `  0.0` | `  0.0` | `  0.0` | `  5.738206` | ` -0.062354` |
| `GHA_S03` | FREE | `814200.008` | `642800.004` | `420.150` | `20.678` | `399.472` | `  5.1` | `  3.3` | `  1.4` | `  5.808287` | ` -0.163034` |
| `GHA_S04` | FREE | `798600.010` | `668400.001` | `215.298` | `20.989` | `194.309` | ` 12.3` | `  6.9` | `  1.9` | `  6.040305` | ` -0.302657` |
| `GHA_S05` | FREE | `789500.004` | `638900.005` | ` 85.600` | `20.708` | ` 64.891` | `  5.7` | `  8.0` | `  1.7` | `  5.774119` | ` -0.386053` |
| `GHA_S06` | FREE | `831200.010` | `653699.996` | `110.500` | `20.333` | ` 90.168` | `  8.6` | `  5.1` | `  1.7` | `  5.905966` | ` -0.009152` |


## 5. Absolute 95% Confidence Error Ellipses
| Station | Semi-Major $a_{95}$ (mm) | Semi-Minor $b_{95}$ (mm) | Azimuth $\theta$ (deg) | $\sigma_E$ (mm) | $\sigma_N$ (mm) | $\sigma_{EN}$ ($\text{mm}^2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `GHA_S03` | ` 12.81` | `  7.53` | ` 71.7°` | ` 5.06` | ` 3.35` | `  5.33` |
| `GHA_S04` | ` 32.87` | ` 10.48` | ` 64.9°` | `12.29` | ` 6.90` | ` 62.29` |
| `GHA_S05` | ` 22.41` | `  9.02` | ` 31.7°` | ` 5.74` | ` 8.03` | ` 31.41` |
| `GHA_S06` | ` 22.92` | `  8.87` | `114.6°` | ` 8.65` | ` 5.10` | `-28.20` |


## 6. Observation Residuals & Baarda Data Snooping ($w$-test)
| Obs ID | Type | From | To | Observed | Computed | Residual (mm) | $\sigma_{obs}$ | Redundancy ($r_i$) | Normalized $w$ | Outlier Flag |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `DIST_01` | `distance` | `GHA_P01` | `GHA_P02` | 21040.0229 m | 21040.0214 m | `-1.52 mm` | `5.0 mm` | `1.000` | `0.30` | CLEAN |
| `AZIM_01` | `azimuth` | `GHA_P01` | `GHA_P02` | 46.0588° | 46.0591° | `0.02"` | `1.2"` | `1.000` | `-1.04` | CLEAN |
| `LEVL_01` | `height_diff` | `GHA_P01` | `GHA_P02` | 77.3523 m | 77.3500 m | `-2.25 mm` | `3.0 mm` | `1.000` | `0.75` | CLEAN |
| `DIST_02` | `distance` | `GHA_P01` | `GHA_S03` | 22647.1348 m | 22647.1357 m | `0.96 mm` | `5.0 mm` | `0.199` | `-0.43` | CLEAN |
| `AZIM_02` | `azimuth` | `GHA_P01` | `GHA_S03` | 10.0440° | 10.0446° | `0.04"` | `1.2"` | `0.998` | `-2.01` | CLEAN |
| `LEVL_02` | `height_diff` | `GHA_P01` | `GHA_S03` | 354.6961 m | 354.7000 m | `3.92 mm` | `3.0 mm` | `0.682` | `-1.58` | CLEAN |
| `DIST_03` | `distance` | `GHA_P01` | `GHA_S05` | 27733.0585 m | 27733.0585 m | `-0.07 mm` | `5.0 mm` | `0.072` | `0.05` | CLEAN |
| `AZIM_03` | `azimuth` | `GHA_P01` | `GHA_S05` | 311.5648° | 311.5649° | `0.01"` | `1.2"` | `0.995` | `-0.35` | CLEAN |
| `LEVL_03` | `height_diff` | `GHA_P01` | `GHA_S05` | 20.1499 m | 20.1497 m | `-0.28 mm` | `3.0 mm` | `0.515` | `0.13` | CLEAN |
| `DIST_04` | `distance` | `GHA_P02` | `GHA_S03` | 13591.5372 m | 13591.5373 m | `0.05 mm` | `5.0 mm` | `0.049` | `-0.04` | CLEAN |
| `AZIM_04` | `azimuth` | `GHA_P02` | `GHA_S03` | 304.5088° | 304.5086° | `-0.02"` | `1.2"` | `0.995` | `0.78` | CLEAN |
| `LEVL_04` | `height_diff` | `GHA_P02` | `GHA_S03` | 277.3523 m | 277.3500 m | `-2.32 mm` | `3.0 mm` | `0.682` | `0.94` | CLEAN |
| `DIST_05` | `distance` | `GHA_P02` | `GHA_S06` | 19483.3265 m | 19483.3257 m | `-0.80 mm` | `5.0 mm` | `0.150` | `0.41` | CLEAN |
| `AZIM_05` | `azimuth` | `GHA_P02` | `GHA_S06` | 17.3193° | 17.3190° | `-0.02"` | `1.2"` | `0.990` | `1.04` | CLEAN |
| `LEVL_05` | `height_diff` | `GHA_P02` | `GHA_S06` | -32.2986 m | -32.2999 m | `-1.32 mm` | `3.0 mm` | `0.515` | `0.61` | CLEAN |
| `DIST_06` | `distance` | `GHA_S03` | `GHA_S04` | 29978.6548 m | 29978.6549 m | `0.12 mm` | `5.0 mm` | `0.154` | `-0.06` | CLEAN |
| `AZIM_06` | `azimuth` | `GHA_S03` | `GHA_S04` | 328.6430° | 328.6429° | `-0.01"` | `1.2"` | `0.995` | `0.37` | CLEAN |
| `LEVL_06` | `height_diff` | `GHA_S03` | `GHA_S04` | -204.8529 m | -204.8520 m | `0.86 mm` | `3.0 mm` | `0.545` | `-0.39` | CLEAN |
| `DIST_07` | `distance` | `GHA_S03` | `GHA_S05` | 25006.0037 m | 25006.0037 m | `0.03 mm` | `5.0 mm` | `0.072` | `-0.02` | CLEAN |
| `AZIM_07` | `azimuth` | `GHA_S03` | `GHA_S05` | 261.0274° | 261.0274° | `0.00"` | `1.2"` | `0.996` | `-0.06` | CLEAN |
| `LEVL_07` | `height_diff` | `GHA_S03` | `GHA_S05` | -334.5506 m | -334.5503 m | `0.21 mm` | `3.0 mm` | `0.561` | `-0.09` | CLEAN |
| `DIST_08` | `distance` | `GHA_S03` | `GHA_S06` | 20194.3027 m | 20194.3035 m | `0.76 mm` | `5.0 mm` | `0.209` | `-0.33` | CLEAN |
| `AZIM_08` | `azimuth` | `GHA_S03` | `GHA_S06` | 57.3334° | 57.3330° | `-0.02"` | `1.2"` | `0.994` | `1.16` | CLEAN |
| `LEVL_08` | `height_diff` | `GHA_S03` | `GHA_S06` | -309.6505 m | -309.6499 m | `0.53 mm` | `3.0 mm` | `0.561` | `-0.24` | CLEAN |
| `DIST_09` | `distance` | `GHA_S04` | `GHA_S05` | 30871.6677 m | 30871.6677 m | `0.02 mm` | `5.0 mm` | `0.051` | `-0.01` | CLEAN |
| `AZIM_09` | `azimuth` | `GHA_S04` | `GHA_S05` | 197.1435° | 197.1437° | `0.01"` | `1.2"` | `0.996` | `-0.39` | CLEAN |
| `LEVL_09` | `height_diff` | `GHA_S04` | `GHA_S05` | -129.6984 m | -129.6983 m | `0.07 mm` | `3.0 mm` | `0.470` | `-0.04` | CLEAN |
| `DIST_10` | `distance` | `GHA_S04` | `GHA_S06` | 35761.0141 m | 35761.0140 m | `-0.08 mm` | `5.0 mm` | `0.088` | `0.05` | CLEAN |
| `AZIM_10` | `azimuth` | `GHA_S04` | `GHA_S06` | 114.2717° | 114.2716° | `-0.01"` | `1.2"` | `0.996` | `0.40` | CLEAN |
| `LEVL_10` | `height_diff` | `GHA_S04` | `GHA_S06` | -104.7987 m | -104.7979 m | `0.79 mm` | `3.0 mm` | `0.470` | `-0.38` | CLEAN |

