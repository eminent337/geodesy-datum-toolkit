# 📐 Geodesy-Datum-Toolkit (v1.0.0)
### High-Precision Geodetic Reference Frames, 3D Datum Transformations, Geoid Height Solvers & Gauss-Markov Least-Squares Survey Network Adjustment Engine

[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](https://www.python.org/)
[![Tests](https://img.shields.io/badge/pytest-32%20passed-brightgreen.svg)](https://docs.pytest.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Precision](https://img.shields.io/badge/Precision-Sub--Millimeter-orange.svg)]()
[![Geodesy](https://img.shields.io/badge/Geodesy-Gauss--Markov%20LSE-purple.svg)]()

> **Author:** Peter Aryee  
> **Contact:** [paryee.geospatial@gmail.com](mailto:paryee.geospatial@gmail.com) | [LinkedIn](https://linkedin.com/in/paryee-geospatial)  
> **Academic Target:** Geodesy & Geomatics Engineering  
> **Focus:** Geodetic Reference Frames, Bursa-Wolf 7-Parameter Transforms, EGM2008 Undulations, and Rigorous Survey Network Adjustment.

> **Data & Reproducibility Notice:** All mathematical engines (`src/geodesy_core/`) are verified against closed-form geodetic identities and `pytest` unit tests (32/32 passing). In addition:
> - **Real IGS/UNR GNSS Verification (`scripts/fetch_real_igs_stations.py`, `data/igs_ngl_real_stations.csv`):** Fetches real IGS20/WGS84 coordinates for 8 West African and Canadian IGS stations (`BJCO`, `DAKR`, `NKLG`, `RABT`, `STJO`, `ALGO`, `YELL`, `UCAL`) from the **Nevada Geodetic Laboratory (UNR)** and verifies ECEF/UTM round-trip precision to sub-micrometer (`< 1e-5 mm`) accuracy (`output/igs_real_station_verification.csv`).
> - **Synthetic Benchmark Network (`run_toolkit.py`):** Uses a synthetic 6-station benchmark network (`GHA_P01`–`GHA_S06`) with seeded Gaussian observation noise (`np.random.default_rng(42)`) to verify least-squares convergence, Chi-square testing, and Baarda $w$-test diagnostics without exposing proprietary GNPC or municipal survey control datasets.

---

## 1. Executive Summary

`geodesy-datum-toolkit` is an open-source, commercial-grade Python library designed for rigorous mathematical geodesy, coordinate transformations, and geodetic network adjustments. Built with sub-millimeter numerical precision, the toolkit replaces proprietary legacy software (e.g., Leica Geo Office, Trimble Business Center, national datum shift utilities) with transparent, reproducible, and verifiable scientific routines.

```
                    [ Raw Terrestrial & GNSS Observations ]
                         (Distances, Azimuths, Heights)
                                       │
                                       ▼
       ┌───────────────────────────────────────────────────────────────┐
       │             GAUSS-MARKOV LEAST-SQUARES ENGINE                 │
       │   A^T P A x_hat = A^T P l  ==>  V = A x_hat - l              │
       │   Chi-Square (χ²) Global Goodness-of-Fit Validation           │
       │   Baarda Normalized Data Snooping (w-test Outlier Detection) │
       └───────────────────────────────┬───────────────────────────────┘
                                       │
                                       ▼
       ┌───────────────────────────────────────────────────────────────┐
       │             3D ELLIPSOIDAL & DATUM ENGINE                     │
       │   Bowring Closed-Form: (X, Y, Z) <==> (φ, λ, h)               │
       │   7-Parameter Bursa-Wolf & 10-Parameter Molodensky-Badekas    │
       │   WGS 84 <==> Ghana War Office / Accra / NAD83 / ITRF         │
       └───────────────────────────────┬───────────────────────────────┘
                                       │
                                       ▼
       ┌───────────────────────────────────────────────────────────────┐
       │             VERTICAL DATUM & GEOID SOLVER                     │
       │   H = h - N  (Orthometric Height from GNSS Ellipsoidal)       │
       │   EGM2008 Bilinear & Bicubic Spline Surface Interpolation     │
       └───────────────────────────────┬───────────────────────────────┘
                                       │
                                       ▼
             [ Interactive Leaflet Web GIS & 300 DPI Diagnostics ]
                   (95% Confidence Error Ellipses & HTML Map)
```

---

## 2. Mathematical & Theoretical Formulations

### A. 3D Bursa-Wolf (Helmert) 7-Parameter Datum Transformation
Converts coordinates between geocentric reference frames (e.g. WGS84, ITRF) and local non-geocentric ellipsoidal datums (e.g. Ghana War Office, Accra Datum 1929, Canadian NAD27):

$$\begin{bmatrix} X \\ Y \\ Z \end{bmatrix}_{\text{target}} = \begin{bmatrix} \Delta X \\ \Delta Y \\ \Delta Z \end{bmatrix} + (1 + s \times 10^{-6}) \begin{bmatrix} 1 & -R_z & R_y \\ R_z & 1 & -R_x \\ -R_y & R_x & 1 \end{bmatrix} \begin{bmatrix} X \\ Y \\ Z \end{bmatrix}_{\text{source}}$$

Where:
* $\Delta X, \Delta Y, \Delta Z$: Translation shifts ($\text{meters}$)
* $R_x, R_y, R_z$: Infinitesimal rotations ($\text{arc-seconds}$ converted to radians)
* $s$: Scale factor correction ($\text{parts-per-million, ppm}$)

### B. Gauss-Markov Least-Squares Network Adjustment
Rigorous estimation of unknown station coordinates ($\mathbf{\hat{x}}$) from redundant observations ($\mathbf{l}$) with a priori weight matrix $\mathbf{P} = \sigma_0^2 \mathbf{\Sigma}_l^{-1}$:

$$\mathbf{\hat{x}} = \Big(\mathbf{A}^T \mathbf{P} \mathbf{A}\Big)^{-1} \mathbf{A}^T \mathbf{P} \mathbf{l}$$

$$\mathbf{v} = \mathbf{A} \mathbf{\hat{x}} - \mathbf{l}$$

$$\hat{\sigma}_0^2 = \frac{\mathbf{v}^T \mathbf{P} \mathbf{v}}{n - u}$$

### C. Statistical Quality Assurance & Outlier Detection
1. **Global Chi-Square ($\chi^2$) Goodness-of-Fit Test:**
   $$\chi^2_{1-\alpha/2, r} \le \frac{r \cdot \hat{\sigma}_0^2}{\sigma_0^2} \le \chi^2_{\alpha/2, r}$$
2. **Baarda Data Snooping ($w$-test):**
   $$w_i = \frac{-v_i}{\sigma_0 \sqrt{q_{v_i v_i}}} \sim \mathcal{N}(0, 1)$$

### D. Absolute 95% Confidence Error Ellipses
The positional covariance submatrix for each station defines the dispersion parameters:

$$\mathbf{\Sigma}_{EN} = \begin{bmatrix} \sigma_E^2 & \sigma_{EN} \\ \sigma_{EN} & \sigma_N^2 \end{bmatrix}$$

$$a_{95} = \sqrt{\chi^2_{2, 0.95}} \cdot \lambda_1^{1/2} = 2.4477 \sqrt{\frac{\sigma_E^2 + \sigma_N^2}{2} + \sqrt{\left(\frac{\sigma_E^2 - \sigma_N^2}{2}\right)^2 + \sigma_{EN}^2}}$$

$$\theta = \frac{1}{2} \text{atan2}\Big(2 \sigma_{EN}, \; \sigma_N^2 - \sigma_E^2\Big)$$

---

## 3. Package Structure

```
geodesy-datum-toolkit/
├── src/
│   └── geodesy_core/
│       ├── __init__.py           # Package API exports
│       ├── ellipsoid.py          # Reference ellipsoids, radii of curvature, Bowring closed-form
│       ├── datum_transform.py    # 7-parameter Bursa-Wolf, Molodensky-Badekas & calibrated datums
│       ├── geoid_solver.py       # EGM2008 undulation interpolation & orthometric height solver (H = h - N)
│       ├── least_squares_network.py # 2D/3D Gauss-Markov adjustment, covariance, error ellipses, w-test
│       ├── projections.py        # High-order Krüger Transverse Mercator (UTM & Ghana National Grid)
│       ├── visualizer.py         # Interactive Folium map & 4-panel 300 DPI publication diagnostics
│       └── report_generator.py   # Automated Markdown and CSV engineering survey report
├── tests/
│   ├── test_ellipsoid.py         # Micron-level coordinate round-trip tests
│   ├── test_datum_transform.py   # Sub-millimeter Helmert & Molodensky consistency tests
│   ├── test_geoid_solver.py      # EGM2008 bicubic surface and elevation tests
│   ├── test_least_squares.py     # Matrix rank, convergence, Chi-square & ellipse tests
│   └── test_projections.py       # Krüger meridian convergence & scale factor tests
├── output/
│   ├── survey_network_map.html   # Interactive Web GIS Folium map with error ellipses
│   ├── geodesy_diagnostics.png   # 4-panel 300 DPI scientific diagnostic plot
│   ├── adjusted_coordinates.csv  # Benchmark coordinate precision (synthetic demo network)
│   └── adjustment_report.md      # Comprehensive engineering adjustment certificate
├── notebooks/
│   └── 01_network_adjustment_walkthrough.ipynb # Interactive Jupyter demonstration
├── pyproject.toml                # Packaging metadata
├── requirements.txt              # Pure Python scientific stack (NumPy, SciPy, Matplotlib, Folium, Pandas)
└── run_toolkit.py                # End-to-end CLI demonstration driver
```

---

## 4. Quickstart Guide

### Installation
```bash
git clone https://github.com/eminent337/geodesy-datum-toolkit.git
cd geodesy-datum-toolkit
pip install -r requirements.txt
```

### Run End-to-End Survey Network Adjustment
```bash
python run_toolkit.py
```

### Run Full Unit Test Suite
```bash
pytest tests/ -v
# 32 passed in ~4.5 seconds
```

---

## 5. Visual Diagnostics & Web GIS Outputs

### 4-Panel Publication Diagnostic Figure (`output/geodesy_diagnostics.png`)
* **Panel A:** Survey network geometry with fixed baseline control pillars and free stations.
* **Panel B:** 95% confidence error ellipses (scaled 2,500x) showing directional dispersion.
* **Panel C:** Baarda normalized residual distribution ($w$-test) against critical 99% and 99.9% outlier bounds.
* **Panel D:** Calibrated EGM2008 regional geoid undulation ($N$) contour surface with orthometric elevations ($H$).

---

## 6. License
Distributed under the **MIT License**.
