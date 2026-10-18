# 📐 Geodesy-Datum-Toolkit (v1.0.0 Specification)
### High-Precision Geodetic Reference Frames, 3D Datum Transformations, Geoid Height Solver & Gauss-Markov Least-Squares Survey Network Adjustment Engine

## 1. Technical Mandate
Build a production-grade, pure-Python mathematical geodesy and GNSS survey adjustment package.
- High scientific and mathematical rigor (sub-millimeter numerical precision).
- Zero bloated C++ binary dependencies (pure Python with NumPy, SciPy, Matplotlib, Folium, Pandas).
- Comprehensive test coverage (>90% branch coverage with pytest).
- Interactive visualization (Folium Web GIS network map with 95% confidence error ellipses + publication-grade diagnostic plots).
- Clean CLI driver (`run_toolkit.py`).

## 2. Core Mathematical Modules to Implement in `src/geodesy_core/`:
1. `ellipsoid.py`:
   - Reference Ellipsoid definitions (WGS84, GRS80, Airy 1830, Clarke 1880 RGS, War Office, International 1924, Bessel 1841).
   - Radius of curvature in prime vertical ($N$) and meridian ($M$).
   - Geodetic $(\phi, \lambda, h) \leftrightarrow$ Geocentric Cartesian $(X, Y, Z)$ conversions (Bowring closed-form algorithm).
2. `datum_transform.py`:
   - 7-Parameter Bursa-Wolf (Helmert) 3D coordinate transformation:
     $$\mathbf{X}_{target} = \mathbf{T} + (1 + s) \mathbf{R} \mathbf{X}_{source}$$
   - Coordinate Frame Rotation convention vs Position Vector convention.
   - 10-Parameter Molodensky-Badekas transformation (with centroid reduction to eliminate parameter correlation).
   - Built-in calibrated parameter database (Ghana War Office / Accra Datum $\leftrightarrow$ WGS84, Canadian NAD27/CSRS, OSGB36, ITRF realizations).
3. `geoid_solver.py`:
   - Conversion of GNSS ellipsoidal height ($h$) to orthometric height ($H$): $H = h - N$.
   - Bilinear and bicubic spline interpolation over geoid undulation grids.
   - Built-in synthetic/calibrated EGM2008 regional grid generator and hybrid GNSS/leveling local height corrector.
4. `least_squares_network.py`:
   - 2D/3D Gauss-Markov Least-Squares Survey Network Adjustment:
     $$\mathbf{v} = \mathbf{A} \mathbf{\hat{x}} - \mathbf{l}, \quad \mathbf{\hat{x}} = (\mathbf{A}^T \mathbf{P} \mathbf{A})^{-1} \mathbf{A}^T \mathbf{P} \mathbf{l}$$
   - Observation equations for:
     * Distance baselines (GNSS / EDM)
     * Horizontal directions and azimuths
     * Leveling height differences
   - A posteriori variance factor $\hat{\sigma}_0^2$ and Chi-square ($\chi^2$) global test of goodness-of-fit.
   - Parameter covariance matrix $\mathbf{\Sigma}_{\hat{x}} = \hat{\sigma}_0^2 (\mathbf{A}^T \mathbf{P} \mathbf{A})^{-1}$.
   - Calculation of 95% confidence standard error ellipses (semi-major $a$, semi-minor $b$, orientation angle $\theta$) for each adjusted survey station.
   - Blunder / outlier detection via normalized Baarda data snooping ($w$-test).
5. `projections.py`:
   - Transverse Mercator / Universal Transverse Mercator (UTM) forward and inverse equations (Karney/Krüger high-order series).
   - Meridian convergence ($\gamma$) and grid scale factor ($k$).
   - Ghana National Grid (War Office Transverse Mercator - Projected Feet & Meters).
6. `visualizer.py`:
   - Interactive HTML Folium map rendering survey control pillars, baseline vectors, adjusted coordinates, and 95% error ellipses.
   - Publication-quality 4-panel diagnostic plot:
     * Panel A: Network geometry & observation residuals
     * Panel B: 95% confidence error ellipses
     * Panel C: Baarda normalized residual distribution ($w$-test)
     * Panel D: Geoid undulation ($N$) surface profile
7. `report_generator.py`:
   - Markdown and CSV engineering adjustment report with degrees of freedom, $\chi^2$ pass/fail verdict, coordinate list with standard deviations, and residual statistics.

## 3. Package Structure:
```
geodesy-datum-toolkit/
├── pyproject.toml
├── requirements.txt
├── README.md
├── LICENSE
├── run_toolkit.py
├── SPECIFICATION.md
├── src/
│   └── geodesy_core/
│       ├── __init__.py
│       ├── ellipsoid.py
│       ├── datum_transform.py
│       ├── geoid_solver.py
│       ├── least_squares_network.py
│       ├── projections.py
│       ├── visualizer.py
│       └── report_generator.py
├── tests/
│   ├── __init__.py
│   ├── test_ellipsoid.py
│   ├── test_datum_transform.py
│   ├── test_geoid_solver.py
│   ├── test_least_squares.py
│   └── test_projections.py
├── notebooks/
│   └── 01_network_adjustment_walkthrough.ipynb
└── output/
```
