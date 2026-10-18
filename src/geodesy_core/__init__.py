"""
Geodesy Datum Toolkit
=====================
High-Precision Geodetic Reference Frames, 3D Datum Transformations,
Geoid Height Solver & Gauss-Markov Least-Squares Survey Network Adjustment Engine.
"""

from .ellipsoid import (
    Ellipsoid,
    WGS84,
    GRS80,
    AIRY1830,
    CLARKE1880,
    WAR_OFFICE,
    INTL1924,
    BESSEL1841,
    ELLIPSOIDS,
    geodetic_to_cartesian,
    cartesian_to_geodetic,
    prime_vertical_radius,
    meridian_radius,
    mean_curvature_radius,
)

from .datum_transform import (
    Helmert7Param,
    MolodenskyBadekas10Param,
    bursa_wolf_transform,
    molodensky_badekas_transform,
    estimate_helmert_7param,
    estimate_molodensky_badekas,
    CALIBRATED_DATUM_PARAMS,
)

from .geoid_solver import (
    GeoidGrid,
    GeoidSolver,
    create_egm2008_regional_grid,
    fit_hybrid_corrector,
    ellipsoidal_to_orthometric,
    orthometric_to_ellipsoidal,
)

from .projections import (
    TransverseMercator,
    utm_forward,
    utm_inverse,
    ghana_national_grid_forward,
    ghana_national_grid_inverse,
)

from .least_squares_network import (
    NetworkAdjustment,
    Station,
    Observation,
    AdjustmentResult,
    ErrorEllipse,
)

from .visualizer import (
    generate_network_folium_map,
    plot_diagnostics_panel,
)

from .report_generator import (
    generate_markdown_report,
    export_coordinates_to_csv,
)

__version__ = "1.0.0"
__all__ = [
    "Ellipsoid",
    "WGS84",
    "GRS80",
    "AIRY1830",
    "CLARKE1880",
    "WAR_OFFICE",
    "INTL1924",
    "BESSEL1841",
    "ELLIPSOIDS",
    "geodetic_to_cartesian",
    "cartesian_to_geodetic",
    "prime_vertical_radius",
    "meridian_radius",
    "mean_curvature_radius",
    "Helmert7Param",
    "MolodenskyBadekas10Param",
    "bursa_wolf_transform",
    "molodensky_badekas_transform",
    "estimate_helmert_7param",
    "estimate_molodensky_badekas",
    "CALIBRATED_DATUM_PARAMS",
    "GeoidGrid",
    "GeoidSolver",
    "create_egm2008_regional_grid",
    "fit_hybrid_corrector",
    "ellipsoidal_to_orthometric",
    "orthometric_to_ellipsoidal",
    "TransverseMercator",
    "utm_forward",
    "utm_inverse",
    "ghana_national_grid_forward",
    "ghana_national_grid_inverse",
    "NetworkAdjustment",
    "Station",
    "Observation",
    "AdjustmentResult",
    "ErrorEllipse",
    "generate_network_folium_map",
    "plot_diagnostics_panel",
    "generate_markdown_report",
    "export_coordinates_to_csv",
]
