"""
Unit Tests for Geoid Height Solver & Orthometric Elevation Calculations
"""

import numpy as np
import pytest

from geodesy_core.geoid_solver import (
    GeoidGrid,
    GeoidSolver,
    create_egm2008_regional_grid,
    fit_hybrid_corrector,
    ellipsoidal_to_orthometric,
    orthometric_to_ellipsoidal,
)


def test_fundamental_height_relationship():
    """Verify H = h - N and h = H + N."""
    h = 145.682
    N = 25.340
    H = ellipsoidal_to_orthometric(h, N)
    assert np.isclose(H, 120.342, atol=1e-9)

    h_recovered = orthometric_to_ellipsoidal(H, N)
    assert np.isclose(h_recovered, h, atol=1e-9)


def test_geoid_grid_interpolation():
    """Test interpolation on a known analytic planar undulation grid."""
    # N(lat, lon) = 10.0 + 2.0 * (lat - 5.0) + 3.0 * (lon - (-1.0))
    lats = np.linspace(4.0, 7.0, 31)
    lons = np.linspace(-3.0, 1.0, 41)
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    n_values = 10.0 + 2.0 * (lat_grid - 5.0) + 3.0 * (lon_grid - (-1.0))

    grid = GeoidGrid(
        lat_min=4.0,
        lat_max=7.0,
        lon_min=-3.0,
        lon_max=1.0,
        lat_step=0.1,
        lon_step=0.1,
        values=n_values,
    )

    # Test at arbitrary point
    test_lat, test_lon = 5.45, -0.75
    expected_n = 10.0 + 2.0 * (5.45 - 5.0) + 3.0 * (-0.75 - (-1.0))

    n_bilinear = grid.interpolate_bilinear(test_lat, test_lon)
    n_bicubic = grid.interpolate_bicubic(test_lat, test_lon)

    assert np.isclose(n_bilinear, expected_n, atol=1e-4)
    assert np.isclose(n_bicubic, expected_n, atol=1e-4)


def test_egm2008_regional_grid_range():
    """Verify regional EGM2008 grid generation and physically realistic values."""
    grid = create_egm2008_regional_grid(lat_min=4.5, lat_max=7.5, lon_min=-2.5, lon_max=0.5)

    # Geoid undulation in Ghana generally ranges between 10m and 35m
    assert np.all(grid.values >= 10.0)
    assert np.all(grid.values <= 35.0)

    solver = GeoidSolver(grid=grid, method="bicubic")
    # Query at Accra (approx 5.60 N, -0.19 E)
    n_accra = solver.get_undulation(5.60, -0.19)
    assert 15.0 < n_accra < 25.0

    # Test orthometric conversion
    h_gps = 65.40
    H_ortho = solver.to_orthometric(h_gps, 5.60, -0.19)
    assert np.isclose(H_ortho, h_gps - n_accra, atol=1e-9)


def test_hybrid_gnss_leveling_corrector():
    """
    Fit a hybrid corrector surface to co-located benchmarks with simulated datum tilt.
    """
    grid = create_egm2008_regional_grid(lat_min=5.0, lat_max=7.0, lon_min=-2.0, lon_max=0.0)

    # Synthetic benchmarks with systematic local leveling datum tilt:
    # Delta N = 0.50 + 0.10 * (lat - 6.0) - 0.05 * (lon - (-1.0))
    bm_coords = [
        (5.2, -1.8), (5.2, -0.2), (6.8, -1.8), (6.8, -0.2),
        (6.0, -1.0), (5.6, -1.4), (6.4, -0.6)
    ]
    benchmarks = []
    for lat, lon in bm_coords:
        n_model = float(grid.interpolate_bicubic(lat, lon))
        delta = 0.50 + 0.10 * (lat - 6.0) - 0.05 * (lon - (-1.0))
        n_true = n_model + delta
        h_ellips = 100.0
        h_ortho = h_ellips - n_true  # so h - H = n_true
        benchmarks.append((lat, lon, h_ellips, h_ortho))

    corrector = fit_hybrid_corrector(benchmarks, grid, order=1)
    assert corrector.rmse < 1e-4

    # Test GeoidSolver equipped with corrector
    solver = GeoidSolver(grid=grid, corrector=corrector)
    n_corrected = solver.get_undulation(6.0, -1.0)
    n_base = grid.interpolate_bicubic(6.0, -1.0)

    # At (6.0, -1.0), delta should be exactly 0.50
    assert np.isclose(n_corrected - n_base, 0.50, atol=1e-3)
