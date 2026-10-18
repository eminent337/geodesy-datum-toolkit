"""
Unit Tests for Transverse Mercator & Geodetic Projections Engine
"""

import numpy as np
import pytest

from geodesy_core.projections import (
    TransverseMercator,
    utm_forward,
    utm_inverse,
    utm_zone_from_lon,
    utm_central_meridian,
    ghana_national_grid_forward,
    ghana_national_grid_inverse,
    GOLD_COAST_FOOT_TO_METER,
)
from geodesy_core.ellipsoid import WGS84, WAR_OFFICE


def test_utm_zone_calculation():
    """Verify UTM zone and central meridian calculations."""
    assert utm_zone_from_lon(-0.2) == 30      # Accra / London
    assert utm_central_meridian(30) == -3.0   # Central meridian for Zone 30

    assert utm_zone_from_lon(139.7) == 54     # Tokyo
    assert utm_central_meridian(54) == 141.0

    assert utm_zone_from_lon(-74.0) == 18     # New York
    assert utm_central_meridian(18) == -75.0


def test_utm_forward_inverse_round_trip():
    """
    Verify sub-millimeter (< 0.1 mm) round-trip precision for UTM forward and inverse.
    """
    test_points = [
        (5.6037, -0.1870),    # Accra
        (5.5500, -3.0000),    # Exactly on Central Meridian of Zone 30 (-3.0)
        (6.5000, -1.5000),    # Kumasi, Ghana
        (51.5074, -0.1278),   # London
        (35.6762, 139.6503),  # Tokyo
    ]

    for lat, lon in test_points:
        e, n, zone, conv, k = utm_forward(lat, lon, ellipsoid=WGS84)
        lat_rec, lon_rec, conv_rec, k_rec = utm_inverse(e, n, zone=zone, ellipsoid=WGS84)

        assert np.isclose(lat, lat_rec, atol=1e-8)
        assert np.isclose(lon, lon_rec, atol=1e-8)
        assert np.isclose(conv, conv_rec, atol=1e-6)
        assert np.isclose(k, k_rec, atol=1e-6)


def test_utm_properties_on_central_meridian():
    """
    On the central meridian, Easting must equal 500,000m,
    meridian convergence must be 0.0, and scale factor must be 0.9996.
    """
    cm = -3.0  # Zone 30
    lat = 6.0
    e, n, zone, conv, k = utm_forward(lat, cm, zone=30, ellipsoid=WGS84)

    assert np.isclose(e, 500000.0, atol=1e-6)
    assert np.isclose(conv, 0.0, atol=1e-9)
    assert np.isclose(k, 0.9996, atol=1e-9)


def test_ghana_national_grid_origin():
    """
    At the origin of Ghana National Grid:
    Lat = 4 deg 40' N, Lon = 1 deg 00' W
    Easting must equal false easting (900,000 Gold Coast Feet = 274319.739 m),
    Northing must equal 0.0 m, convergence must equal 0.0.
    """
    lat_0 = 4.0 + 40.0 / 60.0  # 4.666666667 N
    lon_0 = -1.0               # 1.0 W

    e_m, n_m, conv, k = ghana_national_grid_forward(lat_0, lon_0, in_feet=False)

    assert np.isclose(e_m, 900000.0 * GOLD_COAST_FOOT_TO_METER, atol=1e-4)
    assert np.isclose(n_m, 0.0, atol=1e-4)
    assert np.isclose(conv, 0.0, atol=1e-7)
    assert np.isclose(k, 0.99975, atol=1e-7)

    # In Gold Coast Feet
    e_ft, n_ft, _, _ = ghana_national_grid_forward(lat_0, lon_0, in_feet=True)
    assert np.isclose(e_ft, 900000.0, atol=1e-3)
    assert np.isclose(n_ft, 0.0, atol=1e-3)


def test_ghana_national_grid_round_trip():
    """Verify round-trip for Ghana National Grid in both meters and feet."""
    test_coords = [
        (5.55, -0.20),   # Accra
        (6.68, -1.62),   # Kumasi
        (4.90, -1.75),   # Takoradi
        (9.40, -0.85),   # Tamale
    ]

    for lat, lon in test_coords:
        # In meters
        e_m, n_m, _, _ = ghana_national_grid_forward(lat, lon, in_feet=False)
        lat_rec_m, lon_rec_m, _, _ = ghana_national_grid_inverse(e_m, n_m, in_feet=False)

        assert np.isclose(lat, lat_rec_m, atol=1e-8)
        assert np.isclose(lon, lon_rec_m, atol=1e-8)

        # In feet
        e_ft, n_ft, _, _ = ghana_national_grid_forward(lat, lon, in_feet=True)
        lat_rec_ft, lon_rec_ft, _, _ = ghana_national_grid_inverse(e_ft, n_ft, in_feet=True)

        assert np.isclose(lat, lat_rec_ft, atol=1e-8)
        assert np.isclose(lon, lon_rec_ft, atol=1e-8)
