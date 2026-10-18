"""
Unit Tests for Reference Ellipsoid and Bowring Coordinate Conversions
"""

import numpy as np
import pytest

from geodesy_core.ellipsoid import (
    WGS84,
    GRS80,
    AIRY1830,
    CLARKE1880,
    WAR_OFFICE,
    INTL1924,
    BESSEL1841,
    ELLIPSOIDS,
    prime_vertical_radius,
    meridian_radius,
    mean_curvature_radius,
    geodetic_to_cartesian,
    cartesian_to_geodetic,
)


def test_ellipsoid_derived_parameters():
    """Verify standard geodetic relationships for WGS84."""
    # a, b, f relationship: b = a * (1 - f)
    assert np.isclose(WGS84.b, WGS84.a * (1.0 - WGS84.f), atol=1e-9)

    # e^2 = 2f - f^2
    f = WGS84.f
    assert np.isclose(WGS84.e2, 2.0 * f - f * f, atol=1e-15)

    # e'^2 = e^2 / (1 - e^2)
    assert np.isclose(WGS84.e_prime2, WGS84.e2 / (1.0 - WGS84.e2), atol=1e-15)

    # c = a^2 / b
    assert np.isclose(WGS84.c, (WGS84.a ** 2) / WGS84.b, atol=1e-9)

    # Known WGS84 semi-minor axis b ~ 6356752.314245 m
    assert np.isclose(WGS84.b, 6356752.314245, atol=1e-4)


def test_multiple_ellipsoids_registered():
    """Verify that all standard ellipsoids are defined with positive axes and flattening."""
    for name, ell in ELLIPSOIDS.items():
        assert ell.a > 6370000.0
        assert ell.b < ell.a
        assert ell.f > 0.003
        assert ell.inv_f > 290.0


def test_curvature_radii():
    """Test curvature radii at equator and pole for WGS84."""
    # At equator (phi = 0): N(0) = a, M(0) = a * (1 - e^2) = b^2 / a
    n_eq = prime_vertical_radius(0.0, WGS84)
    m_eq = meridian_radius(0.0, WGS84)
    rm_eq = mean_curvature_radius(0.0, WGS84)

    assert np.isclose(n_eq, WGS84.a, atol=1e-9)
    assert np.isclose(m_eq, WGS84.b ** 2 / WGS84.a, atol=1e-9)
    assert np.isclose(rm_eq, np.sqrt(n_eq * m_eq), atol=1e-9)

    # At poles (phi = 90): N(90) = M(90) = a^2 / b = c
    n_pole = prime_vertical_radius(90.0, WGS84)
    m_pole = meridian_radius(90.0, WGS84)

    assert np.isclose(n_pole, WGS84.c, atol=1e-9)
    assert np.isclose(m_pole, WGS84.c, atol=1e-9)


@pytest.mark.parametrize("lat, lon, h", [
    (0.0, 0.0, 0.0),                     # Prime Meridian / Equator
    (5.6037, -0.1870, 45.2),             # Accra, Ghana
    (51.5074, -0.1278, 15.0),            # London, UK
    (35.6762, 139.6503, 40.5),           # Tokyo, Japan
    (27.9881, 86.9250, 8848.86),         # Mount Everest
    (-31.5, -68.5, -400.0),              # Negative elevation
    (89.9999, 45.0, 100.0),              # Near North Pole
    (-89.9999, -120.0, 2500.0),          # Near South Pole
    (90.0, 0.0, 0.0),                    # Exact North Pole
    (-90.0, 0.0, 10.0),                  # Exact South Pole
    (45.0, 45.0, 100000.0),              # Low Earth orbit boundary (100 km)
])
def test_bowring_closed_form_round_trip(lat, lon, h):
    """
    Verify sub-millimeter (< 0.1 mm) round-trip accuracy between geodetic
    and geocentric Cartesian coordinates using Bowring's algorithm.
    """
    for ell in [WGS84, GRS80, AIRY1830, CLARKE1880, WAR_OFFICE]:
        x, y, z = geodetic_to_cartesian(lat, lon, h, ellipsoid=ell)
        lat_rec, lon_rec, h_rec = cartesian_to_geodetic(x, y, z, ellipsoid=ell)

        # Latitude and longitude check (within 1e-7 degrees ~ 1 mm on Earth surface)
        assert np.isclose(lat, lat_rec, atol=1e-7), f"Lat mismatch on {ell.name}"
        if abs(lat) < 89.999:  # Longitude singularity at poles
            assert np.isclose(lon, lon_rec, atol=1e-7), f"Lon mismatch on {ell.name}"

        # Height check: sub-millimeter precision (< 0.0001 m = 0.1 mm)
        assert np.isclose(h, h_rec, atol=1e-4), f"Height mismatch on {ell.name}: got {h_rec}, expected {h}"


def test_vectorized_coordinate_conversion():
    """Verify array inputs for geodetic to Cartesian and inverse."""
    lats = np.array([5.5, 5.6, 5.7])
    lons = np.array([-0.2, -0.1, 0.0])
    hs = np.array([20.0, 30.0, 40.0])

    xs, ys, zs = geodetic_to_cartesian(lats, lons, hs, WGS84)
    assert len(xs) == 3

    lats_rec, lons_rec, hs_rec = cartesian_to_geodetic(xs, ys, zs, WGS84)
    assert np.allclose(lats, lats_rec, atol=1e-7)
    assert np.allclose(lons, lons_rec, atol=1e-7)
    assert np.allclose(hs, hs_rec, atol=1e-4)
