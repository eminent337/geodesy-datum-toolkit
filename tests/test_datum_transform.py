"""
Unit Tests for 3D Geodetic Datum Transformations
"""

import numpy as np
import pytest

from geodesy_core.datum_transform import (
    Helmert7Param,
    MolodenskyBadekas10Param,
    RotationConvention,
    bursa_wolf_transform,
    molodensky_badekas_transform,
    estimate_helmert_7param,
    estimate_molodensky_badekas,
    CALIBRATED_DATUM_PARAMS,
)


def test_bursa_wolf_round_trip():
    """Verify that forward followed by inverse Bursa-Wolf returns original coordinates."""
    params = Helmert7Param(
        dx=125.4,
        dy=-48.2,
        dz=230.1,
        rx=0.52,
        ry=-0.31,
        rz=0.88,
        scale_ppm=3.5,
        convention=RotationConvention.POSITION_VECTOR,
    )

    x, y, z = 6378137.0, 150000.0, 500000.0
    xt, yt, zt = bursa_wolf_transform(x, y, z, params, inverse=False)
    xs, ys, zs = bursa_wolf_transform(xt, yt, zt, params, inverse=True)

    assert np.isclose(x, xs, atol=1e-8)
    assert np.isclose(y, ys, atol=1e-8)
    assert np.isclose(z, zs, atol=1e-8)


def test_molodensky_badekas_round_trip():
    """Verify Molodensky-Badekas forward and inverse round-trip."""
    params = MolodenskyBadekas10Param(
        dx=45.0,
        dy=-80.0,
        dz=110.0,
        rx=0.15,
        ry=0.25,
        rz=0.40,
        scale_ppm=1.2,
        x0=6370000.0,
        y0=200000.0,
        z0=600000.0,
        convention=RotationConvention.POSITION_VECTOR,
    )

    x, y, z = 6372000.0, 205000.0, 608000.0
    xt, yt, zt = molodensky_badekas_transform(x, y, z, params, inverse=False)
    xs, ys, zs = molodensky_badekas_transform(xt, yt, zt, params, inverse=True)

    assert np.isclose(x, xs, atol=1e-8)
    assert np.isclose(y, ys, atol=1e-8)
    assert np.isclose(z, zs, atol=1e-8)


def test_rotation_convention_equivalence():
    """
    Verify that Position Vector with (+Rx, +Ry, +Rz) is identical to
    Coordinate Frame Rotation with (-Rx, -Ry, -Rz).
    """
    params_pv = Helmert7Param(
        dx=100.0,
        dy=200.0,
        dz=300.0,
        rx=1.2,
        ry=0.8,
        rz=-0.5,
        scale_ppm=2.0,
        convention=RotationConvention.POSITION_VECTOR,
    )

    params_cfr = Helmert7Param(
        dx=100.0,
        dy=200.0,
        dz=300.0,
        rx=-1.2,
        ry=-0.8,
        rz=0.5,
        scale_ppm=2.0,
        convention=RotationConvention.COORDINATE_FRAME,
    )

    x, y, z = 6370000.0, 500000.0, 1000000.0
    xt_pv, yt_pv, zt_pv = bursa_wolf_transform(x, y, z, params_pv)
    xt_cfr, yt_cfr, zt_cfr = bursa_wolf_transform(x, y, z, params_cfr)

    assert np.isclose(xt_pv, xt_cfr, atol=1e-6)
    assert np.isclose(yt_pv, yt_cfr, atol=1e-6)
    assert np.isclose(zt_pv, zt_cfr, atol=1e-6)


def test_calibrated_datum_params_exist():
    """Check that all mandated calibrated parameter sets exist in registry."""
    mandated = [
        "GHANA_ACCRA_TO_WGS84_3PARAM",
        "GHANA_WAR_OFFICE_TO_WGS84_7PARAM",
        "OSGB36_TO_WGS84_7PARAM",
        "NAD27_TO_WGS84_CANADA",
    ]
    for key in mandated:
        assert key in CALIBRATED_DATUM_PARAMS
        p = CALIBRATED_DATUM_PARAMS[key]
        assert p.dx != 0.0 or p.dy != 0.0 or p.dz != 0.0


def test_least_squares_helmert_parameter_estimation():
    """
    Synthesize points, apply known Helmert parameters, and verify
    that least-squares estimation recovers parameters with high fidelity.
    """
    true_params = Helmert7Param(
        dx=-180.0,
        dy=35.0,
        dz=310.0,
        rx=0.35,
        ry=-0.25,
        rz=0.85,
        scale_ppm=2.5,
        convention=RotationConvention.POSITION_VECTOR,
    )

    # Spatially well-distributed 3D control points spanning Cartesian axes
    pts_source = np.array([
        [6378137.0, 0.0, 0.0],
        [0.0, 6378137.0, 0.0],
        [0.0, 0.0, 6356752.0],
        [-6378137.0, 0.0, 0.0],
        [0.0, -6378137.0, 0.0],
        [4000000.0, 3000000.0, 3500000.0],
    ])

    xt, yt, zt = bursa_wolf_transform(
        pts_source[:, 0], pts_source[:, 1], pts_source[:, 2], true_params
    )
    pts_target = np.column_stack([xt, yt, zt])

    # Estimate parameters
    est_params, rmse = estimate_helmert_7param(pts_source, pts_target)

    assert rmse < 1e-4  # Sub-millimeter fit
    assert np.isclose(est_params.dx, true_params.dx, atol=0.01)
    assert np.isclose(est_params.dy, true_params.dy, atol=0.01)
    assert np.isclose(est_params.dz, true_params.dz, atol=0.01)
    assert np.isclose(est_params.rx, true_params.rx, atol=0.01)
    assert np.isclose(est_params.ry, true_params.ry, atol=0.01)
    assert np.isclose(est_params.rz, true_params.rz, atol=0.01)
    assert np.isclose(est_params.scale_ppm, true_params.scale_ppm, atol=0.01)
