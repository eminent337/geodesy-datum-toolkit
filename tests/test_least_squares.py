"""
Unit Tests for Gauss-Markov Survey Network Adjustment Engine
"""

import numpy as np
import pytest

from geodesy_core.least_squares_network import (
    NetworkAdjustment,
    Station,
    Observation,
    AdjustmentResult,
    ErrorEllipse,
)


def test_2d_least_squares_network_convergence():
    """
    Test 2D adjustment with a 4-station braced quadrilateral.
    2 stations fixed, 2 stations free with noisy initial approximations.
    """
    # Ground truth coordinates
    # Station A: (500000.0, 1000000.0) [Fixed]
    # Station B: (502000.0, 1000000.0) [Fixed]
    # Station C: (502000.0, 1002000.0) [Free]
    # Station D: (500000.0, 1002000.0) [Free]

    adj = NetworkAdjustment(is_3d=False)

    adj.add_station(Station(name="A", easting=500000.0, northing=1000000.0, fixed_e=True, fixed_n=True))
    adj.add_station(Station(name="B", easting=502000.0, northing=1000000.0, fixed_e=True, fixed_n=True))
    # Add C and D with ~0.5m initial perturbation
    adj.add_station(Station(name="C", easting=502000.5, northing=1001999.6, fixed_e=False, fixed_n=False))
    adj.add_station(Station(name="D", easting=499999.4, northing=1002000.4, fixed_e=False, fixed_n=False))

    # Synthetic observations with known true values
    # True Distances:
    # AB = 2000.0
    # BC = 2000.0
    # CD = 2000.0
    # DA = 2000.0
    # AC = sqrt(2000^2 + 2000^2) = 2828.4271247
    # BD = 2828.4271247
    dist_sigma = 0.005  # 5 mm EDM precision

    adj.add_observation(Observation("d_BC", "distance", "B", "C", 2000.002, dist_sigma))
    adj.add_observation(Observation("d_CD", "distance", "C", "D", 1999.997, dist_sigma))
    adj.add_observation(Observation("d_DA", "distance", "D", "A", 2000.001, dist_sigma))
    adj.add_observation(Observation("d_AC", "distance", "A", "C", 2828.429, dist_sigma))
    adj.add_observation(Observation("d_BD", "distance", "B", "D", 2828.425, dist_sigma))

    # Azimuths (degrees):
    # AD = 0.0 deg (due North)
    # BC = 0.0 deg (due North)
    # DC = 90.0 deg (due East)
    az_sigma = 1.0  # 1.0 arcsecond theodolite precision
    adj.add_observation(Observation("az_AD", "azimuth", "A", "D", 0.0001, az_sigma))
    adj.add_observation(Observation("az_BC", "azimuth", "B", "C", 359.9998, az_sigma))
    adj.add_observation(Observation("az_DC", "azimuth", "D", "C", 90.0002, az_sigma))

    result = adj.adjust()

    assert result.converged
    assert result.iterations <= 5
    assert result.degrees_of_freedom == 8 - 4  # 8 obs - 4 unknowns = 4 DOF

    # Verify that adjusted coordinates for C and D are within 1 cm of truth
    stn_c = result.adjusted_stations["C"]
    stn_d = result.adjusted_stations["D"]

    assert np.isclose(stn_c.easting, 502000.0, atol=0.01)
    assert np.isclose(stn_c.northing, 1002000.0, atol=0.01)
    assert np.isclose(stn_d.easting, 500000.0, atol=0.01)
    assert np.isclose(stn_d.northing, 1002000.0, atol=0.01)

    # Chi-square test must pass
    assert result.chi2_test_passed

    # Error ellipses for free stations
    assert "C" in result.error_ellipses
    assert "D" in result.error_ellipses
    ell_c = result.error_ellipses["C"]
    assert ell_c.semi_major_95 >= ell_c.semi_minor_95 > 0.0
    assert 0.0 <= ell_c.azimuth_deg < 180.0


def test_3d_least_squares_with_leveling():
    """Verify 3D adjustment with leveling height differences."""
    adj = NetworkAdjustment(is_3d=True)

    adj.add_station(Station("P1", easting=1000.0, northing=1000.0, height=50.0, fixed_e=True, fixed_n=True, fixed_h=True))
    adj.add_station(Station("P2", easting=2000.0, northing=1000.0, height=65.2, fixed_e=False, fixed_n=False, fixed_h=False))

    adj.add_observation(Observation("d_12", "distance", "P1", "P2", 1000.002, 0.005))
    adj.add_observation(Observation("az_12", "azimuth", "P1", "P2", 90.0, 1.0))
    adj.add_observation(Observation("dh_12", "height_diff", "P1", "P2", 15.201, 0.002))
    # Coordinate pseudo-observation to constrain 3 unknowns with 4 obs
    adj.add_observation(Observation("c_2e", "easting", "P2", None, 2000.001, 0.01))

    result = adj.adjust()
    assert result.converged
    assert np.isclose(result.adjusted_stations["P2"].height, 65.201, atol=0.01)


def test_baarda_data_snooping_blunder_detection():
    """
    Test that an intentionally injected blunder (+0.50 m) into one distance observation
    is correctly detected and flagged by Baarda's w-test.
    """
    adj = NetworkAdjustment(is_3d=False)

    adj.add_station(Station(name="A", easting=500000.0, northing=1000000.0, fixed_e=True, fixed_n=True))
    adj.add_station(Station(name="B", easting=502000.0, northing=1000000.0, fixed_e=True, fixed_n=True))
    adj.add_station(Station(name="C", easting=502000.0, northing=1002000.0, fixed_e=False, fixed_n=False))
    adj.add_station(Station(name="D", easting=500000.0, northing=1002000.0, fixed_e=False, fixed_n=False))

    dist_sigma = 0.005

    # Injected blunder on baseline BC: true distance is 2000.0, observed is 2000.500 (+500 mm gross error)
    adj.add_observation(Observation("d_BC", "distance", "B", "C", 2000.500, dist_sigma))
    adj.add_observation(Observation("d_CD", "distance", "C", "D", 2000.000, dist_sigma))
    adj.add_observation(Observation("d_DA", "distance", "D", "A", 2000.000, dist_sigma))
    adj.add_observation(Observation("d_AC", "distance", "A", "C", 2828.427, dist_sigma))
    adj.add_observation(Observation("d_BD", "distance", "B", "D", 2828.427, dist_sigma))
    adj.add_observation(Observation("az_AD", "azimuth", "A", "D", 0.0, 1.0))
    adj.add_observation(Observation("az_DC", "azimuth", "D", "C", 90.0, 1.0))
    adj.add_observation(Observation("az_BC", "azimuth", "B", "C", 0.0, 1.0))

    result = adj.adjust(outlier_alpha=0.01)

    # Find the residual record for d_BC
    bc_rec = [r for r in result.residuals if r.obs_id == "d_BC"][0]

    # Baarda w-test must flag d_BC as an outlier
    assert bc_rec.is_outlier
    assert abs(bc_rec.normalized_residual_w) > 2.576
