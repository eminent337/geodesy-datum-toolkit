"""
Transverse Mercator & Geodetic Projections Engine
=================================================
High-precision Transverse Mercator map projections using the 6th-order Krüger/Karney
conformal series formulation (sub-nanometer precision). Includes Universal Transverse
Mercator (UTM) zone calculations, meridian convergence, point scale factors, and
the Ghana National Grid (War Office Transverse Mercator - Projected Feet & Meters).
"""

from __future__ import annotations
from dataclasses import dataclass
from typing import Optional, Tuple, Union
import numpy as np

from .ellipsoid import Ellipsoid, WGS84, WAR_OFFICE


GOLD_COAST_FOOT_TO_METER = 0.3047997101815088
METER_TO_GOLD_COAST_FOOT = 1.0 / GOLD_COAST_FOOT_TO_METER


@dataclass
class TransverseMercator:
    """
    Transverse Mercator projection engine using Karney/Krüger 6th-order formulation.

    Parameters
    ----------
    ellipsoid : Ellipsoid
        Reference ellipsoid (default WGS84).
    lon_0 : float
        Central meridian in decimal degrees.
    lat_0 : float
        Latitude of origin in decimal degrees (default 0.0).
    k0 : float
        Scale factor at central meridian (default 0.9996 for UTM).
    false_easting : float
        False easting in meters (default 500,000 m).
    false_northing : float
        False northing in meters (default 0.0 m).
    name : str
        Projection name.
    """
    ellipsoid: Ellipsoid = WGS84
    lon_0: float = 0.0
    lat_0: float = 0.0
    k0: float = 0.9996
    false_easting: float = 500000.0
    false_northing: float = 0.0
    name: str = "Transverse Mercator"

    def __post_init__(self):
        n = self.ellipsoid.n
        n2 = n * n
        n3 = n2 * n
        n4 = n3 * n
        n5 = n4 * n
        n6 = n5 * n

        # Rectifying radius A
        self.A = (self.ellipsoid.a / (1.0 + n)) * (
            1.0 + 0.25 * n2 + (1.0 / 64.0) * n4 + (1.0 / 256.0) * n6
        )

        # Forward Krüger alpha coefficients
        self.alpha = np.array([
            0.5 * n - (2.0 / 3.0) * n2 + (5.0 / 16.0) * n3 + (41.0 / 180.0) * n4 - (127.0 / 288.0) * n5 + (7891.0 / 37800.0) * n6,
            (13.0 / 48.0) * n2 - (3.0 / 5.0) * n3 + (557.0 / 1440.0) * n4 + (281.0 / 630.0) * n5 - (1983433.0 / 1935360.0) * n6,
            (61.0 / 240.0) * n3 - (103.0 / 140.0) * n4 + (15061.0 / 26880.0) * n5 + (167603.0 / 181440.0) * n6,
            (49561.0 / 161280.0) * n4 - (179.0 / 168.0) * n5 + (6601661.0 / 7257600.0) * n6,
            (34729.0 / 80640.0) * n5 - (3418889.0 / 1995840.0) * n6,
            (212378941.0 / 319334400.0) * n6,
        ])

        # Inverse Krüger beta coefficients
        self.beta = np.array([
            0.5 * n - (2.0 / 3.0) * n2 + (37.0 / 96.0) * n3 - (1.0 / 360.0) * n4 - (81.0 / 512.0) * n5 + (96199.0 / 604800.0) * n6,
            (1.0 / 48.0) * n2 + (1.0 / 15.0) * n3 - (437.0 / 1440.0) * n4 + (46.0 / 105.0) * n5 - (1118711.0 / 3870720.0) * n6,
            (17.0 / 480.0) * n3 - (37.0 / 840.0) * n4 - (209.0 / 4480.0) * n5 + (5569.0 / 90720.0) * n6,
            (4397.0 / 161280.0) * n4 - (11.0 / 504.0) * n5 - (830251.0 / 7257600.0) * n6,
            (4583.0 / 161280.0) * n5 - (108847.0 / 3991680.0) * n6,
            (20648693.0 / 638668800.0) * n6,
        ])

        # Compute xi_origin for non-zero origin latitude (e.g. Ghana National Grid)
        if abs(self.lat_0) > 1e-12:
            phi_0_rad = np.radians(self.lat_0)
            tau_0 = np.tan(phi_0_rad)
            e = self.ellipsoid.e
            sigma_0 = np.sinh(e * np.arctanh(e * tau_0 / np.sqrt(1.0 + tau_0 * tau_0)))
            tau_prime_0 = tau_0 * np.sqrt(1.0 + sigma_0 * sigma_0) - sigma_0 * np.sqrt(1.0 + tau_0 * tau_0)
            xi_prime_0 = np.arctan(tau_prime_0)
            xi_0_acc = xi_prime_0
            for j in range(6):
                jj = j + 1
                xi_0_acc += self.alpha[j] * np.sin(2.0 * jj * xi_prime_0)
            self.xi_origin = float(xi_0_acc)
        else:
            self.xi_origin = 0.0

    def forward(
        self,
        lat: Union[float, np.ndarray],
        lon: Union[float, np.ndarray],
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
        """
        Forward projection: (lat, lon) -> (Easting, Northing, convergence, scale_factor).

        Parameters
        ----------
        lat, lon : float or np.ndarray
            Geodetic latitude and longitude in decimal degrees.

        Returns
        -------
        tuple of (easting, northing, convergence_deg, scale_factor)
        """
        is_scalar = (np.ndim(lat) == 0 and np.ndim(lon) == 0)
        phi_rad = np.radians(np.atleast_1d(np.asarray(lat, dtype=float)))
        lam_rad = np.radians(np.atleast_1d(np.asarray(lon, dtype=float)))
        dlam = lam_rad - np.radians(self.lon_0)

        # Handle wrap-around for longitude difference
        dlam = (dlam + np.pi) % (2.0 * np.pi) - np.pi

        e = self.ellipsoid.e
        tan_phi = np.tan(phi_rad)
        sec_phi = 1.0 / np.cos(phi_rad)
        sin_phi = np.sin(phi_rad)

        # Isometric and conformal latitude
        tau = tan_phi
        sigma = np.sinh(e * np.arctanh(e * sin_phi))
        tau_prime = tau * np.sqrt(1.0 + sigma * sigma) - sigma * np.sqrt(1.0 + tau * tau)

        # Auxiliary coordinates (xi'_0, eta'_0)
        cos_dlam = np.cos(dlam)
        sin_dlam = np.sin(dlam)
        p_denom = np.sqrt(tau_prime * tau_prime + cos_dlam * cos_dlam)

        xi_prime_0 = np.arctan2(tau_prime, cos_dlam)
        eta_prime_0 = np.arcsinh(sin_dlam / p_denom)

        # Krüger forward series summation
        xi = xi_prime_0.copy()
        eta = eta_prime_0.copy()
        p_deriv = np.ones_like(xi)
        q_deriv = np.zeros_like(xi)

        for j in range(6):
            jj = j + 1
            two_j = 2.0 * jj
            sin_term = np.sin(two_j * xi_prime_0)
            cos_term = np.cos(two_j * xi_prime_0)
            sinh_term = np.sinh(two_j * eta_prime_0)
            cosh_term = np.cosh(two_j * eta_prime_0)

            xi += self.alpha[j] * sin_term * cosh_term
            eta += self.alpha[j] * cos_term * sinh_term

            # Derivatives for scale and convergence
            p_deriv += two_j * self.alpha[j] * cos_term * cosh_term
            q_deriv -= two_j * self.alpha[j] * sin_term * sinh_term

        # Projected Easting & Northing
        easting = self.false_easting + self.k0 * self.A * eta
        northing = self.false_northing + self.k0 * self.A * (xi - self.xi_origin)

        # Meridian convergence gamma
        gamma_0 = np.arctan2(sin_dlam * tau_prime, np.sqrt(1.0 + tau_prime * tau_prime) * cos_dlam)
        gamma = gamma_0 + np.arctan2(-q_deriv, p_deriv)
        gamma_deg = np.degrees(gamma)

        # Point scale factor k
        d_norm = np.sqrt(p_deriv * p_deriv + q_deriv * q_deriv)
        # Factor from conformal sphere/ellipsoid to map
        w = np.sqrt(1.0 - self.ellipsoid.e2 * sin_phi * sin_phi)
        cos_chi = 1.0 / np.sqrt(1.0 + tau_prime * tau_prime)
        k_factor = (self.k0 * self.A / self.ellipsoid.a) * d_norm * (w / np.cos(phi_rad)) * cos_chi

        if is_scalar:
            return float(easting[0]), float(northing[0]), float(gamma_deg[0]), float(k_factor[0])
        return easting, northing, gamma_deg, k_factor

    def inverse(
        self,
        easting: Union[float, np.ndarray],
        northing: Union[float, np.ndarray],
    ) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
        """
        Inverse projection: (Easting, Northing) -> (lat, lon, convergence, scale_factor).

        Parameters
        ----------
        easting, northing : float or np.ndarray
            Projected coordinates in meters.

        Returns
        -------
        tuple of (lat, lon, convergence_deg, scale_factor)
        """
        is_scalar = (np.ndim(easting) == 0 and np.ndim(northing) == 0)
        e_arr = np.atleast_1d(np.asarray(easting, dtype=float))
        n_arr = np.atleast_1d(np.asarray(northing, dtype=float))

        # Normalized coordinates (xi, eta)
        eta = (e_arr - self.false_easting) / (self.k0 * self.A)
        xi = (n_arr - self.false_northing) / (self.k0 * self.A) + self.xi_origin

        # Krüger inverse series
        xi_prime_0 = xi.copy()
        eta_prime_0 = eta.copy()

        for j in range(6):
            jj = j + 1
            two_j = 2.0 * jj
            sin_term = np.sin(two_j * xi)
            cos_term = np.cos(two_j * xi)
            sinh_term = np.sinh(two_j * eta)
            cosh_term = np.cosh(two_j * eta)

            xi_prime_0 -= self.beta[j] * sin_term * cosh_term
            eta_prime_0 -= self.beta[j] * cos_term * sinh_term

        # Conformal sphere coordinates
        sinh_eta_p = np.sinh(eta_prime_0)
        sin_xi_p = np.sin(xi_prime_0)
        cos_xi_p = np.cos(xi_prime_0)

        p_denom = np.sqrt(sinh_eta_p * sinh_eta_p + cos_xi_p * cos_xi_p)
        tau_prime = sin_xi_p / p_denom
        dlam = np.arctan2(sinh_eta_p, cos_xi_p)

        # Rapid Newton-Raphson iteration from tau_prime (tan chi) to tau (tan phi)
        e = self.ellipsoid.e
        e2 = self.ellipsoid.e2
        tau = tau_prime.copy()

        for _ in range(7):
            sec_phi_est = np.sqrt(1.0 + tau * tau)
            sin_phi_est = tau / sec_phi_est
            sigma_val = np.sinh(e * np.arctanh(e * sin_phi_est))
            tau_calc = tau * np.sqrt(1.0 + sigma_val * sigma_val) - sigma_val * sec_phi_est
            d_tau_calc = (np.sqrt(1.0 + sigma_val * sigma_val) * sec_phi_est - sigma_val * tau) * (
                (1.0 - e2) * (sec_phi_est ** 2) / (1.0 + (1.0 - e2) * (tau ** 2))
            )
            delta_tau = (tau_prime - tau_calc) / np.maximum(d_tau_calc, 1e-15)
            tau += delta_tau
            if np.all(np.abs(delta_tau) < 1e-14):
                break

        phi_rad = np.arctan(tau)
        lam_rad = np.radians(self.lon_0) + dlam

        lat_deg = np.degrees(phi_rad)
        lon_deg = np.degrees(lam_rad)

        # Calculate convergence and scale at the recovered position
        _, _, gamma_deg, k_factor = self.forward(lat_deg, lon_deg)

        if is_scalar:
            return float(lat_deg[0]), float(lon_deg[0]), float(gamma_deg[0]), float(k_factor[0])
        return lat_deg, lon_deg, gamma_deg, k_factor


def utm_zone_from_lon(lon: float) -> int:
    """Calculate UTM zone number (1-60) from longitude."""
    lon_norm = (lon + 180.0) % 360.0 - 180.0
    return int(np.floor((lon_norm + 180.0) / 6.0)) + 1


def utm_central_meridian(zone: int) -> float:
    """Calculate central meridian for given UTM zone."""
    return float(6 * zone - 183)


def utm_forward(
    lat: Union[float, np.ndarray],
    lon: Union[float, np.ndarray],
    zone: Optional[int] = None,
    ellipsoid: Ellipsoid = WGS84,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], int, Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Forward Universal Transverse Mercator (UTM) projection.

    Parameters
    ----------
    lat, lon : float or np.ndarray
        Latitude and longitude in decimal degrees.
    zone : int, optional
        Force specific UTM zone. If None, derived from mean longitude.
    ellipsoid : Ellipsoid, optional
        Reference ellipsoid (default WGS84).

    Returns
    -------
    tuple of (easting, northing, zone, convergence_deg, scale_factor)
    """
    mean_lon = float(np.mean(lon))
    utm_z = utm_zone_from_lon(mean_lon) if zone is None else zone
    cm = utm_central_meridian(utm_z)

    # Southern hemisphere check for false northing
    mean_lat = float(np.mean(lat))
    false_n = 10000000.0 if mean_lat < 0 else 0.0

    tm = TransverseMercator(
        ellipsoid=ellipsoid,
        lon_0=cm,
        lat_0=0.0,
        k0=0.9996,
        false_easting=500000.0,
        false_northing=false_n,
        name=f"UTM Zone {utm_z}",
    )
    e, n, conv, k = tm.forward(lat, lon)
    return e, n, utm_z, conv, k


def utm_inverse(
    easting: Union[float, np.ndarray],
    northing: Union[float, np.ndarray],
    zone: int,
    southern: bool = False,
    ellipsoid: Ellipsoid = WGS84,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Inverse Universal Transverse Mercator (UTM) projection.
    """
    cm = utm_central_meridian(zone)
    false_n = 10000000.0 if southern else 0.0

    tm = TransverseMercator(
        ellipsoid=ellipsoid,
        lon_0=cm,
        lat_0=0.0,
        k0=0.9996,
        false_easting=500000.0,
        false_northing=false_n,
        name=f"UTM Zone {zone}",
    )
    return tm.inverse(easting, northing)


def ghana_national_grid_forward(
    lat: Union[float, np.ndarray],
    lon: Union[float, np.ndarray],
    in_feet: bool = False,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Ghana National Grid (War Office Transverse Mercator) forward projection.

    Parameters:
    - Ellipsoid: War Office (Clarke 1880 modified)
    - Central Meridian: 1 deg 00' W (-1.0 deg)
    - Latitude of Origin: 4 deg 40' N (4.666666667 deg)
    - Scale Factor at Central Meridian: 0.99975
    - False Easting: 900,000 Gold Coast Feet = 274,319.739 m
    - False Northing: 0.0 m

    Parameters
    ----------
    lat, lon : float or np.ndarray
        Latitude and longitude in decimal degrees (Accra Datum / War Office).
    in_feet : bool, optional
        If True, return coordinates in Gold Coast Feet instead of meters.

    Returns
    -------
    tuple of (easting, northing, convergence_deg, scale_factor)
    """
    false_e_meters = 900000.0 * GOLD_COAST_FOOT_TO_METER
    tm_ghana = TransverseMercator(
        ellipsoid=WAR_OFFICE,
        lon_0=-1.0,
        lat_0=4.0 + 40.0 / 60.0,
        k0=0.99975,
        false_easting=false_e_meters,
        false_northing=0.0,
        name="Ghana National Grid (War Office)",
    )
    e_m, n_m, conv, k = tm_ghana.forward(lat, lon)
    if in_feet:
        return e_m * METER_TO_GOLD_COAST_FOOT, n_m * METER_TO_GOLD_COAST_FOOT, conv, k
    return e_m, n_m, conv, k


def ghana_national_grid_inverse(
    easting: Union[float, np.ndarray],
    northing: Union[float, np.ndarray],
    in_feet: bool = False,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Ghana National Grid (War Office Transverse Mercator) inverse projection.
    """
    false_e_meters = 900000.0 * GOLD_COAST_FOOT_TO_METER
    e_m = easting * GOLD_COAST_FOOT_TO_METER if in_feet else easting
    n_m = northing * GOLD_COAST_FOOT_TO_METER if in_feet else northing

    tm_ghana = TransverseMercator(
        ellipsoid=WAR_OFFICE,
        lon_0=-1.0,
        lat_0=4.0 + 40.0 / 60.0,
        k0=0.99975,
        false_easting=false_e_meters,
        false_northing=0.0,
        name="Ghana National Grid (War Office)",
    )
    return tm_ghana.inverse(e_m, n_m)
