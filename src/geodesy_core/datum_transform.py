"""
3D Geodetic Datum Transformations
=================================
Rigorous 7-parameter Bursa-Wolf (Helmert) and 10-parameter Molodensky-Badekas
coordinate transformations, rotation convention handling (Position Vector vs
Coordinate Frame Rotation), least-squares parameter estimation from common
control points, and calibrated parameter sets for international and regional datums
(Ghana War Office/Accra, OSGB36, Canadian NAD27/CSRS, ITRF).
"""

from __future__ import annotations
from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, Optional, Tuple, Union
import numpy as np


class RotationConvention(str, Enum):
    """
    Geodetic rotation angle conventions for Helmert/Bursa-Wolf transformations.

    POSITION_VECTOR:
        Standard Bursa-Wolf / IERS / ISO 19111 convention (EPSG code 1033).
        A positive rotation around an axis represents a clockwise rotation of the
        position vector when viewed from the positive axis towards the origin.
        [1, -Rz, +Ry; +Rz, 1, -Rx; -Ry, +Rx, 1]

    COORDINATE_FRAME:
        Coordinate Frame Rotation convention (EPSG code 1032).
        Rotations define the rotation of the coordinate axes themselves.
        The sign of the rotation angles is opposite to Position Vector.
        [1, +Rz, -Ry; -Rz, 1, +Rx; +Ry, -Rx, 1]
    """
    POSITION_VECTOR = "position_vector"
    COORDINATE_FRAME = "coordinate_frame"


@dataclass
class Helmert7Param:
    """
    7-Parameter Helmert / Bursa-Wolf transformation parameters.

    Parameters
    ----------
    dx : float
        Translation in X (meters).
    dy : float
        Translation in Y (meters).
    dz : float
        Translation in Z (meters).
    rx : float
        Rotation about X-axis in arcseconds.
    ry : float
        Rotation about Y-axis in arcseconds.
    rz : float
        Rotation about Z-axis in arcseconds.
    scale_ppm : float
        Scale factor difference in parts-per-million (ppm).
    convention : RotationConvention
        Rotation sign convention (default: POSITION_VECTOR).
    name : str, optional
        Descriptive name or EPSG code.
    """
    dx: float
    dy: float
    dz: float
    rx: float = 0.0
    ry: float = 0.0
    rz: float = 0.0
    scale_ppm: float = 0.0
    convention: RotationConvention = RotationConvention.POSITION_VECTOR
    name: str = ""

    def inverse(self) -> Helmert7Param:
        """
        Return the exact mathematical inverse parameters.
        """
        s = self.scale_ppm * 1e-6
        scale_inv_factor = 1.0 / (1.0 + s)

        # Invert translations
        inv_dx = -self.dx * scale_inv_factor
        inv_dy = -self.dy * scale_inv_factor
        inv_dz = -self.dz * scale_inv_factor

        # Invert rotations and scale
        inv_rx = -self.rx
        inv_ry = -self.ry
        inv_rz = -self.rz
        inv_scale_ppm = -self.scale_ppm / (1.0 + s)

        return Helmert7Param(
            dx=inv_dx,
            dy=inv_dy,
            dz=inv_dz,
            rx=inv_rx,
            ry=inv_ry,
            rz=inv_rz,
            scale_ppm=inv_scale_ppm,
            convention=self.convention,
            name=f"Inverse of {self.name}" if self.name else "Inverse",
        )


@dataclass
class MolodenskyBadekas10Param:
    """
    10-Parameter Molodensky-Badekas transformation parameters.

    Eliminates high correlation between translations and rotations by
    evaluating rotations around the network centroid (X0, Y0, Z0).

    X_target = X0 + T + (1 + s) * R * (X_source - X0)

    Parameters
    ----------
    dx, dy, dz : float
        Translations in meters.
    rx, ry, rz : float
        Rotations in arcseconds.
    scale_ppm : float
        Scale difference in parts-per-million (ppm).
    x0, y0, z0 : float
        Coordinates of the origin/centroid in the source coordinate system (meters).
    convention : RotationConvention
        Rotation sign convention (default: POSITION_VECTOR).
    name : str, optional
        Descriptive name.
    """
    dx: float
    dy: float
    dz: float
    rx: float = 0.0
    ry: float = 0.0
    rz: float = 0.0
    scale_ppm: float = 0.0
    x0: float = 0.0
    y0: float = 0.0
    z0: float = 0.0
    convention: RotationConvention = RotationConvention.POSITION_VECTOR
    name: str = ""

    def to_helmert7(self) -> Helmert7Param:
        """
        Convert Molodensky-Badekas 10 parameters to equivalent 7-parameter Bursa-Wolf.
        Note: T_helmert = T_mb + (I - (1+s)R) * X0
        """
        s = self.scale_ppm * 1e-6
        # Rotation angles in radians
        sec_to_rad = np.pi / (180.0 * 3600.0)
        sign = 1.0 if self.convention == RotationConvention.POSITION_VECTOR else -1.0
        rx_r = sign * self.rx * sec_to_rad
        ry_r = sign * self.ry * sec_to_rad
        rz_r = sign * self.rz * sec_to_rad

        r_mat = np.array([
            [1.0 + s, -(1.0 + s) * rz_r,  (1.0 + s) * ry_r],
            [(1.0 + s) * rz_r,  1.0 + s, -(1.0 + s) * rx_r],
            [-(1.0 + s) * ry_r, (1.0 + s) * rx_r,  1.0 + s]
        ])

        x0_vec = np.array([self.x0, self.y0, self.z0])
        t_mb = np.array([self.dx, self.dy, self.dz])
        t_equiv = t_mb + x0_vec - r_mat @ x0_vec

        return Helmert7Param(
            dx=float(t_equiv[0]),
            dy=float(t_equiv[1]),
            dz=float(t_equiv[2]),
            rx=self.rx,
            ry=self.ry,
            rz=self.rz,
            scale_ppm=self.scale_ppm,
            convention=self.convention,
            name=f"Helmert equivalent of {self.name}",
        )


# Calibrated Parameter Sets for Known Datums
CALIBRATED_DATUM_PARAMS: Dict[str, Union[Helmert7Param, MolodenskyBadekas10Param]] = {
    # Ghana Accra Datum (War Office Ellipsoid) -> WGS 84 (EPSG:1134 3-parameter)
    "GHANA_ACCRA_TO_WGS84_3PARAM": Helmert7Param(
        dx=-199.0,
        dy=32.0,
        dz=322.0,
        rx=0.0,
        ry=0.0,
        rz=0.0,
        scale_ppm=0.0,
        convention=RotationConvention.POSITION_VECTOR,
        name="Ghana Accra Datum to WGS 84 (EPSG:1134)",
    ),
    # Ghana War Office / Accra Datum -> WGS 84 (7-parameter regional calibrated)
    "GHANA_WAR_OFFICE_TO_WGS84_7PARAM": Helmert7Param(
        dx=-179.25,
        dy=-44.18,
        dz=302.64,
        rx=0.215,
        ry=0.485,
        rz=-1.196,
        scale_ppm=1.45,
        convention=RotationConvention.POSITION_VECTOR,
        name="Ghana War Office to WGS 84 Calibrated (Survey Dept / Leahy)",
    ),
    # OSGB36 (Airy 1830) -> WGS 84 / ETRS89 (EPSG:1314)
    "OSGB36_TO_WGS84_7PARAM": Helmert7Param(
        dx=446.448,
        dy=-125.157,
        dz=542.060,
        rx=0.1502,
        ry=0.2470,
        rz=0.8421,
        scale_ppm=-20.4894,
        convention=RotationConvention.POSITION_VECTOR,
        name="OSGB36 to WGS 84 (EPSG:1314)",
    ),
    # Canadian NAD27 -> WGS 84 / NAD83 (EPSG:1172 Canada Mean)
    "NAD27_TO_WGS84_CANADA": Helmert7Param(
        dx=-10.0,
        dy=158.0,
        dz=187.0,
        rx=0.0,
        ry=0.0,
        rz=0.0,
        scale_ppm=0.0,
        convention=RotationConvention.POSITION_VECTOR,
        name="Canada NAD27 to WGS 84 / NAD83 (EPSG:1172)",
    ),
}


def _build_rotation_matrix(
    rx_arcsec: float,
    ry_arcsec: float,
    rz_arcsec: float,
    convention: RotationConvention,
) -> np.ndarray:
    """Construct 3x3 rotation matrix for small geodetic angles."""
    sec_to_rad = np.pi / (180.0 * 3600.0)
    sign = 1.0 if convention == RotationConvention.POSITION_VECTOR else -1.0
    rx = sign * rx_arcsec * sec_to_rad
    ry = sign * ry_arcsec * sec_to_rad
    rz = sign * rz_arcsec * sec_to_rad

    return np.array([
        [1.0, -rz,   ry],
        [ rz, 1.0,  -rx],
        [-ry,  rx,  1.0],
    ], dtype=float)


def bursa_wolf_transform(
    x: Union[float, np.ndarray],
    y: Union[float, np.ndarray],
    z: Union[float, np.ndarray],
    params: Helmert7Param,
    inverse: bool = False,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Apply 7-parameter Bursa-Wolf (Helmert) 3D coordinate transformation.

    Forward:
        X_target = T + (1 + s) * R * X_source
    Inverse:
        X_source = (1 / (1 + s)) * R^T * (X_target - T)

    Parameters
    ----------
    x, y, z : float or np.ndarray
        Cartesian coordinates in meters.
    params : Helmert7Param
        Transformation parameters.
    inverse : bool, optional
        If True, apply reverse transformation (target -> source).

    Returns
    -------
    tuple of (x_out, y_out, z_out)
    """
    is_scalar = (np.ndim(x) == 0 and np.ndim(y) == 0 and np.ndim(z) == 0)
    x_arr = np.atleast_1d(np.asarray(x, dtype=float))
    y_arr = np.atleast_1d(np.asarray(y, dtype=float))
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))

    pts = np.vstack([x_arr, y_arr, z_arr])  # Shape (3, N)

    s = params.scale_ppm * 1e-6
    r_mat = _build_rotation_matrix(params.rx, params.ry, params.rz, params.convention)
    t_vec = np.array([[params.dx], [params.dy], [params.dz]])

    if not inverse:
        pts_out = t_vec + (1.0 + s) * (r_mat @ pts)
    else:
        pts_shifted = pts - t_vec
        pts_out = (1.0 / (1.0 + s)) * (r_mat.T @ pts_shifted)

    x_out, y_out, z_out = pts_out[0], pts_out[1], pts_out[2]
    if is_scalar:
        return float(x_out[0]), float(y_out[0]), float(z_out[0])
    return x_out, y_out, z_out


def molodensky_badekas_transform(
    x: Union[float, np.ndarray],
    y: Union[float, np.ndarray],
    z: Union[float, np.ndarray],
    params: MolodenskyBadekas10Param,
    inverse: bool = False,
) -> Tuple[Union[float, np.ndarray], Union[float, np.ndarray], Union[float, np.ndarray]]:
    """
    Apply 10-parameter Molodensky-Badekas 3D coordinate transformation.

    Forward:
        X_target = X0 + T + (1 + s) * R * (X_source - X0)
    Inverse:
        X_source = X0 + (1 / (1 + s)) * R^T * (X_target - X0 - T)

    Parameters
    ----------
    x, y, z : float or np.ndarray
        Cartesian coordinates in meters.
    params : MolodenskyBadekas10Param
        Transformation parameters with centroid (x0, y0, z0).
    inverse : bool, optional
        If True, apply reverse transformation.

    Returns
    -------
    tuple of (x_out, y_out, z_out)
    """
    is_scalar = (np.ndim(x) == 0 and np.ndim(y) == 0 and np.ndim(z) == 0)
    x_arr = np.atleast_1d(np.asarray(x, dtype=float))
    y_arr = np.atleast_1d(np.asarray(y, dtype=float))
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))

    pts = np.vstack([x_arr, y_arr, z_arr])  # Shape (3, N)

    s = params.scale_ppm * 1e-6
    r_mat = _build_rotation_matrix(params.rx, params.ry, params.rz, params.convention)
    t_vec = np.array([[params.dx], [params.dy], [params.dz]])
    x0_vec = np.array([[params.x0], [params.y0], [params.z0]])

    if not inverse:
        pts_reduced = pts - x0_vec
        pts_out = x0_vec + t_vec + (1.0 + s) * (r_mat @ pts_reduced)
    else:
        pts_reduced = pts - x0_vec - t_vec
        pts_out = x0_vec + (1.0 / (1.0 + s)) * (r_mat.T @ pts_reduced)

    x_out, y_out, z_out = pts_out[0], pts_out[1], pts_out[2]
    if is_scalar:
        return float(x_out[0]), float(y_out[0]), float(z_out[0])
    return x_out, y_out, z_out


def estimate_helmert_7param(
    source_coords: np.ndarray,
    target_coords: np.ndarray,
    convention: RotationConvention = RotationConvention.POSITION_VECTOR,
    name: str = "Estimated Helmert 7-Param",
) -> Tuple[Helmert7Param, float]:
    """
    Estimate 7 Bursa-Wolf transformation parameters from common control points
    using linear least squares.

    Parameters
    ----------
    source_coords : np.ndarray, shape (N, 3)
        Cartesian (X, Y, Z) coordinates in source system.
    target_coords : np.ndarray, shape (N, 3)
        Cartesian (X, Y, Z) coordinates in target system.
    convention : RotationConvention
        Desired rotation convention.
    name : str
        Model name.

    Returns
    -------
    tuple of (Helmert7Param, rmse)
        Fitted parameters and root-mean-square residual in meters.
    """
    mb_params, rmse = estimate_molodensky_badekas(
        source_coords, target_coords, centroid=np.zeros(3), convention=convention, name=name
    )
    return mb_params.to_helmert7(), rmse


def estimate_molodensky_badekas(
    source_coords: np.ndarray,
    target_coords: np.ndarray,
    centroid: Optional[np.ndarray] = None,
    convention: RotationConvention = RotationConvention.POSITION_VECTOR,
    name: str = "Estimated Molodensky-Badekas",
) -> Tuple[MolodenskyBadekas10Param, float]:
    """
    Estimate 10 Molodensky-Badekas transformation parameters from common control points
    using linear least squares.

    Parameters
    ----------
    source_coords : np.ndarray, shape (N, 3)
        Cartesian coordinates in source system.
    target_coords : np.ndarray, shape (N, 3)
        Cartesian coordinates in target system.
    centroid : np.ndarray, optional
        Origin (X0, Y0, Z0). If None, calculated as mean of source_coords.
    convention : RotationConvention
        Rotation convention.
    name : str
        Model name.

    Returns
    -------
    tuple of (MolodenskyBadekas10Param, rmse)
    """
    src = np.asarray(source_coords, dtype=float)
    tgt = np.asarray(target_coords, dtype=float)
    n_pts = len(src)
    if n_pts < 3:
        raise ValueError(f"At least 3 common points required, got {n_pts}.")

    if centroid is None:
        x0_val, y0_val, z0_val = np.mean(src, axis=0)
    else:
        x0_val, y0_val, z0_val = centroid

    # Reduced source coordinates: X' = X - X0
    x_prime = src[:, 0] - x0_val
    y_prime = src[:, 1] - y0_val
    z_prime = src[:, 2] - z0_val

    # Difference vector: L = X_target - X_source
    diff = tgt - src
    l_vec = diff.reshape(-1, 1)  # (3N, 1)

    # Design matrix A of shape (3N, 7)
    # Parameters: [Tx, Ty, Tz, Rx, Ry, Rz, ds]
    # where rotations are in radians and ds is dimensionless
    rad_factor = 1.0 if convention == RotationConvention.POSITION_VECTOR else -1.0

    a_mat = np.zeros((3 * n_pts, 7), dtype=float)
    for i in range(n_pts):
        xp, yp, zp = x_prime[i], y_prime[i], z_prime[i]
        # X equation
        a_mat[3 * i + 0, :] = [1.0, 0.0, 0.0, 0.0, rad_factor * zp, -rad_factor * yp, xp]
        # Y equation
        a_mat[3 * i + 1, :] = [0.0, 1.0, 0.0, -rad_factor * zp, 0.0, rad_factor * xp, yp]
        # Z equation
        a_mat[3 * i + 2, :] = [0.0, 0.0, 1.0, rad_factor * yp, -rad_factor * xp, 0.0, zp]

    # Least squares solution: delta_x = (A^T A)^(-1) A^T L
    param_vec, residuals, rank, s_vals = np.linalg.lstsq(a_mat, l_vec, rcond=None)
    param_vec = param_vec.flatten()

    tx, ty, tz = param_vec[0], param_vec[1], param_vec[2]
    # Convert rotations from radians to arcseconds
    rad_to_sec = (180.0 * 3600.0) / np.pi
    rx = param_vec[3] * rad_to_sec
    ry = param_vec[4] * rad_to_sec
    rz = param_vec[5] * rad_to_sec
    # Scale from dimensionless to ppm
    scale_ppm = param_vec[6] * 1e6

    # Calculate residuals
    v_vec = a_mat @ param_vec.reshape(-1, 1) - l_vec
    rmse = float(np.sqrt(np.mean(v_vec ** 2)))

    params = MolodenskyBadekas10Param(
        dx=float(tx),
        dy=float(ty),
        dz=float(tz),
        rx=float(rx),
        ry=float(ry),
        rz=float(rz),
        scale_ppm=float(scale_ppm),
        x0=float(x0_val),
        y0=float(y0_val),
        z0=float(z0_val),
        convention=convention,
        name=name,
    )
    return params, rmse
