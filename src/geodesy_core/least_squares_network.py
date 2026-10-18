"""
Gauss-Markov Least-Squares Survey Network Adjustment Engine
===========================================================
Rigorous 2D/3D Gauss-Markov parameter estimation for geodetic networks.
Observation equations for EDM/GNSS distance baselines, horizontal azimuths,
horizontal directions, leveling height differences, and coordinate constraints.
Includes a posteriori variance factor, Chi-square goodness-of-fit test,
parameter covariance estimation, 95% confidence error ellipses, and Baarda
data snooping (w-test) blunder detection.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple, Union
import numpy as np
from scipy import stats


@dataclass
class Station:
    """
    Survey network station/pillar.

    Parameters
    ----------
    name : str
        Unique identifier of the station.
    easting : float
        Projected Easting (X) coordinate in meters.
    northing : float
        Projected Northing (Y) coordinate in meters.
    height : float
        Elevation / Orthometric height (Z) in meters.
    fixed_e : bool
        If True, Easting is held fixed (known control).
    fixed_n : bool
        If True, Northing is held fixed (known control).
    fixed_h : bool
        If True, Height is held fixed (known benchmark).
    description : str
        Station description or pillar monument type.
    """
    name: str
    easting: float
    northing: float
    height: float = 0.0
    fixed_e: bool = False
    fixed_n: bool = False
    fixed_h: bool = False
    description: str = ""

    @property
    def is_fixed_2d(self) -> bool:
        return self.fixed_e and self.fixed_n

    @property
    def is_fixed_3d(self) -> bool:
        return self.fixed_e and self.fixed_n and self.fixed_h


@dataclass
class Observation:
    """
    Geodetic survey observation.

    Parameters
    ----------
    obs_id : str
        Unique identifier for the observation.
    obs_type : str
        Type: 'distance' (horizontal distance), 'slope_distance' (3D distance),
        'azimuth' (horizontal azimuth), 'height_diff' (leveling delta H),
        'easting', 'northing', 'height'.
    from_station : str
        Origin station ID.
    to_station : Optional[str]
        Target station ID (None for direct coordinate observations).
    value : float
        Observed measurement (meters for distance/height_diff; degrees for azimuth).
    std_dev : float
        A priori standard deviation (meters for distance/height; arcseconds or degrees for azimuth).
    is_angle_deg : bool
        If True and obs_type is 'azimuth', std_dev is in arcseconds.
    """
    obs_id: str
    obs_type: str
    from_station: str
    to_station: Optional[str]
    value: float
    std_dev: float
    is_angle_deg: bool = True


@dataclass
class ErrorEllipse:
    """
    Standard and expanded confidence error ellipse for a 2D position.

    Parameters
    ----------
    station_name : str
    semi_major_std : float
        Standard (1-sigma) semi-major axis in meters.
    semi_minor_std : float
        Standard (1-sigma) semi-minor axis in meters.
    semi_major_95 : float
        95% confidence semi-major axis in meters.
    semi_minor_95 : float
        95% confidence semi-minor axis in meters.
    azimuth_deg : float
        Orientation angle of semi-major axis in degrees (clockwise from North).
    sigma_e : float
        Standard error in Easting (meters).
    sigma_n : float
        Standard error in Northing (meters).
    sigma_en : float
        Covariance between Easting and Northing (meters^2).
    """
    station_name: str
    semi_major_std: float
    semi_minor_std: float
    semi_major_95: float
    semi_minor_95: float
    azimuth_deg: float
    sigma_e: float
    sigma_n: float
    sigma_en: float


@dataclass
class ResidualRecord:
    """
    Diagnostic residual record for an observation.
    """
    obs_id: str
    obs_type: str
    from_station: str
    to_station: Optional[str]
    observed: float
    computed: float
    residual: float
    std_dev: float
    redundancy: float
    normalized_residual_w: float
    is_outlier: bool


@dataclass
class AdjustmentResult:
    """
    Comprehensive adjustment result container.
    """
    converged: bool
    iterations: int
    n_obs: int
    n_unknowns: int
    degrees_of_freedom: int
    vtpv: float
    sigma_0_squared: float
    sigma_0: float
    chi2_test_passed: bool
    chi2_stat: float
    chi2_lower: float
    chi2_upper: float
    alpha: float
    adjusted_stations: Dict[str, Station]
    param_cov_matrix: np.ndarray
    error_ellipses: Dict[str, ErrorEllipse]
    residuals: List[ResidualRecord]
    station_std_errors: Dict[str, Tuple[float, float, float]]  # (sigma_e, sigma_n, sigma_h)


class NetworkAdjustment:
    """
    2D / 3D Gauss-Markov Survey Network Adjustment.
    """

    def __init__(self, is_3d: bool = True):
        self.is_3d = is_3d
        self.stations: Dict[str, Station] = {}
        self.observations: List[Observation] = []

    def add_station(self, station: Station) -> None:
        """Add a survey station to the network."""
        self.stations[station.name] = station

    def add_observation(self, observation: Observation) -> None:
        """Add an observation to the network."""
        self.observations.append(observation)

    def _setup_parameter_indexing(self) -> Tuple[Dict[str, int], int]:
        """
        Map unknown station coordinate components to state vector indices.
        """
        param_map = {}
        idx = 0
        for name, stn in self.stations.items():
            if not stn.fixed_e:
                param_map[f"{name}_e"] = idx
                idx += 1
            if not stn.fixed_n:
                param_map[f"{name}_n"] = idx
                idx += 1
            if self.is_3d and not stn.fixed_h:
                param_map[f"{name}_h"] = idx
                idx += 1
        return param_map, idx

    def adjust(
        self,
        max_iter: int = 15,
        tolerance: float = 1e-6,
        alpha: float = 0.05,
        outlier_alpha: float = 0.01,
    ) -> AdjustmentResult:
        """
        Execute iterative non-linear Gauss-Markov adjustment.

        Parameters
        ----------
        max_iter : int
            Maximum Gauss-Newton iterations.
        tolerance : float
            Convergence tolerance for parameter shift (meters).
        alpha : float
            Significance level for global Chi-square test (default 0.05).
        outlier_alpha : float
            Significance level for Baarda w-test outlier rejection (default 0.01 -> critical ~ 2.576).

        Returns
        -------
        AdjustmentResult
        """
        param_map, n_u = self._setup_parameter_indexing()
        n_obs = len(self.observations)
        dof = n_obs - n_u

        if dof <= 0:
            raise ValueError(
                f"Insufficient degrees of freedom: {n_obs} observations vs {n_u} unknown parameters."
            )

        # Working coordinates copy
        cur_coords = {
            name: np.array([stn.easting, stn.northing, stn.height], dtype=float)
            for name, stn in self.stations.items()
        }

        # Weight matrix P: diagonal elements 1 / sigma^2
        # For azimuth, convert std_dev in arcseconds to radians
        p_diag = np.zeros(n_obs, dtype=float)
        for i, obs in enumerate(self.observations):
            if obs.obs_type == "azimuth":
                std_rad = np.radians(obs.std_dev / 3600.0) if obs.is_angle_deg else obs.std_dev
                p_diag[i] = 1.0 / (std_rad * std_rad)
            else:
                p_diag[i] = 1.0 / (obs.std_dev * obs.std_dev)

        p_mat = np.diag(p_diag)

        converged = False
        iteration = 0
        a_mat = np.zeros((n_obs, n_u), dtype=float)
        l_vector = np.zeros(n_obs, dtype=float)
        comp_values = np.zeros(n_obs, dtype=float)

        for iteration in range(1, max_iter + 1):
            a_mat.fill(0.0)
            l_vector.fill(0.0)

            for i, obs in enumerate(self.observations):
                from_pos = cur_coords[obs.from_station]
                to_pos = cur_coords[obs.to_station] if obs.to_station else None

                dx = to_pos[0] - from_pos[0] if to_pos is not None else 0.0
                dy = to_pos[1] - from_pos[1] if to_pos is not None else 0.0
                dz = to_pos[2] - from_pos[2] if to_pos is not None else 0.0
                dist_2d = np.sqrt(dx * dx + dy * dy)
                dist_3d = np.sqrt(dx * dx + dy * dy + dz * dz)

                if obs.obs_type == "distance":
                    comp = dist_2d
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp

                    sin_a = dx / dist_2d
                    cos_a = dy / dist_2d

                    # Derivatives wrt from_station (E, N)
                    if f"{obs.from_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_e"]] = -sin_a
                    if f"{obs.from_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_n"]] = -cos_a

                    # Derivatives wrt to_station (E, N)
                    if obs.to_station and f"{obs.to_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_e"]] = sin_a
                    if obs.to_station and f"{obs.to_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_n"]] = cos_a

                elif obs.obs_type == "slope_distance":
                    comp = dist_3d
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp

                    if f"{obs.from_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_e"]] = -dx / dist_3d
                    if f"{obs.from_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_n"]] = -dy / dist_3d
                    if self.is_3d and f"{obs.from_station}_h" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_h"]] = -dz / dist_3d

                    if obs.to_station and f"{obs.to_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_e"]] = dx / dist_3d
                    if obs.to_station and f"{obs.to_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_n"]] = dy / dist_3d
                    if self.is_3d and obs.to_station and f"{obs.to_station}_h" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_h"]] = dz / dist_3d

                elif obs.obs_type == "azimuth":
                    alpha_rad = np.arctan2(dx, dy)
                    if alpha_rad < 0.0:
                        alpha_rad += 2.0 * np.pi
                    comp = np.degrees(alpha_rad) if obs.is_angle_deg else alpha_rad
                    comp_values[i] = comp

                    # Angle misclosure in radians
                    obs_rad = np.radians(obs.value) if obs.is_angle_deg else obs.value
                    d_theta = obs_rad - alpha_rad
                    # Wrap misclosure into [-pi, pi]
                    d_theta = (d_theta + np.pi) % (2.0 * np.pi) - np.pi
                    l_vector[i] = d_theta

                    d2 = dist_2d * dist_2d
                    if f"{obs.from_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_e"]] = -dy / d2
                    if f"{obs.from_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_n"]] = dx / d2

                    if obs.to_station and f"{obs.to_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_e"]] = dy / d2
                    if obs.to_station and f"{obs.to_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_n"]] = -dx / d2

                elif obs.obs_type == "height_diff":
                    comp = dz
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp

                    if self.is_3d and f"{obs.from_station}_h" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_h"]] = -1.0
                    if self.is_3d and obs.to_station and f"{obs.to_station}_h" in param_map:
                        a_mat[i, param_map[f"{obs.to_station}_h"]] = 1.0

                elif obs.obs_type == "easting":
                    comp = from_pos[0]
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp
                    if f"{obs.from_station}_e" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_e"]] = 1.0

                elif obs.obs_type == "northing":
                    comp = from_pos[1]
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp
                    if f"{obs.from_station}_n" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_n"]] = 1.0

                elif obs.obs_type == "height":
                    comp = from_pos[2]
                    comp_values[i] = comp
                    l_vector[i] = obs.value - comp
                    if self.is_3d and f"{obs.from_station}_h" in param_map:
                        a_mat[i, param_map[f"{obs.from_station}_h"]] = 1.0

            # Solve normal equations: N * dx = u
            # N = A^T P A,  u = A^T P l
            n_mat = a_mat.T @ p_mat @ a_mat
            u_vec = a_mat.T @ p_mat @ l_vector

            # Regularization if slightly ill-conditioned
            delta_x = np.linalg.solve(n_mat, u_vec)

            # Update coordinates
            for name, stn in self.stations.items():
                if f"{name}_e" in param_map:
                    cur_coords[name][0] += delta_x[param_map[f"{name}_e"]]
                if f"{name}_n" in param_map:
                    cur_coords[name][1] += delta_x[param_map[f"{name}_n"]]
                if self.is_3d and f"{name}_h" in param_map:
                    cur_coords[name][2] += delta_x[param_map[f"{name}_h"]]

            max_shift = float(np.max(np.abs(delta_x)))
            if max_shift < tolerance:
                converged = True
                break

        # A posteriori statistics
        v_vector = a_mat @ delta_x - l_vector
        vtpv = float(v_vector.T @ p_mat @ v_vector)
        sigma_0_squared = vtpv / float(dof)
        sigma_0 = float(np.sqrt(sigma_0_squared))

        # Chi-square global test: H0: sigma^2 = 1.0
        chi2_stat = vtpv
        chi2_lower = float(stats.chi2.ppf(alpha / 2.0, dof))
        chi2_upper = float(stats.chi2.ppf(1.0 - alpha / 2.0, dof))
        chi2_passed = bool(chi2_lower <= chi2_stat <= chi2_upper)

        # Covariance matrix of parameters: Sigma_x = sigma_0^2 * N^-1
        n_inv = np.linalg.inv(n_mat)
        cov_x = sigma_0_squared * n_inv

        # Error ellipses & station standard errors
        error_ellipses: Dict[str, ErrorEllipse] = {}
        station_std_errors: Dict[str, Tuple[float, float, float]] = {}

        # 95% confidence expansion factor for 2D ellipse (c = sqrt(chi2_inv(2, 0.95)))
        c_95 = float(np.sqrt(stats.chi2.ppf(0.95, df=2)))  # ~ 2.4477

        for name, stn in self.stations.items():
            has_e = f"{name}_e" in param_map
            has_n = f"{name}_n" in param_map
            has_h = f"{name}_h" in param_map

            sig_e = float(np.sqrt(cov_x[param_map[f"{name}_e"], param_map[f"{name}_e"]])) if has_e else 0.0
            sig_n = float(np.sqrt(cov_x[param_map[f"{name}_n"], param_map[f"{name}_n"]])) if has_n else 0.0
            sig_h = float(np.sqrt(cov_x[param_map[f"{name}_h"], param_map[f"{name}_h"]])) if has_h else 0.0
            station_std_errors[name] = (sig_e, sig_n, sig_h)

            if has_e and has_n:
                idx_e = param_map[f"{name}_e"]
                idx_n = param_map[f"{name}_n"]
                var_e = cov_x[idx_e, idx_e]
                var_n = cov_x[idx_n, idx_n]
                cov_en = cov_x[idx_e, idx_n]

                term_diff = var_e - var_n
                term_root = np.sqrt(term_diff * term_diff + 4.0 * cov_en * cov_en)

                lambda_1 = 0.5 * (var_e + var_n + term_root)
                lambda_2 = 0.5 * (var_e + var_n - term_root)
                lambda_2 = max(0.0, lambda_2)

                a_std = float(np.sqrt(lambda_1))
                b_std = float(np.sqrt(lambda_2))
                a_95 = a_std * c_95
                b_95 = b_std * c_95

                # Orientation angle theta clockwise from North
                theta_rad = 0.5 * np.arctan2(2.0 * cov_en, var_n - var_e)
                theta_deg = float(np.degrees(theta_rad)) % 180.0

                error_ellipses[name] = ErrorEllipse(
                    station_name=name,
                    semi_major_std=a_std,
                    semi_minor_std=b_std,
                    semi_major_95=a_95,
                    semi_minor_95=b_95,
                    azimuth_deg=theta_deg,
                    sigma_e=sig_e,
                    sigma_n=sig_n,
                    sigma_en=float(cov_en),
                )

        # Residual analysis & Baarda w-test
        # Q_v = P^-1 - A * N^-1 * A^T
        # Redundancy matrix R = Q_v * P
        p_inv = np.diag(1.0 / p_diag)
        q_v = p_inv - a_mat @ n_inv @ a_mat.T
        r_matrix = q_v @ p_mat

        # Critical value for outlier detection
        w_crit = float(stats.norm.ppf(1.0 - outlier_alpha / 2.0))

        residuals_list: List[ResidualRecord] = []
        for i, obs in enumerate(self.observations):
            q_vii = max(1e-15, float(q_v[i, i]))
            redundancy = float(r_matrix[i, i])
            # Baarda normalized residual: w_i = -v_i / (sigma_0_apriori * sqrt(q_vii))
            # With a priori sigma_0 = 1.0
            w_stat = float(-v_vector[i] / np.sqrt(q_vii))
            is_outlier = abs(w_stat) > w_crit

            residuals_list.append(
                ResidualRecord(
                    obs_id=obs.obs_id,
                    obs_type=obs.obs_type,
                    from_station=obs.from_station,
                    to_station=obs.to_station,
                    observed=obs.value,
                    computed=float(comp_values[i]),
                    residual=float(v_vector[i]),
                    std_dev=obs.std_dev,
                    redundancy=redundancy,
                    normalized_residual_w=w_stat,
                    is_outlier=is_outlier,
                )
            )

        # Build adjusted station dict
        adjusted_stations: Dict[str, Station] = {}
        for name, stn in self.stations.items():
            adjusted_stations[name] = Station(
                name=name,
                easting=float(cur_coords[name][0]),
                northing=float(cur_coords[name][1]),
                height=float(cur_coords[name][2]),
                fixed_e=stn.fixed_e,
                fixed_n=stn.fixed_n,
                fixed_h=stn.fixed_h,
                description=stn.description,
            )

        return AdjustmentResult(
            converged=converged,
            iterations=iteration,
            n_obs=n_obs,
            n_unknowns=n_u,
            degrees_of_freedom=dof,
            vtpv=vtpv,
            sigma_0_squared=sigma_0_squared,
            sigma_0=sigma_0,
            chi2_test_passed=chi2_passed,
            chi2_stat=chi2_stat,
            chi2_lower=chi2_lower,
            chi2_upper=chi2_upper,
            alpha=alpha,
            adjusted_stations=adjusted_stations,
            param_cov_matrix=cov_x,
            error_ellipses=error_ellipses,
            residuals=residuals_list,
            station_std_errors=station_std_errors,
        )
