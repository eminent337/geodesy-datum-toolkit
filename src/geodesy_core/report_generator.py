"""
Engineering Adjustment Report Generator (Markdown & CSV)
=========================================================
Generates comprehensive, publication-grade geodetic survey adjustment reports
in Markdown format and structured CSV coordinate/precision tables.
"""

from __future__ import annotations
import csv
from datetime import datetime
from typing import Callable, Optional, Tuple
import numpy as np

from .least_squares_network import AdjustmentResult
from .geoid_solver import GeoidGrid


def generate_markdown_report(
    result: AdjustmentResult,
    output_path: Optional[str] = None,
    project_name: str = "National Geodetic Control Survey Network Adjustment",
    ellipsoid_name: str = "WGS 84 (EPSG:4326)",
    projection_name: str = "UTM Zone 30N (WGS 84)",
    geoid_model_name: str = "EGM2008 Regional West Africa / Ghana Model",
    inv_projection_fn: Optional[Callable[[float, float], Tuple[float, float, float, float]]] = None,
    geoid_grid: Optional[GeoidGrid] = None,
) -> str:
    """
    Generate a comprehensive engineering Markdown adjustment report.
    """
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    # Format Markdown
    md = []
    md.append(f"# 📐 Geodetic Survey Network Adjustment Report")
    md.append(f"**Project:** {project_name}  ")
    md.append(f"**Execution Timestamp:** {timestamp}  ")
    md.append(f"**Software Engine:** `geodesy-datum-toolkit v1.0.0` (Rigorous Gauss-Markov Least-Squares Engine)  \n")
    md.append("---\n")

    # 1. Executive Summary
    md.append("## 1. Executive Adjustment Summary")
    md.append("| Metric | Value | Reference / Notes |")
    md.append("| :--- | :--- | :--- |")
    md.append(f"| **Convergence Status** | `{'CONVERGED' if result.converged else 'FAILED'}` | Sub-millimeter position stabilization ({result.iterations} iterations) |")
    md.append(f"| **Total Observations (n)** | `{result.n_obs}` | Distance baselines, azimuths, leveling differences |")
    md.append(f"| **Unknown Parameters (u)** | `{result.n_unknowns}` | Coordinate state vector dimensions |")
    md.append(f"| **Degrees of Freedom (r = n - u)** | `{result.degrees_of_freedom}` | Network redundancy index |")
    md.append(f"| **Weighted Residuals Sum ($V^T P V$)** | `{result.vtpv:.4f}` | Quadratic form of observational residuals |")
    md.append(fr"| **A Posteriori Variance Factor ($\hat{{\sigma}}_0^2$)** | `{result.sigma_0_squared:.4f}` | Ratio to a priori variance ($\sigma_0^2 = 1.0$) |")
    md.append(fr"| **Standard Error of Unit Weight ($\hat{{\sigma}}_0$)** | `{result.sigma_0:.4f}` | Dispersion scale factor |")
    md.append("\n")

    # 2. Global Chi-Square Goodness-of-Fit Test
    verdict_badge = "**PASSED (Accept Null Hypothesis $H_0$)**" if result.chi2_test_passed else "**REJECTED (Reject Null Hypothesis $H_0$)**"
    explanation = (
        "The observational errors are statistically consistent with a priori stochastic models."
        if result.chi2_test_passed else
        "Significant scale discordance detected. Check flagged blunders or adjust a priori weighting."
    )
    md.append(r"## 2. Global Chi-Square ($\chi^2$) Goodness-of-Fit Test")
    md.append(f"- **Significance Level ($\\alpha$):** {result.alpha * 100:.1f}% (Two-tailed)")
    md.append(f"- **Test Statistic ($T = V^T P V$):** `{result.chi2_stat:.4f}`")
    md.append(f"- **Critical Acceptance Range:** `[{result.chi2_lower:.4f}, {result.chi2_upper:.4f}]`")
    md.append(f"- **Global Test Verdict:** {verdict_badge}")
    md.append(f"- **Statistical Conclusion:** {explanation}\n")

    # 3. Geodetic Datum & Reference Frame
    md.append("## 3. Geodetic Reference Frame & Projection Specifications")
    md.append(f"- **Reference Ellipsoid:** {ellipsoid_name}")
    md.append(f"- **Coordinate Projection:** {projection_name}")
    md.append(f"- **Vertical Datum / Geoid Model:** {geoid_model_name}")
    md.append(f"- **Orthometric Elevation Relation:** $H = h - N$ (Leveling benchmark calibrated)\n")

    # 4. Adjusted Coordinates & Precision Table
    md.append("## 4. Adjusted Station Coordinates & Empirical Precision")
    md.append(r"| Station | Status | Easting (m) | Northing (m) | Ellips. h (m) | Geoid N (m) | Ortho. H (m) | $\sigma_E$ (mm) | $\sigma_N$ (mm) | $\sigma_H$ (mm) | Latitude (deg) | Longitude (deg) |")
    md.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")

    for name, stn in result.adjusted_stations.items():
        is_fixed = stn.is_fixed_2d
        status = "**FIXED**" if is_fixed else "FREE"
        sig_e, sig_n, sig_h = result.station_std_errors.get(name, (0.0, 0.0, 0.0))

        if inv_projection_fn:
            lat, lon, _, _ = inv_projection_fn(stn.easting, stn.northing)
        else:
            lat, lon = 0.0, 0.0

        if geoid_grid and inv_projection_fn:
            n_undul = float(geoid_grid.interpolate_bicubic(lat, lon))
            ortho_h = stn.height - n_undul
        else:
            n_undul = 0.0
            ortho_h = stn.height

        md.append(
            f"| `{name}` | {status} | `{stn.easting:10.3f}` | `{stn.northing:10.3f}` | "
            f"`{stn.height:7.3f}` | `{n_undul:6.3f}` | `{ortho_h:7.3f}` | "
            f"`{sig_e * 1000.0:5.1f}` | `{sig_n * 1000.0:5.1f}` | `{sig_h * 1000.0:5.1f}` | "
            f"`{lat:10.6f}` | `{lon:10.6f}` |"
        )
    md.append("\n")

    # 5. 95% Confidence Error Ellipses Table
    md.append("## 5. Absolute 95% Confidence Error Ellipses")
    md.append("| Station | Semi-Major $a_{95}$ (mm) | Semi-Minor $b_{95}$ (mm) | Azimuth $\\theta$ (deg) | $\\sigma_E$ (mm) | $\\sigma_N$ (mm) | $\\sigma_{EN}$ ($\\text{mm}^2$) |")
    md.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")

    for name, ell in result.error_ellipses.items():
        md.append(
            f"| `{name}` | `{ell.semi_major_95 * 1000.0:6.2f}` | `{ell.semi_minor_95 * 1000.0:6.2f}` | "
            f"`{ell.azimuth_deg:5.1f}°` | `{ell.sigma_e * 1000.0:5.2f}` | `{ell.sigma_n * 1000.0:5.2f}` | "
            f"`{ell.sigma_en * 1e6:6.2f}` |"
        )
    md.append("\n")

    # 6. Observation Residuals & Baarda w-test Table
    md.append("## 6. Observation Residuals & Baarda Data Snooping ($w$-test)")
    md.append(r"| Obs ID | Type | From | To | Observed | Computed | Residual (mm) | $\sigma_{obs}$ | Redundancy ($r_i$) | Normalized $w$ | Outlier Flag |")
    md.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")

    for rec in result.residuals:
        to_str = rec.to_station if rec.to_station else "-"
        outlier_tag = "**OUTLIER**" if rec.is_outlier else "CLEAN"
        # Unit formatting
        if rec.obs_type == "azimuth":
            obs_str = f"{rec.observed:.4f}°"
            comp_str = f"{rec.computed:.4f}°"
            # Residual in arcseconds
            res_val = rec.residual * 3600.0
            res_str = f"{res_val:.2f}\""
            sig_str = f"{rec.std_dev:.1f}\""
        else:
            obs_str = f"{rec.observed:.4f} m"
            comp_str = f"{rec.computed:.4f} m"
            res_val = rec.residual * 1000.0
            res_str = f"{res_val:.2f} mm"
            sig_str = f"{rec.std_dev * 1000.0:.1f} mm"

        md.append(
            f"| `{rec.obs_id}` | `{rec.obs_type}` | `{rec.from_station}` | `{to_str}` | "
            f"{obs_str} | {comp_str} | `{res_str}` | `{sig_str}` | "
            f"`{rec.redundancy:.3f}` | `{rec.normalized_residual_w:.2f}` | {outlier_tag} |"
        )
    md.append("\n")

    report_text = "\n".join(md)
    if output_path:
        with open(output_path, "w", encoding="utf-8") as f:
            f.write(report_text)

    return report_text


def export_coordinates_to_csv(
    result: AdjustmentResult,
    output_path: str,
    inv_projection_fn: Optional[Callable[[float, float], Tuple[float, float, float, float]]] = None,
    geoid_grid: Optional[GeoidGrid] = None,
) -> None:
    """
    Export adjusted station coordinates, uncertainties, and geoid parameters to CSV.
    """
    fieldnames = [
        "station_id",
        "station_type",
        "easting_m",
        "northing_m",
        "ellipsoidal_height_m",
        "geoid_undulation_m",
        "orthometric_height_m",
        "latitude_deg",
        "longitude_deg",
        "sigma_easting_mm",
        "sigma_northing_mm",
        "sigma_height_mm",
        "semi_major_95_mm",
        "semi_minor_95_mm",
        "ellipse_azimuth_deg",
    ]

    with open(output_path, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        for name, stn in result.adjusted_stations.items():
            is_fixed = stn.is_fixed_2d
            sig_e, sig_n, sig_h = result.station_std_errors.get(name, (0.0, 0.0, 0.0))

            if inv_projection_fn:
                lat, lon, _, _ = inv_projection_fn(stn.easting, stn.northing)
            else:
                lat, lon = 0.0, 0.0

            if geoid_grid and inv_projection_fn:
                n_undul = float(geoid_grid.interpolate_bicubic(lat, lon))
                ortho_h = stn.height - n_undul
            else:
                n_undul = 0.0
                ortho_h = stn.height

            ell = result.error_ellipses.get(name, None)
            a_95 = ell.semi_major_95 * 1000.0 if ell else 0.0
            b_95 = ell.semi_minor_95 * 1000.0 if ell else 0.0
            az_deg = ell.azimuth_deg if ell else 0.0

            writer.writerow({
                "station_id": name,
                "station_type": "FIXED_CONTROL" if is_fixed else "ADJUSTED_STATION",
                "easting_m": f"{stn.easting:.4f}",
                "northing_m": f"{stn.northing:.4f}",
                "ellipsoidal_height_m": f"{stn.height:.4f}",
                "geoid_undulation_m": f"{n_undul:.4f}",
                "orthometric_height_m": f"{ortho_h:.4f}",
                "latitude_deg": f"{lat:.8f}",
                "longitude_deg": f"{lon:.8f}",
                "sigma_easting_mm": f"{sig_e * 1000.0:.2f}",
                "sigma_northing_mm": f"{sig_n * 1000.0:.2f}",
                "sigma_height_mm": f"{sig_h * 1000.0:.2f}",
                "semi_major_95_mm": f"{a_95:.2f}",
                "semi_minor_95_mm": f"{b_95:.2f}",
                "ellipse_azimuth_deg": f"{az_deg:.2f}",
            })
