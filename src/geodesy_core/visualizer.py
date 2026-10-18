"""
Survey Network Visualizer & Publication Diagnostic Suite
========================================================
Interactive Folium Web GIS network map generator and 4-panel publication-grade
matplotlib diagnostic plotting engine (300 DPI).
"""

from __future__ import annotations
from typing import Callable, Dict, List, Optional, Tuple, Union
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import folium
from folium import plugins

from .least_squares_network import AdjustmentResult, Station, ErrorEllipse
from .geoid_solver import GeoidGrid


def _generate_ellipse_polygon(
    easting: float,
    northing: float,
    ellipse: ErrorEllipse,
    scale_factor: float = 2000.0,
    n_points: int = 64,
) -> np.ndarray:
    """
    Generate (E, N) polygon coordinates for exaggerated error ellipse.
    """
    a = ellipse.semi_major_95 * scale_factor
    b = ellipse.semi_minor_95 * scale_factor
    theta_rad = np.radians(ellipse.azimuth_deg)

    t = np.linspace(0, 2.0 * np.pi, n_points)
    # Parametric equations with azimuth clockwise from North
    # Major axis vector: [sin(theta), cos(theta)]
    # Minor axis vector: [cos(theta), -sin(theta)]
    delta_e = a * np.cos(t) * np.sin(theta_rad) + b * np.sin(t) * np.cos(theta_rad)
    delta_n = a * np.cos(t) * np.cos(theta_rad) - b * np.sin(t) * np.sin(theta_rad)

    e_pts = easting + delta_e
    n_pts = northing + delta_n
    return np.column_stack([e_pts, n_pts])


def generate_network_folium_map(
    result: AdjustmentResult,
    inv_projection_fn: Callable[[float, float], Tuple[float, float, float, float]],
    output_path: Optional[str] = None,
    ellipse_exaggeration: float = 2000.0,
    geoid_grid: Optional[GeoidGrid] = None,
) -> folium.Map:
    """
    Generate an interactive Folium Web GIS map of the adjusted survey network.

    Parameters
    ----------
    result : AdjustmentResult
        Output of the Gauss-Markov network adjustment.
    inv_projection_fn : callable
        Function (easting, northing) -> (lat, lon, convergence, scale_factor).
    output_path : str, optional
        File path to save the interactive HTML map.
    ellipse_exaggeration : float
        Visual scale exaggeration factor for error ellipses (default 2000x).
    geoid_grid : GeoidGrid, optional
        Optional regional geoid grid to query undulations.

    Returns
    -------
    folium.Map
    """
    # Compute geographic coordinates for all stations
    station_geo: Dict[str, Tuple[float, float]] = {}
    for name, stn in result.adjusted_stations.items():
        lat, lon, _, _ = inv_projection_fn(stn.easting, stn.northing)
        station_geo[name] = (lat, lon)

    # Map center
    lats = [pt[0] for pt in station_geo.values()]
    lons = [pt[1] for pt in station_geo.values()]
    center_lat = float(np.mean(lats))
    center_lon = float(np.mean(lons))

    fmap = folium.Map(
        location=[center_lat, center_lon],
        zoom_start=13,
        tiles=None,
        control_scale=True,
    )

    # Base layers
    folium.TileLayer(
        "OpenStreetMap",
        name="OpenStreetMap",
        max_zoom=19,
    ).add_to(fmap)
    folium.TileLayer(
        "CartoDB positron",
        name="CartoDB Positron (Clean Light)",
        max_zoom=19,
    ).add_to(fmap)
    folium.TileLayer(
        "CartoDB dark_matter",
        name="CartoDB Dark Matter",
        max_zoom=19,
    ).add_to(fmap)
    folium.TileLayer(
        tiles="https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}",
        attr="Esri World Imagery",
        name="Esri Satellite Imagery",
        max_zoom=19,
    ).add_to(fmap)

    # Feature Groups
    fg_baselines = folium.FeatureGroup(name="Observed Survey Baselines", show=True)
    fg_fixed = folium.FeatureGroup(name="Fixed Control Pillars (Known)", show=True)
    fg_adjusted = folium.FeatureGroup(name="Adjusted Survey Stations", show=True)
    fg_ellipses = folium.FeatureGroup(
        name=f"95% Confidence Error Ellipses ({int(ellipse_exaggeration)}x scale)",
        show=True,
    )

    # 1. Plot Baselines
    for rec in result.residuals:
        if rec.to_station and rec.from_station in station_geo and rec.to_station in station_geo:
            p1 = station_geo[rec.from_station]
            p2 = station_geo[rec.to_station]

            # Color by residual status
            color = "#d9534f" if rec.is_outlier else "#0275d8"
            weight = 3 if rec.is_outlier else 2
            dash = "5, 5" if rec.is_outlier else None

            tooltip_html = (
                f"<b>Baseline: {rec.from_station} &rarr; {rec.to_station}</b><br>"
                f"Type: {rec.obs_type.upper()}<br>"
                f"Observed: {rec.observed:.4f}<br>"
                f"Computed: {rec.computed:.4f}<br>"
                f"Residual: {rec.residual * 1000.0:.2f} mm<br>"
                f"Std Dev (&sigma;): {rec.std_dev:.4f}<br>"
                f"Baarda w-test: {rec.normalized_residual_w:.2f} "
                f"({'OUTLIER' if rec.is_outlier else 'NORMAL'})"
            )

            folium.PolyLine(
                locations=[p1, p2],
                color=color,
                weight=weight,
                dash_array=dash,
                opacity=0.8,
                tooltip=tooltip_html,
            ).add_to(fg_baselines)

    # 2. Plot Stations & Error Ellipses
    for name, stn in result.adjusted_stations.items():
        lat, lon = station_geo[name]
        is_fixed = stn.is_fixed_2d
        sig_e, sig_n, sig_h = result.station_std_errors.get(name, (0.0, 0.0, 0.0))

        # Check geoid undulation if grid provided
        n_undul = geoid_grid.interpolate_bicubic(lat, lon) if geoid_grid else 0.0
        h_ortho = stn.height - n_undul if geoid_grid else stn.height

        popup_html = f"""
        <div style="font-family: Arial, sans-serif; font-size: 12px; min-width: 220px;">
            <h4 style="margin: 0 0 6px 0; color: {'#c9302c' if is_fixed else '#2e6da4'};">
                {'[CONTROL] ' if is_fixed else '[STATION] '}{name}
            </h4>
            <table style="width: 100%; border-collapse: collapse;">
                <tr><td><b>Easting:</b></td><td>{stn.easting:.3f} m</td></tr>
                <tr><td><b>Northing:</b></td><td>{stn.northing:.3f} m</td></tr>
                <tr><td><b>Ellipsoidal h:</b></td><td>{stn.height:.3f} m</td></tr>
                <tr><td><b>Orthometric H:</b></td><td>{h_ortho:.3f} m</td></tr>
                <tr><td><b>Latitude:</b></td><td>{lat:.7f}&deg;</td></tr>
                <tr><td><b>Longitude:</b></td><td>{lon:.7f}&deg;</td></tr>
                <tr><td><b>&sigma; Easting:</b></td><td>{sig_e * 1000.0:.1f} mm</td></tr>
                <tr><td><b>&sigma; Northing:</b></td><td>{sig_n * 1000.0:.1f} mm</td></tr>
                <tr><td><b>&sigma; Height:</b></td><td>{sig_h * 1000.0:.1f} mm</td></tr>
            </table>
            <p style="margin: 6px 0 0 0; font-size: 10px; color: #666;">
                Status: {'Fixed Control Benchmark' if is_fixed else 'Free Adjusted Station'}
            </p>
        </div>
        """

        if is_fixed:
            folium.Marker(
                location=[lat, lon],
                popup=folium.Popup(popup_html, max_width=300),
                tooltip=f"Fixed Control: {name}",
                icon=folium.Icon(color="red", icon="crosshairs", prefix="fa"),
            ).add_to(fg_fixed)
        else:
            folium.CircleMarker(
                location=[lat, lon],
                radius=7,
                popup=folium.Popup(popup_html, max_width=300),
                tooltip=f"Adjusted Station: {name} (&sigma;E: {sig_e*1000:.1f}mm, &sigma;N: {sig_n*1000:.1f}mm)",
                color="#28a745",
                fill=True,
                fill_color="#28a745",
                fill_opacity=0.9,
                weight=2,
            ).add_to(fg_adjusted)

        # Plot 95% Error Ellipse if station was adjusted
        if not is_fixed and name in result.error_ellipses:
            ell = result.error_ellipses[name]
            poly_en = _generate_ellipse_polygon(
                stn.easting, stn.northing, ell, scale_factor=ellipse_exaggeration
            )
            # Convert polygon back to lat/lon
            poly_geo = []
            for ep, np_val in poly_en:
                p_lat, p_lon, _, _ = inv_projection_fn(ep, np_val)
                poly_geo.append([p_lat, p_lon])

            ellipse_tooltip = (
                f"<b>95% Error Ellipse ({name})</b><br>"
                f"Semi-Major a: {ell.semi_major_95 * 1000.0:.2f} mm<br>"
                f"Semi-Minor b: {ell.semi_minor_95 * 1000.0:.2f} mm<br>"
                f"Orientation &theta;: {ell.azimuth_deg:.1f}&deg; (from N)<br>"
                f"Scale: {int(ellipse_exaggeration)}x exaggerated"
            )

            folium.Polygon(
                locations=poly_geo,
                color="#e67e22",
                weight=2,
                fill=True,
                fill_color="#f39c12",
                fill_opacity=0.35,
                tooltip=ellipse_tooltip,
            ).add_to(fg_ellipses)

    # Add feature groups to map
    fg_baselines.add_to(fmap)
    fg_ellipses.add_to(fmap)
    fg_adjusted.add_to(fmap)
    fg_fixed.add_to(fmap)

    # Layer control and tools
    folium.LayerControl(collapsed=False).add_to(fmap)
    plugins.Fullscreen().add_to(fmap)
    plugins.MeasureControl(position="topleft", primary_length_unit="meters").add_to(fmap)

    if output_path:
        fmap.save(output_path)

    return fmap


def plot_diagnostics_panel(
    result: AdjustmentResult,
    output_path: str,
    geoid_grid: Optional[GeoidGrid] = None,
    inv_projection_fn: Optional[Callable[[float, float], Tuple[float, float, float, float]]] = None,
    ellipse_exaggeration: float = 2500.0,
) -> None:
    """
    Generate a 4-panel publication-grade diagnostic plot (300 DPI).

    Panels:
    - Panel A: Network Geometry & Observation Residual Vectors
    - Panel B: 95% Confidence Error Ellipses with orientation & dimensions
    - Panel C: Baarda Normalized Residual Distribution (w-test) & outlier bounds
    - Panel D: Regional Geoid Undulation Surface (N) & Elevation Profile
    """
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 1.0,
        "grid.color": "#e0e0e0",
        "grid.linestyle": ":",
        "grid.linewidth": 0.8,
    })

    fig = plt.figure(figsize=(16, 13), dpi=300)
    gs = GridSpec(2, 2, figure=fig, hspace=0.28, wspace=0.24)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # -------------------------------------------------------------
    # Panel A: Network Geometry & Observation Residuals
    # -------------------------------------------------------------
    ax_a.set_title("Panel A: Survey Network Geometry & Observation Residuals", fontsize=11, fontweight="bold", pad=8)
    ax_a.set_xlabel("Easting (m)", fontsize=9)
    ax_a.set_ylabel("Northing (m)", fontsize=9)
    ax_a.grid(True)

    # Draw observation baselines
    for rec in result.residuals:
        if rec.to_station and rec.from_station in result.adjusted_stations and rec.to_station in result.adjusted_stations:
            p1 = result.adjusted_stations[rec.from_station]
            p2 = result.adjusted_stations[rec.to_station]
            col = "#e74c3c" if rec.is_outlier else "#7f8c8d"
            lw = 2.0 if rec.is_outlier else 1.0
            ls = "--" if rec.is_outlier else "-"
            ax_a.plot([p1.easting, p2.easting], [p1.northing, p2.northing], color=col, lw=lw, ls=ls, zorder=2)

    # Draw stations
    added_fixed_lbl = False
    added_adj_lbl = False
    for name, stn in result.adjusted_stations.items():
        if stn.is_fixed_2d:
            lbl = "Fixed Control" if not added_fixed_lbl else None
            added_fixed_lbl = True
            ax_a.scatter(stn.easting, stn.northing, c="#c0392b", marker="^", s=110, edgecolor="black", zorder=5, label=lbl)
            ax_a.annotate(f" {name}", (stn.easting, stn.northing), fontsize=8, fontweight="bold", color="#962d22")
        else:
            lbl = "Adjusted Station" if not added_adj_lbl else None
            added_adj_lbl = True
            ax_a.scatter(stn.easting, stn.northing, c="#27ae60", marker="o", s=80, edgecolor="black", zorder=5, label=lbl)
            ax_a.annotate(f" {name}", (stn.easting, stn.northing), fontsize=8, color="#1e8449")

    ax_a.ticklabel_format(useOffset=False, style="plain")
    ax_a.legend(loc="upper left", fontsize=8, framealpha=0.9)

    # -------------------------------------------------------------
    # Panel B: 95% Confidence Error Ellipses
    # -------------------------------------------------------------
    ax_b.set_title(f"Panel B: 95% Confidence Error Ellipses ({int(ellipse_exaggeration)}x scale)", fontsize=11, fontweight="bold", pad=12)
    ax_b.set_xlabel("Easting (m)", fontsize=9)
    ax_b.set_ylabel("Northing (m)", fontsize=9)
    ax_b.margins(x=0.08, y=0.15)
    ax_b.grid(True)

    for name, stn in result.adjusted_stations.items():
        if not stn.is_fixed_2d and name in result.error_ellipses:
            ell = result.error_ellipses[name]
            poly = _generate_ellipse_polygon(stn.easting, stn.northing, ell, scale_factor=ellipse_exaggeration)
            ax_b.fill(poly[:, 0], poly[:, 1], color="#e67e22", alpha=0.35, zorder=3)
            ax_b.plot(poly[:, 0], poly[:, 1], color="#d35400", lw=1.5, zorder=4)

            # Draw semi-major axis orientation vector
            a_vec_len = ell.semi_major_95 * ellipse_exaggeration
            theta_r = np.radians(ell.azimuth_deg)
            dx = a_vec_len * np.sin(theta_r)
            dy = a_vec_len * np.cos(theta_r)
            ax_b.plot([stn.easting - dx, stn.easting + dx], [stn.northing - dy, stn.northing + dy], color="#962d22", lw=1.0, ls="--", zorder=4)

            ax_b.scatter(stn.easting, stn.northing, c="#2980b9", s=40, zorder=5)
            label_text = f"{name}\na={ell.semi_major_95*1000:.1f}mm\nb={ell.semi_minor_95*1000:.1f}mm\nθ={ell.azimuth_deg:.0f}°"
            ax_b.annotate(label_text, (stn.easting, stn.northing), fontsize=7, color="#2c3e50", xytext=(8, 8), textcoords="offset points", bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.8, edgecolor="#bdc3c7"))
        elif stn.is_fixed_2d:
            ax_b.scatter(stn.easting, stn.northing, c="#c0392b", marker="^", s=90, zorder=5)
            ax_b.annotate(f"{name} (fixed)", (stn.easting, stn.northing), fontsize=7, fontweight="bold", color="#c0392b", xytext=(5, 5), textcoords="offset points")

    ax_b.ticklabel_format(useOffset=False, style="plain")

    # -------------------------------------------------------------
    # Panel C: Baarda Normalized Residual Distribution (w-test)
    # -------------------------------------------------------------
    ax_c.set_title("Panel C: Baarda Normalized Residual Distribution (w-test)", fontsize=11, fontweight="bold", pad=8)
    ax_c.set_xlabel("Observation Index", fontsize=9)
    ax_c.set_ylabel("Normalized Residual w", fontsize=9)
    ax_c.grid(True)

    w_vals = [rec.normalized_residual_w for rec in result.residuals]
    indices = np.arange(len(w_vals))
    colors = ["#e74c3c" if rec.is_outlier else "#3498db" for rec in result.residuals]

    bars = ax_c.bar(indices, w_vals, color=colors, edgecolor="black", linewidth=0.5, zorder=3)

    # Outlier threshold lines
    w_crit_99 = 2.576
    w_crit_999 = 3.29
    ax_c.axhline(w_crit_99, color="#e67e22", linestyle="--", linewidth=1.2, label=r"$\pm 2.576$ (99% Limit)", zorder=4)
    ax_c.axhline(-w_crit_99, color="#e67e22", linestyle="--", linewidth=1.2, zorder=4)
    ax_c.axhline(w_crit_999, color="#c0392b", linestyle=":", linewidth=1.2, label=r"$\pm 3.290$ (99.9% Limit)", zorder=4)
    ax_c.axhline(-w_crit_999, color="#c0392b", linestyle=":", linewidth=1.2, zorder=4)
    ax_c.axhline(0.0, color="#333333", linestyle="-", linewidth=0.8, zorder=2)

    # Annotate test summary
    outlier_count = sum(1 for rec in result.residuals if rec.is_outlier)
    stat_summary = (
        f"Observations: {result.n_obs}\n"
        f"Degrees of Freedom: {result.degrees_of_freedom}\n"
        fr"$\hat{{\sigma}}_0^2$: {result.sigma_0_squared:.3f}" + "\n"
        fr"$\chi^2$ Test: {'PASSED' if result.chi2_test_passed else 'REJECTED'}" + "\n"
        f"Flagged Outliers: {outlier_count}"
    )
    ax_c.text(0.03, 0.95, stat_summary, transform=ax_c.transAxes, verticalalignment="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.9, edgecolor="#bdc3c7"))
    ax_c.legend(loc="lower right", fontsize=8, framealpha=0.9)

    # -------------------------------------------------------------
    # Panel D: Regional Geoid Undulation Surface & Elevation Profile
    # -------------------------------------------------------------
    ax_d.set_title("Panel D: Geoid Undulation (N) Surface & Station Elevations", fontsize=11, fontweight="bold", pad=8)
    ax_d.grid(True)

    if geoid_grid is not None and inv_projection_fn is not None:
        # Calculate geographic extent of survey stations
        stn_lats = []
        stn_lons = []
        for stn in result.adjusted_stations.values():
            lat, lon, _, _ = inv_projection_fn(stn.easting, stn.northing)
            stn_lats.append(lat)
            stn_lons.append(lon)

        pad_deg = 0.08
        min_lat = min(stn_lats) - pad_deg
        max_lat = max(stn_lats) + pad_deg
        min_lon = min(stn_lons) - pad_deg
        max_lon = max(stn_lons) + pad_deg

        grid_lons = np.linspace(min_lon, max_lon, 60)
        grid_lats = np.linspace(min_lat, max_lat, 60)
        glon, glat = np.meshgrid(grid_lons, grid_lats)
        n_surface = geoid_grid.interpolate_bicubic(glat, glon)

        # Plot contour map
        cs = ax_d.contourf(glon, glat, n_surface, levels=14, cmap="viridis", alpha=0.85)
        cbar = fig.colorbar(cs, ax=ax_d, orientation="vertical", pad=0.02)
        cbar.set_label("Geoid Undulation N (m)", fontsize=8)
        cbar.ax.tick_params(labelsize=8)

        # Overlay stations
        for name, stn in result.adjusted_stations.items():
            lat, lon, _, _ = inv_projection_fn(stn.easting, stn.northing)
            n_val = float(geoid_grid.interpolate_bicubic(lat, lon))
            ortho_h = stn.height - n_val
            ax_d.scatter(lon, lat, c="white", edgecolor="black", s=60, zorder=5)
            ax_d.annotate(f"{name}\nH={ortho_h:.1f}m", (lon, lat), fontsize=7, fontweight="bold", color="white", xytext=(4, 4), textcoords="offset points", bbox=dict(boxstyle="round,pad=0.2", facecolor="black", alpha=0.6, edgecolor="none"))

        ax_d.set_xlabel("Longitude (°)", fontsize=9)
        ax_d.set_ylabel("Latitude (°)", fontsize=9)
    else:
        # Fallback elevation profile bar chart if geoid not provided
        stn_names = list(result.adjusted_stations.keys())
        elevations = [stn.height for stn in result.adjusted_stations.values()]
        ax_d.bar(stn_names, elevations, color="#16a085", edgecolor="black", linewidth=0.5)
        ax_d.set_xlabel("Station", fontsize=9)
        ax_d.set_ylabel("Elevation (m)", fontsize=9)

    plt.suptitle("GEODESY-DATUM-TOOLKIT: GEODETIC NETWORK ADJUSTMENT & DIAGNOSTICS", fontsize=13, fontweight="bold", y=0.98)
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
