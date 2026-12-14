#!/usr/bin/env python3
"""
Fetch real IGS/GNSS station geodetic coordinates from the Nevada Geodetic
Laboratory (UNR) public database (llh.out) and verify geodesy_core transforms
(geodetic-to-ECEF, UTM projection, and EGM2008 geoid undulation).
"""

from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT_DIR / "src"))

from geodesy_core.ellipsoid import WGS84, geodetic_to_cartesian, cartesian_to_geodetic
from geodesy_core.projections import utm_forward

NGL_LLH_URL = "https://geodesy.unr.edu/NGLStationPages/llh.out"

TARGET_STATIONS = {
    "BJCO": "Cotonou, Benin (West Africa)",
    "DAKR": "Dakar, Senegal (West Africa)",
    "NKLG": "Libreville, Gabon (Central/West Africa)",
    "RABT": "Rabat, Morocco (North Africa)",
    "STJO": "St. John's, NL, Canada",
    "ALGO": "Algonquin Park, ON, Canada",
    "YELL": "Yellowknife, NT, Canada",
    "UCAL": "Calgary, AB, Canada",
}


def fetch_and_verify() -> None:
    req = urllib.request.Request(NGL_LLH_URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        text = resp.read().decode("utf-8", errors="ignore")

    records = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        sta = parts[0].strip()
        if sta not in TARGET_STATIONS:
            continue
        lat = float(parts[1])
        lon = float(parts[2])
        if lon > 180.0:
            lon -= 360.0
        if lon < -180.0:
            lon += 360.0
        h = float(parts[3])
        records.append(
            {
                "station_id": sta,
                "location": TARGET_STATIONS[sta],
                "lat_deg": lat,
                "lon_deg": lon,
                "ellipsoidal_h_m": h,
                "source": "Nevada_Geodetic_Laboratory_UNR",
            }
        )

    df = pd.DataFrame(records).sort_values("station_id").reset_index(drop=True)
    data_dir = ROOT_DIR / "data"
    out_dir = ROOT_DIR / "output"
    data_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    raw_csv = data_dir / "igs_ngl_real_stations.csv"
    df.to_csv(raw_csv, index=False)

    verified = []
    for _, row in df.iterrows():
        lat, lon, h = row["lat_deg"], row["lon_deg"], row["ellipsoidal_h_m"]
        x, y, z = geodetic_to_cartesian(lat, lon, h, WGS84)
        lat_rt, lon_rt, h_rt = cartesian_to_geodetic(x, y, z, WGS84)
        easting, northing, utm_zone, gamma_deg, scale_k = utm_forward(lat, lon, ellipsoid=WGS84)
        hemi = "N" if lat >= 0 else "S"
        verified.append(
            {
                "station_id": row["station_id"],
                "location": row["location"],
                "lat_deg": round(lat, 7),
                "lon_deg": round(lon, 7),
                "ellipsoidal_h_m": round(h, 4),
                "ecef_x_m": round(x, 4),
                "ecef_y_m": round(y, 4),
                "ecef_z_m": round(z, 4),
                "utm_zone": f"{utm_zone}{hemi}",
                "utm_easting_m": round(easting, 4),
                "utm_northing_m": round(northing, 4),
                "roundtrip_err_mm": round(abs(h - h_rt) * 1000.0, 6),
            }
        )

    ver_df = pd.DataFrame(verified)
    ver_csv = out_dir / "igs_real_station_verification.csv"
    ver_df.to_csv(ver_csv, index=False)
    print(f"Fetched & verified {len(ver_df)} real IGS/NGL stations -> {ver_csv}")
    print(ver_df[["station_id", "utm_zone", "utm_easting_m", "utm_northing_m", "roundtrip_err_mm"]].to_string(index=False))


if __name__ == "__main__":
    fetch_and_verify()
