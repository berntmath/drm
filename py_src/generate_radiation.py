#!/home/bernt/py_env/drm_py/bin/python

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     generate_radiation.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Generates daily FAO-56 extraterrestrial radiation input files for Austenaa.
#
# ********************************************************************************/

"""Generate daily FAO-56 extraterrestrial radiation for Austenaa.

Radiation is in MJ/m2/day on a horizontal surface above the atmosphere.
UTM coordinates are assumed to be WGS84 / UTM zone 32N (EPSG:32632).
ENDDATE is exclusive. Output files are written to the current directory.
"""

import math
from datetime import date, timedelta
from pathlib import Path

from pyproj import Transformer


STARTDATE = "2003-09-01"
ENDDATE = "2026-01-01"
STATIONS = {
    "station1": (436980, 6539220),
    "station2": (433980, 6541208),
}


def extraterrestrial_radiation(latitude_deg, day_of_year):
    """Return daily FAO-56 extraterrestrial radiation in MJ/m2/day."""
    phi = math.radians(latitude_deg)
    angle = 2 * math.pi * day_of_year / 365
    dr = 1 + 0.033 * math.cos(angle)
    declination = 0.409 * math.sin(angle - 1.39)
    cos_ws = -math.tan(phi) * math.tan(declination)
    ws = math.acos(max(-1.0, min(1.0, cos_ws)))
    return (24 * 60 / math.pi) * 0.0820 * dr * (
        ws * math.sin(phi) * math.sin(declination)
        + math.cos(phi) * math.cos(declination) * math.sin(ws)
    )


def generate_radiation(output_directory, start, end):
    """Write station coordinates and daily radiation for [start, end)."""
    if end <= start:
        raise ValueError("End date must be later than start date")

    output_directory = Path(output_directory)
    transformer = Transformer.from_crs("EPSG:32632", "EPSG:4326", always_xy=True)
    latitudes = [
        transformer.transform(easting, northing)[1]
        for easting, northing in STATIONS.values()
    ]

    with (output_directory / "radiation_stations.txt").open("w", encoding="utf-8") as file:
        file.write("IDNR\tutm32_x\tutm32_y\n")
        for name, (easting, northing) in STATIONS.items():
            file.write(f"{name}\t{easting}\t{northing}\n")

    with (output_directory / "austen_radiation.txt").open("w", encoding="utf-8") as file:
        file.write("Date\t" + "\t".join(STATIONS) + "\n")
        day = start
        while day < end:
            day_of_year = day.timetuple().tm_yday
            values = [
                f"{extraterrestrial_radiation(latitude, day_of_year):.6f}"
                for latitude in latitudes
            ]
            file.write(day.strftime("%Y%m%d00") + "\t" + "\t".join(values) + "\n")
            day += timedelta(days=1)


if __name__ == "__main__":
    generate_radiation(".", date.fromisoformat(STARTDATE), date.fromisoformat(ENDDATE))
