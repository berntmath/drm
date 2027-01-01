#!/usr/bin/env bash

#********************************************************************************
# Project:      The Distributed Regression Model (DRM) 
# Filename:     plot_austen_catchment.bash
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no#
#
# This software is released under the MIT license:
# Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>
#********************************************************************************

# Using Generic Mapping Tools (GMT)
# Plot the Austena catchment on a map of southern Norway.
# https://www.generic-mapping-tools.org/ 
# gmt --version 6.5.0
# Requires GDAL's ogr2ogr to reproject the shapefile.

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

tmpdir="$(mktemp -d)"
trap 'rm -f -- "$tmpdir/catchment.gmt"; rmdir -- "$tmpdir"' EXIT

# The shapefile is in ETRS89 / UTM zone 32N; GMT's map uses geographic coordinates.
ogr2ogr -f GMT "$tmpdir/catchment.gmt" easter.shp -t_srs EPSG:4326 -select ID

gmt begin austenaa_catchment pdf,png
    gmt set MAP_FRAME_TYPE plain FONT_ANNOT_PRIMARY 9p FONT_TITLE 14p
    gmt coast -R4/11/57.5/61 -JM12c -Di+f \
        -Glightgray -Slightblue -W0.5p -N1/0.5p,gray \
        -Bxa2f1 -Bya1f0.5 -BWSen+t"Southern Norway"
    gmt plot "$tmpdir/catchment.gmt" -Gred -W0.8p,darkred -l"Austena catchment"
    gmt legend -DjTR+o0.2c -F+gwhite+p0.5p
gmt end

printf 'Created %s/austenaa_catchment.pdf and %s/austenaa_catchment.png\n' "$SCRIPT_DIR" "$SCRIPT_DIR"


