#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     make_elevationcells_from_celldata.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Builds representative elevation-band grid cells from fine-resolution cell data.
#
# ********************************************************************************/

"""
@author: Bernt Viggo Matheussen 
@date: Jan 2026. 
This script reads cell data used in the DRM model. 
It generates representative cells based on elevation
The user provides celldata file and specifies how many representatice elevation zones to make.
The output is a new celldata file consisting of larger gridcells. But with relatively correct forestfraction, etc. 
"""

import sys
import os
import datetime
import math
import time
from datetime import date
from datetime import timedelta
from dateutil.relativedelta import relativedelta
import pandas as pd
import numpy as np 
import numpy as np
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
import argparse
from pathlib import Path
import configparser


class CELLDATA:
    def __init__(self):
        self.cellfilename = None
    #------------------------------------------------------------------------------
    def ReadCelldata(self):

        print("ReadCelldata ",  self.cellfilename)
        try:
            f = open(self.cellfilename, 'r')
        except IOError:
            print( "Could not open file: ", self.cellfilename)

        self.df = pd.read_csv(self.cellfilename, sep=r"\s+")
        self.df = self.df.sort_values(by="z", ascending=True)
        rows,cols = self.df.shape
        #print(" nrows, ncols: ", rows, cols)
        f.close()
    #------------------------------------------------------------------------------

    #------------------------------------------------------------------------------
    def MakeZones(self):
        #print(self.df.head())

        N_zones = 10
        z = self.df[["z"]].values
        area = self.df[["area"]].values
        area_fraction= self.df[["area_fraction"]].values
        forestfr = self.df[["forestfr"]].values
        ffr = forestfr * area_fraction  #km2


        # x	y	z	area	area_fraction	forestfr	lakefr	reservoirfr
        lakefr = self.df[["lakefr"]].values
        reservoirfr = self.df[["reservoirfr"]].values

        self.lakefr = lakefr.mean() + reservoirfr.mean()
        print("lakefr= ", self.lakefr)

        n_cells = len(z)

        newarea = (area * area_fraction)/1000000.0
        accarea = newarea * 1.0
        accffr = ffr * 1.0

        for i in range(1,n_cells):
            accarea[i] = accarea[i-1] + newarea[i]
            accffr[i] = accffr[i-1] + ffr[i]

        self.tot_area = newarea.sum()  # km2
        print("tot_area km2: ", self.tot_area)

        dA = self.tot_area / N_zones # 10 zones

        #print("accarea = ", accarea)
        #print("z = ", z)

        # There is something wrong in the first elevation zone. 
        # I think it is caused by the interpolation function extrapolating too much.
        # We override the most downward value with the minimum elevation in the data.
        #min_elev = z.min()
        #print("min_elev= ", min_elev)
        #z[0] = min_elev + 0.01  # add a small
        accarea[0] = 0.0


        # Make elevation vs accumulated area function
        f_z = interp1d(accarea.flatten(), z.flatten(), kind='linear', fill_value="extrapolate")
        f_ffr = interp1d(accarea.flatten(), ffr.flatten(), kind='linear', fill_value="extrapolate")

        self.elevation_zone = np.zeros(N_zones)
        self.forestfr_zone = np.zeros(N_zones)

        for i in range(N_zones):
            area_min = dA * (i + 0)
            area_max = dA * (i + 1)
            self.x_new = np.linspace(area_min, area_max, N_zones*50)
            self.z_new = f_z(self.x_new)
            self.ffr_new = f_ffr(self.x_new)
            self.elevation_zone[i] = self.z_new.mean()
            self.forestfr_zone[i] = self.ffr_new.mean()

#------------------------------------------------------------------------------

def main(argv):

    parser = argparse.ArgumentParser(
        description=__doc__,
        usage="%(prog)s -f celldatafile.txt -p out_param_ohbv.txt",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('-f', help="File with gridcell data from DRM", required=True)
    parser.add_argument('-o', help="Output aggregated celldatafile ", required=True)


    if len(argv) <= 1:
        parser.print_help()
        parser.exit(0)

    args = parser.parse_args()
    celldatafile = args.f
    outfilename = args.o

    print(" celldatafile: ", celldatafile)
    print(" outfilename: ", outfilename)

    if not Path(celldatafile).is_file():
        parser.error(f"ERROR could not find celldata file: {celldatafile}")


    sys.exit(0)

    cells = CELLDATA()
    cells.cellfilename = celldatafile
    cells.ReadCelldata()
    cells.MakeZones()






#---------------------------------------------------
# MAIN STARTS HERE 
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------



