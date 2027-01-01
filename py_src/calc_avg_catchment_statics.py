#!/usr/delt/vic/py_env/drm_env/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     calc_avg_catchment_statics.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Calculates average catchment and elevation statistics from spatial input data.
#
# ********************************************************************************/

"""
@author: Bernt Viggo Matheussen 
@date: Jan 2026. 
This script calculates average x,y,z, area, forestfraction, etc. 

"""

import sys
import os
import math
import pandas as pd
import numpy as np 
import argparse
from pathlib import Path
import configparser


###################################################################################
class ASCIIGRID:
    """
    Class for handling ESRI ASCII GRID files.
    """
    def __init__(self):
        self.filename       = None
        self.ncols          = None
        self.nrows          = None
        self.xllcorner      = None
        self.yllcorner      = None
        self.xurcorner      = None
        self.yurcorner      = None
        self.cellsize       = None
        self.outlet_row     = None 
        self.outlet_col     = None
        self.NODATA_value   = -99
        self.grid           = None
    #--------------------------------------------------------------------------------------
    def makeGridFromXY(self,x,y,z):

        if self.xllcorner is None or self.yllcorner is None:
            raise ValueError("Both xllcorner and yllcorner must be defined before creating a grid.")

        if self.xllcorner is None or self.yllcorner is None:
            raise ValueError("Both xllcorner and yllcorner must be defined before creating a grid.")

        if not (len(x) == len(y) == len(z)):
            raise ValueError("x, y, and z must have the same length.")

        if len(x) < 1:
            raise ValueError("Input arrays must not be empty.")

        self.grid = np.ones((self.nrows, self.ncols)) * self.NODATA_value
        counts = np.zeros((self.nrows, self.ncols), dtype=int)

        np.set_printoptions(suppress=True, precision=3)
        np.set_printoptions(linewidth=200)

        for i in range(len(x)):
            if x[i] < self.xllcorner or y[i] < self.yllcorner:
                print(f"Warning: Point ({x[i]}, {y[i]}) is below grid lower-left corner.")
                print("xllcorner: ", self.xllcorner, " yllcorner: ", self.yllcorner)
                sys.exit(0)

            if x[i] > self.xurcorner or y[i] > self.yurcorner:
                print(f"Warning: Point ({x[i]}, {y[i]}) is above grid upper-right corner.")
                print("xurcorner: ", self.xurcorner, " yurcorner: ", self.yurcorner)
                sys.exit(0)

            col = int( (x[i] - self.xllcorner) / self.cellsize )
            row = int( ( (self.yllcorner + self.nrows*self.cellsize) - y[i]) / self.cellsize )
            #print("i: ", i, " x: ", x[i], " y: ", y[i], " z: ", z[i], " -> row: ", row, " col: ", col)

            if 0 <= row < self.nrows and 0 <= col < self.ncols:
                if counts[row, col] > 0:
                    self.grid[row, col] += z[i]
                else:
                    self.grid[row, col] = z[i]
                counts[row, col] += 1
            else:
                print(f"ERROR: This should never happen - serious bug. ERROR: Point ({x[i]}, {y[i]}) is out of grid bounds.")
                sys.exit(0)

        for row in range(self.nrows):
            for col in range(self.ncols):
                if counts[row, col] > 0:
                    self.grid[row, col] /= counts[row, col]

        #print(self.grid)
        #print(counts) 
    #--------------------------------------------------------------------------------------
    def printCellCenter(self):
        # Print the coordinates of the center of each cell in the grid
        xcc = []
        ycc = []

        for row in range(self.nrows):
            for col in range(self.ncols):
                x_center = self.xllcorner + (col + 0.5) * self.cellsize
                y_center = self.yllcorner + (self.nrows - row - 0.5) * self.cellsize
                xcc.append(x_center)
                ycc.append(y_center)

                print(f"{x_center} {y_center}")
        
        return np.array(xcc), np.array(ycc)
    
    #--------------------------------------------------------------------------------------
    def read(self, filename):
        self.filename = filename 
        with open(self.filename, 'r') as f:
            header = [next(f) for _ in range(6)]
            self.ncols = int(header[0].split()[1])
            self.nrows = int(header[1].split()[1])
            self.xllcorner = float(header[2].split()[1])
            self.yllcorner = float(header[3].split()[1])
            self.cellsize = float(header[4].split()[1])
            self.NODATA_value = float(header[5].split()[1])
            self.grid = np.loadtxt(f, dtype=int)
    #--------------------------------------------------------------------------------------
    def print_info(self):
        # print(f"ncols: {self.ncols}")
        # print(f"nrows: {self.nrows}")
        # print(f"xllcorner: {self.xllcorner}")
        # print(f"yllcorner: {self.yllcorner}")
        # print(f"cellsize: {self.cellsize}")
        # print(f"NODATA_value: {self.NODATA_value}")
        # print("dX = ", self.dx)
        # print("dY = ", self.dy)
        # print("Grid data:")
        for row in self.grid:
            print(*row)



class CELLDATA:
    def __init__(self):
        self.cellfilename = None
    #------------------------------------------------------------------------------
    def ReadCelldata(self):
        try:
            f = open(self.cellfilename, 'r')
        except IOError:
            print( "Could not open file: ", self.cellfilename)

        self.df = pd.read_csv(self.cellfilename, sep=r"\s+")
        self.df = self.df.sort_values(by="z", ascending=True)
        rows,cols = self.df.shape
        f.close()
    #------------------------------------------------------------------------------

    #------------------------------------------------------------------------------
    def MakeZones(self):
        #print(self.df.head())

        z = self.df[["z"]].values
        area = self.df[["area"]].values
        area_fraction= self.df[["area_fraction"]].values
        actual_area = area * area_fraction/1000000.0  # in km2
        self.actual_area = actual_area.sum()
        forestfr = self.df[["forestfr"]].values
        ffr = area*forestfr * area_fraction / 1000000.0  # in km2
        self.forestfr = ffr.sum()/self.actual_area        
        lakefr = self.df[["lakefr"]].values *area* area_fraction / 1000000.0  # in km2
        self.lakefr = lakefr.sum()/self.actual_area
        reservoirfr = self.df[["reservoirfr"]].values *area* area_fraction / 1000000.0  # in km2
        self.reservoirfr = reservoirfr.sum()/self.actual_area




#------------------------------------------------------------------------------

def main(argv):

    parser = argparse.ArgumentParser(
        description=__doc__,
        usage="%(prog)s -f celldatafile.txt",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('-f', help="File with 1K gridcell data from DRM", required=True)

    if len(argv) <= 1:
        parser.print_help()
        parser.exit(0)

    args = parser.parse_args()
    celldatafile = args.f
    
    #print(" celldatafile: ", celldatafile)

    if not Path(celldatafile).is_file():
        parser.error(f"ERROR could not find celldata file: {celldatafile}")


    cells = CELLDATA()
    cells.cellfilename = celldatafile
    cells.ReadCelldata()

    # Print averages of x,y,z 
    avg_x = cells.df["x"].mean()
    avg_y = cells.df["y"].mean()
    avg_z = cells.df["z"].mean()

    # Print sum of area
    total_area = cells.df["area"].sum()/1000000.0  # convert to km2

    # We need to calculate the actual area which is area* area_fraction  for each cell.
    cells.MakeZones()

    print(celldatafile, avg_x, avg_y, avg_z, cells.actual_area, cells.forestfr, cells.lakefr, cells.reservoirfr)






#---------------------------------------------------
# MAIN STARTS HERE 
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------



