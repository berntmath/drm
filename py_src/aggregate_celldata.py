#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     aggregate_celldata.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Aggregates fine-resolution cell data into coarser model grid resolutions.
#
# ********************************************************************************/

"""
@author: Bernt Viggo Matheussen 
@date: Jan 2026. 
This script reads cell data used in the DRM model. 
It assumes that the celldatafile from DRM is at 1km. 
We then aggregate this to cellfiles with 2km, 5km, and 10km resolution.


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


    #--------------------------------------------------------------------------------------
    def plot(self, ax=None, cmap_name="viridis", colorbar_label="Elevation"):
        """Plot grid as heat map with NODATA cells in grey."""
        if self.grid is None:
            raise ValueError("Grid is empty. Call read() or makeGridFromXY() first.")

        data = np.ma.masked_equal(self.grid, self.NODATA_value)

        cmap = plt.get_cmap(cmap_name)
        if hasattr(cmap, "with_extremes"):
            cmap = cmap.with_extremes(bad="0.75")
        else:
            cmap = cmap.copy()
            cmap.set_bad("0.75")

        show_ax = ax is None
        if show_ax:
            fig, ax = plt.subplots()

        extent = [
            self.xllcorner,
            self.xllcorner + self.ncols * self.cellsize,
            self.yllcorner,
            self.yllcorner + self.nrows * self.cellsize,
        ]

        img = ax.imshow(data, cmap=cmap, extent=extent, origin="upper")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        title = os.path.basename(self.filename) if self.filename else "ASCII Grid"
        ax.set_title(title)
        ax.set_aspect("equal")

        cbar = plt.colorbar(img, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label(colorbar_label)

        if show_ax:
            return fig, ax
        return ax
    #--------------------------------------------------------------------------------------
    def write2Textfile(self, outfilename):
        with open(outfilename, 'w') as f:
            f.write(f"ncols         {self.ncols}\n")
            f.write(f"nrows         {self.nrows}\n")
            f.write(f"xllcorner     {self.xllcorner}\n")
            f.write(f"yllcorner     {self.yllcorner}\n")
            f.write(f"cellsize      {self.cellsize}\n")
            f.write(f"NODATA_value  {self.NODATA_value}\n")
            for row in range(self.nrows):
                row_data = ' '.join(f"{self.grid[row, col]:.0f}" for col in range(self.ncols))
                f.write(row_data + '\n')
    #--------------------------------------------------------------------------------------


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
        print(" nrows, ncols: ", rows, cols)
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
        usage="%(prog)s -f celldatafile.txt",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('-f', help="File with 1K gridcell data from DRM", required=True)

    if len(argv) <= 1:
        parser.print_help()
        parser.exit(0)

    args = parser.parse_args()
    celldatafile = args.f
    
    print(" celldatafile: ", celldatafile)

    if not Path(celldatafile).is_file():
        parser.error(f"ERROR could not find celldata file: {celldatafile}")


    cells = CELLDATA()
    cells.cellfilename = celldatafile
    cells.ReadCelldata()


    x_1k = cells.df["x"].values
    y_1k = cells.df["y"].values
    z_1k = cells.df["z"].values

    plt.figure()
    plt.scatter(x_1k, y_1k, color="red", s=5)
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title("1K cell centers")
    plt.axis("equal")
    plt.show()

    sys.exit(0)
    





    print(cells.df.head())
    mins = cells.df[["x", "y", "z"]].min()
    maxs = cells.df[["x", "y", "z"]].max()
    print("min x,y,z:", mins.to_dict())
    print("max x,y,z:", maxs.to_dict())

    # We start in the lower left corner (min x,y) and we make a new grid that covers the whole area
    # with the desired resolution.


    res1K = 1000  # 1km grid
    res2K = 2000  # 2km grid

    x_min = mins["x"] - (res1K/2)
    x_max = maxs["x"] + (res1K/2)
    y_min = mins["y"] - (res1K/2)
    y_max = maxs["y"] + (res1K/2)

    print(" x_min, x_max: ", x_min, x_max)
    print(" y_min, y_max: ", y_min, y_max)
  
    n_x = int( (x_max - x_min) / res2K )
    n_y = int( (y_max - y_min) / res2K )

    print(" n_x, n_y: ", n_x, n_y)

    x_new = np.linspace(x_min, x_min + res2K*(n_x-1), n_x)
    y_new = np.linspace(y_min, y_min + res2K*(n_y-1), n_y)


    cols = len(x_new)
    rows = len(y_new)

    xllcorner = x_new[0]
    yllcorner = y_new[0]
    xurcorner = x_new[-1] + res2K
    yurcorner = y_new[-1] + res2K
    resolution = res2K
    ncols = cols
    nrows = rows
    print(" ncols, nrows: ", ncols, nrows)
    print(" xllcorner, yllcorner: ", xllcorner, yllcorner)
    print(" xurcorner, yurcorner: ", xurcorner, yurcorner)
    print(" resolution: ", resolution)

    # Add half the res2K to each grid coordinate so it represents cell centers 
    xx, yy = np.meshgrid(x_new + res2K/2, y_new + res2K/2)
    xy_coords = np.column_stack([xx.ravel(), yy.ravel()])
    print(" xy_coords shape: ", xy_coords.shape)
    print(" xy_coords sample: ", xy_coords[0:5,:]   )

    x = xy_coords[:,0]
    y = xy_coords[:,1]
    z = np.zeros_like(x)
    z = z + 1

    grid2K = ASCIIGRID()
    grid2K.ncols = ncols
    grid2K.nrows = nrows
    grid2K.xllcorner = xllcorner
    grid2K.yllcorner = yllcorner
    grid2K.xurcorner = xurcorner
    grid2K.yurcorner = yurcorner
    grid2K.cellsize = resolution
    grid2K.NODATA_value = 0
    grid2K.makeGridFromXY(x, y, z)
    print(" grid2K grid shape: ", grid2K.grid.shape)
    grid2K.print_info()
    



    #grid2K.grid = np.zeros((nrows, ncols), dtype=int)


    #cells.MakeZones()






#---------------------------------------------------
# MAIN STARTS HERE 
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------



