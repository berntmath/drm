# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     convert_latlon2utmxy.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Converts between geographic coordinates and UTM coordinates and measures distances.
#
# ********************************************************************************/

"""
Created on Fri Dec  9 13:00:27 2022

@author: bermat
"""


import numpy as np
import pyproj
import math
import sys

from pyproj import Proj


P = pyproj.Proj(proj='utm', zone=33, ellps='WGS84', preserve_units=True)
G = pyproj.Geod(ellps='WGS84')

def LatLon_To_XY(Lat,Lon):
    return P(Lon,Lat)

def XY_To_LatLon(x,y):
    return P(x,y,inverse=True)    

def distance(Lat1, Lon1, Lat2, Lon2):
    return G.inv(Lon1, Lat1, Lon2, Lat2)[2]


# Fra stasjonslista til Jørgen
# 6468682	373350	58.34074	6.83654



myProj = Proj("+proj=utm +zone=33")

print(sys.argv[1])

infile = sys.argv[1]

#data = np.loadtxt("airt_stat_sweden.txt", skiprows=1, usecols=(1,2) )
data = np.loadtxt(infile, skiprows=1, usecols=(1,2) )


print(data)

lon = data[:,1]
lat = data[:,0]

print(lon,lat)


x,y = myProj( lon , lat)

# Example 2: Use concatenate() with axis
con = np.vstack((x, y))
print(con)


np.savetxt("xy.txt", con.T, fmt="%.2f")


