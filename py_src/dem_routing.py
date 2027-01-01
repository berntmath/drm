#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     dem_routing.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Processes digital elevation data for drainage routing and DRM simulations.
#
# ********************************************************************************/

"""

BVM, Nov 10, 2026 

"""



import matplotlib
matplotlib.use('Qt5Agg') # Try 'TkAgg' or 'MacOSX' if Qt5Agg doesn't work
import matplotlib.pyplot as plt
import cppyy
import os
import sys
import numpy as np 
from scipy.stats import gamma
from scipy.signal import fftconvolve




#------------------------------------------------------------------------------
def main(argv):

    # Get the current working directory
    cwd = os.getcwd()
    print("Current working directory: {0}".format(cwd))



    # --------------------------------------------------
    # Tidsakse
    # --------------------------------------------------

    T = 200
    t = np.arange(T)

    # --------------------------------------------------
    # Fiktiv celle:
    # Rask og treg avrenningskomponent
    # --------------------------------------------------

    quick = 20 * np.exp(-(t - 20)**2 / (2 * 3**2))
    slow = 10 * np.exp(-(t - 50)**2 / (2 * 10**2))

    runoff = quick + slow

    # --------------------------------------------------
    # DEM-avledede egenskaper
    # --------------------------------------------------

    L = 10000.0      # meter til utløp
    A = 5.0          # km2 akkumulert areal

    # --------------------------------------------------
    # Routingparametere
    # --------------------------------------------------

    k0 = 0.3
    beta = 0.3
    n = 3.0

    # --------------------------------------------------
    # Reisetid
    # tau = k0 * L * A^(-beta)
    # --------------------------------------------------

    tau = k0 * L * A**(-beta)

    # Gamma-fordelingens skalaparameter
    theta = tau / n

    # --------------------------------------------------
    # Nash-kjerne
    # --------------------------------------------------

    g = gamma.pdf(t, a=n, scale=theta)

    # Normaliser slik at volum bevares
    g /= g.sum()

    # --------------------------------------------------
    # Routing ved konvolusjon
    # --------------------------------------------------

    routed = fftconvolve(runoff, g)[:len(t)]

    # --------------------------------------------------
    # Plot
    # --------------------------------------------------

    plt.figure(figsize=(10, 6))
    plt.plot( t, runoff, linewidth=2, label="Input runoff" )
    plt.plot( t, routed, linewidth=2, label="Routed runoff" )
    plt.xlabel("Time step")
    plt.ylabel("Flow")
    plt.title("Differentiable Nash routing")
    plt.grid(True)
    plt.legend()

    plt.show()


#---------------------------------------------------
# MAIN STARTS HERE
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------


