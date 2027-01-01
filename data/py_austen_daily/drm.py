#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-


# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     drm.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Runs the DRM model through its Python C++ binding.
#
# ********************************************************************************/

"""
BVM, 1 Jan 2027 
"""

import cppyy
import os
import sys
import numpy as np 
import matplotlib.pyplot as plt

# Load the DRM shared library and include the header file
cppyy.load_library("../../src/libdrm.so")
cppyy.include("../../src/Drm.h")

from datetime import datetime

def plot_runoff(onecatch, gconfig, filename="./output/runoff.png"):
    nstps = int(gconfig.stps)

    # copy() so the array doesn't point into memory that DRM frees later
    view = onecatch.avg_gc.t_runoff_m3s
    view.reshape((nstps,))
    q_sim = np.frombuffer(view, dtype=np.float64, count=nstps).copy()

    # Match observed to simulated by date; missing or negative values become gaps
    obs_map = {str(p.first): p.second for p in onecatch.obs_runoff.map_data}
    keys = [str(k) for k in onecatch.MakeDateKeys()]
    q_obs = np.array([obs_map.get(k, np.nan) for k in keys])
    q_obs[q_obs < 0] = np.nan

    dates = [datetime.strptime(k, "%Y%m%d%H") for k in keys]

    fig, ax = plt.subplots(figsize=(14, 5))
    ax.plot(dates, q_obs, label="Observed", color="black", linewidth=1.0)
    ax.plot(dates, q_sim, label="Simulated", color="tab:red", linewidth=1.0, alpha=0.8)
    ax.set_xlabel("Date")
    ax.set_ylabel("Runoff [m³/s]")
    ax.legend()
    ax.grid(True)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    plt.show()
#--------------------------------------------------



#------------------------------------------------------------------------------
def main(argv):

    # Get the current working directory
    cwd = os.getcwd()
    print("Current working directory: {0}".format(cwd))

    gconfig = cppyy.gbl.GlobalConfig()

    catchment_directory="./"
    climatedata_directory="./"
    
    outputdir = "./output/"
   
    gconfig.globalfile = catchment_directory + "drm_config.txt";
    gconfig.readGlobalFile()
    
    gconfig.SetCatchment_Directory(catchment_directory)
    gconfig.SetClimatedata_Directory(climatedata_directory)
    
    gconfig.calcNrStps()

    gconfig.DiagnoseConfigFile()
    gconfig.AddDirectories2Filenames()
    gconfig.DiagnoseMetDataFiles()

    metdata = cppyy.gbl.MetData(gconfig)
    metdata.readMetData()
    
    onecatch = cppyy.gbl.Catchment(gconfig, 0)
    onecatch.ReadGridCellFile()

    onecatch.CalcCatchmentCenter()
    onecatch.SelectMetData(metdata)
    onecatch.ReadObservedRunoff(gconfig.obs_runoff_filename)
    onecatch.InitGridCells()
    
    if gconfig.existStartStateFile:
        onecatch.ReadStartStateFile()
    onecatch.Simulate()
    onecatch.WriteOutputFile()
    if gconfig.existEndStateFile:
        onecatch.WriteEndStatefile()
    
    plot_runoff(onecatch, gconfig)


    # If there is a class dependency, the order of when objects are deleted have an impact. 
    # In DRM I use GlobalConfig class as input to constructors in many other classes. 
    # If GlobalConfig is destructed first, then the destructor in other classes will fail. 
    # The solution is to first run the destructor in classes that uses a pointer to GlobalConfig. 
    # Then at the end Python itself will clean GlobalConfig.
    onecatch.__destruct__()
    metdata.__destruct__()

    # gconfig will be deleted by python.
    print("THE-END  drm.py")

#---------------------------------------------------
# MAIN STARTS HERE
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------


