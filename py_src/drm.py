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
BVM, Nov 8, 2026 
"""



import matplotlib
matplotlib.use('Qt5Agg') # Try 'TkAgg' or 'MacOSX' if Qt5Agg doesn't work
import matplotlib.pyplot as plt
import cppyy
import os
import sys
import numpy as np 





# Load the DRM shared library and include the header file
cppyy.load_library("../src/libdrm.so")
cppyy.include("../src/Drm.h")



#--------------------------------------------------
class DRM:

    def __init__(self, directory):
        self.directory  = directory 
        self.configfile = None
        self.startdate  = None
        self.enddate    = None
        self.name       = None
#------------------------------------------------



#------------------------------------------------------------------------------
def main(argv):

    # Get the current working directory
    cwd = os.getcwd()
    print("Current working directory: {0}".format(cwd))

    gconfig = cppyy.gbl.GlobalConfig()


    catchment_directory="../data/austenaa/"
    climatedata_directory="../data/austenaa/"
    
    outputdir = catchment_directory

    gconfig.globalfile = catchment_directory + "drm_config.txt";
    gconfig.readGlobalFile()

    sys.exit(0)



    # We need to overwrite the directories since we are running in a different folder. 
    # Path/directories must be set relative to where drm.py is running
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
    

	# mode = new Mode(gconfig, metdata);
    mode = cppyy.gbl.Mode(gconfig, metdata)
    mode.Calibrate()
	# delete mode;



    #sys.exit(0)



    # We have made a help function in class GridCell.
    # It returns a pointer and the size of the array
    raw_pointer = onecatch.avg_gc.getInfo("runoff")[0]
    array_size  = onecatch.avg_gc.getInfo("runoff")[1]
    q_sim = np.frombuffer(raw_pointer, dtype=np.double, count=array_size)

    p_runoff = onecatch.avg_gc.GetPointer2array("runoff")
    print("gconfig.stps= ", gconfig.stps) 
    q_sim2 = np.frombuffer(p_runoff, dtype=np.double, count=int(gconfig.stps))


    plotdata = False
    if plotdata:
        
        time_axis = np.linspace(1.0, q_sim2.size, q_sim2.size, dtype=float)
        fig, axis = plt.subplots()
        axis.plot(time_axis, q_sim2, linewidth=1.5)
        axis.set_title("Simulated Runoff")
        axis.set_xlabel("Timestep")
        axis.set_ylabel("Runoff")
        axis.grid(True)
        plt.show()
   
    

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


