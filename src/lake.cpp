/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     lake.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements lake routing and outflow behavior for model grid cells.

********************************************************************************/
 
#include "Drm.h"


//------------------------------------------------------------------
Lake::Lake(GridCell *gridcell) {
    this->gridcell = gridcell;
};
//------------------------------------------------------------------

Lake::~Lake() {};
//------------------------------------------------------------------
int Lake::Simulate(size_t t, double inflow_mm3) {
    this->outflow_mm3 = inflow_mm3;  // We assume a surface area of 1 mm 
    return 0;
};


void Lake::Init(){};
