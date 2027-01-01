/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     reservoir.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements reservoir routing for catchment grid cells.

********************************************************************************/
 
#include "Drm.h"


//------------------------------------------------------------------
Reservoir::Reservoir(GridCell *gridcell) {
	this->gridcell = gridcell;
}
//------------------------------------------------------------------

Reservoir::~Reservoir() {};
//------------------------------------------------------------------

int Reservoir::Simulate(size_t t, double inflow_mm3) {
    this->outflow_mm3 = inflow_mm3;
    return 0;
}



void Reservoir::Init() {};
