/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     LandCoverClass.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Defines the base land-cover class interface and its default behavior.

********************************************************************************/

#include "Drm.h"

LandCoverClass::LandCoverClass()  {};
LandCoverClass::~LandCoverClass() {};

// VIRTUAL FUNCTIONS
int LandCoverClass::Simulate(size_t t, double inflow_mm3)     { return 0; };
void LandCoverClass::Init(){};


