/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     RNG.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Provides random-number generation utilities for stochastic model routines.

********************************************************************************/

 
#include "Drm.h"
#include <chrono>

//------------------------------------------------------------------
RNG::RNG() { };
//------------------------------------------------------------------

//------------------------------------------------------------------
RNG::~RNG() { };
//------------------------------------------------------------------

//------------------------------------------------------------------
double RNG::getDouble() {
    return double(generator())/double(generator.max());
};
//------------------------------------------------------------------

//------------------------------------------------------------------
unsigned long int RNG::getUnsignedLongInt() {
    return generator();
};
//------------------------------------------------------------------

//------------------------------------------------------------------
void RNG::rng_seed() {
    unsigned myseed = std::chrono::system_clock::now().time_since_epoch().count();
    this->generator.seed(myseed);

    this->generator.seed(3);  // We start at the same place always 
};
//------------------------------------------------------------------

//------------------------------------------------------------------
void RNG::rng_seed(size_t seednr) {
    this->generator.seed(seednr);
};
//------------------------------------------------------------------

