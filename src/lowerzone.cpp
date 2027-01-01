/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     lowerzone.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements lower-zone water storage and runoff routing for grid cells.

********************************************************************************/
 
#include "Drm.h"


//------------------------------------------------------------------
LowerZone::LowerZone(GridCell *gridcell) {
	this->gridcell = gridcell;
}
//------------------------------------------------------------------

LowerZone::~LowerZone() {};
//------------------------------------------------------------------

int LowerZone::Simulate(size_t t, double inflow_mm3) {

    // A cell without land and lake has no lower zone. Avoids 0/0 in the divisions by area_fraction below.
    if(area_fraction <= 0.0) {
        inflow_lowerzone_mm = 0.0;
        ET_lake_mm3   = 0.0;
        ET_lake_mm    = 0.0;
        Qlz           = 0.0;
        outflow_mm3   = 0.0;
        wb_exit_water = lowerzone_mm;
        return 0;
    }

    this->inflow_lowerzone_mm = inflow_mm3 / area_fraction;

    //printf("\n\n area_fraction = %.5f\n", area_fraction);
    //printf("this->inflow_lowerzone_mm = %.5f\n", this->inflow_lowerzone_mm);
    
    wb_sum_in  += this->inflow_lowerzone_mm;

    this->lowerzone_mm +=  inflow_lowerzone_mm;

    ET_lake_mm3 = gridcell->openandforest->ETpot * gridcell->lakeFraction * 1.0; // mm3   with area = 1.0 mm2
    ET_lake_mm  = ET_lake_mm3/area_fraction;


    if(gridcell->gconfig->smooth_caps) {
        // Lake evaporation can not exceed the water in the lower zone: smooth min(ET_lake, lowerzone).
        if(gridcell->gconfig->branch_counters && lowerzone_mm > 0.0) {
            BC().lz_days++;
            if(lowerzone_mm <= ET_lake_mm) BC().lz_et_cap++;
        }
        ET_lake_mm    = SmoothMin(ET_lake_mm, lowerzone_mm, gridcell->gconfig->smooth_caps_n);
        lowerzone_mm -= ET_lake_mm;
    } else if(lowerzone_mm > 0.0 ) {
        if(gridcell->gconfig->branch_counters) {
            BC().lz_days++;
            if(lowerzone_mm <= ET_lake_mm) BC().lz_et_cap++;
        }
        if(lowerzone_mm > ET_lake_mm) {
            lowerzone_mm -= ET_lake_mm;
        } else {
            ET_lake_mm = lowerzone_mm;
            lowerzone_mm = 0.0;
        }
    } else {
        ET_lake_mm = 0.0;
    }

    if(lowerzone_mm < 0.0 ) {
        lowerzone_mm = 0.0;
    }
    
    Qlz = 0.0;

    if(lowerzone_mm > 0.0 ) {
        Qlz = gridcell->param->klz->value * lowerzone_mm;
    }

    if(lowerzone_mm <= Qlz ) {
        if(gridcell->gconfig->branch_counters && lowerzone_mm > 0.0) BC().lz_Qlz_cap++;
        Qlz = lowerzone_mm;
    }
    
    lowerzone_mm -= Qlz;

    if(lowerzone_mm < 0.0 ) {
        printf("ERROR::   lower_zone(%.6f) < 0.0    This should never happen\n", lowerzone_mm);
        printf("file: %s  linenr: %d  function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    wb_sum_out     += Qlz + ET_lake_mm;
    wb_exit_water   = lowerzone_mm; 

    this->outflow_mm3 = Qlz*area_fraction;

    // printf("ET_lake_mm = %.5f\n",   
    return 0;
}
//------------------------------------------------------------------------------------

void LowerZone::Init() {
    // this->lowerzone_mm = 0.0;  has already been set 
    this->wb_init_water = this->lowerzone_mm;
    wb_sum_in  = 0.0;
    wb_sum_out = 0.0;
};
