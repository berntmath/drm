/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     openandforest.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements land-cover behavior for open and forested grid cells.

********************************************************************************/
 
#include "Drm.h"

//------------------------------------------------------------------
OpenAndForest::OpenAndForest(GridCell *gridcell) {
    this->gridcell = gridcell;
	
}
//------------------------------------------------------------------
OpenAndForest::~OpenAndForest() { };
//------------------------------------------------------------------
void OpenAndForest::Init() {

	// Initial conditions have already been set
	// ice    = 10.0;
	// liquid = 0.5;
	// cold   = 0.0;
    // initial_soil_moisture = 10.0;
    // linres_init = 2.0;

	swe_init   = ice + liquid;
    linres = linres_init;
    released_liquid = 0.0;
    soilmoisture = initial_soil_moisture;
    percolation_mm = 0.0;

    wb_init_water = initial_soil_moisture + linres_init + ice + liquid;
    wb_sum_in    = 0.0;
    wb_sum_out   = 0.0;

};
//------------------------------------------------------------------


//------------------------------------------------------------------
int OpenAndForest::Simulate(size_t t, double inflow_mm3) {

    //printf("OpenAndForest::Simulate\n");
	//printf("ice = %.5f liquid = %.5f cold=%.5f soilmoisture=%.5f linres=%.5f \n", 
    //    ice, liquid, cold, soilmoisture, linres);


    // For easy coding. 
    double thresholdFreeze    = gridcell->param->thresholdFreeze->value;
    double degreeDayFactor    = gridcell->param->degreeDayFactor->value;
    double refreezeEfficiency = gridcell->param->refreezeEfficiency->value;

    this->ice     += gridcell->snowfall;
    this->liquid  += gridcell->rainfall;

    wb_sum_in    +=  gridcell->snowfall + gridcell->rainfall;

    const bool cnt = gridcell->gconfig->branch_counters;
    if(cnt) {
        BC().n_days++;
        if(ice > 0.0) BC().snow_present++;
    }

    const bool smooth_snow = (gridcell->gconfig->smooth_snow != 0);
    const double snow_eps  = gridcell->gconfig->smooth_snow_eps;
    const double snow_n    = gridcell->gconfig->smooth_snow_n;

    if(smooth_snow) {
        // Cold content build-up: hinge in temperature instead of the if-statement.
        cold += this->ice * degreeDayFactor * refreezeEfficiency * SmoothHinge(thresholdFreeze - gridcell->airt, snow_eps) * gridcell->dt / (3600.0 * 24.0);

        // Refreeze: the amount moved from liquid to ice is min(cold, liquid).
        double refrozen = SmoothMin(cold, liquid, snow_n);
        ice    += refrozen;
        liquid -= refrozen;
        cold   -= refrozen;
    } else {
    // Check if cold content needs updating
    if( gridcell->airt < thresholdFreeze ) {
        if(cnt) BC().cold_build++;
        cold += this->ice * degreeDayFactor * refreezeEfficiency * (  thresholdFreeze - gridcell->airt) * gridcell->dt / (3600.0 * 24.0);
	}

    // refreeze liquid if we have cold content
    if (cold > 0.0) {
        if(cnt && liquid > 0.0) {
            BC().refreeze_any++;
            if(cold > liquid) BC().refreeze_full++;
        }
        if (cold > liquid) {
            ice += liquid;
            cold -= liquid;
            liquid = 0.0;
        } else {
            liquid -= cold;
            ice += cold;
            cold = 0.0;
        }
    }
    }

    snowmelt = meltIce(t);

    // Release liquid from snow if liquid/ice ratio exceedes max liquid capacity
    this->released_liquid = 0.0;

    if(smooth_snow) {
        // The snow retains min(liquid, maxLiquidFraction*ice). The rest is released.
        // With ice = 0 (rain on bare ground) all liquid is released, exactly as in the original code.
        double retained = SmoothMin(liquid, gridcell->param->maxLiquidFraction->value * ice, snow_n);
        released_liquid = liquid - retained;
        liquid = retained;
    } else if (liquid > gridcell->param->maxLiquidFraction->value * ice) {
        if(cnt && ice > 0.0) BC().release_active++;
        released_liquid = liquid - (ice * gridcell->param->maxLiquidFraction->value);
        liquid = ice * gridcell->param->maxLiquidFraction->value;
    } else if(cnt && ice > 0.0) {
        BC().release_retained++;
    }

    swe = ice + liquid;
    rainmelt = released_liquid;

    double direct_runoff_fraction = gridcell->CalcDirectRunoffFraction( rainmelt);
    direct_runoff = direct_runoff_fraction * rainmelt;
    wb_sum_out   += direct_runoff;
    if(cnt) {
        if(rainmelt > 0.0) BC().rainmelt_pos++;
        if(direct_runoff_fraction > 0.0) BC().direct_runoff_active++;
    }

    double rainmelt_modified = (1.0 - direct_runoff_fraction) * rainmelt;
    double deficit = gridcell->param->field_capacity->value - soilmoisture;
    double dUZ = 0.0;

    if(cnt) {
        if(soilmoisture <= 0.0) BC().soil_zero++;
        if(rainmelt_modified > deficit) {
            BC().soil_branch1++;
            // The band where the original code gives less drainage than the continuous formula.
            double frac = SmoothPow( (soilmoisture / gridcell->param->field_capacity->value ), gridcell->param->beta_sm->value, gridcell->gconfig->smooth_pow_eps);
            if(frac < 1.0 && rainmelt_modified < deficit / (1.0 - frac)) BC().soil_band++;
        }
    }

    if(gridcell->gconfig->smooth_soil == 1) {
        // Continuous drainage: recharge with fraction frac, and everything that would push the soil
        // above field capacity is added to dUZ. Same water balance, no jump at rainmelt_modified = deficit.
        double fc       = gridcell->param->field_capacity->value;
        double frac     = SmoothPow( (soilmoisture / fc), gridcell->param->beta_sm->value, gridcell->gconfig->smooth_pow_eps);
        if(frac > 1.0) frac = 1.0;   // soil above field capacity (e.g. start state) must not drain more than it receives
        double sm_tmp   = soilmoisture + rainmelt_modified * (1.0 - frac);
        double overflow = SmoothHinge(sm_tmp - fc, gridcell->gconfig->smooth_eps);
        dUZ             = rainmelt_modified * frac + overflow;
        soilmoisture    = sm_tmp - overflow;
    } else if(gridcell->gconfig->smooth_soil == 2 && gridcell->gconfig->smooth_eps > 0.0) {
        // Legacy-faithful: keep both original branches, but blend them with a sigmoid in (rainmelt_modified - deficit)
        // over a width of smooth_eps [mm]. Smooth, conserves water, but keeps the original non-monotone response.
        double z = (rainmelt_modified - deficit) / gridcell->gconfig->smooth_eps;
        if(z >  40.0) z =  40.0;
        if(z < -40.0) z = -40.0;
        double w = 1.0 / (1.0 + exp(-z));
        double dUZ_fill    = (rainmelt_modified > deficit) ? (rainmelt_modified - deficit) : 0.0;
        double dUZ_partial = rainmelt_modified * SmoothPow( (soilmoisture / gridcell->param->field_capacity->value ), gridcell->param->beta_sm->value, gridcell->gconfig->smooth_pow_eps);
        dUZ = w * dUZ_fill + (1.0 - w) * dUZ_partial;
        soilmoisture += (rainmelt_modified - dUZ);
    } else {
        if(rainmelt_modified > deficit) {
            dUZ = rainmelt_modified - deficit;
        } else {
            dUZ = rainmelt_modified * SmoothPow( (soilmoisture / gridcell->param->field_capacity->value ), gridcell->param->beta_sm->value, gridcell->gconfig->smooth_pow_eps);
        }
        soilmoisture += (rainmelt_modified - dUZ);
    }

    if (soilmoisture < 0.0) {
        soilmoisture = 0.0;
    }

    // Now we calculate actual ET
    this->ETpot = gridcell->calcETpot(t, this->swe);
    this->evap  = gridcell->calcActualET(this->ETpot, this->swe, this->soilmoisture);

    wb_sum_out   += evap;
    soilmoisture -= evap;
            
    if (soilmoisture > gridcell->param->field_capacity->value ) {
        if(cnt) BC().soil_above_fc_after_et++;
        dUZ += (soilmoisture - gridcell->param->field_capacity->value);
        soilmoisture = gridcell->param->field_capacity->value;
    }

    linres += dUZ;
    percolation_mm = 0.0;
    if(cnt) {
        if(ETpot > 0.0) BC().et_pot_pos++;
        if(dUZ > 0.0) BC().dUZ_pos++;
    }

    if(linres > 0.0) {
        const double perc = gridcell->param->percolation->value;
        if(cnt) {
            BC().linres_pos++;
            if(linres > perc) BC().perc_by_param++; else BC().perc_by_linres++;
        }
        if(gridcell->gconfig->smooth_caps) {
            percolation_mm = SmoothMin(linres, perc, gridcell->gconfig->smooth_caps_n);
        } else if(linres > perc) {
            percolation_mm = perc;
        } else {
            percolation_mm = linres; 
        }
    }

    // Now we subtract the percolation from linres.
    linres-= percolation_mm;
    if(linres < 0.0) { 
        linres = 0.0;
    }

    {
        const double x = linres / gridcell->param->linres_Hscale->value;
        const double p = gridcell->param->linres_powpar->value;
        const double d = gridcell->gconfig->smooth_pow_eps;
        // With smooth_pow_eps > 0 the slope at x = 0 is finite (p < 1 gives an infinite slope in pow(x,p)).
        double Qpot = gridcell->param->linres_K->value * SmoothPow(x, p, d);

        if(cnt) {
            BC().sum_linres_n++;
            BC().sum_linres += linres;
            if(linres > BC().max_linres) BC().max_linres = linres;
            if(Qpot > linres) BC().Q_cap++;
            if(linres > 0.0) BC().Q_pos++;
        }

        if(gridcell->gconfig->smooth_caps) {
            Q = SmoothMin(Qpot, linres, gridcell->gconfig->smooth_caps_n);
        } else {
            Q = Qpot;
            if (Q > linres) {
                Q = linres;
            }
        }
    }

    linres -= Q;
    if(linres < 0.0) { 
        linres = 0.0;
    }

    outflow_mm3       = (direct_runoff + Q) * area_fraction;  // [mm3]   we assume gridcell area is 1 mm
    percolation_mm3   = percolation_mm * area_fraction;  // [mm3]   we assume gridcell area is 1 mm

    // printf("%.4f %.4f %.4f ", gridcell->airt , gridcell->snowfall, gridcell->rainfall);
    // printf("%.4f %.4f %.4f %.4f %.4f ", ice, liquid, swe, snowmelt , rainmelt);
    // printf("%.4f %.4f %.4f %.4f %.4f %.4f ", direct_runoff_fraction,  direct_runoff, rainmelt_modified, dUZ, evap, ETpot);
    // printf("%.4f %.4f %.4f %.4f ", percolation_mm, soilmoisture, linres, Q);


    wb_sum_out   += Q + percolation_mm;
    this->wb_exit_water = linres + ice + liquid + soilmoisture;

    return 0;
};
//------------------------------------------------------------------------------------------

// Potential melt [mm per step] is a degree day term where radiation increases the melt per degree:
//     melt_pot = ( DDF + RADIATION_MELT_FACTOR * shortrad ) * max(airt - thresholdMelt, 0) * dt_days
// shortrad is the daily mean radiation [MJ m-2 day-1] of the closest radiation station, so
// RADIATION_MELT_FACTOR is in mm day-1 degC-1 per MJ m-2 day-1. Radiation gives no melt when airt <= thresholdMelt.
// Cold content absorbs the melt first, and the ice limits what can melt.
double OpenAndForest::meltIce(size_t t){ 

    const double dtf = (double)gridcell->dt / (3600.0*24.0);
    double degree_day_factor = gridcell->param->degreeDayFactor->value;

    if (gridcell->gconfig->use_radiation_data) {
        const double radiation = gridcell->t_shortrad[t];
        if (!(radiation >= 0.0)) {   // Also catches the value of a gridcell that never got a radiation station
            fprintf(stderr, "ERROR: gridcell has no valid radiation at timestep %lu (value %g)\n", (unsigned long)t, radiation);
            exit(EXIT_FAILURE);
        }
        degree_day_factor += gridcell->param->radiation_melt_factor->value * radiation;
    }

    double melt;

    if (gridcell->gconfig->smooth_snow) {
        // Potential melt with a smooth temperature threshold, then absorbed by cold content, then capped by the ice.
        const double n   = gridcell->gconfig->smooth_snow_n;
        double melt_pot  = degree_day_factor
                           * SmoothHinge(gridcell->airt - gridcell->param->thresholdMelt->value, gridcell->gconfig->smooth_snow_eps)
                           * dtf;
        double absorbed  = SmoothMin(melt_pot, cold, n);
        cold            -= absorbed;
        melt             = SmoothMin(melt_pot - absorbed, ice, n);
        liquid          += melt;
        ice             -= melt;
        return melt;
    }

    if (gridcell->airt < gridcell->param->thresholdMelt->value)
        return 0.0;

    const bool cnt = gridcell->gconfig->branch_counters;
    if(cnt) BC().melt_active++;

    melt = degree_day_factor * (gridcell->airt - gridcell->param->thresholdMelt->value) * dtf;


    if (melt > cold) {
        if(cnt && cold > 0.0) BC().melt_cold_partial++;
        melt -= cold;
        cold = 0.0;
    } else {
        if(cnt) BC().melt_cold_absorbs++;
        cold -= melt;
        melt = 0.0;
    }
    if (melt > ice) {
        if(cnt && ice > 0.0) BC().melt_ice_cap++;
        melt = ice;
        cold = 0.0;
    }
    liquid += melt;
    ice -= melt;

    return melt;

};
