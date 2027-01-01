/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     GridCell.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Simulates hydrological processes and state updates for one grid cell.

********************************************************************************/
#include "Drm.h"

// Air temperature lapse rate [degC/km]. The original code switches from the dry to the wet lapse rate
// when prcp > 0.01 mm. With smooth_lapse the switch is a Hill blend, w = p^2 / (p^2 + width^2),
// which is 0 for p = 0 (dry days are unchanged) and 0.5 at p = width.
static inline double CalcAirtLapseRate(const GlobalConfig *gconfig, const GlobalParam *param, double prcp) {
    double dry = param->dry_lapse_rate_airt->value;
    double wet = param->wet_lapse_rate_airt->value;
    if (gconfig->smooth_lapse) {
        double p = prcp > 0.0 ? prcp : 0.0;
        double w = p * p / (p * p + gconfig->smooth_lapse_width * gconfig->smooth_lapse_width);
        return dry + w * (wet - dry);
    }
    return (prcp > 0.01) ? wet : dry;
}

// Precipitation can not be negative. With smooth_forcing the hard clamp at 0 is a softplus of width smooth_forcing_eps.
static inline double ClampPrcp(const GlobalConfig *gconfig, double v) {
    if (gconfig->smooth_forcing) return SmoothHinge(v, gconfig->smooth_forcing_eps);
    return v < 0.0 ? 0.0 : v;
}

// Station precipitation p0 adjusted to the cell elevation with the elevation correction adj [mm].
// The original code only applies the correction when p0 > 0.1 mm. With smooth_forcing the correction is faded in with
// the weight p0^2 / (p0^2 + width^2), which is 0 on dry days and 0.5 at p0 = smooth_forcing_width.
static inline double LapseAdjustedPrcp(const GlobalConfig *gconfig, double p0, double adj) {
    double v;
    if (gconfig->smooth_forcing) {
        double w = p0 * p0 / (p0 * p0 + gconfig->smooth_forcing_width * gconfig->smooth_forcing_width);
        v = p0 + w * adj;
    } else {
        v = (p0 > 0.1) ? p0 + adj : p0;
    }
    return ClampPrcp(gconfig, v);
}



//------------------------------------------------------------------
GridCell::GridCell(GlobalConfig *gconfig, Catchment *catchment) {

	this->stps      = gconfig->stps;
	this->dt        = gconfig->dt;
    this->catchment = catchment;
    this->gconfig   = gconfig;
    this->metdata   = NULL;

	reservoir     = new Reservoir(this);
    lake          = new Lake(this);
    openandforest = new OpenAndForest(this);
    lowerz        = new LowerZone(this);

    try {
        t_prcp             = new double[stps];
        t_airt             = new double[stps];
  	    t_rainfall         = new double[stps];
   	    t_snowfall         = new double[stps];
	    t_swe              = new double[stps];
	    t_coldcont         = new double[stps];
	    t_snowmelt         = new double[stps];
	    t_rainmelt         = new double[stps];
   	    t_et_act           = new double[stps];
        t_et_pot           = new double[stps];
   	    t_sm               = new double[stps];
        t_lz               = new double[stps];
        t_baseflow         = new double[stps];
        t_et_lake          = new double[stps];
  	    t_runoff_mm        = new double[stps];
        t_runoff_m3s       = new double[stps];

        t_shortrad          = new double[stps];
        t_rh                = new double[stps];
        t_wind              = new double[stps];


        t_direct_runoff    = new double[stps];
        t_reservoir_runoff = new double[stps];
        t_obs_runoff       = new double[stps];
        t_obs_runoff_Q50   = new double[stps];
        t_sim_runoff_Q50   = new double[stps];
        t_obs_runoff_Q20   = new double[stps];
        t_sim_runoff_Q20   = new double[stps];
        t_runoff_routing_mm   = new double[stps];
        t_runoff_routing_m3s   = new double[stps];

    } catch(std::bad_alloc& exc) {
            printf("Error: Memory allocation failed. \n"); 
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
    }

    for(size_t t = 0; t < stps; t++) {
        t_prcp[t]               = -1.0*NUM_NOT_INITIALIZED;
	    t_airt[t]               = -1.0*NUM_NOT_INITIALIZED;
        t_rainfall[t]           = -1.0*NUM_NOT_INITIALIZED;
        t_snowfall[t]           = -1.0*NUM_NOT_INITIALIZED;
	    t_swe[t]                = -1.0*NUM_NOT_INITIALIZED;
	    t_coldcont[t]           = -1.0*NUM_NOT_INITIALIZED;
	    t_snowmelt[t]           = -1.0*NUM_NOT_INITIALIZED;
	    t_rainmelt[t]           = -1.0*NUM_NOT_INITIALIZED;
        t_et_act[t]             = -1.0*NUM_NOT_INITIALIZED;
        t_et_pot[t]             = -1.0*NUM_NOT_INITIALIZED;
        t_sm[t]                 = -1.0*NUM_NOT_INITIALIZED;
        t_lz[t]                 = -1.0*NUM_NOT_INITIALIZED;
        t_baseflow[t]           = -1.0*NUM_NOT_INITIALIZED;
        t_et_lake[t]            = -1.0*NUM_NOT_INITIALIZED;
        t_runoff_mm[t]          = -1.0*NUM_NOT_INITIALIZED;
        t_runoff_m3s[t]         = -1.0*NUM_NOT_INITIALIZED;

        t_shortrad[t]           = -1.0*NUM_NOT_INITIALIZED;
        t_rh[t]                 = -1.0*NUM_NOT_INITIALIZED;
        t_wind[t]               = -1.0*NUM_NOT_INITIALIZED;



        t_direct_runoff[t]      = -1.0*NUM_NOT_INITIALIZED;
        t_reservoir_runoff[t]   = -1.0*NUM_NOT_INITIALIZED;
        t_obs_runoff[t]         = -1.0*NUM_NOT_INITIALIZED;
      	t_obs_runoff_Q50[t]     = -1.0*NUM_NOT_INITIALIZED;
	    t_sim_runoff_Q50[t]     = -1.0*NUM_NOT_INITIALIZED;
	    t_obs_runoff_Q20[t]     = -1.0*NUM_NOT_INITIALIZED;
	    t_sim_runoff_Q20[t]     = -1.0*NUM_NOT_INITIALIZED;
        t_runoff_routing_mm[t]  = -1.0*NUM_NOT_INITIALIZED;
        t_runoff_routing_m3s[t] = -1.0*NUM_NOT_INITIALIZED;
    }

}
//------------------------------------------------------------------
std::pair<double*, size_t> GridCell::getInfo(const std::string& name) const {
    if (name == "prcp")      return { this->t_prcp, this->stps};
	if (name == "airt")      return { this->t_airt, this->stps};
    if (name == "rainfall")  return { this->t_rainfall, this->stps};
    if (name == "snowfall")  return { this->t_snowfall, this->stps};

    // Add all timeseries variables here
    if (name == "runoff_mm")    return { this->t_runoff_mm, this->stps};
    throw std::invalid_argument("Invalid name");
}
//------------------------------------------------------------------
double* GridCell::GetPointer2array(const std::string& name) const {
    if (name == "runoff")    return {this->t_runoff_mm};
    throw std::invalid_argument("Invalid name");
}
//------------------------------------------------------------------
GridCell::~GridCell() {

	delete reservoir;
    delete lake;
    delete openandforest;
    delete lowerz;

    delete [] t_prcp;
    delete [] t_airt;
  	delete [] t_rainfall;
   	delete [] t_snowfall;
	delete [] t_swe;
	delete [] t_coldcont;
	delete [] t_snowmelt;
	delete [] t_rainmelt;
   	delete [] t_et_act;
    delete [] t_et_pot;
   	delete [] t_sm;
    delete [] t_lz;
    delete [] t_baseflow;
    delete [] t_et_lake;
  	delete [] t_runoff_mm;
    delete [] t_runoff_m3s;
    delete [] t_direct_runoff;
    delete [] t_reservoir_runoff;
    delete [] t_obs_runoff;
    delete [] t_obs_runoff_Q50;
    delete [] t_sim_runoff_Q50;
    delete [] t_obs_runoff_Q20;
    delete [] t_sim_runoff_Q20;
    
    delete [] t_shortrad;
    delete [] t_rh;
    delete [] t_wind;

    delete [] t_runoff_routing_mm;
    delete [] t_runoff_routing_m3s;

    this->gconfig = NULL;
    this->metdata = NULL;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
double GridCell::calcRainFraction(double slope_rainsnow, double threshold_rainsnow, double airtemp) {
	double rf = Sigmoid(airtemp, slope_rainsnow, threshold_rainsnow);
	if(gconfig->smooth_rainfrac) return rf;
	if(rf < 0.001) rf = 0.0;
    if(rf > 0.99) rf = 1.0;
	return rf;
};
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
double GridCell::calcETpot(size_t t, double swe) {

    double sigAirt = Sigmoid(airt, param->slope_et_pot->value, param->threshold_et_pot->value);
    double ret_value = sigAirt *  param->scaling_airt_et_pot->value;

    if(this->gconfig->dimx_debug) {
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        printf("airt[t]                           = %.5f\n", airt);
        printf("param->slope_et_pot->value        = %.5f\n", param->slope_et_pot->value);
        printf("param->threshold_et_pot->value    = %.5f\n", param->threshold_et_pot->value);
        printf("sigAirt                           = %.5f\n", sigAirt);
        printf("param->scaling_airt_et_pot->value = %.5f\n", param->scaling_airt_et_pot->value);
    }

    // Code for DRM23, we allow alittlebit of ET at very low SWE values 
    if( ret_value < 0.0) {
        ret_value = 0.0;
    }

    if (gconfig->smooth_etpot == 1) {
        // The original code switches the snow reduction on at swe = 0.001 mm, which gives a jump in ETpot.
        // Here the reduction is blended in with weight w(swe) = swe^2 / (swe^2 + width^2).
        double w   = swe * swe / (swe * swe + gconfig->smooth_etpot_width * gconfig->smooth_etpot_width);
        double sig = Sigmoid(swe, param->swe_slope_et_pot->value, param->swe_threshold_et_pot->value);
        return ret_value * (1.0 - w * sig);
    }
    if (gconfig->smooth_etpot == 2) {
        // Continuous alternative: reduction normalised to 1 at swe = 0. Changes ETpot for all swe > 0.
        double sig0 = Sigmoid(0.0, param->swe_slope_et_pot->value, param->swe_threshold_et_pot->value);
        double sig  = Sigmoid(swe, param->swe_slope_et_pot->value, param->swe_threshold_et_pot->value);
        return ret_value * (1.0 - sig) / (1.0 - sig0);
    }

    // Legg inn justering av ETpot basert på SWE.
    if (swe < 0.001) {
        return ret_value;
    } else {
        // We have snow. we adjust ETpot
        //printf("SWE_SLOPE_ET_POT     = %.3f \n", param->swe_slope_et_pot->value);
        //printf("SWE_THRESHOLD_ET_POT = %.3f \n", param->swe_threshold_et_pot->value);
        double sigm = ret_value * ( 1.0 - Sigmoid(swe, param->swe_slope_et_pot->value, param->swe_threshold_et_pot->value ) );
        ret_value = sigm;
        return ret_value;
    }


    return ret_value;
};
//-----------------------------------------------------------------------------------

//------------------------------------------------------------------
void GridCell::setPointers(GlobalConfig *gconfig, GlobalParam *param ) {
    this->param = param;
    this->gconfig = gconfig;
}
//------------------------------------------------------------------



//------------------------------------------------------------------
int GridCell::interpolateForcings(MetData *metdata, size_t t) {

    double sum_weights;
    double sum_prcp_weights;
    double gc_prcp[MAX_STATIONS];
    double adjusted_prcp;

    // PRCP
    if(gconfig->use_invdist) {
	    double prcp_invdist = invdist_prcp(metdata, t);
        // Now we calculate the adjusted precipitation using the user specified station weights
        double prcp_weighted = this->calc_prcp_stationweights(metdata, t);
        prcp = (prcp_invdist * param->prcp_weight_invdist_vs_station->value) + ((1 - param->prcp_weight_invdist_vs_station->value) * prcp_weighted);
    } else {
        // printf("lapse_rate_prcp = %.3f\n", param->lapse_rate_prcp->value);
        sum_prcp_weights = 0.0;
        adjusted_prcp = 0.0;
        for (size_t p = 0; p < gconfig->n_closest_stations_prcp; p++) {

            // [mm/100m] increasing precip with elevation when precipitation is above 0.01 mm
            // LAPSE_RATE_PRCP 0.5 [0.0 , 5.0]  // We should reduce the range of the lapse rate to -0.5 to 1.5
            // It could get less prcp at high elevations as well, we could also loose to spring ET from snow, and sublimation. 

            size_t idx = catchment->idx_prcp_stats[p];
            // gc_prcp[p] = metdata->prcp[idx][t];
            double adjustment = ((  this->elevation - metdata->prcpstats[idx]->elevation )* param->lapse_rate_prcp->value/100.0);
            double new_prcp = metdata->prcp[idx][t] + adjustment;
            if(gconfig->branch_counters) {
                BC().prcp_lapse_n++;
                if(new_prcp < 0.0) BC().prcp_lapse_clamped++;
                if(metdata->prcp[idx][t] <= 0.0 && adjustment > 0.0) BC().prcp_lapse_drizzle++;
            }
            if(gconfig->lapse_prcp_dry_off) {
                // No elevation correction on dry stations (same rule as in invdist_prcp): the correction is only
                // applied when the station reports precipitation, hard switch at 0.1 mm or smooth with SMOOTH_FORCING.

                new_prcp = LapseAdjustedPrcp(gconfig, metdata->prcp[idx][t], adjustment);
            } else {
                new_prcp = ClampPrcp(gconfig, new_prcp);
            }
            if(gconfig->branch_counters && metdata->prcp[idx][t] <= 0.0 && new_prcp > 0.005) BC().prcp_lapse_created++;
            gc_prcp[p] = new_prcp;
            // gc_prcp[p] += ((  this->elevation - metdata->prcpstats[idx]->elevation )* param->lapse_rate_prcp->value/100.0);

            sum_prcp_weights += param->param_prcpstatlist[p]->value;
            adjusted_prcp += (param->param_prcpstatlist[p]->value *  gc_prcp[p]);
        }
        prcp = adjusted_prcp / SafeDenominator(sum_prcp_weights);
    }


    // AIRT
    if(gconfig->use_invdist) {
        // Old code with default using the invdist weighting
        double airt_invdist = invdist_airt(metdata, t);
        double tavg_weighted = calc_tavg_stationweights(metdata, t);
        airt = (airt_invdist * param->tavg_weight_invdist_vs_station->value) + ((1 - param->tavg_weight_invdist_vs_station->value) * tavg_weighted);
        return 0;
    } else {

        double lapse_rate;
        // We need to choose the atmospheric gradient based on amount of precipitation. 
        lapse_rate = CalcAirtLapseRate(gconfig, param, prcp);

        
        double adjusted_tavg = 0.0;

        // We will make a super fast calculation hardcoded to 8 stations.
        // We do a complete loop free calculation here.
        if ( gconfig->n_closest_stations_airt == 8 ) {
            size_t idx;
            double adjustment;
            size_t p;

            sum_weights = 0.0;  
            sum_weights += param->param_airtstatlist[0]->value;
            sum_weights += param->param_airtstatlist[1]->value;
            sum_weights += param->param_airtstatlist[2]->value;
            sum_weights += param->param_airtstatlist[3]->value;
            sum_weights += param->param_airtstatlist[4]->value;
            sum_weights += param->param_airtstatlist[5]->value;
            sum_weights += param->param_airtstatlist[6]->value;
            sum_weights += param->param_airtstatlist[7]->value;
            
            p = 0;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 1;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 2;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 3;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   
            
            p = 4;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 5;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 6;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            p = 7;
            idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            adjustment = ((this->elevation - metdata->tavgstats[idx]->elevation) * lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;
            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   

            airt = adjusted_tavg/SafeDenominator(sum_weights);
            return 0;
        }

        sum_weights = 0.0;
        adjusted_tavg = 0.0;
        for (size_t p = 0; p < gconfig->n_closest_stations_airt; ++p) {
            size_t idx = catchment->idx_airt_stats[p];
            gc_tavg[p] = metdata->tavg[idx][t];   // We add the airtemp from the station
            // Adjust the airtemperature to the gridcell elevation
            double adjustment = ((  this->elevation - metdata->tavgstats[idx]->elevation )* lapse_rate /1000.0);
            gc_tavg[p] -= adjustment;

            adjusted_tavg += (param->param_airtstatlist[p]->value*gc_tavg[p]);   // Here we multiply with the weight 
            sum_weights += param->param_airtstatlist[p]->value;

        }
        airt = (adjusted_tavg/SafeDenominator(sum_weights));
        return 0;
    }



    return 0;
}
//------------------------------------------------------------------





//------------------------------------------------------------------
double GridCell::invdist_airt(MetData *metdata, size_t t) {

    double dist;
    double weight;
    double sum_weightsValues;
    double sum_weights;
    double lapse_rate;

    // We need to choose the atmospheric gradient based on amount of precipitation. 
    lapse_rate = CalcAirtLapseRate(gconfig, param, prcp);

    // First we need to adjust the airtemperature to the gridcell elevation
    for (size_t p = 0; p < gconfig->n_closest_stations_airt; ++p) {
        size_t idx = catchment->idx_airt_stats[p];
        gc_tavg[p] = metdata->tavg[idx][t];
        gc_tavg[p] -= ((  this->elevation - metdata->tavgstats[idx]->elevation )* lapse_rate /1000.0);
        // printf("%lu   %.3f %.3f       elevs  %.3f     %.3f  \n",  p,  metdata->tavg[p][t],    gc_tavg[p],   this->elevation, metdata->tavgstats[p]->elevation  );
        // We also add 100 degrees to void numerical issues (zero or negative) 
        gc_tavg[p] += 100;
    }

    sum_weights = 0.0;
    sum_weightsValues = 0.0;

    for (size_t p = 0; p < gconfig->n_closest_stations_airt; ++p) {
        size_t idx = catchment->idx_airt_stats[p];
	    dist = 0.0;
        dist += (this->utmEast  - metdata->tavgstats[idx]->utmEast) * (this->utmEast - metdata->tavgstats[idx]->utmEast);
        dist += (this->utmNorth - metdata->tavgstats[idx]->utmNorth) *  (this->utmNorth - metdata->tavgstats[idx]->utmNorth);
        
        dist = sqrt(dist); 
        // A station at the same location would give an infinite weight. Same 1 m floor as in invdist_prcp.
        if(dist < 1.0) {
            dist = 1.0;
        }
        weight = 1/pow(dist,param->invdist_pow_param_airt->value );
        
        sum_weights += weight;
        sum_weightsValues += (weight * gc_tavg[p]);
    }

    double tavg_estimated = (sum_weightsValues/ SafeDenominator(sum_weights)) - 100;
    return tavg_estimated;
   
}
//------------------------------------------------------------------

//------------------------------------------------------------------
double GridCell::calc_tavg_stationweights(MetData *metdata, size_t t) {
    double adjusted_tavg = 0.0;
    for (size_t p = 0; p < gconfig->n_closest_stations_airt; p++) {
        adjusted_tavg += (param->param_airtstatlist[p]->value *  gc_tavg[p]);
    }
    return adjusted_tavg - 100.0;
};
//------------------------------------------------------------------

//------------------------------------------------------------------
double GridCell::invdist_prcp(MetData *metdata, size_t t) {

    double dist;
    double weight;
    double sum_weightsValues;
    double sum_weights;
    double gc_prcp[MAX_STATIONS];

    if(this->gconfig->n_closest_stations_prcp > MAX_STATIONS) {
        printf("Error:  nr_prcp_stats > MAX_STATIONS  \n"); 
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    // First we need to adjust the precipitation to the gridcell elevation
	for(size_t p = 0; p < this->gconfig->n_closest_stations_prcp; ++p) { 
        // [mm/100m] increasing precip with elevation when precipitation is above 0.01 mm
        // LAPSE_RATE_PRCP 0.5 [0.0 , 5.0]
	    size_t idx = catchment->idx_prcp_stats[p];
        gc_prcp[p] = LapseAdjustedPrcp(gconfig, metdata->prcp[idx][t],
                        (this->elevation - metdata->prcpstats[idx]->elevation) * param->lapse_rate_prcp->value/100.0);
    }

    sum_weights = 0.0;
    sum_weightsValues = 0.0;
    
    for(size_t p = 0; p < this->gconfig->n_closest_stations_prcp; ++p) {
        size_t idx = catchment->idx_prcp_stats[p];
	    dist = 0.0;
        dist += (this->utmEast  - metdata->prcpstats[idx]->utmEast) * (this->utmEast - metdata->prcpstats[idx]->utmEast);
        dist += (this->utmNorth - metdata->prcpstats[idx]->utmNorth) *  (this->utmNorth - metdata->prcpstats[idx]->utmNorth);
        dist = sqrt(dist);

        // We have a numerical problem if distance is zero or close to zero.
        // Since the distance is in meters, we assume distance never below 1 meter. 
        if(dist < 1.0) { 
            dist = 1.0;
        }
        weight = 1/pow(dist,param->invdist_pow_param_prcp->value);
        sum_weights += weight;
        sum_weightsValues += (weight * gc_prcp[p]);
    }

    return (sum_weightsValues/ SafeDenominator(sum_weights));
}

//------------------------------------------------------------------

//------------------------------------------------------------------
// Calculate PRCP based on the user defined station weights
double GridCell::calc_prcp_stationweights(MetData *metdata, size_t t) {

    double gc_prcp[MAX_STATIONS];
    double adjusted_prcp;
    // First we need to adjust the precipitation to the gridcell elevation
    for (size_t p = 0; p < gconfig->n_closest_stations_prcp; p++) {
        // [mm/100m] increasing precip with elevation when precipitation is above 0.01 mm
        // LAPSE_RATE_PRCP 0.5 [0.0 , 5.0]
        size_t idx = catchment->idx_prcp_stats[p];
        gc_prcp[p] = LapseAdjustedPrcp(gconfig, metdata->prcp[idx][t],
                        (this->elevation - metdata->prcpstats[idx]->elevation) * param->lapse_rate_prcp->value/100.0);
    }
    adjusted_prcp = 0.0;
    for (size_t p = 0; p < gconfig->n_closest_stations_prcp; p++) {
        adjusted_prcp += (param->param_prcpstatlist[p]->value *  gc_prcp[p]);
    }
    return adjusted_prcp;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
double GridCell::CalcDirectRunoffFraction(double rainmelt) {
    double runoff_fraction;
    runoff_fraction = 0.0;
    if(rainmelt <= param->threshold_direct_runoff->value) {
        return 0.0;
    }
    else {
        runoff_fraction = param->slope_direct_runoff->value * ( rainmelt - param->threshold_direct_runoff->value );
        if(runoff_fraction < 0.0) {
            runoff_fraction = 0.0;
        }
        if(runoff_fraction > 1.0) {
            runoff_fraction = 1.0;
        }
        return runoff_fraction;
    }
    return 0.0;
}
//------------------------------------------------------------------




//------------------------------------------------------------------
double GridCell::calcActualET(double ETpot, double swe, double soilmoisture){

    // printf("calcActualET   ETpot= %.4f  swe= %.4f soilmoisture = %.4f\n", ETpot, swe, soilmoisture);
    double ETact;
    double sm_fc = soilmoisture / param->field_capacity->value;
    ETact = ETpot*sm_fc;
    if (ETact > soilmoisture) {
        if(gconfig->branch_counters) BC().et_cap++;
        ETact = soilmoisture;
    }
    return ETact;
};
//------------------------------------------------------------------
int GridCell::simulate(MetData *metdata, GridCell *avg_gc ) {

    this->openandforest->area_fraction = landFraction;
    this->lake->area_fraction          = lakeFraction;
    this->reservoir->area_fraction     = reservoirFraction;
    this->lowerz->area_fraction        = lakeFraction + landFraction;

    this->openandforest->Init();
    this->lowerz->Init();
    
    // Lower zone covers both OpenAndForest + Lake 
    double wb_init_water = this->lowerz->wb_init_water*(this->landFraction + this->lakeFraction);

    // Then we add soil moisture, linres and SWE (ice + liquid) from the OpenAndForest LCC
    wb_init_water += (this->openandforest->initial_soil_moisture + this->openandforest->linres_init + this->openandforest->swe_init) * this->landFraction;

    double wb_sum_in = 0.0;  // We just sum up prcp for the whole gridcell. 
    double wb_sum_out = 0.0;  // Here we scale runoff and ET according to area fractions. 


	for(size_t t = 0; t < stps; t++) {

        interpolateForcings(metdata, t);   // Estimate gridcell prcp and airt from climate stations

		double rainfraction = calcRainFraction(param->rainsnow_slope->value, param->rainsnow_thresh->value, airt);
        
		rainfall  = rainfraction * prcp;
		snowfall  = prcp - rainfall;
		rainfall  *= (param->rain_corr->value + (param->slope_rain_corr->value * rainfall ));
		snowfall  *= (param->snow_corr->value + (param->slope_snow_corr->value * snowfall ));
        prcp      = 	rainfall  + snowfall;
        wb_sum_in += prcp;  // This is the same over the whole gridcell. So no area scaling. 
        
        this->openandforest->Simulate(t, 0);

        
        this->lake->Simulate(t, prcp * lake->area_fraction);
        this->lowerz->Simulate(t, lake->outflow_mm3 + openandforest->percolation_mm3);
        this->reservoir->Simulate(t, prcp * reservoirFraction);
        runoff = this->openandforest->outflow_mm3 + this->lowerz->outflow_mm3 + this->reservoir->outflow_mm3; // Since we use 1 mm2 as area, this is scaled correctly. 

        wb_sum_out += runoff; 
        wb_sum_out += this->openandforest->evap * this->landFraction;
        wb_sum_out += this->lowerz->ET_lake_mm * this->lowerz->area_fraction;

        // printf("%lu ", t);
		// printf("%.4f ", openandforest->ice);
        // printf("%.4f ", openandforest->liquid);
        // printf("%.4f ", openandforest->cold);
        // printf("%.4f ", openandforest->soilmoisture);
        // printf("%.4f ", openandforest->linres);
        // printf("%.4f ", lowerz->lowerzone_mm);
        // printf("\n");


        // Add fluxes to the catchment average gridcell , this speeds up the calculations. 
        avg_gc->t_prcp[t]          += prcp;
        avg_gc->t_airt[t]          += airt;
        avg_gc->t_rainfall[t]      += rainfall;
        avg_gc->t_snowfall[t]      += snowfall;

        // snowmelt and coldcontent set above 
        avg_gc->t_swe[t]           += this->openandforest->swe;
        avg_gc->t_rainmelt[t]      += this->openandforest->rainmelt;
        avg_gc->t_snowmelt[t]      += this->openandforest->snowmelt;

        avg_gc->t_et_act[t]        += this->openandforest->evap;
        avg_gc->t_et_pot[t]        += this->openandforest->ETpot;
        avg_gc->t_runoff_mm[t]     += runoff;

        // grid cell area has units [m2]
        // runoff has units in [mm]
        // We convert mm to m3s by:  runoff [mm] * area [m2] * 0.001 [m/mm]  / dt [s]  = m3s
        avg_gc->t_runoff_m3s[t]    += (runoff * this->area *0.001 / gconfig->dt);

        avg_gc->t_direct_runoff[t] += this->openandforest->direct_runoff;
        avg_gc->t_sm[t]            += this->openandforest->soilmoisture;
        avg_gc->t_lz[t]            += this->lowerz->lowerzone_mm;
        avg_gc->t_baseflow[t]      += this->lowerz->Qlz;

        if(isnan(avg_gc->t_baseflow[t] )) {
            printf("--NAN NAN in baseflow ----------------\n");
            printf("file: %s  linenr: %d  function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
        }

        avg_gc->t_reservoir_runoff[t] += this->reservoir->outflow_mm3;
        avg_gc->t_et_lake[t]          += this->lowerz->ET_lake_mm;

	} // End      for(size_t t = 0; t < stps; t++) {


    


    double of_wb = openandforest->wb_init_water + openandforest->wb_sum_in - openandforest->wb_sum_out - openandforest->wb_exit_water;
    if( abs(of_wb) > 0.0001 ) {
        printf("Something is wrong with WATERBALANCE in OpenAndForest \n");
        printf("---OPENANDFOREST -----\n");
        printf("wb_init_water   = %.4f\n", openandforest->wb_init_water);
        printf("wb_sum_in       = %.4f\n", openandforest->wb_sum_in);
        printf("wb_sum_out      = %.4f\n", openandforest->wb_sum_out);
        printf("wb_exit_water   = %.4f\n", openandforest->wb_exit_water);
        printf("-------------------------------------\n");
        printf("of_wb           = %.4f\n", of_wb);
        printf("-------------------------------------\n");
        printf("file: %s  linenr: %d  function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
        param->PrintAllParams();
        printf("#############    EXITING     ##################################\n");
        exit(EXIT_FAILURE);
    }

    double lz_wb = lowerz->wb_init_water + lowerz->wb_sum_in - lowerz->wb_sum_out - lowerz->wb_exit_water;
    if( abs(lz_wb) > 0.0001 ) {
        printf("Something is wrong with WATERBALANCE in LZ \n");
        printf("---LOWERZONE -----\n");
        printf("wb_init_water   = %.4f\n", lowerz->wb_init_water);
        printf("wb_sum_in       = %.4f\n", lowerz->wb_sum_in);
        printf("wb_sum_out      = %.4f\n", lowerz->wb_sum_out);
        printf("wb_exit_water   = %.4f\n", lowerz->wb_exit_water);
        printf("-------------------------------------\n");
        printf("LOWERZ_WB       = %.4f\n", lz_wb);
        printf("-------------------------------------\n");

        printf("file: %s  linenr: %d  function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
        param->PrintAllParams();
        printf("#############    EXITING     ##################################\n");
        exit(EXIT_FAILURE);
    }

    double wb_exit_water = 0.0;
    wb_exit_water += (this->openandforest->swe + this->openandforest->soilmoisture + this->openandforest->linres)*this->landFraction;
    wb_exit_water += this->lowerz->lowerzone_mm*(this->lakeFraction + this->landFraction);
    double wb =  wb_init_water + wb_sum_in - wb_sum_out - wb_exit_water;

    if( abs(wb) > 0.0001 ) {
        printf("Something is wrong with WATERBALANCE in gridcell\n");
        printf("------- GRIDCELL ------------------------\n");
        printf("wb_init_water       = %.4f\n", wb_init_water);
        printf("wb_sum_in           = %.4f\n", wb_sum_in);
        printf("wb_sum_out          = %.4f\n", wb_sum_out);
        printf("wb_exit_water       = %.4f\n", wb_exit_water);
        printf("-------------------------------------\n");
        printf("GRIDCELL WaterBal   = %.4f\n", wb);
        printf("-------------------------------------\n");
        printf("file: %s  linenr: %d  function: %s\n", __FILE__ , __LINE__, __FUNCTION__ );
        param->PrintAllParams();
        printf("#############    EXITING     ##################################\n");
        exit(EXIT_FAILURE);
    }


	return 0;

}
//------------------------------------------------------------------


