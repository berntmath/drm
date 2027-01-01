/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Catchment.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Manages catchment-wide setup and simulation of the model's grid cells.

********************************************************************************/
 
#include "Drm.h"
#include <iostream>
#include <map>
#include <vector>
#include <algorithm>
#include <cerrno>
#include <unistd.h>
#include "Matrix.h"


//------------------------------------------------------------------
Catchment::Catchment() {
	this->n_simulation_runs = 0;
	this->memalloc = false;
	this->allocated_TimeSeries = false;
	utmEastCenter  = NUM_NOT_INITIALIZED;
	utmNorthCenter = NUM_NOT_INITIALIZED;
	sim_avg                 = -1*NUM_NOT_INITIALIZED;
	obs_avg                 = -1*NUM_NOT_INITIALIZED;
	nse                     = -1*NUM_NOT_INITIALIZED;
	kge                     = -1*NUM_NOT_INITIALIZED;
	nse_Q50                 = -1*NUM_NOT_INITIALIZED;
	kge_Q50                 = -1*NUM_NOT_INITIALIZED;
	mae 					= -1*NUM_NOT_INITIALIZED;
	mae_Q50					= -1*NUM_NOT_INITIALIZED;
	bias                    = -1*NUM_NOT_INITIALIZED;
	nse_Q20                 = -1*NUM_NOT_INITIALIZED;
	kge_Q20                 = -1*NUM_NOT_INITIALIZED;
	pearson_correl_Q20      = -1*NUM_NOT_INITIALIZED;
	mae_Q20                 = -1*NUM_NOT_INITIALIZED;
	per_nse                 = -1*NUM_NOT_INITIALIZED;
	rhr                     = -1*NUM_NOT_INITIALIZED;
}
//--------------------------------------------------------------------------------------------

//--------------------------------------------------------------------------------------------
// In this constructor we let the Catchment allocate all objects internally (Param, RNG)
Catchment::Catchment(GlobalConfig *gconfig, size_t seednr) {

	this->n_simulation_runs = 0;
	this->gconfig = gconfig;
	this->memalloc = true;
	this->allocated_TimeSeries = false;

	utmEastCenter            = NUM_NOT_INITIALIZED;
	utmNorthCenter           = NUM_NOT_INITIALIZED;
	sim_avg                  = -1*NUM_NOT_INITIALIZED;
	obs_avg                  = -1*NUM_NOT_INITIALIZED;
	nse                      = -1*NUM_NOT_INITIALIZED;
	kge                      = -1*NUM_NOT_INITIALIZED;
	bias                     = -1*NUM_NOT_INITIALIZED;
	mae 					 = -1*NUM_NOT_INITIALIZED;
	mae_Q50					 = -1*NUM_NOT_INITIALIZED;
	nse_Q20                  = -1*NUM_NOT_INITIALIZED;
	kge_Q20                  = -1*NUM_NOT_INITIALIZED;
	pearson_correl_Q20       = -1*NUM_NOT_INITIALIZED;
	mae_Q20                  = -1*NUM_NOT_INITIALIZED;
	this->nse_Q50			 = -1*NUM_NOT_INITIALIZED;
	this->kge_Q50			 = -1*NUM_NOT_INITIALIZED;
	this->pearson_correl_Q50 = -1*NUM_NOT_INITIALIZED;
	per_nse                  = -1*NUM_NOT_INITIALIZED;
	rhr                      = -1*NUM_NOT_INITIALIZED;

	this->param = new GlobalParam(gconfig);
	param->readParamFile(gconfig->paramfile, gconfig);
	param->DiagnoseAllParams();

	//cout << "Done reading parameter file " << gconfig->paramfile << endl;
	//cout << "Number of parameters: " << param->allparamlist.size() << endl;



	for(Param *par : param->paramlist)  {
        par->InitProbabilites();
    }
	
	objectivelist.push_back(&pearson_correl);
	objectivelist.push_back( &nse);
	objectivelist.push_back( &kge);
	objectivelist.push_back( &mae);
	objectivelist.push_back( &pearson_correl_Q50);
	objectivelist.push_back( &nse_Q50);
	objectivelist.push_back( &kge_Q50);
	objectivelist.push_back( &mae_Q50);
	objectivelist.push_back( &pearson_correl_Q20);
	objectivelist.push_back( &nse_Q20);
	objectivelist.push_back( &kge_Q20);
	objectivelist.push_back( &mae_Q20);
	objectivelist.push_back( &per_nse);
	objectivelist.push_back( &rhr);

	rng = new RNG();
	rng->rng_seed(seednr);

	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->n_discrete_levels = gconfig->param_n_discrete_levels;
		param->param_airtstatlist[s]->rng = this->rng;
		param->param_airtstatlist[s]->InitProbabilites();
	}

	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->n_discrete_levels  = gconfig->param_n_discrete_levels;
		param->param_prcpstatlist[s]->rng = this->rng;
		param->param_prcpstatlist[s]->InitProbabilites();
	}


	// Should this be 32 + 8 + 8 
	// #define N_FREE_PARAMETERS 32
	// Number of objective criteria used. 
	// #define NR_OBJECTIVE_CRITERIA 14
 
	// this->n_params = param->allparamlist.size() + gconfig->n_closest_stations_airt + gconfig->n_closest_stations_prcp;
	this->n_params = param->allparamlist.size() + size_t(NR_OBJECTIVE_CRITERIA);

	this->n_active_parameters = param->allparamlist.size();

	// We save all the parameter values in a BNN::Matrix
	calib_results = new BNN::Matrix(gconfig->n_parametersets_pr_catchment, n_params);
	idx_mtx       = new BNN::Matrix(gconfig->n_parametersets_pr_catchment, n_params);

	//-------------------------------------------------------------------------
	this->n_gridcells = gconfig->n_gridcells;

	if(this->n_gridcells < 1) {
		printf("Error: n_gridcells < 1 \n"); 
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
	}

    try {
		avg_gc = new GridCell(gconfig, this);
		help_gc = new GridCell(gconfig, this);
		gc = new GridCell*[n_gridcells];
    }
    catch(std::bad_alloc& exc) {
        printf("Error: Memory allocation failed. \n"); 
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

	avg_gc->setPointers(gconfig, param);
	help_gc->setPointers(gconfig, param);

	for(size_t g = 0; g < this->n_gridcells; g++) {
    	try {
			gc[g] = new GridCell(gconfig , this);
    	}
    	catch(std::bad_alloc& exc) {
        	printf("Error: Memory allocation failed. \n"); 
	    	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        	exit(EXIT_FAILURE);
    	}
		gc[g]->setPointers(gconfig, param);
	}


	// We initialize to zero for speed purposes. 
	// We add the gridcell fluxes within the main loop.
	// We scale at the end. 
    for(size_t t = 0; t < gconfig->stps; t++) {
    	avg_gc->t_prcp[t]         = 0.0;
		avg_gc->t_airt[t]         = 0.0;
    	avg_gc->t_rainfall[t]     = 0.0;
    	avg_gc->t_snowfall[t]     = 0.0;
		avg_gc->t_swe[t]          = 0.0;
		avg_gc->t_coldcont[t]     = 0.0;
		avg_gc->t_snowmelt[t]     = 0.0;
		avg_gc->t_rainmelt[t]     = 0.0;
    	avg_gc->t_et_act[t]       = 0.0;
		avg_gc->t_et_pot[t]       = 0.0;
    	avg_gc->t_sm[t]           = 0.0;
    	avg_gc->t_runoff_mm[t]    = 0.0;
		avg_gc->t_runoff_m3s[t]   = 0.0;
    }

    for(size_t t = 0; t < gconfig->stps; t++) {
    	help_gc->t_prcp[t]         = 0.0;
		help_gc->t_airt[t]         = 0.0;
    	help_gc->t_rainfall[t]     = 0.0;
    	help_gc->t_snowfall[t]     = 0.0;
		help_gc->t_swe[t]          = 0.0;
		help_gc->t_coldcont[t]     = 0.0;
		help_gc->t_snowmelt[t]     = 0.0;
		help_gc->t_rainmelt[t]     = 0.0;
    	help_gc->t_et_act[t]       = 0.0;
		help_gc->t_et_pot[t]       = 0.0;
    	help_gc->t_sm[t]           = 0.0;
    	help_gc->t_runoff_mm[t]    = 0.0;
		help_gc->t_runoff_m3s[t]    = 0.0;
    }

};
//------------------------------------------------------------------

//------------------------------------------------------------------
Catchment::~Catchment() {

	if(this->allocated_TimeSeries) {
		delete this->obs_runoff;
	}

	if(this->memalloc) {
		delete param;
		delete rng;
		delete calib_results;
		delete idx_mtx;
		delete avg_gc;
		delete help_gc;

		for(size_t g = 0; g < this->n_gridcells; g++) {
			delete gc[g];
		}
		
		delete [] gc;
		
		metdata = NULL;
		this->gconfig = NULL;
	}
}
//------------------------------------------------------------------

// We will assign one radiation station to each gridcell based on proximity to the gridcell's location.
// For now we copy over the data. 
// If memory is a problem in the future, we could use an index, or a pointer to the radiation station instead. 
void Catchment::AssignRadiationStations2Gridcells() {
	// For each gridcell, find the closest shortwave radiation station
	for(size_t g = 0; g < this->n_gridcells; g++) {
		double min_distance = std::numeric_limits<double>::max();
		size_t closest_station_idx = 0;
		for(size_t s = 0; s < this->metdata->nr_shortrad_stats; s++) {
			double distance = 0.0;
			distance += ((this->gc[g]->utmEast - this->metdata->shortradstats[s]->utmEast) * (this->gc[g]->utmEast - this->metdata->shortradstats[s]->utmEast));
			distance += ((this->gc[g]->utmNorth - this->metdata->shortradstats[s]->utmNorth) * (this->gc[g]->utmNorth - this->metdata->shortradstats[s]->utmNorth));
			distance = sqrt(distance);
			if(distance < min_distance) {
				min_distance = distance;
				closest_station_idx = s;
			}
		}
		// std::cout << "Gridcell " << g << " assigned to shortwave radiation station " << closest_station_idx << std::endl;
		// We copy over the data to the gridcell. 
		for(size_t t =0; t < gconfig->stps; t++) {
			this->gc[g]->t_shortrad[t] = this->metdata->shortrad[closest_station_idx][t];
		}

	}
}
//------------------------------------------------------------------
// We identify the index of the closest stations and save them for later use. 
// The closest, means closest to the catchment average X,Y position. 
// We minimize memory usage and use a simple array to lookup the indexes. 
void Catchment::SelectMetData(MetData *alldata) {

	typedef std::pair<size_t, double> pair;
    std::vector<pair> vec_idx_dist_prcp;
	std::vector<pair> vec_idx_dist_tavg;
	std::vector<pair> vec_idx_dist_shortrad;


	this->metdata = alldata;  // Setting local pointer to the alldata (whole dataset). 

	// PRCP
	for(size_t s = 0; s < alldata->nr_prcp_stats; s++ ) {
		alldata->prcpstats[s]->distance = 0.0;
		alldata->prcpstats[s]->distance += ((utmEastCenter  - alldata->prcpstats[s]->utmEast) * (utmEastCenter - alldata->prcpstats[s]->utmEast) );
		alldata->prcpstats[s]->distance += ((utmNorthCenter - alldata->prcpstats[s]->utmNorth) * (utmNorthCenter - alldata->prcpstats[s]->utmNorth) );
		alldata->prcpstats[s]->distance = sqrt( alldata->prcpstats[s]->distance );
		vec_idx_dist_prcp.push_back( make_pair(s, alldata->prcpstats[s]->distance)    );//Adding a pair to the vector
	}

    // sort the vector by increasing the order of its pair's second value
    // if the second value is equal, order by the pair's first value
    std::sort(vec_idx_dist_prcp.begin(), vec_idx_dist_prcp.end(), [](const pair &l, const pair &r) {
        if (l.second != r.second) {
            return l.second < r.second;
        }
        return l.first < r.first;
    });

	// Select the index of the closest series
	for(size_t s = 0; s < this->gconfig->n_closest_stations_prcp; s++) { 
		size_t idx = vec_idx_dist_prcp[s].first;
		this->idx_prcp_stats[s] = idx;
	}

	// AIRT
	for(size_t s = 0; s < alldata->nr_tavg_stats; s++ ) {
		alldata->tavgstats[s]->distance = 0.0;
		alldata->tavgstats[s]->distance += ((utmEastCenter  - alldata->tavgstats[s]->utmEast) * (utmEastCenter - alldata->tavgstats[s]->utmEast) );
		alldata->tavgstats[s]->distance += ((utmNorthCenter - alldata->tavgstats[s]->utmNorth) * (utmNorthCenter - alldata->tavgstats[s]->utmNorth) );
		alldata->tavgstats[s]->distance = sqrt( alldata->tavgstats[s]->distance );
		vec_idx_dist_tavg.push_back( make_pair(s, alldata->tavgstats[s]->distance) );//Adding a pair to the vector
	}

    // sort the vector by increasing the order of its pair's second value
    // if the second value is equal, order by the pair's first value
    std::sort(vec_idx_dist_tavg.begin(), vec_idx_dist_tavg.end(), [](const pair &l, const pair &r) {
        if (l.second != r.second) {
            return l.second < r.second;
        }
        return l.first < r.first;
    });

	// We select the index of the closest AIRT stations
	for(size_t s = 0; s < this->gconfig->n_closest_stations_airt; s++) {
		size_t idx = vec_idx_dist_tavg[s].first;
		this->idx_airt_stats[s] = idx;
	}

	// For radiation, each gridcell is assigned the series of the radiation station closest to the gridcell.
	// This is done here, as the gridcells must have it in every mode that selects meteorological data.
	if(this->gconfig->use_radiation_data) {
		this->AssignRadiationStations2Gridcells();
	}

}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::SetPointer2Param(GlobalParam *param) {

	printf("HELLO   WRK IN PROGRESS\n");
	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
	exit(EXIT_FAILURE);

	

	this->param = param;
	for (Param *par : param->paramlist)  {
		// cout << "par = " << par->value << endl;
		par->n_discrete_levels = gconfig->param_n_discrete_levels;
		par->InitProbabilites();
	}

	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->n_discrete_levels = gconfig->param_n_discrete_levels;
		param->param_airtstatlist[s]->rng = this->rng;
		param->param_airtstatlist[s]->InitProbabilites();
	}

	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->n_discrete_levels  = gconfig->param_n_discrete_levels;
		param->param_prcpstatlist[s]->rng = this->rng;
		param->param_prcpstatlist[s]->InitProbabilites();
	}
}
//------------------------------------------------------------------

double Catchment::RunSimulationFrom01(double *param01, size_t n_params) {
	this->SetParametersFrom01(param01, n_params);
	this->InitGridCells();
	this->Simulate();
	double obj = this->CalcOneObjectiveFunction( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

	// We will use this function from CPPYY to optimizae the model using DE. 
	// The standard DE uses a minimazation approach. 
	// We therefore return the negative objective function value for maximization problems.
	// Use this only for NSE and KGE objectives.
	return -1.0*obj;

}




void Catchment::SetParametersFrom01(double *param01, size_t n_params) {
	
	size_t idx = 0;
	//printf("Catchment::SetParametersFrom01 n_params = %lu\n", n_params);
	// printf("param01 = \n");
	// for(size_t i = 0; i < n_params; i++ ) {
	// 	printf("%.3f ", param01[i]);
	// }
	// printf("\n");
	//for(size_t p = 0; p < param->allparamlist.size(); p++ ) {
	//	printf("%lu  %s %.3f \n",  p+1, param->allparamlist[p]->name.c_str(), param->allparamlist[p]->value);
	//}


	// First we set the hydrological model parameters. 
	for(size_t p = 0; p < param->allparamlist.size(); p++ ) {
		param->allparamlist[p]->SetValueFrom01( param01[idx] );
		idx++;
	}

	// Normalize the prcp weights so they sum up to 1.0 
	double sum_weights_prcp = 0.0;
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		sum_weights_prcp += param->param_prcpstatlist[s]->value;
	}
	
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->value = param->param_prcpstatlist[s]->value / sum_weights_prcp;
	}

	double sum_weights_airt = 0.0;
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		sum_weights_airt += param->param_airtstatlist[s]->value;
	}

	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->value = param->param_airtstatlist[s]->value / sum_weights_airt;
	}


};
//------------------------------------------------------------------



//------------------------------------------------------------------
void Catchment::SampleStationWeights() {

	sampled_station_weights.clear();
	sampled_station_weights.reserve(gconfig->n_closest_stations_airt + gconfig->n_closest_stations_prcp);
	double sum_weights_airt = 0.0;
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->SampleValue(this->rng->getDouble(), this->rng->getDouble() );
		sampled_station_weights.push_back(param->param_airtstatlist[s]->value);
		sum_weights_airt += param->param_airtstatlist[s]->value;
	}

	if(gconfig->n_closest_stations_airt > 0 && (!std::isfinite(sum_weights_airt) || sum_weights_airt <= 0.0)) {
		fprintf(stderr, "ERROR: sampled air temperature station weights have an invalid sum\n");
		exit(EXIT_FAILURE);
	}
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->value = param->param_airtstatlist[s]->value /sum_weights_airt;
    }

	double sum_weights_prcp = 0.0;
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->SampleValue( this->rng->getDouble(),   this->rng->getDouble());
		sampled_station_weights.push_back(param->param_prcpstatlist[s]->value);
		sum_weights_prcp += param->param_prcpstatlist[s]->value;
	}
	if(gconfig->n_closest_stations_prcp > 0 && (!std::isfinite(sum_weights_prcp) || sum_weights_prcp <= 0.0)) {
		fprintf(stderr, "ERROR: sampled precipitation station weights have an invalid sum\n");
		exit(EXIT_FAILURE);
	}
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->value = param->param_prcpstatlist[s]->value / sum_weights_prcp;
	}
};
//------------------------------------------------------------------

//------------------------------------------------------------------
double Catchment::GetObjectiveValue() {
    switch (gconfig->enum_objective_criteria)
    {
		case PEARSON:      return this->pearson_correl;
		case NSE:          return this->nse;
		case KGE:          return this->kge;
		case MAE:          return this->mae;
		case PEARSON_Q50:  return this->pearson_correl_Q50;
		case NSE_Q50:      return this->nse_Q50;
		case KGE_Q50:      return this->kge_Q50;
		case MAE_Q50:      return this->mae_Q50;
		case PEARSON_Q20:  return this->pearson_correl_Q20;
		case NSE_Q20:      return this->nse_Q20;
		case KGE_Q20:      return this->kge_Q20;
		case MAE_Q20:      return this->mae_Q20;
		case PER_NSE:      return this->per_nse;
		case RHR:          return this->rhr;
		case DTW:          return this->dtw;
		case DTWZ:         return this->dtwz;
		case DTW01:        return this->dtw01;
    }
	return -99.9;
};
//------------------------------------------------------------------
// Here we calculate the parameter sensitivity (GRADIENT), at different levels of parameter change
void Catchment::CalcGradient(string str_startdate, string str_enddate) {

	cout << "Catchment::CalcGradient" << endl;

	// This is the steplength that we go Up and Down on the parameters as a fraction of parameter range (max-min).
	double steplength[] = {0.001, 0.002, 0.005, 0.01};

	size_t n_steps = sizeof(steplength) / sizeof(double);
	double delta_fr;

	Simulate();
	CalcOneObjectiveFunction( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	double objective_score = this->GetObjectiveValue();

	best_so_far = objective_score;
	
	// Make sure we have the best parameter values stored. 
	for(size_t p = 0; p < param->allparamlist.size(); p++ ) {
		param->allparamlist[p]->best_so_far = objective_score;
		param->allparamlist[p]->new_value   = param->allparamlist[p]->value; 
	}

	printf("ParName %s min max value delta_p new_value new_ObjScore Gradient\n", EnumToString(gconfig->enum_objective_criteria));

	for(size_t p = 0; p < param->allparamlist.size(); p++ ) {

		// We now try small changes in the parameter values
		// We accept only gradients that actually improves the objective function, 
		// otherwise we set the gradient to zero.
		// We check UP and DOWN with different steplengths. 
		// If we cant find improvement the gradient is zero. 
		// This means we are at a local optimum. 
		// If the parameter should be reduced to improve objective function 
		// we define it as negative gradient. 
		// If we have found improvements and we should increase parameter value we define 
		// the gradient as positive. 

		// Check UP, DOWN all steplengths 
		// Save results and find the best gradient....

		double old_value;

		// UP
		for( size_t n = 0; n < n_steps; n++) {
			delta_fr = steplength[n];
			double range = param->allparamlist[p]->max - param->allparamlist[p]->min;
			double diff = delta_fr*range;
			old_value = param->allparamlist[p]->value;
			param->allparamlist[p]->value += diff;
			// Check max boundaries 
			if(  param->allparamlist[p]->value > param->allparamlist[p]->max  ) {
				param->allparamlist[p]->value  = param->allparamlist[p]->max;
			}
			Simulate();
			CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			if(  this->GetObjectiveValue() > param->allparamlist[p]->best_so_far ) {
				param->allparamlist[p]->new_value = param->allparamlist[p]->value;
				param->allparamlist[p]->best_so_far =  this->GetObjectiveValue();
			}
			// Reset to original value
			param->allparamlist[p]->value = old_value;
		}

		// DOWN 
		for( size_t n = 0; n < n_steps; n++) {
			delta_fr = steplength[n];
			double range = param->allparamlist[p]->max - param->allparamlist[p]->min;
			double diff = delta_fr*range;
			old_value = param->allparamlist[p]->value;
			param->allparamlist[p]->value -= diff;
			// Check min boundaries 
			if(  param->allparamlist[p]->value < param->allparamlist[p]->min  ) {
				param->allparamlist[p]->value  = param->allparamlist[p]->min;
			}
			Simulate();
			CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			if(  this->GetObjectiveValue() > param->allparamlist[p]->best_so_far ) {
				param->allparamlist[p]->new_value = param->allparamlist[p]->value;
				param->allparamlist[p]->best_so_far =  this->GetObjectiveValue();
			}
			// Reset to original value
			param->allparamlist[p]->value = old_value;
		}


		printf("%-32s %.4f ", param->allparamlist[p]->name.c_str(), objective_score);
		printf("%.5f %.5f %.5f %.5f ",
			param->allparamlist[p]->min, 
			param->allparamlist[p]->max, 
			param->allparamlist[p]->value,
			param->allparamlist[p]->new_value);

		double gradient = 0.0;
		if( abs(param->allparamlist[p]->best_so_far - objective_score) > 0.0001 ) {
			gradient = (param->allparamlist[p]->best_so_far - objective_score) / 
						(param->allparamlist[p]->new_value - param->allparamlist[p]->value) ;
		}

		printf("%.6f %.6f\n",  param->allparamlist[p]->best_so_far, gradient);

	}
};
//------------------------------------------------------------------
// We use multiple step length when calculating gradients. 
void Catchment::RunMultiGradientCalibration(size_t param_nr) {

	// This is the steplength that we go Up and Down on the parameters as a fraction of parameter range (max-min).
	// double stepsize[] = {0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.2};

	// double stepsize[5] = {0.001, 0.005, 0.01, 0.02, 0.05};
	size_t n_steps = sizeof(stepsize) / sizeof(double);
	double delta_fr;

	InitGridCells();
	Simulate();

	//CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	CalcOneObjectiveFunction( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

	best_so_far  = this->GetObjectiveValue();

	// cout << "Catchment::RunMultiGradientCalibration Initial Objective value: " << best_so_far << endl;
	param->allparamlist[param_nr]->best_so_far = this->GetObjectiveValue();

	// UP
	// We now try small changes in the parameter
	for( size_t n = 0; n < n_steps; n++) {
		delta_fr = stepsize[n];

		// We need to use the spread in the parameter range. Since some values are getting close to zero, the change might not work. 
		double range = param->allparamlist[param_nr]->max - param->allparamlist[param_nr]->min;
		double diff = delta_fr*range;
		double old_value = param->allparamlist[param_nr]->value;

		
		param->allparamlist[param_nr]->value += diff;

		// cout << "UP  new_value " << param->allparamlist[param_nr]->value << " diff = " << diff << " old_value = " << old_value << endl;

		// Check min,max boundaries 
		if(  param->allparamlist[param_nr]->value < param->allparamlist[param_nr]->min  ) {
			param->allparamlist[param_nr]->value  = param->allparamlist[param_nr]->min;
		}

		if(  param->allparamlist[param_nr]->value > param->allparamlist[param_nr]->max  ) {
			param->allparamlist[param_nr]->value  = param->allparamlist[param_nr]->max;
		}

		InitGridCells();
		Simulate();

		CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		// cout << "obj = " << this->GetObjectiveValue() << " best_so_far = " << best_so_far << endl;

		if(  this->GetObjectiveValue() > best_so_far ) {
			param->allparamlist[param_nr]->new_value = param->allparamlist[param_nr]->value;
			best_so_far = this->GetObjectiveValue();
			param->allparamlist[param_nr]->best_so_far = best_so_far;
		}
		param->allparamlist[param_nr]->value = old_value;


	}

	// DOWN
	// We now try small changes in the parameter
	for( size_t n = 0; n < n_steps; n++) {
		delta_fr = stepsize[n];
		// We need to use the spread in the parameter range. Since some values are getting close to zero, the change might not work. 
		double range = param->allparamlist[param_nr]->max - param->allparamlist[param_nr]->min;
		double diff = delta_fr*range;

		double old_value = param->allparamlist[param_nr]->value;
		param->allparamlist[param_nr]->value -= diff;

		// cout << "DOWN  new_value " << param->allparamlist[param_nr]->value << " diff = " << diff << " old_value = " << old_value << endl;
		
		// Check min,max boundaries 
		if(  param->allparamlist[param_nr]->value < param->allparamlist[param_nr]->min  ) {
			param->allparamlist[param_nr]->value  = param->allparamlist[param_nr]->min;
		}

		if(  param->allparamlist[param_nr]->value > param->allparamlist[param_nr]->max  ) {
			param->allparamlist[param_nr]->value  = param->allparamlist[param_nr]->max;
		}

		InitGridCells();
		Simulate();
		//CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

		if(  this->GetObjectiveValue() > best_so_far ) {
			param->allparamlist[param_nr]->new_value = param->allparamlist[param_nr]->value;
			best_so_far = this->GetObjectiveValue();
			param->allparamlist[param_nr]->best_so_far = best_so_far;
		}
		// param->allparamlist[param_nr]->value += diff;
		param->allparamlist[param_nr]->value = old_value;
	}
};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::RunCalibration() {

	double max_objective = -1.0*std::numeric_limits<double>::max(); 
	this->index_best_paramset = 0;

	for (size_t e = 0; e < gconfig->n_parametersets_pr_catchment ; e++) { 

		// We need to set initial state. 
		// Note that when we calibrate we dont read the startstate file. 
		// This is to save time. 
		// We use a predefined startstate (hardcoded)
		this->InitGridCells();
		SampleParameters();

		Simulate();

		// CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		CalcOneObjectiveFunction( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		
		SaveParameters(calib_results, e);
		for(size_t s = 0; s < sampled_station_weights.size(); s++) {
			idx_mtx->data[e][param->paramlist.size() + s] = sampled_station_weights[s];
		}

		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::PEARSON]     = this->pearson_correl;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::NSE]         = this->nse;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::KGE]         = this->kge;

		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::PEARSON_Q50] = this->pearson_correl_Q50;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::NSE_Q50]     = this->nse_Q50;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::KGE_Q50]     = this->kge_Q50;

		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::PEARSON_Q20] = this->pearson_correl_Q20;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::NSE_Q20]     = this->nse_Q20;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::KGE_Q20]     = this->kge_Q20;

		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::MAE]       	= this->mae;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::MAE_Q50]     = this->mae_Q50;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::MAE_Q20]     = this->mae_Q20;

		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::PER_NSE]     = this->per_nse;
		calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + ENUM_OBJECTIVE_CRITERIA::RHR]         = this->rhr;

		double objective_func = calib_results->data[e][n_params - NR_OBJECTIVE_CRITERIA + gconfig->enum_objective_criteria];

		if (  objective_func  > max_objective) { 
			this->index_best_paramset = e;
			// printf("Setting best index to %lu   e=%lu \n", this->index_best_paramset , e);
			max_objective = objective_func;
		}
	}

};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::PrintPosterior(size_t idx_par) {
	for(size_t d = 0 ; d < param->allparamlist[idx_par]->n_discrete_levels; d++ ) {
		printf("%.4f ",  param->allparamlist[idx_par]->posterior[d] );
	}
	printf("\n");
};
//------------------------------------------------------------------


//------------------------------------------------------------------
void Catchment::SetParameters(GlobalParam *best_param){
	for(size_t  i = 0; i < param->allparamlist.size(); i++) {
		param->allparamlist[i]->value = best_param->allparamlist[i]->value;
	}
};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::ReadStartStateFile() {
	gconfig->ValidateStateFileTime();
	const string &filename = gconfig->startStateFilename;
	std::ifstream input(filename);
	if(!input) throw std::runtime_error("cannot open start-state file " + filename);
	input.imbue(std::locale::classic());
	size_t line_number = 0;
	auto fail = [&](const string &reason) {
		throw std::runtime_error(filename + ":" + std::to_string(line_number) + ": " + reason);
	};
	auto next_line = [&]() {
		string line;
		if(!std::getline(input, line)) fail("unexpected end of file");
		line_number++;
		if(!line.empty() && line.back() == '\r') line.pop_back();
		return line;
	};
	auto parse_field = [&](const string &expected, auto &value) {
		std::istringstream line(next_line());
		line.imbue(std::locale::classic());
		string key, extra;
		if(!(line >> key >> value) || key != expected || (line >> extra))
			fail("invalid " + expected);
	};
	vector<std::array<double, 6>> states;
	states.reserve(n_gridcells);
	double routing = 0.0;
	string date;
	parse_field("last_forcing_date", date);
	static const std::regex date_format(R"(\d{4}-\d{2}-\d{2}-\d{2})");
	Xtime time;
	if(!std::regex_match(date, date_format) || !time.setDate(date))
		fail("invalid last_forcing_date; expected YYYY-MM-DD-HH");
	const long long last = static_cast<long long>(time.getEpoch());
	const size_t dt = gconfig->dt;
	size_t count;
	int uses_routing;
	parse_field("grid_cells", count);
	parse_field("simple_routing", uses_routing);
	parse_field("routing_storage_mm", routing);
	if(count != n_gridcells) fail("grid-cell count does not match");
	if((uses_routing != 0 && uses_routing != 1) || bool(uses_routing) != gconfig->simple_routing)
		fail("routing setting does not match SIMPLE_ROUTING");
	if(!std::isfinite(routing) || (!uses_routing && routing != 0.0))
		fail("invalid routing storage");
	if(last > std::numeric_limits<long long>::max() - static_cast<long long>(dt) ||
	   last + static_cast<long long>(dt) != static_cast<long long>(gconfig->startxtime.getEpoch()))
		fail("STARTDATE must be the timestep immediately after the saved state");
	const string expected_header = "cell_index utm_east_m utm_north_m elevation_m area_m2 "
		"land_fraction lake_fraction reservoir_fraction snow_ice_mm snow_liquid_mm snow_cold_content_mm "
		"soil_moisture_mm upper_reservoir_mm lower_zone_mm";
	if(next_line() != expected_header) fail("invalid grid-cell header");
	for(size_t g = 0; g < n_gridcells; g++) {
		std::istringstream row(next_line());
		row.imbue(std::locale::classic());
		size_t index;
		std::array<double, 7> geometry;
		std::array<double, 6> state;
		if(!(row >> index) || index != g + 1) fail("invalid grid-cell index");
		for(double &value : geometry)
			if(!(row >> value) || !std::isfinite(value)) fail("invalid grid-cell geometry");
		const GridCell *cell = gc[g];
		const std::array<double, 7> expected = {cell->utmEast, cell->utmNorth, cell->elevation,
			cell->area, cell->landFraction, cell->lakeFraction, cell->reservoirFraction};
		if(geometry != expected) fail("grid-cell geometry does not match cell " + std::to_string(g + 1));
		for(double &value : state)
			if(!(row >> value) || !std::isfinite(value)) fail("invalid grid-cell state");
		string extra;
		if(row >> extra) fail("extra grid-cell values");
		states.push_back(state);
	}
	string extra;
	while(std::getline(input, extra)) {
		line_number++;
		if(extra.find_first_not_of(" \t\r") != string::npos) fail("extra grid-cell rows");
	}
	if(input.bad()) fail("failed to read start-state file");
	for(size_t g = 0; g < n_gridcells; g++) {
		const auto &state = states[g];
		gc[g]->openandforest->ice = state[0];
		gc[g]->openandforest->liquid = state[1];
		gc[g]->openandforest->cold = state[2];
		gc[g]->openandforest->initial_soil_moisture = state[3];
		gc[g]->openandforest->linres_init = state[4];
		gc[g]->lowerz->lowerzone_mm = state[5];
	}
	routing_start_storage_mm = routing;
	printf("Read start state from %s\n", filename.c_str());
}
//------------------------------------------------------------------
void Catchment::InitGridCells() {

	routing_start_storage_mm = 0.0;
	for(size_t g = 0; g < this->n_gridcells; g++) {
		gc[g]->openandforest->ice                   = 10.0;
		gc[g]->openandforest->liquid                = 0.5;
		gc[g]->openandforest->cold                  = 0.0;
		gc[g]->openandforest->initial_soil_moisture = 30.0;
		gc[g]->openandforest->linres_init           = 20.0;
		gc[g]->lowerz->lowerzone_mm 				= 5.0;
	}
}
//------------------------------------------------------------------



//------------------------------------------------------------------
void Catchment::WriteEndStatefile() {
	const string &filename = gconfig->endStateFilename;
	if(n_simulation_runs == 0 || gconfig->stps == 0)
		throw std::runtime_error("no completed simulation is available");
	gconfig->ValidateStateFileTime();
	if(!std::isfinite(routing_end_storage_mm))
		throw std::runtime_error("routing storage is not finite");
	for(size_t g = 0; g < n_gridcells; g++) {
		const GridCell *cell = gc[g];
		for(double value : {cell->utmEast, cell->utmNorth, cell->elevation, cell->area,
			cell->landFraction, cell->lakeFraction, cell->reservoirFraction,
			cell->openandforest->ice, cell->openandforest->liquid, cell->openandforest->cold,
			cell->openandforest->soilmoisture, cell->openandforest->linres, cell->lowerz->lowerzone_mm}) {
			if(!std::isfinite(value))
				throw std::runtime_error("non-finite geometry or state for grid cell " + std::to_string(g + 1));
		}
	}

	std::error_code status_error;
	const auto status = std::filesystem::symlink_status(filename, status_error);
	if(status_error && status_error != std::errc::no_such_file_or_directory)
		throw std::runtime_error("cannot inspect " + filename + ": " + status_error.message());
	if(std::filesystem::exists(status) && !std::filesystem::is_regular_file(status))
		throw std::runtime_error("end-state destination is not a regular file: " + filename);

	const long long start = static_cast<long long>(gconfig->startxtime.getEpoch());
	const long long end = static_cast<long long>(gconfig->endxtime.getEpoch());
	const long long last = end - (end - start) % static_cast<long long>(gconfig->dt);
	const std::time_t last_time = static_cast<std::time_t>(last);
	std::tm last_utc;
	char last_date[32];
	if(static_cast<long long>(last_time) != last || !gmtime_r(&last_time, &last_utc) ||
	   std::strftime(last_date, sizeof(last_date), "%Y-%m-%d-%H", &last_utc) != 13)
		throw std::runtime_error("cannot format the last forcing time");

	string pattern = filename + ".tmp.XXXXXX";
	vector<char> temp(pattern.begin(), pattern.end());
	temp.push_back('\0');
	const int fd = mkstemp(temp.data());
	if(fd < 0) throw std::runtime_error("cannot create temporary file for " + filename + ": " + strerror(errno));
	const string temporary(temp.data());
	FILE *fp = fdopen(fd, "w");
	if(!fp) {
		const string message = strerror(errno);
		close(fd);
		std::remove(temporary.c_str());
		throw std::runtime_error("cannot open temporary file for " + filename + ": " + message);
	}
	const int precision = std::numeric_limits<double>::max_digits10;
	fprintf(fp, "last_forcing_date %s\ngrid_cells %zu\nsimple_routing %d\nrouting_storage_mm %.*g\n",
		last_date, n_gridcells, int(gconfig->simple_routing), precision, routing_end_storage_mm);
	fprintf(fp, "cell_index utm_east_m utm_north_m elevation_m area_m2 land_fraction lake_fraction "
		"reservoir_fraction snow_ice_mm snow_liquid_mm snow_cold_content_mm soil_moisture_mm "
		"upper_reservoir_mm lower_zone_mm\n");
	for(size_t g = 0; g < n_gridcells; g++) {
		const GridCell *cell = gc[g];
		fprintf(fp, "%zu", g + 1);
		for(double value : {cell->utmEast, cell->utmNorth, cell->elevation, cell->area,
			cell->landFraction, cell->lakeFraction, cell->reservoirFraction,
			cell->openandforest->ice, cell->openandforest->liquid, cell->openandforest->cold,
			cell->openandforest->soilmoisture, cell->openandforest->linres, cell->lowerz->lowerzone_mm})
			fprintf(fp, " %.*g", precision, value);
		fprintf(fp, "\n");
	}
	const bool write_failed = ferror(fp) || fflush(fp) != 0;
	const int close_result = fclose(fp);
	if(write_failed || close_result != 0) {
		std::remove(temporary.c_str());
		throw std::runtime_error("failed to write or close end-state file " + filename);
	}
	if(std::rename(temporary.c_str(), filename.c_str()) != 0) {
		const string message = strerror(errno);
		std::remove(temporary.c_str());
		throw std::runtime_error("cannot replace end-state file " + filename + ": " + message);
	}
	printf("Saved end state to %s\n", filename.c_str());
}
//------------------------------------------------------------------


//------------------------------------------------------------------
void Catchment::ReadOHBVSimulatedRunoff(string filename) {

	ifstream myfile;
	string line;
    string keyword;
    string str_value;
    Line line_obj;

	struct tm my_tm;
	char buf[15];
	string str_key;
	std::map<string, double>::iterator itr;

    my_tm.tm_hour  = 0;
  	my_tm.tm_min   = 0;

	myfile.open(filename.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The OHBV resultfile " << filename << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	getline(myfile, line);  // Scip first two lines with text 
	getline(myfile, line);

    while(!myfile.eof()){
        getline(myfile, line);
        // Line is not empty and doesn't start with # (hash/pound sign)
        if( line.length()  > 0 && ( line[0] != '#') ) {
            keyword     = line_obj.extractNextElementFromLine(&line);

			// Extract year,month,day 
			int year  = stoi( keyword.substr(0,4));
			int month = stoi( keyword.substr(4,2));
			int day   = stoi( keyword.substr(6,2));

            str_value   = line_obj.extractNextElementFromLine(&line);
			str_value   = line_obj.extractNextElementFromLine(&line);
			str_value   = line_obj.extractNextElementFromLine(&line);
			str_value   = line_obj.extractNextElementFromLine(&line);

  			my_tm.tm_year  = year - 1900;
  			my_tm.tm_mon   = month -1 ;
  			my_tm.tm_mday  = day;

			strftime(buf, 15, "%Y%m%d", &my_tm);

			str_key = string(buf);

			if( map_Qsim.count(string(buf)) > 0) { 
				// printf("The key exists - lets update it \n");
      			itr = map_Qsim.find(str_key);
				itr->second = stod(str_value);
      			//std::cout << "Updated map Contains:\n";  
				//cout << "Key => " << itr->first << ", Value => " << itr->second << endl;
			} else {
				// printf("Lets make a new pair and add it to map. \n");
				map_Qsim.insert(make_pair(str_key,       stod(str_value)  ));
				// printf("%s %.3f\n", str_key.c_str() ,    stod(str_value)  );
			}

		}
	}
	
	myfile.close();

};
//------------------------------------------------------------------


//------------------------------------------------------------------
// Simulate hydrological responce in each gridcell
void Catchment::Simulate(bool printdata) {

	struct tm my_tm;
	char buf[15];
	string str_key;
	std::map<string, double>::iterator itr;

	// Initiate to zero 
    for(size_t t = 0; t < gconfig->stps; ++t) {
    	avg_gc->t_prcp[t]              = 0.0;
		avg_gc->t_airt[t]              = 0.0;
    	avg_gc->t_rainfall[t]          = 0.0;
    	avg_gc->t_snowfall[t]          = 0.0;
		avg_gc->t_swe[t]               = 0.0;
		avg_gc->t_coldcont[t]          = 0.0;
		avg_gc->t_snowmelt[t]          = 0.0;
		avg_gc->t_rainmelt[t]          = 0.0;
    	avg_gc->t_et_act[t]            = 0.0;
		avg_gc->t_et_pot[t]            = 0.0;
    	avg_gc->t_sm[t]                = 0.0;
		avg_gc->t_coldcont[t]          = 0.0;
		avg_gc->t_runoff_mm[t]         = 0.0;
		avg_gc->t_runoff_m3s[t]        = 0.0;
		avg_gc->t_lz[t]                = 0.0;
		avg_gc->t_baseflow[t]          = 0.0;
		avg_gc->t_et_lake[t]           = 0.0;
		avg_gc->t_direct_runoff[t]     = 0.0;
		avg_gc->t_reservoir_runoff[t]  = 0.0;
        avg_gc->t_obs_runoff[t]        = 0.0;
        avg_gc->t_obs_runoff_Q50[t]    = 0.0;
        avg_gc->t_sim_runoff_Q50[t]    = 0.0;
        avg_gc->t_obs_runoff_Q20[t]    = 0.0;
        avg_gc->t_sim_runoff_Q20[t]    = 0.0;
		avg_gc->t_runoff_routing_mm[t] = 0.0;
	}

	
	for(size_t g = 0; g < this->n_gridcells; ++g) {
		gc[g]->simulate(metdata,  avg_gc);
	}

    my_tm.tm_hour  = 0;
  	my_tm.tm_min   = 0;

	double linres_routing = routing_start_storage_mm;

	// All catchment average fluxes are now in summed mm
	// We divide by number of gridcells to get catchment average, and then we divide by catchment area to get m3/s for relevant fluxes. 
    for(size_t t = 0; t < gconfig->stps; t++) {
    	avg_gc->t_prcp[t]             /= double(this->n_gridcells);
		avg_gc->t_airt[t]             /= double(this->n_gridcells);
    	avg_gc->t_rainfall[t]         /= double(this->n_gridcells);
    	avg_gc->t_snowfall[t]         /= double(this->n_gridcells);
		avg_gc->t_swe[t]              /= double(this->n_gridcells);
		avg_gc->t_coldcont[t]         /= double(this->n_gridcells);
		avg_gc->t_snowmelt[t]         /= double(this->n_gridcells);
		avg_gc->t_rainmelt[t]         /= double(this->n_gridcells);
    	avg_gc->t_et_act[t]           /= double(this->n_gridcells);
		avg_gc->t_et_pot[t]           /= double(this->n_gridcells);
    	avg_gc->t_sm[t]               /= double(this->n_gridcells);
		avg_gc->t_coldcont[t]         /= double(this->n_gridcells);
		avg_gc->t_runoff_mm[t]        /= double(this->n_gridcells);
        avg_gc->t_direct_runoff[t]    /= double(this->n_gridcells);
        avg_gc->t_lz[t]               /= double(this->n_gridcells);
        avg_gc->t_baseflow[t]         /= double(this->n_gridcells);

		// BVM, 22 Jan 2026, we use the cell area fraction and calulate m3s inside cell and sum it. 
		// We dont need the line below. 
		// avg_gc->t_runoff_m3s[t]       = avg_gc->t_runoff_mm[t]*this->param->catchment_area*1000/gconfig->dt;
		avg_gc->t_reservoir_runoff[t] /= double(this->n_gridcells);

		// Rout the sum of runoff through a linear reservoir. 
		// The linear reservoir uses mm as units. 
		// We therefore scale the Q[m3/s] by the catchment area and dt to get mm.
		// The outflow from the linear reservoir is then converted back to m3/s.
		if(gconfig->simple_routing) {

			// Add incoming runoff for the whole catchment
			double catchment_runoff_mm = avg_gc->t_runoff_m3s[t] * gconfig->dt /(this->param->catchment_area * 1000); // mm

			linres_routing += catchment_runoff_mm;  // AVerage inflow from upstream catchments in mm

			// We assume a linear reservoir for routing of upstream inflow + local runoff
			double routing_outflow_mm = (linres_routing * param->linres_K_routing->value);

			linres_routing -= routing_outflow_mm;
			double routing_outflow_m3s = routing_outflow_mm * this->param->catchment_area * 1000 / gconfig->dt;	
			avg_gc->t_runoff_routing_mm[t] = routing_outflow_mm;
			avg_gc->t_runoff_m3s[t]        = routing_outflow_m3s;
			avg_gc->t_runoff_m3s[t]        = avg_gc->t_runoff_m3s[t];

		} else {
			avg_gc->t_runoff_routing_mm[t] = avg_gc->t_runoff_m3s[t] * gconfig->dt /(this->param->catchment_area * 1000); // mm
		}

  		my_tm.tm_year  = int(metdata->year[t]) - 1900;
  		my_tm.tm_mon   = int(metdata->month[t]) - 1;
  		my_tm.tm_mday  = int(metdata->day[t]);
		my_tm.tm_hour  = int(metdata->hour[t]);

		strftime(buf, 15, "%Y%m%d%H", &my_tm);
		str_key = string(buf);

		if(printdata) {
			printf("%s %lu %.4f\n", str_key.c_str(), t, avg_gc->t_runoff_m3s[t]);
		}

		if( map_Qsim.count(string(buf)) > 0) { 
      		itr = map_Qsim.find(str_key);
      		itr->second = avg_gc->t_runoff_m3s[t];
		} else {
			map_Qsim.insert(make_pair(str_key, avg_gc->t_runoff_m3s[t]  ));
		}
    }
	routing_end_storage_mm = linres_routing;
	this->n_simulation_runs += 1;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
void Catchment::ReadObservedRunoff(string filename) {

	if(gconfig->verbose) {
		printf("Trying to read the observed streamflowfile   %s \n", filename.c_str() );
	};  
	
	this->obs_runoff = new TimeSeries(filename, gconfig->dt);

	this->allocated_TimeSeries = true;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
void Catchment::WriteStreamflowdata(string outfilename,  string str_startdate, string str_enddate ) {

   	Xtime startdate;
	Xtime enddate;
	Xtime tmpdate;

	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);

	char buf[11];

    FILE *fp;
    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str()  );
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	// printf("Writing file:  %s\n",  outfilename.c_str() );
	fprintf(fp, "Date obs_m3s sim_m3s\n");

	while( tmpdate.getEpoch()  <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);
		double sim = this->map_Qsim[string(buf)];
		double obs = this->obs_runoff->map_data[string(buf)];
		fprintf(fp, "%s %.4f %.4f\n", buf, obs, sim);
		tmpdate.changeDate(gconfig->dt);
	}

	fclose(fp);

}
//------------------------------------------------------------------



//------------------------------------------------------------------
double Catchment::FindObsQpercentile(string str_startdate, string str_enddate, double percentile) {

   	Xtime startdate;
	Xtime enddate;
	Xtime tmpdate;

	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);
	vector<double> obsdata;
	char buf[15];

	while( tmpdate.getEpoch()  <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);

		string str_buf = string(buf);
		if (this->obs_runoff->map_data.find(str_buf) == this->obs_runoff->map_data.end()) {
			printf("ERROR: something wrong with key in map: obs_runoff->map_data \n");
			printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE);
		}

		double obs = this->obs_runoff->map_data[string(buf)];
		if(obs >= -0.0000001) {
			obsdata.push_back(obs);
		} else {
			if(gconfig->verbose) { 
				printf("Warning: We found negative values in observed streamflow data \n");
				printf("obs = %.4f\n", obs);
			}
		}
		tmpdate.changeDate(gconfig->dt);
	}
  	
	// Sort from smallest to largest
    sort(obsdata.begin(), obsdata.end());

	size_t stp = size_t ( percentile/100.0 * obsdata.size() );
	this->q_percentile = obsdata[stp];
	this->q_obs_max    = obsdata[obsdata.size()-1];
	this->q_obs_min    = obsdata[0];


	if(gconfig->verbose) { 
		printf("FindObsQpercentile   percentile = %.5f\n", percentile);
		printf("obsdata.size()= %lu   stp= %lu    q_percentile = %.3f   q_obs_max = %.3f   q_obs_min = %.3f\n",
			obsdata.size() , stp, this->q_percentile, this->q_obs_max, this->q_obs_min);
	}

	return this->q_percentile;
}
//------------------------------------------------------------------
void Catchment::PrepareObjectiveFunctions(string str_startdate, string str_enddate) {

   	Xtime startdate;
	Xtime enddate;
	Xtime tmpdate;

	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);

	char buf[15];
	calib_stps      = 0;
	size_t check_steps = 0;

	// If we have less than two years of data we give a warning. 
	if(gconfig->stps < (2*365+2)){
		printf("WARNING: Number of timesteps is less than two years - too few steps!?\n");
		printf("WARNING: gconfig->stps = %lu \n", gconfig->stps);
		printf("WARNING: Please check CALC_OBJECTIVE_FUNCTIONS\n");
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
	}

	while( tmpdate.getEpoch()  <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);

		// We should check wether the key exists , but it is time consuming. 
		string str_buf = string(buf);
		// We only do this for the first five timesteps , and it can be scipped later 
		if(check_steps < 5) {
			if(this->map_Qsim.find(str_buf) == this->map_Qsim.end()) {
				printf("ERROR: something wrong with key in map:  this->map_Qsim \n");
				printf("buf= %s\n", buf);
				printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}

			if (this->obs_runoff->map_data.find(str_buf) == this->obs_runoff->map_data.end()) {
				printf("ERROR: something wrong with key in map: obs_runoff->map_data \n");
				printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}
		}
		check_steps++;
		tmpdate.changeDate(gconfig->dt);
	}

};
//------------------------------------------------------------------
// We calculate only the choosen objective criteria. 
// Need for speed
// We filter out the data we need and then calculate only the selected objective function. 
double Catchment::CalcOneObjectiveFunction(string str_startdate, string str_enddate) {

	if(gconfig->verbose) {
		printf("In function CalcOneObjectiveFunctions( %s, %s)  Obj criteria: %s  \n", 
		str_startdate.c_str(),  str_enddate.c_str(),   EnumToString(gconfig->enum_objective_criteria)    );
	}

   	Xtime startdate;
	Xtime enddate;
	Xtime tmpdate;

	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);

    vector<double> simdata;
	vector<double> obsdata;

	char buf[15];

	size_t stps_Q50       = 0;
	size_t stps_Q20       = 0;
	double stdev_sim      = 0.0;
	double stdev_obs      = 0.0;

	double stdev_sim_Q50  = 0.0;
	double stdev_obs_Q50  = 0.0;
	double stdev_sim_Q20  = 0.0;
	double stdev_obs_Q20  = 0.0;

	double sim_avg_Q50    = 0.0;
	double obs_avg_Q50    = 0.0;
	double sim_avg_Q20    = 0.0;
	double obs_avg_Q20    = 0.0;

	this->mae       = 0.0;
	this->mae_Q50   = 0.0;
	this->mae_Q20   = 0.0;

	sim_avg         = 0.0;
	obs_avg         = 0.0;
	calib_stps      = 0;

	while( tmpdate.getEpoch()  <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);

		string str_buf = string(buf);
		double sim = this->map_Qsim[string(buf)];
		double obs = this->obs_runoff->map_data[string(buf)];

		if(obs >= -0.0000001) {
			sim_avg += sim;
			obs_avg += obs;
			this->help_gc->t_obs_runoff[calib_stps] = obs;
			this->help_gc->t_runoff_m3s[calib_stps]     = sim;
			this->mae       += fabs(sim-obs);

			if(obs > this->obs_runoff->Q50) { 
				this->help_gc->t_obs_runoff_Q50[stps_Q50] = obs;
				this->help_gc->t_sim_runoff_Q50[stps_Q50] = sim;
				sim_avg_Q50    += sim;
				obs_avg_Q50    += obs;
				this->mae_Q50  += fabs(sim-obs);
				stps_Q50++;
			}

			if(obs > this->obs_runoff->Q20) { 
				this->help_gc->t_obs_runoff_Q20[stps_Q20] = obs;
				this->help_gc->t_sim_runoff_Q20[stps_Q20] = sim;
				sim_avg_Q20    += sim;
				obs_avg_Q20    += obs;
				this->mae_Q20  += fabs(sim-obs);
				stps_Q20++;
			}

    		simdata.push_back(sim);
			obsdata.push_back(obs);
			calib_stps++;
		} else {
			if(gconfig->verbose) { 
				printf("Warning: We found negative values in observed streamflow data \n");
				printf("obs = %.4f\n", obs);
			}
		}
		tmpdate.changeDate(gconfig->dt);
	}

	sim_avg /= double(calib_stps);
	obs_avg /= double(calib_stps);

	stdev_sim            = CalcSTDEV( this->help_gc->t_runoff_m3s, calib_stps);
	stdev_obs            = CalcSTDEV( this->help_gc->t_obs_runoff , calib_stps);


	this->mae       /= double(calib_stps);
	this->mae_Q50   /= double(stps_Q50);
	this->mae_Q20   /= double(stps_Q20);

	sim_avg_Q50    /= double(stps_Q50);
	obs_avg_Q50    /= double(stps_Q50);

	sim_avg_Q20    /= double(stps_Q20);
	obs_avg_Q20    /= double(stps_Q20);

    switch (gconfig->enum_objective_criteria) {

		case NSE:
			this->nse = CalcNSE(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
			return this->nse;

		case PEARSON:
			this->pearson_correl = CalcCorrel(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
		    return this->pearson_correl; 


		case KGE:
			this->pearson_correl = CalcCorrel(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
			// Klinge-Gupta-Efficiency
			this->kge          = KGEFromParts(this->pearson_correl, stdev_sim, stdev_obs, sim_avg, obs_avg);
			return this->kge;

		case MAE:
			return -999.0; // MAE is not used as objective function

		case PEARSON_Q50:
			this->pearson_correl_Q50= CalcCorrel(this->help_gc->t_obs_runoff_Q50, this->help_gc->t_sim_runoff_Q50, stps_Q50);
			return this->pearson_correl_Q50;

		case NSE_Q50:
			this->nse_Q50 = CalcNSE(this->help_gc->t_obs_runoff_Q50, this->help_gc->t_sim_runoff_Q50, stps_Q50);
			return this->nse_Q50;

		case KGE_Q50:
			this->pearson_correl_Q50  = CalcCorrel(this->help_gc->t_obs_runoff_Q50 , this->help_gc->t_sim_runoff_Q50, stps_Q50);
			stdev_sim_Q50             = CalcSTDEV( this->help_gc->t_sim_runoff_Q50, stps_Q50);
			stdev_obs_Q50      		  = CalcSTDEV( this->help_gc->t_obs_runoff_Q50, stps_Q50);
			this->kge_Q50      = KGEFromParts(this->pearson_correl_Q50, stdev_sim_Q50, stdev_obs_Q50, sim_avg_Q50, obs_avg_Q50);
			return this->kge_Q50;

		case MAE_Q50:
			return -999.0; // MAE is not used as objective function

		case PEARSON_Q20:
			this->pearson_correl_Q20 = CalcCorrel(this->help_gc->t_obs_runoff_Q20 , this->help_gc->t_sim_runoff_Q20, stps_Q20);
			return this->pearson_correl_Q20;

		case NSE_Q20:
			this->nse_Q20 = CalcNSE(this->help_gc->t_obs_runoff_Q20, this->help_gc->t_sim_runoff_Q20, stps_Q20);
			return this->nse_Q20;

		case KGE_Q20:
			this->pearson_correl_Q20  = CalcCorrel(this->help_gc->t_obs_runoff_Q20 , this->help_gc->t_sim_runoff_Q20, stps_Q20);
			stdev_sim_Q20             = CalcSTDEV( this->help_gc->t_sim_runoff_Q20, stps_Q20);
			stdev_obs_Q20      		  = CalcSTDEV( this->help_gc->t_obs_runoff_Q20, stps_Q20);
			this->kge_Q20      = KGEFromParts(this->pearson_correl_Q20, stdev_sim_Q20, stdev_obs_Q20, sim_avg_Q20, obs_avg_Q20);
			return this->kge_Q20;

		case MAE_Q20:
			return -999.0; // MAE is not used as objective function
		case PER_NSE:
			this->per_nse = CalcPER_NSE(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
			return this->per_nse;

		case RHR:
			this->per_nse = CalcPER_NSE(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
			return this->rhr;

		case DTW:
			this->dtw = CalcDTW(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
			return this->dtw;

		case DTWZ:
			this->dtwz = CalcDTWZ(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps, obs_avg, stdev_obs, sim_avg, stdev_sim);
			return this->dtwz;

		case DTW01:
			this->dtw01 = CalcDTW01(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps, this->q_obs_max, this->q_obs_min);
			return this->dtw01;

    }

	return -999.0; // Should not reach here
}
//------------------------------------------------------------------
// Date key (YYYYMMDDHH) of each model timestep, built exactly as in Simulate() so it matches the keys of map_Qsim.
vector<string> Catchment::MakeDateKeys() {

	struct tm my_tm;
	memset(&my_tm, 0, sizeof(my_tm));
	char buf[15];
	vector<string> keys(gconfig->stps);

	for(size_t t = 0; t < gconfig->stps; t++) {
		my_tm.tm_year = int(metdata->year[t]) - 1900;
		my_tm.tm_mon  = int(metdata->month[t]) - 1;
		my_tm.tm_mday = int(metdata->day[t]);
		my_tm.tm_hour = int(metdata->hour[t]);
		strftime(buf, 15, "%Y%m%d%H", &my_tm);
		keys[t] = string(buf);
	}
	return keys;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
// Gradient of the selected objective with respect to the simulated streamflow Qsim[t] [m3/s], closed form.
// This is the first step of an adjoint calculation: the model adjoint is started from this vector.
// All objectives are maximised, so a positive gradient means that more simulated streamflow at t improves the objective.
bool Catchment::CalcObjectiveGradient(string str_startdate, string str_enddate, vector<double> &grad, double *value) {

	grad.assign(gconfig->stps, 0.0);
	if(value) *value = -999.0;

	const ENUM_OBJECTIVE_CRITERIA crit = gconfig->enum_objective_criteria;
	switch(crit) {
		// Not differentiable by construction: MAE has a kink at zero error, RHR is a hit count, DTW chooses a warping path.
		case MAE: case MAE_Q50: case MAE_Q20: case RHR: case DTW: case DTWZ: case DTW01:
			return false;
		default:
			break;
	}

	vector<string> keys = MakeDateKeys();
	unordered_map<string, size_t> key2t;
	key2t.reserve(keys.size() * 2);
	for(size_t t = 0; t < keys.size(); t++) key2t[keys[t]] = t;

	Xtime startdate, enddate, tmpdate;
	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);

	// Same selection of timesteps as in CalcOneObjectiveFunction
	vector<double> o_all, s_all, o50, s50, o20, s20;
	vector<size_t> t_all, t50, t20;
	char buf[15];

	while( tmpdate.getEpoch() <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);
		string key = string(buf);
		double sim = this->map_Qsim[key];
		double obs = this->obs_runoff->map_data[key];

		if(obs >= -0.0000001) {
			auto it = key2t.find(key);
			if(it == key2t.end()) {
				printf("ERROR: date key %s was not found among the model timesteps\n", key.c_str());
				printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}
			o_all.push_back(obs);  s_all.push_back(sim);  t_all.push_back(it->second);
			if(obs > this->obs_runoff->Q50) { o50.push_back(obs); s50.push_back(sim); t50.push_back(it->second); }
			if(obs > this->obs_runoff->Q20) { o20.push_back(obs); s20.push_back(sim); t20.push_back(it->second); }
		}
		tmpdate.changeDate(gconfig->dt);
	}

	const vector<double> *O = &o_all, *S = &s_all;
	const vector<size_t> *T = &t_all;
	if(crit == PEARSON_Q50 || crit == NSE_Q50 || crit == KGE_Q50) { O = &o50; S = &s50; T = &t50; }
	if(crit == PEARSON_Q20 || crit == NSE_Q20 || crit == KGE_Q20) { O = &o20; S = &s20; T = &t20; }

	const size_t n = O->size();
	vector<double> g(n, 0.0);
	double v = -999.0;

	switch(crit) {
		case NSE: case NSE_Q50: case NSE_Q20:
			v = NSEWithGrad(O->data(), S->data(), n, g.data());
			break;
		case PEARSON: case PEARSON_Q50: case PEARSON_Q20:
			v = CorrelWithGrad(O->data(), S->data(), n, g.data());
			break;
		case KGE: case KGE_Q50: case KGE_Q20:
			v = KGEWithGrad(O->data(), S->data(), n, g.data());
			break;
		case PER_NSE: {
			// PER_NSE = 1 - sum(e^2)/sum((obs-mean)^2), e = CalcPER_error(sim, obs) is a dead band hinge in sim.
			// d(e^2)/dsim = 2 e (de/dsim) and de/dsim is 1 wherever e is not 0, so the gradient is -2 e / sum((obs-mean)^2).
			// e^2 has a continuous first derivative at the band edges (e = 0 there), so no smoothing is needed.
			double mean_obs = 0.0;
			for(size_t i = 0; i < n; i++) mean_obs += (*O)[i];
			mean_obs /= double(n);
			double top = 0.0, bottom = 0.0;
			vector<double> e(n);
			for(size_t i = 0; i < n; i++) {
				e[i]    = CalcPER_error((*S)[i], (*O)[i]);
				top    += e[i] * e[i];
				bottom += ((*O)[i] - mean_obs) * ((*O)[i] - mean_obs);
			}
			double den = SafeDenominator(bottom);
			for(size_t i = 0; i < n; i++) g[i] = -2.0 * e[i] / den;
			v = 1.0 - top / den;
			break;
		}
		default:
			return false;
	}

	for(size_t i = 0; i < n; i++) grad[(*T)[i]] = g[i];
	if(value) *value = v;
	return true;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
// Compares the analytic objective gradient with central finite differences of CalcOneObjectiveFunction.
// The simulated streamflow in map_Qsim is perturbed one timestep at a time and restored afterwards.
void Catchment::CheckObjectiveGradient(string str_startdate, string str_enddate, size_t n_samples) {

	const ENUM_OBJECTIVE_CRITERIA saved_crit = gconfig->enum_objective_criteria;
	const ENUM_OBJECTIVE_CRITERIA list[] = { PEARSON, NSE, KGE, PEARSON_Q50, NSE_Q50, KGE_Q50, PEARSON_Q20, NSE_Q20, KGE_Q20, PER_NSE };
	vector<string> keys = MakeDateKeys();

	printf("\nCHECK_OBJECTIVE_GRADIENT  period %s - %s, %lu timesteps tested per criterion\n", str_startdate.c_str(), str_enddate.c_str(), n_samples);
	printf("%-12s %12s %12s %9s %12s %12s %12s\n", "criterion", "value", "|value-diff|", "nonzero", "max|grad|", "max abs err", "max rel err");

	for(const ENUM_OBJECTIVE_CRITERIA crit : list) {
		gconfig->enum_objective_criteria = crit;
		CalcOneObjectiveFunction(str_startdate, str_enddate);
		double v0 = GetObjectiveValue();

		vector<double> grad;
		double vg = 0.0;
		if(!CalcObjectiveGradient(str_startdate, str_enddate, grad, &vg)) {
			printf("%-12s has no gradient\n", EnumToString(crit));
			continue;
		}

		// Test timesteps: evenly spaced among the steps with a non-zero gradient, plus the three largest gradients.
		vector<size_t> nz;
		for(size_t t = 0; t < grad.size(); t++) if(grad[t] != 0.0) nz.push_back(t);
		vector<size_t> test;
		if(!nz.empty() && n_samples > 0) {
			for(size_t k = 0; k < n_samples; k++) test.push_back(nz[(k * nz.size()) / n_samples]);
			vector<size_t> order = nz;
			size_t top = std::min<size_t>(3, order.size());
			std::partial_sort(order.begin(), order.begin() + top, order.end(), [&](size_t a, size_t b) { return fabs(grad[a]) > fabs(grad[b]); });
			for(size_t k = 0; k < top; k++) test.push_back(order[k]);
		}

		double max_g = 0.0, max_err = 0.0;
		for(size_t t : test) {
			double q0 = this->map_Qsim[keys[t]];
			double h  = 1e-3 * std::max(1.0, fabs(q0));
			this->map_Qsim[keys[t]] = q0 + h;
			CalcOneObjectiveFunction(str_startdate, str_enddate);
			double fp = GetObjectiveValue();
			this->map_Qsim[keys[t]] = q0 - h;
			CalcOneObjectiveFunction(str_startdate, str_enddate);
			double fm = GetObjectiveValue();
			this->map_Qsim[keys[t]] = q0;
			double fd = (fp - fm) / (2.0 * h);
			max_err = std::max(max_err, fabs(fd - grad[t]));
			max_g   = std::max(max_g, fabs(grad[t]));
		}
		printf("%-12s %12.6f %12.2e %9lu %12.4e %12.4e %12.2e\n", EnumToString(crit), v0, fabs(v0 - vg), nz.size(), max_g, max_err, max_g > 0.0 ? max_err / max_g : 0.0);
	}

	// Restore the state of the objective values for the configured criterion.
	gconfig->enum_objective_criteria = saved_crit;
	CalcOneObjectiveFunction(str_startdate, str_enddate);
	printf("\n");
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::CalcObjectiveFunctions( string str_startdate, string str_enddate ) {

   	Xtime startdate;
	Xtime enddate;
	Xtime tmpdate;

	if(gconfig->verbose) { 
		printf("In function CalcObjectiveFunctions( %s, %s)  Obj criteria: %s  \n", 
		str_startdate.c_str(),  str_enddate.c_str(),   EnumToString(gconfig->enum_objective_criteria)    );
	}

	startdate.setDate(str_startdate);
	tmpdate.setDate(str_startdate);
	enddate.setDate(str_enddate);

    vector<double> simdata;
	vector<double> obsdata;

	char buf[15];

	size_t stps_Q50       = 0;
	size_t stps_Q20       = 0;
	double stdev_sim      = 0.0;
	double stdev_obs      = 0.0;

	double stdev_sim_Q50  = 0.0;
	double stdev_obs_Q50  = 0.0;
	double stdev_sim_Q20  = 0.0;
	double stdev_obs_Q20  = 0.0;

	double sim_avg_Q50    = 0.0;
	double obs_avg_Q50    = 0.0;
	double sim_avg_Q20    = 0.0;
	double obs_avg_Q20    = 0.0;

	this->mae       = 0.0;
	this->mae_Q50   = 0.0;
	this->mae_Q20   = 0.0;

	sim_avg         = 0.0;
	obs_avg         = 0.0;
	calib_stps      = 0;

	while( tmpdate.getEpoch()  <= enddate.getEpoch() ) {
		tmpdate.getDateString(buf);

		// We should check wether the key exists , but it is time consuming. 
		// We do it for debugging purposes 
		string str_buf = string(buf);

		double sim = this->map_Qsim[string(buf)];
		double obs = this->obs_runoff->map_data[string(buf)];

		if(obs >= -0.0000001) {
			sim_avg += sim;
			obs_avg += obs;
			this->help_gc->t_obs_runoff[calib_stps] = obs;
			this->help_gc->t_runoff_m3s[calib_stps]     = sim;
			this->mae       += fabs(sim-obs);

			if(obs > this->obs_runoff->Q50) { 
				this->help_gc->t_obs_runoff_Q50[stps_Q50] = obs;
				this->help_gc->t_sim_runoff_Q50[stps_Q50] = sim;
				sim_avg_Q50    += sim;
				obs_avg_Q50    += obs;
				this->mae_Q50  += fabs(sim-obs);
				stps_Q50++;
			}

			if(obs > this->obs_runoff->Q20) { 
				this->help_gc->t_obs_runoff_Q20[stps_Q20] = obs;
				this->help_gc->t_sim_runoff_Q20[stps_Q20] = sim;
				sim_avg_Q20    += sim;
				obs_avg_Q20    += obs;
				this->mae_Q20  += fabs(sim-obs);
				stps_Q20++;
			}

    		simdata.push_back(sim);
			obsdata.push_back(obs);
			calib_stps++;
		} else {
			if(gconfig->verbose) { 
				printf("Warning: We found negative values in observed streamflow data \n");
				printf("obs = %.4f\n", obs);
			}
		}
		tmpdate.changeDate(gconfig->dt);
	}

	sim_avg /= double(calib_stps);
	obs_avg /= double(calib_stps);

	this->mae       /= double(calib_stps);
	this->mae_Q50   /= double(stps_Q50);
	this->mae_Q20   /= double(stps_Q20);

	sim_avg_Q50    /= double(stps_Q50);
	obs_avg_Q50    /= double(stps_Q50);

	sim_avg_Q20    /= double(stps_Q20);
	obs_avg_Q20    /= double(stps_Q20);

	this->pearson_correl      = CalcCorrel(this->help_gc->t_obs_runoff ,     this->help_gc->t_runoff_m3s, calib_stps);
	this->pearson_correl_Q50  = CalcCorrel(this->help_gc->t_obs_runoff_Q50 , this->help_gc->t_sim_runoff_Q50, stps_Q50);
	this->pearson_correl_Q20  = CalcCorrel(this->help_gc->t_obs_runoff_Q20 , this->help_gc->t_sim_runoff_Q20, stps_Q20);

	this->nse                 = CalcNSE(this->help_gc->t_obs_runoff ,        this->help_gc->t_runoff_m3s, calib_stps);
	this->nse_Q50             = CalcNSE(this->help_gc->t_obs_runoff_Q50 ,    this->help_gc->t_sim_runoff_Q50, stps_Q50);
	this->nse_Q20             = CalcNSE(this->help_gc->t_obs_runoff_Q20 ,    this->help_gc->t_sim_runoff_Q20, stps_Q20);

	stdev_sim                 = CalcSTDEV( this->help_gc->t_runoff_m3s, calib_stps);
	stdev_obs                 = CalcSTDEV( this->help_gc->t_obs_runoff , calib_stps);
	stdev_sim_Q50             = CalcSTDEV( this->help_gc->t_sim_runoff_Q50, stps_Q50);
	stdev_obs_Q50      		  = CalcSTDEV( this->help_gc->t_obs_runoff_Q50, stps_Q50);

	stdev_sim_Q20             = CalcSTDEV( this->help_gc->t_sim_runoff_Q20, stps_Q20);
	stdev_obs_Q20      		  = CalcSTDEV( this->help_gc->t_obs_runoff_Q20, stps_Q20);

	// Klinge-Gupta-Efficiency
	this->kge          = KGEFromParts(this->pearson_correl,     stdev_sim,     stdev_obs,     sim_avg,     obs_avg);
	this->kge_Q50      = KGEFromParts(this->pearson_correl_Q50, stdev_sim_Q50, stdev_obs_Q50, sim_avg_Q50, obs_avg_Q50);
	this->kge_Q20      = KGEFromParts(this->pearson_correl_Q20, stdev_sim_Q20, stdev_obs_Q20, sim_avg_Q20, obs_avg_Q20);

	this->per_nse = CalcPER_NSE(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
	this->dtw     = CalcDTW(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps);
	this->dtwz	  = CalcDTWZ(this->help_gc->t_obs_runoff, this->help_gc->t_runoff_m3s, calib_stps, obs_avg, stdev_obs, sim_avg, stdev_sim);

	//this->dtw01   = CalcDTW01(this->help_gc->t_obs_runoff, this->help_gc->t_runoff, calib_stps, this->q_obs_max, this->q_obs_min);
	this->dtw01   = this->dtw / (this->q_obs_max - this->q_obs_min);
	

}
//------------------------------------------------------------------
// Calculate the PER error. This assumes upper and lower uncertainty bounds on the observations

double Catchment::CalcPER_error(double qsim, double qobs) {

	double error = -9.9;
	double q_upper = qobs;
	double q_lower = qobs;

	//printf("CalcPER_error()\n");
	//printf("qsim= %.3f  qobs= %.3f\n", qsim, qobs);
	//printf("q_percentile= %.3f   q_obs_max= %.3f \n", this->q_percentile, this->q_obs_max );


	if(qobs < q_percentile) { 

		// Case A:     qsim < q_percentile & qobs < q_percentile, this means very dry conditions.
		if(qsim < q_percentile) { 
			error = 0.0;
		}

		// Case B: 
		if(qsim >= q_percentile) { 
			error = qsim - q_percentile;
		}
	} else {     // qobs >= q_percentile 

		// We must find upper and lower bound
		min_uncertainty = 0.2;  // At lower values 
		max_uncertainty = 0.3;  // At higher values 

		// We calculate the uncertainty scaling as Y=aX+b , should be a number between 0.7 and 0.8. 
		double a = (max_uncertainty - min_uncertainty)/( q_percentile - q_obs_max );

		// We select the point q_percentil , (1- min_uncertainty)
		double x1 = q_percentile;
		double y1 = 1 - min_uncertainty;
		double b = y1 - a*x1;
		q_lower = qobs * (a*qobs + b);

		if(q_lower < q_percentile) { 
			q_lower = q_percentile;
		}

		// Now we find the upper bound
		a = (max_uncertainty - min_uncertainty)/( q_obs_max - q_percentile);
		x1 = q_percentile;
		y1 = 1 + min_uncertainty;
		b = y1 - a*x1;
		q_upper = qobs * (a*qobs + b);

		// now we check where the Qsim is compared to the upper and lower bounds
		if( qsim >= q_lower && qsim <= q_upper) {
			error = 0.0;
		}

		if( qsim > q_upper) {
			error = qsim - q_upper;
		}

		if( qsim < q_lower) {
			error = qsim - q_lower;
		}

	}
	
	//printf("%.4f %.4f ", qsim, qobs);
	//printf("%.4f %.4f ", q_percentile, q_obs_max);
	//printf("%.4f %.4f %.4f\n", q_upper , q_lower, error);

	return error;

};
//-----------------------------------------------------------------------------------
// Calculate the DYnamic Time Warping (DTW) distance between two time series
// We scale by number of timesteps so it has similarities to MAE. 
// We could also scaled the DTW_distance to the (max-min) of observed streamflow
// in this way we would always get a number between 0 and 1. 
// In this way we can compare the performance between catchments

// If we do 1 - (dtw_distance / (stps*(max_obs - min_obs))) we get a measure similar to NSE.

double Catchment::CalcDTW(double *obs, double *sim, size_t n) {
	
	std::vector<double> X;
	std::vector<double> Y;

	for (size_t t = 0; t < n; ++t) {
		X.push_back(obs[t]);
		Y.push_back(sim[t]);
	}

	size_t k = X.size();
	size_t m = Y.size();

	std::vector<std::vector<double>> dtw_mtx(k + 1, std::vector<double>(m + 1, std::numeric_limits<double>::infinity()));
	dtw_mtx[0][0] = 0.0;
	for (size_t i = 1; i <= k; ++i) {
		for (size_t j = 1; j <= m; ++j) {
			double cost = std::abs(X[i - 1] - Y[j - 1]);
			dtw_mtx[i][j] = cost + std::min({dtw_mtx[i - 1][j],    // insertion
										 dtw_mtx[i][j - 1],    // deletion
										 dtw_mtx[i - 1][j - 1] // match 
										});
		}
	}

	// cout << "DTW distance: " << dtw_mtx[k][m] << endl;
	return dtw_mtx[k][m]/((double)(n));
}
//-----------------------------------------------------------------------------------
// Here we calculate DTW scaled to (max_obs - min_obs)
double Catchment::CalcDTW01(double *obs, double *sim, size_t n, double max_obs, double min_obs) {
	return CalcDTW(obs, sim, n)/(max_obs - min_obs);
}
//-----------------------------------------------------------------------------------
// Here we calculate DTW with z-normalized data
double Catchment::CalcDTWZ(double *obs, double *sim, size_t n, double mean_obs, double stdv_obs, double mean_sim, double stdv_sim) {

	std::vector<double> mX;
	std::vector<double> mY;

	for (size_t t = 0; t < n; ++t) {
		mX.push_back((obs[t]-mean_obs) / stdv_obs);
		mY.push_back((sim[t]-mean_sim) / stdv_sim);
	}
	
	if (mX.size() != mY.size() || mX.empty()) {
		return 99999999.0;
	}

	this->dtwz = CalcDTW(mX.data(), mY.data(), mX.size());
	return this->dtwz;
}
//-----------------------------------------------------------------------------------
// Calculation of the Probable Error Rate Nash Sutcliffe Efficiency  (PER-NSE)
double Catchment::CalcPER_NSE(double *obs, double *sim, size_t n) {

	double mean_obs  = 0.0;
	double top       = 0.0;
	double bottom    = 0.0;
	double error;

	size_t rhr_stps = 0; 

	for (size_t t = 0; t < n; t++) {
		mean_obs += obs[t];
	}
	mean_obs /= double(n);

	//-------------------------------------------------------------------------------------------
	// TESTING 
	// Setting fake data to test algorithm 
    //obs[0] = 0.01;    sim[0] = 0.01;
	//obs[1] = 0.02;    sim[1] = 5.01;
	//obs[2] = 65.02;   sim[2] = 5.01;
	//obs[3] = 65.02;   sim[3] = 63.01;
	//obs[4] = 15.02;   sim[4] = 63.01;
	
	// Testdata - we convert string into double arrays and set it into the sim/obs data 
	//string str_sim="0.00	0.05	0.16	0.19	0.2	   0.215	0.218	0.30	0.33	0.36	0.39";
	//string str_obs="0.00	0.00	0.00	0.01	0.01	0.01	0.02	0.03	0.05	0.11	0.19";
    //string value;
    //Line line_obj;
	//size_t nr_cols = line_obj.calcNrCols(&str_sim);
	//for (size_t t = 0; t < nr_cols; t++) {
	//	value = line_obj.extractNextElementFromLine(&str_sim);
	//	sim[t] = stod(value);
	//	value  = line_obj.extractNextElementFromLine(&str_obs);
	//	obs[t] = stod(value);
	//}
	//-------------------------------------------------------------------------------------------

	for (size_t t = 0; t < n; t++) {
		error = CalcPER_error(sim[t] , obs[t]);

		// Relative Hit Rate (RHR)
		if(abs(error) < 0.000001) {
			rhr_stps++;
		}

		top    += (error * error);
		bottom +=  ((obs[t] - mean_obs)*(obs[t] - mean_obs));
	}

	this->rhr = double(rhr_stps) / double(n);

	double per_nse = 1.0 - (top/SafeDenominator(bottom));

	return per_nse;
};
//-----------------------------------------------------------------------------------
void Catchment::PrintObjectiveFunctions() {
	printf("Pearson correl    = %.4f\n", this->pearson_correl);
	printf("nse               = %.4f\n", this->nse);
	printf("kge               = %.4f\n", this->kge);
	printf("mae               = %.4f\n", this->mae);

	printf("Pearson correlQ50 = %.4f\n", this->pearson_correl_Q50);
	printf("nse_Q50           = %.4f\n", this->nse_Q50);
	printf("kge_Q50           = %.4f\n", this->kge_Q50);
	printf("mae_Q50           = %.4f\n", this->mae_Q50);

	printf("Pearson correlQ20 = %.4f\n", this->pearson_correl_Q20);
	printf("nse_Q20           = %.4f\n", this->nse_Q20);
	printf("kge_Q20           = %.4f\n", this->kge_Q20);
	printf("mae_Q20           = %.4f\n", this->mae_Q20);
	printf("PER_NSE           = %.4f\n", this->per_nse);
	printf("RHR               = %.4f\n", this->rhr);
	printf("DTW               = %.4f\n", this->dtw);
	printf("DTWZ              = %.4f\n", this->dtwz);
	printf("DTW01             = %.4f\n", this->dtw01);
	

};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::SaveParameters(BNN::Matrix *calib_results, size_t e) {

	size_t col = 0; 

	for(size_t  i = 0; i < param->paramlist.size(); i++) {
		calib_results->data[e][col] = param->paramlist[i]->value;
		col++;
	}
	
	// Now save the weights of prcp and airt stations. 
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		calib_results->data[e][col] = param->param_airtstatlist[s]->value;
		col++;
    }

	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		calib_results->data[e][col] = param->param_prcpstatlist[s]->value;
		col++;
	}

}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::SampleParameters() {

	SampleStationWeights();

	//-------------------------------------------------------------------
	// Sample each new parameter
	// We do this with two random numbers.
	// First we sample what class/level we draw the parameter.
	// Then we sample a random number within this class/level.
	for(Param *par : param->paramlist)  {
		double rand1 = this->rng->getDouble();
		double rand2 = this->rng->getDouble();
		// printf("rand1 = %.4f  rand2= %.4f\n", rand1, rand2);
        // printf("min= %.4f  max= %.5f  n_discrete = %lu\n", par->min, par->max,      par->n_discrete_levels );
		// printf("new_value= %.4f\n", par->SampleValue(rand1 , rand2 ));
		par->SampleValue(rand1 , rand2);
	}
	//-------------------------------------------------------------------

}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::CalcCatchmentResponce() {
	printf("HEY HEY MF\n");
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::WriteObjectiveResults(string outputfilename, string str_startdate, string str_enddate) {

    FILE *fp;
    if((fp = fopen(outputfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outputfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }
	fprintf(fp, "Objective criteria [%s] for time periode:\n", EnumToString(gconfig->enum_objective_criteria)  );
	fprintf(fp, "Startdate         = %s\n", str_startdate.c_str() );
	fprintf(fp, "Enddate           = %s\n", str_enddate.c_str() );
	fprintf(fp, "PearsonCorrel     = %.4f\n", this->pearson_correl);
	fprintf(fp, "nse               = %.4f\n", this->nse);
	fprintf(fp, "kge               = %.4f\n", this->kge);
	fprintf(fp, "mae               = %.4f\n", this->mae);

	fprintf(fp, "PearsonCorrelQ50  = %.4f\n", this->pearson_correl_Q50);
	fprintf(fp, "nse_Q50           = %.4f\n", this->nse_Q50);
	fprintf(fp, "kge_Q50           = %.4f\n", this->kge_Q50);
	fprintf(fp, "mae_Q50           = %.4f\n", this->mae_Q50);

	fprintf(fp, "PearsonCorrelQ20  = %.4f\n", this->pearson_correl_Q20);
	fprintf(fp, "nse_Q20           = %.4f\n", this->nse_Q20);
	fprintf(fp, "kge_Q20           = %.4f\n", this->kge_Q20);
	fprintf(fp, "mae_Q20           = %.4f\n", this->mae_Q20);
	fprintf(fp, "per_nse           = %.4f\n", this->per_nse);
	fprintf(fp, "rhr               = %.4f\n", this->rhr);
	fprintf(fp, "dtw               = %.4f\n", this->dtw);
	fprintf(fp, "dtwz              = %.4f\n", this->dtwz);
	fprintf(fp, "dtw01             = %.4f\n", this->dtw01);


    fclose(fp);
};
//------------------------------------------------------------------


//------------------------------------------------------------------
void Catchment::SetParametersFromCatchment(Catchment *catchment_src) {

	// First we set the parameters
	for(size_t  i = 0; i < param->paramlist.size(); i++) {
		param->paramlist[i]->value = catchment_src->param->paramlist[i]->value;
	}

	// Now we set the weights of prcp and airt stations. 
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		param->param_airtstatlist[s]->value = catchment_src->param->param_airtstatlist[s]->value;
	}

	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
		param->param_prcpstatlist[s]->value = catchment_src->param->param_prcpstatlist[s]->value;
	}

};
//------------------------------------------------------------------





//------------------------------------------------------------------
void Catchment::WriteParameterFile(string outputfilename) {

    FILE *fp;

    if((fp = fopen(outputfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outputfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	// printf("Writing file:  %s\n",  outputfilename.c_str() );

    fprintf(fp, "# MODEL_SETTINGS %s\n", gconfig->ModelSettingsSummary().c_str());
    fprintf(fp, "CATCHMENT_AREA %.4f\n", param->catchment_area);

    size_t n_pars_without_stats = param->allparamlist.size() - param->n_closest_stations_airt - param->n_closest_stations_prcp;

    for(size_t  p = 0; p < n_pars_without_stats; p++) {
		fprintf(fp, "%s %.7f\n", param->allparamlist[p]->name.c_str()  , param->allparamlist[p]->value  );
	}

    fprintf(fp, "WEIGHTS_PRCP_STATIONS %.7f ",  param->param_prcpstatlist[0]->value);
    for(size_t  p = 1; p < gconfig->n_closest_stations_prcp; p++) {
		fprintf(fp, "%.7f ",   param->param_prcpstatlist[p]->value  );
	}
    fprintf(fp, "\n");

    fprintf(fp, "WEIGHTS_AIRT_STATIONS %.7f ",  param->param_airtstatlist[0]->value);
    for(size_t  p = 1; p < gconfig->n_closest_stations_airt; p++) {
		fprintf(fp, "%.7f ",   param->param_airtstatlist[p]->value  );
	}
    fprintf(fp, "\n");




    fclose(fp);
};
//------------------------------------------------------------------

void Catchment::WriteSelectedAIRT_stations(string outfilename) {

    FILE *fp;
    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	// printf("Writing file:  %s\n",  outfilename.c_str() );
	fprintf(fp, "IDNR	utm32_x	utm32_y	Elev\n");

	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		size_t idx = this->idx_airt_stats[s];
		fprintf(fp, "%s ",    metdata->tavgstats[idx]->name.c_str()  );
		fprintf(fp, "%.2f ",  metdata->tavgstats[idx]->utmEast);
		fprintf(fp, "%.2f ",  metdata->tavgstats[idx]->utmNorth);
		fprintf(fp, "%.2f\n", metdata->tavgstats[idx]->elevation);
	}

	fclose(fp);

};
//------------------------------------------------------------------
void Catchment::WriteSelectedPRCP_stations(string outfilename) {
    FILE *fp;
    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }
	// printf("Writing file:  %s\n",  outfilename.c_str() );
	fprintf(fp, "IDNR	utm32_x	utm32_y	Elev\n");
	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp   ; s++) {
		size_t idx = this->idx_prcp_stats[s];
		fprintf(fp, "%s ",   metdata->prcpstats[idx]->name.c_str()  );
		fprintf(fp, "%.2f ",  metdata->prcpstats[idx]->utmEast);
		fprintf(fp, "%.2f ",  metdata->prcpstats[idx]->utmNorth);
		fprintf(fp, "%.2f\n", metdata->prcpstats[idx]->elevation);
	}
	fclose(fp);
};
//------------------------------------------------------------------
void Catchment::WriteSelectedAIRTData(string outfilename) {
    FILE *fp;
	char buffer[150];
  	struct tm str_bday = { 0 };
  	time_t time_bday;

    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }
	fprintf(fp, "Date ");
	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
		size_t idx = this->idx_airt_stats[s];
		fprintf(fp, "%s ",   metdata->tavgstats[idx]->name.c_str()  );
	}
	fprintf(fp, "\n");

	// Now we write the timeseries 
    for(size_t t = 0; t < gconfig->stps; t++) {
  		str_bday.tm_year  = int(metdata->year[t]) - 1900;
  		str_bday.tm_mon   = int(metdata->month[t]) - 1;
  		str_bday.tm_mday  = int(metdata->day[t]);
  		str_bday.tm_hour  = int(metdata->hour[t]);
  		str_bday.tm_min   = 1;
  		str_bday.tm_isdst = -1;
  		time_bday = mktime(&str_bday);
  		if (time_bday == (time_t) -1) {
    		fprintf(stdout, "error\n");
        	fprintf(stdout, "file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        	exit(EXIT_FAILURE);
  		} else {
    		strftime(buffer, sizeof buffer, "%Y%m%d%H", &str_bday);
  		}
		fprintf(fp, "%s ", buffer);
		for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
			size_t idx = this->idx_airt_stats[s];
			fprintf(fp, "%.2f ",   metdata->tavg[idx][t] );
		}
		fprintf(fp, "\n");
	}
	fclose(fp);
}
//------------------------------------------------------------------
void Catchment::WriteSelectedPRCPData(string outfilename) {

    FILE *fp;
	char buffer[150];
  	struct tm str_bday = { 0 };
  	time_t time_bday;

    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }
	fprintf(fp, "Date ");
	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp   ; s++) {
		size_t idx = this->idx_prcp_stats[s];
		fprintf(fp, "%s ",   metdata->prcpstats[idx]->name.c_str()  );
	}
	fprintf(fp, "\n");

	// Now we write the timeseries 
    for(size_t t = 0; t < gconfig->stps; t++) {
  		str_bday.tm_year  = int(metdata->year[t]) - 1900;
  		str_bday.tm_mon   = int(metdata->month[t]) - 1;
  		str_bday.tm_mday  = int(metdata->day[t]);
  		str_bday.tm_hour  = int(metdata->hour[t]);
  		str_bday.tm_min   = 1;
  		str_bday.tm_isdst = -1;
  		time_bday = mktime(&str_bday);
  		if (time_bday == (time_t) -1) {
    		fprintf(stdout, "error\n");
        	fprintf(stdout, "file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        	exit(EXIT_FAILURE);
  		} else {
    		strftime(buffer, sizeof buffer, "%Y%m%d%H", &str_bday);
  		}
		fprintf(fp, "%s ", buffer);
		for(size_t s = 0; s < gconfig->n_closest_stations_prcp   ; s++) {
			size_t idx = this->idx_prcp_stats[s];
			fprintf(fp, "%.2f ",   metdata->prcp[idx][t] );
		}
		fprintf(fp, "\n");
	}
	fclose(fp);

}
//------------------------------------------------------------------
void Catchment::WriteOHBVSelectedAIRTData(string outfilename) {

	char token[80];
  	struct tm str_bday = { 0 };
  	time_t time_bday;
  	char buffer[15];

    FILE *fp;
    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	// printf("Writing file:  %s\n",  outfilename.c_str() );
	fprintf(fp, "Date ");

	// Date    amdal_temp      borse_temp      hogefoss_temp 
	// 19570901        10.23   7.57    11.47   11.14   10.64 
	// 19570902        10.03   7.76    11.55   11.04   10.56
	
	// printf("n_airt stats = %lu\n", gconfig->n_closest_stations_airt );

	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) { 
		sprintf(token, "a%lu_temp", s);
		// printf("%s ", token);
		fprintf(fp, "%s ", token);
	}
	fprintf(fp, "\n");

    for(size_t t = 0; t < gconfig->stps; t++) {

  		str_bday.tm_year  = int(metdata->year[t]) - 1900;
  		str_bday.tm_mon   = int(metdata->month[t]) - 1;
  		str_bday.tm_mday  = int(metdata->day[t]);
  		str_bday.tm_hour  = 1;
  		str_bday.tm_min   = 1;
  		str_bday.tm_isdst = -1;
  		time_bday = mktime(&str_bday);
  		

  		if (time_bday == (time_t) -1) {
    		fprintf(stdout, "error\n");
        	fprintf(stdout, "file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        	exit(EXIT_FAILURE);
  		} else {
    		strftime(buffer, sizeof buffer, "%Y%m%d", &str_bday);
  		}

		fprintf(fp, "%s ", buffer);
		// Write airt data
		for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
			size_t idx = this->idx_airt_stats[s];
			fprintf(fp, "%.3f ", metdata->tavg[idx][t]);
		}
		fprintf(fp, "\n");
	}
	fclose(fp);

};
//------------------------------------------------------------------
void Catchment::WriteOHBVSelectedPRCPData(string outfilename) {

	char token[80];
  	struct tm str_bday = { 0 };
  	time_t time_bday;
  	char buffer[15];

    FILE *fp;
    if((fp = fopen(outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", outfilename.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	printf("Writing file:  %s\n",  outfilename.c_str() );

	fprintf(fp, "date ");

	// date    	farasen_prec    kongevoll_prec  furevatn_prec
	// 19570901	1.27			0.94    		0.65
	// 19570902	0.74    		0.09    		1.5

	// We need to make names of precip and airtemp stations
	for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) { 
		sprintf(token, "p%lu_prec", s);
		fprintf(fp, "%s ", token);
	}

	fprintf(fp, "\n");

    for(size_t t = 0; t < gconfig->stps; t++) {
  		str_bday.tm_year  = int(metdata->year[t]) - 1900;
  		str_bday.tm_mon   = int(metdata->month[t]) - 1;
  		str_bday.tm_mday  = int(metdata->day[t]);
  		str_bday.tm_hour  = 1;
  		str_bday.tm_min   = 1;
  		str_bday.tm_isdst = -1;
  		time_bday = mktime(&str_bday);

  		if (time_bday == (time_t) -1) {
    		fprintf(stdout, "error\n");
        	fprintf(stdout, "file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        	exit(EXIT_FAILURE);
  		} else {
    		strftime(buffer, sizeof buffer, "%Y%m%d", &str_bday);
  		}
		
		fprintf(fp, "%s ", buffer);

		// Write precipdata
		for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
			size_t idx = this->idx_prcp_stats[s];
			fprintf(fp, "%.3f ", metdata->prcp[idx][t]);
		}
		fprintf(fp, "\n");
	}

	fclose(fp);


};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::WriteOutputFile() {

	struct tm my_tm;
	char buf[15];

    FILE *fp;
    if((fp = fopen(this->gconfig->outputfilname.c_str()   ,"w"))==NULL) {
        printf("Cannot open file %s \n", this->gconfig->outputfilname.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

	if(this->gconfig->verbose) { 
		printf("Writing file:  %s\n",  this->gconfig->outputfilname.c_str() );
	}

	fprintf(fp, "Date prcp_mm airt_C rainfall_mm snowfall_mm swe_mm coldcont snowmelt_mm rainmelt_mm et_act_mm  et_pot_mm  sm_mm LZ baseflow ET_lake runoff_m3s   res_runoff\n");

    my_tm.tm_hour  = 0;
  	my_tm.tm_min   = 0;

    for(size_t t = 0; t < gconfig->stps; t++) {
  		my_tm.tm_year  = int(metdata->year[t]) - 1900;
  		my_tm.tm_mon   = int(metdata->month[t]) - 1;
  		my_tm.tm_mday  = int(metdata->day[t]);
		my_tm.tm_hour  = int(metdata->hour[t]);
		
		//strftime(buf, 15, "%Y%m%d%H", &my_tm);
		strftime(buf, 15, "%Y%m%d", &my_tm);



		fprintf(fp, "%s %.3f %.3f %.3f ", buf,  avg_gc->t_prcp[t], avg_gc->t_airt[t],  avg_gc->t_rainfall[t]);
		fprintf(fp, "%.3f ", avg_gc->t_snowfall[t]);
		fprintf(fp, "%.3f ", avg_gc->t_swe[t] );
		fprintf(fp, "%.6f ", avg_gc->t_coldcont[t] );
		fprintf(fp, "%.3f ", avg_gc->t_snowmelt[t] );
		fprintf(fp, "%.3f ", avg_gc->t_rainmelt[t] );
    	fprintf(fp, "%.5f ", avg_gc->t_et_act[t]   );
		fprintf(fp, "%.5f ", avg_gc->t_et_pot[t]   );
    	fprintf(fp, "%.3f ", avg_gc->t_sm[t]       );
		fprintf(fp, "%.3f ", avg_gc->t_lz[t]       );
		fprintf(fp, "%.3f ", avg_gc->t_baseflow[t] );
		fprintf(fp, "%.3f ",  avg_gc->t_et_lake[t] );
		fprintf(fp, "%.3f ", avg_gc->t_runoff_m3s[t]);
		fprintf(fp, "%.3f\n", avg_gc->t_reservoir_runoff[t]  );

    }
    fclose(fp);
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::CalcCatchmentCenter() {
	utmEastCenter  = 0.0;
	utmNorthCenter = 0.0;
	for(size_t g = 0; g < this->n_gridcells; g++) {
		utmEastCenter  += gc[g]->utmEast;
		utmNorthCenter += gc[g]->utmNorth;
	}
	utmEastCenter  /= double(this->n_gridcells);
	utmNorthCenter /= double(this->n_gridcells);
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Catchment::ReadGridCellFile() {

	ifstream myfile;
	string line;
    Line line_obj;
	string str_token;
	size_t c = 0;
	string headerline; 

	myfile.open(gconfig->gridcellfile.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The file " << gconfig->gridcellfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	
    getline(myfile, headerline);
	//cout << "Reading gridcellfile :" << gconfig->gridcellfile << "\n";
	//cout << "headerline = " << headerline << "\n";

	// We need to figure out what format we are reading.
	vector<string> colnames_a = { "x", "y", "z", "area", "forestfr", "reservoirfr", "lakefr", "glacierfr", "catchment_id", "aspect", "slope" };
	vector<string> colnames_b = { "x", "y", "z", "area", "area_fraction", "forestfr", "lakefr", "reservoirfr", "aspect", "slope" };
	vector<string> colnames_c = { "x", "y", "z", "area", "forestfr", "reservoirfr", "lakefr"};

	bool format_a = false;
	bool format_b = false;
	bool format_c = false;

	auto parse_tokens = [&](const string &line_in) {
    	vector<string> tokens;
    	string tmp = line_in;
    	size_t ncols_local = line_obj.calcNrCols(&tmp);
    	for (size_t i = 0; i < ncols_local; ++i) {
        	tokens.push_back(line_obj.extractNextElementFromLine(&tmp));
    	}
    	return tokens;
	};

	auto same_cols = [&](const vector<string> &lhs, const vector<string> &rhs) {
    	if (lhs.size() != rhs.size()) return false;
    	for (size_t i = 0; i < lhs.size(); ++i) {
        	if (lhs[i] != rhs[i]) return false;
    	}
    	return true;
	};

	vector<string> actual_colnames = parse_tokens(headerline);

	format_a = same_cols(actual_colnames, colnames_a);
	format_b = same_cols(actual_colnames, colnames_b);
	format_c = same_cols(actual_colnames, colnames_c);


	if (!format_a && !format_b && !format_c) {
    	cout << "ERROR: Unsupported gridcell header format in file: " << gconfig->gridcellfile << "\n\n";
    	cout << "Header read: " << headerline << "\n\n";
    	cout << "Expected one of:\n";
		cout << "A: ";
		for (const auto& col : colnames_a) cout << col << " ";
		cout << "\n";
		cout << "B: ";
		for (const auto& col : colnames_b) cout << col << " ";
		cout << "\n";
		cout << "C: ";
		for (const auto& col : colnames_c) cout << col << " ";
		cout << "\n";
    	printf("file: %s  linenr: %d  function: %s \n", __FILE__, __LINE__, __FUNCTION__);
    	exit(EXIT_FAILURE);
	}





	size_t line_nr = 0;

    while(!myfile.eof()){
        getline(myfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) { // Line is not empty and doesn't start with # (hash/pound sign)

			str_token = line_obj.extractNextElementFromLine(&line);
			this->gc[c]->utmEast = atof(str_token.c_str() );

			str_token = line_obj.extractNextElementFromLine(&line);
			this->gc[c]->utmNorth = atof(str_token.c_str() );

			str_token = line_obj.extractNextElementFromLine(&line);
			this->gc[c]->elevation = atof(str_token.c_str() );

			str_token = line_obj.extractNextElementFromLine(&line);
			this->gc[c]->area = atof(str_token.c_str() );


			if (format_a) {
    			//cout << "Detected gridcell format: A\n";
				// "forestfr", "reservoirfr", "lakefr", "glacierfr", "catchment_id", "aspect", "slope"

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->forestFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->reservoirFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->lakeFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->glacierFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->catchment_id = size_t(atoi(str_token.c_str() ));

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->aspect = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->slope = atof(str_token.c_str() );

			} else if (format_b) {
    			// cout << "Detected gridcell format: B\n";
				// "area_fraction", "forestfr", "lakefr", "reservoirfr", "aspect", "slope"

				str_token = line_obj.extractNextElementFromLine(&line);
				double area_fraction = atof(str_token.c_str());

				this->gc[c]->area = this->gc[c]->area * area_fraction;

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->forestFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->reservoirFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->lakeFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->glacierFraction = atof(str_token.c_str() );
				this->gc[c]->catchment_id = 0;

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->aspect = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->slope = atof(str_token.c_str() );

			} else {
    			// cout << "Detected gridcell format: C\n";
				// "forestfr", "reservoirfr", "lakefr"};
				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->forestFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->reservoirFraction = atof(str_token.c_str() );

				str_token = line_obj.extractNextElementFromLine(&line);
				this->gc[c]->lakeFraction = atof(str_token.c_str() );
			}

			// We check if area fractions are OK.
			if( (this->gc[c]->reservoirFraction + this->gc[c]->lakeFraction) > 1.0) {
				printf("ERROR something wrong with reservoir fraction or lakeFraction \n");
				printf("reservoirFraction = %.4f lakeFraction = %.4f \n", this->gc[c]->reservoirFraction, this->gc[c]->lakeFraction);
				printf("line_nr = %lu\n", line_nr);
				printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}

			this->gc[c]->landFraction = 1.0 -  this->gc[c]->lakeFraction - this->gc[c]->reservoirFraction;

			// We do not allow any of the land cover fractions to be zero.
			if(this->gc[c]->landFraction  < 0.001) {
				this->gc[c]->landFraction  = 0.001;
			}

			if( this->gc[c]->lakeFraction < 0.001) { 
				this->gc[c]->lakeFraction = 0.001;
			}

			if( this->gc[c]->reservoirFraction < 0.001) { 
				this->gc[c]->reservoirFraction = 0.001;
			}

			double sum_frac = this->gc[c]->landFraction  + this->gc[c]->lakeFraction  + this->gc[c]->reservoirFraction;
			this->gc[c]->reservoirFraction /= sum_frac;
			this->gc[c]->landFraction      /= sum_frac;
			this->gc[c]->lakeFraction      /= sum_frac; 
			line_nr++;
			c++;

		}
	}
	myfile.close();
}
//------------------------------------------------------------------

void Catchment::DeAllocateGriCells() {
	for(size_t g = 0; g < this->n_gridcells; g++) {
		delete gc[g];
	}
	delete [] gc;
	delete avg_gc;
	delete help_gc;

};

//------------------------------------------------------------------
void Catchment::allocateGriCells() {

	try {
		avg_gc = new GridCell(gconfig, this);
		help_gc = new GridCell(gconfig,  this);
		gc = new GridCell*[n_gridcells];
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for year, month, day\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}

	for(size_t g = 0; g < this->n_gridcells; g++) {
		try {
			gc[g] = new GridCell(gconfig, this);
		}
		catch(std::bad_alloc& exc) { 
			printf("Error Mem alloc failed for year, month, day\n"); 
			printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE); 
		}
		gc[g]->setPointers(gconfig, param);
	}

	avg_gc->setPointers(gconfig, param);
	help_gc->setPointers(gconfig, param);
	// We initialize to zero for speed purposes.
	// We add the gridcell fluxes within the main loop.
	// We scale at the end. 
    for(size_t t = 0; t < gconfig->stps; t++) {
    	avg_gc->t_prcp[t]         = 0.0;
		avg_gc->t_airt[t]         = 0.0;
    	avg_gc->t_rainfall[t]     = 0.0;
    	avg_gc->t_snowfall[t]     = 0.0;
		avg_gc->t_swe[t]          = 0.0;
		avg_gc->t_coldcont[t]     = 0.0;
		avg_gc->t_snowmelt[t]     = 0.0;
		avg_gc->t_rainmelt[t]     = 0.0;
    	avg_gc->t_et_act[t]       = 0.0;
		avg_gc->t_et_pot[t]       = 0.0;
    	avg_gc->t_sm[t]           = 0.0;
    	avg_gc->t_runoff_mm[t]       = 0.0;
		avg_gc->t_runoff_m3s[t]       = 0.0;
		avg_gc->t_reservoir_runoff[t] = 0.0;
		avg_gc->t_lz[t]               = 0.0; 
		avg_gc->t_baseflow[t]         = 0.0;
    }


    for(size_t t = 0; t < gconfig->stps; t++) {
    	help_gc->t_prcp[t]         = 0.0;
		help_gc->t_airt[t]         = 0.0;
    	help_gc->t_rainfall[t]     = 0.0;
    	help_gc->t_snowfall[t]     = 0.0;
		help_gc->t_swe[t]          = 0.0;
		help_gc->t_coldcont[t]     = 0.0;
		help_gc->t_snowmelt[t]     = 0.0;
		help_gc->t_rainmelt[t]     = 0.0;
    	help_gc->t_et_act[t]       = 0.0;
		help_gc->t_et_pot[t]       = 0.0;
    	help_gc->t_sm[t]           = 0.0;
    	help_gc->t_runoff_m3s[t]   = 0.0;
		help_gc->t_runoff_mm[t]   = 0.0;
    }

}
//------------------------------------------------------------------

//------------------------------------------------------------------
//size_t Catchment::findNrGridCells(string gridcellfile) {
size_t Catchment::findNrGridCells() {
	ifstream myfile;
	string line;
    Line line_obj;
	n_gridcells = 0;

	myfile.open(gconfig->gridcellfile.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The file " << gconfig->gridcellfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	// Scip header row
    getline(myfile, line);
    while(!myfile.eof()){
        getline(myfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) {
            // Line is not empty and doesn't start with # (hash/pound sign)
			n_gridcells++;
		}
	}
	myfile.close();

	return n_gridcells;
}
//------------------------------------------------------------------