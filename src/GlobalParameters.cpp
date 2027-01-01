/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     GlobalParameters.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Initializes model-wide parameters and meteorological station weights.

********************************************************************************/

#include "Drm.h"

GlobalParam::GlobalParam(GlobalConfig *gconfig ) {

    this->gconfig = gconfig;

	n_closest_stations_airt = gconfig->n_closest_stations_airt;
	n_closest_stations_prcp = gconfig->n_closest_stations_prcp;

    try {
	    param_airtstatlist  = new Param*[gconfig->n_closest_stations_airt];
        for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
            string str_name = "WEIGHTS_AIRT_STATIONS_" + to_string(int(s+1));
	        param_airtstatlist[s] = new Param(str_name, 0.0, 1.0); 
        }

        param_prcpstatlist = new Param*[gconfig->n_closest_stations_prcp];
        for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
            string str_name = "WEIGHTS_PRCP_STATIONS_" + to_string(int(s+1));
            param_prcpstatlist[s]    = new Param(str_name, 0.0, 1.0);
        }
    }
    catch(std::bad_alloc& exc) {
        printf("Error: Memory allocation failed. \n"); 
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
        param_airtstatlist[s]->value = 0.5;
        param_airtstatlist[s]->n_discrete_levels = gconfig->param_n_discrete_levels;
        param_airtstatlist[s]->InitProbabilites();
    }

    for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
        param_prcpstatlist[s]->value = 0.5;
        param_prcpstatlist[s]->n_discrete_levels = gconfig->param_n_discrete_levels;
        param_prcpstatlist[s]->InitProbabilites();
    }

    // Instead of reading in a min_max.txt file. We set min max here. 
    // We never change it anyways. 
	wet_lapse_rate_airt            = new Param("WET_LAPSE_RATE_AIRT", 3.0, 10.0);
	dry_lapse_rate_airt            = new Param("DRY_LAPSE_RATE_AIRT", 6.0, 14.0);

    // BVM 31 jan 2026
    // An investigation of this parameter range shows that 5.0 is way to high. 
	//lapse_rate_prcp                = new Param("LAPSE_RATE_PRCP", 0.0, 5.0);
    lapse_rate_prcp                = new Param("LAPSE_RATE_PRCP", -0.5, 1.5);  // Negative values accounts for sublimation, patchy snow cover - ET
	invdist_pow_param_airt         = new Param("INVDIST_POW_PARAM_AIRT", 1.0, 5.0);
	invdist_pow_param_prcp         = new Param("INVDIST_POW_PARAM_PRCP", 1.0, 5.0);
    prcp_weight_invdist_vs_station = new Param("PRCP_WEIGHT_INVDIST_VS_STATION", 0.0, 1.0);
	tavg_weight_invdist_vs_station = new Param("TAVG_WEIGHT_INVDIST_VS_STATION", 0.0, 1.0);
	rain_corr                      = new Param("RAINCORR",  0.5, 2.0 );
	snow_corr                      = new Param("SNOWCORR",  0.5, 2.0 );
	slope_rain_corr                = new Param("SLOPE_RAINCORR", 0.0, 0.006);
	slope_snow_corr                = new Param("SLOPE_SNOWCORR", 0.0, 0.01);

	rainsnow_slope                 = new Param("RAINSNOW_SLOPE",   0.5, 3.0);
	rainsnow_thresh                = new Param("RAINSNOW_THRESHOLD", -1.0, 3.0);

	thresholdFreeze                = new Param("THRESHOLD_FREEZE", -1.0, 3.0 );
	thresholdMelt                  = new Param("THRESHOLD_MELT",  -1.0, 3.0 );
	refreezeEfficiency             = new Param("REFREEZE_EFFICIENCY",  0.0, 0.002);
	degreeDayFactor                = new Param("DEGREEDAY_FACTOR",  2.0, 8.0   );

	// Melt per unit radiation [mm per MJ m-2]. Only used when radiation data is configured.
	// Zero by default, so parameter files from before the radiation term was added stay valid.
	radiation_melt_factor           = new Param("RADIATION_MELT_FACTOR", 0.0, 0.2);
	radiation_melt_factor->value    = 0.0;

	maxLiquidFraction              = new Param("MAXLIQUID_FRACTION",  0.0, 0.1);

	slope_et_pot                   = new Param("SLOPE_ET_POT", 0.1, 1.0);
	threshold_et_pot               = new Param("THRESHOLD_ET_POT",  0.1 , 20.0);
	swe_slope_et_pot               = new Param("SWE_SLOPE_ET_POT", 0.1, 2.5);
	swe_threshold_et_pot           = new Param("SWE_THRESHOLD_ET_POT",  0.1, 2.0  );
	scaling_airt_et_pot            = new Param("SCALING_AIRT_ET_POT", 0.5, 10.0 );
    
    
    linres_powpar                  = new Param("LINRES_POWPAR", 0.1, 4.0 );
    linres_K                       = new Param("LINRES_K", 0.1, 2.0 );
    linres_Hscale                  = new Param("LINRES_HSCALE", 0.2, 3.0 );
    field_capacity                 = new Param("FIELD_CAPACITY", 10.0, 300.0);
    beta_sm                        = new Param("BETA_SM",  0.1, 10.0 ); 
	slope_direct_runoff            = new Param("SLOPE_DIRECT_RUNOFF", 0.0, 1.0);
	threshold_direct_runoff        = new Param("THRESHOLD_DIRECT_RUNOFF", 5.0, 300.0 );
	percolation                    = new Param("PERCOLATION", 0.0, 5.0 );
	klz                            = new Param("KLZ", 0.0, 0.5 );

    // K in the simple reservoir routing model (one linear reservoir)
    linres_K_routing               = new Param("LINRES_K_ROUTING", 0.1, 1.0);  

    this->paramlist.push_back(wet_lapse_rate_airt            );
	this->paramlist.push_back(dry_lapse_rate_airt            );
	this->paramlist.push_back(lapse_rate_prcp                );
	this->paramlist.push_back(invdist_pow_param_airt         );
	this->paramlist.push_back(invdist_pow_param_prcp         );
    this->paramlist.push_back(prcp_weight_invdist_vs_station );
	this->paramlist.push_back(tavg_weight_invdist_vs_station );
	this->paramlist.push_back(rain_corr                      );
	this->paramlist.push_back(snow_corr                      );
	this->paramlist.push_back(slope_rain_corr                );
	this->paramlist.push_back(slope_snow_corr                );
	this->paramlist.push_back(rainsnow_slope                 );
	this->paramlist.push_back(rainsnow_thresh                );
	this->paramlist.push_back(thresholdFreeze                );
	this->paramlist.push_back(thresholdMelt                  );
	this->paramlist.push_back(refreezeEfficiency             );
	this->paramlist.push_back(degreeDayFactor                );
	this->paramlist.push_back(radiation_melt_factor          );

	this->paramlist.push_back(maxLiquidFraction              );
	this->paramlist.push_back(slope_et_pot                   );
	this->paramlist.push_back(threshold_et_pot               );
	this->paramlist.push_back(swe_slope_et_pot               );
	this->paramlist.push_back(swe_threshold_et_pot           );
    this->paramlist.push_back(scaling_airt_et_pot            );
    this->paramlist.push_back(linres_powpar                  );
    this->paramlist.push_back(linres_K                       );
    this->paramlist.push_back(linres_Hscale                  );
    this->paramlist.push_back(field_capacity                 );
    this->paramlist.push_back(beta_sm                        );
	this->paramlist.push_back(slope_direct_runoff            );
	this->paramlist.push_back(threshold_direct_runoff        ); 
    this->paramlist.push_back(percolation                    );
    this->paramlist.push_back(klz                            );
    this->paramlist.push_back(linres_K_routing               );


    for(Param *par : paramlist)  {
        par->n_discrete_levels = gconfig->param_n_discrete_levels;
    }
    
    this->allparamlist.push_back(wet_lapse_rate_airt            );
	this->allparamlist.push_back(dry_lapse_rate_airt            );
	this->allparamlist.push_back(lapse_rate_prcp                );
	this->allparamlist.push_back(invdist_pow_param_airt         );
	this->allparamlist.push_back(invdist_pow_param_prcp         );
    this->allparamlist.push_back(prcp_weight_invdist_vs_station );
	this->allparamlist.push_back(tavg_weight_invdist_vs_station );
	this->allparamlist.push_back(rain_corr                      );
	this->allparamlist.push_back(snow_corr                      );
	this->allparamlist.push_back(slope_rain_corr                );
	this->allparamlist.push_back(slope_snow_corr                );
	this->allparamlist.push_back(rainsnow_slope                 );
	this->allparamlist.push_back(rainsnow_thresh                );
	this->allparamlist.push_back(thresholdFreeze                );
	this->allparamlist.push_back(thresholdMelt                  );
	this->allparamlist.push_back(refreezeEfficiency             );
	this->allparamlist.push_back(degreeDayFactor                );
	this->allparamlist.push_back(radiation_melt_factor          );

	this->allparamlist.push_back(maxLiquidFraction              );
	this->allparamlist.push_back(slope_et_pot                   );
	this->allparamlist.push_back(threshold_et_pot               );
	this->allparamlist.push_back(swe_slope_et_pot               );
	this->allparamlist.push_back(swe_threshold_et_pot           );
	this->allparamlist.push_back(scaling_airt_et_pot            );
    this->allparamlist.push_back(linres_powpar                  );
    this->allparamlist.push_back(linres_K                       );
    this->allparamlist.push_back(linres_Hscale                  );
    this->allparamlist.push_back(field_capacity                 );
    this->allparamlist.push_back(beta_sm                        );
	this->allparamlist.push_back(slope_direct_runoff            );
	this->allparamlist.push_back(threshold_direct_runoff        ); 
    this->allparamlist.push_back(percolation                    );
    this->allparamlist.push_back(klz                            );
    this->allparamlist.push_back(linres_K_routing               );

    for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
        this->allparamlist.push_back(param_airtstatlist[s]);
    }

    for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
	    this->allparamlist.push_back(param_prcpstatlist[s]);
    }

    n_total_params = allparamlist.size();

}
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
GlobalParam::~GlobalParam(){
  
    for(size_t s = 0; s < gconfig->n_closest_stations_airt; s++) {
	    delete param_airtstatlist[s]; 
    }
    delete [] param_airtstatlist;

    for(size_t s = 0; s < gconfig->n_closest_stations_prcp; s++) {
        delete param_prcpstatlist[s];
    }
    delete [] param_prcpstatlist;

    delete wet_lapse_rate_airt;
	delete dry_lapse_rate_airt;
	delete lapse_rate_prcp;
	delete invdist_pow_param_airt;
	delete invdist_pow_param_prcp;
    delete prcp_weight_invdist_vs_station;
	delete tavg_weight_invdist_vs_station;
	delete rain_corr;
	delete snow_corr;
	delete slope_rain_corr;
	delete slope_snow_corr;
	delete rainsnow_slope;
	delete rainsnow_thresh;
	delete thresholdFreeze;
	delete thresholdMelt;
	delete refreezeEfficiency;
	delete degreeDayFactor;
	delete radiation_melt_factor;
    
	delete maxLiquidFraction;
	delete slope_et_pot;
	delete threshold_et_pot;
	delete swe_slope_et_pot;
	delete swe_threshold_et_pot;
    delete scaling_airt_et_pot;
    delete linres_powpar;
    delete linres_K;
    delete linres_Hscale;
    delete field_capacity;
    delete beta_sm;
	delete slope_direct_runoff;
	delete threshold_direct_runoff;
    delete percolation;
    delete klz;
    delete linres_K_routing;

    for(size_t p = 0; p < paramlist.size(); ++p) { 
        paramlist[p] = NULL;
    }
    gconfig = NULL;  

};            // Default destructor
//------------------------------------------------------------------------------


//------------------------------------------------------------------------------
void GlobalParam::DiagnoseAllParams() {
    for(size_t p = 0; p < allparamlist.size(); ++p) {
        // printf("Param:  %40s = %.4f\n", this->allparamlist[p]->name.c_str() ,  this->allparamlist[p]->value  );
        if( this->allparamlist[p]->value  < -99.9) {
            printf("ERROR:  parameter has not been set    %40s = %.4f\n", this->allparamlist[p]->name.c_str() ,  this->allparamlist[p]->value  );
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		    exit(EXIT_FAILURE);
        }
    }
}
//------------------------------------------------------------------------------


//------------------------------------------------------------------------------
void GlobalParam::WriteParameterFile(string outfilename) {

        FILE *fp;
        if((fp = fopen(  outfilename.c_str()   ,"w"))==NULL) {
            printf("Cannot open outputfile %s \n", outfilename.c_str() );
            printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
            exit(EXIT_FAILURE);
        }

        fprintf(fp, "# MODEL_SETTINGS %s\n", this->gconfig->ModelSettingsSummary().c_str());
        fprintf(fp, "CATCHMENT_AREA %.2f\n", this->catchment_area);

        size_t n_pars_without_stats = allparamlist.size() - this->n_closest_stations_airt - this->n_closest_stations_prcp;

        for(size_t  p = 0; p < n_pars_without_stats; p++) {
			fprintf(fp, "%s %.5f\n", allparamlist[p]->name.c_str()  , allparamlist[p]->value  );
		}

        fprintf(fp, "WEIGHTS_PRCP_STATIONS %.5f ",  param_prcpstatlist[0]->value);
        for(size_t  p = 1; p < n_closest_stations_prcp; p++) {
			fprintf(fp, "%.5f ",   param_prcpstatlist[p]->value  );
		}
        fprintf(fp, "\n");

        fprintf(fp, "WEIGHTS_AIRT_STATIONS %.5f ",  param_airtstatlist[0]->value);
        for(size_t  p = 1; p < n_closest_stations_airt; p++) {
			fprintf(fp, "%.5f ",   param_airtstatlist[p]->value  );
		}
        fprintf(fp, "\n");

        fclose (fp);
};
//------------------------------------------------------------------------------


//------------------------------------------------------------------------------
void GlobalParam::TransferValuesFromList2Params() {

    // this->allparamlist.push_back(param_airtstatlist[s]);


};
//------------------------------------------------------------------------------



//------------------------------------------------------------------------------
void GlobalParam::PrintAllParams() {

    // vector<Param*> allparamlist;  // Containing a list of regular params and airt weights and prcp weights. 
    for(size_t p = 0; p < allparamlist.size(); ++p) { 
        printf("%lu  %40s = %.4f\n", p, this->allparamlist[p]->name.c_str() ,  this->allparamlist[p]->value  );
    }

}
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
void GlobalParam::WritePosteriors(string outfilename) {

    FILE *fp;
    if((fp = fopen(  outfilename.c_str()   ,"w"))==NULL) {
        printf("Cannot open outputfile %s \n", outfilename.c_str() );
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
        exit(EXIT_FAILURE);
    }

    for(size_t p = 0; p < allparamlist.size(); ++p) { 
        fprintf(fp, "%-32s %-8.6f %-8.6f ", this->allparamlist[p]->name.c_str() , this->allparamlist[p]->min , this->allparamlist[p]->max);
        for(size_t d = 0 ; d < allparamlist[p]->n_discrete_levels; d++ ) {
			fprintf(fp, "%.5f ", allparamlist[p]->posterior[d]);
		}
        fprintf(fp, "\n");
    }

    fclose (fp);
};
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
void GlobalParam::PrintParamsMinMax() {

    printf("WORK IN PROGRESS\n");
    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__);
    exit(EXIT_FAILURE);


    printf("nr of nearest prcp stations = %lu\n", this->n_closest_stations_prcp);
    for (size_t p = 0; p < this->n_closest_stations_prcp; p++) {
        printf("prcpstat=%lu   weight %.3f\n", p, this->param_prcpstatlist[p]->value);
    }
    printf("nr of nearest airt stations = %lu\n", this->n_closest_stations_airt);
    for (size_t a = 0; a < this->n_closest_stations_airt; a++) {
        printf("airtstat= %lu   weight %.3f\n", a, this->param_airtstatlist[a]->value);
    }
	printf("wet_lapse_rate_airt      = %.5f  min= %.4f max=%.4f\n", wet_lapse_rate_airt->value,  wet_lapse_rate_airt->min,    wet_lapse_rate_airt->max  );
	printf("dry_lapse_rate_airt      = %.5f  min= %.4f max=%.4f\n", dry_lapse_rate_airt->value, dry_lapse_rate_airt->min, dry_lapse_rate_airt->max);
    printf("lapse_rate_prcp          = %.5f  min= %.4f max=%.4f\n", lapse_rate_prcp->value, lapse_rate_prcp->min, lapse_rate_prcp->max);
	printf("invdist_pow_param_airt   = %.5f  min= %.4f max=%.4f\n", invdist_pow_param_airt->value , invdist_pow_param_airt->min, invdist_pow_param_airt->max );
	printf("invdist_pow_param_prcp   = %.5f  min= %.4f max=%.4f\n", invdist_pow_param_prcp->value, invdist_pow_param_prcp->min, invdist_pow_param_prcp->max);
	printf("rain_corr                = %.5f  min= %.4f max=%.4f\n", rain_corr->value, rain_corr->min, rain_corr->max);
	printf("snow_corr                = %.5f  min= %.4f max=%.4f\n", snow_corr->value, snow_corr->min, snow_corr->max);
    printf("rainsnow_slope           = %.5f  min= %.4f max=%.4f\n", rainsnow_slope->value, rainsnow_slope->min, rainsnow_slope->max);
	printf("rainsnow_thresh          = %.5f  min= %.4f max=%.4f\n", rainsnow_thresh->value, rainsnow_thresh->min, rainsnow_thresh->max);
	printf("thresholdFreeze          = %.5f  min= %.4f max=%.4f\n", thresholdFreeze->value, thresholdFreeze->min, thresholdFreeze->max);
	printf("refreezeEfficiency       = %.5f  min= %.4f max=%.4f\n", refreezeEfficiency->value, refreezeEfficiency->min, refreezeEfficiency->max);
	printf("degreeDayFactor          = %.5f  min= %.4f max=%.4f\n", degreeDayFactor->value, degreeDayFactor->min, degreeDayFactor->max);
	printf("maxLiquidFraction        = %.5f  min= %.4f max=%.4f\n", maxLiquidFraction->value, maxLiquidFraction->min, maxLiquidFraction->max);
	printf("field_capacity           = %.5f  min= %.4f max=%.4f\n", field_capacity->value, field_capacity->min, field_capacity->max);
}
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
void GlobalParam::readMinMaxParamFile(string minmaxfile, GlobalConfig *gconfig) {

	ifstream myfile;
	string line;
    string whole_line;
    string keyword;
    string str_min_value;
    string str_max_value;

    Line line_obj;
	int key_ok;   // Flag used to indicate that the keyword was recognized

	myfile.open(minmaxfile.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The min max parameterfile " << minmaxfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    while(!myfile.eof()){
        getline(myfile, line);
        whole_line = line;

        // Line is not empty and doesn't start with # (hash/pound sign)
        if( line.length()  > 0 && ( line[0] != '#') ) {
			key_ok = 0;
            // cout << "line:  " << line << "\n";
            keyword       = line_obj.extractNextElementFromLine(&line);
            str_min_value = line_obj.extractNextElementFromLine(&line);
            str_max_value = line_obj.extractNextElementFromLine(&line);
            
            // cout << keyword << "   " << str_min_value << "  " << str_max_value << endl;

            if (keyword.compare("INVDIST_POW_PARAM_AIRT") == 0) {
                this->invdist_pow_param_airt->min = atof(str_min_value.c_str() );
                this->invdist_pow_param_airt->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("INVDIST_POW_PARAM_PRCP") == 0) {
                this->invdist_pow_param_prcp->min = atof(str_min_value.c_str() );
                this->invdist_pow_param_prcp->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("RAINCORR") == 0) {
                this->rain_corr->min = atof(str_min_value.c_str() );
                this->rain_corr->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SNOWCORR") == 0) {
                this->snow_corr->min = atof(str_min_value.c_str() );
                this->snow_corr->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_RAINCORR") == 0) {
                this->slope_rain_corr->min = atof(str_min_value.c_str() );
                this->slope_rain_corr->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_SNOWCORR") == 0) {
                this->slope_snow_corr->min = atof(str_min_value.c_str() );
                this->slope_snow_corr->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_DIRECT_RUNOFF") == 0) {
                this->slope_direct_runoff->min = atof(str_min_value.c_str() );
                this->slope_direct_runoff->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_DIRECT_RUNOFF") == 0) {
                this->threshold_direct_runoff->min = atof(str_min_value.c_str() );
                this->threshold_direct_runoff->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }


            if (keyword.compare("RAINSNOW_SLOPE") == 0) {
                this->rainsnow_slope->min = atof(str_min_value.c_str() );
                this->rainsnow_slope->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("RAINSNOW_THRESHOLD") == 0) {
                this->rainsnow_thresh->min = atof(str_min_value.c_str() );
                this->rainsnow_thresh->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_FREEZE") == 0) {
                this->thresholdFreeze->min = atof(str_min_value.c_str() );
                this->thresholdFreeze->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_MELT") == 0) {
                this->thresholdMelt->min = atof(str_min_value.c_str() );
                this->thresholdMelt->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("LINRES_POWPAR") == 0) {
                this->linres_powpar->min = atof(str_min_value.c_str() );
                this->linres_powpar->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("LINRES_K") == 0) {
                this->linres_K->min = atof(str_min_value.c_str() );
                this->linres_K->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("LINRES_HSCALE") == 0) {
                this->linres_Hscale->min = atof(str_min_value.c_str() );
                this->linres_Hscale->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("REFREEZE_EFFICIENCY") == 0) {
                this->refreezeEfficiency->min = atof(str_min_value.c_str() );
                this->refreezeEfficiency->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("DEGREEDAY_FACTOR") == 0) {
                this->degreeDayFactor->min = atof(str_min_value.c_str() );
                this->degreeDayFactor->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("RADIATION_MELT_FACTOR") == 0) {
                this->radiation_melt_factor->min = atof(str_min_value.c_str() );
                this->radiation_melt_factor->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("MAXLIQUID_FRACTION") == 0) {
                this->maxLiquidFraction->min = atof(str_min_value.c_str() );
                this->maxLiquidFraction->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("FIELD_CAPACITY") == 0) {
                this->field_capacity->min = atof(str_min_value.c_str() );
                this->field_capacity->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("WET_LAPSE_RATE_AIRT") == 0) {
                this->wet_lapse_rate_airt->min = atof(str_min_value.c_str() );
                this->wet_lapse_rate_airt->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("DRY_LAPSE_RATE_AIRT") == 0) {
                this->dry_lapse_rate_airt->min = atof(str_min_value.c_str() );
                this->dry_lapse_rate_airt->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("LAPSE_RATE_PRCP") == 0) {
                this->lapse_rate_prcp->min = atof(str_min_value.c_str() );
                this->lapse_rate_prcp->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("PRCP_WEIGHT_INVDIST_VS_STATION") == 0) {
                this->prcp_weight_invdist_vs_station->min = atof(str_min_value.c_str() );
                this->prcp_weight_invdist_vs_station->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("TAVG_WEIGHT_INVDIST_VS_STATION") == 0) {
                this->tavg_weight_invdist_vs_station->min = atof(str_min_value.c_str() );
                this->tavg_weight_invdist_vs_station->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_ET_POT") == 0) {
                this->slope_et_pot->min = atof(str_min_value.c_str() );
                this->slope_et_pot->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_ET_POT") == 0) {
                this->threshold_et_pot->min = atof(str_min_value.c_str() );
                this->threshold_et_pot->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }


            if (keyword.compare("SWE_SLOPE_ET_POT") == 0) {
                this->swe_slope_et_pot->min = atof(str_min_value.c_str() );
                this->swe_slope_et_pot->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SWE_THRESHOLD_ET_POT") == 0) {
                this->swe_threshold_et_pot->min = atof(str_min_value.c_str() );
                this->swe_threshold_et_pot->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SCALING_AIRT_ET_POT") == 0) {
                this->scaling_airt_et_pot->min = atof(str_min_value.c_str() );
                this->scaling_airt_et_pot->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("BETA_SM") == 0) {
                this->beta_sm->min = atof(str_min_value.c_str() );
                this->beta_sm->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("PERCOLATION") == 0) {
                this->percolation->min = atof(str_min_value.c_str() );
                this->percolation->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("KLZ") == 0) {
                this->klz->min = atof(str_min_value.c_str() );
                this->klz->max = atof(str_max_value.c_str() );
				key_ok = 1;
            }


			if(key_ok == 0) {
				printf("ERROR:  Keyword :%s: not recogized in global paramfile\n", keyword.c_str() );
				printf("Exiting program\n");
                printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		        exit(EXIT_FAILURE);
			}

        }
    }
    myfile.close();
};
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
// Read the global parameterfile 
void GlobalParam::readParamFile(string paramfile,  GlobalConfig *gconfig   ) {

	ifstream myfile;
	string line;
    string whole_line;
    string keyword;
    string value;
    Line line_obj;
	int key_ok;   // Flag used to indicate that the keyword was recognized

    // cout << "Trying to read the parameterfile " << paramfile << "\n";

	myfile.open(paramfile.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The parameterfile " << paramfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    while(!myfile.eof()){
        getline(myfile, line);
        whole_line = line;
        // Line is not empty and doesn't start with # (hash/pound sign)
        if( line.length()  > 0 && ( line[0] != '#') ) {
			key_ok = 0;
            // cout << "line:  " << line << "\n";
            keyword = line_obj.extractNextElementFromLine(&line);
            value   = line_obj.extractNextElementFromLine(&line);
            // cout << keyword << "   " << value << "   \n";

            if (keyword.compare("INVDIST_POW_PARAM_AIRT") == 0) {
                this->invdist_pow_param_airt->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("INVDIST_POW_PARAM_PRCP") == 0) {
                this->invdist_pow_param_prcp->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_DIRECT_RUNOFF") == 0) {
                this->slope_direct_runoff->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_DIRECT_RUNOFF") == 0) {
                this->threshold_direct_runoff->value = atof(value.c_str());
				key_ok = 1;
            }

            if (keyword.compare("LAPSE_RATE_PRCP") == 0) {
                this->lapse_rate_prcp->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("DRY_LAPSE_RATE_AIRT") == 0) {
                this->dry_lapse_rate_airt->value = atof(value.c_str() );
				key_ok = 1;
            }
            
            if (keyword.compare("WET_LAPSE_RATE_AIRT") == 0) {
                this->wet_lapse_rate_airt->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("RAINCORR") == 0) {
                this->rain_corr->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SNOWCORR") == 0) {
                this->snow_corr->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_RAINCORR") == 0) {
                this->slope_rain_corr->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("SLOPE_SNOWCORR") == 0) {
                this->slope_snow_corr->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("BETA_SM") == 0) {
                this->beta_sm->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("RAINSNOW_SLOPE") == 0) {
                this->rainsnow_slope->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("RAINSNOW_THRESHOLD") == 0) {
                this->rainsnow_thresh->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_FREEZE") == 0) {
                this->thresholdFreeze->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_MELT") == 0) {
                this->thresholdMelt->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("REFREEZE_EFFICIENCY") == 0) {
                this->refreezeEfficiency->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("DEGREEDAY_FACTOR") == 0) {
                this->degreeDayFactor->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("RADIATION_MELT_FACTOR") == 0) {
                this->radiation_melt_factor->value = atof(value.c_str() );
			    key_ok = 1;
            }


            if (keyword.compare("MAXLIQUID_FRACTION") == 0) {
                this->maxLiquidFraction->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("FIELD_CAPACITY") == 0) {
                this->field_capacity->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("SLOPE_ET_POT") == 0) {
                this->slope_et_pot->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("THRESHOLD_ET_POT") == 0) {
                this->threshold_et_pot->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("SWE_SLOPE_ET_POT") == 0) {
                this->swe_slope_et_pot->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("SWE_THRESHOLD_ET_POT") == 0) {
                this->swe_threshold_et_pot->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("SCALING_AIRT_ET_POT") == 0) {
                this->scaling_airt_et_pot->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("CATCHMENT_AREA") == 0) {
                this->catchment_area = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("LINRES_POWPAR") == 0) {
                this->linres_powpar->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("LINRES_K") == 0) {
                this->linres_K->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("LINRES_HSCALE") == 0) {
                this->linres_Hscale->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("PERCOLATION") == 0) {
                this->percolation->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("KLZ") == 0) {
                this->klz->value = atof(value.c_str() );
				key_ok = 1;
            }

            if (keyword.compare("LINRES_K_ROUTING") == 0) {
                this->linres_K_routing->value = atof(value.c_str() );
				key_ok = 1;
            }


	        // double weight_invdist_vs_station;
            // We use two interpolation techniques - INVDDIST and/or user defined catchment average station weights 
            // This parameter defines the weigthing between the two methods 0.4, means 0.4 on invdist and 0.6 on station weights.
            // PRCP_WEIGHT_INVDIST_VS_STATION 0.4
            if (keyword.compare("PRCP_WEIGHT_INVDIST_VS_STATION") == 0) {
                 this->prcp_weight_invdist_vs_station->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("TAVG_WEIGHT_INVDIST_VS_STATION") == 0) {
                 this->tavg_weight_invdist_vs_station->value = atof(value.c_str() );
			    key_ok = 1;
            }

            if (keyword.compare("WEIGHTS_PRCP_STATIONS") == 0) {
                this->param_prcpstatlist[0]->value = atof(value.c_str());
                // weights_prcp_stations[0] = atof(value.c_str() );
                // We now need to read in the rest of the weights. 
                size_t cols = line_obj.calcNrCols(&line);

                //printf("We found %lu number of cols \n", cols);
                //printf("gconfig->n_closest_stations_prcp = %lu\n", gconfig->n_closest_stations_prcp);

                if( (cols+1) != gconfig->n_closest_stations_prcp) {
				    printf("HOUSTON: We have a problem with the number of PRCP weights. Have you changed number of stations?\n");
                    cout << whole_line << endl;
				    printf("Exiting program\n");
                    printf("Reading file:  %s\n", paramfile.c_str() );
                    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		            exit(EXIT_FAILURE);
                }

                for(size_t c = 0; c < cols; c++) {
                    value = line_obj.extractNextElementFromLine(&line);
                    this->param_prcpstatlist[c+1]->value = atof(value.c_str() );
                }

			    key_ok = 1;
            }

            if (keyword.compare("WEIGHTS_AIRT_STATIONS") == 0) {
                this->param_airtstatlist[0]->value = atof(value.c_str() );
                // We now need to read in the rest of the weights. 
                size_t cols = line_obj.calcNrCols(&line);

                if( (cols+1) != gconfig->n_closest_stations_airt) {
				    printf("HOUSTON: We have a problem with the AIRT weights \n");
				    printf("Exiting program\n");
                    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		            exit(EXIT_FAILURE);
                }

                for(size_t c = 0; c < cols; c++) {
                    value = line_obj.extractNextElementFromLine(&line);
                    this->param_airtstatlist[c+1]->value = atof(value.c_str() );
                }

			    key_ok = 1;
            }

			if(key_ok == 0) {
                cout << "ERROR: Finding bad input in the parameterfile " << paramfile << "\n";
				printf("ERROR:  Keyword :%s: not recogized\n", keyword.c_str() );
				printf("Exiting program\n");
                printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		        exit(EXIT_FAILURE);
			}
        } else if( line.compare(0, 17, "# MODEL_SETTINGS ") == 0 ) {
            // Header written by calibration: the model settings the parameters in this file belong to.
            file_model_settings = line.substr(17);
        }
    }
    myfile.close();
    CheckModelSettings(paramfile, gconfig);
};
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
// If the parameter file has a "# MODEL_SETTINGS" header, we warn when the active model settings differ from it.
// Parameters are only valid for the model they were calibrated for. SMOOTH_PRESET is not compared because the
// individual keys already show the effective settings. The warning is printed once per run.
void GlobalParam::CheckModelSettings(const string &paramfile, const GlobalConfig *gconfig) {

    static bool warned = false;
    if(warned || file_model_settings.empty() || gconfig == NULL) return;

    auto split = [](const string &text) {
        std::map<string, string> m;
        std::istringstream ss(text);
        string tok;
        while(ss >> tok) {
            size_t eq = tok.find('=');
            if(eq != string::npos) m[tok.substr(0, eq)] = tok.substr(eq + 1);
        }
        return m;
    };
    std::map<string, string> in_file = split(file_model_settings);
    std::map<string, string> active  = split(gconfig->ModelSettingsSummary());

    // A width or exponent only matters when its switch is on, so it is only compared when the switch is on in both.
    static const std::map<string, string> switch_of = {
        {"SMOOTH_EPS", "SMOOTH_SOIL"}, {"SMOOTH_ETPOT_WIDTH", "SMOOTH_ETPOT"}, {"SMOOTH_LAPSE_WIDTH", "SMOOTH_LAPSE"},
        {"SMOOTH_CAPS_N", "SMOOTH_CAPS"}, {"SMOOTH_SNOW_EPS", "SMOOTH_SNOW"}, {"SMOOTH_SNOW_N", "SMOOTH_SNOW"},
        {"SMOOTH_FORCING_EPS", "SMOOTH_FORCING"}, {"SMOOTH_FORCING_WIDTH", "SMOOTH_FORCING"}
    };

    vector<string> diffs;
    for(auto &kv : in_file) {
        if(kv.first == "SMOOTH_PRESET") continue;
        auto it = active.find(kv.first);
        if(it == active.end() || it->second == kv.second) continue;
        auto sw = switch_of.find(kv.first);
        if(sw != switch_of.end()) {
            auto sf = in_file.find(sw->second);
            auto sa = active.find(sw->second);
            if(sf == in_file.end() || sa == active.end() || sf->second == "0" || sa->second == "0") continue;
        }
        diffs.push_back(kv.first + ": parameter file " + kv.second + ", active " + it->second);
    }
    if(!diffs.empty()) {
        warned = true;
        printf("WARNING: the parameters in %s were calibrated for different model settings than the ones in use.\n", paramfile.c_str());
        for(const string &d : diffs) printf("WARNING:   %s\n", d.c_str());
        printf("WARNING: The results can differ noticeably from the calibrated model. Check ad_config.txt and the config file.\n");
    }
}
