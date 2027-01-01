/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     regioncal.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Coordinates regional simulation and calibration work.

********************************************************************************/


#include "Drm.h"

//----------------------------------------------------------------
void execSimulation(Catchment *catchment, size_t idnr ) {
    std::cout << "thread idnr = " << idnr << std::endl;
	catchment->Simulate();

}
//----------------------------------------------------------------


RegionCal::RegionCal() { };

RegionCal::RegionCal(GlobalConfig *gconfig) {

		this->gconfig = gconfig;
        try {
			metdata = new MetData(gconfig);
        }
        catch(std::bad_alloc& exc) {
            printf("Error: Memory allocation failed. \n"); 
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
        }
		printf("WORK IN PROGRESS\n");
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);

		metdata->readMetData();
		gconfig->stps = metdata->getStps();

        try {
			globeconfigs = new GlobalConfig*[gconfig->n_models];
        }
        catch(std::bad_alloc& exc) {
            printf("Error: Memory allocation failed. \n"); 
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
        }

		// We need to make an array of GlobalConfigs
		for(size_t c = 0; c < gconfig->n_models; c++) {
	        try {
				globeconfigs[c] = new GlobalConfig();
        	}
        	catch(std::bad_alloc& exc) {
            	printf("Error: Memory allocation failed. \n"); 
		    	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            	exit(EXIT_FAILURE);
        	}
			
			// Generate the name of the local global config file
			string gfile        = gconfig->modeldir + gconfig->vec_modelnames[c] + "/drm_config.txt";
			string paramfile    = gconfig->modeldir + gconfig->vec_modelnames[c] + "/param.txt";
			string gcellfile    = "./celldata_txt/" + gconfig->vec_modelnames[c] + "_cell_data.txt";
			string runofffile   = gconfig->modeldir + gconfig->vec_modelnames[c] + "/obs_runoff.txt";
			globeconfigs[c]->globalfile = gfile;
			globeconfigs[c]->readGlobalFile();
			globeconfigs[c]->paramfile = paramfile;
			globeconfigs[c]->stps = gconfig->stps;
			globeconfigs[c]->gridcellfile = gcellfile;
			globeconfigs[c]->obs_runoff_filename = runofffile;
		}

	    try {
			param      = new GlobalParam(gconfig);
			best_param = new GlobalParam(gconfig);
			gparam     = new GlobalParam(gconfig);
        }
        catch(std::bad_alloc& exc) {
           	printf("Error: Memory allocation failed. \n"); 
		   	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
           	exit(EXIT_FAILURE);
        }
	
		param->readParamFile(globeconfigs[0]->paramfile, globeconfigs[0]);
		param->n_closest_stations_airt = gconfig->n_closest_stations_airt;
		param->n_closest_stations_prcp = gconfig->n_closest_stations_prcp;

		best_param->readParamFile(globeconfigs[0]->paramfile, globeconfigs[0]);
		best_param->n_closest_stations_airt = gconfig->n_closest_stations_airt;
		best_param->n_closest_stations_prcp = gconfig->n_closest_stations_prcp;

		gparam->readParamFile(gconfig->paramfile, gconfig);

		// size_t n_params = param->paramlist.size() + param->n_closest_stations_airt + param->n_closest_stations_prcp + NR_OBJECTIVE_CRITERIA;

		globecatch = new Catchment*[gconfig->n_models];

		for(size_t c = 0; c < gconfig->n_models; c++) {
			size_t myseed = std::chrono::system_clock::now().time_since_epoch().count();


			printf("WORK IN PROGRESS\n");
			printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        	exit(EXIT_FAILURE);


			//globecatch[c] = new Catchment(globeconfigs[c], myseed  , n_params, 1, false);  // Using low memory gridcells 
			globecatch[c] = new Catchment(globeconfigs[c], myseed );  // Using low memory gridcells 

			// cout << "gridcellfile = " << globeconfigs[c]->gridcellfile << endl;
			globecatch[c]->findNrGridCells();
			// printf("Nr of gridcells = %lu\n",   globecatch[c]->n_gridcells );
			globecatch[c]->allocateGriCells();
			globecatch[c]->ReadGridCellFile();
			globecatch[c]->CalcCatchmentCenter();
			globecatch[c]->SelectMetData(metdata);
			globecatch[c]->ReadObservedRunoff(globeconfigs[c]->obs_runoff_filename);
		} 
}

RegionCal::~RegionCal() {
	gconfig = NULL; 
}

/////////////////////////////////////////////////////////////////////////////////////
void RegionCal::run(){

	printf("RUN\n");

	// We set the pointers in all catchments to point to gparam;
	//for(size_t c = 0; c < gconfig->n_models; c++) {
	//	globecatch[c]->param = gparam;  // This will cause a memory leak..... we ignore for now..... BAD BAD  - POC!?
	//}

	// We now simulate and calculate objective functions.
	for(size_t c = 0; c < gconfig->n_models; c++) {
		globecatch[c]->Simulate();
		globecatch[c]->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		//cout << gconfig->vec_modelnames[c] << " " << " calib_steps = " << globecatch[c]->calib_stps <<  endl; 
		//globecatch[c]->PrintObjectiveFunctions();
		// globeconfigs[c]->outputfilname = 
		// globecatch[c]->WriteOutputFile();
	}

	/*
	// We aggregate simulated and observed runoff for all catchments in catch 0. 
	for(size_t c = 1; c < gconfig->n_models; c++) {
		for (size_t t = 0; t < globecatch[0]->calib_stps ; t++    ) {
			globecatch[0]->help_gc->t_obs_runoff[t] += globecatch[c]->help_gc->t_obs_runoff[t];
			globecatch[0]->help_gc->t_runoff[t]     += globecatch[c]->help_gc->t_runoff[t];

		}
	}
	*/


	//for (size_t t = 0; t < globecatch[0]->calib_stps; t++ ) {
	//	printf("%.4f %.4f\n",  globecatch[0]->help_gc->t_obs_runoff[t], globecatch[0]->help_gc->t_runoff[t]);
	//}

	std::vector<thread> threads(gconfig->n_threads);
    std::thread myThreads[MAX_NR_THREADS];
	printf("bayesian_epochs = %lu \n",  gconfig->bayesian_epochs);
	printf("gradient_epochs = %lu \n",  gconfig->gradient_epochs);

	// We set the pointers in all catchments to point to catchment[0].
	for(size_t c = 1; c < gconfig->n_models; c++) {
		globecatch[c]->param = globecatch[0]->param;  // This will cause a memory leak..... we ignore for now..... BAD BAD  - POC!?
	}

	double best_obj = -99;

	gconfig->bayesian_epochs = 3;

	double avg_obj = 0.0;
	for (size_t e = 0; e < gconfig->bayesian_epochs; e++) {

		avg_obj = 0.0;
		globecatch[0]->SampleParameters();
		// size_t threads_started = 0;
		printf("nr_models       = %lu\n",    gconfig->n_models);

		/*
		while(threads_started < gconfig->n_models) { 

			size_t we_can_start =  gconfig->n_models - threads_started;

			if(we_can_start > gconfig->n_threads) {
				we_can_start = gconfig->n_threads;
			}

			if(we_can_start > gconfig->n_models) {
				we_can_start = gconfig->n_models;
			}

			// How many can we start?
			printf("n_threads       = %lu \n",  gconfig->n_threads);
			printf("nr_models       = %lu\n",    gconfig->n_models);
			printf("threads_started = %lu\n",    threads_started );
			printf("we_can_start    = %lu\n", we_can_start);

    		for (size_t i = 0; i < we_can_start; i++) {
				printf("Starting thread i = %lu\n", i );
				myThreads[i] = std::thread(execSimulation, globecatch[threads_started], i);
				threads_started++;
			}
    		for (size_t i = 0; i < we_can_start; i++) {
				printf("joining thread %lu\n", i);
	        	myThreads[i].join();
	    	}

		}
		exit(0);
		*/


		for(size_t c = 0; c < gconfig->n_models; c++) {
			globecatch[c]->Simulate();
			globecatch[c]->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			printf("c=%lu  %s  %.4f \n", c, gconfig->vec_modelnames[c].c_str()  ,  globecatch[c]->GetObjectiveValue());
			avg_obj += globecatch[c]->GetObjectiveValue();
		}

		avg_obj = avg_obj/gconfig->n_models;
		
		if(avg_obj > best_obj) {
			best_obj = avg_obj;
			// We save the best parameters here
			// best_param->n_closest_stations_prcp
			for(size_t  p = 0; p < globecatch[0]->param->allparamlist.size(); p++) {
				best_param->allparamlist[p]->value = globecatch[0]->param->allparamlist[p]->value;
			}
		}
		printf("e= [%lu / %lu] uavg_obj = %.4f     best_obj = %.4f \n", e, gconfig->bayesian_epochs, avg_obj, best_obj );

	}

	// Set the parameters back to catch 0 
	for(size_t  p = 0; p < globecatch[0]->param->allparamlist.size(); p++) {
		globecatch[0]->param->allparamlist[p]->value = best_param->allparamlist[p]->value;
	}

	avg_obj = 0.0;
	for(size_t c = 0; c < gconfig->n_models; c++) {
		globecatch[c]->Simulate();
		globecatch[c]->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		avg_obj += globecatch[c]->GetObjectiveValue();
	}
	avg_obj = avg_obj/gconfig->n_models;

	globecatch[0]->WriteParameterFile("newpars_regioncal.txt");

	printf("FINAL avg_obj = %.4f     best_obj = %.4f \n\n", avg_obj, best_obj );


};
/////////////////////////////////////////////////////////////////////////////////////
void RegionCal::SimulateAllCatchments() {

	printf("Hello \n");



}
