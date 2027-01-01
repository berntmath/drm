/********************************************************************************
Project:      The Distributed Regression Model (DRM) 
Filename:     Drm.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose: 
The main entry point for the Distributed Regression Model (DRM) program. 
It handles reading the configuration file, initializing the necessary components, 
and executing the simulation or calibration routines based on the specified mode.

********************************************************************************/


#include "Drm.h"
#include "Matrix.h"
#include <chrono>
#include <thread>


int main(int argc, char *argv[]) {

    GlobalConfig *gconfig;
	MetData *metdata;
	Catchment *onecatch;
	Mode *mode;

	// Runtime tracker to measure the total runtime of the program
	// This will print the runtime in milliseconds when the program exits.
	struct RuntimeTracker {
		std::chrono::steady_clock::time_point start{std::chrono::steady_clock::now()};
		~RuntimeTracker() {
			const auto stop = std::chrono::steady_clock::now();
			const auto elapsedMs = std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count();
			std::cout << "Program runtime (s): " << elapsedMs / 1000.0 << std::endl;
			std::cout << "Program runtime (min): " << elapsedMs / 60000.0 << std::endl;
			std::cout << "Program runtime (hours): " << elapsedMs / 3600000.0 << std::endl;
		}
	} runtimeTracker;

	cout << "##########################################################" << endl;
    cout << "# The Distributed Regression Model (DRM) " << endl;
	cout << "# VERSION:           " << VERSION << endl;
    cout << "# VERSION_DATE:      " << VERSION_DATE << endl;
	cout << "##########################################################" << endl;

	if (argc != 2) {
        printf("Not correct number of commandline arguments\n\n");
        printf("USAGE: drm.exe ConfigFile.txt\n");
        exit(EXIT_FAILURE);
    }

	gconfig               = new GlobalConfig();
	gconfig->globalfile   = string(argv[1]);
	//gconfig->globalfile   = "drm_config.txt";

	gconfig->readGlobalFile();


    if (gconfig->mode_test_snow2l) {
		printf("TEST_SNOW2L TRUE \n");
		printf("obs_swe_file = %s\n", gconfig->obs_swe_file.c_str());
		printf("dt = %zu\n", gconfig->dt);
		if(gconfig->dt != 3600) {
			printf("Error: dt is not equal to 3600 in TEST_SNOW2L mode. \n");
			exit(EXIT_FAILURE);
		}
		Snow2L *snow2l = new Snow2L(gconfig);
		snow2l->RunSnow2LTest();
		delete snow2l;
		exit(0);
	}

    gconfig->DiagnoseAndPrepare();

    if((gconfig->mode_calibration || gconfig->multires_calibration) &&
       (gconfig->existStartStateFile || gconfig->existEndStateFile)) {
    	fprintf(stderr, "ERROR: STARTSTATEFILE and ENDSTATEFILE are supported only in simulation mode\n");
    	exit(EXIT_FAILURE);
    }
	if(gconfig->existStartStateFile || gconfig->existEndStateFile) {
		try {
			gconfig->ValidateStateFileTime();
		} catch(const std::runtime_error &error) {
			fprintf(stderr, "ERROR: %s\n", error.what());
			exit(EXIT_FAILURE);
		}
	}

	// Sampling metoder 
	// Random uniform sampling
	// Bayesian Random sampling
	// Latin Hypercube Sampling (LHS) 
	// Sobol low-discrepancy sampling,
	// Morris Elementary Effects sampling.
	// Differential Evolution (optimization) 

	if(gconfig->multires_calibration) {
		Multires *multires = new Multires(gconfig);
		multires->CalibrateMultires();
		delete multires;
		cout << "Multiresolution calibration completed. Exiting program. " << endl;
		return 0;
	}
	
	metdata = new MetData(gconfig);
	metdata->readMetData();

	// We make one gconfig object prepped for different spatial resolutions (1km, 2km, 5km, 10km)
	// The cellfiles are pre-processed with Python before DRM is run. So they are external inputs. 
	// We then start calibrating on the 10 km resolution, then 5km, 2km and finally 1km.
	// We do a spatial transfer of the parameters from the coarse resolution to the finer resolution
	// We can also study how the different parametersets perform at different resolutions.
	// We do inital calibration to identify poor parameter regions in the bayesian search methods. 
	// We investigate the spatial sensitivity of parameters. We do this by testing the 
	// same parameters for 1km, 2km, 5km 10km.


	if(gconfig->mode_simulation && gconfig->mode_calibration) {
		printf("Error: You cannot have both SIMULATION and CALIBRATION mode on at the same time. \n"); 
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}



	if(gconfig->mode_simulation) {

		cout << (gconfig->mode_smooth_simulation ? "Starting SMOOTH SIMULATION mode. " : "Starting SIMULATION mode. ") << endl;

    	try {
			onecatch = new Catchment(gconfig, 0);
    	} catch(std::bad_alloc& exc) {
        	printf("Error: Memory allocation failed. \n"); 
	    	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        	exit(EXIT_FAILURE);
    	}

		// The smooth simulation must use exactly the settings the adjoint calibration supports.
		if(gconfig->mode_smooth_simulation) {
			Adjoint adj(onecatch, gconfig);
			string reason;
			if(!adj.CheckSupported(reason)) {
				printf("Error: MODE_SMOOTH_SIMULATION requires the smooth model used by the adjoint calibration: %s\n", reason.c_str());
				exit(EXIT_FAILURE);
			}
			gconfig->PrintModelSettings();
		}

		onecatch->ReadGridCellFile();
		onecatch->CalcCatchmentCenter();
		onecatch->SelectMetData(metdata);

		if(gconfig->use_radiation_data) {
			printf("Using radiation data \n");
		}

		if(gconfig->flownet_routing) {
			printf("WORK IN PROGRESS FLOWNET_ROUTING\n");
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE);
		}

		// Check for elevation zones
		//if(gconfig->n_elevation_zones > 0) {
		//	printf("WORK IN PROGRESS   gconfig->n_elevation_zones > 0   \n");
		//	printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		//	// exit(EXIT_FAILURE);
		//}

		onecatch->InitGridCells();

		if(gconfig->existStartStateFile) {
			try {
				onecatch->ReadStartStateFile();
			} catch(const std::exception &error) {
				fprintf(stderr, "ERROR: Cannot read start state: %s\n", error.what());
				exit(EXIT_FAILURE);
			}
		}
		

		onecatch->ReadObservedRunoff(gconfig->obs_runoff_filename);
		Adjoint adjoint(onecatch, gconfig);
		string adjoint_reason;
		const bool check_adjoint = gconfig->check_parameter_gradient > 0.0;
		const bool adjoint_supported = check_adjoint && adjoint.CheckSupported(adjoint_reason);
		if(adjoint_supported) adjoint.SnapshotInitialStates();

		onecatch->Simulate();
		if(gconfig->existEndStateFile) {
			try {
				onecatch->WriteEndStatefile();
			} catch(const std::exception &error) {
				fprintf(stderr, "ERROR: Cannot write end state: %s\n", error.what());
				exit(EXIT_FAILURE);
			}
		}

		if(gconfig->branch_counters) {
			const BranchCounters &b = BC();
			auto pr = [&](const char *name, unsigned long long v, unsigned long long of) {
				printf("BRANCH %-28s %12llu  (%6.2f %% of %llu)\n", name, v, of > 0 ? 100.0 * double(v) / double(of) : 0.0, of);
			};
			printf("BRANCH ---- cell-days = %llu\n", b.n_days);
			pr("snow_present(ice>0)", b.snow_present, b.n_days);
			pr("cold_build", b.cold_build, b.n_days);
			pr("refreeze(cold>0,liquid>0)", b.refreeze_any, b.n_days);
			pr("  of which cold>liquid", b.refreeze_full, b.refreeze_any);
			pr("melt_active(airt>=thr)", b.melt_active, b.n_days);
			pr("  melt fully absorbed by cold", b.melt_cold_absorbs, b.melt_active);
			pr("  melt partly absorbed by cold", b.melt_cold_partial, b.melt_active);
			pr("  melt capped by ice (ice>0)", b.melt_ice_cap, b.melt_active);
			pr("release from snow (ice>0)", b.release_active, b.snow_present);
			pr("liquid retained (ice>0)", b.release_retained, b.snow_present);
			pr("rainmelt_pos", b.rainmelt_pos, b.n_days);
			pr("direct_runoff_active", b.direct_runoff_active, b.rainmelt_pos);
			pr("soil_zero", b.soil_zero, b.n_days);
			pr("soil_branch1(rm>deficit)", b.soil_branch1, b.rainmelt_pos);
			pr("soil_band(jump region)", b.soil_band, b.rainmelt_pos);
			pr("et_pot_pos", b.et_pot_pos, b.n_days);
			pr("et_cap(ETact>sm)", b.et_cap, b.et_pot_pos);
			pr("soil_above_fc_after_et", b.soil_above_fc_after_et, b.n_days);
			pr("dUZ_pos", b.dUZ_pos, b.n_days);
			pr("linres_pos", b.linres_pos, b.n_days);
			pr("perc_limited_by_param", b.perc_by_param, b.linres_pos);
			pr("perc_limited_by_linres", b.perc_by_linres, b.linres_pos);
			pr("Q_cap(Qpot>linres)", b.Q_cap, b.sum_linres_n);
			pr("Q_pos(linres>0 at Q)", b.Q_pos, b.sum_linres_n);
			printf("BRANCH linres before Q: mean = %.4f mm, max = %.4f mm\n", b.sum_linres_n ? b.sum_linres / double(b.sum_linres_n) : 0.0, b.max_linres);
			pr("lz_active", b.lz_days, b.n_days);
			pr("lz_et_cap", b.lz_et_cap, b.lz_days);
			pr("lz_Qlz_cap", b.lz_Qlz_cap, b.lz_days);
			pr("prcp lapse clamp (new_prcp<0)", b.prcp_lapse_clamped, b.prcp_lapse_n);
			pr("dry station + positive lapse", b.prcp_lapse_drizzle, b.prcp_lapse_n);
			pr("drizzle created at dry station", b.prcp_lapse_created, b.prcp_lapse_n);
		}

		cout << "Calculating objective functions... " << endl;
		
		onecatch->PrepareObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		onecatch->FindObsQpercentile(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, 10.0);
		onecatch->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		onecatch->PrintObjectiveFunctions();

		if(gconfig->check_objective_gradient > 0) {
			onecatch->CheckObjectiveGradient(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, gconfig->check_objective_gradient);
		}

		if(gconfig->check_parameter_gradient > 0.0) {
			if(adjoint_supported) {
				adjoint.CheckAgainstFiniteDifferences(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, gconfig->check_parameter_gradient);
			} else {
				printf("CHECK_PARAMETER_GRADIENT: the adjoint does not support the current settings: %s\n", adjoint_reason.c_str());
			}
		}


		/* 

		For testing of functionality needed in CPPYY. 

		printf("Nr of parameters to investigate = %lu\n", onecatch->param->allparamlist.size() );
		// Allocate memory for a double array with 48 elements using a pointer
		double* myrandom_weights = new double[onecatch->param->allparamlist.size()];
		double obj_best = -1*NUM_NOT_INITIALIZED;
		size_t n_runs = 1;
		for(size_t r = 0; r < n_runs; r++) {
			// Set each element in the array to a random value between 0 and 1
			for (size_t i = 0; i < onecatch->param->allparamlist.size(); i++) {
				myrandom_weights[i] = static_cast<double>(rand()) / RAND_MAX;
			}
			onecatch->SetParametersFrom01(myrandom_weights, onecatch->param->allparamlist.size());
			onecatch->InitGridCells();
			onecatch->Simulate();
			double obj = onecatch->CalcOneObjectiveFunction( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			if(obj > obj_best) {
				obj_best = obj;
			}
			if(r % 100 == 0) {
				cout << "Completed " << r << " out of " << n_runs << ", best_obj = " << obj_best << endl;
			}
		}
		cout << " Best objective function value after random search: " << obj_best << endl;
		delete [] myrandom_weights;
		*/
			

		cout << "Writing output... " << endl;
		onecatch->WriteOutputFile();
		
		if(gconfig->calc_objective_functions) {
			onecatch->ReadObservedRunoff(gconfig->obs_runoff_filename);
			onecatch->PrepareObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

			// The number 10.0 here sets the lower q_percentile to be the lowest 10 % of the observed streamflow data 
			// This is used to calculate the q_percentile level in m3/s.
			onecatch->FindObsQpercentile(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, 10.0);
			onecatch->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			onecatch->CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

			if(gconfig->verbose) {
				onecatch->PrintObjectiveFunctions();
			}
			
			onecatch->WriteObjectiveResults(gconfig->outputdir + "calibration_results.txt", gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
			onecatch->PrepareObjectiveFunctions( gconfig->str_startdate_validation, gconfig->str_enddate_validation);
			onecatch->CalcObjectiveFunctions( gconfig->str_startdate_validation, gconfig->str_enddate_validation);
			onecatch->WriteObjectiveResults(gconfig->outputdir + "validation_results.txt", gconfig->str_startdate_validation , gconfig->str_enddate_validation);

			if(gconfig->verbose) {
				onecatch->PrintObjectiveFunctions();
			}
			// We can only calculate the gradient if we have the observed data
			// onecatch->CalcGradient(gconfig->str_startdate_validation, gconfig->str_enddate_validation);
			onecatch->WriteSelectedAIRT_stations(gconfig->outputdir + "airt_statlist.txt");
			onecatch->WriteSelectedPRCP_stations(gconfig->outputdir + "prcp_statlist.txt");
			onecatch->WriteSelectedPRCPData(gconfig->outputdir + "rawdata_prcp.txt");
			onecatch->WriteSelectedAIRTData(gconfig->outputdir + "rawdata_airt.txt");
			
		}
		delete onecatch;
    }

	if(gconfig->mode_calibration) {
		mode = new Mode(gconfig, metdata);
		// Startstate file cannot be used during calibration. We reset the gridcells initial states to hardcoded values each time.
		// If we use a warmup periode for ~5 years, this problem dissapears, but runtime is longer.
		// This can be fixed in the future by saving the startstate in a class, and overwrite the gridcells with these values. 
		// This is on the TO DO list.
		
	 	mode->Calibrate();
		
		delete mode;
	}


	if(gconfig->mode_regioncal) {
        printf("MODE:  REGIONCAL   WORK IN PROGRESS \n"); 
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
	}

	if(gconfig->mode_ungauged) {
		// Same as simulation, but no observed data and no calculation of objective functions 
        printf("MODE:  UNGAUGED  is the same as SIMULATION but turn of objective functions\n");
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
	}


	delete metdata;
	delete gconfig;

	return 0;
}
// End main
