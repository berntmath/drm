/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Mode.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Runs the configured simulation, calibration, or other model operating mode.

********************************************************************************/
 
#include "Drm.h"
#include "Matrix.h"
#include <chrono>
#include <iomanip>
#include <locale>
#include <thread>

namespace {
void WriteCsvText(std::ostream &output, const string &value) {
	output << '"';
	for(char c : value) {
		if(c == '"') output << '"';
		output << c;
	}
	output << '"';
}
}

//----------------------------------------------------------------
void exec(Catchment *catchment, size_t idnr ) {
	catchment->RunCalibration();
}
//----------------------------------------------------------------

//----------------------------------------------------------------
void multiGrad(Catchment *catchment, size_t param_nr ) {
	catchment->RunMultiGradientCalibration(param_nr);
}
//----------------------------------------------------------------

Mode::Mode(GlobalConfig *gconfig){};

//------------------------------------------------------------------
Mode::Mode(GlobalConfig *gconfig, MetData *metdata ) {

	this->gconfig = gconfig;
	this->metdata = metdata;
	if(gconfig->mode_calibration && gconfig->de_generations > 0) {
		if(gconfig->enum_objective_criteria != KGE && gconfig->enum_objective_criteria != NSE) {
			fprintf(stderr, "ERROR: Differential Evolution supports only KGE and NSE\n");
			exit(EXIT_FAILURE);
		}
		if(gconfig->de_population_size < 4 || !std::isfinite(gconfig->de_mutation_factor) ||
		   gconfig->de_mutation_factor <= 0.0 || gconfig->de_mutation_factor > 2.0 ||
		   !std::isfinite(gconfig->de_crossover_rate) ||
		   gconfig->de_crossover_rate < 0.0 || gconfig->de_crossover_rate > 1.0) {
			fprintf(stderr, "ERROR: invalid Differential Evolution settings\n");
			exit(EXIT_FAILURE);
		}
	}
	if(gconfig->mode_calibration && gconfig->morris_trajectories > 0) {
		if(gconfig->morris_levels < 4 || gconfig->morris_levels % 2 != 0 ||
		   static_cast<std::uint64_t>(gconfig->morris_levels) >
		       (std::uint64_t(1) << std::numeric_limits<double>::digits)) {
			fprintf(stderr, "ERROR: MORRIS_LEVELS must be even and between 4 and 2^53\n");
			exit(EXIT_FAILURE);
		}
		if(gconfig->n_threads == 0) {
			fprintf(stderr, "ERROR: Morris requires N_THREADS to be at least 1\n");
			exit(EXIT_FAILURE);
		}
		if(gconfig->n_threads > 1 && gconfig->branch_counters) {
			fprintf(stderr, "ERROR: parallel Morris requires BRANCH_COUNTERS 0\n");
			exit(EXIT_FAILURE);
		}
	}
	if(gconfig->mode_calibration && gconfig->sobol_samples > 0 && gconfig->n_threads == 0) {
		fprintf(stderr, "ERROR: Sobol requires N_THREADS to be at least 1\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->sobol_samples > 1 &&
	   gconfig->n_threads > 1 && gconfig->branch_counters) {
		fprintf(stderr, "ERROR: parallel Sobol requires BRANCH_COUNTERS 0\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->lhs_samples > 0 && gconfig->n_threads == 0) {
		fprintf(stderr, "ERROR: LHS requires N_THREADS to be at least 1\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->lhs_samples > 1 &&
	   gconfig->n_threads > 1 && gconfig->branch_counters) {
		fprintf(stderr, "ERROR: parallel LHS requires BRANCH_COUNTERS 0\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->n_threads == 0) {
		fprintf(stderr, "ERROR: calibration requires N_THREADS to be at least 1\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->bayesian_epochs > 0 &&
	   gconfig->n_parametersets_pr_catchment == 0) {
		fprintf(stderr, "ERROR: Bayesian search requires N_PARAMETERSETS_PR_CATCHMENT to be at least 1\n");
		exit(EXIT_FAILURE);
	}
	if(gconfig->mode_calibration && gconfig->n_threads > 1 && gconfig->branch_counters &&
	   (gconfig->bayesian_epochs > 0 || gconfig->gradient_epochs > 0 || gconfig->de_generations > 0)) {
		fprintf(stderr, "ERROR: parallel Bayesian, DE or gradient calibration requires BRANCH_COUNTERS 0\n");
		exit(EXIT_FAILURE);
	}

	// Param 
	this->param = new GlobalParam(gconfig);
	param->readParamFile(gconfig->paramfile, gconfig);
	param->DiagnoseAllParams();

	for(Param *par : param->paramlist)  {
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

	rng = new RNG();
	rng->rng_seed();  // We use this to make new seed numbers that is used inside each new thread we are making. 

	best_param = new GlobalParam(gconfig);
	best_param->readParamFile(gconfig->paramfile, gconfig);

	global_best_param = new GlobalParam(gconfig);
	global_best_param->readParamFile(gconfig->paramfile, gconfig);


    try {
		// Allocate one new catchment pr thread 
		catchments = new Catchment*[gconfig->n_threads];
		help_catch = new Catchment(gconfig, rng->getUnsignedLongInt());
		for(size_t g = 0; g < gconfig->n_threads; g++) {
			catchments[g] = new Catchment(gconfig, rng->getUnsignedLongInt() );
		}
    }
    catch(std::bad_alloc& exc) {
        printf("Error: Memory allocation failed. \n"); 
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }
	
	for(size_t g = 0; g < gconfig->n_threads; g++) {
		catchments[g]->ReadGridCellFile();
		catchments[g]->CalcCatchmentCenter();
		catchments[g]->SelectMetData(metdata);
		catchments[g]->ReadObservedRunoff(gconfig->obs_runoff_filename);
		catchments[g]->FindObsQpercentile(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, 10.0);
	}

}
//------------------------------------------------------------------

//------------------------------------------------------------------
Mode::~Mode() {
	delete this->param;
	delete this->rng;
	delete this->best_param;
	delete this->global_best_param;

	for(size_t g = 0; g < gconfig->n_threads; g++) {
		delete catchments[g];
	}
	delete [] catchments;

	this->metdata = NULL;
	delete help_catch;
	this->gconfig = NULL;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
// We have only one thread available. 
// We look for the most sensitive parameter and use that in next epoch.
void Mode::OneThreadGradientSearch() {

	//printf("OneThreadGradientSearch() \n");

	size_t idx_best_param = 0;
	double best_so_far = -1*NUM_NOT_INITIALIZED;

	for (size_t e = 0; e < gconfig->gradient_epochs; e++) {
		//cout << "GRADIENT_EPOCH e=" << e << " [" << gconfig->gradient_epochs << "] " << endl;

		for(size_t  p = 0; p < catchments[0]->param->allparamlist.size(); p++) {
			//cout << "  Testing parameter " << p << " / " << catchments[0]->param->allparamlist.size() 
			//	 << " : " << catchments[0]->param->allparamlist[p]->name << endl;

			catchments[0]->RunMultiGradientCalibration(p);
			//printf("best_so_far = %.4f\n",  catchments[0]->param->allparamlist[p]->best_so_far);

			if( catchments[0]->param->allparamlist[p]->best_so_far  > best_so_far) {
				best_so_far  = catchments[0]->param->allparamlist[p]->best_so_far;
				idx_best_param = p;
			}
		}

		// We transfer the parameter that had most improvement. 
		// We are doing a one-at-a-time gradient search. 
		catchments[0]->param->allparamlist[idx_best_param]->value = catchments[0]->param->allparamlist[idx_best_param]->new_value;

		// double stepsize[5] = {0.001, 0.005, 0.01, 0.02, 0.05};
		// To check the number of elements in a C-style array like 'stepsize', you can use sizeof:
		size_t n_elements_stepsize = sizeof(catchments[0]->stepsize) / sizeof(catchments[0]->stepsize[0]);

		// printf("GRADIENT_EPOCH e=%lu [%lu] [r_catch= ] %s= %.4f\n", 
		//	e, gconfig->bayesian_epochs, 
		//	EnumToString(gconfig->enum_objective_criteria), 
		//	cal.global_best_objective );

		printf("GRADIENT_EPOCH e= %lu [%lu] ", e, gconfig->gradient_epochs);
		printf("stepsize= [");
		for(size_t s = 0; s < n_elements_stepsize; s++) {
			printf("%.3f ", catchments[0]->stepsize[s]);
		}
		printf("] ");
		printf("%s= %.4f\n", 
				EnumToString(gconfig->enum_objective_criteria), 
				catchments[0]->param->allparamlist[idx_best_param]->best_so_far );
		

	}


	catchments[0]->InitGridCells();
	catchments[0]->Simulate();
	catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	catchments[0]->WriteOutputFile();

	printf("FINAL RESULTS FOR OBJECTIVE FUNCTION:: %s = %.4f \n", gconfig->str_objective_criteria.c_str() ,  catchments[0]->GetObjectiveValue() );

	catchments[0]->PrintObjectiveFunctions();
	catchments[0]->WriteParameterFile(gconfig->output_paramfile);

	// catchments[0]->param->PrintAllParams();

	catchments[0]->WriteObjectiveResults("calibration_results.txt", 
		gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	
	catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_validation , gconfig->str_enddate_validation);

	catchments[0]->WriteObjectiveResults("validation_results.txt", 
		gconfig->str_startdate_validation , gconfig->str_enddate_validation);


};
//------------------------------------------------------------------

//------------------------------------------------------------------
// Gradient search with the adjoint gradient and L-BFGS in the [0,1] parameter space, starting from the parameters
// currently in catchments[0] (the best Bayesian set). All parameters move at the same time.
// The result is left in catchments[0]->param. Returns false without touching the parameters if the adjoint can not be used.
bool Mode::AdjointGradientSearch() {

	Catchment *cat = catchments[0];
	Adjoint adj(cat, gconfig);
	string reason;
	
	if(!adj.CheckSupported(reason)) {
		printf("GRADIENT_METHOD 1: the adjoint does not support the current settings (%s), using the finite difference search\n", reason.c_str());
		return false;
	}

	GlobalParam *gp = cat->param;
	const size_t n = gp->allparamlist.size();
	const string &startdate = gconfig->str_startdate_calibration;
	const string &enddate   = gconfig->str_enddate_calibration;

	vector<double> x0(n), x(n);
	vector<double> saved_values(n);
	for(size_t i = 0; i < n; i++) {
		Param *p = gp->allparamlist[i];
		saved_values[i] = p->value;
		x0[i] = (p->max > p->min) ? (p->value - p->min) / (p->max - p->min) : 0.0;
	}
	x = x0;

	const string history_file = gconfig->outputdir + "drm_gradients.txt";
	std::ofstream history(history_file.c_str());
	auto check_history = [&]() {
		if(!history) {
			fprintf(stderr, "ERROR: Could not open/write gradient history file %s\n", history_file.c_str());
			exit(EXIT_FAILURE);
		}
	};
	check_history();
	history << "evaluation\t" << EnumToString(gconfig->enum_objective_criteria)
		<< "\tprojected_gradient_max\tprojected_gradient_L2\tmax_parameter\tstatus\n";
	history.flush();
	check_history();
	history << std::fixed << std::setprecision(6);

	auto evaluation = [&](size_t number, double f, double pg, double pg_l2, size_t pg_index) {
		const bool valid = std::isfinite(f) && std::isfinite(pg) && std::isfinite(pg_l2);
		const char *name = pg_index < n ? gp->allparamlist[pg_index]->name.c_str() : "none";
		history << number << '\t' << f << '\t' << pg << '\t' << pg_l2 << '\t'
			<< name << '\t' << (valid ? "valid" : "invalid") << '\n';
		history.flush();
		check_history();
	};


	bool gradient_available = true;

	auto fg = [&](const vector<double> &w, vector<double> &g) {
		// The station weights are not normalised here: the model divides by their sum, so the adjoint gradient is exact for these values.
		for(size_t i = 0; i < n; i++) gp->allparamlist[i]->SetValueFrom01(w[i]);
		cat->InitGridCells();
		adj.SnapshotInitialStates();
		
		cat->Simulate(); // Forward pass 

		double obj = cat->CalcOneObjectiveFunction(startdate, enddate);
		
		if(!adj.ComputeGradient01(startdate, enddate, g, NULL)) {
			gradient_available = false;
			g.assign(n, 0.0);
			return std::numeric_limits<double>::quiet_NaN();
		}
		return obj;
	};

	auto progress = [&](size_t it, double f, double pg, double pg_l2, size_t pg_index) {
		const char *name = pg_index < n ? gp->allparamlist[pg_index]->name.c_str() : "none";
		printf("GRADIENT_EPOCH e=%lu [%lu] %s= %.4f  projected gradient: max= %.3e (%s)  L2= %.3e\n",
			it - 1, gconfig->gradient_epochs, EnumToString(gconfig->enum_objective_criteria), f, pg, name, pg_l2);
	};

	LbfgsResult res = LbfgsMaximize01(fg, x, gconfig->gradient_epochs, gconfig->lbfgs_memory, gconfig->lbfgs_gtol, progress, evaluation);
	history.close();
	check_history();

	if(!gradient_available) {
		printf("GRADIENT_METHOD 1: the objective %s has no gradient, using the finite difference search\n", EnumToString(gconfig->enum_objective_criteria));
		for(size_t i = 0; i < n; i++) gp->allparamlist[i]->value = saved_values[i];
		return false;
	}

	printf("L-BFGS: %lu iterations, %lu model+adjoint runs, stopped: %s\n", res.iterations, res.evaluations, res.reason.c_str());

	// L-BFGS only accepts improvements, so the result is never worse than the start.
	for(size_t i = 0; i < n; i++) gp->allparamlist[i]->SetValueFrom01(x[i]);

	// The model is invariant to the scale of the station weights. We return them normalised, as the Bayesian search does.
	auto normalise = [&](Param **w, size_t n_stations) {
		double sum = 0.0;
		for(size_t s = 0; s < n_stations; s++) sum += w[s]->value;
		if(sum <= 1e-12) return;
		for(size_t s = 0; s < n_stations; s++) w[s]->value /= sum;
	};
	normalise(gp->param_prcpstatlist, gconfig->n_closest_stations_prcp);
	normalise(gp->param_airtstatlist, gconfig->n_closest_stations_airt);

	return true;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void Mode::Calibrate() {

	std::vector<thread> threads(gconfig->n_threads);
    std::thread myThreads[MAX_NR_THREADS];
	Calibration cal;


	printf("bayesian_epochs = %lu \n",  gconfig->bayesian_epochs );
	printf("gradient_epochs = %lu \n",  gconfig->gradient_epochs );
	printf("Nr of parameters to investigate = %lu\n", catchments[0]->param->allparamlist.size() );	
	printf("Number of threads used = %lu\n", gconfig->n_threads );
	printf("Number of gridcells in model = %lu\n", catchments[0]->n_gridcells );
	printf("Using gridcellfile = %s\n", gconfig->gridcellfile.c_str() );
	printf("Number of PRCP climate stations = %lu\n", gconfig->n_closest_stations_prcp);
	printf("Number of AIRT climate stations = %lu\n", gconfig->n_closest_stations_airt);
	


	bool hotstart = false;
	if(hotstart) {
		// HOTSTART 
		// We always start with one initial run using the parameterfile. 
		catchments[0]->InitGridCells();
		catchments[0]->Simulate();
		catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		// catchments[0]->PrintObjectiveFunctions();
		for(size_t  p = 0; p < best_param->allparamlist.size(); p++) {
			global_best_param->allparamlist[p]->value = best_param->allparamlist[p]->value;
		}
		double objective_value = catchments[0]->GetObjectiveValue();  // Returns the objective value base upon the choice of objective criteria
		cal.global_best_objective = objective_value;
	}


	const string separator = !gconfig->outputdir.empty() && gconfig->outputdir.back() == '/' ? "" : "/";
	const string combined_file = gconfig->outputdir + separator + "combined_results.csv";

	std::ofstream combined(combined_file);
	if(!combined) {
		fprintf(stderr, "ERROR: Cannot open combined results file %s\n", combined_file.c_str());
		exit(EXIT_FAILURE);
	}
	combined.imbue(std::locale::classic());
	combined << std::setprecision(std::numeric_limits<double>::max_digits10);
	combined << "method,sample,seed,trajectory,step,epoch,worker,"
		<< EnumToString(gconfig->enum_objective_criteria);
	for(const Param *parameter : catchments[0]->param->allparamlist) {
		combined << ',';
		WriteCsvText(combined, parameter->name + "_01");
	}
	combined << '\n';
	auto flush_combined = [&]() {
		combined.flush();
		if(!combined) throw std::runtime_error("Failed to write combined results file " + combined_file);
	};
	try {
		flush_combined();
	} catch(const std::exception &error) {
		fprintf(stderr, "ERROR: %s\n", error.what());
		exit(EXIT_FAILURE);
	}

	
	vector<DECandidate> de_candidates;
	auto write_combined = [&](const char *method, size_t sample, const string &seed,
		const string &trajectory, const string &step, const string &epoch, const string &worker,
		double score, const vector<double> &coordinates) {
		if(!Calibration::ShouldSaveSample(score)) return;
		combined << method << ',' << sample << ',' << seed << ',' << trajectory << ',' << step
			<< ',' << epoch << ',' << worker << ',' << score;
		for(double coordinate : coordinates) combined << ',' << coordinate;
		combined << '\n';
		if(gconfig->de_generations > 0)
			de_candidates.push_back({coordinates, score, method, sample, seed, trajectory, step, epoch, worker});
	};

	auto update_global_best = [&](double score, const vector<double> &coordinates) {
		if(!std::isfinite(score) || coordinates.size() != global_best_param->allparamlist.size())
			throw std::invalid_argument("Invalid global best candidate");
		if(score <= cal.global_best_objective) return;
		for(size_t p = 0; p < coordinates.size(); p++)
			global_best_param->allparamlist[p]->SetValueFrom01(coordinates[p]);
		cal.global_best_objective = score;
	};





	if(gconfig->bayesian_epochs > 0) printf("Starting BAYESIAN SEARCH \n");
	//-------------------------------------------------------------------------------
	// BAYESIAN SEARCH 
	for (size_t e = 0; e < gconfig->bayesian_epochs; e++) {

		cout << "BAYESIAN_EPOCH e=" << e << " [" << gconfig->bayesian_epochs << "] " << endl;

    	for (size_t i = 0; i < gconfig->n_threads; i++) {
			myThreads[i] = std::thread(exec, catchments[i], i);
    	}
    	for (size_t i = 0; i < gconfig->n_threads; i++) {
	        myThreads[i].join();
	    }

		try {
			for(size_t worker = 0; worker < gconfig->n_threads; worker++) {
				const Catchment *catchment = catchments[worker];
				const auto &params = catchment->param->allparamlist;
				const size_t station_offset = catchment->param->paramlist.size();
				const size_t score_index = catchment->n_params - NR_OBJECTIVE_CRITERIA +
					gconfig->enum_objective_criteria;
				for(size_t sample = 0; sample < gconfig->n_parametersets_pr_catchment; sample++) {
					const double score = catchment->calib_results->data[sample][score_index];
					if(!Calibration::ShouldSaveSample(score)) continue;
					vector<double> coordinates;
					coordinates.reserve(params.size());
					for(size_t p = 0; p < params.size(); p++) {
						const double value = p < station_offset
							? catchment->calib_results->data[sample][p]
							: catchment->idx_mtx->data[sample][p];
						const double range = params[p]->max - params[p]->min;
						if(!std::isfinite(value) || !std::isfinite(range) || range <= 0.0)
							throw std::runtime_error("Invalid Bayesian parameter value or range for " + params[p]->name);
						const double coordinate = (value - params[p]->min) / range;
						if(!std::isfinite(coordinate) || coordinate < 0.0 || coordinate > 1.0)
							throw std::runtime_error("Bayesian parameter is outside its range: " + params[p]->name);
						coordinates.push_back(coordinate);
					}
					write_combined("Bayesian", sample + 1, "", "", "",
						std::to_string(e + 1), std::to_string(worker + 1), score, coordinates);
				}
			}
			flush_combined();
		} catch(const std::exception &error) {
			fprintf(stderr, "ERROR: Bayesian combined results failed: %s\n", error.what());
			exit(EXIT_FAILURE);
		}

		cal.FindBestParset(gconfig, catchments ,   best_param);
		const size_t qualifying = cal.CalCPosterior(gconfig, catchments, best_param);
		if(qualifying == 0) {
			printf("BAYESIAN: no samples exceeded 0.2; sampling probabilities unchanged\n");
		}

		if(  cal.best_objective  >  cal.global_best_objective ) {
			cal.global_best_objective = cal.best_objective;
			// Transfer parameters
			// printf("Setting new global value = %.4f \n", cal.global_best_objective);
			for(size_t  p = 0; p < best_param->allparamlist.size(); p++) {
				global_best_param->allparamlist[p]->value = best_param->allparamlist[p]->value;
			}
		}

  		if (isnan(cal.global_best_objective)) { 
			cout << "Its NaN" << endl;
			printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        	exit(EXIT_FAILURE);
		} 

		printf("BAYESIAN_EPOCH e=%lu [%lu] [pars_pr_catch= %lu] qualifying= %lu %s= %.4f\n", 
			e, gconfig->bayesian_epochs, 
			gconfig->n_parametersets_pr_catchment, 
			qualifying,
			EnumToString(gconfig->enum_objective_criteria), 
			cal.global_best_objective );
	}

	if(gconfig->bayesian_epochs > 0)
		cout << "Done with bayesian calibration. Best objective = " << cal.global_best_objective << endl;
	else if(gconfig->de_generations > 0)
		cout << "Bayesian search disabled." << endl;
	else
		cout << "Bayesian search disabled; using input parameters for gradient and final simulation." << endl;
	const string initial_file = gconfig->outputdir + separator + "de_initial_population.csv";
	const string progress_file = gconfig->outputdir + separator + "de_progress.csv";
	const string best_file = gconfig->outputdir + separator + "de_best.csv";
	std::ofstream initial_output, progress_output, best_output;
	if(gconfig->de_generations > 0) {
		initial_output.open(initial_file);
		progress_output.open(progress_file);
		best_output.open(best_file);
		if(!initial_output || !progress_output || !best_output) {
			fprintf(stderr, "ERROR: Cannot open DE output files in %s\n", gconfig->outputdir.c_str());
			exit(EXIT_FAILURE);
		}
		for(std::ostream *stream : {&initial_output, &progress_output, &best_output}) {
			stream->imbue(std::locale::classic());
			*stream << std::setprecision(std::numeric_limits<double>::max_digits10);
		}
		const char *objective = EnumToString(gconfig->enum_objective_criteria);
		auto write_parameter_header = [&](std::ostream &stream) {
			for(const Param *parameter : catchments[0]->param->allparamlist) {
				stream << ',';
				WriteCsvText(stream, parameter->name + "_01");
			}
			stream << '\n';
		};
		initial_output << "member,method,sample,seed,trajectory,step,epoch,worker," << objective;
		write_parameter_header(initial_output);
		progress_output << "generation,best_" << objective << ",mean_" << objective
			<< ",accepted,invalid,seed,mutation_factor,crossover_rate\n";
		best_output << "generation,member," << objective;
		write_parameter_header(best_output);
		for(std::ostream *stream : {&initial_output, &progress_output, &best_output}) {
			stream->flush();
			if(!*stream) {
				fprintf(stderr, "ERROR: Failed to write DE output headers in %s\n", gconfig->outputdir.c_str());
				exit(EXIT_FAILURE);
			}
		}
	}


	auto run_sampling = [&](SamplingMethod method, size_t count, size_t seed) {
		const bool sobol = method == SamplingMethod::Sobol;
		const char *name = sobol ? "Sobol" : "LHS";
		try {
			if(gconfig->enum_objective_criteria != KGE && gconfig->enum_objective_criteria != NSE) {
				throw std::invalid_argument(string(name) + " evaluation currently supports only KGE and NSE");
			}
			printf("Starting %s search with %zu samples and seed %zu\n", name, count, seed);
			if(sobol && (count & (count - 1)) != 0) {
				fprintf(stderr, "WARNING: Sobol sample count %zu is not a power of two; balance properties are weaker\n", count);
			}
			auto design = sobol
				? cal.GenerateSobol(count, catchments[0]->param->allparamlist.size(), seed)
				: cal.GenerateLHS(count, catchments[0]->param->allparamlist.size(), seed);
			const string separator = !gconfig->outputdir.empty() && gconfig->outputdir.back() == '/' ? "" : "/";
			const string filename = gconfig->outputdir + separator + (sobol ? "sobol_results.csv" : "lhs_results.csv");
			std::ofstream output(filename);
			if(!output) throw std::runtime_error("Cannot open " + string(name) + " results file " + filename);
			const vector<Catchment*> workers(catchments, catchments + gconfig->n_threads);
			const SamplingResult result = cal.EvaluateDesign(workers, std::move(design), seed, &output, method);
			output.close();
			if(!output) throw std::runtime_error("Failed to close " + string(name) + " results file " + filename);
			update_global_best(result.scores[result.best_index], result.samples[result.best_index]);
			size_t invalid = 0, saved = 0;
			for(size_t i = 0; i < result.scores.size(); i++) {
				if(!result.errors[i].empty()) invalid++;
				else if(Calibration::ShouldSaveSample(result.scores[i])) {
					saved++;
					write_combined(name, i + 1, std::to_string(seed), "", "", "", "",
						result.scores[i], result.samples[i]);
				}
			}
			flush_combined();
			printf("%s search completed: processed=%zu valid=%zu invalid=%zu saved=%zu (%s > 0.2)\n",
				name, result.samples.size(), result.samples.size() - invalid, invalid, saved,
				EnumToString(gconfig->enum_objective_criteria));
			printf("Saved %s results to %s\n", name, filename.c_str());
			printf("Best %s sample %zu: %s = %.17g\n", name, result.best_index + 1,
				EnumToString(gconfig->enum_objective_criteria), result.scores[result.best_index]);
		} catch(const std::exception &error) {
			fprintf(stderr, "ERROR: %s search failed: %s\n", name, error.what());
			exit(EXIT_FAILURE);
		}
	};
	if(gconfig->sobol_samples > 0) {
		run_sampling(SamplingMethod::Sobol, gconfig->sobol_samples, gconfig->sobol_seed);
	}
	if(gconfig->lhs_samples > 0) {
		size_t seed = gconfig->lhs_seed;
		if(gconfig->use_lhs_clock_seed) {
			seed = static_cast<size_t>(std::chrono::system_clock::now().time_since_epoch().count());
			printf("LHS seed not specified, using clock as seed.\n");
		}
		run_sampling(SamplingMethod::LHS, gconfig->lhs_samples, seed);
	}

	if(gconfig->morris_trajectories > 0) {
		try {
			if(gconfig->enum_objective_criteria != KGE && gconfig->enum_objective_criteria != NSE)
				throw std::invalid_argument("Morris evaluation currently supports only KGE and NSE");
			const size_t n_params = catchments[0]->param->allparamlist.size();
			printf("Starting Morris analysis with %zu trajectories, %zu levels and seed %zu\n",
				gconfig->morris_trajectories, gconfig->morris_levels, gconfig->morris_seed);
			const auto trajectories = cal.GenerateMorris(gconfig->morris_trajectories, n_params,
				gconfig->morris_levels, gconfig->morris_seed);
			const string separator = !gconfig->outputdir.empty() && gconfig->outputdir.back() == '/' ? "" : "/";
			const string prefix = gconfig->outputdir + separator;
			const string summary_file = prefix + "morris_summary.csv";
			const string effects_file = prefix + "morris_effects.csv";
			const string results_file = prefix + "morris_results.csv";
			std::ofstream summary_output(summary_file);
			if(!summary_output) throw std::runtime_error("Cannot open Morris summary file " + summary_file);
			std::ofstream effects_output(effects_file);
			if(!effects_output) throw std::runtime_error("Cannot open Morris effects file " + effects_file);
			std::ofstream results_output(results_file);
			if(!results_output) throw std::runtime_error("Cannot open Morris results file " + results_file);
			for(std::ostream *stream : {&summary_output, &effects_output, &results_output}) {
				stream->imbue(std::locale::classic());
				*stream << std::setprecision(std::numeric_limits<double>::max_digits10);
			}
			const vector<Catchment*> workers(catchments, catchments + gconfig->n_threads);
			const MorrisResult result = cal.EvaluateMorrisDesign(workers, trajectories);
			const size_t best = result.evaluations.best_index;
			update_global_best(result.evaluations.scores[best], result.evaluations.samples[best]);
			const auto summaries = cal.SummarizeMorrisEffects(result.effects, n_params);
			const auto &params = catchments[0]->param->allparamlist;

			summary_output << "parameter,seed,levels,valid_effects,invalid_effects,mu,mu_star,sigma\n";
			size_t valid_effects = 0, invalid_effects = 0;
			for(size_t p = 0; p < n_params; p++) {
				const MorrisSummary &summary = summaries[p];
				valid_effects += summary.valid_effects;
				invalid_effects += summary.invalid_effects;
				WriteCsvText(summary_output, params[p]->name);
				summary_output << ',' << gconfig->morris_seed << ',' << gconfig->morris_levels
					<< ',' << summary.valid_effects << ',' << summary.invalid_effects << ',';
				if(summary.valid_effects > 0) summary_output << summary.mu;
				summary_output << ',';
				if(summary.valid_effects > 0) summary_output << summary.mu_star;
				summary_output << ',';
				if(summary.valid_effects > 1) summary_output << summary.sigma;
				summary_output << '\n';
				if(summary.valid_effects < 2)
					fprintf(stderr, "WARNING: Morris parameter %s has only %zu valid effects; sigma is unavailable\n",
						params[p]->name.c_str(), summary.valid_effects);
			}

			effects_output << "trajectory,step,parameter,seed,levels,signed_step,score_before,score_after,effect,error\n";
			for(const MorrisEffect &effect : result.effects) {
				const size_t before = effect.trajectory * (n_params + 1) + effect.step;
				const size_t after = before + 1;
				effects_output << effect.trajectory + 1 << ',' << effect.step + 1 << ',';
				WriteCsvText(effects_output, params[effect.parameter]->name);
				effects_output << ',' << gconfig->morris_seed << ',' << gconfig->morris_levels
					<< ',' << effect.signed_step << ',';
				if(result.evaluations.errors[before].empty()) effects_output << result.evaluations.scores[before];
				effects_output << ',';
				if(result.evaluations.errors[after].empty()) effects_output << result.evaluations.scores[after];
				effects_output << ',';
				if(effect.error.empty()) effects_output << effect.value;
				effects_output << ',';
				WriteCsvText(effects_output, effect.error);
				effects_output << '\n';
			}

			results_output << "sample,trajectory,step,seed," << EnumToString(gconfig->enum_objective_criteria);
			for(const Param *parameter : params) {
				results_output << ',';
				WriteCsvText(results_output, parameter->name + "_01");
			}
			results_output << '\n';
			size_t invalid_points = 0, saved = 0;
			for(size_t i = 0; i < result.evaluations.samples.size(); i++) {
				if(!result.evaluations.errors[i].empty()) {
					invalid_points++;
					continue;
				}
				if(!Calibration::ShouldSaveSample(result.evaluations.scores[i])) continue;
				saved++;
				results_output << i + 1 << ',' << i / (n_params + 1) + 1 << ','
					<< i % (n_params + 1) << ',' << gconfig->morris_seed << ','
					<< result.evaluations.scores[i];
				for(double coordinate : result.evaluations.samples[i]) results_output << ',' << coordinate;
				results_output << '\n';
				write_combined("Morris", i + 1, std::to_string(gconfig->morris_seed),
					std::to_string(i / (n_params + 1) + 1), std::to_string(i % (n_params + 1)),
					"", "", result.evaluations.scores[i], result.evaluations.samples[i]);
			}
			flush_combined();
			summary_output.close();
			if(!summary_output) throw std::runtime_error("Failed to write Morris summary file " + summary_file);
			effects_output.close();
			if(!effects_output) throw std::runtime_error("Failed to write Morris effects file " + effects_file);
			results_output.close();
			if(!results_output) throw std::runtime_error("Failed to write Morris results file " + results_file);
			printf("Morris analysis completed: processed=%zu valid=%zu invalid=%zu saved=%zu valid_effects=%zu invalid_effects=%zu\n",
				result.evaluations.samples.size(), result.evaluations.samples.size() - invalid_points,
				invalid_points, saved, valid_effects, invalid_effects);
			printf("Saved Morris summary, effects and %s > 0.2 points to %s\n",
				EnumToString(gconfig->enum_objective_criteria), prefix.c_str());
		} catch(const std::exception &error) {
			fprintf(stderr, "ERROR: Morris analysis failed: %s\n", error.what());
			exit(EXIT_FAILURE);
		}
	}

	combined.close();
	if(!combined) {
		fprintf(stderr, "ERROR: Failed to close combined results file %s\n", combined_file.c_str());
		exit(EXIT_FAILURE);
	}
	printf("Saved combined results to %s\n", combined_file.c_str());

	if(gconfig->de_generations > 0) {
		try {
			printf("Starting Differential Evolution: population=%zu generations=%zu seed=%zu\n",
				gconfig->de_population_size, gconfig->de_generations, gconfig->de_seed);
			const GlobalParam &params = *catchments[0]->param;
			const vector<size_t> selected = cal.SelectDEPopulation(de_candidates, params, gconfig->de_population_size);
			vector<vector<double>> population;
			population.reserve(selected.size());
			for(size_t index : selected) population.push_back(de_candidates[index].coordinates);
			const vector<Catchment*> workers(catchments, catchments + gconfig->n_threads);
			const SamplingResult initial = cal.EvaluateDesign(workers, std::move(population), 0, nullptr, SamplingMethod::DE);
			population = initial.samples;
			vector<double> scores = initial.scores;
			for(size_t i = 0; i < population.size(); i++) {
				if(!initial.errors[i].empty())
					throw std::runtime_error("DE initial member " + std::to_string(i + 1) + ": " + initial.errors[i]);
				if(!Calibration::ShouldSaveSample(scores[i]))
					throw std::runtime_error("DE initial member " + std::to_string(i + 1) +
						" no longer has a finite score greater than 0.2");
			}
			const char *objective = EnumToString(gconfig->enum_objective_criteria);
			for(size_t i = 0; i < population.size(); i++) {
				const DECandidate &candidate = de_candidates[selected[i]];
				initial_output << i + 1 << ',' << candidate.method << ',' << candidate.sample << ','
					<< candidate.seed << ',' << candidate.trajectory << ',' << candidate.step << ','
					<< candidate.epoch << ',' << candidate.worker << ',' << scores[i];
				for(double coordinate : population[i]) initial_output << ',' << coordinate;
				initial_output << '\n';
			}
			initial_output.close();
			if(!initial_output) throw std::runtime_error("Failed to write DE initial population file " + initial_file);
			vector<DECandidate>().swap(de_candidates);

			auto write_progress = [&](size_t generation, size_t accepted, size_t invalid) {
				const double best = *std::max_element(scores.begin(), scores.end());
				long double sum = 0.0;
				for(double score : scores) sum += score;
				progress_output << generation << ',' << best << ',' << double(sum / scores.size()) << ','
					<< accepted << ',' << invalid << ',' << gconfig->de_seed << ','
					<< gconfig->de_mutation_factor << ',' << gconfig->de_crossover_rate << '\n';
				progress_output.flush();
				if(!progress_output) throw std::runtime_error("Failed to write DE progress file " + progress_file);
				printf("DE generation %zu: best %s = %.17g, accepted=%zu invalid=%zu\n",
					generation, objective, best, accepted, invalid);
			};
			write_progress(0, 0, 0);
			std::mt19937_64 generator(gconfig->de_seed);
			for(size_t generation = 0; generation < gconfig->de_generations; generation++) {
				auto design = cal.GenerateDETrials(population, gconfig->de_mutation_factor,
					gconfig->de_crossover_rate, generator);
				SamplingResult trials = cal.EvaluateDesign(workers, std::move(design), 0, nullptr, SamplingMethod::DE);
				size_t accepted = 0, invalid = 0;
				for(size_t i = 0; i < population.size(); i++) {
					if(!trials.errors[i].empty()) {
						invalid++;
					} else if(trials.scores[i] > scores[i]) {
						population[i] = std::move(trials.samples[i]);
						scores[i] = trials.scores[i];
						accepted++;
					}
				}
				write_progress(generation + 1, accepted, invalid);
			}
			progress_output.close();
			if(!progress_output) throw std::runtime_error("Failed to close DE progress file " + progress_file);

			const size_t best = std::max_element(scores.begin(), scores.end()) - scores.begin();
			best_output << gconfig->de_generations << ',' << best + 1 << ',' << scores[best];
			for(double coordinate : population[best]) best_output << ',' << coordinate;
			best_output << '\n';
			best_output.close();
			if(!best_output) throw std::runtime_error("Failed to write DE best file " + best_file);

			update_global_best(scores[best], population[best]);
			printf("DE completed: best %s = %.17g; saved results to %s\n",
				objective, scores[best], gconfig->outputdir.c_str());
		} catch(const std::exception &error) {
			fprintf(stderr, "ERROR: Differential Evolution failed: %s\n", error.what());
			exit(EXIT_FAILURE);
		}
	}

	//-------------------------------------------------------------------------------


	// Transfer the best parameters to all the catchments , note that nr of catchments are the same as number of threads 
    for (size_t i = 0; i < gconfig->n_threads; i++) {
		catchments[i]->SetParameters(global_best_param);

		// RESET STARTSTATE 
		catchments[i]->InitGridCells();
		catchments[i]->Simulate();
		catchments[i]->CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
    }

	// Add output directory
	if(gconfig->bayesian_epochs > 0) {
		string posteriorfile = gconfig->outputdir + "posteriori.txt";
		best_param->WritePosteriors(posteriorfile);
	}

	catchments[0]->InitGridCells();
	catchments[0]->Simulate();
	catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	// catchments[0]->PrintObjectiveFunctions();


	//-------------------------------------------------------------------------------
	// GRADIENT SEARCH 
	// Here we need to pay attention:
	// CASE A: We are only using one thread. 
	// CASE B: More than one thread, but n_threads are fewer than n_parameters
	// CASE C: We have more or equal number of threads available than number of parameters

	// CASE A  - this is essentially the one that already is running. 
	bool adjoint_done = false;
	if(gconfig->gradient_method == 1) {
		cout << "Starting AdjointGradientSearch();" << endl;
		adjoint_done = AdjointGradientSearch();
	}

	if(!adjoint_done && gconfig->n_threads ==1) {
		// cout << "Case A - One thread only " << endl;
		OneThreadGradientSearch();
	}


	// CASE B
	if(!adjoint_done && gconfig->n_threads > 1 && gconfig->n_threads < catchments[0]->param->allparamlist.size() ) {
		cout << "Case B - More than one thread, but n_threads are fewer than n_parameters " << endl;

		for (size_t e = 0; e < gconfig->gradient_epochs; e++) {
			size_t threads_started = 0;
			size_t multiple = 0;

			for(size_t  p = 0; p < catchments[0]->param->allparamlist.size(); p++) {
				// cout << "Starting thread for param nr = " << p <<  " total = " << catchments[0]->param->allparamlist.size() << 	endl;
				myThreads[threads_started] = std::thread(multiGrad, catchments[threads_started],  p);
				threads_started++;
				if( threads_started == gconfig->n_threads) {
					for(size_t t = 0; t < threads_started; t++) { 
						myThreads[t].join();
						int par_idx = gconfig->n_threads*multiple + t; 
						help_catch->param->allparamlist[par_idx]->new_value   = catchments[t]->param->allparamlist[par_idx]->new_value;
						help_catch->param->allparamlist[par_idx]->best_so_far = catchments[t]->param->allparamlist[par_idx]->best_so_far;
					}
					threads_started = 0;
					multiple++;
				}
			}

			if( threads_started > 0 ) { 
				for(size_t t = 0; t < threads_started; t++) { 
					myThreads[t].join();
					// printf("Waiting is done  t=%lu\n", t);
					int par_idx = gconfig->n_threads*multiple + t; 
					help_catch->param->allparamlist[par_idx]->new_value   = catchments[t]->param->allparamlist[par_idx]->new_value;
					help_catch->param->allparamlist[par_idx]->best_so_far = catchments[t]->param->allparamlist[par_idx]->best_so_far;
				}
				threads_started = 0;
			}

			// Find the most sensitive parameter 
			size_t best_idx = 0; 
			double best_so_far = -1*NUM_NOT_INITIALIZED;
			for(size_t  p = 0; p < catchments[0]->param->allparamlist.size(); p++) {
				if( help_catch->param->allparamlist[p]->best_so_far > best_so_far ) {
					best_so_far = help_catch->param->allparamlist[p]->best_so_far;
					best_idx = p;
				}
				//printf("p=%lu  best_so_far = %.5f \n", p,  help_catch->param->allparamlist[p]->best_so_far);
			}

			printf("GRADIENT_EPOCH e=%lu [%lu]  %s= %.4f \n",
			e, gconfig->gradient_epochs, EnumToString(gconfig->enum_objective_criteria), best_so_far);

			// Now transfer the new parameter value to all the catchments. 
			for(size_t t = 0; t < gconfig->n_threads; t++) { 
				catchments[t]->param->allparamlist[best_idx]->value = help_catch->param->allparamlist[best_idx]->new_value;
			}
		}
	} // END CASE B


	//----------------------------------------------------------------------------------------
	// CASE C
	if(!adjoint_done && gconfig->n_threads >= catchments[0]->param->allparamlist.size() ) {
		for (size_t e = 0; e < gconfig->gradient_epochs; e++) {
			size_t threads_started = 0;
			size_t multiple = 0;

			for(size_t  p = 0; p < catchments[0]->param->allparamlist.size(); p++) {
				myThreads[threads_started] = std::thread(multiGrad, catchments[threads_started],  p);
				threads_started++;
			}

			if( threads_started > 0 ) { 
				for(size_t t = 0; t < threads_started; t++) { 
					myThreads[t].join();
					int par_idx = gconfig->n_threads*multiple + t; 
					help_catch->param->allparamlist[par_idx]->new_value   = catchments[t]->param->allparamlist[par_idx]->new_value;
					help_catch->param->allparamlist[par_idx]->best_so_far = catchments[t]->param->allparamlist[par_idx]->best_so_far;
				}
				threads_started = 0;
			}

			// Find the most sensitive parameter 
			size_t best_idx = 0; 
			double best_so_far = -1*NUM_NOT_INITIALIZED;
			for(size_t  p = 0; p < catchments[0]->param->allparamlist.size(); p++) {
				if( help_catch->param->allparamlist[p]->best_so_far > best_so_far ) {
					best_so_far = help_catch->param->allparamlist[p]->best_so_far;
					best_idx = p;
				}
			}
			printf("GRADIENT_EPOCH e=%lu [%lu]  %s= %.4f \n",
			e, gconfig->gradient_epochs, EnumToString(gconfig->enum_objective_criteria), best_so_far);

			// Now transfer the new parameter value to all the catchments. 
			for(size_t t = 0; t < gconfig->n_threads; t++) { 
				catchments[t]->param->allparamlist[best_idx]->value = help_catch->param->allparamlist[best_idx]->new_value;
			}
		}
	} // END CASE C

	//----------------------------------------------------------------------------------------



	catchments[0]->InitGridCells();
	catchments[0]->Simulate();

	// NOTE: WriteOutputFile(); must be called before the   CalcObjectiveFunctions. Since we rewrite some of the arrays 
	catchments[0]->WriteOutputFile();
	catchments[0]->WriteStreamflowdata(gconfig->outputdir + "obs_sim_calibration.txt", gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
	catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

	printf("FINAL RESULTS FOR OBJECTIVE FUNCTION:: %s = %.4f \n", gconfig->str_objective_criteria.c_str() ,  catchments[0]->GetObjectiveValue() );

	//catchments[0]->PrintObjectiveFunctions();
	catchments[0]->WriteParameterFile(gconfig->output_paramfile);
	//catchments[0]->param->PrintAllParams();

	catchments[0]->WriteObjectiveResults(gconfig->outputdir + "calibration_results.txt", 
		gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);

	catchments[0]->CalcObjectiveFunctions( gconfig->str_startdate_validation , gconfig->str_enddate_validation);

	catchments[0]->WriteStreamflowdata(gconfig->outputdir + "obs_sim_validation.txt", gconfig->str_startdate_validation , gconfig->str_enddate_validation);

	catchments[0]->WriteObjectiveResults(gconfig->outputdir + "validation_results.txt", 
		gconfig->str_startdate_validation , gconfig->str_enddate_validation);

	catchments[0]->WriteSelectedAIRT_stations(gconfig->outputdir + "airt_statlist.txt");
	catchments[0]->WriteSelectedPRCP_stations(gconfig->outputdir + "prcp_statlist.txt");
	catchments[0]->WriteSelectedPRCPData(gconfig->outputdir + "rawdata_prcp.txt");
	catchments[0]->WriteSelectedAIRTData(gconfig->outputdir + "rawdata_airt.txt");


	printf("DONE with calibration \n");
	


};
//------------------------------------------------------------------

//------------------------------------------------------------------
void Mode::Simulate() {
	printf("MODE: Simulate \n");
};
//------------------------------------------------------------------
