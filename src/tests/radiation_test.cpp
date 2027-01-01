/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     radiation_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests optional radiation inputs, radiation melt, and its adjoint gradient.

********************************************************************************/

#include "Drm.h"
#include <cassert>

// Radiation melt term: optional input handling, assignment of radiation to gridcells,
// the melt equation in the standard and the smooth model, and the adjoint gradient of RADIATION_MELT_FACTOR.

static void CheckOptionalInput() {
	GlobalConfig defaults;
	defaults.climatedata_directory = "climate/";
	defaults.AddDirectories2Filenames();
	// Radiation files that are not configured must not get a directory prefix and must not switch radiation on.
	assert(defaults.shortraddatafile == STR_NOT_INITIALIZED);
	assert(defaults.shortradstationfile == STR_NOT_INITIALIZED);
	assert(!defaults.use_radiation_data);
}

int main() {
	CheckOptionalInput();

	GlobalConfig config;
	config.globalfile = "../data/radiation_austen/drm_config.txt";
	assert(config.readGlobalFile() == 0);
	config.catchment_directory = "../data/radiation_austen/";
	config.climatedata_directory = "../data/era5_2003_2025/";
	config.ad_config_file = "../data/radiation_austen/ad_config.txt";
	config.DiagnoseAndPrepare();
	config.existStartStateFile = false;
	assert(config.use_radiation_data && config.n_total_shortrad_metstations == 2);
	// The climate directory is added once, the catchment directory is not added to it.
	assert(config.shortraddatafile == "../data/era5_2003_2025/austen_radiation.txt");
	assert(config.shortradstationfile == "../data/era5_2003_2025/radiation_stations.txt");

	MetData metdata(&config);
	metdata.readMetData();
	assert(metdata.shortrad_station_names.size() == 2 && metdata.shortradstats[1]->name == "station2");

	Catchment catchment(&config, 0);
	catchment.ReadGridCellFile();
	catchment.CalcCatchmentCenter();
	catchment.SelectMetData(&metdata);

	// Every gridcell holds the series of its closest radiation station.
	size_t used[2] = {0, 0};
	for(size_t g = 0; g < catchment.n_gridcells; g++) {
		const GridCell *gc = catchment.gc[g];
		size_t closest = 0;
		double best = std::numeric_limits<double>::max();
		for(size_t s = 0; s < metdata.nr_shortrad_stats; s++) {
			const double dx = gc->utmEast - metdata.shortradstats[s]->utmEast;
			const double dy = gc->utmNorth - metdata.shortradstats[s]->utmNorth;
			if(dx * dx + dy * dy < best) { best = dx * dx + dy * dy; closest = s; }
		}
		used[closest]++;
		for(size_t t = 0; t < config.stps; t++) assert(gc->t_shortrad[t] == metdata.shortrad[closest][t]);
	}
	assert(used[0] > 0 && used[1] > 0);

	catchment.InitGridCells();
	GlobalParam *param = catchment.param;
	GridCell *gc = catchment.gc[0];
	OpenAndForest *snow = gc->openandforest;
	const double dtf = double(gc->dt) / (3600.0 * 24.0);
	const double ddf = param->degreeDayFactor->value;
	const double thr = param->thresholdMelt->value;
	const int original_smooth_snow = config.smooth_snow;

	// One call of meltIce on a prepared snow pack. Checks that the melt moves water from ice to liquid.
	auto melt_case = [&](bool smooth, double airt, double radiation, double factor, double ice, double cold) {
		config.smooth_snow = smooth ? 1 : 0;
		gc->airt = airt;
		gc->t_shortrad[5] = radiation;
		param->radiation_melt_factor->value = factor;
		snow->ice = ice; snow->cold = cold; snow->liquid = 0.0;
		const double melt = snow->meltIce(5);
		assert(std::fabs(snow->liquid - melt) < 1e-12 && std::fabs(snow->ice - (ice - melt)) < 1e-12);
		assert(snow->cold >= 0.0);
		return melt;
	};

	for(bool smooth : {false, true}) {
		const double tol = 1e-9;
		const double cold_air = thr - 10.0;
		const double warm_air = thr + 2.0;
		const double k = 0.03, R = 10.0;
		// Radiation gives no melt when the air is below the melt threshold, whatever the radiation is
		assert(std::fabs(melt_case(smooth, cold_air, R, k, 10.0, 0.0)) < tol);
		// At the threshold the standard model gives 0, the smooth model the softplus value eps * ln(2)
		const double at_threshold = smooth ? (ddf + k * R) * config.smooth_snow_eps * std::log(2.0) * dtf : 0.0;
		assert(std::fabs(melt_case(smooth, thr, R, k, 10.0, 0.0) - at_threshold) < tol);
		// Radiation increases the melt per degree: (DDF + k * R) * (airt - thrM)
		assert(std::fabs(melt_case(smooth, warm_air, R, k, 100.0, 0.0) - (ddf + k * R) * 2.0 * dtf) < tol);
		// Factor 0 and no radiation both give the degree day model
		assert(std::fabs(melt_case(smooth, warm_air, R, 0.0, 100.0, 0.0) - ddf * 2.0 * dtf) < tol);
		assert(std::fabs(melt_case(smooth, warm_air, 0.0, k, 100.0, 0.0) - ddf * 2.0 * dtf) < tol);
		// Cold content absorbs the melt first
		const double pot = (ddf + k * R) * 2.0 * dtf;
		assert(std::fabs(melt_case(smooth, warm_air, R, k, 100.0, 0.2) - (pot - 0.2)) < tol);
		assert(snow->cold < tol);
		// The ice limits the melt, and no ice gives no melt
		assert(std::fabs(melt_case(smooth, warm_air, R, k, 0.1, 0.0) - 0.1) < tol);
		assert(std::fabs(melt_case(smooth, warm_air, R, k, 0.0, 0.0)) < tol);
	}
	config.smooth_snow = original_smooth_snow;
	param->radiation_melt_factor->value = 0.0;

	// Adjoint: gradient of the objective with respect to RADIATION_MELT_FACTOR against a finite difference of the model
	string reason;
	Adjoint adjoint(&catchment, &config);
	assert(adjoint.CheckSupported(reason));
	param->radiation_melt_factor->value = 0.03;
	catchment.InitGridCells();
	adjoint.SnapshotInitialStates();
	catchment.ReadObservedRunoff(config.obs_runoff_filename);
	catchment.Simulate();
	const string start = config.str_startdate_calibration, end = config.str_enddate_calibration;
	catchment.PrepareObjectiveFunctions(start, end);
	catchment.FindObsQpercentile(start, end, 10.0);
	const double objective = catchment.CalcOneObjectiveFunction(start, end);
	assert(std::isfinite(objective));

	vector<double> gradient;
	assert(adjoint.ComputeGradient01(start, end, gradient));
	assert(adjoint.max_forward_mismatch < 1e-10);

	Param *parameter = param->radiation_melt_factor;
	const size_t index = std::find(param->allparamlist.begin(), param->allparamlist.end(), parameter) - param->allparamlist.begin();
	assert(index < gradient.size());
	const double delta = (parameter->max - parameter->min) * 1e-5;
	auto objective_at = [&](double value) {
		parameter->value = value;
		catchment.InitGridCells();
		catchment.Simulate();
		return catchment.CalcOneObjectiveFunction(start, end);
	};
	const double finite_difference = (objective_at(0.03 + delta) - objective_at(0.03 - delta)) / (2.0 * delta / (parameter->max - parameter->min));
	printf("RADIATION_MELT_FACTOR gradient: adjoint %.6e, finite difference %.6e\n", gradient[index], finite_difference);
	assert(std::fabs(finite_difference) > 1e-3);
	assert(std::fabs(gradient[index] - finite_difference) < 0.01 * std::fabs(finite_difference));

	std::cout << "Radiation tests passed\n";
}
