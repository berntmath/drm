/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     state_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests saving, loading, and validating model state files.

********************************************************************************/

#include "Drm.h"
#include <cassert>
#include <csignal>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

static string ReadFile(const string &path) {
	std::ifstream input(path);
	assert(input);
	std::ostringstream contents;
	contents << input.rdbuf();
	assert(!input.bad());
	return contents.str();
}

static void WriteFile(const string &path, const string &contents) {
	std::ofstream out(path);
	assert(out);
	out << contents;
	out.close();
	assert(out);
}

static void ReplaceLine(string &text, const string &prefix, const string &replacement) {
	const size_t start = text.find(prefix);
	assert(start != string::npos);
	const size_t end = text.find('\n', start);
	assert(end != string::npos);
	text.replace(start, end - start, replacement);
}

static std::array<double, 6> CellState(const GridCell *cell) {
	return {cell->openandforest->ice, cell->openandforest->liquid, cell->openandforest->cold,
		cell->openandforest->soilmoisture, cell->openandforest->linres, cell->lowerz->lowerzone_mm};
}

static void CheckSplitRun(GlobalConfig &config, MetData &metdata, const string &directory, bool routing) {
	const Xtime original_start = config.startxtime;
	const Xtime original_end = config.endxtime;
	const size_t original_steps = config.stps;
	const bool original_routing = config.simple_routing;
	const size_t split = 60, steps = 120;
	config.simple_routing = routing;
	config.stps = steps;
	config.endxtime = original_start;
	config.endxtime.changeDate(int((steps - 1) * config.dt));
	auto setup = [&](Catchment &c) {
		c.ReadGridCellFile();
		c.CalcCatchmentCenter();
		c.SelectMetData(&metdata);
		c.InitGridCells();
	};
	Catchment continuous(&config, 0);
	setup(continuous);
	continuous.Simulate();
	vector<double> flows(continuous.avg_gc->t_runoff_m3s, continuous.avg_gc->t_runoff_m3s + steps);
	vector<std::array<double, 6>> final_states;
	for(size_t g = 0; g < continuous.n_gridcells; g++) final_states.push_back(CellState(continuous.gc[g]));
	const double final_routing = continuous.routing_end_storage_mm;

	config.stps = split;
	config.endxtime = original_start;
	config.endxtime.changeDate(int((split - 1) * config.dt));
	Catchment first(&config, 0);
	setup(first);
	first.Simulate();
	for(size_t t = 0; t < split; t++) assert(std::fabs(first.avg_gc->t_runoff_m3s[t] - flows[t]) < 1e-10);
	config.endStateFilename = directory + "checkpoint.txt";
	first.WriteEndStatefile();
	config.startStateFilename = config.endStateFilename;

	config.startxtime = original_start;
	config.startxtime.changeDate(int(split * config.dt));
	config.endxtime = original_start;
	config.endxtime.changeDate(int((steps - 1) * config.dt));
	for(size_t s = 0; s < metdata.nr_prcp_stats; s++) metdata.prcp[s] += split;
	for(size_t s = 0; s < metdata.nr_tavg_stats; s++) metdata.tavg[s] += split;
	metdata.year += split;
	metdata.month += split;
	metdata.day += split;
	metdata.hour += split;
	Catchment second(&config, 0);
	setup(second);
	second.ReadStartStateFile();
	Adjoint adjoint(&second, &config);
	adjoint.SnapshotInitialStates();
	second.Simulate();
	for(size_t t = 0; t < split; t++) assert(std::fabs(second.avg_gc->t_runoff_m3s[t] - flows[t + split]) < 1e-10);
	for(size_t g = 0; g < second.n_gridcells; g++) {
		const auto actual = CellState(second.gc[g]);
		for(size_t i = 0; i < actual.size(); i++) assert(std::fabs(actual[i] - final_states[g][i]) < 1e-10);
	}
	assert(std::fabs(second.routing_end_storage_mm - final_routing) < 1e-10);

	if(routing) {
		second.ReadObservedRunoff(config.obs_runoff_filename);
		char start[15], end[15];
		config.startxtime.getDateString(start);
		config.endxtime.getDateString(end);
		second.PrepareObjectiveFunctions(start, end);
		second.FindObsQpercentile(start, end, 10.0);
		const double objective = second.CalcOneObjectiveFunction(start, end);
		assert(std::isfinite(objective));
		vector<double> gradient;
		assert(adjoint.ComputeGradient01(start, end, gradient));
		assert(adjoint.max_forward_mismatch < 1e-10);
		Param *parameter = second.param->linres_K_routing;
		const size_t index = std::find(second.param->allparamlist.begin(),
			second.param->allparamlist.end(), parameter) - second.param->allparamlist.begin();
		assert(index < gradient.size());
		const double original = parameter->value;
		const double delta = (parameter->max - parameter->min) * 1e-5;
		parameter->value = original + delta;
		second.ReadStartStateFile();
		second.Simulate();
		const double plus = second.CalcOneObjectiveFunction(start, end);
		parameter->value = original - delta;
		second.ReadStartStateFile();
		second.Simulate();
		const double minus = second.CalcOneObjectiveFunction(start, end);
		parameter->value = original;
		const double finite_difference = (plus - minus) / 2e-5;
		assert(std::fabs(gradient[index] - finite_difference) < 1e-5);
		adjoint.CheckAgainstFiniteDifferences(start, end, 1e-5);
		for(size_t t = 0; t < split; t++)
			assert(std::fabs(second.avg_gc->t_runoff_m3s[t] - flows[t + split]) < 1e-10);
	}
	for(size_t s = 0; s < metdata.nr_prcp_stats; s++) metdata.prcp[s] -= split;
	for(size_t s = 0; s < metdata.nr_tavg_stats; s++) metdata.tavg[s] -= split;
	metdata.year -= split;
	metdata.month -= split;
	metdata.day -= split;
	metdata.hour -= split;
	config.startxtime = original_start;
	config.endxtime = original_end;
	config.stps = original_steps;
	config.simple_routing = original_routing;
	assert(unlink((directory + "checkpoint.txt").c_str()) == 0);
}

static void CheckOutput(Catchment &catchment, GlobalConfig &config) {
	std::ifstream input(config.endStateFilename);
	assert(input);
	string line;
	string key;
	string date;
	size_t count;
	int routing;
	double stored;
	assert(input >> key >> date && key == "last_forcing_date");
	Xtime last_date;
	assert(last_date.setDate(date));
	const long long start = config.startxtime.getEpoch(), end = config.endxtime.getEpoch();
	assert(static_cast<long long>(last_date.getEpoch()) ==
		end - (end - start) % static_cast<long long>(config.dt));
	assert(input >> key >> count && key == "grid_cells" && count == catchment.n_gridcells);
	assert(input >> key >> routing && key == "simple_routing" && routing == int(config.simple_routing));
	assert(input >> key >> stored && key == "routing_storage_mm" && stored == catchment.routing_end_storage_mm);
	if(config.simple_routing) {
		const double k = catchment.param->linres_K_routing->value;
		assert(k > 0.0 && stored > 0.0);
		const double outflow = catchment.avg_gc->t_runoff_routing_mm[config.stps - 1];
		assert(std::fabs(stored - (outflow / k - outflow)) < 1e-10);
	} else {
		assert(stored == 0.0);
	}
	std::getline(input, line);
	assert(std::getline(input, line) && line.find("cell_index utm_east_m") == 0);
	for(size_t g = 0; g < catchment.n_gridcells; g++) {
		assert(std::getline(input, line));
		std::istringstream row(line);
		size_t index;
		assert(row >> index && index == g + 1);
		const GridCell *cell = catchment.gc[g];
		for(double expected : {cell->utmEast, cell->utmNorth, cell->elevation, cell->area,
			cell->landFraction, cell->lakeFraction, cell->reservoirFraction,
			cell->openandforest->ice, cell->openandforest->liquid, cell->openandforest->cold,
			cell->openandforest->soilmoisture, cell->openandforest->linres, cell->lowerz->lowerzone_mm}) {
			double actual;
			assert(row >> actual && actual == expected);
		}
		string extra;
		assert(!(row >> extra));
	}
	assert(!std::getline(input, line));
}

int main() {
	char path[] = "/tmp/drm-state-test-XXXXXX";
	assert(mkdtemp(path));
	const string directory = string(path) + "/";
	GlobalConfig config;
	config.globalfile = "../data/austen_sim/drm_config.txt";
	assert(config.readGlobalFile() == 0);
	config.catchment_directory = "../data/austen_sim/";
	config.climatedata_directory = "../data/era5_2003_2025/";
	config.ad_config_file = "../data/austen_sim/ad_config.txt";
	config.DiagnoseAndPrepare();
	config.endStateFilename = directory + "endstate.txt";

	MetData metdata(&config);
	metdata.readMetData();
	config.existStartStateFile = true;
	config.startxtime.changeDate(int(config.dt));
	std::cout.flush();
	fflush(nullptr);
	const pid_t climate_child = fork();
	assert(climate_child >= 0);
	if(climate_child == 0) {
		if(!freopen((directory + "forcing_error.log").c_str(), "w", stderr)) _exit(1);
		metdata.readOneMetFile(metdata.prcpstats, metdata.prcp, metdata.nr_prcp_stats, config.prcpdatafile);
		_exit(0);
	}
	int climate_status;
	assert(waitpid(climate_child, &climate_status, 0) == climate_child);
	assert(WIFEXITED(climate_status) && WEXITSTATUS(climate_status) != 0);
	assert(ReadFile(directory + "forcing_error.log").find("does not match STARTDATE and DT") != string::npos);
	assert(unlink((directory + "forcing_error.log").c_str()) == 0);
	config.startxtime.changeDate(-int(config.dt));
	config.existStartStateFile = false;
	Catchment catchment(&config, 0);
	catchment.ReadGridCellFile();
	catchment.CalcCatchmentCenter();
	catchment.SelectMetData(&metdata);

	bool failed = false;
	try {
		catchment.WriteEndStatefile();
	} catch(const std::runtime_error &) {
		failed = true;
	}
	assert(failed && access(config.endStateFilename.c_str(), F_OK) != 0);

	for(bool routing : {true, false}) {
		config.simple_routing = routing;
		catchment.InitGridCells();
		catchment.Simulate();
		catchment.WriteEndStatefile();
		CheckOutput(catchment, config);
	}
	const string valid = ReadFile(config.endStateFilename);
	const double saved = catchment.gc[0]->openandforest->ice;
	catchment.gc[0]->openandforest->ice = std::numeric_limits<double>::quiet_NaN();
	failed = false;
	try {
		catchment.WriteEndStatefile();
	} catch(const std::runtime_error &) {
		failed = true;
	}
	assert(failed && ReadFile(config.endStateFilename) == valid);
	catchment.gc[0]->openandforest->ice = saved;

	std::cout.flush();
	fflush(nullptr);
	const pid_t limited = fork();
	assert(limited >= 0);
	if(limited == 0) {
		std::signal(SIGXFSZ, SIG_IGN);
		const struct rlimit limit = {128, 128};
		if(setrlimit(RLIMIT_FSIZE, &limit) != 0) _exit(1);
		try {
			catchment.WriteEndStatefile();
		} catch(const std::runtime_error &) {
			_exit(0);
		}
		_exit(1);
	}
	int limited_status;
	assert(waitpid(limited, &limited_status, 0) == limited);
	assert(WIFEXITED(limited_status) && WEXITSTATUS(limited_status) == 0);
	assert(ReadFile(config.endStateFilename) == valid);
	size_t remaining_files = 0;
	for(const auto &entry : std::filesystem::directory_iterator(directory)) {
		assert(entry.path().filename() == "endstate.txt");
		remaining_files++;
	}
	assert(remaining_files == 1);

	const string filename = config.endStateFilename;
	config.endStateFilename = directory + "missing/endstate.txt";
	failed = false;
	try {
		catchment.WriteEndStatefile();
	} catch(const std::runtime_error &) {
		failed = true;
	}
	assert(failed && ReadFile(filename) == valid);
	config.endStateFilename = directory;
	failed = false;
	try {
		catchment.WriteEndStatefile();
	} catch(const std::runtime_error &) {
		failed = true;
	}
	assert(failed);
	config.endStateFilename = filename;

	vector<std::array<double, 6>> saved_states;
	for(size_t g = 0; g < catchment.n_gridcells; g++) saved_states.push_back(CellState(catchment.gc[g]));
	const Xtime original_start = config.startxtime;
	config.startxtime = config.endxtime;
	config.startxtime.changeDate(int(config.dt));
	config.startStateFilename = filename;
	catchment.InitGridCells();
	catchment.ReadStartStateFile();
	for(size_t g = 0; g < catchment.n_gridcells; g++) {
		const GridCell *cell = catchment.gc[g];
		const auto &state = saved_states[g];
		assert(cell->openandforest->ice == state[0] && cell->openandforest->liquid == state[1] &&
			cell->openandforest->cold == state[2] && cell->openandforest->initial_soil_moisture == state[3] &&
			cell->openandforest->linres_init == state[4] && cell->lowerz->lowerzone_mm == state[5]);
	}

	const string invalid_file = directory + "invalid.txt";
	auto expect_rejected = [&](const string &contents) {
		WriteFile(invalid_file, contents);
		config.startStateFilename = invalid_file;
		catchment.InitGridCells();
		catchment.gc[0]->openandforest->ice = 123.0;
		catchment.routing_start_storage_mm = 2.0;
		bool rejected = false;
		try {
			catchment.ReadStartStateFile();
		} catch(const std::runtime_error &) {
			rejected = true;
		}
		assert(rejected && catchment.gc[0]->openandforest->ice == 123.0 &&
			catchment.routing_start_storage_mm == 2.0);
	};
	string old_format = valid;
	const size_t metadata_start = old_format.find('\n') + 1;
	assert(metadata_start != 0);
	old_format.insert(metadata_start, "last_forcing_second_of_hour 0\ntimestep_seconds " +
		std::to_string(config.dt) + "\n");
	expect_rejected(old_format);
	expect_rejected("DRM_END_STATE 2\n" + old_format);
	ReplaceLine(old_format, "last_forcing_date",
		"last_forcing_epoch_seconds " + std::to_string(config.endxtime.getEpoch()));
	const size_t offset_start = old_format.find("last_forcing_second_of_hour ");
	assert(offset_start != string::npos);
	old_format.erase(offset_start, old_format.find('\n', offset_start) + 1 - offset_start);
	expect_rejected("DRM_END_STATE 1\n" + old_format);
	string invalid = valid;
	ReplaceLine(invalid, "grid_cells", "grid_cells 1");
	expect_rejected(invalid);
	invalid = valid;
	ReplaceLine(invalid, "simple_routing", "simple_routing 1");
	expect_rejected(invalid);
	invalid = valid;
	ReplaceLine(invalid, "last_forcing_date", "last_forcing_date 2026-02-31-00");
	expect_rejected(invalid);
	invalid = valid;
	ReplaceLine(invalid, "last_forcing_date", "last_forcing_date 2026-01-01");
	expect_rejected(invalid);
	invalid = valid;
	ReplaceLine(invalid, "last_forcing_date", "last_forcing_date 2025-01-01-00");
	expect_rejected(invalid);
	invalid = valid;
	const size_t first_row = invalid.find("\n1 ", invalid.find("cell_index"));
	assert(first_row != string::npos);
	const size_t first_coordinate = invalid.find(' ', first_row + 1) + 1;
	const size_t coordinate_end = invalid.find(' ', first_coordinate);
	invalid.replace(first_coordinate, coordinate_end - first_coordinate, "-123");
	expect_rejected(invalid);
	invalid = valid;
	const size_t last_row = invalid.rfind('\n', invalid.size() - 2);
	assert(last_row != string::npos);
	invalid.erase(last_row + 1);
	invalid += "invalid\n";
	expect_rejected(invalid);
	expect_rejected(valid + "1 2 3\n");
	invalid = valid;
	ReplaceLine(invalid, "routing_storage_mm", "routing_storage_mm nan");
	expect_rejected(invalid);

	string legacy = "ice liquid cold soil reservoir lowerzone\n";
	for(size_t g = 0; g < catchment.n_gridcells; g++) legacy += "1 0.1 0 30 20 5\n";
	expect_rejected(legacy);

	const Xtime original_end = config.endxtime;
	const size_t original_dt = config.dt;
	config.simple_routing = false;
	config.dt = 3600;
	assert(config.startxtime.setDate("2024-12-31-22"));
	assert(config.endxtime.setDate("2024-12-31-23"));
	catchment.WriteEndStatefile();
	const string hourly = ReadFile(filename);
	assert(hourly.find("last_forcing_date 2024-12-31-23\ngrid_cells ") == 0);
	assert(config.startxtime.setDate("2025-01-01-00"));
	config.startStateFilename = filename;
	catchment.InitGridCells();
	catchment.ReadStartStateFile();
	config.dt = 7200;
	expect_rejected(hourly);
	config.startxtime.changeDate(3600);
	config.startStateFilename = filename;
	catchment.ReadStartStateFile();

	auto expect_time_rejected = [&](const string &message) {
		config.startStateFilename = filename;
		catchment.gc[0]->openandforest->ice = 123.0;
		catchment.routing_start_storage_mm = 2.0;
		bool read_rejected = false, write_rejected = false;
		try {
			catchment.ReadStartStateFile();
		} catch(const std::runtime_error &error) {
			read_rejected = string(error.what()).find(message) != string::npos;
		}
		try {
			catchment.WriteEndStatefile();
		} catch(const std::runtime_error &error) {
			write_rejected = string(error.what()).find(message) != string::npos;
		}
		assert(read_rejected && write_rejected && ReadFile(filename) == hourly);
		assert(catchment.gc[0]->openandforest->ice == 123.0 && catchment.routing_start_storage_mm == 2.0);
	};
	for(size_t invalid_dt : {size_t(0), size_t(1800), size_t(5400)}) {
		config.dt = invalid_dt;
		expect_time_rejected("DT to be a positive whole number of hours");
	}
	config.dt = 3600;
	config.startxtime.changeDate(60);
	expect_time_rejected("STARTDATE to be aligned to a whole hour");
	config.dt = original_dt;
	config.endxtime = original_end;
	assert(unlink(invalid_file.c_str()) == 0);
	config.startxtime = original_start;
	CheckSplitRun(config, metdata, directory, true);
	CheckSplitRun(config, metdata, directory, false);
	assert(unlink(filename.c_str()) == 0);
	assert(rmdir(path) == 0);
	std::cout << "End-state tests passed\n";
}
