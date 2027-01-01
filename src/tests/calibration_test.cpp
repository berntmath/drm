/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     calibration_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests calibration sampling, reproducibility, and calibration output.

********************************************************************************/

#include "Drm.h"
#include "Matrix.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <sstream>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

static void CheckDETrials() {
	Calibration calibration;
	const vector<vector<double>> population = {
		{0.01, 0.07, 0.21, 0.10, 0.93},
		{0.28, 0.14, 0.67, 0.91, 0.32},
		{0.44, 0.83, 0.16, 0.38, 0.71},
		{0.97, 0.54, 0.79, 0.06, 0.11},
		{0.62, 0.34, 0.03, 0.72, 0.58},
		{0.15, 0.97, 0.45, 0.53, 0.04}
	};
	std::mt19937_64 first_rng(42), repeated_rng(42), different_rng(43);
	const auto trials = calibration.GenerateDETrials(population, 2.0, 1.0, first_rng);
	assert(trials == calibration.GenerateDETrials(population, 2.0, 1.0, repeated_rng));
	assert(trials != calibration.GenerateDETrials(population, 2.0, 1.0, different_rng));
	assert(trials.size() == population.size());

	bool saw_lower_reflection = false, saw_upper_reflection = false;
	for(size_t target = 0; target < population.size(); target++) {
		assert(trials[target].size() == population[target].size());
		bool found_donors = false;
		for(size_t a = 0; a < population.size(); a++) {
			for(size_t b = 0; b < population.size(); b++) {
				for(size_t c = 0; c < population.size(); c++) {
					if(a == target || b == target || c == target || a == b || a == c || b == c) continue;
					bool matches = true, lower = false, upper = false;
					for(size_t p = 0; p < population[target].size(); p++) {
						double value = population[a][p] + 2.0 * (population[b][p] - population[c][p]);
						lower = lower || value < 0.0;
						upper = upper || value > 1.0;
						if(value < 0.0) value = -value;
						if(value > 1.0) value = 2.0 - value;
						if(value < 0.0) value = -value;
						if(std::fabs(value - trials[target][p]) > 1e-14) matches = false;
					}
					if(matches) {
						found_donors = true;
						saw_lower_reflection = saw_lower_reflection || lower;
						saw_upper_reflection = saw_upper_reflection || upper;
					}
				}
			}
		}
		assert(found_donors);
		for(double value : trials[target]) assert(std::isfinite(value) && value >= 0.0 && value <= 1.0);
	}
	assert(saw_lower_reflection && saw_upper_reflection);
	const auto next = calibration.GenerateDETrials(trials, 0.5, 0.9, first_rng);
	const auto repeated_next = calibration.GenerateDETrials(trials, 0.5, 0.9, repeated_rng);
	assert(next == repeated_next && next != trials);

	std::mt19937_64 crossover_rng(42);
	const auto one_coordinate = calibration.GenerateDETrials(population, 0.31, 0.0, crossover_rng);
	for(size_t target = 0; target < population.size(); target++) {
		size_t changed = 0;
		for(size_t p = 0; p < population[target].size(); p++)
			if(one_coordinate[target][p] != population[target][p]) changed++;
		assert(changed == 1);
	}
	const vector<vector<double>> endpoints(4, vector<double>{0.0, 1.0});
	std::mt19937_64 endpoint_rng(42);
	assert(calibration.GenerateDETrials(endpoints, 2.0, 0.0, endpoint_rng) == endpoints);

	const auto large_population = calibration.GenerateLHS(2000, 73, 123);
	std::mt19937_64 large_rng(42), large_repeated_rng(42);
	const auto large_trials = calibration.GenerateDETrials(large_population, 0.5, 0.9, large_rng);
	assert(large_trials.size() == 2000);
	assert(large_trials == calibration.GenerateDETrials(large_population, 0.5, 0.9, large_repeated_rng));
	for(const auto &trial : large_trials) {
		assert(trial.size() == 73);
		for(double value : trial) assert(std::isfinite(value) && value >= 0.0 && value <= 1.0);
	}

	auto expect_invalid = [&](const vector<vector<double>> &input, double factor, double crossover) {
		std::mt19937_64 rng(42), untouched(42);
		bool rejected = false;
		try {
			calibration.GenerateDETrials(input, factor, crossover, rng);
		} catch(const std::invalid_argument &) {
			rejected = true;
		}
		assert(rejected && rng == untouched);
	};
	expect_invalid({}, 0.5, 0.9);
	expect_invalid(vector<vector<double>>(3, vector<double>{0.5}), 0.5, 0.9);
	expect_invalid(vector<vector<double>>(4), 0.5, 0.9);
	auto invalid = population;
	invalid[1].pop_back();
	expect_invalid(invalid, 0.5, 0.9);
	invalid = population;
	invalid[1][0] = std::numeric_limits<double>::quiet_NaN();
	expect_invalid(invalid, 0.5, 0.9);
	invalid[1][0] = -0.01;
	expect_invalid(invalid, 0.5, 0.9);
	invalid[1][0] = 1.01;
	expect_invalid(invalid, 0.5, 0.9);
	for(double factor : {0.0, -0.1, 2.01, std::numeric_limits<double>::infinity(),
	                     std::numeric_limits<double>::quiet_NaN()})
		expect_invalid(population, factor, 0.9);
	for(double crossover : {-0.01, 1.01, std::numeric_limits<double>::infinity(),
	                        std::numeric_limits<double>::quiet_NaN()})
		expect_invalid(population, 0.5, crossover);
}

static void CheckDEPopulationSelection() {
	GlobalConfig config;
	config.n_closest_stations_airt = 2;
	config.n_closest_stations_prcp = 2;
	config.param_n_discrete_levels = 10;
	GlobalParam params(&config);
	const size_t offset = params.paramlist.size();
	vector<DECandidate> candidates;
	for(size_t i = 0; i < 12; i++) {
		vector<double> point(params.allparamlist.size(), 0.2);
		point[0] = 0.1 + 0.03 * i;
		point[offset] = 0.25;
		point[offset + 1] = 0.5;
		point[offset + 2] = 0.2;
		point[offset + 3] = 0.4;
		if(i == 11) std::fill(point.begin(), point.begin() + offset, 0.95);
		candidates.push_back({point, 0.95 - 0.04 * i, "LHS", i + 1, "42", "", "", "", ""});
	}
	candidates[1].coordinates = candidates[0].coordinates;
	for(size_t p = offset; p < candidates[1].coordinates.size(); p++)
		candidates[1].coordinates[p] *= 2.0;
	Calibration calibration;
	const auto selected = calibration.SelectDEPopulation(candidates, params, 8);
	assert(selected.size() == 8);
	assert(selected[0] == 0 && selected[1] == 2 && selected[2] == 11);
	assert(std::find(selected.begin(), selected.end(), 1) == selected.end());
	assert(selected == calibration.SelectDEPopulation(candidates, params, 8));

	auto expect_invalid = [&](const vector<DECandidate> &input, size_t count) {
		bool rejected = false;
		try {
			calibration.SelectDEPopulation(input, params, count);
		} catch(const std::invalid_argument &) {
			rejected = true;
		}
		assert(rejected);
	};
	expect_invalid(candidates, 3);
	expect_invalid(vector<DECandidate>(3, candidates[0]), 4);
	expect_invalid(vector<DECandidate>(8, candidates[0]), 4);
	auto invalid = candidates;
	invalid[0].score = 0.2;
	expect_invalid(invalid, 8);
	invalid = candidates;
	invalid[0].coordinates[offset] = invalid[0].coordinates[offset + 1] = 0.0;
	expect_invalid(invalid, 8);

	vector<DECandidate> near_duplicates;
	for(size_t i = 0; i < 20; i++) {
		auto candidate = candidates[0];
		candidate.coordinates[0] += i * 1e-14;
		near_duplicates.push_back(candidate);
	}
	for(size_t i = 0; i < 3; i++) {
		auto candidate = candidates[0];
		candidate.coordinates[0] += 0.1 * (i + 1);
		candidate.score = 0.3;
		near_duplicates.push_back(candidate);
	}
	const auto expanded = calibration.SelectDEPopulation(near_duplicates, params, 4);
	assert(expanded.size() == 4 && expanded[0] == 0);
	for(size_t i = 1; i < expanded.size(); i++) assert(expanded[i] >= 20);
	near_duplicates.pop_back();
	expect_invalid(near_duplicates, 4);
}

static void CheckMorrisDesignAndEffects() {
	Calibration calibration;
	for(size_t levels : {size_t(4), size_t(6)}) {
		const auto design = calibration.GenerateMorris(10, 3, levels, 42);
		const auto repeated = calibration.GenerateMorris(10, 3, levels, 42);
		const auto different = calibration.GenerateMorris(10, 3, levels, 43);
		assert(design.size() == 10);
		bool saw_positive = false, saw_negative = false, saw_endpoint = false, saw_difference = false;
		vector<double> scores;
		for(size_t t = 0; t < design.size(); t++) {
			const auto &trajectory = design[t];
			assert(trajectory.points == repeated[t].points);
			assert(trajectory.parameter_order == repeated[t].parameter_order);
			if(trajectory.points != different[t].points || trajectory.parameter_order != different[t].parameter_order)
				saw_difference = true;
			assert(trajectory.points.size() == 4 && trajectory.parameter_order.size() == 3);
			vector<bool> visited(3, false);
			for(const auto &point : trajectory.points) {
				assert(point.size() == 3);
				for(double coordinate : point) {
					assert(coordinate >= 0.0 && coordinate <= 1.0);
					assert(std::fabs(coordinate * (levels - 1) - std::round(coordinate * (levels - 1))) < 1e-12);
					if(coordinate == 1.0) saw_endpoint = true;
				}
				scores.push_back(2.0 * point[0] - 3.0 * point[1] + 0.5 * point[2] - 5.0);
				assert(scores.back() < 0.2);
			}
			for(size_t step = 0; step < 3; step++) {
				const size_t parameter = trajectory.parameter_order[step];
				assert(parameter < 3 && !visited[parameter]);
				visited[parameter] = true;
				for(size_t p = 0; p < 3; p++) {
					const double difference = trajectory.points[step + 1][p] - trajectory.points[step][p];
					if(p != parameter) assert(difference == 0.0);
					else {
						assert(std::fabs(std::fabs(difference) - double(levels / 2) / double(levels - 1)) < 1e-12);
						saw_positive = saw_positive || difference > 0.0;
						saw_negative = saw_negative || difference < 0.0;
					}
				}
			}
		}
		assert(saw_positive && saw_negative && saw_endpoint && saw_difference);
		const auto effects = calibration.CalculateMorrisEffects(design, scores, vector<string>(scores.size()));
		assert(effects.size() == 30);
		const double expected[] = {2.0, -3.0, 0.5};
		for(size_t i = 0; i < effects.size(); i++) {
			const auto &effect = effects[i];
			assert(effect.trajectory == i / 3 && effect.step == i % 3);
			assert(effect.parameter == design[effect.trajectory].parameter_order[effect.step]);
			assert(effect.signed_step ==
				design[effect.trajectory].points[effect.step + 1][effect.parameter] -
				design[effect.trajectory].points[effect.step][effect.parameter]);
			assert(effect.error.empty() && std::fabs(effect.value - expected[effect.parameter]) < 1e-12);
		}

		vector<string> errors(scores.size());
		errors[1] = "invalid point";
		const auto partial = calibration.CalculateMorrisEffects(design, scores, errors);
		assert(std::isnan(partial[0].value) && partial[0].error.find("After point: invalid point") != string::npos);
		assert(std::isnan(partial[1].value) && partial[1].error.find("Before point: invalid point") != string::npos);
		assert(partial[2].error.empty() && std::isfinite(partial[2].value));
		errors[0] = "another invalid point";
		const auto both_invalid = calibration.CalculateMorrisEffects(design, scores, errors);
		assert(both_invalid[0].error.find("Before point: another invalid point") != string::npos);
		assert(both_invalid[0].error.find("After point: invalid point") != string::npos);
	}

	for(const auto &args : {std::array<size_t, 3>{0, 1, 4}, {1, 0, 4}, {1, 1, 3}, {1, 1, 5}}) {
		bool rejected = false;
		try {
			calibration.GenerateMorris(args[0], args[1], args[2], 42);
		} catch(const std::invalid_argument &) { rejected = true; }
		assert(rejected);
	}
	if(std::numeric_limits<size_t>::max() > (std::uint64_t(1) << 53)) {
		bool rejected = false;
		try {
			calibration.GenerateMorris(1, 1, static_cast<size_t>((std::uint64_t(1) << 53) + 2), 42);
		} catch(const std::invalid_argument &) { rejected = true; }
		assert(rejected);
	}
	const vector<MorrisTrajectory> nonlinear = {
		{{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}}, {0, 1}},
		{{{1.0, 1.0}, {0.0, 1.0}, {0.0, 0.0}}, {0, 1}}
	};
	const auto nonlinear_effects = calibration.CalculateMorrisEffects(
		nonlinear, {0.0, 0.0, 1.0, 1.0, 0.0, 0.0}, vector<string>(6));
	assert(nonlinear_effects.size() == 4);
	assert(nonlinear_effects[0].value == 0.0 && nonlinear_effects[1].value == 1.0);
	assert(nonlinear_effects[2].value == 1.0 && nonlinear_effects[3].value == 0.0);
	const vector<MorrisTrajectory> overflow_design = {{{{0.0}, {1.0}}, {0}}};
	const auto overflow_effects = calibration.CalculateMorrisEffects(overflow_design,
		{-std::numeric_limits<double>::max(), std::numeric_limits<double>::max()}, vector<string>(2));
	assert(std::isnan(overflow_effects[0].value) && !overflow_effects[0].error.empty());
	auto malformed = calibration.GenerateMorris(1, 3, 4, 42);
	malformed[0].parameter_order[1] = malformed[0].parameter_order[0];
	bool rejected = false;
	try {
		calibration.CalculateMorrisEffects(malformed, vector<double>(4, 0.0), vector<string>(4));
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	malformed = calibration.GenerateMorris(1, 3, 4, 42);
	malformed[0].points[1][malformed[0].parameter_order[1]] = 0.123;
	rejected = false;
	try {
		calibration.CalculateMorrisEffects(malformed, vector<double>(4, 0.0), vector<string>(4));
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	const auto valid = calibration.GenerateMorris(1, 3, 4, 42);
	rejected = false;
	try {
		calibration.CalculateMorrisEffects(valid, vector<double>(3, 0.0), vector<string>(3));
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	vector<double> nonfinite(4, 0.0);
	nonfinite[0] = std::numeric_limits<double>::quiet_NaN();
	rejected = false;
	try {
		calibration.CalculateMorrisEffects(valid, nonfinite, vector<string>(4));
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
}

static void CheckMorrisSummaries() {
	Calibration calibration;
	const double nan = std::numeric_limits<double>::quiet_NaN();
	const vector<MorrisEffect> effects = {
		{0, 0, 0, 0.5, -2.0, ""}, {1, 0, 0, -0.5, 4.0, ""},
		{2, 0, 0, 0.5, 0.0, ""}, {0, 1, 1, 0.5, -3.0, ""},
		{1, 1, 1, 0.5, nan, "invalid endpoint"}, {0, 2, 2, 0.5, nan, "invalid endpoint"}
	};
	const auto summary = calibration.SummarizeMorrisEffects(effects, 3);
	assert(summary.size() == 3);
	assert(summary[0].valid_effects == 3 && summary[0].invalid_effects == 0);
	assert(std::fabs(summary[0].mu - 2.0 / 3.0) < 1e-12);
	assert(std::fabs(summary[0].mu_star - 2.0) < 1e-12);
	assert(std::fabs(summary[0].sigma - std::sqrt(28.0 / 3.0)) < 1e-12);
	assert(summary[1].valid_effects == 1 && summary[1].invalid_effects == 1);
	assert(summary[1].mu == -3.0 && summary[1].mu_star == 3.0 && std::isnan(summary[1].sigma));
	assert(summary[2].valid_effects == 0 && summary[2].invalid_effects == 1);
	assert(std::isnan(summary[2].mu) && std::isnan(summary[2].mu_star) && std::isnan(summary[2].sigma));
	bool rejected = false;
	try {
		calibration.SummarizeMorrisEffects({{0, 0, 0, 1.0, nan, ""}}, 1);
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	rejected = false;
	try {
		calibration.SummarizeMorrisEffects({{0, 0, 1, 1.0, 1.0, ""}}, 1);
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	rejected = false;
	try {
		calibration.SummarizeMorrisEffects({
			{0, 0, 0, 1.0, -std::numeric_limits<double>::max(), ""},
			{1, 0, 0, 1.0, std::numeric_limits<double>::max(), ""}}, 1);
	} catch(const std::overflow_error &) { rejected = true; }
	assert(rejected);
}

static void CheckSobolDesign() {
	Calibration calibration;
	const vector<vector<double>> reference = {
		{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}, {0.75, 0.25, 0.25},
		{0.25, 0.75, 0.75}, {0.375, 0.375, 0.625},
		{0.875, 0.875, 0.125}, {0.625, 0.125, 0.875},
		{0.125, 0.625, 0.375}
	};
	assert(calibration.GenerateSobol(8, 3, 42, false) == reference);
	assert(calibration.GenerateSobol(8, 3, 0, false) == reference);

	// Reference values independently generated with SciPy's Joe-Kuo D(6) table.
	const auto high_dim = calibration.GenerateSobol(32768, 256, 0, false);
	const size_t rows[] = {31, 255, 1023, 32767};
	const size_t columns[] = {0, 3, 72, 255};
	const double expected[][4] = {
		{0.03125, 0.96875, 0.71875, 0.59375},
		{0.00390625, 0.57421875, 0.94921875, 0.51953125},
		{0.0009765625, 0.1455078125, 0.5048828125, 0.8427734375},
		{0.000030517578125, 0.507843017578125, 0.356292724609375, 0.067230224609375}
	};
	for(size_t r = 0; r < 4; r++) {
		for(size_t c = 0; c < 4; c++) assert(high_dim[rows[r]][columns[c]] == expected[r][c]);
	}

	const auto shifted = calibration.GenerateSobol(32768, 73, 42);
	assert(shifted == calibration.GenerateSobol(32768, 73, 42));
	assert(shifted != calibration.GenerateSobol(32768, 73, 43));
	const auto prefix = calibration.GenerateSobol(16, 73, 42);
	assert(std::equal(prefix.begin(), prefix.end(), shifted.begin()));
	for(const bool shift : {false, true}) {
		const auto partial = calibration.GenerateSobol(500, 73, 42, shift);
		const auto complete = calibration.GenerateSobol(512, 73, 42, shift);
		assert(partial.size() == 500);
		assert(std::equal(partial.begin(), partial.end(), complete.begin()));
	}
	const auto unshifted = calibration.GenerateSobol(16, 73, 0, false);
	for(size_t p = 0; p < 73; p++) {
		vector<size_t> counts(shifted.size(), 0);
		const auto shift = static_cast<std::uint32_t>(std::ldexp(shifted[0][p], 32));
		for(size_t i = 0; i < shifted.size(); i++) {
			const double value = shifted[i][p];
			assert(value >= 0.0 && value < 1.0);
			counts[static_cast<size_t>(value * shifted.size())]++;
			if(i < unshifted.size()) {
				const auto raw = static_cast<std::uint32_t>(std::ldexp(unshifted[i][p], 32));
				const auto actual = static_cast<std::uint32_t>(std::ldexp(value, 32));
				assert(actual == (raw ^ shift));
			}
		}
		for(size_t count : counts) assert(count == 1);
	}
	assert(calibration.GenerateSobol(1, 1, 0, false)[0][0] == 0.0);

	auto expect_rejected = [&](size_t n_samples, size_t n_params) {
		bool rejected = false;
		try {
			calibration.GenerateSobol(n_samples, n_params, 42);
		} catch(const std::invalid_argument &) {
			rejected = true;
		}
		assert(rejected);
	};
	expect_rejected(0, 1);
	expect_rejected(1, 0);
	expect_rejected(1, 257);
	if(std::numeric_limits<size_t>::max() > (std::uint64_t(1) << 32)) {
		expect_rejected(static_cast<size_t>(std::uint64_t(1) << 33), 1);
	}
}

static void CheckSobolConfig() {
	char path[] = "/tmp/drm-sobol-config-XXXXXX";
	int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	auto write = [&](const string &contents) {
		std::ofstream out(path);
		assert(out.is_open());
		out << contents;
		out.close();
		assert(out.good());
	};
	GlobalConfig defaults;
	assert(defaults.sobol_samples == 0 && defaults.sobol_seed == 0);
	for(const size_t seed : {size_t(0), size_t(42)}) {
		write("SOBOL_SAMPLES 500\nSOBOL_SEED " + std::to_string(seed) + "\n");
		GlobalConfig config;
		config.globalfile = path;
		assert(config.readGlobalFile() == 0);
		assert(config.sobol_samples == 500 && config.sobol_seed == seed);
	}
	for(const string &contents : {string("SOBOL_SAMPLES -1\n"), string("SOBOL_SEED -1\n"),
	                              string("SOBOL_SAMPLES 999999999999999999999999999999\n"),
	                              string("SOBOL_SEED 999999999999999999999999999999\n")}) {
		write(contents);
		std::cout.flush();
		pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.globalfile = path;
			config.readGlobalFile();
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	assert(unlink(path) == 0);
}

static void CheckMorrisConfig() {
	char path[] = "/tmp/drm-morris-config-XXXXXX";
	const int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	auto write = [&](const string &contents) {
		std::ofstream out(path);
		assert(out.is_open());
		out << contents;
		out.close();
		assert(out.good());
	};
	GlobalConfig defaults;
	assert(defaults.morris_trajectories == 0 && defaults.morris_levels == 4 && defaults.morris_seed == 0);
	write("MORRIS_TRAJECTORIES 10\nMORRIS_LEVELS 6\nMORRIS_SEED 42\n");
	GlobalConfig config;
	config.globalfile = path;
	assert(config.readGlobalFile() == 0);
	assert(config.morris_trajectories == 10 && config.morris_levels == 6 && config.morris_seed == 42);
	for(const string &contents : {string("MORRIS_TRAJECTORIES -1\n"), string("MORRIS_LEVELS -1\n"),
		string("MORRIS_SEED -1\n"), string("MORRIS_SEED 999999999999999999999999999999\n")}) {
		write(contents);
		std::cout.flush();
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig invalid;
			invalid.globalfile = path;
			invalid.readGlobalFile();
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	for(size_t levels : {size_t(0), size_t(3), size_t(5)}) {
		std::cout.flush();
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig invalid;
			invalid.mode_calibration = true;
			invalid.morris_trajectories = 1;
			invalid.morris_levels = levels;
			invalid.n_threads = 1;
			Mode mode(&invalid, nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	for(size_t threads : {size_t(0), size_t(2)}) {
		std::cout.flush();
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig invalid;
			invalid.mode_calibration = true;
			invalid.morris_trajectories = 1;
			invalid.n_threads = threads;
			invalid.branch_counters = threads > 0;
			Mode mode(&invalid, nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	assert(unlink(path) == 0);
}

static void CheckLhsDesign() {
	Calibration calibration;
	for(const size_t n_samples : {size_t(1), size_t(2), size_t(7), size_t(100), size_t(1000), size_t(50000)}) {
		for(const size_t n_params : {size_t(1), size_t(73)}) {
			const auto design = calibration.GenerateLHS(n_samples, n_params, 42);
			assert(design.size() == n_samples);
			for(const auto &row : design) {
				assert(row.size() == n_params);
				for(const double value : row) assert(value >= 0.0 && value < 1.0);
			}
			for(size_t p = 0; p < n_params; p++) {
				vector<size_t> counts(n_samples, 0);
				for(const auto &row : design) {
					const size_t stratum = static_cast<size_t>(row[p] * n_samples);
					assert(stratum < n_samples);
					counts[stratum]++;
				}
				for(const size_t count : counts) assert(count == 1);
			}
			assert(design == calibration.GenerateLHS(n_samples, n_params, 42));
			assert(design != calibration.GenerateLHS(n_samples, n_params, 43));
		}
	}
	for(const auto &dimensions : {std::pair<size_t, size_t>(0, 1), std::pair<size_t, size_t>(1, 0)}) {
		bool rejected = false;
		try {
			calibration.GenerateLHS(dimensions.first, dimensions.second, 42);
		} catch(const std::invalid_argument &) {
			rejected = true;
		}
		assert(rejected);
	}
}

static void CheckLhsConfig() {
	char path[] = "/tmp/drm-lhs-config-XXXXXX";
	int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	auto write = [&](const string &contents) {
		std::ofstream out(path);
		assert(out.is_open());
		out << contents;
		out.close();
		assert(out.good());
	};

	GlobalConfig defaults;
	assert(defaults.lhs_samples == 0);
	assert(defaults.use_lhs_clock_seed);

	for(const string &contents : {string(""), string("LHS_SAMPLES 100\n")}) {
		write(contents);
		GlobalConfig config;
		config.globalfile = path;
		assert(config.readGlobalFile() == 0);
		assert(config.lhs_samples == (contents.empty() ? 0u : 100u));
		assert(config.use_lhs_clock_seed);
	}
	for(const size_t seed : {size_t(0), size_t(42)}) {
		write("LHS_SAMPLES 100\nLHS_SEED " + std::to_string(seed) + "\n");
		GlobalConfig config;
		config.globalfile = path;
		assert(config.readGlobalFile() == 0);
		assert(config.lhs_samples == 100);
		assert(config.lhs_seed == seed);
		assert(!config.use_lhs_clock_seed);
	}
	for(const string &contents : {string("LHS_SAMPLES -1\n"), string("LHS_SEED -1\n"),
	                              string("LHS_SEED 999999999999999999999999999999\n")}) {
		write(contents);
		std::cout.flush();
		pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.globalfile = path;
			config.readGlobalFile();
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	assert(unlink(path) == 0);
}

static void CheckLhsWorkerConfig() {
	for(const bool sobol : {false, true}) for(size_t workers : {size_t(0), size_t(2)}) {
		std::cout.flush();
		pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.mode_calibration = true;
			if(sobol) config.sobol_samples = 2;
			else config.lhs_samples = 2;
			config.n_threads = workers;
			config.branch_counters = workers > 0;
			Mode mode(&config, nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
}

static void CheckCalibrationWorkerConfig() {
	for(int scenario = 0; scenario < 4; scenario++) {
		std::cout.flush();
		pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.mode_calibration = true;
			config.n_threads = scenario == 0 ? 0 : 2;
			config.bayesian_epochs = scenario == 1 || scenario == 2 ? 1 : 0;
			config.n_parametersets_pr_catchment = scenario == 1 ? 0 : 1;
			config.gradient_epochs = scenario == 3 ? 1 : 0;
			config.branch_counters = scenario >= 2;
			Mode mode(&config, nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
}

static void CheckDEConfig() {
	char path[] = "/tmp/drm-de-config-XXXXXX";
	const int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	auto write = [&](const string &contents) {
		std::ofstream out(path);
		assert(out.is_open());
		out << contents;
		out.close();
		assert(out.good());
	};
	GlobalConfig defaults;
	assert(defaults.de_population_size == 2000 && defaults.de_generations == 0);
	assert(defaults.de_mutation_factor == 0.5 && defaults.de_crossover_rate == 0.9);
	assert(defaults.de_seed == 42);
	for(const string key : {"DE_POPULATION_SIZE", "DE_GENERATIONS", "DE_MUTATION_FACTOR",
	                       "DE_CROSSOVER_RATE", "DE_SEED"})
		assert(!GlobalConfig::IsAdKey(key));

	write("DE_POPULATION_SIZE 20\nDE_GENERATIONS 3\nDE_MUTATION_FACTOR 2\n"
	      "DE_CROSSOVER_RATE 0\nDE_SEED 42\n");
	GlobalConfig config;
	config.globalfile = path;
	assert(config.readGlobalFile() == 0);
	assert(config.de_population_size == 20 && config.de_generations == 3);
	assert(config.de_mutation_factor == 2.0 && config.de_crossover_rate == 0.0 && config.de_seed == 42);
	write("DE_POPULATION_SIZE 4\nDE_GENERATIONS 0\nDE_MUTATION_FACTOR 0.001\n"
	      "DE_CROSSOVER_RATE 1\nDE_SEED 0\n");
	GlobalConfig bounds;
	bounds.globalfile = path;
	assert(bounds.readGlobalFile() == 0);
	assert(bounds.de_population_size == 4 && bounds.de_generations == 0);
	assert(bounds.de_mutation_factor == 0.001 && bounds.de_crossover_rate == 1.0 && bounds.de_seed == 0);

	for(const string setting : {"DE_POPULATION_SIZE 3", "DE_POPULATION_SIZE -1",
	                            "DE_GENERATIONS -1", "DE_SEED -1",
	                            "DE_SEED 18446744073709551616",
	                            "DE_MUTATION_FACTOR 0", "DE_MUTATION_FACTOR -0.1",
	                            "DE_MUTATION_FACTOR 2.01", "DE_MUTATION_FACTOR nan",
	                            "DE_CROSSOVER_RATE -0.01", "DE_CROSSOVER_RATE 1.01",
	                            "DE_CROSSOVER_RATE inf"}) {
		write(setting + "\n");
		int descriptors[2];
		assert(pipe(descriptors) == 0);
		std::cout.flush();
		std::cerr.flush();
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			close(descriptors[0]);
			assert(dup2(descriptors[1], STDERR_FILENO) >= 0);
			close(descriptors[1]);
			GlobalConfig invalid;
			invalid.globalfile = path;
			invalid.readGlobalFile();
			_exit(0);
		}
		close(descriptors[1]);
		string output;
		char buffer[256];
		ssize_t count;
		while((count = read(descriptors[0], buffer, sizeof(buffer))) > 0) output.append(buffer, count);
		close(descriptors[0]);
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
		assert(output.find(string(path) + ":1: " + setting.substr(0, setting.find(' '))) != string::npos);
	}
	assert(unlink(path) == 0);
}

static void CheckDEWorkerConfig() {
	for(size_t scenario = 0; scenario < 3; scenario++) {
		std::cout.flush();
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.mode_calibration = true;
			config.de_generations = 1;
			config.enum_objective_criteria = scenario == 2 ? MAE : KGE;
			config.n_threads = scenario == 0 ? 0 : 2;
			config.branch_counters = scenario == 1;
			Mode mode(&config, nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
}

static void CheckLearningRateConfig() {
	char path[] = "/tmp/drm-bayesian-config-XXXXXX";
	int fd = mkstemp(path);
	assert(fd >= 0);
	close(fd);
	auto write = [&](const string &value) {
		std::ofstream out(path);
		assert(out.is_open());
		out << "BAYESIAN_LEARNING_RATE " << value << "\n";
		out.close();
		assert(out.good());
	};
	GlobalConfig defaults;
	assert(defaults.bayesian_learning_rate == 0.01);
	assert(!GlobalConfig::IsAdKey("BAYESIAN_LEARNING_RATE"));
	for(const string value : {"0", "0.01", "0.999"}) {
		write(value);
		GlobalConfig config;
		config.globalfile = path;
		assert(config.readGlobalFile() == 0);
		assert(config.bayesian_learning_rate == std::stod(value));
	}
	for(const string value : {"-0.01", "1", "1.1", "nan"}) {
		write(value);
		std::cout.flush();
		pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			GlobalConfig config;
			config.globalfile = path;
			config.readGlobalFile();
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	}
	assert(unlink(path) == 0);
}

static void CheckAllSamples(size_t stations, double rate) {
	GlobalConfig config;
	config.n_threads = 2;
	config.n_parametersets_pr_catchment = 3;
	config.n_closest_stations_airt = stations;
	config.n_closest_stations_prcp = stations;
	config.param_n_discrete_levels = 2;
	config.enum_objective_criteria = KGE;
	config.bayesian_learning_rate = rate;

	GlobalParam first_params(&config), second_params(&config), best_params(&config);
	for(Param *p : first_params.paramlist) p->InitProbabilites();
	for(Param *p : second_params.paramlist) p->InitProbabilites();
	Catchment first, second;
	first.param = &first_params;
	second.param = &second_params;
	first.n_params = first_params.allparamlist.size() + NR_OBJECTIVE_CRITERIA;
	second.n_params = second_params.allparamlist.size() + NR_OBJECTIVE_CRITERIA;
	BNN::Matrix first_results(3, first.n_params), second_results(3, second.n_params);
	BNN::Matrix first_draws(3, first.n_params), second_draws(3, second.n_params);
	first.calib_results = &first_results;
	second.calib_results = &second_results;
	first.idx_mtx = &first_draws;
	second.idx_mtx = &second_draws;
	first.index_best_paramset = 1;
	second.index_best_paramset = 0;
	Catchment *catchments[] = {&first, &second};

	const size_t station_offset = first_params.paramlist.size();
	const double positions[2][3] = {{0.25, 0.75, 0.25}, {0.25, 0.25, 0.75}};
	const double scores[2][3] = {{0.8, 0.9, 0.2}, {0.7, 0.3, 0.1}};
	for(size_t g = 0; g < 2; g++) {
		for(size_t row = 0; row < 3; row++) {
			for(size_t p = 0; p < station_offset; p++) {
				Param *par = first_params.allparamlist[p];
				catchments[g]->calib_results->data[row][p] =
					par->min + positions[g][row] * (par->max - par->min);
			}
			catchments[g]->calib_results->data[row][first_params.allparamlist.size() + KGE] = scores[g][row];
			catchments[g]->calib_results->data[row][first_params.allparamlist.size() + NSE] = -0.5;
			for(size_t group = 0; group < 2; group++) {
				const double other = (g == 1 && row == 1) ? 0.3 : 0.6;
				const double raw[2] = {(g == 0 && row == 1) ? 0.6 : 0.9,
					(g == 0 && row == 1) ? 0.9 : other};
				const double sum = stations == 1 ? 1.0 : raw[0] + raw[1];
				for(size_t s = 0; s < stations; s++) {
					const size_t index = station_offset + group * stations + s;
					const double draw = stations == 1 ? 1.0 : raw[s];
					catchments[g]->idx_mtx->data[row][index] = draw;
					catchments[g]->calib_results->data[row][index] = draw / sum;
				}
			}
		}
	}

	Calibration calibration;
	calibration.FindBestParset(&config, catchments, &best_params);
	assert(std::fabs(calibration.best_objective - 0.9) < 1e-12);
	assert(calibration.CalCPosterior(&config, catchments, &best_params) == 4);
	const double expected_model_low = (1.0 - rate) * 0.5 + rate * 0.75;
	assert(std::fabs(best_params.allparamlist[0]->posterior[0] - expected_model_low) < 1e-12);
	for(size_t group = 0; group < 2; group++) {
		const size_t index = station_offset + group * stations + stations - 1;
		const double expected_high = (1.0 - rate) * 0.5 + rate * (stations == 1 ? 1.0 : 0.75);
		assert(std::fabs(best_params.allparamlist[index]->value - first_results.data[1][index]) < 1e-12);
		assert(std::fabs(best_params.allparamlist[index]->posterior[1] - expected_high) < 1e-12);
		for(Catchment *cat : catchments) {
			assert(std::fabs(cat->param->allparamlist[index]->probability[1] - expected_high) < 1e-12);
			assert(std::fabs(cat->param->allparamlist[index]->probability[0] + expected_high - 1.0) < 1e-12);
		}
	}

	config.enum_objective_criteria = NSE;
	first_params.allparamlist[0]->probability[0] = 0.8;
	first_params.allparamlist[0]->probability[1] = 0.2;
	second_params.allparamlist[0]->probability[0] = 0.7;
	second_params.allparamlist[0]->probability[1] = 0.3;
	assert(calibration.CalCPosterior(&config, catchments, &best_params) == 0);
	assert(first_params.allparamlist[0]->probability[0] == 0.8);
	assert(second_params.allparamlist[0]->probability[0] == 0.7);
	assert(best_params.allparamlist[0]->posterior[0] == 0.8);
	assert(best_params.allparamlist[0]->posterior[1] == 0.2);
}

static void CheckSampledStationWeights() {
	GlobalConfig config;
	config.paramfile = "../data/austenaa/param.txt";
	config.n_closest_stations_airt = 20;
	config.n_closest_stations_prcp = 20;
	config.param_n_discrete_levels = 2;
	config.n_parametersets_pr_catchment = 1;
	config.n_gridcells = 1;
	config.dt = 86400;
	config.ApplySmoothPreset(1);
	config.lapse_prcp_dry_off = true;
	config.simple_routing = true;
	config.use_invdist = false;
	Catchment catchment(&config, 3);
	catchment.SampleStationWeights();
	assert(catchment.sampled_station_weights.size() == 40);
	for(size_t group = 0; group < 2; group++) {
		double sum = 0.0, normalized_sum = 0.0;
		for(size_t s = 0; s < 20; s++) sum += catchment.sampled_station_weights[group * 20 + s];
		for(size_t s = 0; s < 20; s++) {
			const double normalized = group == 0 ? catchment.param->param_airtstatlist[s]->value
				: catchment.param->param_prcpstatlist[s]->value;
			assert(std::fabs(normalized - catchment.sampled_station_weights[group * 20 + s] / sum) < 1e-12);
			normalized_sum += normalized;
		}
		assert(std::fabs(normalized_sum - 1.0) < 1e-12);
	}
	Param sample("small-probability", 0.0, 1.0);
	sample.n_discrete_levels = 2;
	sample.InitProbabilites();
	sample.probability[0] = 1e-8;
	sample.probability[1] = 1.0 - 1e-8;
	assert(sample.SampleValue(0.5, 0.5) == 0.75);
}

static void CheckLhsBatch(GlobalConfig &config, Catchment &catchment) {
	Calibration calibration;
	const auto design = calibration.GenerateLHS(2, catchment.param->allparamlist.size(), 42);
	auto invalid_coordinate = design[0];
	invalid_coordinate[0] = std::numeric_limits<double>::quiet_NaN();
	auto invalid_weights = design[0];
	const size_t offset = catchment.param->paramlist.size();
	std::fill(invalid_weights.begin() + offset,
		invalid_weights.begin() + offset + config.n_closest_stations_airt, 0.0);
	const vector<vector<double>> samples = {
		design[0], invalid_coordinate, design[1], design[0], invalid_weights
	};

	const size_t initial_runs = catchment.n_simulation_runs;
	const LHSResult result = calibration.EvaluateLHSDesign(&catchment, samples);
	assert(result.samples.size() == samples.size());
	assert(result.samples[0] == samples[0] && result.samples[2] == samples[2]);
	assert(result.scores.size() == samples.size() && result.errors.size() == samples.size());
	assert(catchment.n_simulation_runs == initial_runs + 3);
	assert(result.errors[0].empty() && result.errors[2].empty() && result.errors[3].empty());
	assert(!result.errors[1].empty() && !result.errors[4].empty());
	assert(std::isnan(result.scores[1]) && std::isnan(result.scores[4]));
	assert(std::isfinite(result.scores[0]) && std::isfinite(result.scores[2]));
	assert(result.scores[0] == result.scores[3]);
	assert(result.best_index == (result.scores[2] > result.scores[0] ? 2u : 0u));
	const double replayed = calibration.EvaluateLHSSample(&catchment, result.samples[result.best_index]);
	assert(std::fabs(replayed - result.scores[result.best_index]) < 1e-12);

	const size_t runs = catchment.n_simulation_runs;
	bool rejected = false;
	try {
		calibration.EvaluateLHSDesign(&catchment, {invalid_coordinate, invalid_weights});
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("no valid samples") != string::npos;
	}
	assert(rejected && catchment.n_simulation_runs == runs);

	auto wrong_length = design[0];
	wrong_length.pop_back();
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(&catchment, {design[0], wrong_length});
	} catch(const std::invalid_argument &) {
		rejected = true;
	}
	assert(rejected && catchment.n_simulation_runs == runs);

	config.enum_objective_criteria = MAE;
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(&catchment, design);
	} catch(const std::invalid_argument &) {
		rejected = true;
	}
	assert(rejected && catchment.n_simulation_runs == runs);
	config.enum_objective_criteria = KGE;

	auto observations = catchment.obs_runoff->map_data;
	for(auto &observation : catchment.obs_runoff->map_data) observation.second = 1e9;
	const LHSResult negative = calibration.EvaluateLHSDesign(&catchment, design);
	assert(negative.scores[0] < 0.0 && negative.scores[1] < 0.0);
	assert(negative.best_index == (negative.scores[1] > negative.scores[0] ? 1u : 0u));
	const double negative_replay = calibration.EvaluateLHSSample(&catchment, negative.samples[negative.best_index]);
	assert(std::fabs(negative_replay - negative.scores[negative.best_index]) < 1e-12);

	for(auto &observation : catchment.obs_runoff->map_data) {
		observation.second = std::numeric_limits<double>::max();
	}
	config.enum_objective_criteria = NSE;
	const size_t runs_before_nonfinite = catchment.n_simulation_runs;
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(&catchment, design);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("no valid samples") != string::npos;
	}
	assert(rejected && catchment.n_simulation_runs == runs_before_nonfinite + design.size());
	config.enum_objective_criteria = KGE;
	catchment.obs_runoff->map_data = std::move(observations);
}

class FailingLhsOutput : public std::stringbuf {
	int flushes = 0;
	int sync() override { return ++flushes > 1 ? -1 : 0; }
};

static size_t CheckSamplingCsv(const string &contents, const SamplingResult &result,
	const Catchment &catchment, size_t seed, ENUM_OBJECTIVE_CRITERIA objective) {
	std::istringstream csv(contents);
	string line;
	assert(std::getline(csv, line));
	std::ostringstream expected_header;
	expected_header << "sample,seed," << EnumToString(objective);
	for(const Param *param : catchment.param->allparamlist) expected_header << ',' << param->name << "_01";
	assert(line == expected_header.str());
	vector<bool> seen(result.samples.size(), false);
	size_t count = 0;
	while(std::getline(csv, line)) {
		std::istringstream row(line);
		string field;
		assert(std::getline(row, field, ','));
		const size_t index = std::stoul(field) - 1;
		assert(index < result.samples.size() && !seen[index]);
		seen[index] = true;
		count++;
		assert(std::getline(row, field, ',') && std::stoul(field) == seed);
		assert(std::getline(row, field, ','));
		assert(std::stod(field) == result.scores[index] && std::stod(field) > 0.2);
		for(double coordinate : result.samples[index]) {
			assert(std::getline(row, field, ',') && std::stod(field) == coordinate);
		}
		assert(!std::getline(row, field, ','));
	}
	for(size_t i = 0; i < result.samples.size(); i++) {
		assert(seen[i] == (std::isfinite(result.scores[i]) && result.scores[i] > 0.2));
	}
	return count;
}

static void CheckLhsParallel(GlobalConfig &config, Catchment &first, Catchment &second) {
	Calibration calibration;
	const bool original_branch_counters = config.branch_counters;
	config.branch_counters = false;
	assert(!calibration.ShouldSaveLHSSample(std::nextafter(0.2, 0.0)));
	assert(!calibration.ShouldSaveLHSSample(0.2));
	assert(calibration.ShouldSaveLHSSample(std::nextafter(0.2, 1.0)));
	assert(!calibration.ShouldSaveLHSSample(std::numeric_limits<double>::quiet_NaN()));
	assert(!calibration.ShouldSaveLHSSample(std::numeric_limits<double>::infinity()));
	const vector<Catchment*> one = {&first};
	const vector<Catchment*> two = {&first, &second};
	const auto design = calibration.GenerateLHS(3, first.param->allparamlist.size(), 42);
	auto invalid = design[0];
	invalid[0] = std::numeric_limits<double>::quiet_NaN();
	const vector<vector<double>> samples = {design[0], invalid, design[1], design[0], design[2]};

	for(const auto objective : {KGE, NSE}) {
		config.enum_objective_criteria = objective;
		const LHSResult sequential = calibration.EvaluateLHSDesign(one, samples, 42, nullptr);
		std::ostringstream output;
		const LHSResult parallel = calibration.EvaluateLHSDesign(two, samples, 42, &output);
		assert(parallel.best_index == sequential.best_index);
		assert(parallel.errors == sequential.errors);
		for(size_t i = 0; i < samples.size(); i++) {
			if(sequential.errors[i].empty()) {
				assert(parallel.samples[i] == sequential.samples[i]);
				assert(std::fabs(parallel.scores[i] - sequential.scores[i]) < 1e-12);
			} else {
				assert(std::isnan(parallel.scores[i]));
			}
		}

		CheckSamplingCsv(output.str(), parallel, first, 42, objective);
	}
	config.enum_objective_criteria = KGE;
	const LHSResult capped = calibration.EvaluateLHSDesign(two, {design[0]}, 42, nullptr);
	assert(capped.samples.size() == 1 && capped.best_index == 0);
	const LHSResult tied = calibration.EvaluateLHSDesign(two, {design[0], design[0]}, 42, nullptr);
	assert(tied.scores[0] == tied.scores[1] && tied.best_index == 0);

	auto first_observations = first.obs_runoff->map_data;
	auto second_observations = second.obs_runoff->map_data;
	for(auto &observation : first.obs_runoff->map_data) observation.second = 1e9;
	for(auto &observation : second.obs_runoff->map_data) observation.second = 1e9;
	std::ostringstream no_qualifying_output;
	const LHSResult no_qualifying = calibration.EvaluateLHSDesign(two, design, 42, &no_qualifying_output);
	for(double score : no_qualifying.scores) assert(score <= 0.2);
	std::istringstream no_qualifying_csv(no_qualifying_output.str());
	string header;
	assert(std::getline(no_qualifying_csv, header) && !std::getline(no_qualifying_csv, header));
	first.obs_runoff->map_data = std::move(first_observations);
	second.obs_runoff->map_data = std::move(second_observations);

	bool rejected = false;
	try {
		calibration.EvaluateLHSDesign(vector<Catchment*>{}, design, 42, nullptr);
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(vector<Catchment*>{&first, &first}, design, 42, nullptr);
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	config.branch_counters = true;
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(two, design, 42, nullptr);
	} catch(const std::invalid_argument &) { rejected = true; }
	assert(rejected);
	config.branch_counters = false;

	rejected = false;
	try {
		calibration.EvaluateLHSDesign(two, {invalid, invalid}, 42, nullptr);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("no valid samples") != string::npos;
	}
	assert(rejected);

	auto observations = second.obs_runoff->map_data;
	for(auto &observation : second.obs_runoff->map_data) observation.second = -1.0;
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(two, design, 42, nullptr);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("no valid calibration observations") != string::npos;
	}
	assert(rejected);
	second.obs_runoff->map_data = std::move(observations);

	FailingLhsOutput buffer;
	std::ostream failing_output(&buffer);
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(two, design, 42, &failing_output);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Failed to write LHS CSV sample") != string::npos;
	}
	assert(rejected);
	config.branch_counters = original_branch_counters;
}

static void CheckSobolEvaluation(GlobalConfig &config, Catchment &first, Catchment &second) {
	Calibration calibration;
	const bool original_branch_counters = config.branch_counters;
	config.branch_counters = false;
	const vector<Catchment*> one = {&first};
	const vector<Catchment*> two = {&first, &second};
	auto samples = calibration.GenerateSobol(8, first.param->allparamlist.size(), 42);
	const auto unshifted = calibration.GenerateSobol(1, first.param->allparamlist.size(), 0, false);
	samples.push_back(unshifted[0]);
	auto invalid = samples[0];
	invalid[0] = std::numeric_limits<double>::quiet_NaN();
	samples.push_back(invalid);
	assert(!calibration.ShouldSaveSample(std::nextafter(0.2, 0.0)));
	assert(!calibration.ShouldSaveSample(0.2));
	assert(calibration.ShouldSaveSample(std::nextafter(0.2, 1.0)));
	assert(!calibration.ShouldSaveSample(std::numeric_limits<double>::quiet_NaN()));
	assert(!calibration.ShouldSaveSample(std::numeric_limits<double>::infinity()));
	size_t qualifying_index = samples.size();
	for(const auto objective : {KGE, NSE}) {
		config.enum_objective_criteria = objective;
		std::ostringstream single_output, parallel_output;
		const SamplingResult single = calibration.EvaluateDesign(one, samples, 42, &single_output, SamplingMethod::Sobol);
		const SamplingResult parallel = calibration.EvaluateDesign(two, samples, 42, &parallel_output, SamplingMethod::Sobol);
		assert(single.samples.size() == samples.size() && parallel.samples.size() == samples.size());
		assert(single.scores.size() == samples.size() && parallel.scores.size() == samples.size());
		assert(single.errors.size() == samples.size() && parallel.errors == single.errors);
		assert(single.best_index == parallel.best_index);
		size_t expected_best = samples.size();
		for(size_t i = 0; i < samples.size(); i++) {
			if(i != samples.size() - 1) assert(single.samples[i] == samples[i] && parallel.samples[i] == samples[i]);
			if(single.errors[i].empty()) {
				assert(std::fabs(single.scores[i] - parallel.scores[i]) < 1e-12);
				if(expected_best == samples.size() || single.scores[i] > single.scores[expected_best]) expected_best = i;
				if(objective == KGE && single.scores[i] > 0.2) qualifying_index = i;
			} else {
				assert(std::isnan(single.scores[i]) && std::isnan(parallel.scores[i]));
			}
		}
		assert(single.errors[8].find("Sobol sample has an invalid station-weight sum") != string::npos);
		assert(single.errors[9].find("Invalid Sobol coordinate at index 0") != string::npos);
		assert(expected_best < samples.size() && single.best_index == expected_best);
		assert(CheckSamplingCsv(single_output.str(), single, first, 42, objective) ==
			CheckSamplingCsv(parallel_output.str(), parallel, first, 42, objective));
	}
	config.enum_objective_criteria = KGE;
	assert(qualifying_index < samples.size());
	const auto &qualified = samples[qualifying_index];
	const SamplingResult tied = calibration.EvaluateDesign(two, {qualified, qualified}, 42, nullptr, SamplingMethod::Sobol);
	assert(tied.scores[0] == tied.scores[1] && tied.best_index == 0);
	assert(calibration.EvaluateSample(&first, qualified, SamplingMethod::Sobol) == tied.scores[0]);

	auto endpoint = qualified;
	endpoint[0] = 1.0;
	auto invalid_weights = qualified;
	const size_t station_offset = first.param->paramlist.size();
	for(size_t i = 0; i < first.param->n_closest_stations_airt; i++)
		invalid_weights[station_offset + i] = 0.0;
	const vector<vector<double>> de_samples = {qualified, endpoint, invalid_weights};
	const auto de_single = calibration.EvaluateDesign(one, de_samples, 0, nullptr, SamplingMethod::DE);
	const auto de_parallel = calibration.EvaluateDesign(two, de_samples, 0, nullptr, SamplingMethod::DE);
	assert(de_single.errors == de_parallel.errors);
	assert(de_single.errors[0].empty() && de_single.errors[1].empty());
	assert(de_single.errors[2].find("invalid station-weight sum") != string::npos);
	for(size_t i = 0; i < 2; i++) assert(std::fabs(de_single.scores[i] - de_parallel.scores[i]) < 1e-12);
	const auto all_invalid = calibration.EvaluateDesign(two, {invalid_weights, invalid_weights}, 0, nullptr, SamplingMethod::DE);
	assert(!all_invalid.errors[0].empty() && !all_invalid.errors[1].empty());

	const auto lhs = calibration.GenerateLHS(2, first.param->allparamlist.size(), 42);
	std::ostringstream old_output, shared_output;
	const LHSResult old_lhs = calibration.EvaluateLHSDesign(one, lhs, 42, &old_output);
	const SamplingResult shared_lhs = calibration.EvaluateDesign(one, lhs, 42, &shared_output, SamplingMethod::LHS);
	assert(old_lhs.samples == shared_lhs.samples && old_lhs.scores == shared_lhs.scores);
	assert(old_lhs.errors == shared_lhs.errors && old_lhs.best_index == shared_lhs.best_index);
	assert(old_output.str() == shared_output.str());

	bool rejected = false;
	try {
		calibration.EvaluateDesign({&first, &first}, samples, 42, nullptr, SamplingMethod::Sobol);
	} catch(const std::invalid_argument &error) {
		rejected = string(error.what()).find("Each Sobol worker requires a separate catchment") != string::npos;
	}
	assert(rejected);
	config.branch_counters = true;
	rejected = false;
	try {
		calibration.EvaluateDesign(two, samples, 42, nullptr, SamplingMethod::Sobol);
	} catch(const std::invalid_argument &error) {
		rejected = string(error.what()).find("Parallel Sobol requires BRANCH_COUNTERS 0") != string::npos;
	}
	assert(rejected);
	config.branch_counters = false;
	config.enum_objective_criteria = MAE;
	rejected = false;
	try {
		calibration.EvaluateDesign(one, samples, 42, nullptr, SamplingMethod::Sobol);
	} catch(const std::invalid_argument &error) {
		rejected = string(error.what()).find("Sobol evaluation currently supports only KGE and NSE") != string::npos;
	}
	assert(rejected);
	config.enum_objective_criteria = KGE;
	rejected = false;
	try {
		calibration.EvaluateDesign(two, {invalid, invalid}, 42, nullptr, SamplingMethod::Sobol);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Sobol search found no valid samples") != string::npos;
	}
	assert(rejected);

	auto observations = second.obs_runoff->map_data;
	for(auto &observation : second.obs_runoff->map_data) observation.second = -1.0;
	rejected = false;
	try {
		calibration.EvaluateDesign(two, {qualified, qualified}, 42, nullptr, SamplingMethod::Sobol);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Sobol evaluation has no valid calibration observations") != string::npos;
	}
	assert(rejected);
	second.obs_runoff->map_data = std::move(observations);

	std::ostringstream bad_header;
	bad_header.setstate(std::ios::badbit);
	rejected = false;
	try {
		calibration.EvaluateDesign(one, {qualified}, 42, &bad_header, SamplingMethod::Sobol);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Failed to write Sobol CSV header") != string::npos;
	}
	assert(rejected);

	FailingLhsOutput buffer;
	std::ostream failing_output(&buffer);
	rejected = false;
	try {
		calibration.EvaluateDesign(two, {qualified, qualified}, 42, &failing_output, SamplingMethod::Sobol);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Failed to write Sobol CSV sample") != string::npos;
	}
	assert(rejected);
	config.branch_counters = original_branch_counters;
}

static void CheckMorrisEvaluation(GlobalConfig &config, Catchment &first, Catchment &second) {
	Calibration calibration;
	const bool original_branch_counters = config.branch_counters;
	config.branch_counters = false;
	const vector<Catchment*> one = {&first};
	const vector<Catchment*> two = {&first, &second};
	const size_t n_params = first.param->allparamlist.size();
	const auto trajectories = calibration.GenerateMorris(2, n_params, 4, 42);
	bool evaluated_low_score = false;
	for(const auto objective : {KGE, NSE}) {
		config.enum_objective_criteria = objective;
		const MorrisResult single = calibration.EvaluateMorrisDesign(one, trajectories);
		const MorrisResult parallel = calibration.EvaluateMorrisDesign(two, trajectories);
		assert(single.evaluations.samples == parallel.evaluations.samples);
		assert(single.evaluations.errors == parallel.evaluations.errors);
		assert(single.evaluations.scores.size() == 2 * (n_params + 1));
		assert(single.effects.size() == 2 * n_params && parallel.effects.size() == 2 * n_params);
		for(size_t i = 0; i < single.evaluations.scores.size(); i++) {
			assert(single.evaluations.samples[i] == trajectories[i / (n_params + 1)].points[i % (n_params + 1)]);
			assert(single.evaluations.errors[i].empty());
			assert(std::fabs(single.evaluations.scores[i] - parallel.evaluations.scores[i]) < 1e-12);
		}
		for(size_t i = 0; i < single.effects.size(); i++) {
			const auto &effect = single.effects[i];
			const auto &other = parallel.effects[i];
			const size_t trajectory = i / n_params;
			const size_t step = i % n_params;
			const size_t before = trajectory * (n_params + 1) + step;
			assert(effect.trajectory == trajectory && effect.step == step);
			assert(effect.parameter == trajectories[trajectory].parameter_order[step]);
			assert(effect.signed_step == other.signed_step && effect.error.empty() && other.error.empty());
			const double expected = (single.evaluations.scores[before + 1] - single.evaluations.scores[before]) / effect.signed_step;
			assert(std::fabs(effect.value - expected) < 1e-12);
			assert(std::fabs(effect.value - other.value) < 1e-12);
			if(single.evaluations.scores[before] <= 0.2 || single.evaluations.scores[before + 1] <= 0.2)
				evaluated_low_score = true;
		}
	}
	assert(evaluated_low_score);

	config.enum_objective_criteria = KGE;
	auto endpoint = trajectories[0].points[0];
	endpoint[0] = 1.0;
	assert(std::isfinite(calibration.EvaluateSample(&first, endpoint, SamplingMethod::Morris)));
	for(const auto method : {SamplingMethod::LHS, SamplingMethod::Sobol}) {
		bool rejected = false;
		try {
			calibration.EvaluateSample(&first, endpoint, method);
		} catch(const std::invalid_argument &) { rejected = true; }
		assert(rejected);
	}
	const size_t station_offset = first.param->paramlist.size();
	assert(config.n_closest_stations_airt >= 2);
	MorrisTrajectory invalid_trajectory;
	invalid_trajectory.parameter_order = {station_offset, station_offset + 1};
	for(size_t p = 0; p < n_params; p++) {
		if(p != station_offset && p != station_offset + 1) invalid_trajectory.parameter_order.push_back(p);
	}
	vector<double> point(n_params, 0.5);
	std::fill(point.begin() + station_offset,
		point.begin() + station_offset + config.n_closest_stations_airt, 0.0);
	point[station_offset] = 0.5;
	invalid_trajectory.points.push_back(point);
	for(size_t parameter : invalid_trajectory.parameter_order) {
		if(parameter == station_offset + config.n_closest_stations_airt) point[parameter] = 1.0;
		else point[parameter] = point[parameter] == 0.0 ? 0.5 : 0.0;
		invalid_trajectory.points.push_back(point);
	}
	const MorrisResult partial = calibration.EvaluateMorrisDesign(two, {invalid_trajectory});
	assert(partial.evaluations.errors[1].find("invalid station-weight sum") != string::npos);
	assert(std::isnan(partial.evaluations.scores[1]));
	assert(std::isnan(partial.effects[0].value) && partial.effects[0].error.find("After point:") != string::npos);
	assert(std::isnan(partial.effects[1].value) && partial.effects[1].error.find("Before point:") != string::npos);
	for(size_t i = 2; i < partial.effects.size(); i++) assert(partial.effects[i].error.empty());

	auto observations = second.obs_runoff->map_data;
	for(auto &observation : second.obs_runoff->map_data) observation.second = -1.0;
	bool rejected = false;
	try {
		calibration.EvaluateMorrisDesign(two, trajectories);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("Morris evaluation has no valid calibration observations") != string::npos;
	}
	assert(rejected);
	second.obs_runoff->map_data = std::move(observations);

	config.branch_counters = true;
	rejected = false;
	try {
		calibration.EvaluateMorrisDesign(two, trajectories);
	} catch(const std::invalid_argument &error) {
		rejected = string(error.what()).find("Parallel Morris requires BRANCH_COUNTERS 0") != string::npos;
	}
	assert(rejected);
	config.branch_counters = original_branch_counters;
}

static void CheckLhsEvaluation(GlobalConfig &config, Catchment &actual, Catchment &reference) {

	Calibration calibration;
	const auto design = calibration.GenerateLHS(2, actual.param->allparamlist.size(), 42);
	const auto &first = design[0];
	const auto &second = design[1];
	const double first_score = calibration.EvaluateLHSSample(&actual, first);
	const double second_score = calibration.EvaluateLHSSample(&actual, second);
	const double repeated_score = calibration.EvaluateLHSSample(&actual, first);
	assert(std::isfinite(first_score) && std::isfinite(second_score));
	assert(std::fabs(first_score - repeated_score) < 1e-12);

	const size_t offset = actual.param->paramlist.size();
	double airt_sum = 0.0, prcp_sum = 0.0;
	for(size_t s = 0; s < config.n_closest_stations_airt; s++) {
		const double weight = actual.param->param_airtstatlist[s]->value;
		assert(weight == first[offset + s]);
		airt_sum += weight;
	}
	for(size_t s = 0; s < config.n_closest_stations_prcp; s++) {
		const double weight = actual.param->param_prcpstatlist[s]->value;
		assert(weight == first[offset + config.n_closest_stations_airt + s]);
		prcp_sum += weight;
	}
	assert(std::fabs(airt_sum - 1.0) > 1e-6 && std::fabs(prcp_sum - 1.0) > 1e-6);

	Adjoint adjoint(&reference, &config);
	string reason;
	assert(adjoint.CheckSupported(reason));
	for(size_t i = 0; i < first.size(); i++) {
		reference.param->allparamlist[i]->SetValueFrom01(first[i]);
	}
	reference.InitGridCells();
	adjoint.SnapshotInitialStates();
	reference.Simulate();
	const double reference_score = reference.CalcOneObjectiveFunction(
		config.str_startdate_calibration, config.str_enddate_calibration);
	assert(std::fabs(first_score - reference_score) < 1e-12);

	config.enum_objective_criteria = NSE;
	const double nse = calibration.EvaluateLHSSample(&actual, first);
	const double reference_nse = reference.CalcOneObjectiveFunction(
		config.str_startdate_calibration, config.str_enddate_calibration);
	assert(std::isfinite(nse) && std::fabs(nse - reference_nse) < 1e-12);
	config.enum_objective_criteria = KGE;

	const size_t runs = actual.n_simulation_runs;
	auto expect_invalid = [&](const vector<double> &sample) {
		bool rejected = false;
		try {
			calibration.EvaluateLHSSample(&actual, sample);
		} catch(const std::invalid_argument &) {
			rejected = true;
		}
		assert(rejected && actual.n_simulation_runs == runs);
	};
	vector<double> invalid = first;
	invalid.pop_back();
	expect_invalid(invalid);
	for(const double value : {-0.1, 1.0, std::numeric_limits<double>::quiet_NaN()}) {
		invalid = first;
		invalid[0] = value;
		expect_invalid(invalid);
	}
	invalid = first;
	std::fill(invalid.begin() + offset, invalid.begin() + offset + config.n_closest_stations_airt, 0.0);
	expect_invalid(invalid);
	invalid = first;
	std::fill(invalid.begin() + offset + config.n_closest_stations_airt, invalid.end(), 1e-14);
	expect_invalid(invalid);
	config.enum_objective_criteria = MAE;
	expect_invalid(first);
	config.enum_objective_criteria = KGE;

	for(auto &observation : actual.obs_runoff->map_data) observation.second = -1.0;
	bool rejected = false;
	try {
		calibration.EvaluateLHSSample(&actual, first);
	} catch(const std::runtime_error &) {
		rejected = true;
	}
	assert(rejected);

	const size_t runs_without_observations = actual.n_simulation_runs;
	rejected = false;
	try {
		calibration.EvaluateLHSDesign(&actual, design);
	} catch(const std::runtime_error &error) {
		rejected = string(error.what()).find("no valid calibration observations") != string::npos;
	}
	assert(rejected && actual.n_simulation_runs == runs_without_observations + 1);
}

static vector<string> SplitCsvLine(const string &line) {
	vector<string> fields;
	string field;
	bool quoted = false;
	for(size_t i = 0; i < line.size(); i++) {
		if(line[i] == '"') {
			if(quoted && i + 1 < line.size() && line[i + 1] == '"') {
				field += '"';
				i++;
			} else quoted = !quoted;
		} else if(line[i] == ',' && !quoted) {
			fields.push_back(field);
			field.clear();
		} else field += line[i];
	}
	assert(!quoted);
	fields.push_back(field);
	return fields;
}

static void CheckMorrisOutput(const string &directory, const MorrisResult &expected,
	const Catchment &catchment, size_t seed, size_t levels) {
	Calibration calibration;
	const auto &params = catchment.param->allparamlist;
	const size_t n_params = params.size();
	const auto summaries = calibration.SummarizeMorrisEffects(expected.effects, n_params);
	string line;
	std::ifstream summary(directory + "morris_summary.csv");
	assert(summary.is_open() && std::getline(summary, line));
	assert(line == "parameter,seed,levels,valid_effects,invalid_effects,mu,mu_star,sigma");
	for(size_t p = 0; p < n_params; p++) {
		assert(std::getline(summary, line));
		const auto fields = SplitCsvLine(line);
		assert(fields.size() == 8 && fields[0] == params[p]->name);
		assert(std::stoul(fields[1]) == seed && std::stoul(fields[2]) == levels);
		assert(std::stoul(fields[3]) == summaries[p].valid_effects);
		assert(std::stoul(fields[4]) == summaries[p].invalid_effects);
		if(summaries[p].valid_effects > 0) {
			assert(std::stod(fields[5]) == summaries[p].mu);
			assert(std::stod(fields[6]) == summaries[p].mu_star);
		} else assert(fields[5].empty() && fields[6].empty());
		if(summaries[p].valid_effects > 1) assert(std::stod(fields[7]) == summaries[p].sigma);
		else assert(fields[7].empty());
	}
	assert(!std::getline(summary, line));

	std::ifstream effects(directory + "morris_effects.csv");
	assert(effects.is_open() && std::getline(effects, line));
	assert(line == "trajectory,step,parameter,seed,levels,signed_step,score_before,score_after,effect,error");
	for(const MorrisEffect &effect : expected.effects) {
		assert(std::getline(effects, line));
		const auto fields = SplitCsvLine(line);
		assert(fields.size() == 10);
		assert(std::stoul(fields[0]) == effect.trajectory + 1 && std::stoul(fields[1]) == effect.step + 1);
		assert(fields[2] == params[effect.parameter]->name);
		assert(std::stoul(fields[3]) == seed && std::stoul(fields[4]) == levels);
		assert(std::stod(fields[5]) == effect.signed_step);
		const size_t before = effect.trajectory * (n_params + 1) + effect.step;
		if(expected.evaluations.errors[before].empty())
			assert(std::stod(fields[6]) == expected.evaluations.scores[before]);
		else assert(fields[6].empty());
		if(expected.evaluations.errors[before + 1].empty())
			assert(std::stod(fields[7]) == expected.evaluations.scores[before + 1]);
		else assert(fields[7].empty());
		if(effect.error.empty()) assert(std::stod(fields[8]) == effect.value);
		else assert(fields[8].empty());
		assert(fields[9] == effect.error);
	}
	assert(!std::getline(effects, line));

	std::ifstream points(directory + "morris_results.csv");
	assert(points.is_open() && std::getline(points, line));
	const auto header = SplitCsvLine(line);
	assert(header.size() == n_params + 5);
	assert(header[0] == "sample" && header[1] == "trajectory" && header[2] == "step");
	assert(header[3] == "seed" && header[4] == "KGE");
	for(size_t p = 0; p < n_params; p++) assert(header[p + 5] == params[p]->name + "_01");
	vector<bool> seen(expected.evaluations.samples.size(), false);
	while(std::getline(points, line)) {
		const auto fields = SplitCsvLine(line);
		assert(fields.size() == n_params + 5);
		const size_t i = std::stoul(fields[0]) - 1;
		assert(i < seen.size() && !seen[i]);
		seen[i] = true;
		assert(std::stoul(fields[1]) == i / (n_params + 1) + 1);
		assert(std::stoul(fields[2]) == i % (n_params + 1));
		assert(std::stoul(fields[3]) == seed);
		assert(std::stod(fields[4]) == expected.evaluations.scores[i] && std::stod(fields[4]) > 0.2);
		for(size_t p = 0; p < n_params; p++) assert(std::stod(fields[p + 5]) == expected.evaluations.samples[i][p]);
	}
	for(size_t i = 0; i < seen.size(); i++) {
		assert(seen[i] == (expected.evaluations.errors[i].empty() &&
			Calibration::ShouldSaveSample(expected.evaluations.scores[i])));
	}
}

struct ExpectedBayesianSample {
	double score;
	vector<double> coordinates;
};

static void CheckCombinedOutput(const string &directory, GlobalConfig &config, MetData &metdata,
	Catchment &reference, const SamplingResult &sobol, const SamplingResult &lhs,
	const MorrisResult &morris) {
	vector<ExpectedBayesianSample> bayesian;
	if(config.bayesian_epochs > 0) {
		Mode expected(&config, &metdata);
		Calibration calibration;
		for(size_t epoch = 0; epoch < config.bayesian_epochs; epoch++) {
			for(size_t worker = 0; worker < config.n_threads; worker++)
				expected.catchments[worker]->RunCalibration();
			for(size_t worker = 0; worker < config.n_threads; worker++) {
				const Catchment *catchment = expected.catchments[worker];
				const auto &params = catchment->param->allparamlist;
				const size_t station_offset = catchment->param->paramlist.size();
				const size_t score_index = catchment->n_params - NR_OBJECTIVE_CRITERIA +
					config.enum_objective_criteria;
				for(size_t sample = 0; sample < config.n_parametersets_pr_catchment; sample++) {
					ExpectedBayesianSample expected_sample;
					expected_sample.score = catchment->calib_results->data[sample][score_index];
					for(size_t p = 0; p < params.size(); p++) {
						const double value = p < station_offset
							? catchment->calib_results->data[sample][p]
							: catchment->idx_mtx->data[sample][p];
						expected_sample.coordinates.push_back(
							(value - params[p]->min) / (params[p]->max - params[p]->min));
					}
					bayesian.push_back(std::move(expected_sample));
				}
			}
			calibration.CalCPosterior(&config, expected.catchments, expected.best_param);
		}
	}

	std::ifstream csv(directory + "combined_results.csv");
	string line;
	assert(csv.is_open() && std::getline(csv, line));
	const auto header = SplitCsvLine(line);
	const auto &params = reference.param->allparamlist;
	assert(header.size() == params.size() + 8);
	assert(header[0] == "method" && header[1] == "sample" && header[2] == "seed");
	assert(header[3] == "trajectory" && header[4] == "step");
	assert(header[5] == "epoch" && header[6] == "worker");
	assert(header[7] == EnumToString(config.enum_objective_criteria));
	for(size_t p = 0; p < params.size(); p++) assert(header[p + 8] == params[p]->name + "_01");

	vector<bool> sobol_seen(sobol.samples.size()), lhs_seen(lhs.samples.size());
	vector<bool> morris_seen(morris.evaluations.samples.size()), bayesian_seen(bayesian.size());
	bool replayed[4] = {false, false, false, false};
	Calibration calibration;
	while(std::getline(csv, line)) {
		const auto fields = SplitCsvLine(line);
		assert(fields.size() == params.size() + 8);
		const size_t sample = std::stoul(fields[1]) - 1;
		const vector<double> *coordinates = nullptr;
		double score = 0.0;
		size_t method_index = 0;
		if(fields[0] == "Sobol" || fields[0] == "LHS" || fields[0] == "Morris") {
			const bool is_sobol = fields[0] == "Sobol";
			const bool is_lhs = fields[0] == "LHS";
			const SamplingResult &result = is_sobol ? sobol : is_lhs ? lhs : morris.evaluations;
			vector<bool> &seen = is_sobol ? sobol_seen : is_lhs ? lhs_seen : morris_seen;
			method_index = is_sobol ? 0 : is_lhs ? 1 : 2;
			assert(sample < result.samples.size() && !seen[sample] && result.errors[sample].empty());
			seen[sample] = true;
			assert(std::stoul(fields[2]) == (is_sobol ? config.sobol_seed : is_lhs ? config.lhs_seed : config.morris_seed));
			if(method_index == 2) {
				assert(std::stoul(fields[3]) == sample / (params.size() + 1) + 1);
				assert(std::stoul(fields[4]) == sample % (params.size() + 1));
			} else assert(fields[3].empty() && fields[4].empty());
			assert(fields[5].empty() && fields[6].empty());
			score = result.scores[sample];
			coordinates = &result.samples[sample];
		} else {
			assert(fields[0] == "Bayesian");
			method_index = 3;
			assert(fields[2].empty() && fields[3].empty() && fields[4].empty());
			const size_t epoch = std::stoul(fields[5]) - 1;
			const size_t worker = std::stoul(fields[6]) - 1;
			assert(epoch < config.bayesian_epochs && worker < config.n_threads &&
				sample < config.n_parametersets_pr_catchment);
			const size_t index = (epoch * config.n_threads + worker) *
				config.n_parametersets_pr_catchment + sample;
			assert(index < bayesian.size() && !bayesian_seen[index]);
			bayesian_seen[index] = true;
			score = bayesian[index].score;
			coordinates = &bayesian[index].coordinates;
		}
		assert(Calibration::ShouldSaveSample(score) && std::stod(fields[7]) == score);
		for(size_t p = 0; p < params.size(); p++)
			assert(std::stod(fields[p + 8]) == (*coordinates)[p]);
		if(!replayed[method_index]) {
			const double replayed_score = calibration.EvaluateSample(&reference, *coordinates, SamplingMethod::Morris);
			assert(std::fabs(replayed_score - score) < 1e-10);
			replayed[method_index] = true;
		}
	}
	auto check_seen = [](const SamplingResult &result, const vector<bool> &seen) {
		for(size_t i = 0; i < seen.size(); i++)
			assert(seen[i] == (result.errors[i].empty() && Calibration::ShouldSaveSample(result.scores[i])));
	};
	check_seen(sobol, sobol_seen);
	check_seen(lhs, lhs_seen);
	check_seen(morris.evaluations, morris_seen);
	for(size_t i = 0; i < bayesian.size(); i++)
		assert(bayesian_seen[i] == Calibration::ShouldSaveSample(bayesian[i].score));
	if(config.bayesian_epochs > 0) {
		assert(replayed[3]);
		for(size_t epoch = 0; epoch < config.bayesian_epochs; epoch++) {
			const size_t begin = epoch * config.n_threads * config.n_parametersets_pr_catchment;
			const size_t end = begin + config.n_threads * config.n_parametersets_pr_catchment;
			assert(std::count(bayesian_seen.begin() + begin, bayesian_seen.begin() + end, true) > 0);
		}
	}
	if(config.sobol_samples > 0 && config.lhs_samples > 0 && config.morris_trajectories > 0)
		assert(replayed[0] && replayed[1] && replayed[2]);
}

static void CheckSamplingFlow(GlobalConfig &config, MetData &metdata, Catchment &reference) {
	char path[] = "/tmp/drm-sampling-flow-XXXXXX";
	assert(mkdtemp(path));
	const string directory = string(path) + "/";
	config.branch_counters = false;
	config.de_generations = 0;
	config.enum_objective_criteria = KGE;
	config.sobol_samples = 7;
	config.sobol_seed = 42;
	config.lhs_samples = 4;
	config.lhs_seed = 42;
	config.use_lhs_clock_seed = false;
	config.morris_trajectories = 2;
	config.morris_levels = 4;
	config.morris_seed = 42;
	config.bayesian_epochs = 2;
	config.n_parametersets_pr_catchment = 20;
	config.gradient_method = 1;
	config.gradient_epochs = 1;
	config.outputdir = directory;
	config.outputfilname = directory + "output.txt";
	config.output_paramfile = directory + "parameters.txt";

	Calibration calibration;
	const vector<Catchment*> one = {&reference};
	const auto sobol = calibration.GenerateSobol(7, reference.param->allparamlist.size(), 42);
	const auto lhs = calibration.GenerateLHS(4, reference.param->allparamlist.size(), 42);
	const auto morris = calibration.GenerateMorris(2, reference.param->allparamlist.size(), 4, 42);
	const SamplingResult expected_sobol = calibration.EvaluateDesign(one, sobol, 42, nullptr, SamplingMethod::Sobol);
	const SamplingResult expected_lhs = calibration.EvaluateDesign(one, lhs, 42, nullptr, SamplingMethod::LHS);
	const MorrisResult expected_morris = calibration.EvaluateMorrisDesign(one, morris);

	auto read_file = [](const string &filename) {
		std::ifstream file(filename);
		assert(file.is_open());
		std::ostringstream contents;
		contents << file.rdbuf();
		assert(!file.bad());
		return contents.str();
	};
	for(size_t workers : {size_t(1), size_t(2)}) {
		config.n_threads = workers;
		std::cout.flush();
		std::cerr.flush();
		fflush(nullptr);
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			if(!freopen((directory + "run.log").c_str(), "w", stdout) ||
			   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
			{
				Mode mode(&config, &metdata);
				mode.Calibrate();
			}
			std::cout.flush();
			std::cerr.flush();
			fflush(nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		const string log = read_file(directory + "run.log");
		if(!WIFEXITED(status) || WEXITSTATUS(status) != 0) std::cerr << log;
		assert(WIFEXITED(status) && WEXITSTATUS(status) == 0);
		const size_t sobol_pos = log.find("Starting Sobol search with 7 samples and seed 42");
		const size_t lhs_pos = log.find("Starting LHS search with 4 samples and seed 42");
		const size_t morris_pos = log.find("Starting Morris analysis with 2 trajectories, 4 levels and seed 42");
		const size_t bayesian_pos = log.find("Starting BAYESIAN SEARCH");
		const size_t gradient_pos = log.find("Starting AdjointGradientSearch()");
		assert(sobol_pos != string::npos && lhs_pos != string::npos && morris_pos != string::npos &&
		       bayesian_pos != string::npos && gradient_pos != string::npos);
		assert(bayesian_pos < sobol_pos && sobol_pos < lhs_pos && lhs_pos < morris_pos &&
		       morris_pos < gradient_pos);
		assert(log.find("Sobol sample count 7 is not a power of two") != string::npos);
		assert(log.find("L-BFGS:") != string::npos && log.find("DONE with calibration") != string::npos);
		const size_t sobol_saved = CheckSamplingCsv(read_file(directory + "sobol_results.csv"), expected_sobol, reference, 42, KGE);
		const size_t lhs_saved = CheckSamplingCsv(read_file(directory + "lhs_results.csv"), expected_lhs, reference, 42, KGE);
		assert(sobol_saved > 0);
		assert(log.find("Sobol search completed: processed=7 valid=7 invalid=0 saved=" + std::to_string(sobol_saved)) != string::npos);
		assert(log.find("LHS search completed: processed=4 valid=4 invalid=0 saved=" + std::to_string(lhs_saved)) != string::npos);
		CheckMorrisOutput(directory, expected_morris, reference, 42, 4);
		CheckCombinedOutput(directory, config, metdata, reference, expected_sobol, expected_lhs, expected_morris);
		double expected_best = std::max({expected_sobol.scores[expected_sobol.best_index],
			expected_lhs.scores[expected_lhs.best_index],
			expected_morris.evaluations.scores[expected_morris.evaluations.best_index]});
		std::ifstream combined(directory + "combined_results.csv");
		string line;
		assert(std::getline(combined, line));
		while(std::getline(combined, line)) {
			const auto row = SplitCsvLine(line);
			expected_best = std::max(expected_best, std::stod(row[7]));
		}
		std::ifstream history(directory + "drm_gradients.txt");
		size_t evaluation;
		double first_score;
		assert(std::getline(history, line) && history >> evaluation >> first_score);
		assert(evaluation == 1 && std::fabs(first_score - expected_best) < 5.1e-7);
	}

	auto check_single_best = [&](SamplingMethod method, const SamplingResult &expected) {
		config.n_threads = 1;
		config.bayesian_epochs = 0;
		config.gradient_epochs = 0;
		config.sobol_samples = method == SamplingMethod::Sobol ? expected.samples.size() : 0;
		config.lhs_samples = method == SamplingMethod::LHS ? expected.samples.size() : 0;
		config.morris_trajectories = method == SamplingMethod::Morris ? 2 : 0;
		std::cout.flush();
		std::cerr.flush();
		fflush(nullptr);
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			if(!freopen((directory + "best.log").c_str(), "w", stdout) ||
			   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
			Mode mode(&config, &metdata);
			mode.Calibrate();
			const vector<double> &best = expected.samples[expected.best_index];
			assert(best.size() == mode.global_best_param->allparamlist.size());
			for(size_t p = 0; p < best.size(); p++) {
				const Param *parameter = mode.global_best_param->allparamlist[p];
				const double value = parameter->min + best[p] * (parameter->max - parameter->min);
				assert(std::fabs(parameter->value - value) < 1e-12 * (1.0 + std::fabs(value)));
			}
			std::cout.flush();
			fflush(nullptr);
			_exit(0);
		}
		int status;
		assert(waitpid(child, &status, 0) == child);
		if(!WIFEXITED(status) || WEXITSTATUS(status) != 0) std::cerr << read_file(directory + "best.log");
		assert(WIFEXITED(status) && WEXITSTATUS(status) == 0);
		std::ifstream history(directory + "drm_gradients.txt");
		string header;
		size_t evaluation;
		double first_score;
		assert(std::getline(history, header) && history >> evaluation >> first_score);
		assert(evaluation == 1 && std::fabs(first_score - expected.scores[expected.best_index]) < 5.1e-7);
	};
	check_single_best(SamplingMethod::Sobol, expected_sobol);
	check_single_best(SamplingMethod::LHS, expected_lhs);
	check_single_best(SamplingMethod::Morris, expected_morris.evaluations);

	config.enum_objective_criteria = NSE;
	SamplingResult low_score;
	for(size_t seed = 0; seed < 100; seed++) {
		auto design = calibration.GenerateSobol(1, reference.param->allparamlist.size(), seed);
		auto candidate = calibration.EvaluateDesign(one, std::move(design), seed, nullptr, SamplingMethod::Sobol);
		if(candidate.scores[candidate.best_index] <= 0.2) {
			config.sobol_seed = seed;
			low_score = std::move(candidate);
			break;
		}
	}
	assert(!low_score.samples.empty());
	check_single_best(SamplingMethod::Sobol, low_score);
	std::ifstream low_combined(directory + "combined_results.csv");
	string low_line;
	assert(std::getline(low_combined, low_line) && !std::getline(low_combined, low_line));
	config.enum_objective_criteria = KGE;
	config.sobol_seed = 42;
	config.sobol_samples = 7;
	config.lhs_samples = 4;
	config.morris_trajectories = 2;
	config.bayesian_epochs = 2;
	config.gradient_epochs = 1;
	config.n_threads = 2;

	config.de_population_size = 20;
	config.de_generations = 3;
	config.de_seed = 42;
	config.de_mutation_factor = 0.5;
	config.de_crossover_rate = 0.9;
	config.n_parametersets_pr_catchment = 100;
	auto run_de = [&](const string &log_name) {
		std::cout.flush();
		std::cerr.flush();
		fflush(nullptr);
		const pid_t child = fork();
		assert(child >= 0);
		if(child == 0) {
			if(!freopen((directory + log_name).c_str(), "w", stdout) ||
			   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
			Mode mode(&config, &metdata);
			mode.Calibrate();
			std::cout.flush();
			fflush(nullptr);
			_exit(0);
		}
		int child_status;
		assert(waitpid(child, &child_status, 0) == child);
		return child_status;
	};
	const int de_status = run_de("de.log");
	const string de_log = read_file(directory + "de.log");
	if(!WIFEXITED(de_status) || WEXITSTATUS(de_status) != 0) std::cerr << de_log;
	assert(WIFEXITED(de_status) && WEXITSTATUS(de_status) == 0);
	const size_t bayesian_pos = de_log.find("Starting BAYESIAN SEARCH");
	const size_t de_pos = de_log.find("Starting Differential Evolution:");
	const size_t gradient_pos = de_log.find("Starting AdjointGradientSearch()");
	assert(bayesian_pos != string::npos && de_pos != string::npos && gradient_pos != string::npos);
	assert(bayesian_pos < de_pos && de_pos < gradient_pos);
	vector<vector<string>> combined_rows;
	{
		std::ifstream csv(directory + "combined_results.csv");
		string line;
		assert(std::getline(csv, line));
		while(std::getline(csv, line)) combined_rows.push_back(SplitCsvLine(line));
	}
	const size_t dimensions = reference.param->allparamlist.size();
	{
		std::ifstream csv(directory + "de_initial_population.csv");
		string line;
		assert(std::getline(csv, line));
		assert(SplitCsvLine(line).size() == 9 + dimensions);
		size_t count = 0;
		while(std::getline(csv, line)) {
			const auto row = SplitCsvLine(line);
			assert(row.size() == 9 + dimensions && std::stoul(row[0]) == ++count);
			bool source_found = false;
			for(const auto &source : combined_rows) {
				if(source.size() != 8 + dimensions) continue;
				bool matches = true;
				for(size_t i = 0; i < 7; i++) matches = matches && row[i + 1] == source[i];
				for(size_t i = 0; i < dimensions; i++) matches = matches && row[i + 9] == source[i + 8];
				if(matches) {
					assert(std::fabs(std::stod(row[8]) - std::stod(source[7])) < 1e-10);
					source_found = true;
					break;
				}
			}
			assert(source_found && std::stod(row[8]) > 0.2);
		}
		assert(count == 20);
	}
	double last_best = -std::numeric_limits<double>::infinity();
	{
		std::ifstream csv(directory + "de_progress.csv");
		string line;
		assert(std::getline(csv, line));
		size_t generation = 0;
		while(std::getline(csv, line)) {
			const auto row = SplitCsvLine(line);
			assert(row.size() == 8 && std::stoul(row[0]) == generation++);
			const double best = std::stod(row[1]);
			assert(best >= last_best && std::stod(row[2]) <= best + 1e-12);
			assert(std::stoul(row[3]) + std::stoul(row[4]) <= 20);
			last_best = best;
		}
		assert(generation == 4);
	}
	double best_score;
	{
		std::ifstream csv(directory + "de_best.csv");
		string line;
		assert(std::getline(csv, line) && std::getline(csv, line));
		const auto row = SplitCsvLine(line);
		assert(row.size() == 3 + dimensions && std::stoul(row[0]) == 3);
		best_score = std::stod(row[2]);
		assert(best_score == last_best);
		vector<double> point;
		for(size_t i = 0; i < dimensions; i++) point.push_back(std::stod(row[i + 3]));
		assert(std::fabs(calibration.EvaluateSample(&reference, point, SamplingMethod::DE) - best_score) < 1e-10);
		assert(!std::getline(csv, line));
	}
	{
		std::ifstream history(directory + "drm_gradients.txt");
		string header;
		size_t evaluation;
		double first_score;
		assert(std::getline(history, header) && history >> evaluation >> first_score);
		double expected_best = best_score;
		for(const auto &row : combined_rows) expected_best = std::max(expected_best, std::stod(row[7]));
		assert(std::fabs(first_score - expected_best) < 5.1e-7);
	}
	config.de_population_size = 100000;
	const int insufficient_status = run_de("de_insufficient.log");
	assert(WIFEXITED(insufficient_status) && WEXITSTATUS(insufficient_status) != 0);
	assert(read_file(directory + "de_insufficient.log").find("qualifying samples") != string::npos);
	for(const char *filename : {"de_initial_population.csv", "de_progress.csv", "de_best.csv"}) {
		std::ifstream csv(directory + filename);
		string line;
		assert(std::getline(csv, line) && !std::getline(csv, line));
	}
	assert(unlink((directory + "de_progress.csv").c_str()) == 0);
	assert(symlink("/dev/full", (directory + "de_progress.csv").c_str()) == 0);
	const int de_full_status = run_de("de_full.log");
	assert(WIFEXITED(de_full_status) && WEXITSTATUS(de_full_status) != 0);
	assert(read_file(directory + "de_full.log").find("Failed to write DE output headers") != string::npos);
	assert(unlink((directory + "de_progress.csv").c_str()) == 0);
	config.de_generations = 0;
	config.n_parametersets_pr_catchment = 20;
	config.enum_objective_criteria = NSE;
	config.lhs_samples = 0;
	config.morris_trajectories = 0;
	config.bayesian_epochs = 0;
	config.gradient_epochs = 0;
	const SamplingResult expected_nse = calibration.EvaluateDesign(one, sobol, 42, nullptr, SamplingMethod::Sobol);
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t nse_child = fork();
	assert(nse_child >= 0);
	if(nse_child == 0) {
		if(!freopen((directory + "nse.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		{
			Mode mode(&config, &metdata);
			mode.Calibrate();
		}
		std::cout.flush();
		fflush(nullptr);
		_exit(0);
	}
	int nse_status;
	assert(waitpid(nse_child, &nse_status, 0) == nse_child);
	if(!WIFEXITED(nse_status) || WEXITSTATUS(nse_status) != 0) std::cerr << read_file(directory + "nse.log");
	assert(WIFEXITED(nse_status) && WEXITSTATUS(nse_status) == 0);
	CheckCombinedOutput(directory, config, metdata, reference, expected_nse, SamplingResult{}, MorrisResult{});
	config.enum_objective_criteria = KGE;
	config.lhs_samples = 4;
	config.morris_trajectories = 2;
	config.bayesian_epochs = 2;
	config.gradient_epochs = 1;
	const string original_paramfile = config.paramfile;
	const size_t original_airt_stations = config.n_closest_stations_airt;
	const size_t original_prcp_stations = config.n_closest_stations_prcp;
	{
		std::ifstream original(original_paramfile);
		std::ofstream modified(directory + "single_station_params.txt");
		assert(original.is_open() && modified.is_open());
		string line;
		while(std::getline(original, line)) {
			if(line.find("WEIGHTS_AIRT_STATIONS ") == 0) line = "WEIGHTS_AIRT_STATIONS 1.0";
			if(line.find("WEIGHTS_PRCP_STATIONS ") == 0) line = "WEIGHTS_PRCP_STATIONS 1.0";
			modified << line << '\n';
		}
		modified.close();
		assert(!original.bad() && modified.good());
	}
	config.paramfile = directory + "single_station_params.txt";
	config.n_closest_stations_airt = 1;
	config.n_closest_stations_prcp = 1;
	config.sobol_samples = 0;
	config.lhs_samples = 0;
	config.bayesian_epochs = 0;
	{
		Catchment single_station(&config, 3);
		single_station.ReadGridCellFile();
		single_station.CalcCatchmentCenter();
		single_station.SelectMetData(&metdata);
		single_station.ReadObservedRunoff(config.obs_runoff_filename);
		single_station.FindObsQpercentile(config.str_startdate_calibration, config.str_enddate_calibration, 10.0);
		const size_t offset = single_station.param->paramlist.size();
		vector<MorrisTrajectory> invalid_design;
		for(size_t seed = 0; seed < 100; seed++) {
			auto candidate = calibration.GenerateMorris(2, single_station.param->allparamlist.size(), 4, seed);
			bool invalid_point = false, valid_point = false;
			for(const auto &trajectory : candidate) for(const auto &point : trajectory.points) {
				if(point[offset] == 0.0 || point[offset + 1] == 0.0) invalid_point = true;
				else valid_point = true;
			}
			if(invalid_point && valid_point) {
				config.morris_seed = seed;
				invalid_design = std::move(candidate);
				break;
			}
		}
		assert(!invalid_design.empty());
		const MorrisResult expected_invalid = calibration.EvaluateMorrisDesign({&single_station}, invalid_design);
		size_t invalid_effects = 0;
		for(const auto &effect : expected_invalid.effects) if(!effect.error.empty()) invalid_effects++;
		assert(invalid_effects > 0);
		std::cout.flush();
		std::cerr.flush();
		fflush(nullptr);
		const pid_t invalid_child = fork();
		assert(invalid_child >= 0);
		if(invalid_child == 0) {
			if(!freopen((directory + "invalid.log").c_str(), "w", stdout) ||
			   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
			{
				Mode mode(&config, &metdata);
				mode.Calibrate();
			}
			std::cout.flush();
			fflush(nullptr);
			_exit(0);
		}
		int invalid_status;
		assert(waitpid(invalid_child, &invalid_status, 0) == invalid_child);
		const string invalid_log = read_file(directory + "invalid.log");
		if(!WIFEXITED(invalid_status) || WEXITSTATUS(invalid_status) != 0) std::cerr << invalid_log;
		assert(WIFEXITED(invalid_status) && WEXITSTATUS(invalid_status) == 0);
		assert(invalid_log.find("Morris sample") != string::npos);
		CheckMorrisOutput(directory, expected_invalid, single_station, config.morris_seed, 4);
		CheckCombinedOutput(directory, config, metdata, single_station,
			SamplingResult{}, SamplingResult{}, expected_invalid);
	}
	config.paramfile = original_paramfile;
	config.n_closest_stations_airt = original_airt_stations;
	config.n_closest_stations_prcp = original_prcp_stations;
	config.morris_seed = 42;
	config.bayesian_epochs = 2;
	config.sobol_samples = 7;
	config.lhs_samples = 4;
	config.outputdir = directory + "missing/";
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t child = fork();
	assert(child >= 0);
	if(child == 0) {
		if(!freopen((directory + "failure.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		Mode mode(&config, &metdata);
		mode.Calibrate();
		_exit(0);
	}
	int status;
	assert(waitpid(child, &status, 0) == child);
	assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	const string failure = read_file(directory + "failure.log");
	assert(failure.find("Cannot open combined results file") != string::npos);
	assert(failure.find("Starting LHS search") == string::npos);
	assert(failure.find("Starting BAYESIAN SEARCH") == string::npos);

	config.outputdir = directory;
	assert(unlink((directory + "sobol_results.csv").c_str()) == 0);
	assert(mkdir((directory + "sobol_results.csv").c_str(), 0700) == 0);
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t sobol_failure_child = fork();
	assert(sobol_failure_child >= 0);
	if(sobol_failure_child == 0) {
		if(!freopen((directory + "sobol_failure.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		Mode mode(&config, &metdata);
		mode.Calibrate();
		_exit(0);
	}
	assert(waitpid(sobol_failure_child, &status, 0) == sobol_failure_child);
	assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	const string sobol_failure = read_file(directory + "sobol_failure.log");
	assert(sobol_failure.find("Cannot open Sobol results file") != string::npos);
	assert(sobol_failure.find("Starting LHS search") == string::npos);
	assert(rmdir((directory + "sobol_results.csv").c_str()) == 0);

	config.sobol_samples = 0;
	config.lhs_samples = 0;
	assert(unlink((directory + "morris_summary.csv").c_str()) == 0);
	assert(mkdir((directory + "morris_summary.csv").c_str(), 0700) == 0);
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t morris_failure_child = fork();
	assert(morris_failure_child >= 0);
	if(morris_failure_child == 0) {
		if(!freopen((directory + "morris_failure.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		Mode mode(&config, &metdata);
		mode.Calibrate();
		_exit(0);
	}
	assert(waitpid(morris_failure_child, &status, 0) == morris_failure_child);
	assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	const string morris_failure = read_file(directory + "morris_failure.log");
	assert(morris_failure.find("Cannot open Morris summary file") != string::npos);
	assert(morris_failure.find("Starting BAYESIAN SEARCH") != string::npos);
	assert(rmdir((directory + "morris_summary.csv").c_str()) == 0);

	config.outputdir = directory;
	config.morris_trajectories = 0;
	config.bayesian_epochs = 0;
	assert(unlink((directory + "posteriori.txt").c_str()) == 0);
	for(const char *filename : {"morris_effects.csv", "morris_results.csv"})
		assert(unlink((directory + filename).c_str()) == 0);
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t disabled_child = fork();
	assert(disabled_child >= 0);
	if(disabled_child == 0) {
		if(!freopen((directory + "disabled.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		{
			Mode mode(&config, &metdata);
			mode.Calibrate();
		}
		std::cout.flush();
		fflush(nullptr);
		_exit(0);
	}
	assert(waitpid(disabled_child, &status, 0) == disabled_child);
	const string disabled = read_file(directory + "disabled.log");
	if(!WIFEXITED(status) || WEXITSTATUS(status) != 0) std::cerr << disabled;
	assert(WIFEXITED(status) && WEXITSTATUS(status) == 0);
	assert(disabled.find("Bayesian search disabled; using input parameters") != string::npos);
	assert(disabled.find("Starting Morris analysis") == string::npos);
	assert(disabled.find("Starting BAYESIAN SEARCH") == string::npos);
	assert(disabled.find("Starting AdjointGradientSearch()") != string::npos);
	assert(access((directory + "posteriori.txt").c_str(), F_OK) != 0);
	for(const char *filename : {"morris_summary.csv", "morris_effects.csv", "morris_results.csv"})
		assert(access((directory + filename).c_str(), F_OK) != 0);
	{
		std::ifstream combined(directory + "combined_results.csv");
		string line;
		assert(combined.is_open() && std::getline(combined, line));
		assert(SplitCsvLine(line)[7] == "KGE");
		assert(!std::getline(combined, line));
	}
	assert(unlink((directory + "combined_results.csv").c_str()) == 0);
	assert(symlink("/dev/full", (directory + "combined_results.csv").c_str()) == 0);
	std::cout.flush();
	std::cerr.flush();
	fflush(nullptr);
	const pid_t full_child = fork();
	assert(full_child >= 0);
	if(full_child == 0) {
		if(!freopen((directory + "full.log").c_str(), "w", stdout) ||
		   dup2(fileno(stdout), STDERR_FILENO) < 0) _exit(1);
		Mode mode(&config, &metdata);
		mode.Calibrate();
		_exit(0);
	}
	assert(waitpid(full_child, &status, 0) == full_child);
	assert(WIFEXITED(status) && WEXITSTATUS(status) != 0);
	assert(read_file(directory + "full.log").find("Failed to write combined results file") != string::npos);
	assert(unlink((directory + "combined_results.csv").c_str()) == 0);

	for(const char *filename : {"run.log", "best.log", "failure.log", "sobol_results.csv", "lhs_results.csv",
		"de.log", "de_insufficient.log", "de_full.log", "de_initial_population.csv", "de_progress.csv", "de_best.csv",
		"sobol_failure.log", "morris_failure.log", "disabled.log", "invalid.log", "nse.log", "full.log", "single_station_params.txt",
		"morris_summary.csv", "morris_effects.csv", "morris_results.csv", "posteriori.txt", "combined_results.csv",
		"drm_gradients.txt", "output.txt", "parameters.txt", "obs_sim_calibration.txt",
		"obs_sim_validation.txt", "calibration_results.txt", "validation_results.txt",
		"airt_statlist.txt", "prcp_statlist.txt", "rawdata_prcp.txt", "rawdata_airt.txt"}) {
		const string file = directory + filename;
		if(access(file.c_str(), F_OK) == 0) assert(unlink(file.c_str()) == 0);
	}
	assert(rmdir(path) == 0);
}

static void CheckRealCalibrationSamples() {
	GlobalConfig config;
	config.globalfile = "../data/austenaa/drm_config.txt";
	assert(config.readGlobalFile() == 0);
	config.de_generations = 0;
	config.catchment_directory = "../data/austenaa/";
	config.climatedata_directory = "../data/austenaa/";
	config.ad_config_file = "../data/austenaa/ad_config.txt";
	config.n_threads = 1;
	config.n_parametersets_pr_catchment = 6;
	config.DiagnoseAndPrepare();
	MetData metdata(&config);
	metdata.readMetData();
	Catchment actual(&config, 3), replay(&config, 3);
	actual.ReadGridCellFile();
	actual.CalcCatchmentCenter();
	actual.SelectMetData(&metdata);
	actual.ReadObservedRunoff(config.obs_runoff_filename);
	actual.FindObsQpercentile(config.str_startdate_calibration, config.str_enddate_calibration, 10.0);
	replay.ReadGridCellFile();
	replay.CalcCatchmentCenter();
	replay.SelectMetData(&metdata);
	replay.ReadObservedRunoff(config.obs_runoff_filename);
	replay.FindObsQpercentile(config.str_startdate_calibration, config.str_enddate_calibration, 10.0);
	actual.RunCalibration();

	const size_t offset = actual.param->paramlist.size();
	for(size_t row = 0; row < config.n_parametersets_pr_catchment; row++) {
		replay.SampleParameters();
		for(size_t s = 0; s < replay.sampled_station_weights.size(); s++) {
			assert(actual.idx_mtx->data[row][offset + s] == replay.sampled_station_weights[s]);
			assert(actual.calib_results->data[row][offset + s] == replay.param->allparamlist[offset + s]->value);
		}
	}

	GlobalParam best(&config);
	Catchment *catchments[] = {&actual};
	const size_t station_index = offset + 1;
	const size_t score_index = actual.n_params - NR_OBJECTIVE_CRITERIA + KGE;
	size_t expected_count = 0, expected_bin = 0;
	for(size_t row = 0; row < config.n_parametersets_pr_catchment; row++) {
		if(actual.calib_results->data[row][score_index] > 0.2) {
			expected_count++;
			if(best.allparamlist[station_index]->GetIndexOfProb(actual.idx_mtx->data[row][station_index]) == 0)
				expected_bin++;
		}
	}
	assert(expected_count > 0);
	const double prior = actual.param->allparamlist[station_index]->probability[0];
	Calibration calibration;
	assert(calibration.CalCPosterior(&config, catchments, &best) == expected_count);
	const double expected = (1.0 - config.bayesian_learning_rate) * prior
		+ config.bayesian_learning_rate * double(expected_bin) / double(expected_count);
	assert(std::fabs(best.allparamlist[station_index]->posterior[0] - expected) < 1e-12);
	CheckLhsBatch(config, actual);
	CheckLhsParallel(config, actual, replay);
	CheckSobolEvaluation(config, actual, replay);
	CheckMorrisEvaluation(config, actual, replay);
	CheckLhsEvaluation(config, actual, replay);
	CheckSamplingFlow(config, metdata, replay);
}

int main() {
	CheckDETrials();
	CheckDEPopulationSelection();
	CheckMorrisDesignAndEffects();
	CheckMorrisSummaries();
	CheckMorrisConfig();
	CheckSobolDesign();
	CheckSobolConfig();
	CheckLhsDesign();
	CheckLhsConfig();
	CheckLhsWorkerConfig();
	CheckCalibrationWorkerConfig();
	CheckDEConfig();
	CheckDEWorkerConfig();
	CheckLearningRateConfig();
	CheckAllSamples(2, 0.2);
	CheckAllSamples(1, 0.2);
	CheckAllSamples(2, 0.0);
	CheckSampledStationWeights();
	CheckRealCalibrationSamples();
	std::cout << "Calibration posterior and station-weight tests passed\n";
}
