/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     lbfgs_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests projected L-BFGS convergence and parameter-bound handling.

********************************************************************************/

#include "Drm.h"
#include <cassert>

int main() {
	size_t evaluations = 0, reports = 0;
	auto objective = [&](const vector<double> &x, vector<double> &g) {
		evaluations++;
		g = {2.0 * (0.8 - x[0]), 2.0 * (0.6 - x[1]), -10.0, 10.0};
		return -std::pow(x[0] - 0.8, 2) - std::pow(x[1] - 0.6, 2)
			- 10.0 * x[2] + 10.0 * x[3];
	};
	vector<double> x = {0.2, 0.2, 0.0, 1.0};
	auto progress = [&](size_t iteration, double f, double pg_max, double pg_l2, size_t pg_index) {
		reports++;
		assert(iteration == reports);
		const double g0 = 2.0 * (0.8 - x[0]);
		const double g1 = 2.0 * (0.6 - x[1]);
		assert(std::fabs(pg_max - std::max(std::fabs(g0), std::fabs(g1))) < 1e-12);
		assert(std::fabs(pg_l2 - std::hypot(g0, g1)) < 1e-12);
		const size_t expected_index = pg_max == 0.0 ? x.size()
			: (std::fabs(g0) >= std::fabs(g1) ? 0 : 1);
		assert(pg_index == expected_index);
		const double expected = -std::pow(x[0] - 0.8, 2) - std::pow(x[1] - 0.6, 2) + 10.0;
		assert(std::fabs(f - expected) < 1e-12);
		assert(x[2] == 0.0 && x[3] == 1.0);
	};
	LbfgsResult result = LbfgsMaximize01(objective, x, 10, 8, 1e-8, progress);
	assert(reports > 0 && reports == result.iterations);
	assert(evaluations == result.evaluations);
	assert(result.reason == "projected gradient below LBFGS_GTOL");

	const size_t previous_evaluations = evaluations;
	vector<double> without_progress = {0.2, 0.2, 0.0, 1.0};
	LbfgsResult reference = LbfgsMaximize01(objective, without_progress, 10, 8, 1e-8);
	assert(x == without_progress);
	assert(result.f == reference.f);
	assert(result.iterations == reference.iterations);
	assert(result.evaluations == reference.evaluations);
	assert(evaluations - previous_evaluations == reference.evaluations);

	vector<double> at_boundary = {0.95};
	bool zero_reported = false;
	auto linear = [](const vector<double> &point, vector<double> &g) {
		g = {1.0};
		return point[0];
	};
	auto zero_progress = [&](size_t, double f, double maximum, double l2, size_t index) {
		assert(f == 1.0 && maximum == 0.0 && l2 == 0.0);
		assert(index == at_boundary.size());
		zero_reported = true;
	};
	LbfgsMaximize01(linear, at_boundary, 1, 8, 1e-8, zero_progress);
	assert(zero_reported);

	size_t trial_evaluations = 0, logged = 0;
	vector<double> trial_point;
	auto steep = [&](const vector<double> &point, vector<double> &g) {
		trial_evaluations++;
		trial_point = point;
		g = {2000.0 * (0.21 - point[0])};
		return -1000.0 * std::pow(point[0] - 0.21, 2);
	};
	auto log_evaluation = [&](size_t number, double f, double maximum, double l2, size_t index) {
		assert(number == ++logged && number == trial_evaluations);
		const double gradient = 2000.0 * (0.21 - trial_point[0]);
		assert(std::fabs(f + 1000.0 * std::pow(trial_point[0] - 0.21, 2)) < 1e-12);
		assert(std::fabs(maximum - std::fabs(gradient)) < 1e-12);
		assert(maximum == l2);
		assert(index == (maximum > 0.0 ? 0 : trial_point.size()));
	};
	vector<double> trial_start = {0.2};
	LbfgsResult trials = LbfgsMaximize01(steep, trial_start, 1, 8, 1e-8, nullptr, log_evaluation);
	assert(logged == trials.evaluations && logged > trials.iterations + 1);
	vector<double> unlogged_start = {0.2};
	LbfgsResult unlogged = LbfgsMaximize01(steep, unlogged_start, 1, 8, 1e-8);
	assert(unlogged_start == trial_start && unlogged.f == trials.f);
	assert(unlogged.evaluations == trials.evaluations);

	size_t invalid_reports = 0;
	auto invalid = [](const vector<double> &, vector<double> &g) {
		g = {std::numeric_limits<double>::quiet_NaN()};
		return 0.0;
	};
	auto log_invalid = [&](size_t number, double f, double maximum, double l2, size_t index) {
		assert(number == 1 && f == 0.0);
		assert(std::isnan(maximum) && std::isnan(l2) && index == 1);
		invalid_reports++;
	};
	vector<double> invalid_start = {0.5};
	LbfgsResult failed = LbfgsMaximize01(invalid, invalid_start, 1, 8, 1e-8, nullptr, log_invalid);
	assert(invalid_reports == 1 && failed.evaluations == 1 && failed.iterations == 0);
	std::cout << "L-BFGS projected norm tests passed\n";
}
