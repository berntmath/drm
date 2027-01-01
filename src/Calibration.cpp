/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Calibration.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements model calibration, parameter sampling, and objective evaluation.

********************************************************************************/

#include "Drm.h"
#include "sobol_directions.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <exception>
#include <iomanip>
#include <locale>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace {
class SampleInputError : public std::invalid_argument {
public:
	using std::invalid_argument::invalid_argument;
};

class SampleScoreError : public std::runtime_error {
public:
	using std::runtime_error::runtime_error;
};

const char *SamplingMethodName(SamplingMethod method) {
	switch(method) {
		case SamplingMethod::LHS: return "LHS";
		case SamplingMethod::Sobol: return "Sobol";
		case SamplingMethod::Morris: return "Morris";
		case SamplingMethod::DE: return "DE";
	}
	throw std::invalid_argument("Unsupported sampling method");
}

size_t ValidateMorrisTrajectories(const vector<MorrisTrajectory> &trajectories) {
	if(trajectories.empty() || trajectories[0].parameter_order.empty()) {
		throw std::invalid_argument("Morris requires at least one trajectory and one parameter");
	}
	const size_t n_params = trajectories[0].parameter_order.size();
	if(n_params == std::numeric_limits<size_t>::max() ||
	   trajectories.size() > std::numeric_limits<size_t>::max() / (n_params + 1)) {
		throw std::invalid_argument("Morris design is too large");
	}
	for(const auto &trajectory : trajectories) {
		if(trajectory.parameter_order.size() != n_params || trajectory.points.size() != n_params + 1) {
			throw std::invalid_argument("Morris trajectory has inconsistent dimensions");
		}
		for(const auto &point : trajectory.points) {
			if(point.size() != n_params) throw std::invalid_argument("Morris point has inconsistent dimensions");
			for(double coordinate : point) {
				if(!std::isfinite(coordinate) || coordinate < 0.0 || coordinate > 1.0) {
					throw std::invalid_argument("Morris point has an invalid coordinate");
				}
			}
		}
		vector<bool> visited(n_params, false);
		for(size_t step = 0; step < n_params; step++) {
			const size_t parameter = trajectory.parameter_order[step];
			if(parameter >= n_params || visited[parameter]) {
				throw std::invalid_argument("Morris trajectory must change each parameter once");
			}
			visited[parameter] = true;
			for(size_t p = 0; p < n_params; p++) {
				const bool changed = trajectory.points[step][p] != trajectory.points[step + 1][p];
				if(changed != (p == parameter)) {
					throw std::invalid_argument("Morris step must change exactly its declared parameter");
				}
			}
		}
	}
	return n_params;
}
}

//------------------------------------------------------------------
Calibration::Calibration() {
	best_objective        = -1.0*std::numeric_limits<double>::max();
	global_best_objective = -1.0*std::numeric_limits<double>::max();
}
//------------------------------------------------------------------

//------------------------------------------------------------------
Calibration::~Calibration() {}
//------------------------------------------------------------------

//------------------------------------------------------------------
// GenerateLHS creates a matrix of parameter samples between 0 and 1. 
// For each parameter, it divides the range into equal intervals and 
// randomly selects one value from each interval. A seed makes the 
// design reproducible. The method generates samples only; it does 
// not run simulations.
// Coded by AGENT. 
vector<vector<double>> Calibration::GenerateLHS(size_t n_samples, size_t n_params, size_t seed) const {
	if(n_samples == 0 || n_params == 0) {
		throw std::invalid_argument("LHS requires at least one sample and one parameter");
	}

	vector<vector<double>> design(n_samples, vector<double>(n_params));
	vector<size_t> strata(n_samples);
	std::mt19937_64 generator(seed);
	std::uniform_real_distribution<double> fraction(0.0, 1.0);
	const double count = static_cast<double>(n_samples);

	for(size_t p = 0; p < n_params; p++) {
		std::iota(strata.begin(), strata.end(), 0);
		std::shuffle(strata.begin(), strata.end(), generator);
		for(size_t i = 0; i < n_samples; i++) {
			const double stratum = static_cast<double>(strata[i]);
			double value = (stratum + fraction(generator)) / count;
			// Rounding near a boundary must not move a sample into another stratum.
			while(value * count < stratum) value = std::nextafter(value, 1.0);
			while(value * count >= stratum + 1.0) value = std::nextafter(value, 0.0);
			design[i][p] = value;
		}
	}
	return design;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
vector<vector<double>> Calibration::GenerateSobol(size_t n_samples, size_t n_params,
	size_t seed, bool digital_shift) const {
	constexpr size_t bits = 32;
	if(n_samples == 0 || static_cast<std::uint64_t>(n_samples) > (std::uint64_t(1) << bits)) {
		throw std::invalid_argument("Sobol sample count must be between 1 and 2^32");
	}
	if(n_params == 0 || n_params > sobol_directions::max_dimension) {
		throw std::invalid_argument("Sobol requires between 1 and 256 parameters");
	}

	vector<std::array<std::uint32_t, bits>> directions(n_params);
	for(size_t bit = 0; bit < bits; bit++) {
		directions[0][bit] = std::uint32_t(1) << (bits - 1 - bit);
	}
	for(size_t p = 1; p < n_params; p++) {
		const auto &entry = sobol_directions::parameters[p - 1];
		const size_t degree = entry.degree;
		for(size_t bit = 0; bit < degree; bit++) {
			directions[p][bit] = entry.initial[bit] << (bits - 1 - bit);
		}
		for(size_t bit = degree; bit < bits; bit++) {
			std::uint32_t value = directions[p][bit - degree] ^
				(directions[p][bit - degree] >> degree);
			for(size_t k = 1; k < degree; k++) {
				if((entry.polynomial >> (degree - 1 - k)) & 1u) {
					value ^= directions[p][bit - k];
				}
			}
			directions[p][bit] = value;
		}
	}

	std::mt19937_64 generator(seed);
	vector<std::uint32_t> coordinates(n_params, 0);
	if(digital_shift) {
		for(auto &coordinate : coordinates) {
			coordinate = static_cast<std::uint32_t>(generator() >> 32);
		}
	}
	vector<vector<double>> design(n_samples, vector<double>(n_params));
	for(size_t i = 0; i < n_samples; i++) {
		if(i > 0) {
			size_t bit = 0;
			size_t index = i;
			while((index & 1u) == 0) {
				index >>= 1;
				bit++;
			}
			for(size_t p = 0; p < n_params; p++) coordinates[p] ^= directions[p][bit];
		}
		for(size_t p = 0; p < n_params; p++) {
			design[i][p] = std::ldexp(static_cast<double>(coordinates[p]), -32);
		}
	}
	return design;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
vector<MorrisTrajectory> Calibration::GenerateMorris(size_t n_trajectories, size_t n_params,
	size_t levels, size_t seed) const {
	if(n_trajectories == 0 || n_params == 0) {
		throw std::invalid_argument("Morris requires at least one trajectory and one parameter");
	}
	if(levels < 4 || levels % 2 != 0 ||
	   static_cast<std::uint64_t>(levels) > (std::uint64_t(1) << std::numeric_limits<double>::digits)) {
		throw std::invalid_argument("Morris requires an even number of grid levels between 4 and 2^53");
	}
	if(n_params == std::numeric_limits<size_t>::max() ||
	   n_trajectories > std::numeric_limits<size_t>::max() / (n_params + 1)) {
		throw std::invalid_argument("Morris design is too large");
	}

	std::mt19937_64 generator(seed);
	std::uniform_int_distribution<size_t> lower_level(0, levels / 2 - 1);
	std::uniform_int_distribution<int> direction(0, 1);
	vector<MorrisTrajectory> trajectories;
	trajectories.reserve(n_trajectories);
	for(size_t t = 0; t < n_trajectories; t++) {
		MorrisTrajectory trajectory;
		trajectory.parameter_order.resize(n_params);
		std::iota(trajectory.parameter_order.begin(), trajectory.parameter_order.end(), 0);
		std::shuffle(trajectory.parameter_order.begin(), trajectory.parameter_order.end(), generator);
		vector<double> point(n_params), destination(n_params);
		for(size_t p = 0; p < n_params; p++) {
			const size_t lower = lower_level(generator);
			const size_t upper = lower + levels / 2;
			const double low = static_cast<double>(lower) / static_cast<double>(levels - 1);
			const double high = static_cast<double>(upper) / static_cast<double>(levels - 1);
			if(direction(generator)) {
				point[p] = low;
				destination[p] = high;
			} else {
				point[p] = high;
				destination[p] = low;
			}
		}
		trajectory.points.reserve(n_params + 1);
		trajectory.points.push_back(point);
		for(size_t parameter : trajectory.parameter_order) {
			point[parameter] = destination[parameter];
			trajectory.points.push_back(point);
		}
		trajectories.push_back(std::move(trajectory));
	}
	return trajectories;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
vector<vector<double>> Calibration::GenerateDETrials(const vector<vector<double>> &population,
	double mutation_factor, double crossover_rate, std::mt19937_64 &generator) const {
	if(population.size() < 4 || population[0].empty())
		throw std::invalid_argument("DE requires at least four members and one parameter");
	if(!std::isfinite(mutation_factor) || mutation_factor <= 0.0 || mutation_factor > 2.0)
		throw std::invalid_argument("DE mutation factor must be in (0, 2]");
	if(!std::isfinite(crossover_rate) || crossover_rate < 0.0 || crossover_rate > 1.0)
		throw std::invalid_argument("DE crossover rate must be in [0, 1]");
	const size_t n_params = population[0].size();
	for(const auto &member : population) {
		if(member.size() != n_params)
			throw std::invalid_argument("DE population has inconsistent dimensions");
		for(double coordinate : member) {
			if(!std::isfinite(coordinate) || coordinate < 0.0 || coordinate > 1.0)
				throw std::invalid_argument("DE population has an invalid coordinate");
		}
	}

	std::uniform_int_distribution<size_t> pick_member(0, population.size() - 1);
	std::uniform_int_distribution<size_t> pick_parameter(0, n_params - 1);
	std::uniform_real_distribution<double> fraction(0.0, 1.0);
	vector<vector<double>> trials = population;
	for(size_t target = 0; target < population.size(); target++) {
		size_t a, b, c;
		do { a = pick_member(generator); } while(a == target);
		do { b = pick_member(generator); } while(b == target || b == a);
		do { c = pick_member(generator); } while(c == target || c == a || c == b);
		const size_t forced = pick_parameter(generator);
		for(size_t p = 0; p < n_params; p++) {
			if(p == forced || fraction(generator) < crossover_rate) {
				double value = population[a][p] + mutation_factor * (population[b][p] - population[c][p]);
				if(value < 0.0 || value > 1.0) {
					value = std::fmod(value, 2.0);
					if(value < 0.0) value += 2.0;
					if(value > 1.0) value = 2.0 - value;
				}
				trials[target][p] = value;
			}
		}
	}
	return trials;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
vector<size_t> Calibration::SelectDEPopulation(const vector<DECandidate> &candidates,
	const GlobalParam &params, size_t population_size) const {
	if(population_size < 4 || population_size > std::numeric_limits<size_t>::max() / 5)
		throw std::invalid_argument("DE population size must be at least four and fit in memory");
	const size_t offset = params.paramlist.size();
	const size_t n_airt = params.n_closest_stations_airt;
	const size_t n_prcp = params.n_closest_stations_prcp;
	const size_t n_params = params.allparamlist.size();
	if(offset == 0 || n_airt == 0 || n_prcp == 0 || offset + n_airt + n_prcp != n_params)
		throw std::invalid_argument("DE requires model parameters and both station-weight groups");
	if(candidates.size() < population_size)
		throw std::invalid_argument("DE requires " + std::to_string(population_size) +
			" qualifying samples, but only " + std::to_string(candidates.size()) + " are available");

	vector<size_t> ranked(candidates.size());
	std::iota(ranked.begin(), ranked.end(), 0);
	for(const DECandidate &candidate : candidates) {
		if(!ShouldSaveSample(candidate.score) || candidate.coordinates.size() != n_params)
			throw std::invalid_argument("DE candidate has an invalid score or parameter count");
		for(double coordinate : candidate.coordinates) {
			if(!std::isfinite(coordinate) || coordinate < 0.0 || coordinate > 1.0)
				throw std::invalid_argument("DE candidate has an invalid coordinate");
		}
	}
	std::stable_sort(ranked.begin(), ranked.end(), [&](size_t a, size_t b) {
		return candidates[a].score > candidates[b].score;
	});

	vector<size_t> pool;
	vector<vector<double>> positions;
	std::set<vector<double>> distinct;
	const size_t limit = std::min(candidates.size(), population_size * 5);
	size_t next_rank = 0;
	auto add_candidate = [&]() {
		while(next_rank < ranked.size()) {
			const size_t index = ranked[next_rank++];
			vector<double> position = candidates[index].coordinates;
			for(const auto &group : {std::pair<size_t, size_t>{offset, n_airt},
			                         {offset + n_airt, n_prcp}}) {
				double sum = 0.0;
				for(size_t s = 0; s < group.second; s++) {
					const size_t p = group.first + s;
					const Param *parameter = params.allparamlist[p];
					position[p] = parameter->min + position[p] * (parameter->max - parameter->min);
					sum += position[p];
				}
				if(!std::isfinite(sum) || sum <= 1e-12)
					throw std::invalid_argument("DE candidate has an invalid station-weight sum");
				for(size_t s = 0; s < group.second; s++) position[group.first + s] /= sum;
			}
			if(!distinct.insert(position).second) continue;
			pool.push_back(index);
			positions.push_back(std::move(position));
			return true;
		}
		return false;
	};
	while(pool.size() < limit && add_candidate()) {}
	if(pool.size() < population_size)
		throw std::invalid_argument("DE requires " + std::to_string(population_size) +
			" distinct qualifying samples, but only " + std::to_string(pool.size()) + " are available");

	auto distance = [&](const vector<double> &a, const vector<double> &b) {
		double model = 0.0, airt = 0.0, prcp = 0.0;
		for(size_t p = 0; p < offset; p++) model += (a[p] - b[p]) * (a[p] - b[p]);
		for(size_t p = offset; p < offset + n_airt; p++) airt += (a[p] - b[p]) * (a[p] - b[p]);
		for(size_t p = offset + n_airt; p < n_params; p++) prcp += (a[p] - b[p]) * (a[p] - b[p]);
		return model / offset + airt * n_airt + prcp * n_prcp;
	};
	vector<double> nearest(pool.size(), std::numeric_limits<double>::infinity());
	vector<bool> chosen(pool.size(), false);
	vector<size_t> selected;
	selected.reserve(population_size);
	const size_t elite = population_size / 4;
	for(size_t count = 0; count < population_size; count++) {
		size_t best = pool.size();
		for(size_t i = 0; i < pool.size(); i++) {
			if(chosen[i] || nearest[i] <= 1e-24) continue;
			if(best == pool.size() || (count >= elite && nearest[i] > nearest[best])) best = i;
			if(count < elite) break;
		}
		if(best == pool.size()) {
			while(add_candidate()) {
				double closest = std::numeric_limits<double>::infinity();
				for(size_t i = 0; i < chosen.size(); i++)
					if(chosen[i]) closest = std::min(closest, distance(positions.back(), positions[i]));
				chosen.push_back(false);
				nearest.push_back(closest);
				best = pool.size();
				if(closest > 1e-24) {
					best = pool.size() - 1;
					break;
				}
			}
		}
		if(best == pool.size())
			throw std::invalid_argument("DE candidate pool does not contain enough distinct parameter sets");
		chosen[best] = true;
		selected.push_back(pool[best]);
		for(size_t i = 0; i < pool.size(); i++) {
			if(!chosen[i]) nearest[i] = std::min(nearest[i], distance(positions[i], positions[best]));
		}
	}
	return selected;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
double Calibration::EvaluateLHSSample(Catchment *catchment, const vector<double> &sample) const {
	return EvaluateSample(catchment, sample, SamplingMethod::LHS);
}

double Calibration::EvaluateSample(Catchment *catchment, const vector<double> &sample,
	SamplingMethod method) const {
	const string name = SamplingMethodName(method);
	if(!catchment) throw std::invalid_argument(name + " evaluation requires a catchment");

	GlobalParam *params = catchment->param;
	GlobalConfig *config = params->gconfig;
	if(config->enum_objective_criteria != KGE && config->enum_objective_criteria != NSE) {
		throw std::invalid_argument(name + " evaluation currently supports only KGE and NSE");
	}
	if(sample.size() != params->allparamlist.size()) {
		throw std::invalid_argument(name + " sample length does not match the parameter count");
	}
	for(size_t i = 0; i < sample.size(); i++) {
		if(!std::isfinite(sample[i]) || sample[i] < 0.0 || sample[i] > 1.0 ||
		   (sample[i] == 1.0 && method != SamplingMethod::Morris && method != SamplingMethod::DE)) {
			throw SampleInputError("Invalid " + name + " coordinate at index " + std::to_string(i));
		}
	}

	const size_t station_offset = params->paramlist.size();
	const size_t n_airt = params->n_closest_stations_airt;
	const size_t n_prcp = params->n_closest_stations_prcp;
	if(station_offset + n_airt + n_prcp != sample.size()) {
		throw std::logic_error(name + " parameter and station counts do not match");
	}
	double airt_sum = 0.0;
	double prcp_sum = 0.0;
	for(size_t s = 0; s < n_airt; s++) {
		const Param *p = params->param_airtstatlist[s];
		airt_sum += p->min + sample[station_offset + s] * (p->max - p->min);
	}
	for(size_t s = 0; s < n_prcp; s++) {
		const Param *p = params->param_prcpstatlist[s];
		prcp_sum += p->min + sample[station_offset + n_airt + s] * (p->max - p->min);
	}
	if(!std::isfinite(airt_sum) || airt_sum <= 1e-12 ||
	   !std::isfinite(prcp_sum) || prcp_sum <= 1e-12) {
		throw SampleInputError(name + " sample has an invalid station-weight sum");
	}

	for(size_t i = 0; i < sample.size(); i++) {
		params->allparamlist[i]->SetValueFrom01(sample[i]);
	}
	catchment->InitGridCells();
	catchment->Simulate();
	const double score = catchment->CalcOneObjectiveFunction(
		config->str_startdate_calibration, config->str_enddate_calibration);
	if(catchment->calib_stps == 0) {
		throw std::runtime_error(name + " evaluation has no valid calibration observations");
	}
	if(!std::isfinite(score)) {
		throw SampleScoreError(name + " evaluation produced a non-finite objective score");
	}
	return score;
}
//------------------------------------------------------------------

bool Calibration::ShouldSaveLHSSample(double score) {
	return ShouldSaveSample(score);
}

bool Calibration::ShouldSaveSample(double score) {
	return std::isfinite(score) && score > 0.2;
}

//------------------------------------------------------------------
LHSResult Calibration::EvaluateLHSDesign(Catchment *catchment, vector<vector<double>> design) const {
	return EvaluateLHSDesign(vector<Catchment*>{catchment}, std::move(design), 0, nullptr);
}

LHSResult Calibration::EvaluateLHSDesign(const vector<Catchment*> &catchments,
	vector<vector<double>> design, size_t seed, std::ostream *output) const {
	return EvaluateDesign(catchments, std::move(design), seed, output, SamplingMethod::LHS);
}

SamplingResult Calibration::EvaluateDesign(const vector<Catchment*> &catchments,
	vector<vector<double>> design, size_t seed, std::ostream *output, SamplingMethod method) const {
	const string name = SamplingMethodName(method);
	if(catchments.empty() || !catchments[0] || !catchments[0]->param ||
	   !catchments[0]->param->gconfig) {
		throw std::invalid_argument(name + " evaluation requires at least one catchment");
	}
	if(design.empty()) throw std::invalid_argument(name + " design must contain at least one sample");
	const size_t workers = std::min(catchments.size(), design.size());
	const GlobalParam *params = catchments[0]->param;
	const GlobalConfig *config = params->gconfig;
	if(config->enum_objective_criteria != KGE && config->enum_objective_criteria != NSE) {
		throw std::invalid_argument(name + " evaluation currently supports only KGE and NSE");
	}
	if(workers > 1 && config->branch_counters) {
		throw std::invalid_argument("Parallel " + name + " requires BRANCH_COUNTERS 0");
	}
	for(size_t w = 0; w < workers; w++) {
		if(!catchments[w] || !catchments[w]->param || catchments[w]->param->gconfig != config) {
			throw std::invalid_argument(name + " workers must have initialized catchments with the same configuration");
		}
		for(size_t previous = 0; previous < w; previous++) {
			if(catchments[w] == catchments[previous] ||
			   catchments[w]->param == catchments[previous]->param) {
				throw std::invalid_argument("Each " + name + " worker requires a separate catchment");
			}
		}
		const auto &worker_params = catchments[w]->param->allparamlist;
		if(worker_params.size() != params->allparamlist.size()) {
			throw std::invalid_argument(name + " worker parameter counts do not match");
		}
		for(size_t p = 0; p < worker_params.size(); p++) {
			if(worker_params[p]->name != params->allparamlist[p]->name ||
			   worker_params[p]->min != params->allparamlist[p]->min ||
			   worker_params[p]->max != params->allparamlist[p]->max) {
				throw std::invalid_argument(name + " worker parameter definitions do not match");
			}
		}
	}
	for(size_t i = 0; i < design.size(); i++) {
		if(design[i].size() != params->allparamlist.size()) {
			throw std::invalid_argument(name + " sample " + std::to_string(i + 1) +
				" length does not match the parameter count");
		}
	}

	if(output) {
		*output << "sample,seed," << EnumToString(config->enum_objective_criteria);
		for(const Param *param : params->allparamlist) *output << ',' << param->name << "_01";
		*output << '\n';
		output->flush();
		if(!*output) throw std::runtime_error("Failed to write " + name + " CSV header");
	}

	SamplingResult result;
	result.samples = std::move(design);
	result.scores.assign(result.samples.size(), std::numeric_limits<double>::quiet_NaN());
	result.errors.resize(result.samples.size());
	vector<std::exception_ptr> failures(workers);
	std::atomic<bool> stop(false);
	std::mutex output_mutex;
	auto evaluate = [&](size_t w) {
		try {
			for(size_t i = w; i < result.samples.size() && !stop.load(); i += workers) {
				try {
					result.scores[i] = EvaluateSample(catchments[w], result.samples[i], method);
				} catch(const SampleInputError &error) {
					result.errors[i] = error.what();
				} catch(const SampleScoreError &error) {
					result.errors[i] = error.what();
				}
				if(output && result.errors[i].empty() && ShouldSaveSample(result.scores[i])) {
					std::ostringstream row;
					row.imbue(std::locale::classic());
					row << std::setprecision(std::numeric_limits<double>::max_digits10)
						<< i + 1 << ',' << seed << ',' << result.scores[i];
					for(double value : result.samples[i]) row << ',' << value;
					row << '\n';
					std::lock_guard<std::mutex> lock(output_mutex);
					*output << row.str();
					output->flush();
					if(!*output) throw std::runtime_error("Failed to write " + name + " CSV sample");
				}
			}
		} catch(...) {
			failures[w] = std::current_exception();
			stop.store(true);
		}
	};
	vector<std::thread> threads;
	threads.reserve(workers);
	try {
		for(size_t w = 0; w < workers; w++) threads.emplace_back(evaluate, w);
	} catch(...) {
		stop.store(true);
		for(auto &thread : threads) thread.join();
		throw;
	}
	for(auto &thread : threads) thread.join();
	for(const auto &failure : failures) {
		if(failure) std::rethrow_exception(failure);
	}

	bool found = false;
	for(size_t i = 0; i < result.samples.size(); i++) {
		if(!result.errors[i].empty()) {
			fprintf(stderr, "WARNING: %s sample %zu: %s\n", name.c_str(), i + 1, result.errors[i].c_str());
			continue;
		}
		if(!found || result.scores[i] > result.scores[result.best_index]) {
			result.best_index = i;
			found = true;
		}
	}
	if(!found && method != SamplingMethod::DE) throw std::runtime_error(name + " search found no valid samples");
	return result;
}
//------------------------------------------------------------------

vector<MorrisEffect> Calibration::CalculateMorrisEffects(const vector<MorrisTrajectory> &trajectories,
	const vector<double> &scores, const vector<string> &errors) const {
	const size_t n_params = ValidateMorrisTrajectories(trajectories);
	const size_t n_points = trajectories.size() * (n_params + 1);
	if(scores.size() != n_points || errors.size() != n_points) {
		throw std::invalid_argument("Morris scores and errors must match the trajectory points");
	}
	for(size_t i = 0; i < n_points; i++) {
		if(errors[i].empty() && !std::isfinite(scores[i])) {
			throw std::invalid_argument("Morris point has a non-finite score without an error");
		}
	}
	vector<MorrisEffect> effects;
	effects.reserve(trajectories.size() * n_params);
	for(size_t t = 0; t < trajectories.size(); t++) {
		const auto &trajectory = trajectories[t];
		for(size_t step = 0; step < n_params; step++) {
			const size_t parameter = trajectory.parameter_order[step];
			const size_t before = t * (n_params + 1) + step;
			const size_t after = before + 1;
			const double signed_step = trajectory.points[step + 1][parameter] - trajectory.points[step][parameter];
			MorrisEffect effect{t, step, parameter, signed_step,
				std::numeric_limits<double>::quiet_NaN(), ""};
			if(!errors[before].empty()) effect.error = "Before point: " + errors[before];
			if(!errors[after].empty()) {
				if(!effect.error.empty()) effect.error += "; ";
				effect.error += "After point: " + errors[after];
			}
			if(effect.error.empty()) {
				effect.value = (scores[after] - scores[before]) / signed_step;
				if(!std::isfinite(effect.value)) {
					effect.value = std::numeric_limits<double>::quiet_NaN();
					effect.error = "Morris effect is non-finite";
				}
			}
			effects.push_back(std::move(effect));
		}
	}
	return effects;
}

vector<MorrisSummary> Calibration::SummarizeMorrisEffects(const vector<MorrisEffect> &effects,
	size_t n_params) const {
	if(n_params == 0) throw std::invalid_argument("Morris summary requires at least one parameter");
	struct Accumulator {
		long double mean = 0.0;
		long double mean_absolute = 0.0;
		long double sum_squared = 0.0;
	};
	vector<MorrisSummary> summaries(n_params);
	vector<Accumulator> accumulators(n_params);
	for(const auto &effect : effects) {
		if(effect.parameter >= n_params) throw std::invalid_argument("Invalid parameter in Morris effect");
		MorrisSummary &summary = summaries[effect.parameter];
		if(!effect.error.empty()) {
			summary.invalid_effects++;
			continue;
		}
		if(!std::isfinite(effect.value)) throw std::invalid_argument("Non-finite Morris effect without an error");
		Accumulator &acc = accumulators[effect.parameter];
		const long double value = effect.value;
		summary.valid_effects++;
		const long double delta = value - acc.mean;
		acc.mean += delta / summary.valid_effects;
		acc.sum_squared += delta * (value - acc.mean);
		acc.mean_absolute += (std::fabs(value) - acc.mean_absolute) / summary.valid_effects;
	}
	for(size_t p = 0; p < n_params; p++) {
		MorrisSummary &summary = summaries[p];
		const Accumulator &acc = accumulators[p];
		if(summary.valid_effects > 0) {
			summary.mu = static_cast<double>(acc.mean);
			summary.mu_star = static_cast<double>(acc.mean_absolute);
			if(!std::isfinite(summary.mu) || !std::isfinite(summary.mu_star))
				throw std::overflow_error("Morris summary mean is non-finite");
		}
		if(summary.valid_effects > 1) {
			summary.sigma = static_cast<double>(std::sqrt(acc.sum_squared / (summary.valid_effects - 1)));
			if(!std::isfinite(summary.sigma)) throw std::overflow_error("Morris summary sigma is non-finite");
		}
	}
	return summaries;
}

MorrisResult Calibration::EvaluateMorrisDesign(const vector<Catchment*> &catchments,
	const vector<MorrisTrajectory> &trajectories) const {
	const size_t n_params = ValidateMorrisTrajectories(trajectories);
	vector<vector<double>> points;
	points.reserve(trajectories.size() * (n_params + 1));
	for(const auto &trajectory : trajectories) {
		points.insert(points.end(), trajectory.points.begin(), trajectory.points.end());
	}
	MorrisResult result;
	result.evaluations = EvaluateDesign(catchments, std::move(points), 0, nullptr, SamplingMethod::Morris);
	result.effects = CalculateMorrisEffects(trajectories, result.evaluations.scores, result.evaluations.errors);
	return result;
}
//------------------------------------------------------------------

//-------------------------------------------------------------------
void Calibration::FindBestParset(GlobalConfig *gconfig,Catchment **catchments, GlobalParam *best_param) {

	bool found_improvement = false; 
	double objective_value;

	this->best_objective = -1.0*std::numeric_limits<double>::max();

	// Find best parameterset
	for(size_t g = 0; g < gconfig->n_threads; g++) {
		// We must find the correct objective value
		size_t idx_best  = catchments[g]->index_best_paramset;
		size_t idx_objf  = catchments[g]->n_params - NR_OBJECTIVE_CRITERIA + gconfig->enum_objective_criteria;

		objective_value = catchments[g]->calib_results->data[idx_best][idx_objf];
		
		if(objective_value > best_objective) {
			found_improvement = true;
			best_objective = objective_value;
			best_thread_objective = g;
		}
	}
	

	if(found_improvement) {
		//printf("YES, we found improvement \n");
		//printf("best thread g=%lu\n", best_thread_objective );
		//printf("best_objective = %.4f \n", best_objective );
		size_t idx = catchments[best_thread_objective]->index_best_paramset;

		// Transfer parameters
		for(size_t  p = 0; p < catchments[best_thread_objective]->param->allparamlist.size(); p++) {
			best_param->allparamlist[p]->value = catchments[best_thread_objective]->calib_results->data[idx][p];
		}

	}	

};
//-------------------------------------------------------------------

//-------------------------------------------------------------------
size_t Calibration::CalCPosterior(GlobalConfig *gconfig,Catchment **catchments, GlobalParam *best_param) {
	const size_t n_params = catchments[0]->param->allparamlist.size();
	vector<vector<size_t>> counts;
	counts.reserve(n_params);
	for(size_t p = 0; p < n_params; p++) {
		counts.emplace_back(catchments[0]->param->allparamlist[p]->n_discrete_levels, 0);
	}

	size_t qualifying = 0;
	for(size_t g = 0; g < gconfig->n_threads; g++) {
		Catchment *cat = catchments[g];
		const size_t idx_obj = cat->n_params - NR_OBJECTIVE_CRITERIA + gconfig->enum_objective_criteria;
		const size_t station_offset = cat->param->paramlist.size();
		for(size_t row = 0; row < gconfig->n_parametersets_pr_catchment; row++) {
			const double score = cat->calib_results->data[row][idx_obj];
			if(!std::isfinite(score)) {
				fprintf(stderr, "WARNING: nonfinite calibration objective in thread %zu, sample %zu\n", g, row);
				continue;
			}
			if(score <= 0.2) continue;
			qualifying++;
			for(size_t p = 0; p < n_params; p++) {
				const double value = p < station_offset
					? cat->calib_results->data[row][p] : cat->idx_mtx->data[row][p];
				const size_t bin = best_param->allparamlist[p]->GetIndexOfProb(value);
				counts[p][bin]++;
			}
		}
	}

	for(size_t p = 0; p < n_params; p++) {
		for(size_t d = 0; d < counts[p].size(); d++) {
			const double prior = catchments[0]->param->allparamlist[p]->probability[d];
			double updated = prior;
			if(qualifying > 0) {
				const double frequency = double(counts[p][d]) / double(qualifying);
				updated = (1.0 - gconfig->bayesian_learning_rate) * prior
					+ gconfig->bayesian_learning_rate * frequency;
				if(!std::isfinite(updated) || updated <= 0.0) {
					fprintf(stderr, "ERROR: invalid updated probability for %s, bin %zu: %.17g\n",
						best_param->allparamlist[p]->name.c_str(), d, updated);
					exit(EXIT_FAILURE);
				}
				for(size_t g = 0; g < gconfig->n_threads; g++) {
					catchments[g]->param->allparamlist[p]->probability[d] = updated;
				}
			}
			best_param->allparamlist[p]->posterior[d] = updated;
		}
	}
	return qualifying;
}
//-------------------------------------------------------------------


