/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     GlobalConfig.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Reads, validates, and stores the global model configuration.

********************************************************************************/

#include "Drm.h"
#include <string>
#include <ctime>
#include <regex>
#include <cerrno>
#include <climits>
#include <limits>


GlobalConfig::GlobalConfig(){

    systemname         = STR_NOT_INITIALIZED;
    startdate          = STR_NOT_INITIALIZED;
    enddate            = STR_NOT_INITIALIZED;
	prcpdatafile       = STR_NOT_INITIALIZED;
	prcpstationfile    = STR_NOT_INITIALIZED;
	tmaxdatafile       = STR_NOT_INITIALIZED;
	tmaxstationfile    = STR_NOT_INITIALIZED;
	tmindatafile       = STR_NOT_INITIALIZED;
	tminstationfile    = STR_NOT_INITIALIZED;

    shortraddatafile     = STR_NOT_INITIALIZED;
    shortradstationfile  = STR_NOT_INITIALIZED;

    relhumdatafile       = STR_NOT_INITIALIZED;
    relhumstationfile    = STR_NOT_INITIALIZED;
    winddatafile         = STR_NOT_INITIALIZED;
    windstationfile      = STR_NOT_INITIALIZED;


	paramfile          = STR_NOT_INITIALIZED;
	statefile          = STR_NOT_INITIALIZED;
	outputdir          = STR_NOT_INITIALIZED;
	logfile            = STR_NOT_INITIALIZED;
    outputfilname      = STR_NOT_INITIALIZED;
    output_paramfile   = STR_NOT_INITIALIZED;
    modelnamesfile     = STR_NOT_INITIALIZED;

    use_radiation_data   = false;

    obs_swe_file       = STR_NOT_INITIALIZED;


    this->dt            = 0;

    this->multires_calibration = false;

    // Flag to indicate if we should use inverse distance weighting when interpolating climate data.
	this->use_invdist = true;   // To ensure backwards compatibility we set this to true as default.
	this->normalize_weights = false;

	this->smooth_soil         = 1;      // Default: continuous soil drainage (option 1). SMOOTH_SOIL 0 gives the original two-branch equations.
	this->smooth_eps          = 0.05;   // [mm] softplus width of the soil overflow
	this->smooth_etpot        = 0;
	this->smooth_etpot_width  = 0.1;
	this->smooth_lapse        = 0;
	this->smooth_lapse_width  = 0.01;
	this->smooth_caps         = 0;
	this->smooth_caps_n       = 10.0;
	this->smooth_pow_eps      = 0.0;
	this->branch_counters     = false;
	this->smooth_snow         = 0;
	this->smooth_snow_eps     = 0.1;
	this->smooth_snow_n       = 32.0;
	this->smooth_rainfrac     = 0;
	this->smooth_forcing       = 0;
	this->smooth_forcing_eps   = 0.001;
	this->smooth_forcing_width = 0.1;
	this->lapse_prcp_dry_off   = false;
	this->smooth_preset        = -1;
	this->check_objective_gradient = 0;
	this->check_parameter_gradient = 0.0;
	this->gradient_method = 0;
	this->lbfgs_memory = 8;
	this->lbfgs_gtol = 1e-6;

	startStateFilename = STR_NOT_INITIALIZED;
	existStartStateFile = false;

	endStateFilename  = STR_NOT_INITIALIZED;
	existEndStateFile = false;

    this->n_parametersets_pr_catchment = 0;
    this->stps = 0;
    this->n_closest_stations_prcp = 0;
    this->n_closest_stations_airt = 0;

	this->n_total_shortrad_metstations = 0;
    this->n_total_rh_metstations = 0;
    this->n_total_wind_metstations = 0;

	// Default is not to use elevation zones 
    this->n_elevation_zones = 0; // If this is above 0 we group gridcells based on elevation. 
    // For large catchments with hundreds of cells, the calibration is extremely slow. 
    // We can use elevation zones to group gridcells based on elevation.
    // The calibration will then go fast.

    // Default is to not use routing at all.
	this->simple_routing = false;  // Use one linear reservoir on the Qtot 
	this->flownet_routing = false;  // Use a flownetwork to rout the water from gridcell to gridcell. 
    this->flownetfile = STR_NOT_INITIALIZED;

    this->bayesian_epochs  = 0;
    this->bayesian_learning_rate = 0.01;
    this->gradient_epochs  = 0;
    this->n_threads        = 0;
    this->n_gridcells      = 0;
    this->dimx_debug       = false; 
    this->mode_calibration = false;
	this->mode_simulation  = false;
    this->mode_smooth_simulation = false;
    this->mode_regioncal   = false;
    this->mode_ungauged    = false;
    this->mode_test_snow2l = false;
    
	this->lhs_samples = 0;
	this->lhs_seed = 0;
	this->use_lhs_clock_seed = true;
	this->sobol_samples = 0;
	this->sobol_seed = 0;
	this->morris_trajectories = 0;
	this->morris_levels = 4;
	this->morris_seed = 0;
	this->de_population_size = 2000;
	this->de_generations = 0;
	this->de_mutation_factor = 0.5;
	this->de_crossover_rate = 0.9;
	this->de_seed = 42;


    this->verbose          = false;
    this->low_memory_usage = false;
    this->calc_objective_functions = false; 

};              // Default constructor

GlobalConfig::~GlobalConfig(){};            // Default destructor
///////////////////////////////////////////////////////////////////////////
string GlobalConfig::GetStringMode() {

    if(mode_calibration) return "CALIBRATION";
    if(mode_simulation) return "SIMULATION";
    if(mode_regioncal) return "REGIONCAL";
    if(mode_ungauged) return "UNGAUGED";
    return "ERROR NO MODE SET";
};
///////////////////////////////////////////////////////////////////////////


void GlobalConfig::ValidateStateFileTime() {
    if(dt == 0 || dt > static_cast<size_t>(std::numeric_limits<long long>::max()) || dt % 3600 != 0)
        throw std::runtime_error("state files require DT to be a positive whole number of hours");
    if(startxtime.getEpoch() % 3600 != 0)
        throw std::runtime_error("state files require STARTDATE to be aligned to a whole hour");
}

// Check if key variables have been set.
void GlobalConfig::DiagnoseConfigFile() {

    // One of these must be true
    if(mode_calibration || mode_simulation || mode_regioncal || mode_ungauged || mode_smooth_simulation) {
        string str_mode = GetStringMode();
    } else {
		printf("Mode was not set. Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }     

    if (startdate.compare(STR_NOT_INITIALIZED) == 0) {
        printf("startdate was not set. Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }

    if (enddate.compare(STR_NOT_INITIALIZED) == 0) {
        printf("enddate was not set. Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }

    if (dt == 0) {
        printf("DT was not set. Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }

    if (outputdir.compare(STR_NOT_INITIALIZED) == 0) {
        printf("outputdir was not set. Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }

	if(n_threads > MAX_NR_THREADS) {
        printf("Error: n_threads = %lu   is larger than MAX_NR_THREADS = %d. Please revisit the globalconfig file \n", 
			n_threads, MAX_NR_THREADS);
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
	}

	if( n_closest_stations_prcp < 1) {
        printf("n_closest_stations_prcp < 1  Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }


	if( n_closest_stations_airt < 1) {
        printf("n_closest_stations_airt < 1  Please visit your global config file \n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
    }

    /*
    IMPLEMENT THESE LATER 
	size_t n_gridcells; 
	size_t n_threads; // N_THREADS 5
	size_t n_parametersets_pr_catchment; // N_PARAMETERSETS_PR_CATCHMENT 100
	size_t n_models;  // Number of models in the 
	
	vector<string> vec_modelnames;

	size_t n_closest_stations_prcp;
	size_t n_closest_stations_airt; 
	size_t param_n_discrete_levels;  // We subdivide the  PARAM_N_DISCRETE_LEVELS 5
	size_t bayesian_epochs;  // BAYESIAN_EPOCHS 3
	size_t gradient_epochs;  // GRADIENT_EPOCHS 5
	bool dimx_debug; // DIMX_DEBUG 1
	string gridcellfile;
	string prcpdatafile;
	string prcpstationfile;
	string airtdatafile;
	string airtstationfile;
	string tmaxdatafile;
	string tmaxstationfile;
	string tmindatafile;
	string tminstationfile;
	string obs_runoff_filename;
	string str_startdate_calibration;  // STARTDATE_CALIBRATION 20120101
	string str_enddate_calibration;    // ENDDATE_CALIBRATION 20200831
	string str_startdate_validation;  // STARTDATE_VALIDATION 20120101 - essentially same as testing in ML terms. 
	string str_enddate_validation;    // ENDDATE_CALIBRATION 20200831
	string paramfile;     // File with energy equivalents and ID to catchment file
	string output_paramfile; 
	string minmaxfile;
	string statefile;
	string logfile;
	string outputfilname; 
	// Choise of objective functions
	// PEARSON, NSE, KGE, PEARSON_Q50, NSE_Q50, KGE_Q50
	string str_objective_criteria; // OJECTIVE_CRITERIA KGE
	enum ENUM_OBJECTIVE_CRITERIA enum_objective_criteria;
    */

}
///////////////////////////////////////////////////////////////////////////
// Read the global config file
//------------------------------------------------------------------
// Presets for the smoothing options. 0 = original equations, 1 = recommended smoothing set.
// The preset is applied before the other keys are read, so explicit keys in the config file always win.
void GlobalConfig::ApplySmoothPreset(int preset) {
    this->smooth_preset = preset;
    if(preset == 0) {
        smooth_soil = 0;   smooth_eps = 0.05;
        smooth_etpot = 0;  smooth_etpot_width = 0.1;
        smooth_lapse = 0;  smooth_lapse_width = 0.01;
        smooth_caps = 0;   smooth_caps_n = 10.0;
        smooth_pow_eps = 0.0;
        smooth_snow = 0;   smooth_snow_eps = 0.1;  smooth_snow_n = 32.0;
        smooth_rainfrac = 0;
        smooth_forcing = 0; smooth_forcing_eps = 0.001; smooth_forcing_width = 0.1;
    } else if(preset == 1) {
        smooth_soil = 1;   smooth_eps = 0.05;
        smooth_etpot = 1;  smooth_etpot_width = 0.1;
        smooth_lapse = 1;  smooth_lapse_width = 0.01;
        smooth_caps = 1;   smooth_caps_n = 100.0;
        smooth_pow_eps = 1e-6;
        smooth_snow = 1;   smooth_snow_eps = 0.03; smooth_snow_n = 100.0;
        smooth_rainfrac = 1;
        smooth_forcing = 1; smooth_forcing_eps = 0.001; smooth_forcing_width = 0.05;
    } else {
        printf("ERROR: SMOOTH_PRESET must be 0 or 1, got %d\n", preset);
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }
}
//------------------------------------------------------------------

//------------------------------------------------------------------
string GlobalConfig::ModelSettingsSummary() const {
    std::ostringstream s;
    s << "SMOOTH_PRESET=" << (smooth_preset < 0 ? string("none") : std::to_string(smooth_preset))
      << " SMOOTH_SOIL=" << smooth_soil << " SMOOTH_EPS=" << smooth_eps
      << " SMOOTH_ETPOT=" << smooth_etpot << " SMOOTH_ETPOT_WIDTH=" << smooth_etpot_width
      << " SMOOTH_LAPSE=" << smooth_lapse << " SMOOTH_LAPSE_WIDTH=" << smooth_lapse_width
      << " SMOOTH_CAPS=" << smooth_caps << " SMOOTH_CAPS_N=" << smooth_caps_n
      << " SMOOTH_POW_EPS=" << smooth_pow_eps
      << " SMOOTH_SNOW=" << smooth_snow << " SMOOTH_SNOW_EPS=" << smooth_snow_eps << " SMOOTH_SNOW_N=" << smooth_snow_n
      << " SMOOTH_RAINFRAC=" << smooth_rainfrac
      << " SMOOTH_FORCING=" << smooth_forcing << " SMOOTH_FORCING_EPS=" << smooth_forcing_eps << " SMOOTH_FORCING_WIDTH=" << smooth_forcing_width
      << " LAPSE_PRCP_DRY_OFF=" << (lapse_prcp_dry_off ? 1 : 0)
      << " USE_INVDIST=" << (use_invdist ? 1 : 0)
      << " SIMPLE_ROUTING=" << (simple_routing ? 1 : 0);
    return s.str();
}
//------------------------------------------------------------------

//------------------------------------------------------------------
namespace {
enum class SettingKind { text, count, integer, real, boolean };
enum class BooleanPolicy { assign, enable, disable };

struct Setting {
    SettingKind kind;
    bool ad = false;
    string GlobalConfig::*text = nullptr;
    size_t GlobalConfig::*count = nullptr;
    int GlobalConfig::*integer = nullptr;
    double GlobalConfig::*real = nullptr;
    bool GlobalConfig::*boolean = nullptr;
    int min_int = INT_MIN;
    int max_int = INT_MAX;
    BooleanPolicy bool_policy = BooleanPolicy::assign;
};

Setting Text(string GlobalConfig::*member) {
    Setting s{SettingKind::text}; s.text = member; return s;
}
Setting Count(size_t GlobalConfig::*member, bool ad = false) {
    Setting s{SettingKind::count}; s.count = member; s.ad = ad; return s;
}
Setting Integer(int GlobalConfig::*member, int min, int max) {
    Setting s{SettingKind::integer}; s.integer = member; s.ad = true;
    s.min_int = min; s.max_int = max; return s;
}
Setting Real(double GlobalConfig::*member, bool ad = true) {
    Setting s{SettingKind::real}; s.real = member; s.ad = ad; return s;
}
Setting Boolean(bool GlobalConfig::*member, BooleanPolicy policy = BooleanPolicy::assign, bool ad = false) {
    Setting s{SettingKind::boolean}; s.boolean = member; s.bool_policy = policy; s.ad = ad; return s;
}

const std::map<string, Setting> &Settings() {
    using G = GlobalConfig;
    static const std::map<string, Setting> settings = {
        {"AD_CONFIG_FILE", Text(&G::ad_config_file)},
        {"SYSTEMNAME", Text(&G::systemname)},
        {"MULTIRES_CELLFOLDER", Text(&G::multires_cellfolder)},
        {"MODELNAMESFILE", Text(&G::modelnamesfile)},
        {"MODELDIR", Text(&G::modeldir)},
        {"CATCHMENT_DIRECTORY", Text(&G::catchment_directory)},
        {"CLIMATEDATA_DIRECTORY", Text(&G::climatedata_directory)},
        {"OUTPUTFILENAME", Text(&G::outputfilname)},
        {"OUTPUT_PARAMETERFILE", Text(&G::output_paramfile)},
        {"OUTPUT_PARAMFILE", Text(&G::output_paramfile)},
        {"GRIDCELLFILE", Text(&G::gridcellfile)},
        {"OBS_SWE_FILE", Text(&G::obs_swe_file)},
        {"OBS_RUNOFF_FILENAME", Text(&G::obs_runoff_filename)},
        {"PRCPDATAFILE", Text(&G::prcpdatafile)},
        {"PRCPSTATIONFILE", Text(&G::prcpstationfile)},
        {"AIRTDATAFILE", Text(&G::airtdatafile)},
        {"AIRTSTATIONFILE", Text(&G::airtstationfile)},
        {"WINDDATAFILE", Text(&G::winddatafile)},
        {"WINDSTATIONFILE", Text(&G::windstationfile)},
        {"RELHUMDATAFILE", Text(&G::relhumdatafile)},
        {"RELHUMSTATIONFILE", Text(&G::relhumstationfile)},
        {"SHORTRADDATAFILE", Text(&G::shortraddatafile)},
        {"SHORTRADSTATIONFILE", Text(&G::shortradstationfile)},
        {"TMAXDATAFILE", Text(&G::tmaxdatafile)},
        {"TMAXSTATIONFILE", Text(&G::tmaxstationfile)},
        {"TMINDATAFILE", Text(&G::tmindatafile)},
        {"TMINSTATIONFILE", Text(&G::tminstationfile)},
        {"PARAMFILE", Text(&G::paramfile)},
        {"STATEFILE", Text(&G::statefile)},
        {"OUTPUTDIR", Text(&G::outputdir)},
        {"LOGFILE", Text(&G::logfile)},
        {"FLOWNET_FILE", Text(&G::flownetfile)},
        {"N_CLOSEST_STATIONS_PRCP", Count(&G::n_closest_stations_prcp)},
        {"N_CLOSEST_STATIONS_AIRT", Count(&G::n_closest_stations_airt)},
        {"N_THREADS", Count(&G::n_threads)},
        {"BAYESIAN_EPOCHS", Count(&G::bayesian_epochs)},
        {"BAYESIAN_LEARNING_RATE", Real(&G::bayesian_learning_rate, false)},
        {"GRADIENT_EPOCHS", Count(&G::gradient_epochs)},
        {"N_PARAMETERSETS_PR_CATCHMENT", Count(&G::n_parametersets_pr_catchment)},
        {"PARAM_N_DISCRETE_LEVELS", Count(&G::param_n_discrete_levels)},
        {"DT", Count(&G::dt)},
        {"N_ELEVATION_ZONES", Count(&G::n_elevation_zones)},
        {"MULTIRES_CALIBRATION", Boolean(&G::multires_calibration)},
        {"CALC_OBJECTIVE_FUNCTIONS", Boolean(&G::calc_objective_functions)},
        {"BRANCH_COUNTERS", Boolean(&G::branch_counters)},
        {"MODE_CALIBRATE", Boolean(&G::mode_calibration, BooleanPolicy::enable)},
        {"MODE_SIMULATE", Boolean(&G::mode_simulation, BooleanPolicy::enable)},
        {"MODE_SMOOTH_SIMULATION", Boolean(&G::mode_smooth_simulation, BooleanPolicy::enable)},
        {"MODE_REGIONCAL", Boolean(&G::mode_regioncal, BooleanPolicy::enable)},

        // Whether to use Latin Hypercube Sampling (LHS)
        {"LHS_SAMPLES", Count(&G::lhs_samples)},
        {"LHS_SEED", Count(&G::lhs_seed)},
        {"SOBOL_SAMPLES", Count(&G::sobol_samples)},
        {"SOBOL_SEED", Count(&G::sobol_seed)},
        {"MORRIS_TRAJECTORIES", Count(&G::morris_trajectories)},
        {"MORRIS_LEVELS", Count(&G::morris_levels)},
        {"MORRIS_SEED", Count(&G::morris_seed)},
        {"DE_POPULATION_SIZE", Count(&G::de_population_size)},
        {"DE_GENERATIONS", Count(&G::de_generations)},
        {"DE_MUTATION_FACTOR", Real(&G::de_mutation_factor, false)},
        {"DE_CROSSOVER_RATE", Real(&G::de_crossover_rate, false)},
        {"DE_SEED", Count(&G::de_seed)},

        {"MODE_UNGAUGED", Boolean(&G::mode_ungauged, BooleanPolicy::enable)},
        {"VERBOSE", Boolean(&G::verbose, BooleanPolicy::enable)},
        {"LOW_MEMORY_USAGE", Boolean(&G::low_memory_usage, BooleanPolicy::enable)},
        {"DIMX_DEBUG", Boolean(&G::dimx_debug, BooleanPolicy::enable)},
        {"SIMPLE_ROUTING", Boolean(&G::simple_routing, BooleanPolicy::enable)},
        {"FLOWNET_ROUTING", Boolean(&G::flownet_routing, BooleanPolicy::enable)},
        {"TEST_SNOW2L", Boolean(&G::mode_test_snow2l, BooleanPolicy::enable)},
        {"NORMALIZE_WEIGHTS", Boolean(&G::normalize_weights, BooleanPolicy::enable)},
        {"USE_INVDIST", Boolean(&G::use_invdist, BooleanPolicy::disable)},
        {"SMOOTH_PRESET", Integer(nullptr, -1, 1)},
        {"SMOOTH_SOIL", Integer(&G::smooth_soil, 0, 2)},
        {"SMOOTH_ETPOT", Integer(&G::smooth_etpot, 0, 2)},
        {"SMOOTH_LAPSE", Integer(&G::smooth_lapse, 0, 1)},
        {"SMOOTH_CAPS", Integer(&G::smooth_caps, 0, 1)},
        {"SMOOTH_SNOW", Integer(&G::smooth_snow, 0, 1)},
        {"SMOOTH_RAINFRAC", Integer(&G::smooth_rainfrac, 0, 1)},
        {"SMOOTH_FORCING", Integer(&G::smooth_forcing, 0, 1)},
        {"GRADIENT_METHOD", Integer(&G::gradient_method, 0, 1)},
        {"SMOOTH_EPS", Real(&G::smooth_eps)},
        {"SMOOTH_ETPOT_WIDTH", Real(&G::smooth_etpot_width)},
        {"SMOOTH_LAPSE_WIDTH", Real(&G::smooth_lapse_width)},
        {"SMOOTH_CAPS_N", Real(&G::smooth_caps_n)},
        {"SMOOTH_POW_EPS", Real(&G::smooth_pow_eps)},
        {"SMOOTH_SNOW_EPS", Real(&G::smooth_snow_eps)},
        {"SMOOTH_SNOW_N", Real(&G::smooth_snow_n)},
        {"SMOOTH_FORCING_EPS", Real(&G::smooth_forcing_eps)},
        {"SMOOTH_FORCING_WIDTH", Real(&G::smooth_forcing_width)},
        {"CHECK_PARAMETER_GRADIENT", Real(&G::check_parameter_gradient)},
        {"LBFGS_GTOL", Real(&G::lbfgs_gtol)},
        {"LAPSE_PRCP_DRY_OFF", Boolean(&G::lapse_prcp_dry_off, BooleanPolicy::assign, true)},
        {"CHECK_OBJECTIVE_GRADIENT", Count(&G::check_objective_gradient, true)},
        {"LBFGS_MEMORY", Count(&G::lbfgs_memory, true)}
    };
    return settings;
}

[[noreturn]] void ConfigError(const string &file, size_t line, const string &key,
                              const string &value, const char *reason) {
    fprintf(stderr, "ERROR: %s:%zu: %s '%s': %s\n",
            file.c_str(), line, key.c_str(), value.c_str(), reason);
    exit(EXIT_FAILURE);
}

void ApplySetting(GlobalConfig *config, const Setting &s, const string &key,
                  const string &value, const string &file, size_t line) {
    char *end = nullptr;
    errno = 0;
    switch (s.kind) {
    case SettingKind::text:
        if (config) config->*(s.text) = value;
        return;
    case SettingKind::count: {
        if (value.empty() || value[0] == '-')
            ConfigError(file, line, key, value, "expected a non-negative integer");
        unsigned long long parsed = strtoull(value.c_str(), &end, 10);
        if (errno == ERANGE || end == value.c_str() || *end != '\0' ||
            parsed > std::numeric_limits<size_t>::max())
            ConfigError(file, line, key, value, "expected a non-negative integer in range");
        if (key == "DT" && (parsed == 0 || parsed > static_cast<unsigned long long>(LLONG_MAX)))
            ConfigError(file, line, key, value, "expected a positive timestep in range");
        if (key == "DE_POPULATION_SIZE" && parsed < 4)
            ConfigError(file, line, key, value, "expected a population of at least 4");
        if (config) config->*(s.count) = key == "LBFGS_MEMORY"
            ? std::max<size_t>(1, static_cast<size_t>(parsed)) : static_cast<size_t>(parsed);
        return;
    }
    case SettingKind::integer:
    case SettingKind::boolean: {
        long parsed = strtol(value.c_str(), &end, 10);
        if (errno == ERANGE || end == value.c_str() || *end != '\0' ||
            parsed < (s.kind == SettingKind::boolean ? 0 : s.min_int) ||
            parsed > (s.kind == SettingKind::boolean ? 1 : s.max_int))
            ConfigError(file, line, key, value, s.kind == SettingKind::boolean
                        ? "expected 0 or 1" : "integer outside the allowed range");
        if (config && s.kind == SettingKind::integer && s.integer)
            config->*(s.integer) = static_cast<int>(parsed);
        if (config && s.kind == SettingKind::boolean &&
            (s.bool_policy == BooleanPolicy::assign ||
             (s.bool_policy == BooleanPolicy::enable && parsed == 1) ||
             (s.bool_policy == BooleanPolicy::disable && parsed == 0)))
            config->*(s.boolean) = parsed == 1;
        return;
    }
    case SettingKind::real: {
        double parsed = strtod(value.c_str(), &end);
        if (errno == ERANGE || end == value.c_str() || *end != '\0' || !std::isfinite(parsed))
            ConfigError(file, line, key, value, "expected a finite number in range");
        if (key == "BAYESIAN_LEARNING_RATE" && (parsed < 0.0 || parsed >= 1.0))
            ConfigError(file, line, key, value, "expected a number in [0, 1)");
        if (key == "DE_MUTATION_FACTOR" && (parsed <= 0.0 || parsed > 2.0))
            ConfigError(file, line, key, value, "expected a number in (0, 2]");
        if (key == "DE_CROSSOVER_RATE" && (parsed < 0.0 || parsed > 1.0))
            ConfigError(file, line, key, value, "expected a number in [0, 1]");
        if (config) config->*(s.real) = parsed;
        return;
    }
    }
}
} // namespace

bool GlobalConfig::IsAdKey(const string &keyword) {
    auto it = Settings().find(keyword);
    return it != Settings().end() && it->second.ad;
}

bool GlobalConfig::SetAdKey(const string &keyword, const string &value,
                            const string &filename, size_t line) {
    auto it = Settings().find(keyword);
    if (it == Settings().end() || !it->second.ad) return false;
    ApplySetting(this, it->second, keyword, value, filename.empty() ? globalfile : filename, line);
    return true;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
// Reads the explicit keys of the AD config file. The format is the same as in the config file: one keyword and one
// value per line, lines starting with # are comments. Only AD keys are allowed. The presets are applied by the caller.
void GlobalConfig::ReadAdConfigFile(const string &filename) {

    ifstream f(filename.c_str());
    if(!f.is_open()) {
        printf("ERROR: The AD config file %s could not be found/opened (AD_CONFIG_FILE in %s).\n", filename.c_str(), globalfile.c_str());
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    string line;
    size_t n_lines = 0;
    while(getline(f, line)) {
        n_lines++;
        if(line.empty() || line[0] == '#' || !containsAlphabeticChar(line)) continue;

        std::istringstream ss(line);
        vector<string> tok;
        string t;
        while(ss >> t) tok.push_back(t);
        if(tok.size() != 2) {
            printf("ERROR: In the AD config file: %s   line: %lu \n", filename.c_str(), n_lines);
            printf("Each line must contain exactly two elements: A keyword and a value (comments go on their own line, starting with #). \n");
            printf("The line was: %s \n", line.c_str());
            printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
        }
        if(!IsAdKey(tok[0])) {
            printf("ERROR: Keyword :%s: is not allowed in the AD config file %s   line: %lu \n", tok[0].c_str(), filename.c_str(), n_lines);
            printf("This file only takes the SMOOTH_*, LAPSE_PRCP_DRY_OFF and CHECK_* keys. Other settings belong in the config file.\n");
            printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
        }
        SetAdKey(tok[0], tok[1], filename, n_lines);
        if(tok[0] != "SMOOTH_PRESET") ad_keys_set.insert(tok[0]);
    }
    if (f.bad()) {
        fprintf(stderr, "ERROR: Failed to read AD config file %s\n", filename.c_str());
        exit(EXIT_FAILURE);
    }
}
//------------------------------------------------------------------

//------------------------------------------------------------------
void GlobalConfig::PrintModelSettings() const {

    printf("# AD config file: %s\n", ad_config_file.empty() ? "none" : ad_config_file.c_str());
    printf("# Model settings: %s\n", ModelSettingsSummary().c_str());

    if(smooth_preset < 0 && smooth_soil == 1) {
        printf("# NOTE: no SMOOTH_PRESET in the config file. The default soil smoothing (SMOOTH_SOIL 1) is active. Use SMOOTH_PRESET 0 for the original equations.\n");
    }

}
//------------------------------------------------------------------

// Returns the first value of each wanted keyword in a file (lines starting with # are comments). Missing file = nothing found.
static std::map<string, string> ScanFirstValues(const string &filename, const std::set<string> &wanted) {
    std::map<string, string> found;
    ifstream f(filename.c_str());
    string line;
    size_t line_number = 0;
    while(f.is_open() && getline(f, line)) {
        ++line_number;
        if(line.length() > 0 && line[0] != '#') {
            std::istringstream ss(line);
            string k, v;
            if((ss >> k >> v) && wanted.count(k) > 0 && found.count(k) == 0) {
                ApplySetting(nullptr, Settings().at(k), k, v, filename, line_number);
                found[k] = v;
            }
        }
    }
    return found;
}
//------------------------------------------------------------------

int GlobalConfig::readGlobalFile() {
    cout << "Reading the file " << globalfile << "\n";
    ifstream myfile(globalfile.c_str());
    if (!myfile.is_open()) {
        fprintf(stderr, "ERROR: The file %s could not be found/opened.\n", globalfile.c_str());
        exit(EXIT_FAILURE);
    }

    static const std::map<string, string GlobalConfig::*> dates = {
        {"STARTDATE", &GlobalConfig::startdate},
        {"ENDDATE", &GlobalConfig::enddate},
        {"STARTDATE_CALIBRATION", &GlobalConfig::str_startdate_calibration},
        {"ENDDATE_CALIBRATION", &GlobalConfig::str_enddate_calibration},
        {"STARTDATE_VALIDATION", &GlobalConfig::str_startdate_validation},
        {"ENDDATE_VALIDATION", &GlobalConfig::str_enddate_validation}
    };
    static const std::regex date_format(
        R"((\d{8}|\d{10}|\d{4}-\d{2}-\d{2}(-\d{2})?))");

    string line;
    size_t line_number = 0;
    Line line_obj;
    while (getline(myfile, line)) {
        ++line_number;
        if (!containsAlphabeticChar(line) || line[0] == '#') continue;

        string remaining = line;
        if (line_obj.calcNrCols(&remaining) != 2) {
            fprintf(stderr, "ERROR: %s:%zu: expected exactly a keyword and value: %s\n",
                    globalfile.c_str(), line_number, line.c_str());
            exit(EXIT_FAILURE);
        }
        remaining = line;
        string keyword = line_obj.extractNextElementFromLine(&remaining);
        string value = line_obj.extractNextElementFromLine(&remaining);

        auto setting = Settings().find(keyword);
        if (setting != Settings().end()) {
            if (setting->second.ad) {
                ApplySetting(nullptr, setting->second, keyword, value, globalfile, line_number);
                main_ad_settings.emplace_back(keyword, value);
            } else {
                ApplySetting(this, setting->second, keyword, value, globalfile, line_number);
                if (keyword == "LHS_SEED") use_lhs_clock_seed = false;
            }
            continue;
        }

        auto date = dates.find(keyword);
        if (date != dates.end()) {
            Xtime temporary;
            Xtime *time = keyword == "STARTDATE" ? &startxtime :
                          keyword == "ENDDATE" ? &endxtime : &temporary;
            if (!std::regex_match(value, date_format) || !time->setDate(value))
                ConfigError(globalfile, line_number, keyword, value, "invalid date");
            this->*(date->second) = value;
        } else if (keyword == "STARTSTATEFILE") {
            startStateFilename = value;
            existStartStateFile = true;
        } else if (keyword == "ENDSTATEFILE") {
            endStateFilename = value;
            existEndStateFile = true;
        } else if (keyword == "OJECTIVE_CRITERIA") {
            str_objective_criteria = value;
            enum_objective_criteria = String2Enum(value, globalfile, line_number);
        } else {
            ConfigError(globalfile, line_number, keyword, value, "unknown keyword");
        }
    }
    if (myfile.bad()) {
        fprintf(stderr, "ERROR: Failed to read configuration file %s\n", globalfile.c_str());
        exit(EXIT_FAILURE);
    }
    return 0;
}

///////////////////////////////////////////////////////////////////////////
void GlobalConfig::AddDirectories2Filenames() {

    this->airtdatafile        = this->climatedata_directory + this->airtdatafile;
    this->airtstationfile     = this->climatedata_directory + this->airtstationfile;
    this->prcpdatafile        = this->climatedata_directory + this->prcpdatafile;
    this->prcpstationfile     = this->climatedata_directory + this->prcpstationfile;
    if (!winddatafile.empty()) winddatafile = climatedata_directory + winddatafile;
    if (!windstationfile.empty()) windstationfile = climatedata_directory + windstationfile;
    if (!relhumdatafile.empty()) relhumdatafile = climatedata_directory + relhumdatafile;
    if (!relhumstationfile.empty()) relhumstationfile = climatedata_directory + relhumstationfile;
    if (!shortraddatafile.empty() && shortraddatafile != STR_NOT_INITIALIZED) shortraddatafile = climatedata_directory + shortraddatafile;
    if (!shortradstationfile.empty() && shortradstationfile != STR_NOT_INITIALIZED) shortradstationfile = climatedata_directory + shortradstationfile;
    this->paramfile           = this->catchment_directory   + this->paramfile;
    this->globalfile          = this->catchment_directory   + this->globalfile;
    this->gridcellfile        = this->catchment_directory   + this->gridcellfile;
    this->obs_runoff_filename = this->catchment_directory   + this->obs_runoff_filename;
    if (this->obs_swe_file != STR_NOT_INITIALIZED) {
        this->obs_swe_file    = this->catchment_directory   + this->obs_swe_file;
    }
    
    if(existStartStateFile) {
        this->startStateFilename = this->catchment_directory + this->startStateFilename;
	}

    if(existEndStateFile) {
        this->endStateFilename   = this->outputdir + this->endStateFilename;
    }

    this->outputfilname = this->outputdir + this->outputfilname;

}
///////////////////////////////////////////////////////////////////////////
void GlobalConfig::DiagnoseMetDataFiles() {

    // Now we must find out how many stations in the datafiles and stationfiles. 
	n_total_prcp_metstations = calcNrStats(prcpdatafile.c_str());

	size_t stats_prcp = checkStationFiles(prcpstationfile.c_str());


	if(n_total_prcp_metstations != stats_prcp ) {
		printf("Nr of stations in station and datafile is not the same for PRCP\n");
		printf("n_total_prcp_metstations = %lu\n", n_total_prcp_metstations);
		printf("Prcp stations in stationfile = %lu\n", stats_prcp);
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	 }

    this->n_total_airt_metstations = calcNrStats(airtdatafile.c_str());
	size_t stats_tavg = checkStationFiles(airtstationfile.c_str()); 

    
	if(n_total_airt_metstations != stats_tavg) {
		printf("Nr of stations in station and datafile is not the same for TAVG\n");
        printf("Stationfile:  %s\n", airtstationfile.c_str() );
        printf("Datafile:  %s\n", airtdatafile.c_str());

		printf("n_total_airt_metstations = %lu\n", n_total_airt_metstations);
		printf("TAVG stations in stationfile = %lu\n", stats_tavg);
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}


    // Radiation is optional, but the data file and the station file must come as a pair.
    const bool has_shortrad_data    = !shortraddatafile.empty()    && shortraddatafile    != STR_NOT_INITIALIZED;
    const bool has_shortrad_station = !shortradstationfile.empty() && shortradstationfile != STR_NOT_INITIALIZED;
    if(has_shortrad_data != has_shortrad_station) {
        fprintf(stderr, "ERROR: SHORTRADDATAFILE and SHORTRADSTATIONFILE must both be set, or both be left out\n");
        exit(EXIT_FAILURE);
    }

    if(has_shortrad_data && has_shortrad_station) {
        this->use_radiation_data = true;
        this->n_total_shortrad_metstations = calcNrStats(shortraddatafile.c_str());
	    size_t stats_shortrad = checkStationFiles(shortradstationfile.c_str()); 

	    if(this->n_total_shortrad_metstations == 0) {
		    fprintf(stderr, "ERROR: the short radiation datafile %s has no stations\n", shortraddatafile.c_str());
		    exit(EXIT_FAILURE);
	    }

	    if(this->n_total_shortrad_metstations != stats_shortrad) {
		    printf("Nr of stations in station and datafile is not the same for SHORT RADIATION\n");
		    printf("n_shortrad_metstations = %lu\n", this->n_total_shortrad_metstations);
		    printf("Short radiation stations in stationfile = %lu\n", stats_shortrad);
		    printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		    exit(EXIT_FAILURE);
	    }

        printf("RADIATION IS USED \n");
        cout << "Short radiation datafile: " << this->shortraddatafile << endl;
        cout << "Short radiation stationfile: " << this->shortradstationfile << endl;
        cout << "number of radiation stations " << this->n_total_shortrad_metstations << endl;

    }

    if(mode_test_snow2l) {
	    n_total_shortrad_metstations = calcNrStats(shortraddatafile.c_str());
	    n_total_rh_metstations = calcNrStats(relhumdatafile.c_str());
	    n_total_wind_metstations = calcNrStats(winddatafile.c_str());
    }


    // We also find n gridcells
    findNrGridcells();

}
size_t GlobalConfig::calcNrStps() {
    if (dt == 0 || dt > static_cast<unsigned long long>(LLONG_MAX)) {
        fprintf(stderr, "ERROR: DT must be greater than zero and in range in %s\n", globalfile.c_str());
        exit(EXIT_FAILURE);
    }
    if (startdate == STR_NOT_INITIALIZED || enddate == STR_NOT_INITIALIZED) {
        fprintf(stderr, "ERROR: STARTDATE and ENDDATE must be set in %s\n", globalfile.c_str());
        exit(EXIT_FAILURE);
    }
    const std::time_t start_epoch = startxtime.getEpoch();
    const std::time_t end_epoch = endxtime.getEpoch();
    const long long seconds = static_cast<long long>(end_epoch) - static_cast<long long>(start_epoch);


    if (seconds < 0) {
        printf("ENDDATE is earlier than STARTDATE in global config file\n");
        printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    stps = static_cast<size_t>(seconds / static_cast<long long>(dt));

	
	// Diff between start and stop date will give one step to little.
	// If we run the model for 1 and 2 jan. We need to allocate two steps, and not one.
	stps += 1;

	if(stps < 1 || stps > MAX_STPS) { 
		printf("ERROR something wrong with number of timesteps stps= %lu\n", stps);
		printf("stps > MAX_STPS(%d)\n", MAX_STPS);
		printf("Start date %d %d %d %d\n", 
			startxtime.getYear(), startxtime.getMonth(), startxtime.getDay(), startxtime.getHour()  );

		printf("End date %d %d %d %d\n", 
			endxtime.getYear(), endxtime.getMonth(), endxtime.getDay(), endxtime.getHour()  );

		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    return stps;
}
///////////////////////////////////////////////////////////////////////////
size_t GlobalConfig::findNrGridcells() {

    ifstream myfile;
    string line;
    size_t n = 0;

	myfile.open(gridcellfile.c_str());

	if (!myfile.is_open()) 	{
		cout << "The file " << gridcellfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    getline(myfile, line);
    // x y z area forestfr reservoirfr lakefr glacierfr catchment_id aspect slope
    // 402794.79 6539582.40 1086.40 1000566.00 0.0000 0.0000 0.0000 0.0000 1028 44.07 13.05
    // 402644.59 6539067.72 1067.81 1000566.00 0.0000 0.0000 0.0201 0.0000 1028 150.72 12.50
    // 402477.48 6538264.13 1114.71 1000566.00 0.0000 0.0000 0.0000 0.0000 1028 144.56 9.49
    while(!myfile.eof()){
        getline(myfile, line);
        // cout << line << endl;
        // Line is not empty and doesn't start with # (hash/pound sign)
        if( line.length()  > 0 && ( line[0] != '#') ) {
			n++;
        }
    }
    // printf("We found %lu nr of lines in gridcellfile\n", n);

    this->n_gridcells = n;
    return n;
};
///////////////////////////////////////////////////////////////////////////
size_t GlobalConfig::readModelNamesFile() {
    ifstream myfile;
    string line;
    string keyword;
    Line line_obj;
    size_t n = 0;
	myfile.open(modelnamesfile.c_str());
	if (!myfile.is_open()) 	{
		cout << "The file " << modelnamesfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
    while(!myfile.eof()){
        getline(myfile, line);
        // Line is not empty and doesn't start with # (hash/pound sign)
        if( line.length()  > 0 && ( line[0] != '#') ) {
            keyword = line_obj.extractNextElementFromLine(&line);
            this->vec_modelnames.push_back(keyword);
			n++;
        }
    }
    this->n_models = n;
    return n;
};
///////////////////////////////////////////////////////////////////////////



//------------------------------------------------------------------
//------------------------------------------------------------------
// We check how many coloumns in the inputfiles.
// This gives us number of stations. 
size_t GlobalConfig::calcNrStats(string inputfile)
{
	ifstream mystat;
	string line;

	size_t nr_stations;
	size_t nr_cols;
	string idnr;

    Line line_obj;

	mystat.open(inputfile.c_str() );

    nr_stations = 0;
	nr_cols = 0;

	if (mystat.is_open()) 	{
        // Do nothing
	} else {
		cout << "The file " << inputfile<< " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    // We just read the header line and check how many coloumns. 
    getline(mystat, line);
	
    if( line.length()  > 0 && ( line[0] != '#') ) {
        // Line is not empty and doesn't start with # (hash/pound sign)
        // cout << line << endl;
        nr_cols = line_obj.calcNrCols(&line);
	}

    mystat.close();
	
	// First col is date
	nr_stations = nr_cols -1;

	return nr_stations;
}
//------------------------------------------------------------------
// Check nr of stats in stationfile 
size_t GlobalConfig::checkStationFiles(string stationfile) {
 
	ifstream mystat;
	string line;
	size_t nr_stations;
    Line line_obj;

	mystat.open(stationfile.c_str() );
    nr_stations = 0;

	if (mystat.is_open()) 	{
        // Do nothing
	} else {
		cout << "The file " << stationfile<< " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    // Scip header row 
	getline(mystat, line);

    while(!mystat.eof()){
        getline(mystat, line);
        if( line.length()  > 0 && ( line[0] != '#') ) {
            // Line is not empty and doesn't start with # (hash/pound sign)
            nr_stations++;
        }
    }

    mystat.close();
	
	return nr_stations;
};
//------------------------------------------------------------------
void GlobalConfig::DiagnoseAndPrepare() {

	// MODE_SMOOTH_SIMULATION is a normal simulation; Drm.cpp checks that the smooth settings are active.
    if (mode_smooth_simulation) mode_simulation = true;
    DiagnoseConfigFile();
    calcNrStps();
	AddDirectories2Filenames();
    LoadAdSettings();
	DiagnoseMetDataFiles();


};
//------------------------------------------------------------------
void GlobalConfig::SetCatchment_Directory(string catch_dir) {
    this->catchment_directory = catch_dir;
}
//------------------------------------------------------------------
void GlobalConfig::SetClimatedata_Directory(string climate_dir) {
    this->climatedata_directory = climate_dir;
}
//------------------------------------------------------------------
void GlobalConfig::LoadAdSettings() {

    ad_keys_set.clear();

    // 1. Apply the AD-file preset and individual settings.
    if (!ad_config_file.empty()) {
        std::map<string, string> ad_values =
            ScanFirstValues(ad_config_file, {"SMOOTH_PRESET"});

        if (ad_values.count("SMOOTH_PRESET")) {
            int preset = atoi(ad_values["SMOOTH_PRESET"].c_str());
            if (preset >= 0) {
                ApplySmoothPreset(preset);
            }
        }

        // Reports an error if the specified file cannot be opened.
        ReadAdConfigFile(ad_config_file);
    }

    // 2. Apply the first main-file preset, if present.
    for (const auto &setting : main_ad_settings) {
        if (setting.first == "SMOOTH_PRESET") {
            int preset = atoi(setting.second.c_str());

            if (preset >= 0) {
                if (!ad_config_file.empty()) {
                    printf(
                        "WARNING: SMOOTH_PRESET %d in %s replaces "
                        "smoothing settings from %s\n",
                        preset, globalfile.c_str(), ad_config_file.c_str()
                    );
                }

                ApplySmoothPreset(preset);
            }
            break;
        }
    }

    // 3. Apply main-file individual settings last.
    for (const auto &setting : main_ad_settings) {
        if (setting.first == "SMOOTH_PRESET") {
            continue;
        }

        if (ad_keys_set.count(setting.first) > 0) {
            printf(
                "WARNING: %s in %s overrides the value in %s\n",
                setting.first.c_str(), globalfile.c_str(),
                ad_config_file.c_str()
            );
        }

        SetAdKey(setting.first, setting.second, globalfile, 0);
    }
}
