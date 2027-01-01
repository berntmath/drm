/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     globalconfig_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests parsing, validation, and error handling for global configuration files.

********************************************************************************/

#include "Drm.h"

#include <cassert>
#include <functional>
#include <sys/wait.h>
#include <unistd.h>

namespace {
void WriteFile(const string &path, const string &contents) {
    std::ofstream file(path);
    assert(file.is_open());
    file << contents;
    file.close();
    assert(file.good());
}

void ExpectFailure(const std::function<void()> &operation, const string &message) {
    int descriptors[2];
    assert(pipe(descriptors) == 0);
    std::cout.flush();
    std::cerr.flush();
    pid_t pid = fork();
    assert(pid >= 0);
    if (pid == 0) {
        close(descriptors[0]);
        assert(dup2(descriptors[1], STDERR_FILENO) >= 0);
        assert(dup2(descriptors[1], STDOUT_FILENO) >= 0);
        close(descriptors[1]);
        operation();
        _exit(0);
    }
    close(descriptors[1]);
    string output;
    char buffer[512];
    ssize_t n;
    while ((n = read(descriptors[0], buffer, sizeof(buffer))) > 0) output.append(buffer, n);
    close(descriptors[0]);
    int status;
    assert(waitpid(pid, &status, 0) == pid);
    if (!WIFEXITED(status) || WEXITSTATUS(status) == 0 || output.find(message) == string::npos) {
        std::cerr << "Expected failure containing '" << message << "', got: " << output << "\n";
        assert(false);
    }
}
}

int main() {
    char directory[] = "/tmp/drm-globalconfig-test-XXXXXX";
    assert(mkdtemp(directory));
    const string main_file = string(directory) + "/main.txt";
    const string ad_file = string(directory) + "/ad.txt";

    WriteFile(main_file,
        "# comment\n"
        "SYSTEMNAME first\nSYSTEMNAME second\n"
        "STARTDATE 2020-02-01\nENDDATE 20200203\nDT 86400\n"
        "STARTDATE_CALIBRATION 20200201\nENDDATE_CALIBRATION 2020-02-03\n"
        "STARTDATE_VALIDATION 2020020100\nENDDATE_VALIDATION 2020-02-03-00\n"
        "MODE_CALIBRATE 1\nMODE_CALIBRATE 0\n"
        "USE_INVDIST 0\nUSE_INVDIST 1\n"
        "CALC_OBJECTIVE_FUNCTIONS 1\nCALC_OBJECTIVE_FUNCTIONS 0\n"
        "OUTPUT_PARAMETERFILE first.txt\nOUTPUT_PARAMFILE second.txt\n"
        "STARTSTATEFILE start.txt\nENDSTATEFILE end.txt\n"
        "OJECTIVE_CRITERIA KGE\nN_THREADS 4\n"
        "SMOOTH_EPS 0.02\nSMOOTH_PRESET 0\nSMOOTH_PRESET 1\n"
        "SMOOTH_SOIL 2\nLBFGS_MEMORY 0\n");
    WriteFile(ad_file, "SMOOTH_PRESET 1\nSMOOTH_SOIL 1\nSMOOTH_EPS 0.4\n"
                       "SMOOTH_CAPS_N 45\nLAPSE_PRCP_DRY_OFF 1\n");

    GlobalConfig config;
    config.globalfile = main_file;
    assert(config.readGlobalFile() == 0);
    assert(config.systemname == "second" && config.dt == 86400);
    assert(config.calcNrStps() == 3);
    assert(config.mode_calibration && !config.use_invdist && !config.calc_objective_functions);
    assert(config.output_paramfile == "second.txt");
    assert(config.existStartStateFile && config.startStateFilename == "start.txt");
    assert(config.existEndStateFile && config.endStateFilename == "end.txt");
    assert(config.enum_objective_criteria == ENUM_OBJECTIVE_CRITERIA::KGE);
    assert(config.n_threads == 4 && config.smooth_soil == 1);
    config.ad_config_file = ad_file;
    config.LoadAdSettings();
    assert(config.smooth_preset == 0 && config.smooth_soil == 2);
    assert(config.smooth_eps == 0.02 && config.smooth_caps_n == 10.0);
    assert(config.lapse_prcp_dry_off && config.lbfgs_memory == 1);
    assert(GlobalConfig::IsAdKey("LBFGS_GTOL") && !GlobalConfig::IsAdKey("DT"));
    assert(!config.SetAdKey("DT", "1"));

    GlobalConfig only_ad;
    only_ad.globalfile = main_file;
    only_ad.ad_config_file = ad_file;
    only_ad.LoadAdSettings();
    assert(only_ad.smooth_preset == 1 && only_ad.smooth_eps == 0.4);
    assert(only_ad.smooth_caps_n == 45.0);

    using G = GlobalConfig;
    const std::vector<std::pair<string, string G::*>> text_settings = {
        {"AD_CONFIG_FILE", &G::ad_config_file}, {"SYSTEMNAME", &G::systemname},
        {"MULTIRES_CELLFOLDER", &G::multires_cellfolder}, {"MODELNAMESFILE", &G::modelnamesfile},
        {"MODELDIR", &G::modeldir}, {"CATCHMENT_DIRECTORY", &G::catchment_directory},
        {"CLIMATEDATA_DIRECTORY", &G::climatedata_directory}, {"OUTPUTFILENAME", &G::outputfilname},
        {"INPUTFILE_SNOW2L", &G::str_inputfile_snow2l}, {"OUTPUT_PARAMFILE", &G::output_paramfile},
        {"GRIDCELLFILE", &G::gridcellfile}, {"OBS_SWE_FILE", &G::obs_swe_file},
        {"OBS_RUNOFF_FILENAME", &G::obs_runoff_filename}, {"PRCPDATAFILE", &G::prcpdatafile},
        {"PRCPSTATIONFILE", &G::prcpstationfile}, {"AIRTDATAFILE", &G::airtdatafile},
        {"AIRTSTATIONFILE", &G::airtstationfile}, {"TMAXDATAFILE", &G::tmaxdatafile},
        {"WINDDATAFILE", &G::winddatafile}, {"WINDSTATIONFILE", &G::windstationfile},
        {"RELHUMDATAFILE", &G::relhumdatafile}, {"RELHUMSTATIONFILE", &G::relhumstationfile},
        {"SHORTRADDATAFILE", &G::shortraddatafile}, {"SHORTRADSTATIONFILE", &G::shortradstationfile},
        {"TMAXSTATIONFILE", &G::tmaxstationfile}, {"TMINDATAFILE", &G::tmindatafile},
        {"TMINSTATIONFILE", &G::tminstationfile}, {"PARAMFILE", &G::paramfile},
        {"STATEFILE", &G::statefile}, {"OUTPUTDIR", &G::outputdir},
        {"LOGFILE", &G::logfile}, {"FLOWNET_FILE", &G::flownetfile}
    };
    const std::vector<std::pair<string, size_t G::*>> count_settings = {
        {"N_CLOSEST_STATIONS_PRCP", &G::n_closest_stations_prcp},
        {"N_CLOSEST_STATIONS_AIRT", &G::n_closest_stations_airt},
        {"N_THREADS", &G::n_threads}, {"BAYESIAN_EPOCHS", &G::bayesian_epochs},
        {"GRADIENT_EPOCHS", &G::gradient_epochs},
        {"N_PARAMETERSETS_PR_CATCHMENT", &G::n_parametersets_pr_catchment},
        {"PARAM_N_DISCRETE_LEVELS", &G::param_n_discrete_levels},
        {"DT", &G::dt}, {"N_ELEVATION_ZONES", &G::n_elevation_zones}
    };
    const std::vector<std::pair<string, bool G::*>> bool_settings = {
        {"MULTIRES_CALIBRATION", &G::multires_calibration},
        {"CALC_OBJECTIVE_FUNCTIONS", &G::calc_objective_functions},
        {"BRANCH_COUNTERS", &G::branch_counters}, {"MODE_CALIBRATE", &G::mode_calibration},
        {"MODE_SIMULATE", &G::mode_simulation}, {"MODE_REGIONCAL", &G::mode_regioncal},
        {"MODE_UNGAUGED", &G::mode_ungauged}, {"VERBOSE", &G::verbose},
        {"LOW_MEMORY_USAGE", &G::low_memory_usage}, {"DIMX_DEBUG", &G::dimx_debug},
        {"SIMPLE_ROUTING", &G::simple_routing}, {"FLOWNET_ROUTING", &G::flownet_routing},
        {"TEST_SNOW2L", &G::mode_test_snow2l}, {"NORMALIZE_WEIGHTS", &G::normalize_weights}
    };
    string all_settings;
    for (const auto &item : text_settings) all_settings += item.first + " " + item.first + "_value\n";
    for (const auto &item : count_settings) all_settings += item.first + " 42\n";
    for (const auto &item : bool_settings) all_settings += item.first + " 1\n";
    WriteFile(main_file, all_settings);
    GlobalConfig all;
    all.globalfile = main_file;
    all.readGlobalFile();
    for (const auto &item : text_settings) assert(all.*(item.second) == item.first + "_value");
    for (const auto &item : count_settings) assert(all.*(item.second) == 42);
    for (const auto &item : bool_settings) assert(all.*(item.second));

    const std::vector<std::pair<string, double G::*>> ad_reals = {
        {"SMOOTH_EPS", &G::smooth_eps}, {"SMOOTH_ETPOT_WIDTH", &G::smooth_etpot_width},
        {"SMOOTH_LAPSE_WIDTH", &G::smooth_lapse_width}, {"SMOOTH_CAPS_N", &G::smooth_caps_n},
        {"SMOOTH_POW_EPS", &G::smooth_pow_eps}, {"SMOOTH_SNOW_EPS", &G::smooth_snow_eps},
        {"SMOOTH_SNOW_N", &G::smooth_snow_n}, {"SMOOTH_FORCING_EPS", &G::smooth_forcing_eps},
        {"SMOOTH_FORCING_WIDTH", &G::smooth_forcing_width},
        {"CHECK_PARAMETER_GRADIENT", &G::check_parameter_gradient}, {"LBFGS_GTOL", &G::lbfgs_gtol}
    };
    const std::vector<std::pair<string, int G::*>> ad_integers = {
        {"SMOOTH_SOIL", &G::smooth_soil}, {"SMOOTH_ETPOT", &G::smooth_etpot},
        {"SMOOTH_LAPSE", &G::smooth_lapse}, {"SMOOTH_CAPS", &G::smooth_caps},
        {"SMOOTH_SNOW", &G::smooth_snow}, {"SMOOTH_RAINFRAC", &G::smooth_rainfrac},
        {"SMOOTH_FORCING", &G::smooth_forcing}, {"GRADIENT_METHOD", &G::gradient_method}
    };
    for (const auto &item : ad_reals) {
        assert(all.SetAdKey(item.first, "0.25"));
        assert(all.*(item.second) == 0.25);
    }
    for (const auto &item : ad_integers) {
        assert(all.SetAdKey(item.first, "1"));
        assert(all.*(item.second) == 1);
    }
    assert(all.SetAdKey("CHECK_OBJECTIVE_GRADIENT", "3") && all.check_objective_gradient == 3);
    assert(all.SetAdKey("LBFGS_MEMORY", "7") && all.lbfgs_memory == 7);
    assert(all.SetAdKey("LAPSE_PRCP_DRY_OFF", "1") && all.lapse_prcp_dry_off);

    const std::vector<std::pair<string, string>> invalid = {
        {"DT 0", "DT '0'"},
        {"DT -1", "DT '-1'"},
        {"DT 18446744073709551616", "DT '18446744073709551616'"},
        {"DT 9223372036854775808", "DT '9223372036854775808'"},
        {"N_THREADS 3junk", "N_THREADS '3junk'"},
        {"N_THREADS -3", "N_THREADS '-3'"},
        {"MODE_SIMULATE 2", "MODE_SIMULATE '2'"},
        {"MODE_SIMULATE abc", "MODE_SIMULATE 'abc'"},
        {"SMOOTH_SOIL 3", "SMOOTH_SOIL '3'"},
        {"SMOOTH_PRESET invalid", "SMOOTH_PRESET 'invalid'"},
        {"SMOOTH_EPS nan", "SMOOTH_EPS 'nan'"},
        {"SMOOTH_EPS 1e9999", "SMOOTH_EPS '1e9999'"},
        {"CHECK_OBJECTIVE_GRADIENT -1", "CHECK_OBJECTIVE_GRADIENT '-1'"},
        {"STARTDATE 2020-02-30", "STARTDATE '2020-02-30'"},
        {"STARTDATE 2020-02x01", "STARTDATE '2020-02x01'"},
        {"OJECTIVE_CRITERIA TYPO", "OJECTIVE_CRITERIA 'TYPO'"},
        {"TYPO 1", "TYPO '1'"},
        {"DT 10 extra", "expected exactly"}
    };
    for (const auto &test : invalid) {
        WriteFile(main_file, "# header\n" + test.first + "\n");
        ExpectFailure([&]() {
            GlobalConfig g;
            g.globalfile = main_file;
            g.readGlobalFile();
        }, main_file + ":2:");
        ExpectFailure([&]() {
            GlobalConfig g;
            g.globalfile = main_file;
            g.readGlobalFile();
        }, test.second);
    }

    WriteFile(ad_file, "# comment\nSMOOTH_PRESET wrong\n");
    ExpectFailure([&]() {
        GlobalConfig g;
        g.ad_config_file = ad_file;
        g.LoadAdSettings();
    }, ad_file + ":2: SMOOTH_PRESET 'wrong'");
    WriteFile(ad_file, "# comment\nSMOOTH_EPS 0.1oops\n");
    ExpectFailure([&]() {
        GlobalConfig g;
        g.ReadAdConfigFile(ad_file);
    }, ad_file + ":2: SMOOTH_EPS '0.1oops'");
    WriteFile(ad_file, "DT 86400\n");
    ExpectFailure([&]() {
        GlobalConfig g;
        g.ReadAdConfigFile(ad_file);
    }, "not allowed in the AD config file");

    ExpectFailure([]() {
        GlobalConfig g;
        g.globalfile = "missing-dt.txt";
        g.calcNrStps();
    }, "DT must be greater than zero");
    ExpectFailure([]() {
        GlobalConfig g;
        g.globalfile = "missing-dates.txt";
        g.dt = 86400;
        g.calcNrStps();
    }, "STARTDATE and ENDDATE must be set");
    WriteFile(main_file, "STARTDATE 20200101\nENDDATE 20200102\n"
                         "MODE_SIMULATE 1\nOUTPUTDIR ./\n"
                         "N_CLOSEST_STATIONS_PRCP 1\nN_CLOSEST_STATIONS_AIRT 1\n");
    ExpectFailure([&]() {
        GlobalConfig g;
        g.globalfile = main_file;
        g.readGlobalFile();
        g.DiagnoseAndPrepare();
    }, "DT was not set");

    for (const string name : {"austenaa", "austenaa/original"}) {
        GlobalConfig g;
        g.globalfile = "../data/" + name + "/drm_config.txt";
        g.readGlobalFile();
        if (name == "austenaa") g.ad_config_file = "../data/austenaa/ad_config.txt";
        g.LoadAdSettings();
        assert(g.dt > 0);
    }
    GlobalConfig chilliwack;
    chilliwack.globalfile = "../data/chilliwack/drm_config.txt";
    assert(chilliwack.readGlobalFile() == 0);
    assert(chilliwack.winddatafile == "wind.txt");
    assert(chilliwack.windstationfile == "wind_statlist.txt");
    assert(chilliwack.relhumdatafile == "relhum.txt");
    assert(chilliwack.relhumstationfile == "relhum_statlist.txt");
    assert(chilliwack.shortraddatafile == "shortrad.txt");
    assert(chilliwack.shortradstationfile == "shortrad_statlist.txt");
    chilliwack.climatedata_directory = "climate/";
    chilliwack.AddDirectories2Filenames();
    assert(chilliwack.winddatafile == "climate/wind.txt");
    assert(chilliwack.windstationfile == "climate/wind_statlist.txt");
    assert(chilliwack.relhumdatafile == "climate/relhum.txt");
    assert(chilliwack.relhumstationfile == "climate/relhum_statlist.txt");
    assert(chilliwack.shortraddatafile == "climate/shortrad.txt");
    assert(chilliwack.shortradstationfile == "climate/shortrad_statlist.txt");

    GlobalConfig without_optional_files;
    without_optional_files.climatedata_directory = "climate/";
    without_optional_files.AddDirectories2Filenames();
    assert(without_optional_files.winddatafile.empty() && without_optional_files.windstationfile.empty());
    assert(without_optional_files.relhumdatafile.empty() && without_optional_files.relhumstationfile.empty());
    assert(without_optional_files.shortraddatafile.empty() && without_optional_files.shortradstationfile.empty());

    assert(unlink(main_file.c_str()) == 0);
    assert(unlink(ad_file.c_str()) == 0);
    assert(rmdir(directory) == 0);
    std::cout << "Global configuration tests passed\n";
}
