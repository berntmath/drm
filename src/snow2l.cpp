/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     snow2l.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements the two-layer snowpack representation used by the model.
WORK IN PROGRESS - functionality may not be complete and is subject to change.

********************************************************************************/
 
#include "Drm.h"




//------------------------------------------------------------------
Snow2L::Snow2L(GlobalConfig *gconfig) {
    cout << "Constructor Snow2L " << endl;
    this->gconfig = gconfig;

}
//------------------------------------------------------------------
Snow2L::~Snow2L() { };
//------------------------------------------------------------------

int Snow2L::RunSnow2LTest() {

    // Directories, the AD settings, number of steps and the number of stations
    gconfig->DiagnoseAndPrepare();
    this->stps = gconfig->stps;
    cout << "Number of steps: " << stps << endl;

    cout << "Nr of prcp stations: " << gconfig->n_total_prcp_metstations << endl;
    cout << "Nr of airt stations: " << gconfig->n_total_airt_metstations << endl;
    cout << "Nr of short rad stations: " << gconfig->n_total_shortrad_metstations << endl;
    cout << "Nr of rel hum stations: " << gconfig->n_total_rh_metstations << endl;
    cout << "Nr of wind stations: " << gconfig->n_total_wind_metstations << endl;
    cout << "Nr of gridcells: " << gconfig->n_gridcells << endl;
	cout << "start date: " << gconfig->startdate << endl;
	cout << "end date: " << gconfig->enddate << endl;

	metdata = new MetData(gconfig);
	metdata->readMetData();

    onecatch = new Catchment(gconfig,0);
	
    snowpack = new SnowPack(gconfig);

    ValidateForcing();
    Simulate();

    string outdir = gconfig->outputdir;
    if (!outdir.empty() && outdir.back() != '/') outdir += "/";
    WriteOutput(outdir + "snow2l_output.txt");
    Evaluate();

    delete snowpack;
    delete metdata;
    delete onecatch;

    return 0;
}
/////////////////////////////////////////////////////////////////////////////////////////////////////

void Snow2L::ValidateForcing() {

    // Station 0 is the point. Values outside [lo_error, hi_error] stop the run. Small violations are clamped.
    struct Series { const char *name; const char *unit; double *x; double lo_error, hi_error, lo_clamp, hi_clamp; };
    const double inf = 1e300;
    Series series[] = {
        {"prcp",     "mm per step", metdata->prcp[0],     0.0,   200.0,  -inf,  inf},
        {"airt",     "degC",        metdata->tavg[0],     -60.0, 60.0,   -inf,  inf},
        {"shortrad", "W m-2",       metdata->shortrad[0], -10.0, 1500.0, 0.0,   inf},
        {"rh",       "%",           metdata->rh[0],       0.0,   110.0,  -inf,  100.0},
        {"wind",     "m s-1",       metdata->wind[0],     0.0,   60.0,   -inf,  inf},
    };

    printf("Forcing, station 0, %zu steps\n", stps);
    printf("  %-9s %-12s %10s %10s %10s %10s\n", "variable", "unit", "min", "mean", "max", "clamped");
    for (Series &s : series) {
        double mn = 1e300, mx = -1e300, sum = 0.0;
        size_t n_clamped = 0;
        for (size_t t = 0; t < stps; t++) {
            double v = s.x[t];
            if (!std::isfinite(v) || v < s.lo_error || v > s.hi_error) {
                printf("ERROR: %s = %g at step %zu (%04zu%02zu%02zu%02zu) is not a valid value. Allowed range %g to %g\n",
                    s.name, v, t, metdata->year[t], metdata->month[t], metdata->day[t], metdata->hour[t], s.lo_error, s.hi_error);
                printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
                exit(EXIT_FAILURE);
            }
            if (v < s.lo_clamp) { v = s.lo_clamp; n_clamped++; }
            if (v > s.hi_clamp) { v = s.hi_clamp; n_clamped++; }
            s.x[t] = v;
            mn = std::min(mn, v); mx = std::max(mx, v); sum += v;
        }
        printf("  %-9s %-12s %10.2f %10.2f %10.2f %10zu\n", s.name, s.unit, mn, sum / stps, mx, n_clamped);
    }

    double sum_prcp = 0.0;
    for (size_t t = 0; t < stps; t++) sum_prcp += metdata->prcp[0][t];
    printf("  Mean annual precipitation: %.0f mm per year (%.2f years)\n", sum_prcp / (stps / 8766.0), stps / 8766.0);
}
/////////////////////////////////////////////////////////////////////////////////////////////////////

int Snow2L::Simulate() {

   double prcp, prcp_obs, airt, shortrad, rh, wind;
   double rainfall, snowfall; 

    SnowState state = {0.0, 0.0, 0.0};
    SnowState state_next;
    SnowStep  step;
 
    GlobalParam *param = this->onecatch->param;

    // The snow model is written for the smooth settings
    if (gconfig->smooth_rainfrac != 1) {
        printf("WARNING: SMOOTH_RAINFRAC is not 1, the rain/snow split is clamped and not smooth\n");
    }
    if (gconfig->smooth_snow_n < 50.0) {
        printf("WARNING: SMOOTH_SNOW_N = %.1f, the smooth min is more than 1 percent below the exact min. Use 50 or more\n", gconfig->smooth_snow_n);
    }

    hist_forcing.assign(stps, SnowForcing());
    hist_step.assign(stps, SnowStep());
    hist_state.assign(stps, SnowState());
    hist_key.assign(stps, 0);

    snowpack->par.max_liquid_fraction = param->maxLiquidFraction->value;

    for (size_t t = 0; t < this->stps; t++) {

        prcp = metdata->prcp[0][t];
        airt = metdata->tavg[0][t];
        shortrad = metdata->shortrad[0][t];
        rh = metdata->rh[0][t];
        wind = metdata->wind[0][t];
        prcp_obs = prcp;   // Before the calibrated corrections, used for the cloud cover

		double rainfraction = onecatch->gc[0]->calcRainFraction(param->rainsnow_slope->value, param->rainsnow_thresh->value, airt);
		
        rainfall  = rainfraction * prcp;
		snowfall  = prcp - rainfall;
		rainfall  *= (param->rain_corr->value + (param->slope_rain_corr->value * rainfall ));
		snowfall  *= (param->snow_corr->value + (param->slope_snow_corr->value * snowfall ));
        prcp      = 	rainfall  + snowfall;

        SnowForcing forcing = {snowfall, rainfall, prcp_obs, airt, shortrad, rh, wind};
        snowpack->StepForward(forcing, state, step, state_next);
        state = state_next;

        hist_forcing[t] = forcing;
        hist_step[t]    = step;
        hist_state[t]   = state;
        hist_key[t]     = SnowDateKey(metdata->year[t], metdata->month[t], metdata->day[t], metdata->hour[t]);
    }

    return 0;
}
/////////////////////////////////////////////////////////////////////////////////////////////////////

void Snow2L::WriteOutput(const string &filename) {

    FILE *fp = fopen(filename.c_str(), "w");
    if (fp == NULL) {
        printf("Error: could not open %s for writing\n", filename.c_str());
        printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    // The observed SWE is read here too, so it is in the file next to the simulated SWE
    if (obs_swe.size() != stps && gconfig->obs_swe_file != STR_NOT_INITIALIZED) {
        SweReadStats st;
        if (!ReadObsSwe(gconfig->obs_swe_file, hist_key, obs_swe, st)) obs_swe.assign(stps, NAN);
    }

    fprintf(fp, "date\tprcp_obs\tsnowfall\trainfall\tairt\tshortrad\trh\twind\tTsnow\t"
                "Qshortwave\tQlongwave\tQsensible\tQlatent\tQadvected\tQnet\t"
                "melt\toutflow\tswe_sim\tswe_obs\tcold\n");
    for (size_t t = 0; t < stps; t++) {
        const SnowForcing &f = hist_forcing[t];
        const SnowStep &v = hist_step[t];
        fprintf(fp, "%010ld\t%.3f\t%.4f\t%.4f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t", hist_key[t], f.prcp_obs, f.snowfall, f.rainfall, f.airt, f.shortrad, f.rh, f.wind, v.Tsnow);
        fprintf(fp, "%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t", v.Qshortwave, v.Qlongwave, v.Qsensible, v.Qlatent, v.Qadvected, v.Qnet);
        fprintf(fp, "%.4f\t%.4f\t%.3f\t", v.m.melt, v.outflow, v.swe);
        if (t < obs_swe.size() && std::isfinite(obs_swe[t])) fprintf(fp, "%.2f\t", obs_swe[t]);
        else fprintf(fp, "NA\t");
        fprintf(fp, "%.4f\n", hist_state[t].cold);
    }
    fclose(fp);
    printf("Wrote %s\n", filename.c_str());
}
/////////////////////////////////////////////////////////////////////////////////////////////////////

void Snow2L::Evaluate() {

    // Totals and water balance
    double sum_prcp = 0.0, sum_snow = 0.0, sum_rain = 0.0, sum_melt = 0.0, sum_out = 0.0;
    for (size_t t = 0; t < stps; t++) {
        sum_prcp += hist_forcing[t].prcp_obs;
        sum_snow += hist_forcing[t].snowfall;
        sum_rain += hist_forcing[t].rainfall;
        sum_melt += hist_step[t].m.melt;
        sum_out  += hist_step[t].outflow;
    }
    double final_swe = hist_step[stps - 1].swe;
    printf("\nWater balance, all values in mm\n");
    printf("  Observed precipitation %.1f, snowfall %.1f, rainfall %.1f (after corrections)\n", sum_prcp, sum_snow, sum_rain);
    printf("  Melt %.1f, outflow %.1f, final SWE %.2f\n", sum_melt, sum_out, final_swe);
    printf("  Closure: snowfall + rainfall - outflow - final SWE = %.3e\n", sum_snow + sum_rain - sum_out - final_swe);

    // Mean fluxes while there is snow, to see if the energy balance looks reasonable
    double n = 0.0, qsw = 0.0, qlw = 0.0, qh = 0.0, qle = 0.0, qadv = 0.0, qnet = 0.0;
    for (size_t t = 0; t < stps; t++) {
        const SnowStep &v = hist_step[t];
        if (v.swe <= 1.0) continue;
        n += 1.0; qsw += v.Qshortwave; qlw += v.Qlongwave; qh += v.Qsensible; qle += v.Qlatent; qadv += v.Qadvected; qnet += v.Qnet;
    }
    if (n > 0.0) {
        printf("\nMean fluxes in W m-2 over the %.0f hours with SWE above 1 mm\n", n);
        printf("  shortwave %.1f, longwave %.1f, sensible %.1f, latent %.1f, rain heat %.2f, net %.1f\n",
            qsw / n, qlw / n, qh / n, qle / n, qadv / n, qnet / n);
    }

    // Observed SWE
    if (gconfig->obs_swe_file == STR_NOT_INITIALIZED) {
        printf("\nOBS_SWE_FILE is not set, no comparison with observed SWE\n");
        return;
    }
    SweReadStats st;
    if (!ReadObsSwe(gconfig->obs_swe_file, hist_key, obs_swe, st)) {
        printf("\nWARNING: could not open the observed SWE file %s\n", gconfig->obs_swe_file.c_str());
        return;
    }
    printf("\nObserved SWE, %s\n", gconfig->obs_swe_file.c_str());
    printf("  %zu data lines: %zu used, %zu missing or negative, %zu outside the simulation period, %zu not readable\n",
        st.lines, st.matched, st.missing, st.outside, st.bad);
    if (st.matched == 0) {
        printf("  No observed values match the simulation period\n");
        return;
    }

    vector<double> sim(stps);
    for (size_t t = 0; t < stps; t++) sim[t] = hist_step[t].swe;

    SweScore all = ScoreSwe(obs_swe, sim, 0, stps);
    printf("\nSWE, simulated against observed, all %zu hours with data\n", all.n);
    printf("  mean obs %.1f mm, mean sim %.1f mm, bias %.1f mm, RMSE %.1f mm, NSE %.3f, correlation %.3f\n",
        all.mean_obs, all.mean_sim, all.bias, all.rmse, all.nse, all.corr);

    // Per water year, September to August
    printf("\nPer water year (September to August)\n");
    printf("  %-6s %6s %8s %8s %7s %7s | %9s %-10s | %9s %-10s | %-10s %-10s\n",
        "year", "hours", "bias", "RMSE", "NSE", "corr", "peak obs", "date", "peak sim", "date", "meltout ob", "meltout si");
    auto water_year = [](long key) { long y = key / 1000000L, m = (key / 10000L) % 100L; return m >= 9 ? y + 1 : y; };
    auto date_text = [&](long idx, char *buf, size_t len) {
        if (idx < 0) snprintf(buf, len, "-"); else snprintf(buf, len, "%08ld", hist_key[idx] / 100L);
    };
    size_t from = 0;
    while (from < stps) {
        long wy = water_year(hist_key[from]);
        size_t to = from;
        while (to < stps && water_year(hist_key[to]) == wy) to++;

        SweScore s = ScoreSwe(obs_swe, sim, from, to);
        if (s.n > 0) {
            long po = PeakIndex(obs_swe, from, to), ps = PeakIndex(sim, from, to);
            long mo = MeltOutIndex(obs_swe, from, to, po, 1.0), ms = MeltOutIndex(sim, from, to, ps, 1.0);
            char d1[32], d2[32], d3[32], d4[32];
            date_text(po, d1, sizeof d1); date_text(ps, d2, sizeof d2); date_text(mo, d3, sizeof d3); date_text(ms, d4, sizeof d4);
            printf("  %-6ld %6zu %8.1f %8.1f %7.3f %7.3f | %9.1f %-10s | %9.1f %-10s | %-10s %-10s\n",
                wy, s.n, s.bias, s.rmse, s.nse, s.corr,
                po >= 0 ? obs_swe[po] : NAN, d1, ps >= 0 ? sim[ps] : NAN, d2, d3, d4);
        }
        from = to;
    }
}
/////////////////////////////////////////////////////////////////////////////////////////////////////
