/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     snowpack.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Simulates a one-layer snowpack with a reduced energy-balance model.

********************************************************************************/
 
#include "Drm.h"

// ---------------------------------------------------------------------------------------------
// One layer snow pack with a reduced energy balance
//
// Units:   ice, liquid       mm w.e. (= kg m-2)
//          cold content      MJ m-2   (energy needed to bring the snow to 0 degC)
//          fluxes            W m-2
//          energy per step   MJ m-2
//
// State:   ice, liquid and cold content. SWE is derived.
//
// Surface temperature: a smooth min(airt, 0). It depends on the forcing only, so the fluxes do not
//          depend on the state, and the cold content can not grow without limit: it can only be built
//          up to SNOW_CP_ICE * ice * (-Tsnow).
//
// Latent heat: Qlatent is part of the energy balance, but no mass is removed from or added to the snow
//          by sublimation or condensation. Sublimation needs a better surface temperature than min(airt, 0).
//
// Cloud cover in the longwave radiation uses the precipitation before the calibrated corrections.
//
// The step is a pure function of (settings, parameters, forcing, state), see SnowPack::Step.
// The maximum liquid fraction is GlobalParam::maxLiquidFraction, set in SnowPar.
// ---------------------------------------------------------------------------------------------

// Physical constants
static constexpr double SNOW_LF          = HEAT_FUSION * 1.0e-3;   // [MJ kg-1] latent heat of fusion = [MJ per mm w.e.]
static constexpr double SNOW_CP_ICE      = 2.1e-3;                 // [MJ kg-1 K-1] specific heat of ice
static constexpr double SNOW_EMISSIVITY  = 0.99;                   // [-] emissivity of snow
static constexpr double SNOW_L_SUBL      = 2.834e6;                // [J kg-1] latent heat of sublimation
static constexpr double SNOW_PRESSURE    = 101325.0;               // [Pa] air pressure

// Thresholds that are made smooth
static constexpr double SNOW_WIND_MIN    = 0.5;    // [m s-1] the wind speed used in the turbulent fluxes never goes below this

// Smoothing settings (the temperature width and the sharpness of the min come from the GlobalConfig)
static constexpr double SNOW_EPS_ENERGY  = 1.0e-3; // [MJ m-2] width of the smooth positive/negative split of the energy
static constexpr double SNOW_EPS_WIND    = 0.1;    // [m s-1] width of the smooth minimum wind speed



//------------------------------------------------------------------
SnowPack::SnowPack(GlobalConfig *gconfig) {
    this->gconfig = gconfig;
}
//------------------------------------------------------------------
SnowPack::~SnowPack() { };
//------------------------------------------------------------------
SnowCfg SnowPack::MakeCfg() const {
    SnowCfg c;
    c.dt    = (double)gconfig->dt;
    c.eps_T = gconfig->smooth_snow_eps;
    c.n     = gconfig->smooth_snow_n;
    return c;
}
//------------------------------------------------------------------
void SnowPack::StepForward(const SnowForcing &f, const SnowState &s0, SnowStep &v, SnowState &s1) const {
    Step(MakeCfg(), par, f, s0, v, s1);
}
//------------------------------------------------------------------
void SnowPack::Step(const SnowCfg &c, const SnowPar &p, const SnowForcing &f, const SnowState &s0, SnowStep &v, SnowState &s1) {

    v.s0 = s0;   // Copy first, so that s1 may be the same object as s0

    // Precipitation
    v.ice1 = s0.ice + f.snowfall;
    v.liq1 = s0.liq + f.rainfall;

    // Surface energy balance
    v.Tsnow = SurfaceTemperature(c, f.airt);
    CalcFluxes(c, p, f, v.Tsnow, v);

    // The cold content can be built up to what the ice can hold at the surface temperature
    v.cold_cap = SNOW_CP_ICE * v.ice1 * (-v.Tsnow);

    // Cooling, refreezing, warming and melt
    v.m = LayerEnergy(c, v.ice1, v.liq1, s0.cold, v.net_energy, v.cold_cap);

    // Liquid above what the ice can hold leaves the snow pack
    v.d       = DrainLiquid(c, p, v.m.ice, v.m.liq);
    v.outflow = v.d.drained;

    SnowState n;
    n.ice  = v.m.ice;
    n.liq  = v.d.retained;
    n.cold = v.m.cold;
    v.swe  = n.ice + n.liq;

    s1 = n;
}
//------------------------------------------------------------------
double SnowPack::SurfaceTemperature(const SnowCfg &c, double airt) {
    return -SmoothHinge(-airt, c.eps_T);
}
//------------------------------------------------------------------
void SnowPack::CalcFluxes(const SnowCfg &c, const SnowPar &p, const SnowForcing &f, double Tsnow, SnowStep &v) {

    // One bulk transfer coefficient for heat and vapour, and a wind speed that never goes below a minimum
    const double CH = pow(VON_KARMAN / log(c.instrument_height / c.snow_roughness), 2.0);
    const double u  = SNOW_WIND_MIN + SmoothHinge(f.wind - SNOW_WIND_MIN, SNOW_EPS_WIND);

    // Heat carried by the rain. CH_WATER is per m3, so the rain depth is converted from mm to m.
    // Rain is never colder than 0 degC, so the air temperature is floored with a smooth hinge.
    v.Qadvected  = CH_WATER * (f.rainfall * 1.0e-3) * (SmoothHinge(f.airt, c.eps_T) - Tsnow) / c.dt;   // W m-2

    v.Qsensible  = p.turb_scale * CalcSensibleHeatFlux(CH, u, f.airt, Tsnow);
    v.Qlatent    = p.turb_scale * CalcLatentHeatFlux(CH, u, f.airt, Tsnow, f.rh);
    v.Qlongwave  = CalcLongwaveFlux(c, f.airt, Tsnow, f.rh, f.prcp_obs);
    v.Qshortwave = CalcShortwaveFlux(p, f.shortrad);

    v.Qnet       = v.Qadvected + v.Qsensible + v.Qlatent + v.Qlongwave + v.Qshortwave;   // W m-2
    v.net_energy = v.Qnet * c.dt * 1.0e-6;   // MJ m-2 per timestep
}
//------------------------------------------------------------------
LayerMelt SnowPack::LayerEnergy(const SnowCfg &c, double ice, double liq, double cold, double net_energy, double cold_cap) {

    // net_energy [MJ m-2 per step] > 0 warms and melts, < 0 cools the snow.
    // Smooth version of the cold content / refreeze / melt chain in OpenAndForest::Simulate.
    const double n = c.n;
    LayerMelt r;

    // E_pos - E_neg = net_energy exactly for the softplus, so no energy is created by the split.
    r.E_pos = SmoothHinge( net_energy, SNOW_EPS_ENERGY);
    r.E_neg = SmoothHinge(-net_energy, SNOW_EPS_ENERGY);

    // Cooling builds cold content, but only up to the cap. The stored cold content is never cut,
    // a cold snow pack stays cold when the air warms up for a while.
    r.cold_room = SmoothHinge(cold_cap - cold, SNOW_EPS_ENERGY);
    r.cold_add  = SmoothMin(r.E_neg, r.cold_room, n);
    cold += r.cold_add;

    // Cold content refreezes liquid water (cold content [MJ] / LF = mm of ice).
    r.refrozen = SmoothMin(cold / SNOW_LF, liq, n);   // mm
    ice  += r.refrozen;
    liq  -= r.refrozen;
    cold -= r.refrozen * SNOW_LF;

    // Warming first removes cold content, the remaining energy melts ice.
    r.absorbed = SmoothMin(r.E_pos, cold, n);         // MJ m-2
    cold      -= r.absorbed;
    r.melt_pot = (r.E_pos - r.absorbed) / SNOW_LF;    // mm
    r.melt     = SmoothMin(r.melt_pot, ice, n);       // mm
    ice -= r.melt;
    liq += r.melt;

    r.ice = ice;
    r.liq = liq;
    r.cold = cold;
    return r;
}
//------------------------------------------------------------------
LayerDrain SnowPack::DrainLiquid(const SnowCfg &c, const SnowPar &p, double ice, double liq) {

    LayerDrain r;
    // With no ice nothing can be held, so all the liquid drains
    r.retained = SmoothMin(liq, p.max_liquid_fraction * ice, c.n);
    r.drained  = liq - r.retained;
    return r;
}
//------------------------------------------------------------------
double SnowPack::CalcSensibleHeatFlux(double CH, double u, double airt, double Tsnow) {
    return RHO_AIR * CP_AIR * CH * u * (airt - Tsnow);   // W m-2
}
//------------------------------------------------------------------
double SnowPack::CalcLatentHeatFlux(double CH, double u, double airt, double Tsnow, double rh) {

    // Magnus equation (Pa)
    auto esat = [](double T) { return 611.2 * exp(17.67 * T / (T + 243.5)); };

    // Specific humidities of the air and of the snow surface
    double qa = (rh / 100.0) * 0.622 * esat(airt)  / SNOW_PRESSURE;
    double qs =                0.622 * esat(Tsnow) / SNOW_PRESSURE;

    return RHO_AIR * SNOW_L_SUBL * CH * u * (qa - qs);   // W m-2
}
//-------------------------------------------------------------------------------
double SnowPack::CalcLongwaveFlux(const SnowCfg &c, double airt, double Tsnow, double rh, double prcp) {
    constexpr double eps_n    = 0.05;   // Width of the smooth clamps on the cloud fraction
    constexpr double rh_min   = 1.0;    // [%] Keeps the 1/7 power in Brutsaert differentiable
    constexpr double rh_dry   = 60.0;   // [%] Cloud fraction from humidity is 0 at this RH
    constexpr double rh_wet   = 100.0;  // [%] and 1 at this RH
    constexpr double prcp_w   = 0.1;    // [mm h-1] Precipitation rate where the precipitation cloud factor is 0.5
    constexpr double cloud_k  = 0.84;   // Unsworth-Monteith cloud coefficient

    double Ta = airt + 273.15;
    double Ts = Tsnow + 273.15;

    // Clear-sky emissivity, Brutsaert. Vapour pressure in hPa from the Magnus equation.
    double rh_eff   = rh_min + SmoothHinge(rh - rh_min, 0.1);
    double ea_hpa   = (rh_eff / 100.0) * 6.112 * exp(17.67 * airt / (airt + 243.5));
    double eps_clear = 1.24 * pow(ea_hpa / Ta, 1.0 / 7.0);

    // Cloud fraction from humidity: smooth clamp of (rh - rh_dry)/(rh_wet - rh_dry) to [0,1]
    double x     = (rh - rh_dry) / (rh_wet - rh_dry);
    double N_rh  = 1.0 - SmoothHinge(1.0 - SmoothHinge(x, eps_n), eps_n);

    // Precipitation means overcast. prcp is mm per timestep, converted to mm h-1.
    double p_rate = SmoothHinge(prcp, 1.0e-6) * 3600.0 / c.dt;
    double N_p    = p_rate * p_rate / (p_rate * p_rate + prcp_w * prcp_w);

    // Either source can make the sky cloudy
    double N = 1.0 - (1.0 - N_rh) * (1.0 - N_p);

    double eps_air = eps_clear * (1.0 - cloud_k * N) + cloud_k * N;
    double LW_in  = eps_air * STEFAN_B * pow(Ta, 4);
    double LW_out = SNOW_EMISSIVITY * STEFAN_B * pow(Ts, 4);
    return LW_in - LW_out;   // W m-2
}
//-------------------------------------------------------------------------------
double SnowPack::CalcShortwaveFlux(const SnowPar &p, double shortrad) {
    // Flat surface. Terrain and solar geometry can be added later.
    return (1.0 - p.albedo) * shortrad;   // W m-2
}
//-------------------------------------------------------------------------------
long SnowDateKey(size_t year, size_t month, size_t day, size_t hour) {
    return (long)year * 1000000L + (long)month * 10000L + (long)day * 100L + (long)hour;
}
//-------------------------------------------------------------------------------
bool ReadObsSwe(const string &file, const vector<long> &keys, vector<double> &obs, SweReadStats &st) {

    st = SweReadStats();
    obs.assign(keys.size(), NAN);

    std::unordered_map<long, size_t> index;
    for (size_t i = 0; i < keys.size(); i++) index[keys[i]] = i;

    ifstream f(file.c_str());
    if (!f.is_open()) return false;
    st.opened = true;

    string line;
    bool first = true;
    while (std::getline(f, line)) {
        for (char &ch : line) if (ch == '\r' || ch == ',' || ch == ';') ch = ' ';
        std::istringstream iss(line);
        string tok_date, tok_val;
        if (!(iss >> tok_date)) continue;          // Empty line
        if (tok_date[0] == '#') continue;          // Comment

        bool is_key = tok_date.size() == 10 && tok_date.find_first_not_of("0123456789") == string::npos;
        if (first) {
            first = false;
            if (!is_key) { st.header = true; continue; }
        }
        st.lines++;
        if (!is_key || !(iss >> tok_val)) { st.bad++; continue; }

        char *end = NULL;
        double v = strtod(tok_val.c_str(), &end);
        bool valid = (end != tok_val.c_str() && *end == '\0' && std::isfinite(v) && v >= 0.0);

        auto it = index.find(atol(tok_date.c_str()));
        if (it == index.end()) { st.outside++; continue; }
        if (!valid) { st.missing++; continue; }
        obs[it->second] = v;
        st.matched++;
    }
    return true;
}
//-------------------------------------------------------------------------------
SweScore ScoreSwe(const vector<double> &obs, const vector<double> &sim, size_t from, size_t to) {

    SweScore r;
    to = std::min(to, std::min(obs.size(), sim.size()));
    double so = 0.0, ss = 0.0;
    for (size_t i = from; i < to; i++) {
        if (!std::isfinite(obs[i]) || !std::isfinite(sim[i])) continue;
        so += obs[i]; ss += sim[i]; r.n++;
    }
    if (r.n == 0) return r;

    r.mean_obs = so / r.n;
    r.mean_sim = ss / r.n;
    double sse = 0.0, sso = 0.0, sss = 0.0, sos = 0.0;
    for (size_t i = from; i < to; i++) {
        if (!std::isfinite(obs[i]) || !std::isfinite(sim[i])) continue;
        double e = sim[i] - obs[i];
        double dobs = obs[i] - r.mean_obs, dsim = sim[i] - r.mean_sim;
        sse += e * e; sso += dobs * dobs; sss += dsim * dsim; sos += dobs * dsim;
    }
    r.bias = r.mean_sim - r.mean_obs;
    r.rmse = sqrt(sse / r.n);
    if (sso > 0.0) r.nse = 1.0 - sse / sso;
    if (sso > 0.0 && sss > 0.0) r.corr = sos / sqrt(sso * sss);
    return r;
}
//-------------------------------------------------------------------------------
long PeakIndex(const vector<double> &x, size_t from, size_t to) {
    long best = -1;
    to = std::min(to, x.size());
    for (size_t i = from; i < to; i++) {
        if (!std::isfinite(x[i])) continue;
        if (best < 0 || x[i] > x[best]) best = (long)i;
    }
    return best;
}
//-------------------------------------------------------------------------------
long MeltOutIndex(const vector<double> &x, size_t from, size_t to, long peak, double limit) {
    if (peak < 0) return -1;
    to = std::min(to, x.size());
    for (size_t i = std::max(from, (size_t)peak); i < to; i++) {
        if (std::isfinite(x[i]) && x[i] < limit) return (long)i;
    }
    return -1;
}
//-------------------------------------------------------------------------------
