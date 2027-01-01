/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     snowpack_test.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Tests the one-layer snowpack model and its energy-balance behavior.

********************************************************************************/

#include "Drm.h"
#include <random>

static int n_checks = 0;
static int n_failed = 0;
static const double SNOW_LF_TEST = HEAT_FUSION * 1.0e-3;   // [MJ per mm w.e.]

static void Check(bool ok, const char *what) {
    n_checks++;
    if (!ok) n_failed++;
    printf("  [%s] %s\n", ok ? "ok" : "FAIL", what);
}
static void CheckSmall(double value, double limit, const char *what) {
    char buf[300];
    snprintf(buf, sizeof buf, "%s: %.3e (limit %.1e)", what, value, limit);
    Check(std::isfinite(value) && value <= limit, buf);
}

static double Output(const SnowCfg &c, const SnowPar &p, const SnowForcing &f, const SnowState &s, int k) {
    SnowStep v; SnowState s1;
    SnowPack::Step(c, p, f, s, v, s1);
    switch (k) { case 0: return s1.ice; case 1: return s1.liq; case 2: return s1.cold; default: return v.outflow; }
}

int main() {
    GlobalConfig g;
    g.dt = 3600;
    g.smooth_snow_n = 100.0;
    g.smooth_snow_eps = 0.03;
    SnowPack sp(&g);
    sp.par.max_liquid_fraction = 0.05;
    const SnowCfg c = sp.MakeCfg();
    const SnowPar p = sp.par;

    std::mt19937 rng(1);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    printf("Purity\n");
    {
        bool ok = true;
        SnowState s = {10, 0.3, 0.2};
        for (int i = 0; i < 2000; i++) {
            SnowForcing f = {U(rng), U(rng), U(rng), -10 + 20 * U(rng), 800 * U(rng), 100 * U(rng), 8 * U(rng)};
            SnowState a = s, b, a2, al = s;
            SnowStep v1, v2, v3;
            SnowPack::Step(c, p, f, a, v1, b);
            SnowPack::Step(c, p, f, a, v2, a2);
            SnowPack::Step(c, p, f, al, v3, al);
            if (memcmp(&b, &a2, sizeof b) != 0 || memcmp(&al, &b, sizeof b) != 0 || memcmp(&a, &s, sizeof s) != 0) ok = false;
            s = b;
        }
        Check(ok, "repeatable, input state untouched, s1 may alias s0");
        SnowState s0 = {20, 1, 0.1}, w1, w2; SnowStep v;
        SnowForcing f = {0.2, 0.1, 0.3, -1, 100, 80, 3};
        sp.StepForward(f, s0, v, w1);
        SnowPack::Step(c, p, f, s0, v, w2);
        Check(memcmp(&w1, &w2, sizeof w1) == 0, "StepForward wrapper equals the static Step");
    }

    printf("Long random run, 26000 hourly steps\n");
    {
        SnowState s = {0, 0, 0};
        double max_mass = 0, min_ice = 1e9, min_liq = 1e9, min_cold = 1e9, max_over_cap = 0, max_liq_excess = 0;
        double max_swe = 0, in = 0, out = 0, max_cold = 0;
        bool finite = true;
        for (int t = 0; t < 26000; t++) {
            double season = sin(2 * M_PI * t / 8760.0);
            double day = sin(2 * M_PI * t / 24.0);
            double airt = 12.0 * season - 2.0 + 4.0 * day + 4.0 * (U(rng) - 0.5);
            double rain = (U(rng) < 0.10 && airt > 0.5) ? 2.0 * U(rng) : 0.0;
            double snow = (U(rng) < 0.10 && airt < 0.5) ? 2.0 * U(rng) : 0.0;
            double sw = std::max(0.0, 600.0 * (0.6 + 0.4 * season) * day) * U(rng);
            SnowForcing f = {snow, rain, snow + rain, airt, sw, 20 + 80 * U(rng), 0.5 + 6 * U(rng)};
            SnowStep v; SnowState s1;
            double swe0 = s.ice + s.liq;
            SnowPack::Step(c, p, f, s, v, s1);
            double swe1 = s1.ice + s1.liq;
            in += snow + rain; out += v.outflow;
            max_mass = std::max(max_mass, fabs(swe1 - (swe0 + snow + rain - v.outflow)));
            min_ice = std::min(min_ice, s1.ice); min_liq = std::min(min_liq, s1.liq); min_cold = std::min(min_cold, s1.cold);
            max_swe = std::max(max_swe, swe1); max_cold = std::max(max_cold, s1.cold);
            if (s1.cold > s.cold) max_over_cap = std::max(max_over_cap, s1.cold - std::max(v.cold_cap, s.cold));
            max_liq_excess = std::max(max_liq_excess, s1.liq - p.max_liquid_fraction * s1.ice);
            if (!std::isfinite(swe1) || !std::isfinite(s1.cold) || !std::isfinite(v.outflow) || !std::isfinite(v.Qnet)) finite = false;
            s = s1;
        }
        printf("  precip %.0f mm, outflow %.0f mm, final SWE %.0f mm, max SWE %.0f mm, max cold %.2f MJ m-2\n",
               in, out, s.ice + s.liq, max_swe, max_cold);
        CheckSmall(max_mass, 1e-9, "mass balance dSWE = precip - outflow");
        Check(finite, "all values finite");
        Check(min_ice >= 0.0 && min_liq >= 0.0, "ice and liquid never negative");
        CheckSmall(-min_cold, 1e-12, "cold content never negative");
        CheckSmall(max_over_cap, 2e-3, "cold content added above the cap");
        CheckSmall(max_liq_excess, 1e-12, "liquid never above the retention capacity after a step");
    }

    printf("Empty pack\n");
    {
        SnowState s = {0, 0, 0};
        double max_ice = 0, max_liq = 0, max_cold = 0;
        for (int t = 0; t < 8000; t++) {
            // Warm and humid, with some rain
            double rain = (t % 17 == 0) ? 1.5 : 0.0;
            SnowForcing f = {0.0, rain, rain, 4 + 8 * sin(t * 0.26), 300, 90, 3};
            SnowStep v; SnowState s1;
            SnowPack::Step(c, p, f, s, v, s1); s = s1;
            max_ice = std::max(max_ice, s.ice); max_liq = std::max(max_liq, s.liq); max_cold = std::max(max_cold, s.cold);
        }
        CheckSmall(max_ice, 0.0, "no ice appears on bare ground");
        CheckSmall(max_liq, 0.0, "rain on bare ground is not held");
        CheckSmall(max_cold, 5e-3, "cold content of an empty pack");
    }

    printf("Latent heat is an energy term only\n");
    {
        // Cold clear day: latent heat takes energy from the snow, but no snow mass is removed
        SnowState s = {100, 2, 0.5};
        double swe0 = s.ice + s.liq, min_qlat = 1e9, outflow = 0;
        for (int t = 0; t < 24; t++) {
            double sw = std::max(0.0, 400.0 * sin(2 * M_PI * (t - 6) / 24.0));
            SnowForcing f = {0, 0, 0, -8, sw, 60, 2};
            SnowStep v; SnowState s1;
            SnowPack::Step(c, p, f, s, v, s1);
            min_qlat = std::min(min_qlat, v.Qlatent); outflow += v.outflow; s = s1;
        }
        printf("  cold clear day: most negative latent heat flux %.1f W m-2, SWE %.3f -> %.3f mm\n", min_qlat, swe0, s.ice + s.liq);
        Check(min_qlat < -1.0, "latent heat flux is negative (energy loss) on a cold clear day");
        CheckSmall(fabs((s.ice + s.liq) - swe0 + outflow), 1e-9, "SWE is conserved when there is no precipitation, melt stays in the pack");

        // Warm humid hour: the latent heat adds to the energy and to the melt
        SnowState s2 = {50, 0, 0};
        SnowForcing f2 = {0, 0, 0, 8, 100, 90, 4};
        SnowStep v; SnowState s3;
        SnowPack::Step(c, p, f2, s2, v, s3);
        printf("  warm humid hour: Qlatent %.1f W m-2, Qnet %.1f W m-2, melt %.3f mm\n", v.Qlatent, v.Qnet, v.m.melt);
        Check(v.Qlatent > 0, "latent heat flux is positive (energy gain) in warm humid air");
        CheckSmall(fabs(v.Qnet - (v.Qadvected + v.Qsensible + v.Qlatent + v.Qlongwave + v.Qshortwave)), 1e-9, "Qnet is the sum of the five fluxes");
        CheckSmall(fabs(v.m.melt - v.net_energy / SNOW_LF_TEST) / v.m.melt, 5e-3, "melt equals net energy / latent heat of fusion");
    }

    printf("Radiation\n");
    {
        SnowState s = {50, 1, 0.2};
        SnowForcing a = {0.0, 0.0, 1.0, -2, 100, 70, 3};
        SnowForcing b = {1.5, 0.0, 1.0, -2, 100, 70, 3};   // other corrected snowfall, same observed precipitation
        SnowForcing d = {0.0, 0.0, 0.0, -2, 100, 70, 3};   // no observed precipitation
        SnowStep va, vb, vd; SnowState s1;
        SnowPack::Step(c, p, a, s, va, s1);
        SnowPack::Step(c, p, b, s, vb, s1);
        SnowPack::Step(c, p, d, s, vd, s1);
        Check(va.Qlongwave == vb.Qlongwave, "longwave does not depend on the corrected snowfall");
        Check(va.Qlongwave > vd.Qlongwave + 1.0, "longwave increases with the observed precipitation (cloud cover)");
    }

    printf("Observed SWE file and scores\n");
    {
        const char *fname = "snowpack_test_obs.txt";
        {
            ofstream f(fname);
            f << "date\tswe_obs\r\n";
            f << "# a comment\r\n";
            f << "2022090100\t0\r\n";
            f << "2022090101\t10.5\r\n";
            f << "2022090102\tNA\r\n";
            f << "2022090103\t-9999\r\n";
            f << "2022090104\t30\r\n";
            f << "2099010100\t5\r\n";
            f << "\r\n";
            f << "garbage line\r\n";
            f << "2022090105\t3,5\r\n";
        }
        vector<long> keys = {2022090100L, 2022090101L, 2022090102L, 2022090103L, 2022090104L, 2022090105L, 2022090106L};
        vector<double> obs; SweReadStats st;
        bool opened = ReadObsSwe(fname, keys, obs, st);
        remove(fname);
        Check(opened && st.header, "file opened and the header is recognised");
        Check(st.lines == 8 && st.matched == 4 && st.missing == 2 && st.outside == 1 && st.bad == 1,
              "lines counted: 4 used (including CRLF and a comma value), 2 missing (NA, negative), 1 outside, 1 not readable");
        Check(obs[0] == 0.0 && obs[1] == 10.5 && obs[4] == 30.0 && std::isnan(obs[2]) && std::isnan(obs[3]) && std::isnan(obs[6]),
              "values are placed by date and missing values are NaN");
        SweReadStats st2;
        vector<double> obs2;
        Check(!ReadObsSwe("a_file_that_does_not_exist.txt", keys, obs2, st2) && !st2.opened, "a missing file is reported, not a crash");

        // Scores with known answers
        vector<double> o = {1, 2, 3, 4, NAN, 6}, s = {2, 3, 4, 5, 100, 7};
        SweScore sc = ScoreSwe(o, s, 0, o.size());
        Check(sc.n == 5 && fabs(sc.bias - 1.0) < 1e-12 && fabs(sc.rmse - 1.0) < 1e-12 && fabs(sc.corr - 1.0) < 1e-12,
              "a series that is the observation plus 1 gives bias 1, RMSE 1, correlation 1, and NaN is skipped");
        SweScore perfect = ScoreSwe(o, o, 0, o.size());
        Check(fabs(perfect.nse - 1.0) < 1e-12 && perfect.bias == 0.0 && perfect.rmse == 0.0, "the observation against itself gives NSE 1");
        vector<double> mean_sim(o.size(), 3.2);   // the mean of the valid observations
        SweScore m = ScoreSwe(o, mean_sim, 0, o.size());
        Check(fabs(m.nse) < 1e-12, "the mean of the observations gives NSE 0");
        SweScore none = ScoreSwe({NAN, NAN}, {1, 2}, 0, 2);
        Check(none.n == 0 && std::isnan(none.rmse), "no valid pairs gives n = 0 and NaN");

        vector<double> curve = {0, 5, 20, 40, 30, 10, 0.5, 0.2, 2};
        long pk = PeakIndex(curve, 0, curve.size());
        Check(pk == 3, "peak index");
        Check(MeltOutIndex(curve, 0, curve.size(), pk, 1.0) == 6, "melt-out is the first index after the peak below the limit");
        Check(MeltOutIndex(curve, 0, 5, pk, 1.0) == -1 && PeakIndex({NAN, NAN}, 0, 2) == -1, "no melt-out or peak gives -1");
        CheckSmall(fabs((double)SnowDateKey(2022, 9, 1, 5) - 2022090105.0), 0.0, "date key");
    }

    printf("Finite difference scan, derivatives with two step sizes must agree\n");
    {
        struct Case { SnowState s; SnowForcing f; const char *label; } cases[] = {
            {{80, 2.0, 0.5}, {0.5, 0.0, 0.5, -2.0, 200.0, 80.0, 3.0}, "cold snowy"},
            {{80, 2.0, 0.5}, {0.0, 1.0, 1.0, 4.0, 500.0, 90.0, 4.0}, "warm rain on snow"},
            {{3, 0.0, 0.05}, {0.0, 0.0, 0.0, 3.0, 600.0, 60.0, 2.0}, "thin melting pack"},
            {{0.2, 0.0, 0.0}, {0.0, 0.0, 0.0, -5.0, 100.0, 50.0, 1.0}, "almost empty, cold"},
            {{0, 0.0, 0.0}, {0.0, 0.0, 0.0, 1.0, 300.0, 60.0, 2.0}, "empty pack"},
        };
        double overall = 0;
        for (auto &cs : cases) {
            SnowState s = cs.s; SnowForcing f = cs.f; SnowPar pp = p;
            struct Var { const char *name; double lo, hi; double *x; } vars[] = {
                {"airt", -15, 15, &f.airt}, {"shortrad", 0, 900, &f.shortrad}, {"rh", 0, 100, &f.rh}, {"wind", 0, 10, &f.wind},
                {"snowfall", 0, 3, &f.snowfall}, {"rainfall", 0, 3, &f.rainfall}, {"prcp_obs", 0, 3, &f.prcp_obs},
                {"ice", 0, 150, &s.ice}, {"liq", 0, 8, &s.liq}, {"cold", 0, 8, &s.cold},
                {"albedo", 0.5, 0.95, &pp.albedo}, {"turb_scale", 0, 3, &pp.turb_scale}, {"max_liquid_fraction", 0, 0.1, &pp.max_liquid_fraction},
            };
            double worst = 0; const char *worst_name = "";
            for (auto &v : vars) {
                double orig = *v.x; int N = 800;
                for (int i = 0; i <= N; i++) {
                    double x = v.lo + (v.hi - v.lo) * (i + 0.37) / (N + 0.74);
                    double h1 = 1e-8 * (1 + fabs(x)), h2 = 1e-6 * (1 + fabs(x));
                    for (int k = 0; k < 4; k++) {
                        *v.x = x + h1; double a1 = Output(c, pp, f, s, k);
                        *v.x = x - h1; double b1 = Output(c, pp, f, s, k);
                        *v.x = x + h2; double a2 = Output(c, pp, f, s, k);
                        *v.x = x - h2; double b2 = Output(c, pp, f, s, k);
                        double g1 = (a1 - b1) / (2 * h1), g2 = (a2 - b2) / (2 * h2);
                        double rel = fabs(g1 - g2) / (1.0 + fabs(g1));
                        if (!std::isfinite(rel)) rel = 1e9;
                        if (rel > worst) { worst = rel; worst_name = v.name; }
                    }
                }
                *v.x = orig;
            }
            printf("  %-28s worst disagreement %.2e (%s)\n", cs.label, worst, worst_name);
            overall = std::max(overall, worst);
        }
        CheckSmall(overall, 1e-3, "largest derivative disagreement over all cases, inputs, states and parameters");
    }

    printf("\n%d checks, %d failed\n", n_checks, n_failed);
    return n_failed == 0 ? 0 : 1;
}
