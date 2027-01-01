/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Adjoint.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Computes objective-function gradients using a discrete adjoint of the model.

********************************************************************************/


#include "Drm.h"
#include <chrono>

namespace {

// Physical parameters used by the model (the station weights are handled separately)
enum PIdx {
	P_WET, P_DRY, P_LRP, P_RC, P_SC, P_SRC, P_SSC, P_RS, P_RT,
	P_THRF, P_THRM, P_RE, P_DDF, P_MLF,
	P_SLET, P_THRET, P_SWSL, P_SWTHR, P_SCAL,
	P_PW, P_K, P_H, P_FC, P_BETA, P_SLDR, P_THRDR, P_PERC, P_KLZ, P_KR,
	P_RADF,
	NP
};

struct Cfg {
	size_t Sp, Sa;          // Number of precipitation and air temperature stations
	size_t T;               // Number of timesteps
	double dt, dtf;         // Timestep [s] and timestep in days
	bool   dry_off;         // LAPSE_PRCP_DRY_OFF
	double eps_f, w_f;      // SMOOTH_FORCING_EPS and SMOOTH_FORCING_WIDTH
	double w_lapse;         // SMOOTH_LAPSE_WIDTH
	double eps_snow, n_snow;
	double n_caps, pow_eps;
	double eps_soil;        // SMOOTH_EPS
	double w_etpot;         // SMOOTH_ETPOT_WIDTH
	bool   simple_routing;
	bool   use_rad;         // Radiation melt term (SHORTRADDATAFILE is set)
	double catchment_area;  // km2
};

struct Par {
	double v[NP];
	double wp[MAX_STATIONS], wa[MAX_STATIONS];
};

struct Grad {
	double g[NP];
	double gwp[MAX_STATIONS], gwa[MAX_STATIONS];
	void clear() { for(double &x : g) x = 0.0; for(double &x : gwp) x = 0.0; for(double &x : gwa) x = 0.0; }
};

struct Cell {
	double area, landFr, lakeFr, resFr, af;
	double dzp[MAX_STATIONS], dza[MAX_STATIONS];   // Cell elevation minus station elevation
	const double *rad;                             // Radiation of the cell [MJ m-2 day-1] per timestep, NULL when not used
};

struct St { double ice, liq, cold, sm, lr, lz; };

// All intermediate values of one gridcell timestep (the "tape").
struct Step {
	St s0;
	double ps[MAX_STATIONS], cs[MAX_STATIONS], vv[MAX_STATIONS], Ta[MAX_STATIONS];
	double Dw, dDw, praw, wl, lapse, Da, dDa, airt;
	double rf, rain0, snow0, rain, snow, prcp;
	double rad;                                    // Radiation at this timestep, 0 when not used
	double ice1, liq1, hc, cold1, rfz, ice2, liq2, cold2, hm, mpot, ab, cold3, m1, melt, liq3, ice3, bnd, ret, rainmelt, liq4, swe;
	double drf, direct, rmm;
	double x, frac, sm_tmp, ov, dUZ_soil, sm1pre, sm1;
	double sigA, retv, wsw, sigS, ETpot, smfc, et, sm2pre, sm2, dUZ;
	double lr1, pm, lr2pre, lr2, x2, spw, Qpot, Q, lr3pre, lr3;
	double of_out, perc3, lake_out, inflow, inflow_mm, lz1, etl_pot, etl, lz2pre, lz2, Qlz, lz3, lz_out, res_out, runoff;
	bool sm1_clamped, retv_clamped, et_capped, sm2_capped, lr2_clamped, lr3_clamped, lz2_clamped, lz_cap, lz_active, frac_capped;
};

//--------------------------------------------------------------------------------------------------
// Derivatives of the smooth building blocks in Drm.h (SmoothHinge, SmoothMin, SmoothPow, Sigmoid)

// d SmoothHinge(x,eps) / dx
inline double dHinge(double x, double eps) {
	if(eps <= 0.0) return x > 0.0 ? 1.0 : 0.0;
	double z = x / eps;
	if(z > 30.0)  return 1.0;
	if(z < -30.0) return exp(z);
	return 1.0 / (1.0 + exp(-z));
}

// Partial derivatives of f = SmoothMin(a,b,n) with respect to a and b. Both a and b are >= 0 in the model.
// At a = 0 (or b = 0) the model returns 0, but f ~ a for a small, so the derivative is the right-hand limit.
inline void dMin(double a, double b, double n, double f, double &fa, double &fb) {
	if(n <= 0.0) {
		if(a < b) { fa = 1.0; fb = 0.0; } else { fa = 0.0; fb = 1.0; }
		return;
	}
	fa = 0.0; fb = 0.0;
	if(a < 0.0 || b < 0.0) return;
	if(a == 0.0 && b == 0.0) return;
	if(a == 0.0) { fa = 1.0; return; }
	if(b == 0.0) { fb = 1.0; return; }
	fa = pow(f / a, n + 1.0);
	fb = pow(f / b, n + 1.0);
}

// Partial derivatives of SmoothPow(x,p,d) with respect to x and p
inline void dPow(double x, double p, double d, double &fx, double &fp) {
	if(d > 0.0) {
		double u = x + d;
		fx = p * pow(u, p - 1.0);
		fp = pow(u, p) * log(u) - pow(d, p) * log(d);
	} else if(x > 0.0) {
		fx = p * pow(x, p - 1.0);
		fp = pow(x, p) * log(x);
	} else {
		fx = 0.0; fp = 0.0;
	}
}

//--------------------------------------------------------------------------------------------------
// One gridcell, one timestep forward. Mirrors GridCell::interpolateForcings (USE_INVDIST 0), calcRainFraction,
// OpenAndForest::Simulate, GridCell::calcETpot / calcActualET, Lake, Reservoir and LowerZone::Simulate
// with the smoothed options switched on.
void StepForward(const Cfg &c, const Par &p, const Cell &cell, const double * const *pp, const double * const *ta,
                 size_t t, const St &s0, Step &v, St &s1) {

	v.s0 = s0;

	// ---- Precipitation interpolation
	double Sw = 0.0, num = 0.0;
	for(size_t s = 0; s < c.Sp; s++) {
		double p0  = pp[s][t];
		double adj = cell.dzp[s] * p.v[P_LRP] / 100.0;
		double cs  = 1.0;
		if(c.dry_off) cs = p0 * p0 / (p0 * p0 + c.w_f * c.w_f);
		double vv  = p0 + cs * adj;
		double ps  = SmoothHinge(vv, c.eps_f);
		v.cs[s] = cs;  v.vv[s] = vv;  v.ps[s] = ps;
		Sw  += p.wp[s];
		num += p.wp[s] * ps;
	}
	v.Dw  = SafeDenominator(Sw);
	v.dDw = (Sw > 1e-12) ? 1.0 : 0.0;
	v.praw = num / v.Dw;

	// ---- Air temperature lapse rate (blend of wet and dry), then air temperature interpolation
	double P = v.praw > 0.0 ? v.praw : 0.0;
	v.wl    = P * P / (P * P + c.w_lapse * c.w_lapse);
	v.lapse = p.v[P_DRY] + v.wl * (p.v[P_WET] - p.v[P_DRY]);

	double Sa = 0.0; num = 0.0;
	for(size_t s = 0; s < c.Sa; s++) {
		double Ta = ta[s][t] - (cell.dza[s] * v.lapse / 1000.0);
		v.Ta[s] = Ta;
		num += p.wa[s] * Ta;
		Sa  += p.wa[s];
	}
	v.Da  = SafeDenominator(Sa);
	v.dDa = (Sa > 1e-12) ? 1.0 : 0.0;
	v.airt = num / v.Da;

	// ---- Rain / snow split and precipitation correction
	v.rf    = Sigmoid(v.airt, p.v[P_RS], p.v[P_RT]);
	v.rain0 = v.rf * v.praw;
	v.snow0 = v.praw - v.rain0;
	v.rain  = v.rain0 * (p.v[P_RC] + p.v[P_SRC] * v.rain0);
	v.snow  = v.snow0 * (p.v[P_SC] + p.v[P_SSC] * v.snow0);
	v.prcp  = v.rain + v.snow;

	// ---- Snow routine (OpenAndForest::Simulate, smooth_snow = 1)
	v.ice1 = s0.ice + v.snow;
	v.liq1 = s0.liq + v.rain;
	v.hc    = SmoothHinge(p.v[P_THRF] - v.airt, c.eps_snow);
	v.cold1 = s0.cold + v.ice1 * p.v[P_DDF] * p.v[P_RE] * v.hc * c.dtf;
	v.rfz   = SmoothMin(v.cold1, v.liq1, c.n_snow);
	v.ice2  = v.ice1 + v.rfz;
	v.liq2  = v.liq1 - v.rfz;
	v.cold2 = v.cold1 - v.rfz;
	v.hm    = SmoothHinge(v.airt - p.v[P_THRM], c.eps_snow);
	v.rad   = c.use_rad ? cell.rad[t] : 0.0;
	v.mpot  = (p.v[P_DDF] + p.v[P_RADF] * v.rad) * v.hm * c.dtf;
	v.ab    = SmoothMin(v.mpot, v.cold2, c.n_snow);
	v.cold3 = v.cold2 - v.ab;
	v.m1    = v.mpot - v.ab;
	v.melt  = SmoothMin(v.m1, v.ice2, c.n_snow);
	v.liq3  = v.liq2 + v.melt;
	v.ice3  = v.ice2 - v.melt;
	v.bnd   = p.v[P_MLF] * v.ice3;
	v.ret   = SmoothMin(v.liq3, v.bnd, c.n_snow);
	v.rainmelt = v.liq3 - v.ret;
	v.liq4  = v.ret;
	v.swe   = v.ice3 + v.liq4;

	// ---- Direct runoff
	v.drf = 0.0;
	if(v.rainmelt > p.v[P_THRDR]) {
		double fr = p.v[P_SLDR] * (v.rainmelt - p.v[P_THRDR]);
		if(fr < 0.0) fr = 0.0;
		if(fr > 1.0) fr = 1.0;
		v.drf = fr;
	}
	v.direct = v.drf * v.rainmelt;
	v.rmm    = (1.0 - v.drf) * v.rainmelt;

	// ---- Soil moisture (soil option 1: continuous drainage)
	v.x        = s0.sm / p.v[P_FC];
	v.frac     = SmoothPow(v.x, p.v[P_BETA], c.pow_eps);
	v.frac_capped = (v.frac > 1.0);
	if(v.frac_capped) v.frac = 1.0;
	v.sm_tmp   = s0.sm + v.rmm * (1.0 - v.frac);
	v.ov       = SmoothHinge(v.sm_tmp - p.v[P_FC], c.eps_soil);
	v.dUZ_soil = v.rmm * v.frac + v.ov;
	v.sm1pre   = v.sm_tmp - v.ov;
	v.sm1_clamped = (v.sm1pre < 0.0);
	v.sm1      = v.sm1_clamped ? 0.0 : v.sm1pre;

	// ---- Evapotranspiration
	v.sigA = Sigmoid(v.airt, p.v[P_SLET], p.v[P_THRET]);
	v.retv = v.sigA * p.v[P_SCAL];
	v.retv_clamped = (v.retv < 0.0);
	if(v.retv_clamped) v.retv = 0.0;
	v.wsw  = v.swe * v.swe / (v.swe * v.swe + c.w_etpot * c.w_etpot);
	v.sigS = Sigmoid(v.swe, p.v[P_SWSL], p.v[P_SWTHR]);
	v.ETpot = v.retv * (1.0 - v.wsw * v.sigS);
	v.smfc  = v.sm1 / p.v[P_FC];
	v.et    = v.ETpot * v.smfc;
	v.et_capped = (v.et > v.sm1);
	if(v.et_capped) v.et = v.sm1;
	v.sm2pre = v.sm1 - v.et;
	v.dUZ    = v.dUZ_soil;
	v.sm2_capped = (v.sm2pre > p.v[P_FC]);
	if(v.sm2_capped) {
		v.dUZ += (v.sm2pre - p.v[P_FC]);
		v.sm2 = p.v[P_FC];
	} else {
		v.sm2 = v.sm2pre;
	}

	// ---- Linear reservoir: percolation and outflow
	v.lr1 = s0.lr + v.dUZ;
	v.pm  = 0.0;
	if(v.lr1 > 0.0) v.pm = SmoothMin(v.lr1, p.v[P_PERC], c.n_caps);
	v.lr2pre = v.lr1 - v.pm;
	v.lr2_clamped = (v.lr2pre < 0.0);
	v.lr2 = v.lr2_clamped ? 0.0 : v.lr2pre;
	v.x2   = v.lr2 / p.v[P_H];
	v.spw  = SmoothPow(v.x2, p.v[P_PW], c.pow_eps);
	v.Qpot = p.v[P_K] * v.spw;
	v.Q    = SmoothMin(v.Qpot, v.lr2, c.n_caps);
	v.lr3pre = v.lr2 - v.Q;
	v.lr3_clamped = (v.lr3pre < 0.0);
	v.lr3 = v.lr3_clamped ? 0.0 : v.lr3pre;
	v.of_out = (v.direct + v.Q) * cell.landFr;
	v.perc3  = v.pm * cell.landFr;

	// ---- Lake (pass through), lower zone and reservoir
	v.lake_out = v.prcp * cell.lakeFr;
	v.res_out  = v.prcp * cell.resFr;
	v.lz_active = (cell.af > 0.0);
	if(v.lz_active) {
		v.inflow    = v.lake_out + v.perc3;
		v.inflow_mm = v.inflow / cell.af;
		v.lz1       = s0.lz + v.inflow_mm;
		v.etl_pot   = (v.ETpot * cell.lakeFr) / cell.af;
		v.etl       = SmoothMin(v.etl_pot, v.lz1, c.n_caps);
		v.lz2pre    = v.lz1 - v.etl;
		v.lz2_clamped = (v.lz2pre < 0.0);
		v.lz2       = v.lz2_clamped ? 0.0 : v.lz2pre;
		v.Qlz       = 0.0;
		if(v.lz2 > 0.0) v.Qlz = p.v[P_KLZ] * v.lz2;
		v.lz_cap    = (v.lz2 <= v.Qlz);
		if(v.lz_cap) v.Qlz = v.lz2;
		v.lz3       = v.lz2 - v.Qlz;
		v.lz_out    = v.Qlz * cell.af;
	} else {
		v.lz3 = s0.lz;
		v.lz_out = 0.0;
		v.lz_cap = false; v.lz2_clamped = false;
		v.inflow = v.inflow_mm = v.lz1 = v.etl_pot = v.etl = v.lz2pre = v.lz2 = v.Qlz = 0.0;
	}
	v.runoff = v.of_out + v.lz_out + v.res_out;

	s1.ice = v.ice3;  s1.liq = v.liq4;  s1.cold = v.cold3;
	s1.sm  = v.sm2;   s1.lr  = v.lr3;   s1.lz   = v.lz3;
}

//--------------------------------------------------------------------------------------------------
// One gridcell, one timestep backward. A holds the adjoint of the state after the step on entry and the
// adjoint of the state before the step on exit. a_runoff is d(objective)/d(runoff of this cell and step) [mm].
// Parameter adjoints are added to G (physical parameter values, not [0,1]).
void StepBackward(const Cfg &c, const Par &p, const Cell &cell, const Step &v, double a_runoff, St &A, Grad &G) {

	double fa, fb, fx, fp, dh;
	double a_prcp = 0.0, a_airt = 0.0, a_praw = 0.0, a_ETpot = 0.0, a_swe = 0.0;

	// ---- runoff = of_out + lz_out + res_out
	a_prcp += a_runoff * cell.resFr;                         // res_out = prcp * resFr

	// ---- Lower zone
	double a_lz0, a_pm = 0.0;
	if(v.lz_active) {
		double a_Qlz = a_runoff * cell.af - A.lz;            // lz_out = Qlz * af ; lz3 = lz2 - Qlz
		double a_lz2 = A.lz;
		if(v.lz_cap) {
			a_lz2 += a_Qlz;                                    // Qlz = lz2
		} else {
			a_lz2 += a_Qlz * p.v[P_KLZ];                       // Qlz = klz * lz2
			G.g[P_KLZ] += a_Qlz * v.lz2;
		}
		double a_lz2pre = v.lz2_clamped ? 0.0 : a_lz2;
		double a_lz1 = a_lz2pre;                             // lz2pre = lz1 - etl
		double a_etl = -a_lz2pre;
		dMin(v.etl_pot, v.lz1, c.n_caps, v.etl, fa, fb);    // etl = SmoothMin(etl_pot, lz1)
		double a_etl_pot = a_etl * fa;
		a_lz1 += a_etl * fb;
		a_ETpot += a_etl_pot * cell.lakeFr / cell.af;        // etl_pot = ETpot * lakeFr / af
		a_lz0 = a_lz1;                                       // lz1 = lz0 + inflow_mm
		double a_inflow = a_lz1 / cell.af;                   // inflow_mm = inflow / af
		a_prcp += a_inflow * cell.lakeFr;                    // inflow = lake_out + perc3 ; lake_out = prcp * lakeFr
		a_pm   += a_inflow * cell.landFr;                    // perc3 = pm * landFr
	} else {
		a_lz0 = A.lz;
	}

	// ---- Linear reservoir
	double a_direct = a_runoff * cell.landFr;               // of_out = (direct + Q) * landFr
	double a_lr0, a_dUZ;
	{
		double a_lr3pre = v.lr3_clamped ? 0.0 : A.lr;
		double a_Q   = a_runoff * cell.landFr - a_lr3pre;    // lr3pre = lr2 - Q
		double a_lr2 = a_lr3pre;
		dMin(v.Qpot, v.lr2, c.n_caps, v.Q, fa, fb);          // Q = SmoothMin(Qpot, lr2)
		double a_Qpot = a_Q * fa;
		a_lr2 += a_Q * fb;
		G.g[P_K] += a_Qpot * v.spw;                          // Qpot = K * spw
		double a_spw = a_Qpot * p.v[P_K];
		dPow(v.x2, p.v[P_PW], c.pow_eps, fx, fp);            // spw = SmoothPow(x2, pw)
		double a_x2 = a_spw * fx;
		G.g[P_PW] += a_spw * fp;
		a_lr2 += a_x2 / p.v[P_H];                            // x2 = lr2 / H
		G.g[P_H] += a_x2 * (-v.lr2 / (p.v[P_H] * p.v[P_H]));
		double a_lr2pre = v.lr2_clamped ? 0.0 : a_lr2;
		double a_lr1 = a_lr2pre;                             // lr2pre = lr1 - pm
		a_pm += -a_lr2pre;
		if(v.lr1 > 0.0) {                                    // pm = SmoothMin(lr1, perc)
			dMin(v.lr1, p.v[P_PERC], c.n_caps, v.pm, fa, fb);
			a_lr1 += a_pm * fa;
			G.g[P_PERC] += a_pm * fb;
		}
		a_lr0 = a_lr1;                                       // lr1 = lr0 + dUZ
		a_dUZ = a_lr1;
	}

	// ---- Evapotranspiration and the soil water after it
	double a_sm1, a_dUZ_soil = a_dUZ;
	{
		double a_sm2pre;
		if(v.sm2_capped) {                                   // dUZ += sm2pre - fc ; sm2 = fc
			a_sm2pre = a_dUZ;
			G.g[P_FC] += A.sm - a_dUZ;
		} else {
			a_sm2pre = A.sm;
		}
		a_sm1 = a_sm2pre;                                    // sm2pre = sm1 - et
		double a_et = -a_sm2pre;
		if(v.et_capped) {
			a_sm1 += a_et;                                     // et = sm1
		} else {
			a_ETpot += a_et * v.smfc;                          // et = ETpot * smfc
			double a_smfc = a_et * v.ETpot;
			a_sm1 += a_smfc / p.v[P_FC];                       // smfc = sm1 / fc
			G.g[P_FC] += a_smfc * (-v.sm1 / (p.v[P_FC] * p.v[P_FC]));
		}
	}

	// ---- ETpot = retv * (1 - wsw * sigS)
	{
		double a_retv = a_ETpot * (1.0 - v.wsw * v.sigS);
		double a_wsw  = -a_ETpot * v.retv * v.sigS;
		double a_sigS = -a_ETpot * v.retv * v.wsw;
		double den = v.swe * v.swe + c.w_etpot * c.w_etpot;
		a_swe += a_wsw * (2.0 * v.swe * c.w_etpot * c.w_etpot / (den * den));   // wsw = swe^2 / (swe^2 + w^2)
		double ds = v.sigS * (1.0 - v.sigS);                                     // sigS = Sigmoid(swe, swsl, swthr)
		a_swe += a_sigS * ds * p.v[P_SWSL];
		G.g[P_SWSL]  += a_sigS * ds * (v.swe - p.v[P_SWTHR]);
		G.g[P_SWTHR] += a_sigS * ds * (-p.v[P_SWSL]);
		if(v.retv_clamped) a_retv = 0.0;
		G.g[P_SCAL] += a_retv * v.sigA;                                          // retv = sigA * scal
		double a_sigA = a_retv * p.v[P_SCAL];
		double dsa = v.sigA * (1.0 - v.sigA);                                    // sigA = Sigmoid(airt, slet, thret)
		a_airt += a_sigA * dsa * p.v[P_SLET];
		G.g[P_SLET]  += a_sigA * dsa * (v.airt - p.v[P_THRET]);
		G.g[P_THRET] += a_sigA * dsa * (-p.v[P_SLET]);
	}

	// ---- Soil moisture (option 1)
	double a_sm0, a_rmm;
	{
		double a_sm1pre = v.sm1_clamped ? 0.0 : a_sm1;
		double a_sm_tmp = a_sm1pre;                          // sm1pre = sm_tmp - ov
		double a_ov     = -a_sm1pre;
		a_rmm = a_dUZ_soil * v.frac;                         // dUZ_soil = rmm * frac + ov
		double a_frac = a_dUZ_soil * v.rmm;
		a_ov += a_dUZ_soil;
		dh = dHinge(v.sm_tmp - p.v[P_FC], c.eps_soil);       // ov = SmoothHinge(sm_tmp - fc)
		a_sm_tmp += a_ov * dh;
		G.g[P_FC] += -a_ov * dh;
		a_sm0 = a_sm_tmp;                                    // sm_tmp = sm0 + rmm * (1 - frac)
		a_rmm += a_sm_tmp * (1.0 - v.frac);
		a_frac += -a_sm_tmp * v.rmm;
		dPow(v.x, p.v[P_BETA], c.pow_eps, fx, fp);           // frac = SmoothPow(x, beta) ; x = sm0 / fc
		if(v.frac_capped) { fx = 0.0; fp = 0.0; }
		double a_x = a_frac * fx;
		G.g[P_BETA] += a_frac * fp;
		a_sm0 += a_x / p.v[P_FC];
		G.g[P_FC] += a_x * (-v.s0.sm / (p.v[P_FC] * p.v[P_FC]));
	}

	// ---- Direct runoff
	double a_rainmelt;
	{
		double a_drf = a_direct * v.rainmelt - a_rmm * v.rainmelt;   // direct = drf * rm ; rmm = (1 - drf) * rm
		a_rainmelt   = a_direct * v.drf + a_rmm * (1.0 - v.drf);
		if(v.rainmelt > p.v[P_THRDR]) {
			double fr = p.v[P_SLDR] * (v.rainmelt - p.v[P_THRDR]);
			if(fr > 0.0 && fr < 1.0) {
				a_rainmelt += a_drf * p.v[P_SLDR];
				G.g[P_SLDR]  += a_drf * (v.rainmelt - p.v[P_THRDR]);
				G.g[P_THRDR] += a_drf * (-p.v[P_SLDR]);
			}
		}
	}

	// ---- Snow routine, reverse order
	double a_ice0, a_liq0, a_cold0, a_snow, a_rain;
	{
		double a_ice3 = A.ice + a_swe;                       // swe = ice3 + liq4
		double a_liq4 = A.liq + a_swe;
		double a_liq3 = a_rainmelt;                          // rainmelt = liq3 - ret ; liq4 = ret
		double a_ret  = -a_rainmelt + a_liq4;
		dMin(v.liq3, v.bnd, c.n_snow, v.ret, fa, fb);        // ret = SmoothMin(liq3, bnd)
		a_liq3 += a_ret * fa;
		double a_bnd = a_ret * fb;
		a_ice3 += a_bnd * p.v[P_MLF];                        // bnd = mlf * ice3
		G.g[P_MLF] += a_bnd * v.ice3;
		double a_liq2 = a_liq3;                              // liq3 = liq2 + melt ; ice3 = ice2 - melt
		double a_melt = a_liq3 - a_ice3;
		double a_ice2 = a_ice3;
		dMin(v.m1, v.ice2, c.n_snow, v.melt, fa, fb);        // melt = SmoothMin(m1, ice2)
		double a_m1 = a_melt * fa;
		a_ice2 += a_melt * fb;
		double a_mpot = a_m1;                                // m1 = mpot - ab ; cold3 = cold2 - ab
		double a_ab   = -a_m1 - A.cold;
		double a_cold2 = A.cold;
		dMin(v.mpot, v.cold2, c.n_snow, v.ab, fa, fb);       // ab = SmoothMin(mpot, cold2)
		a_mpot  += a_ab * fa;
		a_cold2 += a_ab * fb;
		G.g[P_DDF] += a_mpot * v.hm * c.dtf;                 // mpot = (DDF + RADF * rad) * hm * dtf
		G.g[P_RADF] += a_mpot * v.rad * v.hm * c.dtf;
		double a_hm = a_mpot * (p.v[P_DDF] + p.v[P_RADF] * v.rad) * c.dtf;
		dh = dHinge(v.airt - p.v[P_THRM], c.eps_snow);       // hm = SmoothHinge(airt - thrM)
		a_airt += a_hm * dh;
		G.g[P_THRM] += -a_hm * dh;
		double a_ice1  = a_ice2;                             // ice2 = ice1 + rfz ; liq2 = liq1 - rfz ; cold2 = cold1 - rfz
		double a_liq1  = a_liq2;
		double a_cold1 = a_cold2;
		double a_rfz   = a_ice2 - a_liq2 - a_cold2;
		dMin(v.cold1, v.liq1, c.n_snow, v.rfz, fa, fb);      // rfz = SmoothMin(cold1, liq1)
		a_cold1 += a_rfz * fa;
		a_liq1  += a_rfz * fb;
		a_cold0 = a_cold1;                                   // cold1 = cold0 + ice1 * DDF * RE * hc * dtf
		a_ice1 += a_cold1 * p.v[P_DDF] * p.v[P_RE] * v.hc * c.dtf;
		G.g[P_DDF] += a_cold1 * v.ice1 * p.v[P_RE] * v.hc * c.dtf;
		G.g[P_RE]  += a_cold1 * v.ice1 * p.v[P_DDF] * v.hc * c.dtf;
		double a_hc = a_cold1 * v.ice1 * p.v[P_DDF] * p.v[P_RE] * c.dtf;
		dh = dHinge(p.v[P_THRF] - v.airt, c.eps_snow);       // hc = SmoothHinge(thrF - airt)
		a_airt += -a_hc * dh;
		G.g[P_THRF] += a_hc * dh;
		a_ice0 = a_ice1;                                     // ice1 = ice0 + snow ; liq1 = liq0 + rain
		a_snow = a_ice1;
		a_liq0 = a_liq1;
		a_rain = a_liq1;
	}

	// ---- Rain / snow split
	{
		a_rain += a_prcp;                                    // prcp = rain + snow
		double a_snow2 = a_snow + a_prcp;
		double a_rain0 = a_rain * (p.v[P_RC] + 2.0 * p.v[P_SRC] * v.rain0);   // rain = rain0 * (rc + src * rain0)
		G.g[P_RC]  += a_rain * v.rain0;
		G.g[P_SRC] += a_rain * v.rain0 * v.rain0;
		double a_snow0 = a_snow2 * (p.v[P_SC] + 2.0 * p.v[P_SSC] * v.snow0);  // snow = snow0 * (sc + ssc * snow0)
		G.g[P_SC]  += a_snow2 * v.snow0;
		G.g[P_SSC] += a_snow2 * v.snow0 * v.snow0;
		a_praw += a_snow0;                                   // snow0 = praw - rain0
		a_rain0 += -a_snow0;
		double a_rf = a_rain0 * v.praw;                      // rain0 = rf * praw
		a_praw += a_rain0 * v.rf;
		double drf_ = v.rf * (1.0 - v.rf);                   // rf = Sigmoid(airt, rs, rt)
		a_airt += a_rf * drf_ * p.v[P_RS];
		G.g[P_RS] += a_rf * drf_ * (v.airt - p.v[P_RT]);
		G.g[P_RT] += a_rf * drf_ * (-p.v[P_RS]);
	}

	// ---- Air temperature interpolation and lapse rate
	{
		double a_lapse = 0.0;
		for(size_t s = 0; s < c.Sa; s++) {
			G.gwa[s] += a_airt * (v.Ta[s] - v.airt * v.dDa) / v.Da;   // airt = sum(wa * Ta) / Da
			double a_Ta = a_airt * p.wa[s] / v.Da;
			a_lapse += a_Ta * (-cell.dza[s] / 1000.0);                // Ta = T - dza * lapse / 1000
		}
		G.g[P_DRY] += a_lapse * (1.0 - v.wl);                         // lapse = dry + wl * (wet - dry)
		G.g[P_WET] += a_lapse * v.wl;
		double a_wl = a_lapse * (p.v[P_WET] - p.v[P_DRY]);
		if(v.praw > 0.0) {                                            // wl = P^2 / (P^2 + w^2), P = max(praw, 0)
			double den = v.praw * v.praw + c.w_lapse * c.w_lapse;
			a_praw += a_wl * (2.0 * v.praw * c.w_lapse * c.w_lapse / (den * den));
		}
	}

	// ---- Precipitation interpolation
	for(size_t s = 0; s < c.Sp; s++) {
		G.gwp[s] += a_praw * (v.ps[s] - v.praw * v.dDw) / v.Dw;       // praw = sum(wp * ps) / Dw
		double a_ps = a_praw * p.wp[s] / v.Dw;
		double a_vv = a_ps * dHinge(v.vv[s], c.eps_f);                // ps = SmoothHinge(vv)
		G.g[P_LRP] += a_vv * v.cs[s] * cell.dzp[s] / 100.0;           // vv = p0 + cs * dz * lrp / 100
	}

	// ---- State adjoint before the step
	A.ice = a_ice0;  A.liq = a_liq0;  A.cold = a_cold0;
	A.sm  = a_sm0;   A.lr  = a_lr0;   A.lz   = a_lz0;
}

} // end anonymous namespace

//==================================================================================================

Adjoint::Adjoint(Catchment *catchment, GlobalConfig *gconfig) {
	this->catchment = catchment;
	this->gconfig   = gconfig;
	max_forward_mismatch = 0.0;
	seconds_forward = 0.0;
	seconds_backward = 0.0;
}

Adjoint::~Adjoint() {}

//--------------------------------------------------------------------------------------------------
bool Adjoint::CheckSupported(string &reason) const {
	reason.clear();
	if(gconfig->smooth_soil != 1)          { reason = "SMOOTH_SOIL must be 1"; return false; }
	if(gconfig->smooth_etpot != 1)         { reason = "SMOOTH_ETPOT must be 1"; return false; }
	if(gconfig->smooth_lapse != 1)         { reason = "SMOOTH_LAPSE must be 1"; return false; }
	if(gconfig->smooth_caps != 1)          { reason = "SMOOTH_CAPS must be 1"; return false; }
	if(gconfig->smooth_snow != 1)          { reason = "SMOOTH_SNOW must be 1"; return false; }
	if(gconfig->smooth_rainfrac != 1)      { reason = "SMOOTH_RAINFRAC must be 1"; return false; }
	if(gconfig->smooth_forcing != 1)       { reason = "SMOOTH_FORCING must be 1"; return false; }
	if(!(gconfig->smooth_pow_eps > 0.0))   { reason = "SMOOTH_POW_EPS must be > 0"; return false; }
	if(!(gconfig->smooth_caps_n > 0.0) || !(gconfig->smooth_snow_n > 0.0)) { reason = "SMOOTH_CAPS_N and SMOOTH_SNOW_N must be > 0"; return false; }
	if(gconfig->use_invdist)               { reason = "USE_INVDIST must be 0"; return false; }
	if(gconfig->n_elevation_zones > 0)     { reason = "N_ELEVATION_ZONES must be 0"; return false; }
	if(gconfig->flownet_routing)           { reason = "FLOWNET_ROUTING must be 0"; return false; }
	if(gconfig->n_closest_stations_prcp > MAX_STATIONS || gconfig->n_closest_stations_airt > MAX_STATIONS) { reason = "too many stations"; return false; }
	return true;
}

//--------------------------------------------------------------------------------------------------
void Adjoint::SnapshotInitialStates() {
	initial_state.resize(catchment->n_gridcells);
	initial_routing_storage = catchment->routing_start_storage_mm;
	for(size_t g = 0; g < catchment->n_gridcells; g++) {
		GridCell *gc = catchment->gc[g];
		initial_state[g].ice  = gc->openandforest->ice;
		initial_state[g].liq  = gc->openandforest->liquid;
		initial_state[g].cold = gc->openandforest->cold;
		initial_state[g].sm   = gc->openandforest->initial_soil_moisture;
		initial_state[g].lr   = gc->openandforest->linres_init;
		initial_state[g].lz   = gc->lowerz->lowerzone_mm;
	}
}

void Adjoint::RestoreInitialStates() {
	if(initial_state.size() != catchment->n_gridcells)
		throw std::runtime_error("Adjoint initial states must be snapshotted before the gradient check");
	catchment->routing_start_storage_mm = initial_routing_storage;
	for(size_t g = 0; g < catchment->n_gridcells; g++) {
		GridCell *gc = catchment->gc[g];
		const State &s = initial_state[g];
		gc->openandforest->ice = s.ice;
		gc->openandforest->liquid = s.liq;
		gc->openandforest->cold = s.cold;
		gc->openandforest->initial_soil_moisture = s.sm;
		gc->openandforest->linres_init = s.lr;
		gc->lowerz->lowerzone_mm = s.lz;
	}
}

//--------------------------------------------------------------------------------------------------
bool Adjoint::ComputeGradient01(const string &str_startdate, const string &str_enddate, vector<double> &grad01, double *objective) {

	using Clock = std::chrono::steady_clock;
	string reason;
	if(!CheckSupported(reason)) {
		printf("Adjoint: unsupported settings: %s\n", reason.c_str());
		return false;
	}
	if(initial_state.size() != catchment->n_gridcells) {
		printf("Adjoint: SnapshotInitialStates() must be called after InitGridCells() and before Simulate()\n");
		return false;
	}

	GlobalParam *gp = catchment->param;
	const size_t n_all = gp->allparamlist.size();
	grad01.assign(n_all, 0.0);

	// ---- Configuration, parameters and station data
	Cfg c;
	c.Sp = gconfig->n_closest_stations_prcp;
	c.Sa = gconfig->n_closest_stations_airt;
	c.T  = gconfig->stps;
	c.dt = double(gconfig->dt);
	c.dtf = c.dt / (3600.0 * 24.0);
	c.dry_off  = gconfig->lapse_prcp_dry_off;
	c.eps_f    = gconfig->smooth_forcing_eps;
	c.w_f      = gconfig->smooth_forcing_width;
	c.w_lapse  = gconfig->smooth_lapse_width;
	c.eps_snow = gconfig->smooth_snow_eps;
	c.n_snow   = gconfig->smooth_snow_n;
	c.n_caps   = gconfig->smooth_caps_n;
	c.pow_eps  = gconfig->smooth_pow_eps;
	c.eps_soil = gconfig->smooth_eps;
	c.w_etpot  = gconfig->smooth_etpot_width;
	c.simple_routing = gconfig->simple_routing;
	c.use_rad = gconfig->use_radiation_data;
	c.catchment_area = gp->catchment_area;

	Param *pptr[NP] = {
		gp->wet_lapse_rate_airt, gp->dry_lapse_rate_airt, gp->lapse_rate_prcp, gp->rain_corr, gp->snow_corr,
		gp->slope_rain_corr, gp->slope_snow_corr, gp->rainsnow_slope, gp->rainsnow_thresh,
		gp->thresholdFreeze, gp->thresholdMelt, gp->refreezeEfficiency, gp->degreeDayFactor, gp->maxLiquidFraction,
		gp->slope_et_pot, gp->threshold_et_pot, gp->swe_slope_et_pot, gp->swe_threshold_et_pot, gp->scaling_airt_et_pot,
		gp->linres_powpar, gp->linres_K, gp->linres_Hscale, gp->field_capacity, gp->beta_sm,
		gp->slope_direct_runoff, gp->threshold_direct_runoff, gp->percolation, gp->klz, gp->linres_K_routing,
		gp->radiation_melt_factor
	};
	Par par;
	for(int i = 0; i < NP; i++) par.v[i] = pptr[i]->value;
	for(size_t s = 0; s < MAX_STATIONS; s++) { par.wp[s] = 0.0; par.wa[s] = 0.0; }
	for(size_t s = 0; s < c.Sp; s++) par.wp[s] = gp->param_prcpstatlist[s]->value;
	for(size_t s = 0; s < c.Sa; s++) par.wa[s] = gp->param_airtstatlist[s]->value;

	MetData *md = catchment->metdata;
	const double *pp[MAX_STATIONS], *ta[MAX_STATIONS];
	double zp[MAX_STATIONS], za[MAX_STATIONS];
	for(size_t s = 0; s < c.Sp; s++) { size_t idx = catchment->idx_prcp_stats[s]; pp[s] = md->prcp[idx]; zp[s] = md->prcpstats[idx]->elevation; }
	for(size_t s = 0; s < c.Sa; s++) { size_t idx = catchment->idx_airt_stats[s]; ta[s] = md->tavg[idx]; za[s] = md->tavgstats[idx]->elevation; }

	auto make_cell = [&](size_t g, Cell &cell) {
		GridCell *gc = catchment->gc[g];
		cell.area = gc->area;  cell.landFr = gc->landFraction;  cell.lakeFr = gc->lakeFraction;  cell.resFr = gc->reservoirFraction;
		cell.af = gc->lakeFraction + gc->landFraction;
		cell.rad = c.use_rad ? gc->t_shortrad : NULL;
		for(size_t s = 0; s < c.Sp; s++) cell.dzp[s] = gc->elevation - zp[s];
		for(size_t s = 0; s < c.Sa; s++) cell.dza[s] = gc->elevation - za[s];
	};

	auto initial = [&](size_t g) {
		St s;
		s.ice = initial_state[g].ice;  s.liq = initial_state[g].liq;  s.cold = initial_state[g].cold;
		s.sm  = initial_state[g].sm;   s.lr  = initial_state[g].lr;   s.lz   = initial_state[g].lz;
		return s;
	};

	const size_t T = c.T;
	const size_t ncell = catchment->n_gridcells;

	// ---- Phase 1: forward run of all gridcells, sum of the cell runoff in m3/s (before routing)
	auto t0 = Clock::now();
	vector<double> Qtot(T, 0.0);
	{
		Step v;  St s, s1;
		Cell cell;
		for(size_t g = 0; g < ncell; g++) {
			make_cell(g, cell);
			s = initial(g);
			double scale = cell.area * 0.001 / c.dt;
			for(size_t t = 0; t < T; t++) {
				StepForward(c, par, cell, pp, ta, t, s, v, s1);
				Qtot[t] += v.runoff * scale;
				s = s1;
			}
		}
	}

	// ---- Routing forward (one linear reservoir) and comparison with the model
	vector<double> Qrep(T), Rstate(T + 1, 0.0);
	Rstate[0] = initial_routing_storage;
	const double cr = c.dt / (c.catchment_area * 1000.0);
	const double Kr = par.v[P_KR];
	for(size_t t = 0; t < T; t++) {
		if(c.simple_routing) {
			Rstate[t + 1] = (Rstate[t] + cr * Qtot[t]) * (1.0 - Kr);
			Qrep[t] = Kr * (Rstate[t] + cr * Qtot[t]) / cr;
		} else {
			Qrep[t] = Qtot[t];
		}
	}
	max_forward_mismatch = 0.0;
	{
		vector<string> keys = catchment->MakeDateKeys();
		for(size_t t = 0; t < T; t++) {
			auto it = catchment->map_Qsim.find(keys[t]);
			if(it != catchment->map_Qsim.end()) max_forward_mismatch = std::max(max_forward_mismatch, fabs(it->second - Qrep[t]));
		}
	}
	seconds_forward = std::chrono::duration<double>(Clock::now() - t0).count();

	// ---- Gradient of the objective with respect to the simulated streamflow
	vector<double> lambda;
	double obj = 0.0;
	if(!catchment->CalcObjectiveGradient(str_startdate, str_enddate, lambda, &obj)) {
		printf("Adjoint: the selected objective criterion has no gradient\n");
		return false;
	}
	if(objective) *objective = obj;

	// ---- Routing backward: dL/dQtot[t] and dL/dK_routing
	t0 = Clock::now();
	vector<double> aQtot(T, 0.0);
	double gKr = 0.0;
	if(c.simple_routing) {
		double rho = 0.0;                                      // dL/dR[t] for the state after step t
		for(size_t t = T; t-- > 0; ) {
			double Rm = Rstate[t];
			aQtot[t] = lambda[t] * Kr + rho * (1.0 - Kr) * cr;
			gKr += lambda[t] * (Rm / cr + Qtot[t]) - rho * (Rm + cr * Qtot[t]);
			rho = lambda[t] * Kr / cr + rho * (1.0 - Kr);
		}
	} else {
		aQtot = lambda;
	}



	
	// ---- Phase 2: reverse sweep for every gridcell
	Grad G;  G.clear();
	G.g[P_KR] += gKr;
	{
		vector<Step> tape(T);
		Cell cell;
		for(size_t g = 0; g < ncell; g++) {
			make_cell(g, cell);
			St s = initial(g);
			St s1;
			for(size_t t = 0; t < T; t++) {
				StepForward(c, par, cell, pp, ta, t, s, tape[t], s1);
				s = s1;
			}
			double scale = cell.area * 0.001 / c.dt;
			St A = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
			for(size_t t = T; t-- > 0; ) {
				StepBackward(c, par, cell, tape[t], aQtot[t] * scale, A, G);
			}
		}
	}
	seconds_backward = std::chrono::duration<double>(Clock::now() - t0).count();

	// ---- Convert to the [0,1] parameter space: dL/dw = dL/dvalue * (max - min)
	std::map<Param*, size_t> index;
	for(size_t i = 0; i < n_all; i++) index[gp->allparamlist[i]] = i;
	for(int i = 0; i < NP; i++) {
		grad01[index[pptr[i]]] += G.g[i] * (pptr[i]->max - pptr[i]->min);
	}
	for(size_t s = 0; s < c.Sp; s++) {
		Param *w = gp->param_prcpstatlist[s];
		grad01[index[w]] += G.gwp[s] * (w->max - w->min);
	}
	for(size_t s = 0; s < c.Sa; s++) {
		Param *w = gp->param_airtstatlist[s];
		grad01[index[w]] += G.gwa[s] * (w->max - w->min);
	}
	return true;
}

//--------------------------------------------------------------------------------------------------
void Adjoint::CheckAgainstFiniteDifferences(const string &str_startdate, const string &str_enddate, double h) {

	if(initial_state.empty()) {
		if(gconfig->existStartStateFile)
			throw std::runtime_error("Adjoint initial states must be snapshotted before a warm-start gradient check");
		catchment->InitGridCells();
		SnapshotInitialStates();
	}
	GlobalParam *gp = catchment->param;
	const size_t n_all = gp->allparamlist.size();

	// Values of all parameters before the test, restored at the end.
	vector<double> saved(n_all);
	for(size_t i = 0; i < n_all; i++) saved[i] = gp->allparamlist[i]->value;

	auto objective_at = [&]() {
		RestoreInitialStates();
		catchment->Simulate();
		return catchment->CalcOneObjectiveFunction(str_startdate, str_enddate);
	};

	RestoreInitialStates();
	catchment->Simulate();
	double obj_model = catchment->CalcOneObjectiveFunction(str_startdate, str_enddate);

	vector<double> grad;
	double obj_adj = 0.0;
	if(!ComputeGradient01(str_startdate, str_enddate, grad, &obj_adj)) return;

	printf("\nCHECK_PARAMETER_GRADIENT  objective %s  period %s - %s  step h = %g in [0,1] units\n",
		EnumToString(gconfig->enum_objective_criteria), str_startdate.c_str(), str_enddate.c_str(), h);
	printf("objective value model %.10f, adjoint %.10f\n", obj_model, obj_adj);
	printf("adjoint forward replica vs model Qsim: max abs difference %.3e m3/s\n", max_forward_mismatch);
	printf("adjoint time: forward + routing %.2f s, backward %.2f s (all %lu gridcells, %lu timesteps)\n",
		seconds_forward, seconds_backward, catchment->n_gridcells, gconfig->stps);

	vector<double> fd(n_all, 0.0);
	for(size_t i = 0; i < n_all; i++) {
		Param *pr = gp->allparamlist[i];
		double range = pr->max - pr->min;
		if(range <= 0.0) continue;
		double w0 = (saved[i] - pr->min) / range;
		// Stay inside the [0,1] domain: a negative station weight or a value outside the parameter range is not a valid model.
		// Central difference in the interior, second order one-sided differences at the bounds.
		auto f_at = [&](double w) { pr->SetValueFrom01(w); double f = objective_at(); pr->value = saved[i]; return f; };
		if(w0 - h < 0.0) {
			double f1 = f_at(w0 + h), f2 = f_at(w0 + 2.0 * h);
			fd[i] = (-3.0 * obj_model + 4.0 * f1 - f2) / (2.0 * h);
		} else if(w0 + h > 1.0) {
			double f1 = f_at(w0 - h), f2 = f_at(w0 - 2.0 * h);
			fd[i] = (3.0 * obj_model - 4.0 * f1 + f2) / (2.0 * h);
		} else {
			double fp = f_at(w0 + h), fm = f_at(w0 - h);
			fd[i] = (fp - fm) / (2.0 * h);
		}
	}

	// Restore the model state for the original parameters
	for(size_t i = 0; i < n_all; i++) gp->allparamlist[i]->value = saved[i];
	objective_at();

	double max_g = 0.0;
	for(size_t i = 0; i < n_all; i++) max_g = std::max(max_g, std::max(fabs(grad[i]), fabs(fd[i])));
	printf("\n%-4s %-32s %10s %14s %14s %12s %12s\n", "nr", "parameter", "value[0,1]", "adjoint", "finite diff", "abs err", "err/max|g|");
	double worst_scaled = 0.0, worst_rel = 0.0;
	size_t n_sig = 0;
	for(size_t i = 0; i < n_all; i++) {
		Param *pr = gp->allparamlist[i];
		double range = pr->max - pr->min;
		double w0 = range > 0.0 ? (saved[i] - pr->min) / range : 0.0;
		double err = fabs(grad[i] - fd[i]);
		double scaled = max_g > 0.0 ? err / max_g : 0.0;
		worst_scaled = std::max(worst_scaled, scaled);
		if(fabs(fd[i]) > 0.01 * max_g) { worst_rel = std::max(worst_rel, err / fabs(fd[i])); n_sig++; }
		printf("%-4lu %-32s %10.5f %14.6e %14.6e %12.3e %12.3e\n", i + 1, pr->name.c_str(), w0, grad[i], fd[i], err, scaled);
	}
	printf("\nlargest gradient (abs) %.4e;  worst error relative to it %.3e;  worst relative error among the %lu gradients above 1%% of the largest: %.3e\n\n",
		max_g, worst_scaled, n_sig, worst_rel);
}
