/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Drm.h
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Declares the model's shared classes, configuration, parameters, and interfaces.

********************************************************************************/

#ifndef _DRM_H
#define _DRM_H

using namespace std;

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <time.h>
#include <string.h>
#include <fstream>
#include <iostream>
#include<map>
#include <iomanip>
#include <locale>
#include <sstream>
#include <ctime>
#include <vector>
#include <random>
#include "Matrix.h"
#include<bits/stdc++.h>
#include <filesystem>

// Version number.
#define VERSION 1.0
#define VERSION_DATE 20270101

// Maximum number of coloumns (words or tokens) in one line
#define MAX_WORDS 5000

// Maximum number of characters in a single string
#define MAX_STRING 500

// Maximum number of unique climate stations.
#define MAX_STATIONS 50

// Maximum number of nearest stations to be used in the interpolation routine 
#define MAX_NEAREST_STATIONS 20

const std::string STR_NOT_INITIALIZED = "STR_NOT_INITIALIZED_VOID9999";

#define NUM_NOT_INITIALIZED 999999999

#define MAX_NR_THREADS 500

// Maximum number of discrete levels a parameter can be divided into.
#define MAX_DISCRETE_LEVELS 50

// Maximum number of allowed timesteps
// This may still be limited by memory needs. 
#define MAX_STPS 100000

#define MAX_DAILY_PRCP 500.0  // Maximum daily precipitation in mm. Used to filter out erroneous data.


// Constants used in the Snow Energy Balance. 
#define STEFAN_B 5.67051e-8     /* Stefan-Boltzmann const in unit W/m^2K^4*/
#define SPEC_HEAT 4.2176        /* Specific heat at 0 degree Celsius J/gK */
#define DENSITY 0.99984         /* Density of water at 0 degree celsius g/cm^2 */
#define HEAT_FUSION 333.7       /* Latent heat of fusion J/g */

#define CP 1.013                /* Specific heat of moist air, J/gC */
#define CH_ICE     (2100.0e3)   /* Volumetric heat capacity (J/(m3*C) of ice (0C) */
#define CH_WATER   (4186.8e3)   /* Volumetric heat capacity (J/(m3*C) of water */
#define CH_AIR 0.24             /* Heat capacity of air (cal/g*C) */
#define AIRDENS 0.0012          /* Airdensity g/cm3 */
#define Lv 2495.45              /* Latent heat of vaporisation J/g */
#define GAMMA 0.67              /* Psychrometer constant (mb/C),page 4.4 Handbok of hydrology. Tair 1 - 15 Celsius */
#define SOL_CONST 1360          // Solar constant 1360 W/m2

#define RHO_AIR 1.25   // kg m-3
#define CP_AIR  1005.0 // J kg-1 K-1
#define VON_KARMAN 0.4          /* Von Karmans constant */

const string DELIMITER = " \n\t";
const string NUMERIC = "0123456789.-";

#ifdef _WIN32
   #define timegm(X) _mktime64(X) - timezone
   #define gmtime_r(X,Y) gmtime_s(Y,X)
#endif

#ifdef _WIN64
   #define timegm(X) _mktime64(X) - timezone
   #define gmtime_r(X,Y) gmtime_s(Y,X)
#endif



inline bool containsAlphabeticChar(const std::string& mainStr) {
    const std::string targetChars = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
    // find_first_of returns std::string::npos if no match is found
    if (mainStr.find_first_of(targetChars) != std::string::npos) {
        return true; // A target character was found
    } else {
        return false; // No target character was found
    }
}


// Supported date formats
// yyyy-mm-dd
// yyyy-mm-dd-hh
// yyyymmdd
// yyyymmddhh


// Number of objective criteria used. 
#define NR_OBJECTIVE_CRITERIA 17

enum ENUM_OBJECTIVE_CRITERIA
{
	PEARSON, 
	NSE, 
	KGE, 
	MAE,
	PEARSON_Q50, 
	NSE_Q50, 
	KGE_Q50,
	MAE_Q50,
	PEARSON_Q20, 
	NSE_Q20, 
	KGE_Q20,
	MAE_Q20,
	PER_NSE,
	RHR,
	DTW,
	DTWZ,
	DTW01
};


inline const char* EnumToString(ENUM_OBJECTIVE_CRITERIA v)
{
    switch (v)
    {
		case PEARSON:      return "PEARSON";
		case NSE:          return "NSE";
		case KGE:          return "KGE";
		case MAE:          return "MAE";
		case PEARSON_Q50:  return "PEARSON_Q50";
		case NSE_Q50:      return "NSE_Q50";
		case KGE_Q50:      return "KGE_Q50";
		case MAE_Q50:      return "MAE_Q50";
		case PEARSON_Q20:  return "PEARSON_Q20";
		case NSE_Q20:      return "NSE_20";
		case KGE_Q20:      return "KGE_20";
		case MAE_Q20:      return "MAE_20";
		case PER_NSE:      return "PER_NSE";
		case RHR:          return "RHR";
		case DTW:          return "DTW";
		case DTWZ:         return "DTWZ";
		case DTW01:        return "DTW01";
    }
    return "ERROR";
}

inline enum ENUM_OBJECTIVE_CRITERIA String2Enum(string str_enum, const string &filename = "", size_t line = 0) {
	if (str_enum.compare("PEARSON")     == 0) return ENUM_OBJECTIVE_CRITERIA::PEARSON; 
	if (str_enum.compare("NSE")         == 0) return ENUM_OBJECTIVE_CRITERIA::NSE;
	if (str_enum.compare("KGE")         == 0) return ENUM_OBJECTIVE_CRITERIA::KGE;
	if (str_enum.compare("MAE")         == 0) return ENUM_OBJECTIVE_CRITERIA::MAE;
	if (str_enum.compare("PEARSON_Q50") == 0) return ENUM_OBJECTIVE_CRITERIA::PEARSON_Q50; 
	if (str_enum.compare("NSE_Q50")     == 0) return ENUM_OBJECTIVE_CRITERIA::NSE_Q50;
	if (str_enum.compare("KGE_Q50")     == 0) return ENUM_OBJECTIVE_CRITERIA::KGE_Q50;
	if (str_enum.compare("MAE_Q50")     == 0) return ENUM_OBJECTIVE_CRITERIA::MAE_Q50;
	if (str_enum.compare("PEARSON_Q20") == 0) return ENUM_OBJECTIVE_CRITERIA::PEARSON_Q20; 
	if (str_enum.compare("NSE_Q20")     == 0) return ENUM_OBJECTIVE_CRITERIA::NSE_Q20;
	if (str_enum.compare("KGE_Q20")     == 0) return ENUM_OBJECTIVE_CRITERIA::KGE_Q20;
	if (str_enum.compare("MAE_Q20")     == 0) return ENUM_OBJECTIVE_CRITERIA::MAE_Q20;
	if (str_enum.compare("PER_NSE")     == 0) return ENUM_OBJECTIVE_CRITERIA::PER_NSE;
	if (str_enum.compare("RHR")         == 0) return ENUM_OBJECTIVE_CRITERIA::RHR;
	if (str_enum.compare("DTW")         == 0) return ENUM_OBJECTIVE_CRITERIA::DTW;
	if (str_enum.compare("DTWZ")        == 0) return ENUM_OBJECTIVE_CRITERIA::DTWZ;
	if (str_enum.compare("DTW01")       == 0) return ENUM_OBJECTIVE_CRITERIA::DTW01;

	if (!filename.empty()) {
		fprintf(stderr, "ERROR: %s:%zu: OJECTIVE_CRITERIA '%s': unknown objective\n",
		        filename.c_str(), line, str_enum.c_str());
	}
	printf("ERROR:  Something wrong with ENUM_OBJECTIVE_CRITERIA\n");
    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
	exit(EXIT_FAILURE);
	return ENUM_OBJECTIVE_CRITERIA::PEARSON;  // To void warning 
}

//------------------------------------------------------------------------------------------
enum ENUM_LANDCOVER_CLASS
{
	RESERVOIR, 
	LAKE, 
	OPENANDFOREST
};

inline const char* LCCEnumToString(ENUM_LANDCOVER_CLASS v)
{
    switch (v)
    {
		case RESERVOIR:      return "RESERVOIR";
		case LAKE:           return "LAKE";
		case OPENANDFOREST:  return "OPENANDFOREST";
    }
    return "ERROR";
}

inline enum ENUM_LANDCOVER_CLASS LCCString2Enum(string str_enum) {
	if (str_enum.compare("RESERVOIR")     == 0) return ENUM_LANDCOVER_CLASS::LAKE; 
	if (str_enum.compare("LAKE")         == 0) return ENUM_LANDCOVER_CLASS::RESERVOIR;
	if (str_enum.compare("OPENANDFOREST")         == 0) return ENUM_LANDCOVER_CLASS::OPENANDFOREST;
	printf("ERROR:  Something wrong with ENUM_LANDCOVER_CLASS\n");
    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
	exit(EXIT_FAILURE);
	return ENUM_LANDCOVER_CLASS::LAKE;  // To void warning 
}
//------------------------------------------------------------------------------------------

class GridCell;
class LandCoverClass;  // Virtual parent class 
class Reservoir;
class Lake;
class OpenAndForest;
class LowerZone;
class Station;
class Line;
class GlobalConfig;
class GlobalParam;
class Region;
class AsciiGrid;
class Catchment;
class MetData;
class Calibration;
class Mode;

//--------------------------------------------------------------------------------
// Class that handles generation of random numbers using the mersenne-twister engine
// We allocate one new RNG object within each thread, so that it is thread safe. 
class RNG {
public:
	RNG();
	~RNG();
	double getDouble();
	unsigned long int getUnsignedLongInt();
	void rng_seed();
	void rng_seed(size_t seednr);
private:
	//unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
	// Should I check for 32 or 64 bits OS?
  	mt19937_64 generator;  // mt19937 is a standard mersenne_twister_engine
};
//----------------------------------------------------------

//----------------------------------------------------------
class Xtime {
public:
    Xtime();
    ~Xtime();
    static bool isValid(std::string &);
    static void getNowString(std::string &);
    
	bool setDate(string str_date);  // Returns true if date format is OK. 
	void getDateString(char *str_buffer); 
    void setDate(int yyyy, int mm, int day, int hour, int min, int sec);
	void printDate();
    int changeDate(int dt);
    int getYear();
    int getMonth();
    int getDay();
    int getHour();
    int getMin();
    int getSec();
    int getJulianDay();
    time_t getEpoch();
    int dateDiff(Xtime *, int);
    void print(FILE *f, char *format);   // Write the current time to file descriptor f on given format
    string currentDateTime();
	bool isValid(int, int, int, int, int, int);

private:
    struct tm my_tm;
    time_t epoch;       /* Essentialy a pointer to an integer value holding EPOCH seconds.
                            After 2038 this may be a problem. */
    
    static int isLeapYear(int);
};
//----------------------------------------------------------
// Returns the value of the sigmoid function f(x) = 1/(  1 + e^(-c1*(x-c2))  )
// Evaluated so that exp() never overflows (z < 0 uses e^z / (1+e^z)). Same value as the textbook form.
inline double Sigmoid(double x, double c1, double c2) {
	double z = c1 * (x - c2);
	if (z >= 0.0) return 1 / ( 1 + exp(-z) );
	double e = exp(z);
	return e / (1.0 + e);
}
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// Guard against division by zero when a sum of (non-negative) weights is 0. Identical to s for any normal sum.
inline double SafeDenominator(double s) {
	return s > 1e-12 ? s : 1e-12;
}
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// pow(x,p) for x >= 0. With d > 0 it becomes pow(x+d,p) - pow(d,p), which is 0 at x = 0 and has a finite slope
// in x and a zero derivative in p there (pow(x,p) has an infinite slope for p < 1 and NaN derivative in p at x = 0).
inline double SmoothPow(double x, double p, double d) {
	if (d > 0.0) return pow(x + d, p) - pow(d, p);
	return pow(x, p);
}
//-----------------------------------------------------------------------------------
// Smooth version of max(0,x). eps <= 0 gives the hard max. For eps > 0 it is a softplus, always >= max(0,x).
inline double SmoothHinge(double x, double eps) {
	if (eps <= 0.0) return x > 0.0 ? x : 0.0;
	double z = x / eps;
	if (z > 30.0)  return x;
	if (z < -30.0) return eps * exp(z);
	return eps * log1p(exp(z));
}
//-----------------------------------------------------------------------------------
// Smooth version of min(a,b) for NON-NEGATIVE a and b. It is the p-norm "harmonic" minimum
//     (a^-n + b^-n)^(-1/n)
// which is <= min(a,b), >= 0, equals 0 if a or b is 0, and approaches min(a,b) when n grows or when a and b differ a lot.
// n <= 0 gives the hard min. Never returns more than either input, so a store can not become negative.
inline double SmoothMin(double a, double b, double n) {
	if (n <= 0.0) return a < b ? a : b;
	if (a <= 0.0 || b <= 0.0) return 0.0;
	double lo = a < b ? a : b;
	double hi = a < b ? b : a;
	return lo / pow(1.0 + pow(lo / hi, n), 1.0 / n);
}
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// Counters showing how often each branch/cap in the process chain is active.
// Only incremented when BRANCH_COUNTERS 1 is set in the config file (diagnostics, no effect on results).
struct BranchCounters {
	unsigned long long n_days = 0;
	unsigned long long snow_present = 0;
	unsigned long long cold_build = 0;
	unsigned long long refreeze_any = 0, refreeze_full = 0;
	unsigned long long melt_active = 0, melt_cold_absorbs = 0, melt_cold_partial = 0, melt_ice_cap = 0;
	unsigned long long release_active = 0, release_retained = 0;
	unsigned long long rainmelt_pos = 0, direct_runoff_active = 0;
	unsigned long long soil_branch1 = 0, soil_band = 0;
	unsigned long long et_cap = 0, et_pot_pos = 0;
	unsigned long long soil_above_fc_after_et = 0, soil_zero = 0;
	unsigned long long dUZ_pos = 0;
	unsigned long long linres_pos = 0, perc_by_param = 0, perc_by_linres = 0;
	unsigned long long Q_cap = 0, Q_pos = 0;
	unsigned long long sum_linres_n = 0;
	double sum_linres = 0.0, max_linres = 0.0;
	unsigned long long lz_days = 0, lz_et_cap = 0, lz_Qlz_cap = 0;
	unsigned long long prcp_lapse_n = 0, prcp_lapse_clamped = 0, prcp_lapse_drizzle = 0, prcp_lapse_created = 0;
};
inline BranchCounters& BC() { static BranchCounters b; return b; }
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
//Function returning Pearson correlation coefficient
inline double CalcCorrel(double *X, double *Y, size_t n){
   double sum_X  = 0.0;
   double sum_Y  = 0.0;
   double sum_XY = 0.0;
   double squareSum_X = 0.0;
   double squareSum_Y = 0.0;
   for (size_t i = 0; i < n; i++) {
      sum_X = sum_X + X[i];
      sum_Y = sum_Y + Y[i];
      sum_XY = sum_XY + X[i] * Y[i];
      squareSum_X = squareSum_X + X[i] * X[i];
      squareSum_Y = squareSum_Y + Y[i] * Y[i];
   }
   double corr_den = (n * squareSum_X - sum_X * sum_X) * (n * squareSum_Y - sum_Y * sum_Y);
   // A constant series (e.g. zero simulated runoff) has no correlation. Without this guard the result is 0/0 = NaN.
   if (!(corr_den > 1e-12)) {
      return 0.0;
   }
   double corr = (double)(n * sum_XY - sum_X * sum_Y) / sqrt(corr_den);
   return corr;
};
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// Calculation of the Nash Sutcliffe Efficiency 
inline double CalcNSE(double *obs, double *sim, size_t n) {
	if (n == 0) return -999.0;
	double mean_obs  = 0.0;
	double top       = 0.0;
	double bottom    = 0.0;
	for (size_t t = 0; t < n; t++) {
		mean_obs += obs[t];
	}
	mean_obs /= double(n);
	for (size_t t = 0; t < n; t++) {
		top    += ((obs[t] - sim[t])*(obs[t] - sim[t]));
		bottom +=  ((obs[t] - mean_obs)*(obs[t] - mean_obs));
	}
	double nse = 1.0 - (top/SafeDenominator(bottom));
	return nse;
};
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// Calculation of the Covariance between two series
inline double CalcCOV(double *obs, double *sim, size_t n) {
	double mean_obs  = 0.0;
	double mean_sim  = 0.0;
	double cov       = 0.0;
	for (size_t t = 0; t < n; t++) {
		mean_obs += obs[t];
		mean_sim += sim[t];
	}
	mean_obs /= double(n);
	mean_sim /= double(n);
	for (size_t t = 0; t < n; t++) {
		cov +=    ( (obs[t] - mean_obs) * (sim[t] - mean_sim) );
	}
	cov /= double(n-1);
	return cov;
};
//-----------------------------------------------------------------------------------
inline double WelfordSTDEV(double *data, size_t n) {
	double mean = 0.0;
	double M2 = 0.0;
	for (size_t t = 0; t < n; ++t) {
		double delta = data[t] - mean;
		mean += delta / (t + 1);
		double delta2 = data[t] - mean;
		M2 += delta * delta2;
	}
	if (n < 2) {
		return 0.0;
	}
	double variance = M2 / (n - 1);
	return sqrt(variance);
}
//-----------------------------------------------------------------------------------
// Calculation of the standard deviation
inline double CalcSTDEV(double *data, size_t n) {
	if (n < 2) return 0.0;
	double stdev = 0.0; 
	double mean_obs  = 0.0;
	for (size_t t = 0; t < n; ++t) {
		mean_obs += data[t];
	}
	mean_obs /= double(n);
	for (size_t t = 0; t < n; ++t) {
		stdev    += ( (data[t] - mean_obs) * (data[t] - mean_obs) );
	}
	stdev /= (n-1);
	return sqrt(stdev);
};
//-----------------------------------------------------------------------------------
inline double CalcMean(double *data, size_t n) {
	double mean  = 0.0;
	if( n == 0) {
		return -9.0;
	}
	for (size_t t = 0; t < n; ++t) {
		mean += data[t];
	}
	mean /= double(n);
	return mean;
}
//-----------------------------------------------------------------------------------
// Kling-Gupta efficiency from its four ingredients: correlation r, standard deviations and means of sim and obs.
// KGE = 1 - sqrt( (r-1)^2 + (sd_sim/sd_obs - 1)^2 + (mean_sim/mean_obs - 1)^2 )
// The 1e-16 inside the square root keeps the value and the derivative finite for a perfect fit (S = 0), where
// sqrt has an infinite slope. It changes KGE by less than 1e-15 for any realistic value.
inline double KGEFromParts(double r, double sd_sim, double sd_obs, double avg_sim, double avg_obs) {
	double a = sd_sim / SafeDenominator(sd_obs);
	double b = avg_sim / SafeDenominator(avg_obs);
	double s = (r - 1) * (r - 1);
	s += ((a - 1) * (a - 1));
	s += ((b - 1.0) * (b - 1.0));
	return 1.0 - sqrt(s + 1e-16);
}
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
// Objective functions together with their exact gradient with respect to the simulated series sim[i].
// obs and sim have n elements. If g is not NULL, g[i] receives d(objective)/d(sim[i]) (n elements).
// The gradients are closed-form (no finite differences) and use the same guards as the value functions.

// Nash Sutcliffe efficiency: NSE = 1 - sum (obs-sim)^2 / sum (obs-mean_obs)^2
inline double NSEWithGrad(const double *obs, const double *sim, size_t n, double *g) {
	if (n == 0) return -999.0;
	double mean_obs = 0.0;
	for (size_t i = 0; i < n; i++) mean_obs += obs[i];
	mean_obs /= double(n);
	double top = 0.0, bottom = 0.0;
	for (size_t i = 0; i < n; i++) {
		top    += (obs[i] - sim[i]) * (obs[i] - sim[i]);
		bottom += (obs[i] - mean_obs) * (obs[i] - mean_obs);
	}
	double den = SafeDenominator(bottom);
	if (g) {
		for (size_t i = 0; i < n; i++) g[i] = 2.0 * (obs[i] - sim[i]) / den;
	}
	return 1.0 - top / den;
}

// Pearson correlation: r = Sab / sqrt(Saa*Sbb) with a = sim - mean_sim and b = obs - mean_obs.
// dr/dsim[i] = ( b[i] - (Sab/Saa) * a[i] ) / sqrt(Saa*Sbb)
inline double CorrelWithGrad(const double *obs, const double *sim, size_t n, double *g) {
	if (g) for (size_t i = 0; i < n; i++) g[i] = 0.0;
	if (n < 2) return 0.0;
	double mo = 0.0, ms = 0.0;
	for (size_t i = 0; i < n; i++) { mo += obs[i]; ms += sim[i]; }
	mo /= double(n);  ms /= double(n);
	double Saa = 0.0, Sbb = 0.0, Sab = 0.0;
	for (size_t i = 0; i < n; i++) {
		double a = sim[i] - ms, b = obs[i] - mo;
		Saa += a * a;  Sbb += b * b;  Sab += a * b;
	}
	double den = double(n) * double(n) * Saa * Sbb;   // Same test as in CalcCorrel
	if (!(den > 1e-12)) return 0.0;
	double root = sqrt(Saa * Sbb);
	if (g) {
		for (size_t i = 0; i < n; i++) g[i] = ((obs[i] - mo) - (Sab / Saa) * (sim[i] - ms)) / root;
	}
	return Sab / root;
}

// Kling-Gupta efficiency, see KGEFromParts. With alpha = sd_sim/sd_obs and beta = mean_sim/mean_obs:
// dKGE/dsim[i] = -( (r-1) dr/dsim[i] + (alpha-1) dalpha/dsim[i] + (beta-1) dbeta/dsim[i] ) / sqrt(S + 1e-16)
// dalpha/dsim[i] = (sim[i]-mean_sim) / ((n-1) sd_sim sd_obs),   dbeta/dsim[i] = 1 / (n mean_obs)
inline double KGEWithGrad(const double *obs, const double *sim, size_t n, double *g) {
	if (n < 2) {
		if (g) for (size_t i = 0; i < n; i++) g[i] = 0.0;
		return -999.0;
	}
	std::vector<double> gr(g ? n : 0);
	double r = CorrelWithGrad(obs, sim, n, g ? gr.data() : NULL);
	double mo = 0.0, ms = 0.0;
	for (size_t i = 0; i < n; i++) { mo += obs[i]; ms += sim[i]; }
	mo /= double(n);  ms /= double(n);
	double vo = 0.0, vs = 0.0;
	for (size_t i = 0; i < n; i++) { vo += (obs[i] - mo) * (obs[i] - mo); vs += (sim[i] - ms) * (sim[i] - ms); }
	double sd_o = sqrt(vo / double(n - 1)), sd_s = sqrt(vs / double(n - 1));
	double alpha = sd_s / SafeDenominator(sd_o);
	double beta  = ms / SafeDenominator(mo);
	double s = (r - 1) * (r - 1) + (alpha - 1) * (alpha - 1) + (beta - 1.0) * (beta - 1.0);
	double root = sqrt(s + 1e-16);
	if (g) {
		double dalpha_scale = (sd_s > 1e-12) ? 1.0 / (double(n - 1) * sd_s * SafeDenominator(sd_o)) : 0.0;
		double dbeta = 1.0 / (double(n) * SafeDenominator(mo));
		for (size_t i = 0; i < n; i++) {
			double dalpha = (sim[i] - ms) * dalpha_scale;
			g[i] = -((r - 1) * gr[i] + (alpha - 1) * dalpha + (beta - 1.0) * dbeta) / root;
		}
	}
	return KGEFromParts(r, sd_s, sd_o, ms, mo);
}
//-----------------------------------------------------------------------------------
// Speed tester for inline functions
inline double SpeedTester(void) {
	size_t SIZE = 100000;
	double *data = new double[SIZE];
	for (size_t i = 0; i < SIZE; ++i) {
		data[i] = double(i);
		cout << i << " " << data[i] << endl;
	}
	double m1 = CalcMean(data, SIZE);
	cout << "Mean1: " << m1 << endl;
	for (size_t i = 0; i < SIZE; ++i) {
		m1 = CalcMean(data, SIZE);
		//stdv = CalcSTDEV(data, SIZE);
		//welford = WelfordSTDEV(data, SIZE);
	}
	delete[] data;
	return 0.0;
}
//-----------------------------------------------------------------------------------

//-----------------------------------------------------------------------------------
class GridCell {
public:
	GridCell(GlobalConfig *gconfig, Catchment *catchment);
    ~GridCell();

	GlobalConfig *gconfig;
	GlobalParam *param;
	MetData *metdata;  // We should point to the relevant data and not copy it. Low memory usage. 
	Catchment *catchment;

	size_t stps;  // For easy programming, already set in gconfig. 
	size_t dt;    // For easy programming, already set in gconfig. 

    // We use local variables that are overwritten in each timestep. 
    double prcp;             
	double airt;             
    double rainfall;      
    double snowfall;         
	double swe;
	double coldcont;
	double snowmelt;
	double rainmelt;
    double et_act;
	double percolation_mm;

    double sm;
	double lz;  // Lower zone , new in version 3
	double baseflow; // new in version 3 
    double runoff;
	double direct_runoff;
	double obs_runoff;
	double gc_tavg[MAX_STATIONS];
	double forestFraction;
	double reservoirFraction;
	double lakeFraction;
	double glacierFraction;
	double landFraction;  // We use only 	reservoirFraction, lakeFraction and landFraction

	Reservoir *reservoir;
	Lake *lake;
	OpenAndForest *openandforest;
	LowerZone *lowerz;

	size_t catchment_id;
	double aspect;
	double slope;

	// Timeseries averages of gridcell , units are millimeters [mm]
    double *t_prcp;             
	double *t_airt;             
    double *t_rainfall;      
    double *t_snowfall;         
	double *t_swe;
	double *t_coldcont;
	double *t_snowmelt;
	double *t_rainmelt;
    double *t_et_act;
	double *t_et_pot;
    double *t_sm;
	double *t_lz;  // Lower zone
	double *t_baseflow;
	double *t_et_lake;
    double *t_runoff_mm;
	double *t_runoff_m3s;

	double *t_shortrad;
	double *t_rh;
	double *t_wind;

	double *t_direct_runoff;
	double *t_reservoir_runoff;
	double *t_obs_runoff;
	double *t_obs_runoff_Q50;
	double *t_sim_runoff_Q50;
	double *t_obs_runoff_Q20;
	double *t_sim_runoff_Q20;

	double *t_runoff_routing_mm;
	double *t_runoff_routing_m3s;

	double latitude;
	double longitude;
	double utmNorth;
	double utmEast;
	double elevation;  
	double area;

	double CalcDirectRunoffFraction(double rainmelt);
	int simulate(MetData *metdata, GridCell *avg_gc);   // Simulate, snowaccumulation, melt, ET, runoff.
	int interpolateForcings(MetData *metdata, size_t t);   // Estimate gridcell prcp and airt from climate stations 
	double calcRainFraction(double slope_rainsnow, double threshold_rainsnow, double airtemp);
	double calcETpot(size_t t, double swe);
	double calcActualET(double ETpot, double swe, double soilmoisture);
	void setPointers(GlobalConfig *gconfig, GlobalParam *param );
	double invdist_prcp(MetData *metdata, size_t t);
	double invdist_airt(MetData *metdata, size_t t);
	double calc_prcp_stationweights(MetData *metdata, size_t t);
	double calc_tavg_stationweights(MetData *metdata, size_t t);

	// We add a helper function so we can get the timeseries data into a numpy array in Python. 
	std::pair<double*, size_t> getInfo(const std::string& name) const;

	double* GetPointer2array(const std::string& name) const;

};
//----------------------------------------------------------
// Class models a climate station 
class Station {
public:
    Station();
    ~Station();
    double latitude; 
    double longitude;  
	double elevation;  
	double utmEast, utmNorth;
	double distance;
	string name;
	size_t idnr;  // ID number used in first line of inputdata
	size_t idx;   // Its index number. The station leftmost in the inputfiles gets idx 0
private:
	size_t stps;     // Number of time steps in time series 
	Xtime startdate;  // Start date of time series 
	Xtime enddate;    // End date time series 
};
//----------------------------------------------------------

//----------------------------------------------------------
// Class models a timeseries. This could be observed runoff, airtemperature, solar radiation, etc.
class TimeSeries{
public:
    TimeSeries();
	TimeSeries(string datafilename, size_t dt);  // We check number of stsps, allocate and read data 
    ~TimeSeries();
    Station *station;
	string datafile;
 	
    // Create an empty vector
    vector<double> vector_ts;

	// Storing data for each station and timeseries
	double *data;
	size_t *year;
	size_t *month;
	size_t *day;
	size_t *hour;

	double Q50;  // Level/threshold of timeseries were 50 % of the data is higher/above this level. [median].
	double Q20;  // Level/threshold of timeseries were 20 % of the data is higher/above this level. [median].  

	int setStartDate(string startdate);
	int setEndDate(string enddate);

	map<string,double> map_data;  // We use a map between date and double data
	size_t   stps;            // Number of time steps in time series
	size_t   dt;              // length of time step in seconds  
	Xtime startxtime;      // Start date of time series stored in a Xtime class
	Xtime endxtime;        // End date of time series stored in a Xtime class
	int mem_flag;  // Flag indicating if memory has been allocated or not. 
};
//----------------------------------------------------------

//----------------------------------------------------------
// Class models meteorological data as sets of climate stations
class MetData {
public:
    MetData();
	MetData(GlobalConfig *gconfig);
	// MetData(size_t n_prcp_stations, size_t n_tavg_stations, size_t stps, size_t dt);
    ~MetData();
	
    Station **prcpstats;
	Station **tavgstats;
	Station **shortradstats;
	Station **rhstats;
	Station **windstats;

	size_t nr_prcp_stats;
	size_t nr_tavg_stats;

	size_t nr_shortrad_stats;
	size_t nr_rh_stats;
	size_t nr_wind_stats;

	string prcpfile;
	string tavgfile;
	string shortradfile;
	string rhfile;
	string windfile;
	
	vector<string> shortrad_station_names{};
	vector<string> rh_station_names{};
	vector<string> wind_station_names{};
    vector<string> prcp_station_names{};
	vector<string> airt_station_names{};
	
	// Storing data for each station and timeseries
	double **prcp;
	double **tavg;

	// Used in the Snow2L model, and in radiation index snow model 
	double **wind;
	double **shortrad;
	double **rh;
	
	size_t *year;
	size_t *month;
	size_t *day;
	size_t *hour;
	
	int setStartDate(string startdate);
	int setEndDate(string enddate);
	int allocateMem();  // Allocates memory to Station classes.
	int setDt(int dt);
	int getDt();
	int getStps();
	int calcNrStps();   // Calculates number of timesteps in dataseries. 
	size_t calcNrStats(string inputfile);  // Calculates number of station in inputfile 
	size_t checkStationFiles(string stationfile);  // Calculates number of station in stationfile
	int readMetData();   // Read the met data into arrays of stations
	void readOneMetFile(Station **stations , double **data, size_t nr_stations, string inputfile);
	int printMetData();  // Prints PRCP, TMAX, TMIN data to screen
	void ReadOneStationFile( Station **stations  , string stationfile); 
	void ReadPrcpStationNames( string datafile, string stationfile);
	void ReadAirtStationNames( string datafile, string stationfile);
	void ReadShortradStationNames( string datafile, string stationfile);
	
private:
	size_t   stps;            // Number of time steps in time series 
	size_t   dt;              // length of time step in seconds  
	Xtime startxtime;      // Start date of time series stored in a Xtime class
	Xtime endxtime;        // End date of time series stored in a Xtime class
	GlobalConfig *gconfig;
	int mem_flag;  // Flag indicating if memory has been allocated or not. 
};
//----------------------------------------------------------

//----------------------------------------------------------
// Class models an individual catchment, e.g. Logna 
class Catchment {
public:
    Catchment();
	Catchment(GlobalConfig *gconfig, size_t seednr);
    ~Catchment();

	bool memalloc;         // Used to indicate wether we have allocated memory or not. 
	MetData *metdata;      // Pointer to all available meteorological data 
	size_t idx_prcp_stats[MAX_STATIONS];  // We save a list of indexes for the closest stations, this is to void using memory and speed
	size_t idx_airt_stats[MAX_STATIONS];
	vector<double*> objectivelist;
	
	// We save all parametervalues and all objective criterias in this matrix. 
	BNN::Matrix *calib_results;
	BNN::Matrix *idx_mtx; // Raw station-weight draws for each calibration sample.
	vector<double> sampled_station_weights;
	size_t n_params;
	size_t index_best_paramset;
	size_t n_gridcells;
	size_t n_active_parameters;   // Number of parameters that are active in the calibration.Params + station weights. 
	size_t n_simulation_runs;   // Number of simulation runs done so far.
	double routing_start_storage_mm = 0.0;
	double routing_end_storage_mm = 0.0;

	// This is used in the calibration and is the numerical steplength that we change the parameters.
	// We go Up and Down using these scaling factors. 
	//double stepsize[4] = {0.001, 0.005, 0.01, 0.05};
	//double stepsize[10] = {0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.2};
	double stepsize[5] = {0.001, 0.005, 0.01, 0.02, 0.05};
	//double stepsize[2] = {0.01, 0.05};

	GridCell **gc;
	TimeSeries *obs_runoff;
	bool allocated_TimeSeries;

	GlobalParam *param;
	double sim_avg;
	double obs_avg;
	double nse;
	double kge;
	double nse_Q50;
	double kge_Q50;
	double pearson_correl;
	double pearson_correl_Q50;
	double mae;
	double mae_Q50;
	double bias;
	size_t calib_stps;
	double best_so_far;
	double nse_Q20;
	double kge_Q20;
	double pearson_correl_Q20;
	double mae_Q20;
	double per_nse;
	double q_percentile;  // Lower value of streamflow data where uncertainty is set to zero in PER_NSE calculations 
	double q_obs_max;  // Maximum of the observed streamflow data for the calibration period. 
	double q_obs_min;  // Minimum of the observed streamflow data for the calibration period.
	double min_uncertainty;  // 0.2
	double max_uncertainty;  // 0.3
	double rhr;  // Relative Hit Rate (RHR), how many of the timesteps are within the uncertainty of the observed. 
	double dtw;  // Dynamic Time Warping (DTW) distance between observed and simulated streamflow. 
	double dtwz; // DTW distance between observed and simulated streamflow. The series are Z normalized (scaled with mean and stdv).
	double dtw01; // DTW distance between observed and simulated streamflow. The series are normalized between 0 and 1.


	map<string,double> map_Qsim;
	map<string,double> map_Qobs;
	GridCell *avg_gc;  // Saves the catchment average swe, prcp, sm, runoff, we multiply with catchment area to get m3/s
	GridCell *help_gc;  // Saves catchment average swe, prcp, sm, runoff, for the calibration period. 

	size_t findNrGridCells();
	void allocateGriCells();
	void DeAllocateGriCells();
	void ReadGridCellFile();
	void CalcCatchmentCenter();
	void SelectMetData(MetData *alldata);
	void SetPointer2Param(GlobalParam *param);
	void Simulate(bool printdata = false);
	void RunCalibration();
	void RunMultiGradientCalibration(size_t param_nr);
	void CalcCatchmentResponce();
	void WriteOutputFile();
	void WriteEndStatefile();
	void ReadStartStateFile();
	void InitGridCells(); 
	void WriteOHBVSelectedPRCPData(string outfilename);
	void WriteOHBVSelectedAIRTData(string outfilename);
	void WriteSelectedAIRT_stations(string outfilename);
	void WriteSelectedPRCP_stations(string outfilename);
	void ReadOHBVSimulatedRunoff(string filename);
	void ReadObservedRunoff(string filename);

	void CalcObjectiveFunctions(string str_startdate, string str_enddate);
	double CalcOneObjectiveFunction(string str_startdate, string str_enddate);

	// Gradient of the objective selected with OJECTIVE_CRITERIA with respect to the simulated streamflow Qsim[t] [m3/s].
	// grad gets gconfig->stps elements (one per model timestep), zero outside the period and on days without observed streamflow.
	// Returns false (grad all zero) for criteria that have no useful gradient: MAE*, RHR, DTW*.
	// Run Simulate() and PrepareObjectiveFunctions()/FindObsQpercentile() first, as for CalcOneObjectiveFunction.
	bool CalcObjectiveGradient(string str_startdate, string str_enddate, vector<double> &grad, double *value = NULL);
	// Date key (YYYYMMDDHH) of each model timestep, same format as map_Qsim.
	vector<string> MakeDateKeys();
	// Compares the analytic gradient with central finite differences of CalcOneObjectiveFunction for all criteria that have a gradient.
	// n_samples timesteps are tested per criterion. Prints a table. Does not change the model state.
	void CheckObjectiveGradient(string str_startdate, string str_enddate, size_t n_samples);

	// This function calculates the sensitivity of each parameter numerically.
	// Since the DRM is not differentiable, we do it numerically.
	// We can only do it for periods we have observed streamflow.
	void CalcGradient(string str_startdate, string str_enddate);

	// We can calculate some part of the objective function only once. 
	void PrepareObjectiveFunctions(string str_startdate, string str_enddate);

	double FindObsQpercentile(string str_startdate, string str_enddate,  double percentile);
	double CalcPER_NSE(double *obs, double *sim, size_t n);
	double CalcPER_error(double qsim, double qobs);

	double CalcDTW(double *obs, double *sim, size_t n);
	double CalcDTWZ(double *obs, double *sim, size_t n, double mean_obs, double stdv_obs, double mean_sim, double stdv_sim);
	double CalcDTW01(double *obs, double *sim, size_t n, double max_obs, double min_obs);
	void SampleParameters();
	void SetParametersFrom01(double *param01, size_t n_params);
	double RunSimulationFrom01(double *param01, size_t n_params);
	void SampleStationWeights();
	void SaveParameters(BNN::Matrix *calib_results, size_t e);
	void PrintPosterior( size_t idx_par );
	void PrintObjectiveFunctions();
	void SetParameters(GlobalParam *best_param);
	double GetObjectiveValue();  // Returns the objective value base upon the choice of objective criteria
	void WriteParameterFile(string outputfilename);
	void WriteObjectiveResults(string outputfilename, string str_startdate, string str_enddate);
	void WriteStreamflowdata(string outfilename,  string str_startdate, string str_enddate );

	void WriteSelectedAIRTData(string outfilename);
	void WriteSelectedPRCPData(string outfilename);
	void SetParametersFromCatchment(Catchment *catchment_src);

	void AssignRadiationStations2Gridcells();

	double GetPrcpStatElev(size_t s) {
		return metdata->prcpstats[s]->elevation;
	}

	double GetAirtStatElev(size_t s) {
		return metdata->tavgstats[s]->elevation;
	}

	double utmEastCenter;
	double utmNorthCenter;

private:
	Xtime startxtime;      // Start date of time series stored in a Xtime class
	Xtime endxtime;        // End date of time series stored in a Xtime class
	GlobalConfig *gconfig;
	GlobalParam *best_param;
	RNG *rng;
};
//----------------------------------------------------------

//----------------------------------------------------------
class Param {
public:
	// Param();
	Param(string name, double min, double max );
	~Param();
	string name;
	double value;   // We use a little neat trick. We point this to the parameter in the GlobalParam class. 
	double new_value;  // Used in calibration to store better parameter values 
	double best_so_far; // Used in gradient search pr paramater 
	double min;
	double max;
	size_t n_discrete_levels;  // We subdivide the 
	double probability[MAX_DISCRETE_LEVELS];  // This array contains the probability of each discrete parameter values. 
	double prob_values[MAX_DISCRETE_LEVELS];  // This array contains the value of the parameter at each discrete level
	double posterior[MAX_DISCRETE_LEVELS];  // This array contains the value of the parameter at each discrete level
	double SampleValue(double ran1, double ran2);
	void InitProbabilites();
	size_t GetIndexOfProb(double val);
	void PrintPosterior();
	void PrintProbabilites();
	void SetValueFrom01(double weight);

	RNG *rng;
};
//----------------------------------------------------------

//----------------------------------------------------------
// Class that models all the global parameters
class GlobalParam {
public:

	GlobalParam(GlobalConfig *gconfig);
    ~GlobalParam();

    // Modes of operation.
	vector<Param*> paramlist;
	vector<Param*> allparamlist;  // Containing a list of regular params and airt weights and prcp weights. 
	GlobalConfig *gconfig;
	Param **param_prcpstatlist;  // Array of objects. 
	Param **param_airtstatlist;  // Array of objects.

	//------------------------------------------------------------------------------
	// Atmos parameters 
	size_t n_closest_stations_prcp;
	size_t n_closest_stations_airt;
	size_t n_total_params;  // Stationweights + number of hydrological parameters

	Param *wet_lapse_rate_airt;
	Param *dry_lapse_rate_airt;
	Param *lapse_rate_prcp;
	Param *invdist_pow_param_airt;
	Param *invdist_pow_param_prcp;

	// We use two interpolation techniques - INVDDIST and/or user defined catchment average station weights
	// This parameter defines the weigthing between the two methods   0.4 means 0.4 on invdist and 0.6 on station weights.
	// PRCP_WEIGHT_INVDIST_VS_STATION 0.4
    Param *prcp_weight_invdist_vs_station;
	Param *tavg_weight_invdist_vs_station;

	Param *rain_corr;
	Param *snow_corr;
	Param *slope_rain_corr;
	Param *slope_snow_corr; 
	
	// Sigmoid based function separating precipitation into snow and rain.
	Param *rainsnow_slope;
	Param *rainsnow_thresh;

	// Snow parameters
	Param *thresholdFreeze;
	Param *thresholdMelt;
	Param *refreezeEfficiency;
	Param *degreeDayFactor;
	Param *radiation_melt_factor;

	Param *maxLiquidFraction;


	// ET parameters used in sigmoid formulation.
	Param *slope_et_pot;
	Param *threshold_et_pot;

	// We allow some ET when there is little snow on the ground. 
	// Sub pixel variability in snowpack, and some transpiration may occur even it is snow on the ground. 
	Param *swe_slope_et_pot;
	Param *swe_threshold_et_pot;
	Param *scaling_airt_et_pot;
    Param *linres_powpar;
    Param *linres_K;
    Param *linres_Hscale;
	Param *field_capacity;
	Param *beta_sm;    // BETA_SM 1.6
	Param *slope_direct_runoff; // SLOPE_DIRECT_RUNOFF 0.0 1.0
	Param *threshold_direct_runoff; // THRESHOLD_DIRECT_RUNOFF 5.0 300.0

	Param *percolation; // PERC   mm/day
	Param *klz; // K in lower zone 

	Param *linres_K_routing; // K in the simple reservoir routing model (one linear reservoir) 

	double catchment_area; // km2
    string file_model_settings;   // "# MODEL_SETTINGS" header of the parameter file (empty if the file has none)
    void CheckModelSettings(const string &paramfile, const GlobalConfig *gconfig);   // Warns if the header differs from the active model settings
    void readParamFile(string paramfile, GlobalConfig *gconfig);
	void readMinMaxParamFile(string minmaxfile, GlobalConfig *gconfig);
	void PrintAllParams();
	void PrintParamsMinMax();
	void WriteParameterFile(string outfilename);
	void WritePosteriors(string outfilename);
	void TransferValuesFromList2Params();
	void DiagnoseAllParams();

};
///////////////////////////////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////////////////////////////
class GlobalConfig {
public:
    GlobalConfig();                    // Default constructor
    ~GlobalConfig();                   // Default destructor

	string systemname; // Name of the catchment
	bool mode_calibration;
	bool mode_simulation;
	bool mode_smooth_simulation; // Flag to indicate if we should use smooth simulation (default = false)
	bool mode_regioncal;          // We find one parametersett that is used in all catchments.
	bool mode_ungauged;
	bool low_memory_usage;  // Flag to indicate wether we should use low memory or not. 
	bool verbose;  // Turn on and off basic warnings and printouts
	bool calc_objective_functions; 

	bool mode_test_snow2l;
	string str_test_snow2l;
	string obs_swe_file;

	string modelnamesfile;
	string modeldir; 

	bool multires_calibration; // If true we do a multiresolution calibration.
	string multires_cellfolder; // Folder containing the multi resolution cellfiles 1k, 2k, 5k, 10k. 

	bool use_invdist;  // Flag to indicate if we should use inverse distance weighting when interpolating climate data.
	bool normalize_weights;

	bool use_radiation_data;

	// Smoothing options for differentiability. The soil option (smooth_soil = 1) is on by default,
	// all the other options default to the original (exact) equations.
	int    smooth_soil;           // 0 = original two-branch drainage, 1 = continuous drainage (default), 2 = original branches blended with a sigmoid of width smooth_eps
	double smooth_eps;            // [mm] width of the soil smoothing. Option 1: softplus width (0 = hard max). Option 2: sigmoid width (must be > 0).
	int    smooth_etpot;          // 0 = original, 1 = Hill blend of the snow reduction, 2 = normalised by (1-sigmoid(0))
	double smooth_etpot_width;    // [mm SWE] half-saturation of the blend when smooth_etpot = 1
	int    smooth_lapse;          // 1 = blend wet/dry air temperature lapse rate with precipitation
	double smooth_lapse_width;    // [mm] precipitation where the blend weight is 0.5
	int    smooth_caps;           // 1 = smooth min() for the percolation and linear reservoir outflow caps
	double smooth_caps_n;         // Sharpness of the smooth min. Larger = closer to the hard min.
	double smooth_pow_eps;        // [-] > 0: pow(x,p) in the linear reservoir becomes pow(x+eps,p)-pow(eps,p) (finite slope at x = 0)
	bool   branch_counters;       // Print how often each branch is active (diagnostics only)
	int    smooth_snow;           // 1 = smooth cold build, refreeze, melt threshold, melt caps and liquid release
	double smooth_snow_eps;       // [degC] softplus width for the temperature thresholds in the snow routine
	double smooth_snow_n;         // Sharpness of the smooth min in the snow routine
	int    smooth_rainfrac;       // 1 = remove the clamps (<0.001, >0.99) in calcRainFraction
	int    smooth_forcing;        // 1 = smooth the precipitation clamp at 0 and the 0.1 mm lapse switch in the forcing interpolation
	double smooth_forcing_eps;    // [mm] softplus width of the precipitation clamp (a small positive bias of eps*ln2 per station on dry days)
	double smooth_forcing_width;  // [mm] precipitation where the lapse blend weight is 0.5 (replaces the hard 0.1 mm switch)
	bool   lapse_prcp_dry_off;    // true = no elevation correction of precipitation from dry stations (USE_INVDIST 0 path). Changes the model, needs recalibration.
	int    smooth_preset;         // SMOOTH_PRESET in the config file: -1 = not set, 0 = original equations (all smoothing off), 1 = recommended smoothing set. Explicit keys override the preset.
	size_t check_objective_gradient; // CHECK_OBJECTIVE_GRADIENT n: in simulation mode, compare the analytic objective gradient with finite differences at n timesteps (0 = off)
	double check_parameter_gradient; // CHECK_PARAMETER_GRADIENT h: in simulation mode, compare the adjoint parameter gradient with finite differences with step h in [0,1] units (0 = off)
	int    gradient_method;          // GRADIENT_METHOD: 0 = one-at-a-time finite difference search, 1 = adjoint gradient with L-BFGS (GRADIENT_EPOCHS = max iterations)
	size_t lbfgs_memory;             // LBFGS_MEMORY: number of correction pairs kept by L-BFGS
	double lbfgs_gtol;               // LBFGS_GTOL: stop when the largest projected gradient component, in [0,1] parameter units, is below this

	void   ApplySmoothPreset(int preset);   // Sets all the SMOOTH_* members from a preset. Does not touch LAPSE_PRCP_DRY_OFF.
	string ModelSettingsSummary() const;    // One line with the model-structure and smoothing settings, e.g. for the log and parameter file header.
	void   PrintModelSettings() const;      // Prints the settings to stdout.

	// Separate file with the settings for the smooth (differentiable) model and the adjoint: AD_CONFIG_FILE in the config file.
	// The keys in that file are the same as the SMOOTH_*, LAPSE_PRCP_DRY_OFF and CHECK_* keys in the config file, see IsAdKey().
	string ad_config_file;                  // Path of the AD config file (empty = none)
	std::set<string> ad_keys_set;           // Keys that were set from the AD config file
	std::vector<std::pair<string, string>> main_ad_settings;
	static bool IsAdKey(const string &keyword);
	bool   SetAdKey(const string &keyword, const string &value, const string &filename = "", size_t line = 0);
	void   ReadAdConfigFile(const string &filename);               // Reads the explicit keys of the AD config file (strict: unknown keys are an error).
	void   LoadAdSettings();

	string catchment_directory; // This is were the drm_config. param.txt and observed streamflow data is located. 
	string climatedata_directory; // This is were the historical climate data is stored.
	string outputdir;  // This is were we write all outputdata 
	Xtime startxtime;
	Xtime endxtime;

    string globalfile;                 // Name of global config file
	string startdate;
	string enddate;
	size_t dt;
	size_t stps;                            // time step length in seconds
	size_t n_gridcells; 
	size_t n_threads; // N_THREADS 5
	size_t n_parametersets_pr_catchment; // N_PARAMETERSETS_PR_CATCHMENT 100
	size_t n_models;  // Number of models in the 
	
	vector<string> vec_modelnames;

	size_t n_total_prcp_metstations;  // Total number of metdata stations in metdata file. 
	size_t n_total_airt_metstations; 

	size_t n_total_shortrad_metstations;

	size_t n_total_rh_metstations;
	size_t n_total_wind_metstations;


	// After we have read all data, we only use the N closest ones.
	size_t n_closest_stations_prcp;
	size_t n_closest_stations_airt; 

	size_t n_closest_stations_shortrad;

	size_t n_closest_stations_rh;
	size_t n_closest_stations_wind;

	size_t param_n_discrete_levels;  // We subdivide the  PARAM_N_DISCRETE_LEVELS 5

	size_t bayesian_epochs;  // BAYESIAN_EPOCHS 3
	double bayesian_learning_rate;
	size_t gradient_epochs;  // GRADIENT_EPOCHS 5

	// Latin Hypercube Sampling (LHS) settings.
	size_t lhs_samples; // 0 disables LHS.
	size_t lhs_seed;
	bool use_lhs_clock_seed; // True when LHS_SEED was not specified.

	// Sobol low-discrepancy sampling settings.
	size_t sobol_samples; // 0 disables Sobol.
	size_t sobol_seed;

	size_t morris_trajectories; // 0 disables Morris.
	size_t morris_levels;
	size_t morris_seed;

	size_t de_population_size;
	size_t de_generations; // 0 disables DE.
	double de_mutation_factor;
	double de_crossover_rate;
	size_t de_seed;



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

	string winddatafile;
	string windstationfile;

	string relhumdatafile;
	string relhumstationfile;

	string shortraddatafile;
	string shortradstationfile;

	string obs_runoff_filename;
	string obs_swe_filename;


	string str_startdate_calibration;  // STARTDATE_CALIBRATION 20120101
	string str_enddate_calibration;    // ENDDATE_CALIBRATION 20200831
	string str_startdate_validation;  // STARTDATE_VALIDATION 20120101 - essentially same as testing in ML terms. 
	string str_enddate_validation;    // ENDDATE_CALIBRATION 20200831
	string paramfile;     // File with energy equivalents and ID to catchment file
	string output_paramfile; 
	string statefile;
	string logfile;
	string outputfilname; 
	string startStateFilename;

	bool existStartStateFile;
	string endStateFilename;
	bool existEndStateFile;
	
	size_t n_elevation_zones; // If this is above 0 we group gridcells based on elevation. 
	bool simple_routing;  // Use one linear reservoir on the Qtot 
	bool flownet_routing;  // Use a flownetwork to rout the water from gridcell to gridcell. 
	string flownetfile; 


	// Choise of objective functions
	// PEARSON, NSE, KGE, PEARSON_Q50, NSE_Q50, KGE_Q50
	string str_objective_criteria; // OJECTIVE_CRITERIA KGE
	enum ENUM_OBJECTIVE_CRITERIA enum_objective_criteria;

    int readGlobalFile();              // Reads the global config file into the class members.
	size_t readModelNamesFile(); 
	size_t findNrGridcells();          // Counts the number of gridcells in gridcelldatafile
	void AddDirectories2Filenames();
	void ValidateStateFileTime();
	void DiagnoseConfigFile();  // Check if key variables have been set.
	void DiagnoseMetDataFiles();
	size_t checkStationFiles(string stationfile);
	size_t calcNrStats(string inputfile);
	string GetStringMode();
	size_t calcNrStps();
	void DiagnoseAndPrepare();
	void SetCatchment_Directory(string catch_dir); 
	void SetClimatedata_Directory(string climate_dir);
};
///////////////////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////////////////
class Line {
public:
	Line();
	virtual ~Line();
	string extractNextElementFromLine(string* line);
	string extractLastElementFromLine(string* line);
    double findLongitude(string* line);
    double findLatitude(string* line);
    double findElevation(string* line);
    double findTemp(string line);
    double findPrcp(string line);
    size_t calcNrCols(string* line);     // Calculates how many coloumns (words/tokens) there are in the string
    int    checkDigit(string line);      // Checks if the string contains digits.
	int removeWhites(string* line);
};
///////////////////////////////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////////////////////////////
struct SamplingResult {
	vector<vector<double>> samples;
	vector<double> scores;
	vector<string> errors;
	size_t best_index = 0;
};

using LHSResult = SamplingResult;
enum class SamplingMethod { LHS, Sobol, Morris, DE };

struct DECandidate {
	vector<double> coordinates;
	double score;
	string method;
	size_t sample;
	string seed, trajectory, step, epoch, worker;
};

struct MorrisTrajectory {
	vector<vector<double>> points;
	vector<size_t> parameter_order;
};

struct MorrisEffect {
	size_t trajectory;
	size_t step;
	size_t parameter;
	double signed_step;
	double value;
	string error;
};

struct MorrisResult {
	SamplingResult evaluations;
	vector<MorrisEffect> effects;
};

struct MorrisSummary {
	size_t valid_effects = 0;
	size_t invalid_effects = 0;
	double mu = std::numeric_limits<double>::quiet_NaN();
	double mu_star = std::numeric_limits<double>::quiet_NaN();
	double sigma = std::numeric_limits<double>::quiet_NaN();
};

class Calibration {
public:
	Calibration();
	~Calibration();
	double Q50;  // Level/threshold of observed streamflow where 50 % percentile is above this level. [median]. 
	double Q70;  // Level/threshold of observed streamflow where 70 % percentile is above this level. [median]. 
    int n_catchments;
	size_t best_thread_objective;
	double best_objective;
	double global_best_objective;
	vector<vector<double>> GenerateLHS(size_t n_samples, size_t n_params, size_t seed) const;
	vector<vector<double>> GenerateSobol(size_t n_samples, size_t n_params, size_t seed,
		bool digital_shift = true) const;
	vector<MorrisTrajectory> GenerateMorris(size_t n_trajectories, size_t n_params,
		size_t levels, size_t seed) const;
	vector<vector<double>> GenerateDETrials(const vector<vector<double>> &population,
		double mutation_factor, double crossover_rate, std::mt19937_64 &generator) const;
	vector<size_t> SelectDEPopulation(const vector<DECandidate> &candidates,
		const GlobalParam &params, size_t population_size) const;
	vector<MorrisEffect> CalculateMorrisEffects(const vector<MorrisTrajectory> &trajectories,
		const vector<double> &scores, const vector<string> &errors) const;
	vector<MorrisSummary> SummarizeMorrisEffects(const vector<MorrisEffect> &effects,
		size_t n_params) const;
	MorrisResult EvaluateMorrisDesign(const vector<Catchment*> &catchments,
		const vector<MorrisTrajectory> &trajectories) const;
	double EvaluateSample(Catchment *catchment, const vector<double> &sample, SamplingMethod method) const;
	SamplingResult EvaluateDesign(const vector<Catchment*> &catchments, vector<vector<double>> design,
		size_t seed, std::ostream *output, SamplingMethod method) const;
	static bool ShouldSaveSample(double score);
	double EvaluateLHSSample(Catchment *catchment, const vector<double> &sample) const;
	static bool ShouldSaveLHSSample(double score);
	LHSResult EvaluateLHSDesign(Catchment *catchment, vector<vector<double>> design) const;
	LHSResult EvaluateLHSDesign(const vector<Catchment*> &catchments, vector<vector<double>> design,
		size_t seed, std::ostream *output) const;
	size_t CalCPosterior(GlobalConfig *gconfig,Catchment **catchments, GlobalParam *best_param);
	void FindBestParset(GlobalConfig *gconfig,Catchment **catchments, GlobalParam *best_param);
};
///////////////////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////////////////
class Mode {
public:
	Mode(GlobalConfig *gconfig);
	Mode(GlobalConfig *gconfig, MetData *metdata);
	~Mode();

	GlobalConfig *gconfig;
	GlobalParam *param;
	MetData *metdata;
	Catchment **catchments; 
	Catchment *help_catch;  // Helper catchment  

	RNG *rng;
	GlobalParam *best_param;
	GlobalParam *global_best_param;
	size_t n_params;
	void Calibrate();
	void OneThreadGradientSearch();
	bool AdjointGradientSearch();   // GRADIENT_METHOD 1. Returns false (parameters untouched) if the adjoint can not be used.
	void Simulate();
};
///////////////////////////////////////////////////////////////////////////////////////////
struct ZoneConfig {
    int zoneNr;                 // elevation zone nr, from 1 to number elevation zones
    double area;                // [km2] area in the elevation zone
    double elevation;           // [m] middle elevation of elevation zone
    double forestFraction;      // Forest fraction in each elevation zone (controls snow distribution)
};

///////////////////////////////////////////////////////////////////////////////////////////
// Class that carries out a regional calibration. This means using the same parameters in 
// all the catchments in the region. 
class RegionCal {
public:
	RegionCal(GlobalConfig *gconfig);
	RegionCal();
	~RegionCal();
	GlobalConfig **globeconfigs;
	Catchment **globecatch; 
	MetData *metdata;
	GlobalConfig *gconfig;  // We point to the gconfig
	GlobalParam *param;
	GlobalParam *best_param;
	GlobalParam *gparam;  // 
	size_t n_models;
	size_t stps;
	void run();
	void SimulateAllCatchments();
};
///////////////////////////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////////////////
// Virtual parent class
class LandCoverClass {
  public:
    LandCoverClass();
    virtual ~LandCoverClass();
    enum ENUM_LANDCOVER_CLASS lcc;
	GridCell *gridcell;
	
    double wb_init_water;
    double wb_sum_in;
    double wb_sum_out;
	double wb_exit_water;
	double area_fraction;
	double outflow_mm3;  // I have a bug with the waterbalance. Its right infront of me, but I cant see it. :)  => Sledge hammer. 
    virtual int Simulate(size_t t, double inflow_mm3);
	virtual void Init();
};
/////////////////////////////////////////////////////////////////////////////////////////


/////////////////////////////////////////////////////////////////////////////////////////
class Reservoir: public LandCoverClass {
    public:
    Reservoir(GridCell *gridcell);
    ~Reservoir();
    // VIRTUAL FUNCTIONS USED IN RESERVOIR/LAKE/OPENANDFOREST
    int Simulate(size_t t, double inflow_mm3);
    // Functions used only in Reservoir
	void Init();
};
/////////////////////////////////////////////////////////////////////////////////////////
class Lake: public LandCoverClass {
    public:
    Lake(GridCell *gridcell);
    ~Lake();
    // VIRTUAL FUNCTIONS USED IN RESERVOIR/LAKE/OPENANDFOREST
    int Simulate(size_t t, double inflow_mm3);
    void Init();
};
/////////////////////////////////////////////////////////////////////////////////////////
class OpenAndForest: public LandCoverClass {
    public:
    OpenAndForest(GridCell *gridcell );
    ~OpenAndForest();
	double ice;
	double liquid;
	double cold;
	double swe;
    double initial_soil_moisture;
    double linres_init;
	double swe_init;
    double linres;
    double released_liquid;
    double soilmoisture;
	double percolation_mm;
	double percolation_mm3;
	double snowmelt;
	double rainmelt;
	double direct_runoff;
	double evap;
	double ETpot;
	double Q;

    // VIRTUAL FUNCTIONS USED IN RESERVOIR/LAKE/OPENANDFOREST
    int Simulate(size_t t, double inflow_mm3);
	void Init();
	double meltIce(size_t t);
};
/////////////////////////////////////////////////////////////////////////////////////////
class LowerZone: public LandCoverClass {
    public:
    LowerZone(GridCell *gridcell );
    ~LowerZone();
    double ET_lake_mm3;
    double ET_lake_mm;
	double Qlz;
	double lowerzone_mm; 
	double inflow_lowerzone_mm;

    // VIRTUAL FUNCTIONS USED IN RESERVOIR/LAKE/OPENANDFOREST
    int Simulate(size_t t, double inflow_mm3);
	void Init();

};
/////////////////////////////////////////////////////////////////////////////////////////
// Class doing quantile mapping and regression. 
class QuantileMapper {
    public:
    QuantileMapper();
    ~QuantileMapper();
};
/////////////////////////////////////////////////////////////////////////////////////////
// In this class we test all classes for the correct memory usage. 
// We use Valgrind on the executable .
class MemoryChecker{
    public:
    MemoryChecker();
    ~MemoryChecker();
};
/////////////////////////////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////////////////////////////
// Class used to run multiresolution calibration and simulation.
///////////////////////////////////////////////////////////////////////////////////////////
// Discrete adjoint of the smoothed DRM model. Computes the gradient of the objective function with respect to
// all parameters (including the station weights) in the [0,1] parameter space used by Param::SetValueFrom01.
//
// Only the smoothed model is supported (SMOOTH_PRESET 1 or the equivalent keys), see CheckSupported().
// Use:  catchment->InitGridCells();  adj.SnapshotInitialStates();  catchment->Simulate();
//       catchment->CalcOneObjectiveFunction(start, end);  adj.ComputeGradient01(start, end, grad01, &objective);
// grad01 has one element per catchment->param->allparamlist entry, in the same order.
class Adjoint {
public:
	Adjoint(Catchment *catchment, GlobalConfig *gconfig);
	~Adjoint();

	// Returns false and a reason if the current settings are not supported by the adjoint.
	bool CheckSupported(string &reason) const;
	// Saves the initial state of every gridcell. Call after InitGridCells() (and ReadStartStateFile()), before Simulate().
	void SnapshotInitialStates();
	// Gradient of the objective selected with OJECTIVE_CRITERIA with respect to the [0,1] parameters.
	bool ComputeGradient01(const string &str_startdate, const string &str_enddate, vector<double> &grad01, double *objective = NULL);
	// For a start-state file, snapshot before simulation; otherwise the check defaults to the standard initial state.
	void CheckAgainstFiniteDifferences(const string &str_startdate, const string &str_enddate, double h);

	double max_forward_mismatch;   // Largest |Qsim(adjoint forward) - Qsim(model)| [m3/s] in the last ComputeGradient01 call
	double seconds_forward;
	double seconds_backward;

private:
	Catchment *catchment;
	GlobalConfig *gconfig;
	struct State { double ice, liq, cold, sm, lr, lz; };
	vector<State> initial_state;
	double initial_routing_storage = 0.0;
	void RestoreInitialStates();
};
///////////////////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////////////////
// Projected L-BFGS (Lbfgs.cpp). Maximises f(x) on the box [0,1]^n; x holds the start point and the result.
// fg(x, g) returns f(x) and writes df/dx into g. Return NaN to reject a point (the line search then shortens the step).
// progress(iteration, f, projected gradient max-norm, projected gradient L2 norm, max-component index) reports the accepted point.
// The index is x.size() when the projected gradient is zero; ties select the first nonzero maximum.
// Both norms use [0,1] parameter coordinates; gtol still applies only to the max-norm.
// evaluation has the same arguments, with a 1-based evaluation number instead of iteration.
// It reports every fg call, including the initial point and rejected trials; invalid evaluations have NaN norms.
struct LbfgsResult {
	double f;
	size_t iterations;
	size_t evaluations;
	string reason;
};
LbfgsResult LbfgsMaximize01(const std::function<double(const vector<double>&, vector<double>&)> &fg, vector<double> &x,
	size_t max_iter, size_t memory, double gtol,
	const std::function<void(size_t, double, double, double, size_t)> &progress = nullptr,
	const std::function<void(size_t, double, double, double, size_t)> &evaluation = nullptr);
///////////////////////////////////////////////////////////////////////////////////////////

class Multires {

public:
	Multires(GlobalConfig *gconfig);
	~Multires();

	GlobalConfig *gconfig;  // THis is the 1K global config.
	MetData *metdata;

	Catchment *catch1k;
	Catchment *catch2k;
	Catchment *catch5k;
	Catchment *catch10k;

    std::vector<Catchment*> catchlist;  // We will make a list of the four catchments 


	Mode *mode;


	GlobalConfig *gc2K;
	GlobalConfig *gc5K;
	GlobalConfig *gc10K;

	void CalibrateMultires();

};
///////////////////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////////////////
// One layer snow pack, reduced energy balance. State: three numbers, SWE is derived.
struct SnowState {
	double ice;    // [mm w.e.]
	double liq;    // [mm w.e.]
	double cold;   // Cold content [MJ m-2]
};
// Forcing for one timestep
struct SnowForcing {
	double snowfall, rainfall;     // [mm per step], after the rain/snow split and corrections
	double prcp_obs;               // [mm per step], precipitation before the corrections. Used for the cloud cover, so the calibrated corrections do not change the radiation
	double airt;                   // [degC]
	double shortrad;               // [W m-2]
	double rh;                     // [%]
	double wind;                   // [m s-1]
};
// Parameters of the snow model. These are the values that can get a gradient in the adjoint.
struct SnowPar {
	double albedo = 0.85;                // [-] Suggested range for calibration 0.6 - 0.9. Implement age of snow surface later
	double max_liquid_fraction = 0.05;   // [-] liquid held per mm of ice. Set from GlobalParam::maxLiquidFraction
	double turb_scale = 1.0;             // [-] multiplier on the sensible and latent heat fluxes
};
// Settings of the snow model that are not parameters.
struct SnowCfg {
	double dt = 3600.0;                  // [s]
	double eps_T = 0.03;                 // [degC] width of the smooth temperature hinge (SMOOTH_SNOW_EPS)
	double n = 100.0;                    // sharpness of the smooth min (SMOOTH_SNOW_N)
	double instrument_height = 2.0;      // [m]
	double snow_roughness = 0.001;       // [m]
};
// Result of the cooling/refreeze/warming/melt of the snow, with all intermediate values.
struct LayerMelt {
	double ice, liq, cold;                        // State after the step
	double E_pos, E_neg;                          // Smooth positive and negative part of the energy [MJ m-2]
	double cold_room, cold_add;                   // Room below the cold content limit, and the cold content added [MJ m-2]
	double refrozen, absorbed, melt_pot, melt;    // [mm], [MJ m-2], [mm], [mm]
};
// Liquid water held by the ice and the excess that drains.
struct LayerDrain {
	double retained, drained;                     // [mm]
};
// Everything computed in one timestep, kept for diagnostics and the adjoint backward pass.
struct SnowStep {
	SnowState s0;                  // State at the start of the step
	double ice1, liq1;             // After adding snowfall and rainfall
	double Tsnow;                  // Surface temperature used in the fluxes [degC]
	double Qadvected, Qsensible, Qlatent, Qlongwave, Qshortwave;   // [W m-2]
	double Qnet;                   // [W m-2]
	double net_energy;             // [MJ m-2 per step]
	double cold_cap;               // Limit for the build up of cold content [MJ m-2]
	LayerMelt m;                   // Cooling/refreeze/warming/melt
	LayerDrain d;                  // Liquid held and liquid leaving the snow pack
	double outflow;                // [mm per step] water leaving the snow pack
	double swe;                    // [mm]
};
///////////////////////////////////////////////////////////////////////////////////////////
class SnowPack {

	public:
	SnowPack(GlobalConfig *gconfig);
    ~SnowPack();

    GlobalConfig *gconfig;
	SnowPar par;

	SnowCfg MakeCfg() const;   // Settings from the GlobalConfig

	// One timestep. Wrapper around Step with the settings from the GlobalConfig and the parameters in par.
	void StepForward(const SnowForcing &f, const SnowState &s0, SnowStep &v, SnowState &s1) const;

	// One timestep as a pure function: s1 and v depend only on the arguments. Nothing is changed, nothing is printed.
	// s1 may be the same object as s0.
	static void Step(const SnowCfg &c, const SnowPar &p, const SnowForcing &f, const SnowState &s0, SnowStep &v, SnowState &s1);

	// Surface temperature, a smooth min(airt, 0) [degC]
	static double SurfaceTemperature(const SnowCfg &c, double airt);

	// Surface energy fluxes [W m-2] and net energy [MJ m-2 per step] written to v.
	static void CalcFluxes(const SnowCfg &c, const SnowPar &p, const SnowForcing &f, double Tsnow, SnowStep &v);

	// Cooling builds cold content (up to cold_cap) and refreezes liquid, warming removes cold content and then melts ice.
	static LayerMelt LayerEnergy(const SnowCfg &c, double ice, double liq, double cold, double net_energy, double cold_cap);

	// Liquid held by the ice, min(liquid, max_liquid_fraction * ice), and the excess that drains.
	static LayerDrain DrainLiquid(const SnowCfg &c, const SnowPar &p, double ice, double liq);

	static double CalcSensibleHeatFlux(double CH, double u, double airt, double Tsnow);
	static double CalcLatentHeatFlux(double CH, double u, double airt, double Tsnow, double rh);
	static double CalcLongwaveFlux(const SnowCfg &c, double airt, double Tsnow, double rh, double prcp);
	static double CalcShortwaveFlux(const SnowPar &p, double shortrad);

};
///////////////////////////////////////////////////////////////////////////////////////////
// Observed SWE and the comparison with the simulated SWE. Dates are keys YYYYMMDDHH as numbers.
struct SweReadStats {
	bool opened = false;
	bool header = false;       // The first line was a header
	size_t lines = 0;          // Data lines
	size_t matched = 0;        // Lines with a valid value at a time of the simulation
	size_t missing = 0;        // Lines with a value that is not a number or is negative
	size_t outside = 0;        // Lines with a time that is not in the simulation
	size_t bad = 0;           // Lines that could not be read
};
struct SweScore {
	size_t n = 0;                                   // Number of pairs
	double mean_obs = NAN, mean_sim = NAN;          // [mm]
	double bias = NAN, rmse = NAN;                  // sim - obs [mm]
	double nse = NAN, corr = NAN;                   // [-]
};
long SnowDateKey(size_t year, size_t month, size_t day, size_t hour);
// Reads a file with a date and a SWE value per line. obs gets one value per key, NAN where there is no valid value.
bool ReadObsSwe(const string &file, const vector<long> &keys, vector<double> &obs, SweReadStats &stats);
// Scores for the steps [from, to). Steps where one of the series is not a number are skipped.
SweScore ScoreSwe(const vector<double> &obs, const vector<double> &sim, size_t from, size_t to);
// Index of the largest value in [from, to), -1 if there is none
long PeakIndex(const vector<double> &x, size_t from, size_t to);
// First index after the peak where the value is below limit, -1 if there is none
long MeltOutIndex(const vector<double> &x, size_t from, size_t to, long peak, double limit);
///////////////////////////////////////////////////////////////////////////////////////////
class Snow2L {
	public:
	Snow2L(GlobalConfig *gconfig);
	~Snow2L();

	GlobalConfig *gconfig;
	MetData *metdata;
    Catchment *onecatch;

	SnowPack *snowpack; 
	size_t stps;

	// The whole simulation is kept, one element per timestep
	vector<SnowForcing> hist_forcing;
	vector<SnowStep> hist_step;
	vector<SnowState> hist_state;    // State at the end of the step
	vector<long> hist_key;           // Date as YYYYMMDDHH
	vector<double> obs_swe;          // Observed SWE, NAN where missing

	int RunSnow2LTest();
	int Simulate(); 
	void ValidateForcing();                      // Checks the ranges of the forcing, clamps small violations and prints a summary
	void WriteOutput(const string &filename);    // One line per timestep
	void Evaluate();                             // Totals, water balance and comparison with the observed SWE

};
///////////////////////////////////////////////////////////////////////////////////////////







#endif // _DRM_H
