#!/usr/delt/vic/py_env/boost_env/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     drm_catboost.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Trains and evaluates a CatBoost model for hydrological time-series prediction.
#
# ********************************************************************************/

####!/home/bernt/py_env/.gru/bin/python

from datetime import date, timedelta
from pathlib import Path
import numpy as np
import pandas as pd

from catboost import CatBoostRegressor

#from sklearn.metrics import root_mean_squared_error, r2_score

from sklearn.model_selection import train_test_split
import sys 
import argparse
from scipy.interpolate import interp1d




def calcNSE_KGE(obs, sim):
    # Compute NSE and KGE
    obs_mean = np.mean(obs)
    nse = 1.0 - np.sum((sim - obs) ** 2) / np.sum((obs - obs_mean) ** 2)
    r = np.corrcoef(obs, sim)[0, 1]
    alpha = np.std(sim) / np.std(obs)
    beta = np.mean(sim) / np.mean(obs)
    kge = 1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)
    return nse, kge


#######################################
# CatBoost features regression with DRM data


# 1. Lag Features (most important for time-series) These capture how past values influence the future.
# Common lags: 
# • 1 step lag (yesterday’s temperature)
# • Short lags: 1–7 days
# • Medium lags: 14, 30 days
# • Seasonal lags: 365 days (for yearly seasonality)
# CatBoost handles many features well, so you can experiment with a wide range of lags.


# 2. Rolling / Moving Window Statistics
# These capture trends and smooth behavior.
# Useful windows:
# • 3-day, 7-day, 14-day, 30-day, 90-day
# Typical statistics:
# • Rolling mean
# • Rolling median
# • Rolling min/max
# • Rolling standard deviation
# • Rolling sum (especially for precipitation)
# • Rolling quantiles (10%, 90%)
# Examples:
# • temp_roll_mean_7
# • precip_roll_sum_30
# • snow_roll_max_14
# These help the model understand accumulated effects (e.g., snowpack buildup, soil
# moisture trends).


# 3. Exponentially Weighted Moving Average (EWMA).
# Core Concept The most common implementation is the EWMA. 
# It is defined by a recursive formula where the current value is a weighted 
# combination of the newest observation and the previous average:
# \(S_{t}=\alpha \cdot x_{t}+(1-\alpha )\cdot S_{t-1}\) \(x_{t}\): 
# The newest data point.\(S_{t-1}\): The accumulated weighted average
#  of all previous points.\(\alpha \) (Alpha): The decay rate (0 to 1). 
# A higher \(\alpha \) makes the feature track recent changes more closely, 
# while a lower \(\alpha \) results in a smoother, more stable feature. 

# 4.Calendar / Seasonal Features
# Environmental data is highly seasonal.
# Add:
# • Day of year (1–365)
# • Month
# • Week of year
# • Hour (if hourly data)
# • Sine/cosine seasonal encoding:
# o sin(2π * day_of_year / 365)
# o cos(2π * day_of_year / 365)
# These help CatBoost learn yearly cycles without overfitting.


# Domain-Specific Derived Features
# Environmental variables interact in meaningful ways.
# Examples:
# • Temperature–precipitation interactions
# (rain vs snow depends on temperature)
# • Snowmelt indicators
# (positive degree days, cumulative thaw)
# • Soil moisture deficit
# (soil moisture vs evapotranspiration)
# • Freeze–thaw cycles
# (count of days crossing 0°C)
# • Growing degree days
# (useful for vegetation models)
# These often give large performance boosts because they encode physical processes.


# Cross-Features (CatBoost handles these well)
# CatBoost is particularly good at learning interactions.
# Examples:
# • temp * precipitation
# • soil_moisture / evapotranspiration
# • snow_depth * temp_lag_1
# You can also let CatBoost discover interactions automatically, but adding
# domain-specific ones helps.

# 7. Cumulative Features
# Useful for variables that accumulate over time.
# Examples:
# • Cumulative precipitation over the season
# • Cumulative snow depth
# • Cumulative positive degree days

# Sensitivity: General business information

# • Cumulative negative degree days
# These capture long-term environmental memory.


# Anomaly / Change Features
# These highlight sudden changes.
# Examples:
# • Day-to-day difference: temp_diff_1 = temp - temp_lag_1
# • Percentage change
# • Z-score anomalies
# • Spike detection (e.g., sudden rainfall)
# CatBoost can learn from these abrupt shifts.

# 9. Fourier Features (for strong seasonality)
# Useful when seasonality is smooth and periodic.
# Example:
# • Fourier series with 2–4 harmonics for yearly cycles
# These can outperform simple month/day features in some cases.

# 10. Window-Based Event Counts
# Count how often something happened in a window.
# Examples:
# • Number of freezing days in last 30 days
# • Number of rainy days in last 14 days
# • Number of snowmelt days in last 7 days
# These capture patterns rather than raw values.

# 11. Target Encoding (if you have categories)
# If your data includes:

# Sensitivity: General business information
# • station ID
# • region
# • land cover type
# You can use CatBoost’s built-in target encoding safely.


def main(argv):

    parser = argparse.ArgumentParser(
        description=__doc__,
        usage="%(prog)s -d drm_output.txt -p precipitation.txt -a airtemperature.txt -q obs_runoff.txt",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('-d', help="DRM outputfile providing gauged or ungauged information.", required=True)
    parser.add_argument('-p', help="Precipitation rawdata file containing the stations that were used during calibration ", required=True)
    parser.add_argument('-a', help="Airtemperature rawdata file containing the stations that were used during calibration ", required=True)
    parser.add_argument('-q', help="Observed streamflow", required=True)

    if len(argv) <= 1:
        parser.print_help()
        parser.exit(0)

    args = parser.parse_args()

    # Experiment A
    train_startdate = date(2005,9,1)
    train_enddate   = date(2020,8,31)
    test_startdate  = date(2020,9,1)
    test_enddate    = date(2025,12,31)

    drm_output_file = args.d
    precipitation_file = args.p
    airtemperature_file = args.a
    obs_runoff = args.q

    print("DRM output file:", drm_output_file)
    print("Precipitation file:", precipitation_file)
    print("Airtemperature file:", airtemperature_file)
    print("Observed runoff file:", obs_runoff)

    if not Path(drm_output_file).is_file():
        parser.error(f"DRM output file not found: {drm_output_file}")
    
    if not Path(precipitation_file).is_file():
        parser.error(f"Precipitation file not found: {precipitation_file}")

    if not Path(airtemperature_file).is_file():
        parser.error(f"Airtemperature file not found: {airtemperature_file}")

    if not Path(obs_runoff).is_file():
        parser.error(f"Observed runoff file not found: {obs_runoff}")


    # Load the date column as int64 to avoid float precision loss
    #dates = np.loadtxt(drm_output_file, skiprows=1, usecols=[0], dtype=np.int64)

    # Load DRM data, note that we remove the date colum further down. 
    drmdata = np.loadtxt(drm_output_file, skiprows=1, usecols=range(0, 17))

    prcpdata = np.loadtxt(precipitation_file , skiprows=1, usecols=[1,2,3,4,5,6,7,8])   
    airtdata = np.loadtxt(airtemperature_file , skiprows=1, usecols=[1,2,3,4,5,6,7,8])
    qobsdata = np.loadtxt(obs_runoff , skiprows=1)
    qobs_dates = np.loadtxt(obs_runoff, skiprows=1, usecols=[0], dtype=np.int64)

    np.set_printoptions(suppress = True, formatter = {'float_kind':'{:.3f}'.format})

    str_startdate = "%d" % (qobs_dates[0])
    str_enddate   = "%d" % (qobs_dates[-1])
    startdate = date(int(str_startdate[0:4]), int(str_startdate[4:6]), int(str_startdate[6:8]))    
    enddate   = date(int(str_enddate[0:4]), int(str_enddate[4:6]), int(str_enddate[6:8]))
    print("Start date:", startdate)
    print("End date:  ", enddate)

    num_days = (enddate - startdate).days + 1
    delta = timedelta(days=1)


    #-----------------------------------------------------------------------------
    # 1. Lag Features (most important for time-series) These capture how past values influence the future.
    # Common lags:  1 step lag (yesterday’s temperature), 1–7 days, 14, 30 days, 365 days 
    # CatBoost handles many features well, so you can experiment with a wide range of lags.
    current_date = startdate
    lag_features = np.zeros((num_days, 9), dtype=np.float32)
    print(drmdata.shape)

    mydates = [] 


    d = 0
    while current_date <= enddate:
        formatted_date = current_date.strftime("%Y%m%d")
        mydates.append(formatted_date)
        # Yesterdays prcp and airt from DRM data as lag-1 features
        if(d > 2): 
            prcp_lag1 = drmdata[d-1, 1]
            airt_lag1 = drmdata[d-1, 2]
            rain_lag1  = drmdata[d-1, 3]
            snow_lag1  = drmdata[d-1, 4]
            swe_lag1   = drmdata[d-1, 5]
            lz_lag1    = drmdata[d-1, 12]
            baseflow_lag1 = drmdata[d-1, 13]
            etlake_lag1   = drmdata[d-1, 14]
            runoff_lag1   = drmdata[d-1, 15]
        else:
            prcp_lag1 = 0.0 
            airt_lag1 = 0.0
            rain_lag1 = 0.0
            snow_lag1 = 0.0
            swe_lag1  = 0.0
            lz_lag1   = 0.0
            baseflow_lag1 = 0.0
            etlake_lag1   = 0.0
            runoff_lag1   = 0.0

        lag_features[d, 0] = prcp_lag1
        lag_features[d, 1] = airt_lag1
        lag_features[d, 2] = rain_lag1
        lag_features[d, 3] = snow_lag1
        lag_features[d, 4] = swe_lag1
        lag_features[d, 5] = lz_lag1    
        lag_features[d, 6] = baseflow_lag1
        lag_features[d, 7] = etlake_lag1
        lag_features[d, 8] = runoff_lag1
        d += 1
        current_date += delta
    #-----------------------------------------------------------------------------

    #-----------------------------------------------------------------------------
    # Calendar / Seasonal Features
    # Day of year (1–365), Month, Week of year
    # Sine/cosine seasonal encoding: sinday(2π * day_of_year / 365), cosday(2π * day_of_year / 365)
    # These help CatBoost learn yearly cycles without overfitting

    current_date = startdate

    seasonal_features = np.zeros((num_days, 5), dtype=np.float32)

    d = 0
    while current_date <= enddate:
        day_of_year = current_date.timetuple().tm_yday
        month = current_date.month

        #week_of_year = current_date.isocalendar().week
        week_of_year = current_date.isocalendar()[1]

        cosday = np.cos(2 * np.pi * day_of_year / 366)
        sinday = np.sin(2 * np.pi * day_of_year / 366)
        formatted_date = current_date.strftime("%Y%m%d")
        #print(formatted_date, day_of_year, month, week_of_year, cosday, sinday)
        seasonal_features[d, 0] = day_of_year
        seasonal_features[d, 1] = month
        seasonal_features[d, 2] = week_of_year
        seasonal_features[d, 3] = cosday
        seasonal_features[d, 4] = sinday
        d += 1
        current_date += delta
    #-----------------------------------------------------------------------------
    
    # Remove columns columns (Date, prcp, airt) from the DRM data
    drmdata = drmdata[:, 1:]
    
    features = np.hstack((drmdata, airtdata, prcpdata, lag_features, seasonal_features))
    #features = np.hstack((airtdata, prcpdata, lag_features, seasonal_features))

    target = qobsdata[:, 1]  # Assuming the second column is the target variable (streamflow)

    #np.savetxt("features.txt", features, fmt="%.4f")
    #np.savetxt("target.txt", target, fmt="%.4f")

    start_idx = max(0, (train_startdate - startdate).days)
    end_idx = min(num_days - 1, (train_enddate - startdate).days)

    train_features = features[start_idx:end_idx + 1]
    train_target = target[start_idx:end_idx + 1]

    test_features = features[end_idx + 1:num_days-1]
    test_target = target[end_idx + 1:num_days-1]

    # Remove negative target records and keep features aligned
    valid_mask = train_target >= 0
    train_features = train_features[valid_mask]
    train_target = train_target[valid_mask]

    valid_mask = test_target >= 0
    test_features = test_features[valid_mask]
    test_target = test_target[valid_mask]
    

    # Log-transform the target variable to handle skewness
    Qlog = np.log(train_target+0.01)
    train_target = Qlog

    Qlog = np.log(test_target+0.01)
    test_target = Qlog

    # Have to transform back when calculating the RMSE, KGE, NSE, etc. 

    model = CatBoostRegressor(
        iterations=20000,
        depth=5,
        learning_rate=0.005,
        loss_function="RMSE",
        l2_leaf_reg=1,
        random_seed=42,
        verbose=False,
    )

    model.fit(train_features, train_target, eval_set=(test_features, test_target), use_best_model=True)

    train_preds = model.predict(train_features)
    train_preds = np.exp(train_preds) - 0.01
    y_train = np.exp(train_target) - 0.01

    nse,kge = calcNSE_KGE(y_train, train_preds)
    print(f"Train NSE: {nse:.4f}")
    print(f"Train KGE: {kge:.4f}")

    predictions = model.predict(test_features)

    # Inverse log-transform the predictions and y_test
    predictions = np.exp(predictions) - 0.01
    y_test = np.exp(test_target) - 0.01

    nse,kge = calcNSE_KGE(y_test, predictions)
    print(f"Test NSE: {nse:.4f}")
    print(f"Test KGE: {kge:.4f}")

    all_preds = model.predict(features)
    all_preds = np.exp(all_preds) - 0.01

    actuals = target.flatten()
    all_preds = all_preds.flatten()

    header_str = "Date Actual Predicted"
    with open("all_results_catboost.txt", 'w') as f:
        f.write(header_str + '\n')
        for row in range(len(mydates)):
            outstr = "%s %.2f %.2f\n" % (mydates[row], actuals[row], all_preds[row])
            f.write(outstr)
    print("Combined actuals and predictions saved to all_results_catboost.txt")

    # Save the model
    model_filepath = "catboost_model.cbm"
    model.save_model(model_filepath, format="cbm")
    print(f"Model saved to {model_filepath}")

    # To convert to Python code (standalone) or JSON, you can use:
    #model.save_model("catboost_model.py", format="python")
    model.save_model("catboost_model.json", format="json")

#---------------------------------------------------
# MAIN STARTS HERE
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------


