#!/home/bernt/py_env/.gru/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     feature_engeering.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Builds lagged, rolling, and other features for time-series prediction models.
#
# ********************************************************************************/

from datetime import date, timedelta
import numpy as np





#######################################
# FEATURE ENGINEERING 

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

class FeatureEngineer:

    def __init__(self):
        self.data = None 

    #-----------------------------------------------------------------------------
    # Calendar / Seasonal Features
    # Day of year (1–365), Month, Week of year
    # Sine/cosine seasonal encoding: sinday(2π * day_of_year / 365), cosday(2π * day_of_year / 365)
    # These help CatBoost learn yearly cycles without overfitting
    def makeSeasonalFeatures(self, startdate, enddate, normalize=False):

        print("Start date:", startdate)
        print("End date:  ", enddate)

        num_days = (enddate - startdate).days + 1
        delta = timedelta(days=1)

        current_date = startdate

        seasonal_features = np.zeros((num_days, 5), dtype=np.float32)

        d = 0
        while current_date <= enddate:
            day_of_year = current_date.timetuple().tm_yday
            month = current_date.month
            week_of_year = current_date.isocalendar()[1]
            cosday = np.cos(2 * np.pi * day_of_year / 366)
            sinday = np.sin(2 * np.pi * day_of_year / 366)
            seasonal_features[d, 0] = day_of_year
            seasonal_features[d, 1] = month
            seasonal_features[d, 2] = week_of_year
            seasonal_features[d, 3] = cosday
            seasonal_features[d, 4] = sinday
            d += 1
            current_date += delta
        
        if normalize:
            # Normalize features to [0, 1] range
            seasonal_features[:, 0] /= 366.0  # day_of_year
            seasonal_features[:, 1] /= 12.0   # month
            seasonal_features[:, 2] /= 53.0   # week_of_year
            # cosday and sinday are already in [-1, 1], no need to normalize

        return seasonal_features
    #-----------------------------------------------------------------------------
    def standardize(self, indata, uselog=True):
        if uselog:
            indata = np.log1p(indata - np.min(indata) + 1e-6)  # log(1 + x) to handle zero/negative values
        self.mean = np.mean(indata)
        self.std = np.std(indata)
        standardized_data = (indata - self.mean) / self.std
        return standardized_data
    #-----------------------------------------------------------------------------
    def normalize(self, indata, uselog=True):
        if uselog:
            indata = np.log1p(indata - np.min(indata) + 1e-6)  # log(1 + x) to handle zero/negative values
        
        self.min_val = np.min(indata)
        self.max_val = np.max(indata)

        normalized_data = (indata - self.min_val) / (self.max_val - self.min_val + 1e-6)
        return normalized_data
    #-----------------------------------------------------------------------------

    # Here we can scale the data to have a new min or max. If 0 and 1 is used it the same as normalization
    def minmax_scale(self, indata, new_min=0.0, new_max=1.0, uselog=True):
        if uselog:
            indata = np.log1p(indata - np.min(indata) + 1e-6)  # log(1 + x) to handle zero/negative values
        min_val = np.min(indata)
        max_val = np.max(indata)
        scaled_data = (indata - min_val) / (max_val - min_val + 1e-6)
        scaled_data = scaled_data * (new_max - new_min) + new_min
        return scaled_data
    #-----------------------------------------------------------------------------
    # Add more feature engineering methods as needed









