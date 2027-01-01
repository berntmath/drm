#!/usr/delt/vic/py_env/tf_env/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     drm_cnn.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Trains and evaluates a convolutional neural network for hydrological prediction.
#
# ********************************************************************************/

#!/home/bernt/py_env/cnn_env/bin/python



from datetime import date, timedelta
from pathlib import Path
from xml.parsers.expat import model
import numpy as np
import sys 
import argparse
import feature_engeering

from tensorflow.keras.models import Sequential
from tensorflow.keras.layers import Conv1D, MaxPooling1D, Flatten, Dense, Dropout
from tensorflow.keras.models import load_model


#-------------------------------------------------------------------------------------
def calcNSE_KGE(obs, sim):
    # Compute NSE and KGE
    obs_mean = np.mean(obs)
    nse = 1.0 - np.sum((sim - obs) ** 2) / np.sum((obs - obs_mean) ** 2)
    r = np.corrcoef(obs, sim)[0, 1]
    alpha = np.std(sim) / np.std(obs)
    beta = np.mean(sim) / np.mean(obs)
    kge = 1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)
    return nse, kge

#-------------------------------------------------------------------------------------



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

    # Experiment A - 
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

    LOOKBACK = 365


    # DRM daqta with all columns 
    #drmdata = np.loadtxt(drm_output_file, skiprows=1, usecols=range(0, 17))

    # We select only some columns from the DRM output
    # We scip Date (col 0)  , coldcontent (col 6) and et_pot (col 10). 
    drmdata = np.loadtxt(drm_output_file , skiprows=1, usecols=[1,2,3,4,5,7,8,9,11,12,13,14,15,16])
    prcpdata = np.loadtxt(precipitation_file , skiprows=1, usecols=[1,2,3,4,5,6,7,8])   
    airtdata = np.loadtxt(airtemperature_file , skiprows=1, usecols=[1,2,3,4,5,6,7,8])
    qobsdata = np.loadtxt(obs_runoff , skiprows=1, usecols=[1])  # Observed runoff values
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

    fe = feature_engeering.FeatureEngineer()
    seasonal_features = fe.makeSeasonalFeatures(startdate, enddate, normalize=True)
    print("Seasonal features shape:", seasonal_features.shape)
    print(seasonal_features[0:3])


    # We have to scale the data using information from the training period only.
    # So we need to find min, max, mean,stdev, etc for the training period, and use this to also scale the test period
    # We scale all data using information only from the training period
    # We put together a large dataset with all the datan we need for training/testing
    # We prepaire it for the GRU neural network. 
    # Then we split into training and testing and ignore bad target values (like negative runoff)

    train_start_idx = (train_startdate - startdate).days
    train_end_idx   = (train_enddate - startdate).days
    print("Training data indices: %d - %d" % (train_start_idx, train_end_idx))

    test_start_idx = (test_startdate - startdate).days
    test_end_idx = (test_enddate - startdate).days
    print("Test data indices: %d - %d" % (test_start_idx, test_end_idx))


    # Now we can standardize/normalize the data
    # First precipitation
    prcpdata = np.log1p(prcpdata)  # log1p means that we add 1.0 to the data before we take log, to avoid log(0)
    prcp_train = prcpdata[train_start_idx:train_end_idx+1 , :]
    prcp_train_min = np.min(prcp_train)
    prcp_train_max = np.max(prcp_train)

    # Now we use the information from the train period only to normalize the whole dataset
    prcpdata = (prcpdata - prcp_train_min) / (prcp_train_max - prcp_train_min + 1e-6)

    # Airtemperature data
    # We make a general assumption that airtemperature is always > -40 C
    # To normalize it we add 40 and divide by 80 to get it into the range 0.0 - 1.0
    # If there are som occational values outside the range it likely wont matter since it is freezing or boiling. 
    airtdata = (airtdata + 40.0) / 80.0

    # Now we work on the DRM data. Note that for the DRM we need to treat each column separately, 
    # as they represent different physical processes 
    num_drm_columns = drmdata.shape[1]

    # Airt is now col 1. We add 40 and divide by 80
    drmdata[:, 1] = (drmdata[:, 1] + 40.0) / 80.0

    drmdata = np.log1p(drmdata)

    # Extract only the training period to find column minima
    drm_train_data = drmdata[train_start_idx:train_end_idx+1 , :]
    
    drm_train_column_mins = np.min(drm_train_data, axis=0)  # Arrays of minima for each column
    drm_train_column_maxs = np.max(drm_train_data, axis=0)

    # Now we min-max scale each individual column in the DRM data
    for c in range(num_drm_columns):
        drm_col = drmdata[:, c]
        drm_col_min = drm_train_column_mins[c]
        drm_col_max = drm_train_column_maxs[c]
        # Now we use the information from the train period only, to normalize the whole dataset
        drmdata[:, c] = (drmdata[:, c] - drm_col_min) / (drm_col_max - drm_col_min + 1e-6)

    # Now we work on the observed runoff data
    # We do have some missing data and they are flagged with -99. 
    # We cannot take log of these before they are removed from the data.

    # We extract the data for the training period. 
    # We take log and find min and max. 

    qobs_train = qobsdata[train_start_idx:train_end_idx+1]
    qobs_train = qobs_train[qobs_train >= 0]  # Remove negative values for min/max calculation
    qobs_train = np.log1p(qobs_train)  # log1p means
    qobs_train_min = np.min(qobs_train)
    qobs_train_max = np.max(qobs_train)
    print("Observed runoff training data min (log1p): %.6f" % (qobs_train_min))
    print("Observed runoff training data max (log1p): %.6f" % (qobs_train_max))


    features = np.hstack((prcpdata, airtdata, drmdata, seasonal_features))
    #features = np.hstack((prcpdata, airtdata, seasonal_features))
    target = qobsdata

    np.savetxt("gru_features.txt", features, fmt="%.6f")
    np.savetxt("gru_target.txt", target, fmt="%.6f")


    print("Training data indices: %d - %d" % (train_start_idx, train_end_idx))
    print("Test data indices: %d - %d" % (test_start_idx, test_end_idx))

    # We start LOOKBACK days before the claibration period
    Xtrain, ytrain = [], []
    for i in range(train_start_idx-LOOKBACK, train_end_idx-LOOKBACK):
        # We need to check wether we have negative observed data in the target
        if target[i + LOOKBACK] < 0:
            continue  # Skip this sample due to invalid target value
        Xtrain.append(features[i : i + LOOKBACK])
        obs = target[i + LOOKBACK]
        obs = np.log1p(obs)
        obs = (obs - qobs_train_min) / (qobs_train_max - qobs_train_min + 1e-6)
        ytrain.append(obs)        # scalar target
  


    # Now we prepare the test data
    Xtest, ytest = [], []
    for i in range(test_start_idx-LOOKBACK, test_end_idx-LOOKBACK):
        # We need to check wether we have negative observed data in the target
        if target[i + LOOKBACK] < 0:
            continue  # Skip this sample due to invalid target value
        Xtest.append(features[i : i + LOOKBACK])
        obs = target[i + LOOKBACK]
        obs = np.log1p(obs)
        obs = (obs - qobs_train_min) / (qobs_train_max - qobs_train_min + 1e-6)
        ytest.append(obs)        # scalar target
    
    print(np.min(ytest) , np.max(ytest))
    
    Xtrain = np.array(Xtrain)
    ytrain = np.array(ytrain)
    Xtest = np.array(Xtest)
    ytest = np.array(ytest)

    recs, timesteps, num_features = Xtrain.shape

    print("Number of training samples:", recs)
    print("Number of features:", num_features)
    print("Xtrain shape:", Xtrain.shape)
    print("ytrain shape:", ytrain.shape)


    # Now we prepare all the data
    Xall, yall = [], []
    mydates = []

    all_end_idx = (enddate - startdate).days
    for i in range(0, all_end_idx-LOOKBACK+1):
        mydates.append(startdate + timedelta(days=i + LOOKBACK))
        Xall.append(features[i : i + LOOKBACK])
        obs = target[i + LOOKBACK]
        obs = np.log1p(obs)
        obs = (obs - qobs_train_min) / (qobs_train_max - qobs_train_min + 1e-6)
        yall.append(obs)        # scalar target
    
    print(np.min(yall) , np.max(yall))


    Xall = np.array(Xall)
    yall = np.array(yall)


    # MaxPooling1D(pool_size=1),
    # Conv1D(filters=4, kernel_size=2, activation='tanh'),
    model = Sequential([
        Conv1D(filters=1, kernel_size=4, activation='selu', input_shape=(LOOKBACK, num_features)),
        Flatten(),
        Dense(8, activation='tanh'),
        Dense(8, activation='tanh'),
        Dense(1, activation='linear')
    ])


    model.compile(optimizer='adam', loss='mse')
    model.summary()

    epochs = 200

    model.fit(Xtrain, ytrain, epochs=epochs, batch_size=365, validation_split=0.0)

    train_preds = model.predict(Xtrain)
    print("Train predictions shape:", train_preds.shape)
    test_preds = model.predict(Xtest)
    print("Test predictions shape:", test_preds.shape)
    
    # We convert back to original scale
    train_preds = train_preds * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    train_preds = np.expm1(train_preds)  # inverse of log1p

    train_actuals = ytrain * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    train_actuals = np.expm1(train_actuals)  # inverse of log1p

    train_nse,train_kge = calcNSE_KGE(train_actuals.flatten() , train_preds.flatten())

    # We convert back to original scale
    test_preds = test_preds * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    test_preds = np.expm1(test_preds)  # inverse of log1p

    actuals = ytest * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    actuals = np.expm1(actuals)  # inverse of log1p
    nse,kge = calcNSE_KGE(actuals.flatten() , test_preds.flatten())

    print(f"Cal_NSE: {train_nse:.4f}")
    print(f"Cal_KGE: {train_kge:.4f}")
    print(f"Val_NSE: {nse:.4f}")
    print(f"Val_KGE: {kge:.4f}")


    # Save the entire model (architecture + weights + optimizer state)
    model_filename = "drm_cnn_model.keras"
    model.save(model_filename)
    print(f"Model saved to {model_filename}")

    # Load the model back in
    loaded_model = load_model(model_filename)
    print(f"Model loaded from {model_filename}")

    # Prepare Xall for prediction (convert list to numpy array)
    Xall = np.array(Xall)
        
    # Predict using the loaded model
    all_preds_scaled = loaded_model.predict(Xall)

    # Inverse transform predictions
    all_preds = all_preds_scaled * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    all_preds = np.expm1(all_preds)


    actuals = yall * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    actuals = np.expm1(actuals)  # inverse of log1p

    # We have negative number in actuals where there were missing data. We keep them as is in the output file
    #nse,kge = calcNSE_KGE(actuals.flatten() , all_preds.flatten())
    #print(f"All NSE: {nse:.4f}")
    #print(f"ALL KGE: {kge:.4f}")


    # Combine actuals and predictions
    # Convert dates to %Y%m%d string format
    mydates = [d.strftime("%Y%m%d") for d in mydates]

    combined_results = np.column_stack((mydates, actuals.flatten(), all_preds.flatten()))

    header_str = "Date Actual Predicted"
    with open("all_results_cnn.txt", 'w') as f:
        f.write(header_str + '\n')
        for row in combined_results:
            f.write(f"{row[0]} {float(row[1]):.3f} {float(row[2]):.3f}\n")
    print("Combined actuals and predictions saved to all_results_cnn.txt")



#---------------------------------------------------
# MAIN STARTS HERE
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------




