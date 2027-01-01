#!/usr/delt/vic/py_env/gru_env/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     drm_gru.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Trains and evaluates a GRU neural network for hydrological time-series prediction.
#
# ********************************************************************************/

# /home/bernt/py_env/.gru/bin/python


from datetime import date, timedelta
from pathlib import Path
import pandas as pd
import numpy as np
import torch
import sys 
import torch.nn as nn

#import matplotlib.pyplot as plt

import argparse
import feature_engeering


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
def my_mse_loss(pred, target):
    return torch.mean((pred - target) ** 2)

#-------------------------------------------------------------------------------------
def nse_loss(pred, target):
    pred = pred.squeeze()
    target = target.squeeze()
    numerator = torch.sum((target - pred)**2)
    denominator = torch.sum((target - torch.mean(target))**2) + 1e-8
    return numerator / denominator

#-------------------------------------------------------------------------------------
class StreamflowGRU(nn.Module):
    def __init__(self, input_size, hidden1=64, hidden2=32):
        super().__init__()

        # class torch.nn.GRU(
        #   input_size, hidden_size, num_layers=1, 
        #   bias=True, batch_first=False, dropout=0.0, 
        #   bidirectional=False, device=None, dtype=None)

        self.gru1 = nn.GRU(
            input_size=input_size,
            hidden_size=hidden1,
            batch_first=True,
            dropout=0.0,
            num_layers=1
        )
        self.gru2 = nn.GRU(
            input_size=hidden1,
            hidden_size=hidden2,
            batch_first=True,
            dropout=0.0,
            num_layers=1
        )

        # nn.Sigmoid: The logistic function, which outputs values between 0 and 1
        # nn.Tanh: The hyperbolic tangent function, which outputs values between -1 and 1.
        # SiLU (nn.SiLU) (also known as Swish): The Sigmoid Linear Unit, another effective modern activation function.
        # Softplus (nn.Softplus): A smooth approximation of the ReLU function.
        
        self.tanh = nn.Tanh()
        self.sigmoid = nn.Sigmoid()
        #self.softplus = nn.Softplus(hidden2, 1)
        self.softplus = nn.Softplus()
        self.fc = nn.Linear(hidden2, 1)

    def forward(self, x):
        out, _ = self.gru1(x)
        #out, _ = self.gru2(out)
        out = out[:, -1, :]      # last timestep
        out = self.tanh(out)
        #out = self.softplus(out)
        out = self.sigmoid(out)
        out = self.fc(out)
        return out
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

    # Experiment A - We have to start one year back since we have lookback of 365. 
    train_startdate = date(2004,9,1)
    train_enddate   = date(2020,8,31)

    test_startdate  = date(2019,9,1)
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
    #prcp_train = prcpdata[train_start_idx:train_end_idx+1 , :]
    #prcp_test = prcpdata[test_start_idx:test_end_idx+1 , :]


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

    print(np.min(ytrain) , np.max(ytrain))


    Xtrain = torch.tensor(np.stack(Xtrain), dtype=torch.float32)
    ytrain = torch.tensor(np.array(ytrain), dtype=torch.float32).unsqueeze(-1)
    print("Training data shape:", Xtrain.shape, ytrain.shape)

    recs, cols,rows = Xtrain.shape
    print("Number of records: %d , Number of columns: %d , Number of rows: %d" % (recs, cols, rows))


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
    
    dataset = torch.utils.data.TensorDataset(Xtrain, ytrain)
    loader = torch.utils.data.DataLoader(dataset, batch_size=32, shuffle=True)

    model = StreamflowGRU(input_size=rows, hidden1=rows, hidden2=rows)
    
    # model = GRUNet(input_size=rows, hidden_size=rows+10, output_dim=1)
    # model = PositiveGRU(input_dim=rows, hidden_dim=rows+5, output_dim=1)

    criterion = nn.MSELoss()
    optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

    epochs = 200

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device}")
    model.to(device)

    for epoch in range(epochs):
        model.train()
        total_loss = 0
        for X_batch, y_batch in loader:
            X_batch, y_batch = X_batch.to(device), y_batch.to(device)
            optimizer.zero_grad()
            y_pred = model(X_batch)
            loss = criterion(y_pred, y_batch)
            # loss = nse_loss(y_pred, y_batch)   # custom loss here
            loss.backward()
            optimizer.step()
            total_loss += loss.item()
        print(f"Epoch {epoch+1}/{epochs}, Loss: {total_loss/len(loader):.4f}")

    # Calculate the NSE and KGE for the training period 
    model.eval()
    train_predictions = []
    train_actuals = []  
    with torch.no_grad():
        for X_batch, y_batch in loader:
            X_batch = X_batch.to(device)
            y_pred = model(X_batch)
            train_predictions.extend(y_pred.cpu().numpy())
            train_actuals.extend(y_batch.numpy())

    # Convert to arrays
    train_predictions = np.array(train_predictions)
    train_actuals = np.array(train_actuals)
    # We convert back to original scale
    train_predictions = train_predictions * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    train_predictions = np.expm1(train_predictions)  # inverse of log1p
    train_actuals = train_actuals * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    train_actuals = np.expm1(train_actuals)  # inverse of log1p
    train_nse,train_kge = calcNSE_KGE(train_actuals.flatten() , train_predictions.flatten())
    print(f"Train NSE: {train_nse:.4f}")
    print(f"Train KGE: {train_kge:.4f}")
    

    # Now we evaluate on the test set
    test_dataset = torch.utils.data.TensorDataset(torch.tensor(np.stack(Xtest), dtype=torch.float32),
                                                  torch.tensor(np.array(ytest), dtype=torch.float32).unsqueeze(-1))
    loader = torch.utils.data.DataLoader(test_dataset, batch_size=32, shuffle=False)

    model.eval()
    predictions = []
    actuals = []

    with torch.no_grad():
        for X_batch, y_batch in loader:
            X_batch = X_batch.to(device)
            y_pred = model(X_batch)
            predictions.extend(y_pred.cpu().numpy())
            actuals.extend(y_batch.numpy())

    # Convert to arrays
    predictions = np.array(predictions)
    actuals = np.array(actuals)

    print("Test MSE:", np.mean((predictions - actuals)**2))

    # We convert back to original scale
    predictions = predictions * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    predictions = np.expm1(predictions)  # inverse of log1p
    actuals = actuals * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    actuals = np.expm1(actuals)  # inverse of log1p

    nse,kge = calcNSE_KGE(actuals.flatten() , predictions.flatten())

    print(f"Cal_NSE: {train_nse:.4f}")
    print(f"Cal_KGE: {train_kge:.4f}")
    print(f"Val_NSE: {nse:.4f}")
    print(f"Val_KGE: {kge:.4f}")

    # Save actual and predicted values to a text file
    #simpreds = np.column_stack((actuals, predictions))
    #np.savetxt("all_results_gru.txt", simpreds, fmt="%.6f", delimiter="\t", header="Actual\tPredicted", comments="")

    # -------------------------------------------------------------------------------------
    # Save Model Weights and Architecture
    # -------------------------------------------------------------------------------------

    # 1. Save state dictionary (Weights only - Recommended)
    weights_path = "gru_weights.pth"
    torch.save(model.state_dict(), weights_path)
    print(f"Model weights saved to {weights_path}")

    # 2. Save full model (Architecture + Weights - using Pickle)
    full_model_path = "gru_full_model.pth"
    torch.save(model, full_model_path)
    print(f"Full model architecture and weights saved to {full_model_path}")

    # -------------------------------------------------------------------------------------
    # Reload Model
    # -------------------------------------------------------------------------------------
    
    # Re-instantiate the model structure with the same parameters used during training
    # Note: 'rows' variable from earlier contains the input feature dimension
    loaded_model = StreamflowGRU(input_size=rows, hidden1=rows, hidden2=rows)
    
    # Load the weights
    loaded_model.load_state_dict(torch.load(weights_path))
    loaded_model.to(device)
    loaded_model.eval()
    print("Model reloaded successfully.")
    

    # -------------------------------------------------------------------------------------
    # Predict on All Available Data
    # -------------------------------------------------------------------------------------
    print("Generating predictions for the full dataset...")

    X_all = []
    y_all_obs_raw = []
    
    # Iterate through the entire available feature set
    # We need LOOKBACK days to make the first prediction.
    total_len = len(features)
    mydates = []
    # Generate sequences for the whole time period
    for i in range(0, total_len - LOOKBACK):
        mydate = startdate + timedelta(days=i + LOOKBACK)
        mydates.append(mydate)
        # Input window
        X_all.append(features[i : i + LOOKBACK])
        # Target (Observation) corresponding to the end of the window
        # We store the raw value even if it is negative (-99), for the output file
        y_all_obs_raw.append(target[i + LOOKBACK])

    # Convert to Tensor
    X_all_tensor = torch.tensor(np.stack(X_all), dtype=torch.float32)

    # Create a DataLoader for inference (no shuffle, no targets needed in dataset)
    dataset_all = torch.utils.data.TensorDataset(X_all_tensor)
    loader_all = torch.utils.data.DataLoader(dataset_all, batch_size=32, shuffle=False)

    all_predictions = []

    with torch.no_grad():
        for batch in loader_all:
            # TensorDataset with one tensor returns a tuple (tensor,)
            X_batch = batch[0].to(device)
            y_pred = loaded_model(X_batch)
            all_predictions.extend(y_pred.cpu().numpy())

    all_predictions = np.array(all_predictions)

    # -------------------------------------------------------------------------------------
    # Inverse Transform Predictions
    # -------------------------------------------------------------------------------------
    # 1. Inverse Min-Max Scaling (using training statistics)
    all_predictions = all_predictions * (qobs_train_max - qobs_train_min + 1e-6) + qobs_train_min
    
    # 2. Inverse Log1p (expm1)
    all_predictions = np.expm1(all_predictions)

    # -------------------------------------------------------------------------------------
    # Evaluation and Saving
    # -------------------------------------------------------------------------------------
    y_all_obs_raw = np.array(y_all_obs_raw)

    # Calculate metrics ONLY on valid observations (ignoring -99 or negative values)
    valid_mask = y_all_obs_raw >= 0
    if np.sum(valid_mask) > 0:
        full_nse, full_kge = calcNSE_KGE(y_all_obs_raw[valid_mask], all_predictions.flatten()[valid_mask])
        print(f"Full Dataset NSE (valid obs only): {full_nse:.4f}")
        print(f"Full Dataset KGE (valid obs only): {full_kge:.4f}")
    else:
        print("No valid observations found in the full dataset for metric calculation.")


    mydates = [d.strftime("%Y%m%d") for d in mydates]


    actuals = y_all_obs_raw.flatten()
    all_preds = all_predictions.flatten()


    header_str = "Date Actual Predicted"
    with open("all_results_gru.txt", 'w') as f:
        f.write(header_str + '\n')
        for row in range(len(mydates)):
            # outstr = "%s %.2f %.2f\n" % (mydates[row], actuals[row,0], all_preds[row,0])
            outstr = "%s %.2f %.2f\n" % (mydates[row], actuals[row], all_preds[row])
            #outstr = combined_results[row] + "\n"
            f.write(outstr)
            
    print("Combined actuals and predictions saved to all_results_gru.txt")




#---------------------------------------------------
# MAIN STARTS HERE
if __name__ == "__main__":
    main(sys.argv)
#---------------------------------------------------




