#!/home/bernt/py_env/.gru/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     gru_model.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Defines and trains a GRU neural network for hydrological time-series modeling.
#
# ********************************************************************************/

import pandas as pd
import numpy as np
import torch
import sys 
import torch.nn as nn
import matplotlib.pyplot as plt



def calcNSE_KGE(obs, sim):
    # Compute NSE and KGE
    obs_mean = np.mean(obs)
    nse = 1.0 - np.sum((sim - obs) ** 2) / np.sum((obs - obs_mean) ** 2)
    r = np.corrcoef(obs, sim)[0, 1]
    alpha = np.std(sim) / np.std(obs)
    beta = np.mean(sim) / np.mean(obs)
    kge = 1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)
    return nse, kge



def my_mse_loss(pred, target):
    return torch.mean((pred - target) ** 2)


def nse_loss(pred, target):
    pred = pred.squeeze()
    target = target.squeeze()
    numerator = torch.sum((target - pred)**2)
    denominator = torch.sum((target - torch.mean(target))**2) + 1e-8
    return numerator / denominator



LOOKBACK = 120 



df = pd.read_csv("data.txt", sep="\t")
features = df[["prcp", "airt", "qdrm"]].to_numpy(dtype=np.float32)
target = df["qobs"].to_numpy(dtype=np.float32)

print("Features shape:", features.shape)
print("Target shape:", target.shape)
print(features[0:3])
print(target[0:3])

print("Features min:", features.min(axis=0))
print("Features max:", features.max(axis=0))
print("Target min:", target.min())
print("Target max:", target.max())


X, y = [], []
for i in range(len(df) - LOOKBACK):
    X.append(features[i : i + LOOKBACK])  # shape (20, 3)
    y.append(target[i + LOOKBACK])        # scalar target

X = torch.tensor(np.stack(X), dtype=torch.float32)
y = torch.tensor(np.array(y), dtype=torch.float32).unsqueeze(-1)

# Optional: wrap in TensorDataset/DataLoader
dataset = torch.utils.data.TensorDataset(X, y)
loader = torch.utils.data.DataLoader(dataset, batch_size=32, shuffle=True)

class GRUNet2(nn.Module):
    def __init__(self, input_size=3, hidden_size=32, num_layers=1, fc_size=16):
        super().__init__()

        # GRU layer
        self.gru = nn.GRU(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            batch_first=True
        )

        # New fully connected layer between GRU and output
        #self.fc1 = nn.Linear(hidden_size, fc_size)
        self.tanh = nn.Sigmoid()
        #self.relu = nn.ReLU()
        self.softplus = nn.Softplus(fc_size, 1)

        # Final output layer
        #self.fc2 = nn.Linear(fc_size, 1)
        

    def forward(self, x):
        out, h = self.gru(x)
        # Take last time step
        out = out[:, -1, :]
        #out = self.fc1(out)
        out = self.tanh(out)
        out = self.softplus(out)
        #out = self.fc2(out)
        #out = self.relu(out)
        
        return out

class GRUNet(nn.Module):
    def __init__(self, input_size=3, hidden_size=32, num_layers=1):
        super().__init__()
        self.gru = nn.GRU(input_size, hidden_size, num_layers, batch_first=True)
        self.fc = nn.Linear(hidden_size, 1)
        self.sigmoid = nn.Sigmoid()
        self.softplus = nn.Softplus()

    def forward(self, x):
        out, h = self.gru(x)
        out = self.fc(out[:, -1])  # last time step
        out = self.sigmoid(out)
        out = self.softplus(out)
        return out


class PositiveGRU(nn.Module):
    def __init__(self, input_dim, hidden_dim, output_dim):
        super().__init__()
        self.gru = nn.GRU(input_dim, hidden_dim, batch_first=True)
        self.fc = nn.Linear(hidden_dim, output_dim)
        self.softplus = nn.Softplus() # Constrains output to be > 0

    def forward(self, x):
        _, h_n = self.gru(x) # Use last hidden state
        out = self.fc(h_n.squeeze(0))
        return self.softplus(out)



class GRUModel(nn.Module):
    def __init__(self, input_size, hidden_size, output_size, num_layers=1):
        super().__init__()

        # GRU layer
        self.gru = nn.GRU(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            batch_first=True
        )

        # Nonlinearities
        self.tanh = nn.Tanh()
        self.softplus = nn.Softplus(hidden_size, output_size)

        # Final linear layer
        #self.fc = nn.Linear(hidden_size, output_size)

    def forward(self, x):
        # GRU forward pass
        out, h = self.gru(x)

        # Take the last timestep output
        out = out[:, -1, :]

        # Apply Tanh
        out = self.tanh(out)

        # Linear → Softplus
        #out = self.fc(out)
        out = self.softplus(out)
        return out

#model = GRUNet()
#model = GRUModel(input_size=3, hidden_size=32, output_size=1)
model = PositiveGRU(input_dim=3, hidden_dim=12, output_dim=1)

criterion = nn.MSELoss()
optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

epochs = 300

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

# plt.figure(figsize=(10,4))
# plt.plot(actuals, label="Actual")
# plt.plot(predictions, label="Predicted")
# plt.legend()
# plt.title("GRU Time-Series Prediction")
# plt.show()


output_path = "predictions.txt"
np.savetxt(
    output_path,
    np.column_stack((actuals, predictions)),
    fmt="%.6f",
    delimiter="\t",
    header="Actual\tPredicted",
    comments=""
)
print(f"Saved Actual and Predicted values to {output_path}")

# Calculate correlation between actual and predicted values
correlation = np.corrcoef(actuals.flatten(), predictions.flatten())[0, 1]
print(f"Correlation between Actual and Predicted: {correlation:.4f}")

nse,kge = calcNSE_KGE(actuals.flatten() , predictions.flatten())
print(f"NSE: {nse:.4f}")
print(f"KGE: {kge:.4f}")

print("--- Model Parameters by Layer ---")
total_params = 0
for name, parameter in model.named_parameters():
    if parameter.requires_grad:
        params = parameter.numel()
        print(f"Layer: {name} | Parameters: {params}")
        total_params += params

print(f"Total Trainable Parameters: {total_params}")
print(f"Using device: {device}")

