#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     plot_drm_output.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Plots and summarizes output produced by DRM model runs.
#
# ********************************************************************************/

import sys
import numpy as np
import os
import matplotlib.pyplot as plt
import pandas as pd


#---------------------------------------------------
# MAIN 
#---------------------------------------------------
if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(sys.argv)
        print("Number of arguments: ", len(sys.argv))
        print("Usage: plot_drm_output.py drm_output.txt obs_runoff.txt")
        sys.exit(-9)

    drm_output_file = sys.argv[1]
    print("DRM output file:", drm_output_file)
    obs_runoff_file = sys.argv[2]
    print("Observed runoff file:", obs_runoff_file)

    # Set print precision for numpy arrays
    np.set_printoptions(precision=2, suppress=True)

    if not os.path.exists(drm_output_file):
        print(f"Error: DRM output file '{drm_output_file}' does not exist.")
        sys.exit(-1)

    if not os.path.exists(obs_runoff_file):
        print(f"Error: Observed runoff file '{obs_runoff_file}' does not exist.")
        sys.exit(-1)

    obs_df = pd.read_csv(obs_runoff_file, sep='\s+')
    print("Observed runoff data shape:", obs_df.shape)
    print(obs_df.head())


    #Date prcp_mm airt_C rainfall_mm snowfall_mm swe_mm coldcont snowmelt_mm rainmelt_mm et_act_mm  et_pot_mm  sm_mm LZ baseflow ET_lake runoff_m3s   res_runoff
    #20030901 3.471 9.779 3.471 0.000 0.000 0.000000 10.000 13.971 1.11753 2.98059 42.831 6.996 0.332 0.380 0.566 0.128
    #20030902 1.993 10.297 1.993 0.000 0.000 0.000000 0.000 1.993 1.17523 3.07470 43.630 8.897 0.422 0.392 0.656 0.074

    #df = np.loadtxt(drm_output_file, skiprows=1)

    try:
        df = pd.read_csv(drm_output_file, sep='\s+')
        print("Columns found:", df.columns.tolist())
        print("Data shape:", df.shape)
    except Exception as e:
        print(f"Error reading file into DataFrame: {e}")
        sys.exit(-1)

    print(df.head()) 

    # Convert 'Date' columns to datetime objects
        # Assuming the date format in the file is YYYYMMDD based on the commented example lines
    try:
        df['Date'] = pd.to_datetime(df['Date'], format='%Y%m%d')
        obs_df['Date'] = pd.to_datetime(obs_df['Date'], format='%Y%m%d')
    except Exception:
        # Fallback if standard parsing fails, let pandas guess
        df['Date'] = pd.to_datetime(df['Date'])
        obs_df['Date'] = pd.to_datetime(obs_df['Date'])

    obs_start = obs_df['Date'].min()
    obs_end = obs_df['Date'].max()
    drm_start = df['Date'].min()
    drm_end = df['Date'].max()

    print(f"Observed period: {obs_start} to {obs_end}")
    print(f"DRM period:      {drm_start} to {drm_end}")
        
    if obs_start == drm_start and obs_end == drm_end:
        print("Time periods match exactly.")
    else:
        print("Warning: Time periods do not match exactly.")
            
        # Determine overlap
        overlap_start = max(obs_start, drm_start)
        overlap_end = min(obs_end, drm_end)
            
        if overlap_start <= overlap_end:
            print(f"Overlapping period: {overlap_start} to {overlap_end}")
                
            # Filter both dataframes to the overlapping period
            obs_df = obs_df[(obs_df['Date'] >= overlap_start) & (obs_df['Date'] <= overlap_end)]
            df = df[(df['Date'] >= overlap_start) & (df['Date'] <= overlap_end)]
            print("Dataframes trimmed to overlapping period.")
        else:
            print("Error: No overlapping time period found.")
            sys.exit(-1)


    # Select columns by integer position (Column 2 is index 1, Column 10 is index 9)
    obs_col_idx = 1
    drm_col_idx = 15
    
    obs_col_name = obs_df.columns[obs_col_idx]
    drm_col_name = df.columns[drm_col_idx]

    plt.figure(figsize=(14, 7))
    
    # Plot observed data (Column 2)
    plt.plot(obs_df['Date'], obs_df.iloc[:, obs_col_idx], 
             label=f'Observed ({obs_col_name})', color='black', linewidth=1.5)
    
    # Plot DRM data (Column 10)
    #plt.plot(df['Date'], df.iloc[:, drm_col_idx], label=f'DRM ({drm_col_name})', color='red', linestyle='--', linewidth=1.5)
    plt.plot(df['Date'], df.iloc[:, drm_col_idx], label=f'DRM ({drm_col_name})', color='red', linewidth=1.0)

    plt.xlabel('Date')
    plt.ylabel('Value')

    plt.ylim(bottom=0)

    plt.title(f'Time Series: Observed {obs_col_name} vs DRM {drm_col_name}')
    plt.legend()
    plt.grid(True)
    
    # Adjust layout and display
    plt.tight_layout()
    plt.show()

    sys.exit(0)


    # # Convert 'Date' column to datetime objects for better plotting
    # # Assuming the date format in the file is YYYYMMDD based on the commented example lines
    # try:
    #     df['Date'] = pd.to_datetime(df['Date'], format='%Y%m%d')
    # except Exception:
    #     # Fallback if standard parsing fails, let pandas guess
    #     df['Date'] = pd.to_datetime(df['Date'])

    # # Set Date as index for better time series plotting
    # df.set_index('Date', inplace=True)

    # # Get the names of the 2nd and 3rd columns (indices 0 and 1 after setting Date as index, 
    # # or indices 1 and 2 from original if we access by position)
    # col2_name = df.columns[0] # originally column 2 (index 1)
    # col3_name = df.columns[1] # originally column 3 (index 2)
    # col4_name = df.columns[2] # originally column 4 (index 3)
    # swe_name = df.columns[4] # originally column 4 (index 3)


    # # Create subplots with shared x-axis
    # fig, (ax1, ax2, ax3,ax4) = plt.subplots(4, 1, figsize=(12, 10), sharex=True)

    # # Plot the first column on the top subplot
    # ax1.plot(df.index, df[col2_name], label=col2_name, color='blue')
    # ax1.set_title(col2_name)
    # ax1.set_ylabel('Prcp [mm]')
    # ax1.legend(loc='upper right')
    # ax1.grid(True)

    # # Plot the second column on the bottom subplot
    # ax2.plot(df.index, df[col3_name], label=col3_name, color='orange')
    # ax2.set_title(col3_name)
    # ax2.set_ylabel('Airt [C]')
    # ax2.set_xlabel('Date')
    # ax2.legend(loc='upper right')
    # ax2.grid(True)

    # # Plot the third column on the bottom subplot
    # ax3.plot(df.index, df[col4_name], label=col4_name, color='green')
    # ax3.set_title(col4_name)
    # ax3.set_ylabel('Values')
    # ax3.set_xlabel('Date')
    # ax3.legend(loc='upper right')
    # ax3.grid(True)

    # # Plot the fourth column on the bottom subplot
    # ax4.plot(df.index, df[swe_name], label=swe_name, color='purple')
    # ax4.set_title(swe_name)
    # ax4.set_ylabel('Values')
    # ax4.set_xlabel('Date')
    # ax4.legend(loc='upper right')
    # ax4.grid(True)

    #plt.tight_layout()

        
    # Save and show
    #output_plot_file = 'drm_timeseries_plot.png'
    #plt.savefig(output_plot_file)
    #print(f"Plot saved to {output_plot_file}")

    #plt.show()

    


    #plt.savefig('drm_plot.png')

    # Adjust layout to prevent overlap
    #plt.tight_layout()

    # Adjust spacing between subplots
    #plt.subplots_adjust(hspace=0.3, wspace=0.3)
    #plt.show()


    print("THE-END")
#---------------------------------------------------



