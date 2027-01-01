#!/home/bernt/py_env/drm_py/bin/python
# -*- coding: utf-8 -*-

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     plot_drm_output.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Plots DRM simulation variables and observed runoff.
#
# ********************************************************************************/


import argparse
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd


def read_timeseries(path):
    data = pd.read_csv(path, sep=r"\s+")
    if "Date" not in data.columns:
        raise ValueError(f"{path}: missing Date column")
    if data.empty:
        raise ValueError(f"{path}: no data rows")
    data["Date"] = pd.to_datetime(data["Date"].astype(str), format="%Y%m%d")
    return data


def plot_timeseries(drm, observed):
    columns = ("prcp_mm", "airt_C", "swe_mm", "sm_mm", "runoff_m3s")
    missing = [column for column in columns if column not in drm.columns]
    if missing:
        raise ValueError(f"DRM output is missing columns: {', '.join(missing)}")
    if len(observed.columns) < 2:
        raise ValueError("Observed runoff file must have a runoff column after Date")
    if observed.columns[0] != "Date":
        raise ValueError("Observed runoff file must have Date as its first column")

    fig, axes = plt.subplots(5, 1, figsize=(14, 11), sharex=True)
    labels = (
        "Precipitation [mm]",
        "Air temperature [°C]",
        "SWE [mm]",
        "Soil moisture [mm]",
    )
    colors = ("tab:blue", "tab:red", "tab:cyan", "tab:green")
    for ax, column, label, color in zip(axes, columns, labels, colors):
        ax.plot(drm["Date"], drm[column], color=color, linewidth=0.8)
        ax.set_ylabel(label)
        ax.grid(True, alpha=0.3)

    axes[-1].plot(drm["Date"], drm["runoff_m3s"], label="Simulated",
                  color="tab:blue", linewidth=0.8)
    axes[-1].plot(observed["Date"], observed.iloc[:, 1], label="Observed",
                  color="black", linewidth=0.8)
    axes[-1].set_ylabel("Runoff [m³/s]")
    axes[-1].set_xlabel("Date")
    axes[-1].legend()
    axes[-1].grid(True, alpha=0.3)
    locator = mdates.AutoDateLocator()
    axes[-1].xaxis.set_major_locator(locator)
    axes[-1].xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
    fig.tight_layout()
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot DRM output and observed runoff.")
    parser.add_argument("drm_output", type=Path, help="DRM output text file")
    parser.add_argument("obs_runoff", type=Path, help="Observed runoff text file")
    parser.add_argument("-o", "--output", type=Path, help="Save the plot instead of displaying it")
    args = parser.parse_args()

    fig = plot_timeseries(read_timeseries(args.drm_output), read_timeseries(args.obs_runoff))
    if args.output:
        fig.savefig(args.output, dpi=150)
    else:
        plt.show()

