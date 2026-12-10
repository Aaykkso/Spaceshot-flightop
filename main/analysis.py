"""Store data analysis functions."""

import math
from datetime import datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pathlib
from pathlib import Path

import main.atm_wind as atm_wind
import main.formats as formats
import main.process as process
import main.simsettings as simsettings
from main.properties import (
    apogee,
    Cd_fins,
    Cd_nose,
    depalt,
    depdelay,
    diameter,
    drymass,
    fin_area,
    IN,
    length,
    nose_length,
    parachute_area,
    parachute_Cd,
    tube_length,
)

summary_df = pd.DataFrame(formats.summary_format)
Summary_Path = None


def get_wmean_wind():
    process.status_update("Calculating weighted mean wind magnitude", prefix=formats.main_str)
    from main.properties import elev

    x_square = atm_wind.Wind_vectors["V_x (m/s)"][round(elev):round(apogee)] ** 2
    y_square = atm_wind.Wind_vectors["V_y (m/s)"][round(elev):round(apogee)] ** 2
    weight = atm_wind._ussa_lookup_df["rho"][round(elev):round(apogee)] / atm_wind._rho_interp(elev)
    n = len(atm_wind.Wind_vectors["V_x (m/s)"][round(elev):round(apogee)])
    return float(np.sum(((x_square + y_square) ** 0.5) * weight) / n)


def summary_stats(df, backup=False, dir_str=""):
    process.status_update("Generating summary stats", prefix=formats.main_str)
    global summary_df

    index = len(summary_df.index)
    if index:
        summary_df.loc[index, "Trial No."] = int(summary_df.loc[index - 1, "Trial No."]) + 1
    else:
        summary_df.loc[index, "Trial No."] = 1

    last = len(df) - 1
    x_coord = df.loc[last, "X-position (m)"]
    y_coord = df.loc[last, "Y-position (m)"]
    max_drift = np.max(df["Drift Radius (m)"])
    max_drift_index = df["Drift Radius (m)"].idxmax() #get index of the value at its maximum
    summary_df.loc[index, "Touchdown X-coordinate (m)"] = x_coord
    summary_df.loc[index, "Touchdown Y-coordinate (m)"] = y_coord
    summary_df.loc[index, "Touchdown Drift Radius (m)"] = math.sqrt(x_coord**2 + y_coord**2)
    summary_df.loc[index, "Max Drift Radius (m)"] = max_drift
    summary_df.loc[index, "X-coordinate at Max Drift Radius (m)"] = df.loc[max_drift_index, "X-position (m)"]
    summary_df.loc[index, "Y-coordinate at Max Drift Radius (m)"] = df.loc[max_drift_index, "Y-position (m)"]
    summary_df.loc[index, "Air Time (s)"] = df.loc[last, "Time (s)"]

    from main.properties import elev

    #x_ground_wind = atm_wind.Wind_vectors.loc[elev, "V_x (m/s)"]
    #y_ground_wind = atm_wind.Wind_vectors.loc[elev, "V_y (m/s)"]

    x_ground_wind = df.loc[last, "X-component Wind Velocity (m/s)"]
    y_ground_wind = df.loc[last, "Y-component Wind Velocity (m/s)"]

    summary_df.loc[index, "Ground Wind Speed (m/s)"] = math.sqrt(
        x_ground_wind**2 + y_ground_wind**2
    )
    summary_df.loc[index, "Ground Wind Heading (°CWN)"] = (
        math.degrees(math.atan2(x_ground_wind, y_ground_wind)) % 360
    )

    if not backup: #turn wmwm and other stuff off for backup analysis since backup can't retrieve data from atm_wind for each trial
        summary_df.loc[index, "Weighted Mean Wind Magnitude (m/s)"] = get_wmean_wind()
    if not backup:
        summary_df.loc[index, "Simulated Date Seed"] = (
            f"{atm_wind.rand_date_dict['rockpy_month']}-"
            f"{atm_wind.rand_date_dict['rockpy_day']}-"
            f"{atm_wind.rand_date_dict['year']}"
        )
    else:
        istr_start = dir_str.find("Trial_") + len("Trial_")
        istr_end = dir_str.find("_UTC") - len("_UTC")
        summary_df.loc[index, "Simulated Date Seed"] = (
            dir_str[istr_start:istr_end]
        )
    if not backup:
        summary_df.loc[index, "Simulated Date Hour (UTC)"] = f"{atm_wind.rand_date_dict['ut_hour']}:00"

    if process.debug:
        process.status_update("summary_stats completed", newline=True, prefix=formats.main_str)


def write_about(trials=None, dt=None, run_error: bool = False, backup=False):
    if run_error:
        completed_trials = len(summary_df) if trials is None else trials
        trial_info = (
            f"Completed {completed_trials} trial(s) before the import error; "
            "any in-progress trial was not included"
        )
        trial_info += "; timestep unavailable" if dt is None else f" with a timestep of {dt} second(s)"
    else:
        if trials is None or dt is None:
            raise ValueError("trials and dt are required for a completed run.")
        trial_info = f"Ran {trials} trials with a timestep of {dt} second(s)"

    process.status_update("Writing about.txt", prefix=formats.main_str)
    with open(process.output_dir_main / "about.txt", "w") as about:
        about.write(
            "---Simulation Info---\n\n"
            f"Generated on {datetime.now().replace(microsecond=0)}\n"
            f"{trial_info}\n\n"
            "Settings used from simsettings.py:\n"
            f"RocketPy Environment measurement step - {simsettings.rp_env}m\n"
            f"HWM2014 measurement step - {simsettings.hwm}km\n"
            f"USSA1976 measurement step - {simsettings.ussa}m\n"
            f"Maximum altitude lookup - {simsettings.altmax}m\n"
            f"Random date year range - from {simsettings.year_lower} to {simsettings.year_upper}\n"
            f"Random date day range (day of year) - from {simsettings.day_lower} to {simsettings.day_upper}\n"
            f"Random date hour range (military time in MST) - from {simsettings.hour_lower}:00 to {simsettings.hour_upper}:00\n"
            f"Override and use today's date - {simsettings.is_today}\n"
            f"Wind on - {simsettings.toggle_wind_bool}\n\n"
            "Rocket properties used from properties.py:\n"
            f"Dart dry mass - {drymass}kg\n"
            f"Parachute area - {parachute_area}m^2\n"
            f"Parachute drag coefficient - {parachute_Cd}\n"
            f"IN (whatever that means idk tbh) - {IN}\n"
            f"Nose drag coefficient - {Cd_nose}\n"
            f"Fin drag coefficient - {Cd_fins}\n\n"
            f"Diameter - {diameter}\n"
            f"Length - {length}\n"
            f"Nose length - {nose_length}\n"
            f"Tube length - {tube_length}\n"
            f"Fin area - {fin_area}\n\n"
            "Flight properties used from properties.py:\n"
            f"Apogee - {apogee}m\n"
            f"Parachute deployment altitude - {depalt}m\n"
            f"Deployment delay - {depdelay}s\n\n"
            "Launch site (Spaceport America) properties used from properties.py:\n"
            f"Elevation - {atm_wind.spaceport_elev}m\n"
            f"Lattitude - {atm_wind.spaceport_lat}°N\n"
            f"Longtitude - {atm_wind.spaceport_long}°W\n\n\n"
            f"Encountered runtime import error during simulation: {run_error}\n"
            f"This is a backup summary - {backup}\n"
            'A summary of all simulations can be found in "Summary_Stats_(generated_on):_(date).csv"\n'
            'Data on an individual simulation (trial), including graphs and a time-based csv file can be found in the "Trial_(#)" folder.'
        )


def plot_descent(df, output_dir_sub, trial_no, date_seed_str):
    process.status_update("Plotting descent", prefix=formats.main_str)
    x = df["Time (s)"]
    for key in formats.output_format:
        if key != "Time (s)":
            plt.figure(figsize=(10, 8))
            plt.title(f"{key} vs. Time")
            plt.xlabel("Time (s)", fontsize=12, labelpad=10)
            plt.ylabel(key, fontsize=12, labelpad=10)
            plt.grid()
            plt.plot(x, df[key], label=key)
            plt.tight_layout()
            plt.subplots_adjust(left=0.4, bottom=0.4)
            filename = f"{key.replace(' ', '_').replace('/', '_per_')}_vs_Time_{trial_no}:_{date_seed_str}.png"
            plt.savefig(output_dir_sub / filename, bbox_inches="tight")
            plt.close("all")

    if process.debug:
        process.status_update("plot_descent completed", newline=True, prefix=formats.main_str)


def plot_scatter(touchdown=True):
    if touchdown:
        x = summary_df["Touchdown X-coordinate (m)"]
        y = summary_df["Touchdown Y-coordinate (m)"]
    else:
        x = summary_df["X-coordinate at Max Drift Radius (m)"]
        y = summary_df["Y-coordinate at Max Drift Radius (m)"]
    max_axis = max(max(x), max(y))
    max_axis_round = math.ceil(max_axis / 1000) * 1000
    plt.figure(figsize=(8, 8))
    if touchdown:
        plt.title("Dift Scatterplot at Touchdown")
    else:
        plt.title("Max Drift Scatterplot")
    plt.xlabel("<--West     X-coordinate (m)     East-->")
    plt.ylabel("<--South     Y-coordinate (m)     North-->")
    plt.xlim(-max_axis_round, max_axis_round)
    plt.ylim(-max_axis_round, max_axis_round)
    plt.grid()
    plt.scatter(x, y)
    plt.scatter(0, 0, color="r", marker="*")
    plt.annotate("Point of Apogee", (0, 0))
    plt.tight_layout()
    plt.subplots_adjust(left=0.4, bottom=0.4)
    if touchdown:
        plt.savefig(
            process.output_dir_summary
            / f"Drift_Scatterplot_at_Touchdown_(generated_on):_{datetime.now().replace(microsecond=0)}.png",
            bbox_inches="tight",
        )
    else:
        plt.savefig(
            process.output_dir_summary
            / f"Max_Drift_Scatterplot_(generated_on):_{datetime.now().replace(microsecond=0)}.png",
            bbox_inches="tight",
        )


def backup_analysis(summary_dir: str):
    process.status_update("Running backup analysis...")
    global summary_df
    process.output_dir_summary = process.output_dir_main / summary_dir
    count = 0
    for trial_dir in process.output_dir_main.glob("Trial_*"):
        csv_path = next(trial_dir.glob("output_*.csv"), None) #next() gets the first item from the trial directory thaat has the prefix "output_"
        if csv_path is None:
            raise FileNotFoundError(f"No output_*.csv found in {trial_dir}")
        trial_df = pd.read_csv(csv_path)
        summary_stats(trial_df, backup=True, dir_str=str(trial_dir))
    summary_df.to_csv(f"{process.output_dir_summary}/backup_summary.csv", index=False)
    plot_scatter()
    write_about(dt=0, trials=0, backup=True)
    process.auto_commit()
    process.status_update("Backup analysis complete!")

    
def plot_hist():
    pass
