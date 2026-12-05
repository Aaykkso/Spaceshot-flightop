"""Store data analysis functions here"""

import math
import random as rdm
import sys
import shutil
import time
import warnings
import pathlib
from pathlib import Path
import scipy
import inspect
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ussa1976
import rocketpy
from rocketpy import Environment, Rocket, Flight, Parachute
from pyhwm2014 import HWM14
import datetime
from datetime import datetime, timedelta
from scipy.integrate import quad
from scipy.interpolate import interp1d
import main.properties as properties
from main.properties import dart, flight, parachute, spaceport
import main.simsettings as simsettings
from main.simsettings import steps, lookup, randdate, misc
import main.process as process
from main.process import terminal, savework, paths
import main.formats as formats
from main.formats import dicts
import main.atm_wind as atm_wind
from atm_wind import atm, wind
import main.descent_sim as descent_sim
import subprocess

class summary:
    summary_df = pd.DataFrame(dicts.summary_format)

    def get_wmean_wind(): #finds the weighted average magnitude of wind vector (weighted according to air density)
        terminal.status_update("Calculating weighted mean wind magnitude")

        x_square = ((wind.Wind_vectors["V_x (m/s)"][round(spaceport.elev):round(flight.apogee)])**2)
        y_square = ((wind.Wind_vectors["V_y (m/s)"][round(spaceport.elev):round(flight.apogee)])**2)
        weight = (atm._ussa_lookup_df['rho'][round(spaceport.elev):round(flight.apogee)]/atm._rho_interp(spaceport.elev))
        n = (len(wind.Wind_vectors["V_x (m/s)"][round(spaceport.elev):round(flight.apogee)]))

        wmean = (np.sum(((x_square+y_square)**0.5)*weight))/n
        return wmean
        #I apologize for how long this line is

    def summary_stats(df): #in_df is the dataframe of a single simulation. out_df is the running dataframe of summary stats. 
        terminal.status_update("Generating summary stats")

        global Summary_Path
        Summary_Path = paths.output_dir_main / paths.output_dir_summary / f"Summary_Stats_(generated_on):_{datetime.now().replace(microsecond=0)}.csv".replace(" ", "_")
        index = len(summary.summary_df.index)
        if index != 0:
            summary.summary_df.loc[index, "Trial No."] = int(summary.summary_df.loc[(index-1), "Trial No."]) + 1 #ignore whatever error message this is
        else:
            summary.summary_df.loc[index, "Trial No."] = 1

        last = len(df)-1

        x_coord = df.loc[last, "X-position (m)"]
        y_coord = df.loc[last, "Y-position (m)"]
        
        summary.summary_df.loc[index, "Touchdown X-coordinate (m)"] = x_coord
        summary.summary_df.loc[index, "Touchdown Y-coordinate (m)"] = y_coord
        summary.summary_df.loc[index, "Drift Radius (m)"] = math.sqrt((x_coord**2)+(y_coord**2))
        summary.summary_df.loc[index, "Air Time (s)"] = df.loc[last, "Time (s)"]

        x_ground_wind = wind.Wind_vectors.loc[spaceport.elev, "V_x (m/s)"]
        y_ground_wind = wind.Wind_vectors.loc[spaceport.elev, "V_y (m/s)"]

        summary.summary_df.loc[index, "Ground Wind Speed (m/s)"] = math.sqrt((x_ground_wind**2)+(y_ground_wind**2))
        summary.summary_df.loc[index, "Ground Wind Heading (°CWN)"] = math.degrees(math.atan2(x_ground_wind, y_ground_wind)) % 360

        summary.summary_df.loc[index, "Weighted Mean Wind Magnitude (m/s)"] = summary.get_wmean_wind()

        summary.summary_df.loc[index, "Simulated Date Seed"] = f"{wind.rand_date_dict["rockpy_month"]}-{wind.rand_date_dict["rockpy_day"]}-{wind.rand_date_dict["year"]}"
        #updates global summary_df so no return statement necessary

        if terminal.debug:
            terminal.status_update("summary_stats completed", newline=True)

    def write_about():
        terminal.status_update("Writing about.txt")
        with open(paths.output_dir_main / "about.txt", "w") as about: #write an about.txt file for the simulation.
            about.write(
                "---Simulation Info---\n"+
                "\n"+
                f"Generated on {datetime.now().replace(microsecond=0)}\n"+
                f"Ran {descent_sim.trials} trials with a timestep of {descent_sim.dt} second(s)\n"+
                "\n"+
                "Settings used from simsettings.py:\n"+
                f"RocketPy Environment measurement step - {steps.rp_env}m\n"+
                f"HWM2014 measurement step - {steps.hwm}km\n"+
                f"USSA1976 measurement step - {steps.ussa}m\n"+
                f"Maximum altitude lookup - {lookup.altmax}m\n"+
                f"Random date year range - from {randdate.year_lower} to {randdate.year_upper}\n"+
                f"Random date day range (day of year) - from {randdate.day_lower} to {randdate.day_upper}\n"+
                f"Random date hour range (military time in MST) - from {randdate.hour_lower} tp {randdate.hour_upper}\n"+
                f"Override and use today's date - {randdate.is_today}\n"+
                "\n"+
                f"Rocket properties used from properties.py:\n"+
                f"Dart dry mass - {dart.drymass}kg\n"+
                f"Parachute area - {dart.parachute_area}m^2\n"+
                f"Parachute drag coefficient - {dart.parachute_Cd}\n"+
                f"IN (whatever that means idk tbh) - {dart.IN}\n"+
                f"Nose drag coefficient - {dart.Cd_nose}\n"+
                f"Fin drag coefficient - {dart.Cd_fins}\n"+
                "\n"+
                "I apologize but I don't know the units or context on any of the following parameters...\n"+
                "\n"+
                f"Diameter - {dart.diameter}\n"+
                f"Length - {dart.length}\n"+
                f"Nose length - {dart.nose_length}\n"+
                f"Tube length - {dart.tube_length}\n"+
                f"Fin area - {dart.fin_area}\n"+
                "\n"+
                "Okay the rest of this stuff I do know.\n"+
                "\n"+
                "Flight properties used from properties.py:\n"+
                f"Apogee - {flight.apogee}m\n"+
                f"Parachute deployment altitude - {flight.depalt}m\n"+
                f"Deployment delay - {flight.depdelay}s\n"+
                "\n"+
                "Launch site (Spaceport America) properties used from properties.py:\n"+
                f"Elevation - {spaceport.elev}m\n"+
                f"Lattitude - {spaceport.lat}°N\n"+
                f"Longtitude - {spaceport.long}°W\n"+
                "\n"*3+
                "A summary of all simulations can be found in \"Summary_Stats_(generated_on):_(date).csv\"\n"+
                "Data on an individual simulation (trial), including graphs and a time-based csv file can be found in the \"Trial_(#)\" folder."
            )

class plots:
    def plot_descent(df): #needs work to be more comprehensive. I should probably add a graph of raw wind vectors over time. 
        """Save a time-series plot for each recorded simulation quantity."""

        terminal.status_update("Plotting descent")

        x = df["Time (s)"]
        for key in dicts.output_format.keys():
            if str(key) != "Time (s)":
                plt.figure(figsize=(10, 8))
                plt.title(f"{str(key)} vs. Time")
                plt.xlabel("Time (s)", fontsize=12, labelpad=10)
                plt.ylabel(str(key), fontsize=12, labelpad=10)
                plt.grid()
                plt.plot(x, df[key], label=key)
                plt.tight_layout()
                plt.subplots_adjust(left=0.4, bottom=0.4)
                plt.savefig(paths.output_dir_main / descent_sim.output_dir_sub / f"{str(key).replace(" ", "_").replace("/", "_per_")}_vs_Time_{descent_sim.trial_no}:_{descent_sim.date_seed_str}.png", bbox_inches="tight")
                plt.close("all")

        if terminal.debug:
            terminal.status_update("plot_descent completed", newline=True)

    def plot_scatter():
        x = summary.summary_df["Touchdown X-coordinate (m)"]
        y = summary.summary_df["Touchdown Y-coordinate (m)"]
        max_axis = max(max(summary.summary_df["Touchdown X-coordinate (m)"]), max(summary.summary_df["Touchdown Y-coordinate (m)"]))
        max_axis_round = (math.ceil(max_axis/1000))*1000
        plt.figure(figsize=(8, 8))
        plt.title("Dift Scatterplot")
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
        plt.savefig(paths.output_dir_main / paths.output_dir_summary / f"Drift_Scatterplot_(generated_on):_{datetime.now().replace(microsecond=0)}.png", bbox_inches="tight")

    def plot_hist():
        #I want to eventually make summary histograms from summary stats.
        pass
    

