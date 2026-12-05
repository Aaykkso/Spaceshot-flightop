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
from main.process import terminal, savework
import main.formats as formats
from main.formats import dicts
import subprocess

class summary:
    summary_df = pd.DataFrame(formats.summary_format)

    def summary_stats(df): #in_df is the dataframe of a single simulation. out_df is the running dataframe of summary stats. 
        terminal.status_update("Generating summary stats")

        global Summary_Path
        Summary_Path = output_dir_main / output_dir_summary / f"Summary_Stats_(generated_on):_{datetime.now().replace(microsecond=0)}.csv".replace(" ", "_")
        index = len(summary.summary_df.index)
        if index != 0:
            summary_df.loc[index, "Trial No."] = int(summary_df.loc[(index-1), "Trial No."]) + 1 #ignore whatever error message this is
        else:
            summary_df.loc[index, "Trial No."] = 1

        last = len(df)-1

        x_coord = df.loc[last, "X-position (m)"]
        y_coord = df.loc[last, "Y-position (m)"]
        
        summary_df.loc[index, "Touchdown X-coordinate (m)"] = x_coord
        summary_df.loc[index, "Touchdown Y-coordinate (m)"] = y_coord
        summary_df.loc[index, "Drift Radius (m)"] = math.sqrt((x_coord**2)+(y_coord**2))
        summary_df.loc[index, "Air Time (s)"] = df.loc[last, "Time (s)"]

        x_ground_wind = wind_global.loc[spaceport.elev, "V_x (m/s)"]
        y_ground_wind = wind_global.loc[spaceport.elev, "V_y (m/s)"]

        summary_df.loc[index, "Ground Wind Speed (m/s)"] = math.sqrt((x_ground_wind**2)+(y_ground_wind**2))
        summary_df.loc[index, "Ground Wind Heading (°CWN)"] = math.degrees(math.atan2(x_ground_wind, y_ground_wind)) % 360

        summary_df.loc[index, "Weighted Mean Wind Magnitude (m/s)"] = get_wmean_wind()

        global rand_date_dict
        summary_df.loc[index, "Simulated Date Seed"] = f"{rand_date_dict["rockpy_month"]}-{rand_date_dict["rockpy_day"]}-{rand_date_dict["year"]}"
        #updates global summary_df so no return statement necessary

        if debug:
            status_update("summary_stats completed", newline=True)

