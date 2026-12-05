"""Store dictionary formats here"""
import pandas as pd

main_str = "" #only variable that gets changed actively when program runs

class dicts:
    # Columns recorded for each simulation timestep.
    output_format = {
        "Time (s)": [],
        "X-position (m)": [],
        "Y-position (m)": [],
        "Altitude (m)": [], #aka the z-position
        "X-component Wind Velocity (m/s)": [],
        "Y-component Wind Velocity (m/s)": [],
        "X-component Velocity of Dart (m/s)": [],
        "Y-component Velocity of Dart (m/s)": [],
        "Z-component Velocity (m/s)": [],
        "Air Density (kg/m^3)": [],
        "Gravitational Force (N)": [],
        "Gravitational Acceleration(m/s^2)": [],
        "X-component Wind Force (N)": [],
        "Y-component Wind Force (N)": [],
        "Z-component Wind Force (N)": [],
        "Net Force Magnitude (N)": [],
    }

    summary_format = { #summary stats for a simulation
        "Trial No.": [],
        "Simulated Date Seed": pd.Series(dtype="string"), #on older python versions (like this one) you have to make this column a str explicitly. 
        "Touchdown X-coordinate (m)": [],
        "Touchdown Y-coordinate (m)": [],
        "Drift Radius (m)": [],
        "Air Time (s)": [],
        "Ground Wind Speed (m/s)": [],
        "Ground Wind Heading (°CWN)": [],
        "Weighted Mean Wind Magnitude (m/s)": []
    }

    wind_vector_format = { #dataframe for wind vector
        "Altitude (m)": [],
        "V_x (m/s)": [],
        "V_y (m/s)": []
    }