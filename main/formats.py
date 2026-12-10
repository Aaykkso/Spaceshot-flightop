"""Store dictionary formats here."""
import pandas as pd

main_str = ""

output_format = {
    "Time (s)": [],
    "X-position (m)": [],
    "Y-position (m)": [],
    "Drift Radius (m)": [], 
    "Altitude (m)": [],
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

summary_format = {
    "Trial No.": [],
    "Simulated Date Seed": pd.Series(dtype="string"),
    "Simulated Date Hour (UTC)": pd.Series(dtype="string"),
    "Touchdown X-coordinate (m)": [],
    "Touchdown Y-coordinate (m)": [],
    "Touchdown Drift Radius (m)": [],
    "X-coordinate at Max Drift Radius (m)": [],
    "Y-coordinate at Max Drift Radius (m)": [],
    "Max Drift Radius (m)": [],
    "Air Time (s)": [],
    "Ground Wind Speed (m/s)": [],
    "Ground Wind Heading (°CWN)": [],
    "Weighted Mean Wind Magnitude (m/s)": [],
}

wind_vector_format = {
    "Altitude (m)": [],
    "V_x (m/s)": [],
    "V_y (m/s)": [],
}

rand_date_dict = { #not used but here for convenience to keep track of dicts
    "hwm_day": 0,
    "year": 0,
    "rockpy_day": 0,
    "rockpy_month": 0,
    "ut_hour": 0
}
