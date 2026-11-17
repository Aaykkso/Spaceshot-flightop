"""
This is a clean script that only uses the USSA1976 library. 
For reference, I inspected the source code and the library gives outputs accurate to any desired precision of an altitude input. 
In other words, we control the altitude step. 
"""

import math
import random as rdm
import sys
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
#for pyhwm2014, you must use .venv313. Use this interpreter path: /workspaces/Spaceshot-flightop/pyHWM14/.venv313/bin/python
from pyhwm2014 import HWM14
import datetime
from datetime import datetime
from scipy.integrate import quad
from scipy.interpolate import interp1d

"""SUPER DUPER IMPORTANT!!!
Use this interpreter path or nothing works:

/workspaces/Spaceshot-flightop/pyHWM14/.venv313/bin/python

go to run commands > Python: Select Interpreter > Enter interpreter path... > paste the path above.

Basically, this code uses a butload of different libraries. 
Some of these libraries don't get updated frequently along with python.
To work around this, we have to set up a virtual environment (venv) that emulates python 3.13
If you try to use a different interpreter, python won't be able to find the libraries. 
"""

max_alt_lookup = 150000
apogee = 123505.57 #RAS Aero apogee in m
spaceport_groundalt = 1402 #ground altitude of spaceport america, in m
_z_lookup = np.arange(0, (max_alt_lookup+1), 1)
# Precompute density values so each simulation step can use interpolation.
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")

Thrust_Curve_Path = "SuperLokiHeadBATES_thrust.csv" #not used currently
Output_Path = "descent_sim_output.csv"

spaceport_latlong = "32.9861293888 -106.97166278" #lat long coords of spaceport america. This is just a string do not actually use this variable. 

today = datetime.now()

env = Environment(
    latitude=32.9861293888,
    longitude=-106.97166278,
    date=(today.year, today.month, today.day, 12) 
)

env.set_atmospheric_model( #real University of Wyoming measured metereological data. Model only reaches 32976m altitude. 
    type="wyoming_sounding",
    file="https://weather.uwyo.edu/wsgi/sounding?datetime=2026-11-16%2012:00:00&id=72365&src=BUFR&type=TEXT:LIST"
    #should use sondehub instead maybe
)

hwm = HWM14(
    altlim=[0, 150], #note that hwm works in km, not m
    altstp=1,

    year=2026,
    day=321,
    ut=19.0,

    glat=32.0,
    glon=-106.0,

    ap=[-1, 10],
    option=1,
    verbose=False
)

hwmV_x = hwm.Uwind
hwmV_y = hwm.Vwind

def ussa_df(low, high, step): #geometric? altitude in meters
    z = np.arange(low, (high+1), step)
    ussa_df = ussa1976.compute(z).to_dataframe()

def get_Density(alt):
    """Returns air density at a given altitude using the pre-computed interpolator."""
    rho = float(_rho_interp(alt))
    return rho

def get_Gravity(alt): #this formula a lil sus
    """Return gravitational acceleration at altitude ``alt`` in meters."""
    g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
    return g

def get_g_force(drymass, alt):
    """Return the signed gravitational force on the vehicle at altitude ``alt``."""
    F_g = -get_Gravity(alt)*drymass
    return F_g

def get_force_comp(C_d, A, vector, rho): #gets component force of air resistance
    """Return the drag-force magnitude for one velocity component."""
    F = 0.5*rho*C_d*A*(vector*(abs(vector)))
    return F

def get_z_net(C_d, A, vector, rho, drymass, alt):
    """Combine vertical drag and gravity to get the net vertical force."""
    F_z_net = get_force_comp(C_d, A, -vector, rho) + get_g_force(drymass, alt) #get_force_comp must have -vector since the z-wind is the opposite direction relative to rocket velocity.  
    return F_z_net

def get_f_net_mag(F_x, F_y, F_z):
    """Return the magnitude of the resultant force from its three components."""
    F_net = math.sqrt((F_x**2)+(F_y**2)+(F_z**2)) 
    return F_net

def get_dV(drymass, F_vector, dt): #gets change in velocity
    """Return the velocity change from force ``F_vector`` over timestep ``dt``."""
    dV = (F_vector/drymass)*dt
    return dV

def get_dP(V, dt): #gets change in position
    """Return the position change at velocity ``V`` over timestep ``dt``."""
    dP = V*dt
    return dP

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

wind_vector_format = { #dataframe for wind vector
    "Altitude (m)": [],
    "V_x (m/s)": [],
    "V_y (m/s)": []
}

out_df = pd.DataFrame(output_format)

"""A note about build_wind_vector_uwyoming:

This wind vector generator is now a hybrid of u wyoming radiosonde and nasa's HWM2014. The transition between the two occurs at maxalt.
Like many other things in this script, we need to make the wind vectors interpolated. 

Optimization is also in the gutter so that will need fixed before attempting monte carlo scale computing (what else is new)
"""

def build_wind_vector_uwyoming(minalt, maxalt):
    """Builds horizontal wind components from rocketpy and U Wyoming measurements"""
    df = pd.DataFrame({"Altitude (m)": _z_lookup})
    df["V_x (m/s)"] = np.nan
    df["V_y (m/s)"] = np.nan

    for alt in range(minalt, (maxalt + 1)):
        df.loc[alt, "V_x (m/s)"] = (
            env.wind_velocity_x(alt)
        )
        df.loc[alt, "V_y (m/s)"] = (
            env.wind_velocity_y(alt)
        )
    
    for alt in range((maxalt+1), max_alt_lookup):
        df.loc[alt, "V_x (m/s)"] = (
            hwmV_x[round(alt/1000)] #hwm works in km not m
        )
        df.loc[alt, "V_y (m/s)"] = (
            hwmV_y[round(alt/1000)]
        )

    return df

def descent_sim(drymass, C_d_z, C_d_lat, A_z, A_lat, alt_initial, toggle_wind_bool, dt):
    """Simulate descent in fixed timesteps and save the recorded states to CSV.

    ``dt`` is the simulation timestep in seconds
    """

    if toggle_wind_bool:
        time_est = 57.40646 + (1.815075/dt)
    else:
        time_est = (1.815075/dt)
    print(f"Starting descent simulation. This will take approximately {time_est:.0f} seconds to complete.") #needs work. A time estimate will be helpful for optimization and heavy-duty sims down the road.
    sim_time_initial = datetime.now()
    t = 0
    x = 0
    y = 0
    alt = alt_initial
    V_x = 0
    V_y = 0
    V_z = 0
    if toggle_wind_bool: #allows us to turn on/off the wind vector thing
        #Wind_vectors = build_wind_vector(Wind_seedx, Wind_seedy, build_wind_grad(Wind_grad_mag))
        Wind_vectors = build_wind_vector_uwyoming(spaceport_groundalt, 32976) #see uwyoming weather website
        print("Wind vectors built. Beginning simulaton...")
    else:
        Wind_vectors = pd.DataFrame(np.zeros((max_alt_lookup, 3)))
        Wind_vectors = Wind_vectors.rename(columns={0: "Altitude (m)", 1: "V_x (m/s)", 2: "V_y (m/s)"})
    sim_time_building = datetime.now()
    while alt > spaceport_groundalt:
        # Record the current state before advancing to the next timestep.
        #empty strings are a work in progress.
        rho = get_Density(alt)
        # Wind values are looked up at the nearest whole-meter altitude.
        Wind_x = Wind_vectors.loc[(round(alt, 0)), "V_x (m/s)"]
        Wind_y = Wind_vectors.loc[(round(alt, 0)), "V_y (m/s)"]
        F_x = get_force_comp(C_d_lat, A_lat, (Wind_x-V_x), rho)
        F_y = get_force_comp(C_d_lat, A_lat, (Wind_y-V_y), rho)
        F_z = get_force_comp(C_d_z, A_z, -V_z, rho)
        out_df.loc[len(out_df)] = [t, x, y, alt, Wind_x, Wind_y, V_x, V_y, V_z, rho, get_g_force(drymass, alt), get_Gravity(alt), F_x, F_y, F_z, get_f_net_mag(F_x, F_y, (F_z+get_g_force(drymass, alt)))]
        #update variables recursively, I don't know if the order is really correct
        t += dt
        V_x += get_dV(drymass, get_force_comp(C_d_lat, A_lat, (Wind_x-V_x), rho), dt)
        V_y += get_dV(drymass, get_force_comp(C_d_lat, A_lat, (Wind_y-V_y), rho), dt)
        V_z += get_dV(drymass, get_z_net(C_d_z, A_z, V_z, rho, drymass, alt), dt)
        x += get_dP(V_x, dt)
        y += get_dP(V_y, dt)
        alt += get_dP(V_z, dt)
    print(out_df)
    total_time = (datetime.now()-sim_time_initial).total_seconds()
    sim_time = (datetime.now()-sim_time_building).total_seconds()
    build_time = total_time-sim_time
    if toggle_wind_bool:
        print(f"That took a total of {total_time:.0f} seconds. {build_time:.0f} seconds spent on building wind vectors, {sim_time:.0f} seconds spent on the actual sim.")
    else:
        print(f"That took a total of {total_time:.0f} seconds.")
    out_df.to_csv(Output_Path)

def plot_descent(df): #needs work to be more comprehensive. I should probably add a graph of raw wind vectors over time. 
    """Save a time-series plot for each recorded simulation quantity."""
    x = df["Time (s)"]
    output_dir = Path(__file__).resolve().parent / "Kinematic Descent Plots"
    output_dir.mkdir(parents=True, exist_ok=True)
    for plot_path in output_dir.glob("*_vs_Time_*.png"):
        plot_path.unlink()
    for key in output_format.keys():
        if str(key) != "Time (s)":
            plt.figure(figsize=(10, 8))
            plt.title(f"{str(key)} vs. Time")
            plt.xlabel("Time (s)", fontsize=12, labelpad=10)
            plt.ylabel(str(key), fontsize=12, labelpad=10)
            plt.grid()
            plt.plot(x, df[key], label=key)
            plt.tight_layout()
            plt.subplots_adjust(left=0.4, bottom=0.4)
            plt.savefig(output_dir / f"{str(key).replace(" ", "_").replace("/", "_per_")}_vs_Time_({datetime.now().replace(microsecond=0)}).png", bbox_inches="tight")

def main():
    #drymass of dart = 6.12kg according to schematics, we will need to update this accordingly to any modifications
    #max altitude (according to RAS Aero) is 123.5km
    #0.292 m^2 = parachute with 24in diameter
    print()
    descent_sim(6.12, 0.97, 0.5, 0.292, 0.1, 123505.57, True, 1)
    plot_descent(out_df)

if __name__ == "__main__":
    main()
