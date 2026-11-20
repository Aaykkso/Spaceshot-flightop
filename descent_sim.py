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
from datetime import datetime, timedelta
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
Summary_Path = "summary_stats.csv"

spaceport_latlong = "32.9861293888 -106.97166278" #lat long coords of spaceport america. This is just a string do not actually use this variable. 
spaceport_lat = 32.9861293888
spaceport_long = -106.97166278

today = datetime.now()

def rand_wind_date(is_today: bool): #gets a random date
    global today
    if not is_today:
        year = rdm.randint(2000, today.year)
        if year != today.year: 
            hwm_day = rdm.randint(1, 365)
        else: 
            hwm_day = rdm.randint(1, today.day-1)

        start = datetime(year, 1, 1)
        delta = timedelta(days=hwm_day-1)
        end = start + delta

        rockpy_day, rockpy_month = end.day, end.month
    else:
        hwm_day = datetime.now().timetuple().tm_yday
        year = today.year
        rockpy_day = today.day
        rockpy_month = today.month

    global rand_date_dict

    rand_date_dict = {
        "hwm_day": hwm_day,
        "year": year,
        "rockpy_day": rockpy_day,
        "rockpy_month": rockpy_month
    }

rand_wind_date(False)

env = Environment(
    latitude=spaceport_lat,
    longitude=spaceport_long,
    date=(rand_date_dict["year"], rand_date_dict["rockpy_month"], rand_date_dict["rockpy_day"], 12) #still need to fix time
)

env.set_atmospheric_model( #real University of Wyoming measured metereological data. Model only reaches 32976m altitude. 
    type="wyoming_sounding",
    file="https://weather.uwyo.edu/wsgi/sounding?datetime=2026-11-16%2012:00:00&id=72365&src=BUFR&type=TEXT:LIST"
    #should use sondehub instead maybe
)

hwm = HWM14(
    altlim=[0, 150], #note that hwm works in km, not m
    altstp=1,

    year=rand_date_dict["year"],
    day=rand_date_dict["hwm_day"],
    ut=19.0, #needs work

    glat=spaceport_lat,
    glon=spaceport_long,

    ap=[-1, 10], #some magnetic field stuff, not sure what it does or why it matters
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

out_df = pd.DataFrame(output_format)

summary_format = { #summary stats for a simulation
    "Trial No.": [],
    "Simulated Date Seed": [],
    "Touchdown X-coordinate (m)": [],
    "Touchdown Y-coordinate (m)": [],
    "Drift Radius (m)": [],
    "Air Time (s)": [],
    "Ground Wind Speed (m/s)": [],
    "Ground Wind Heading (°CWN)": [],
}

summary_df = pd.DataFrame(summary_format)

wind_vector_format = { #dataframe for wind vector
    "Altitude (m)": [],
    "V_x (m/s)": [],
    "V_y (m/s)": []
}

wind_global = pd.DataFrame({}) #used for summary stats

"""A note about build_wind_vector_uwyoming:

This wind vector generator is now a hybrid of u wyoming radiosonde and nasa's HWM2014. The transition between the two occurs at maxalt.
Like many other things in this script, we need to make the wind vectors interpolated. 

Optimization is also in the gutter so that will need fixed before attempting monte carlo scale computing (what else is new)
"""

def build_wind_vector(minalt, maxalt):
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
    
    hwm_altitudes_km = np.arange(np.asarray(hwmV_x).size)
    hwm_altitudes_m = hwm_altitudes_km * 1000

    for alt in range((maxalt + 1), (max_alt_lookup + 1)):
        df.loc[alt, "V_x (m/s)"] = np.interp(
            alt, hwm_altitudes_m, hwmV_x
        )
        df.loc[alt, "V_y (m/s)"] = np.interp(
            alt, hwm_altitudes_m, hwmV_y
        )

    return df

def summary_stats(df): #in_df is the dataframe of a single simulation. out_df is the running dataframe of summary stats. 
    global summary_df
    index = len(summary_df.index)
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

    x_ground_wind = wind_global.loc[spaceport_groundalt, "V_x (m/s)"]
    y_ground_wind = wind_global.loc[spaceport_groundalt, "V_y (m/s)"]

    summary_df.loc[index, "Ground Wind Speed (m/s)"] = math.sqrt((x_ground_wind**2)+(y_ground_wind**2))
    summary_df.loc[index, "Ground Wind Heading (°CWN)"] = 90-(math.atan(y_ground_wind/x_ground_wind))*(180/math.pi)

    global rand_date_dict
    summary_df.loc[index, "Simulated Date Seed"] = f"{rand_date_dict["rockpy_month"]}-{rand_date_dict["rockpy_day"]}-{rand_date_dict["year"]}"
    #updates global summary_df so no return statement necessary

def Cd_lateral(diameter, length, nose_length, tube_length, fin_area):
    IN = 0.0254
    D = diameter * IN
    L_nose = nose_length * IN
    L_tube = tube_length * IN
    A_fin = fin_area * IN**2

    A_tube = L_tube * D
    LD = tube_length / diameter
    kappa = np.interp(LD, [1,2,5,10,20,40,100],[0.63,0.68,0.74,0.82,0.91,0.98,1])

    Cd_tube = 1.2 * kappa

    A_nose = (2/3) * L_nose * D
    Cd_nose = 0.9

    A_fins = 2 * A_fin
    Cd_fins = 1.2

    A_lat = A_tube + A_nose + A_fins
    CdA = Cd_tube *A_tube + Cd_nose * A_nose + Cd_fins *A_fins
    C_d_lat = CdA / A_lat

    return C_d_lat, A_lat
    

def descent_sim(drymass: float, C_d_z: float, C_d_lat: float, A_z: float, A_lat: float, alt_initial: float, toggle_wind_bool: bool, dt: float):
    """
    drymass: dry mass of object in kg
    C_d_z: z-direction drag coefficient
    C_d_lat: lateral drag coefficient
    A_z: z-direction cross-sectional area
    A_lat: lateral direction cross-sectional area
    alt_initial: starting altitude for descent
    toggle_wind_bool: toggle use of wind/drift calculations 
    dt: timestep
    """
    
    """Simulate descent in fixed timesteps and save the recorded states to CSV.

    ``dt`` is the simulation timestep in seconds
    """

    """
    if toggle_wind_bool:
        time_est = 57.40646 + (1.815075/dt)
    else:
        time_est = (1.815075/dt)
    print(f"Starting descent simulation. This will take approximately {time_est:.0f} seconds to complete.") #needs work. A time estimate will be helpful for optimization and heavy-duty sims down the road.
    sim_time_initial = datetime.now()
    """
    t = 0
    x = 0
    y = 0
    alt = alt_initial
    V_x = 0
    V_y = 0
    V_z = 0
    if toggle_wind_bool: #allows us to turn on/off the wind vector thing
        #Wind_vectors = build_wind_vector(Wind_seedx, Wind_seedy, build_wind_grad(Wind_grad_mag))
        Wind_vectors = build_wind_vector(spaceport_groundalt, 32976) #see uwyoming weather website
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
    global wind_global 
    wind_global = Wind_vectors
    #total_time = (datetime.now()-sim_time_initial).total_seconds()
    #sim_time = (datetime.now()-sim_time_building).total_seconds()
    #build_time = total_time-sim_time
    """
    if toggle_wind_bool:
        print(f"That took a total of {total_time:.0f} seconds. {build_time:.0f} seconds spent on building wind vectors, {sim_time:.0f} seconds spent on the actual sim.")
    else:
        print(f"That took a total of {total_time:.0f} seconds.")
    """
    #out_df.to_csv(Output_Path)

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

def monte_carlo(trials: int,
                 drymass: float,
                C_d_z: float,
                A_z: float,
                alt_initial: float,
                dt: float):
    """
    Same parameters as descent_sim, except for Cd_lat and A_lat since they are calculated with Cd_lateral. Plus no. of trials. 
    """
    Cd_lat, A_lat = Cd_lateral(diameter = 1.625, length = 48.16, nose_length = 16, tube_length = 32.16, fin_area = 4.8)
    print()
    print(f"Starting Monte Carlo sim of {trials} trials with timestep of {dt} seconds. This will take about {"(insert time estimate here)"} minutes.")
    print()
    for trial_no in range(1, trials+1):
        descent_sim(drymass, C_d_z, Cd_lat, A_z, A_lat, alt_initial, True, dt)
        summary_stats(out_df)
        print(f"Trials completed: {trial_no} of {trials}", end="\r")
    
    summary_df.to_csv(Summary_Path)

    print()
    print("Simulation complete!")


def main():
    #drymass of dart = 6.12kg according to schematics, we will need to update this accordingly to any modifications
    #max altitude (according to RAS Aero) is 123.5km
    #0.292 m^2 = parachute with 24in diameter
    #C_d_lat = 1.06, A_lat = 0.0511 according to schematics
    print()
    """
    Cd_lat, A_lat = Cd_lateral(diameter = 1.625, length = 48.16, nose_length = 16, tube_length = 32.16, fin_area = 4.8)
    descent_sim(6.12, 0.97, Cd_lat, 0.292, A_lat, 123505.57, True, 1)
    plot_descent(out_df)
    summary_stats(out_df)
    """
    monte_carlo(3, 6.12, 0.97, 0.292, 123505.57, 1)

if __name__ == "__main__":
    main()
