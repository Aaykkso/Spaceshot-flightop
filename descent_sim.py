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
import datetime
from scipy.integrate import quad
from scipy.interpolate import interp1d

max_alt_lookup = 150000
_z_lookup = np.arange(0, (max_alt_lookup+1), 1)
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")

Thrust_Curve_Path = "SuperLokiHeadBATES_thrust.csv"
Output_Path = "descent_sim_output.csv"

def ussa_df(low, high, step): #geometric? altitude in meters
    z = np.arange(low, (high+1), step)
    ussa_df = ussa1976.compute(z).to_dataframe()

"""
#Old density functions:

def get_Density(alt):
    z = np.arange(alt, alt+1)
    rho = ussa1976.compute(z).to_dataframe().iloc[0]["rho"]
    return rho

def get_Density(alt):
    ds = ussa1976.compute(
        z=np.array([alt]),
        variables=["rho"]
    )

    return ds["rho"].values[0]
"""

def get_Density(alt):
    """Returns air density at a given altitude using the pre-computed interpolator."""
    rho = float(_rho_interp(alt))
    return rho

def get_Gravity(alt): #this formula a lil sus
    g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
    return g

def get_net_force(drymass, C_d, A, V_z, rho, g): #dry mass of rocket (kg), drag coefficient, cross-sectional area (m), z-component of velocity (m/s), air density (kg/(m^3)), gravity (m/s^2)
    F_g = -drymass*g
    F_air = 0.5*rho*(V_z**2)*C_d*A
    F_net = F_g+F_air
    return F_net #in newtons

def get_dV_z(drymass, net_force, dt): #gets change in velocity
    dV_z = (net_force/drymass)*dt
    return dV_z

def get_dP_t(V_z, dt): #gets change in position
    dP_t = V_z*dt
    return dP_t

output_format = { #formats dataframe output
    "Time (s)": [],
    "Altitude (m)": [],
    "Z-component Velocity (m/s)": [],
    "Net Force (N)": [],
    "Air Resistance (N)": [], 
    "Air Density (kg/m^3)": [],
    "Gravitational Force (N)": [],
    "Gravitational Acceleration(m/s^2)": []
}

out_df = pd.DataFrame(output_format)

wind_vector_format = { #dataframe for wind vector
    "Altitude (m)": [],
    "V_x (m/s)": [],
    "V_y (m/s)": []
}

wind_grad_format = { #dataframe for gradient of wind vector
    "Altitude (m)": [],
    "dV_x/dAlt": [],
    "dV_y/dAlt": []
}

"""
A note about build_wind_grad():
This function builds random gradient vectors. 
By "gradient" vectors, I mean, the change in x and y wind velocity per meter of increased altitude.
Obviously, this is not accurate to how an actual wind gradient would work with respect to altitude, but it's a good placeholder for now.
Since we are ultimately building a monte carlo sim, the final product will still need randomness in the wind vectors, just not total randomness. 
"""
def build_wind_grad(max_mag): #max_mag = max magnitude of a single vector component
    df = pd.DataFrame(wind_grad_format)
    df["Altitude (m)"] = _z_lookup #refer to top of code
    df["dV_x/dAlt"] = (pd.DataFrame(list(rdm.choices(range(-99, 100), k=len(df["Altitude (m)"])))))*(max_mag/100)
    df["dV_y/dAlt"] = (pd.DataFrame(list(rdm.choices(range(-99, 100), k=len(df["Altitude (m)"])))))*(max_mag/100)
    return df

"""
A note about build_wind_vector():
This function builds 2-dimensional wind vectors (x and y components) in a 1-dimensional  vector field (altitude).
The seedx/seedy are vector components for wind at sea level. 
The grad is the gradient vector field (derivative of vector components with respect to altitude). See function above. 
Outputs dataframe of altitude, x-wind vector component, and y-wind vector component. 
"""

def build_wind_vector(seedx, seedy, grad): 
    df = pd.DataFrame({"Altitude (m)": _z_lookup})
    df["V_x (m/s)"] = np.nan
    df["V_y (m/s)"] = np.nan

    df.loc[0, "V_x (m/s)"] = seedx
    df.loc[0, "V_y (m/s)"] = seedy

    for i in range(1, (max_alt_lookup + 1)):
        df.loc[i, "V_x (m/s)"] = (
            df.loc[i - 1, "V_x (m/s)"] + grad.loc[i, "dV_x/dAlt"]
        )
        df.loc[i, "V_y (m/s)"] = (
            df.loc[i - 1, "V_y (m/s)"] + grad.loc[i, "dV_y/dAlt"]
        )

    return df

def descent_sim(drymass, C_d, A, alt_initial, dt):
    alt = alt_initial
    t = 0
    V_z = 0
    while alt > 0:
        #append row to dataframe
        out_df.loc[len(out_df)] = [t, alt, V_z, get_net_force(drymass, C_d, A, V_z, get_Density(alt), get_Gravity(alt)), (get_net_force(drymass, C_d, A, V_z, get_Density(alt), get_Gravity(alt))+((get_Gravity(alt))*drymass)), get_Density(alt), ((get_Gravity(alt))*drymass), get_Gravity(alt)]
        #update variables recursively, I don't know if the order is really correct
        t += dt
        V_z += get_dV_z(drymass, get_net_force(drymass, C_d, A, V_z, get_Density(alt), get_Gravity(alt)), dt)
        alt += get_dP_t(V_z, dt)
    print(out_df)
    out_df.to_csv(Output_Path)

def plot_descent(df): #needs work to be more comprehensive
    x = df["Time (s)"]
    output_dir = Path(__file__).resolve().parent / "Kinematic Descent Plots"
    output_dir.mkdir(parents=True, exist_ok=True)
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
            plt.savefig(output_dir / f"{str(key).replace(" ", "_").replace("/", "_per_")}_vs_Time_({datetime.datetime.now().replace(microsecond=0)}).png", bbox_inches="tight")

def main():
    #drymass of dart = 6.12kg according to schematics, we will need to update this accordingly to any modifications
    #max altitude (according to RAS Aero) is 123.5km
    #0.292 m^2 = parachute with 24in diameter
    descent_sim(6.12, 0.97, 0.292, 123505.57, 0.5) 
    plot_descent(out_df)
    #works in progress:
    print(build_wind_grad(0.001))
    print(build_wind_vector(10, 10, build_wind_grad(0.001)))

if __name__ == "__main__":
    main()

