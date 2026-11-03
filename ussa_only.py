"""
This is a clean script that only uses the USSA1976 library. 
For reference, I inspected the source code and the library gives outputs accurate to any desired precision of an altitude input. 
In other words, we control the altitude step. 
"""

import math
import sys
import pathlib
from pathlib import Path
import scipy
import inspect
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ussa1976
from scipy.integrate import quad
from scipy.interpolate import interp1d

_z_lookup = np.arange(0, 120001, 1)
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")

Thrust_Curve_Path = "SuperLokiHeadBATES_thrust.csv"
Output_Path = "descent_sim_output.csv"

#constants
earth_radius = 6356750 #meters

def ussa_df(low, high, step): #geometric? altitude in meters
    z = np.arange(low, (high+1), step)
    ussa_df = ussa1976.compute(z).to_dataframe()

"""
def get_Density(alt):
    z = np.arange(alt, alt+1)
    rho = ussa1976.compute(z).to_dataframe().iloc[0]["rho"]
    return rho
"""

"""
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
    plt.xlabel("Time (s)")
    x = df["Time (s)"]
    output_dir = Path(__file__).resolve().parent / "plots"
    output_dir.mkdir(parents=True, exist_ok=True)
    for key in output_format.keys():
        plt.title(f"{str(key)} vs. Time")
        plt.ylabel(str(key))
        plt.grid(both=True)
        plt.tight_layout()
        plt.figure(figsize=(10, 8))
        plt.plot(x, df[key], label=key)
        plt.savefig(output_dir / f"{str(key).replace(" ", "_").replace("/", "_per_")}_vs_Time")

def main():
    descent_sim(20, 0.9, 0.005, 100000, 0.5)
    plot_descent(out_df)

if __name__ == "__main__":
    main()