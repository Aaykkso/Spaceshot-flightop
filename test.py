import math
import sys
import scipy
import inspect
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ussa1976
from scipy.integrate import quad
from scipy.interpolate import interp1d  # Imported for fast atmosphere lookup (Fix 1)

Thrust_Curve_Path = "SuperLokiHeadBATES_thrust.csv"
Output_Path = "descent_sim_output.csv"

# Constants
earth_radius = 6356750  # meters

# ==============================================================================
# PERFORMANCE FIX 1: Pre-computed Atmosphere Lookup Table
# Pre-compute atmosphere once from 0 to 120,000m using ussa1976.
# Added .reset_index() so coordinate dimensions (like 'z') become regular columns.
# ==============================================================================
_z_lookup = np.arange(0, 120001, 1)
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")


def ussa_df(low, high, step):
    """Generates standard atmosphere DataFrame for a given altitude range."""
    z = np.arange(low, (high + 1), step)
    ussa_df = ussa1976.compute(z).to_dataframe().reset_index()


def get_Density(alt):
    """Returns air density at a given altitude using the pre-computed interpolator."""
    rho = float(_rho_interp(alt))
    return rho


def get_Gravity(alt):
    """Calculates gravitational acceleration accounting for altitude."""
    g = ((6.674 * (10 ** -11)) * (5.972 * (10 ** 24)) / (((6.371 * (10 ** 6)) + alt) ** 2))
    return g


def get_net_force(drymass, C_d, A, V_z, rho, g):
    """Calculates net vertical force acting on the rocket (gravity + air resistance/drag)."""
    F_g = -drymass * g
    F_air = 0.5 * rho * (V_z ** 2) * C_d * A
    F_net = F_g + F_air
    return F_net  # in Newtons


def get_dV_z(drymass, net_force, dt):
    """Calculates the change in velocity over time step dt."""
    dV_z = (net_force / drymass) * dt
    return dV_z


def get_dP_t(V_z, dt):
    """Calculates the change in position (altitude) over time step dt."""
    dP_t = V_z * dt
    return dP_t


output_format = {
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

def descent_sim(drymass, C_d, A, alt_initial, dt, t_max=600):
    """
    Simulates rocket descent over time (time-driven simulation loop).
    Takes physical characteristics, initial altitude, time step (dt), and maximum time (t_max).
    """
    alt = alt_initial
    V_z = 0
    
    # ==========================================================================
    # PERFORMANCE FIX 2: List-based Data Collection
    # Instead of appending to the DataFrame inside the loop (which causes O(N^2) 
    # memory reallocation overhead), we collect rows in a standard Python list 
    # and build the DataFrame once at the very end.
    # ==========================================================================
    results_list = []
    
    # ==========================================================================
    # TIME-DRIVEN SIMULATION LOOP
    # We iterate forward in strict time steps (t) up to t_max, 
    # and break early if the rocket hits the ground (alt <= 0).
    # ==========================================================================
    for t in np.arange(0, t_max + dt, dt):
        if alt <= 0:
            break
            
        rho_val = get_Density(alt)
        g_val = get_Gravity(alt)
        net_f = get_net_force(drymass, C_d, A, V_z, rho_val, g_val)
        air_res = net_f + (g_val * drymass)
        grav_f = g_val * drymass
        
        # Append current state dictionary to the list
        results_list.append({
            "Time (s)": t,
            "Altitude (m)": alt,
            "Z-component Velocity (m/s)": V_z,
            "Net Force (N)": net_f,
            "Air Resistance (N)": air_res, 
            "Air Density (kg/m^3)": rho_val,
            "Gravitational Force (N)": grav_f,
            "Gravitational Acceleration(m/s^2)": g_val
        })
        
        # Update velocity and altitude recursively using time step dt
        V_z += get_dV_z(drymass, net_f, dt)
        alt += get_dP_t(V_z, dt)
        
    # Convert list to DataFrame once after simulation loop finishes
    global out_df
    out_df = pd.DataFrame(results_list)
    print(out_df)
    out_df.to_csv(Output_Path, index=False)


def plot_descent(df):
    """Plots kinematic properties of the descent over time."""
    plt.xlabel("Time (s)")
    plt.title("Kinematic Properties of Rocket Descent over Time")
    x = df["Time (s)"]
    for key in output_format.keys():
        plt.plot(x, df[key], label=key, scaley=True)
    plt.legend()
    plt.savefig("Kinematic Properties of Rocket Descent over Time")
    plt.show()


def main():
    # Run simulation with 20kg dry mass, 0.9 drag coefficient, 0.005 m^2 area, 100km initial altitude, 0.5s time step
    descent_sim(20, 0.9, 0.005, 100000, 0.5, t_max=600)
    plot_descent(out_df)


if __name__ == "__main__":
    main()