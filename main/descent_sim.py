"""
Monte Carlo drift simulation. Includes lots of physics and data analysis. 
"""

main_str = ""

def status_update(message: str, newline: bool = False):
    status = f"{main_str} | {message}" if main_str else message
    if newline:
        print(f"\r\033[2K{status}", flush=True)
    else:
        print(f"\r\033[2K{status}", end="", flush=True)

print()
status_update("Importing libraries")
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
import subprocess
status_update("Libraries imported successfully")

"""
SUPER DUPER IMPORTANT!!!
Use this interpreter path or nothing works:

/workspaces/Spaceshot-flightop/pyHWM14/.venv313/bin/python

go to run commands > Python: Select Interpreter > Enter interpreter path... > paste the path above.

Basically, this code uses a butload of different libraries. 
Some of these libraries don't get updated frequently along with python.
To work around this, we have to set up a virtual environment (venv) that emulates python 3.13
If you try to use a different interpreter, python won't be able to find the libraries. 
"""

warnings.filterwarnings(
    "ignore",
    message=r"divide by zero encountered",
    category=RuntimeWarning,
    module=r"rocketpy\.mathutils(?:\..*)?",
)
warnings.filterwarnings(
    "ignore",
    message=r"invalid value encountered in divide",
    category=RuntimeWarning,
    module=r"rocketpy\.mathutils(?:\..*)?",
)

max_alt_lookup = lookup.altmax
_z_lookup = np.arange(0, (max_alt_lookup+steps.ussa), steps.ussa) #Precompute density values so each simulation step can use interpolation.
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")
today = datetime.now()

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

summary_df = pd.DataFrame(summary_format)

wind_vector_format = { #dataframe for wind vector
    "Altitude (m)": [],
    "V_x (m/s)": [],
    "V_y (m/s)": []
}

wind_global = pd.DataFrame({}) #used for summary stats
debug = False

def auto_commit(message="Automatic commit"): #auto commit function so we don't lose large simulations
    status_update("Committing results to GitHub")

    # Stage all changes
    subprocess.run(["git", "add", "."], check=True)

    # Commit changes
    subprocess.run(
        ["git", "commit", "-m", message],
        check=True
    )

    # Push to GitHub
    subprocess.run(["git", "push"], check=True)

    print()

    if debug:
        status_update("auto_commit completed", newline=True)

def rand_wind_date(): #gets a random date unless user specifies ranges with day_lower and day_upper
    status_update("Selecting random simulation date")

    is_today = randdate.is_today
    year_lower = randdate.year_lower
    year_upper = randdate.year_upper
    day_lower = randdate.day_lower
    day_upper = randdate.day_upper
    hour_lower = randdate.hour_lower
    hour_upper = randdate.hour_upper

    global today
    if not is_today:
        year = rdm.randint(year_lower, year_upper)
        if year != today.year: 
            hwm_day = rdm.randint(day_lower, day_upper)
        else: 
            hwm_day = rdm.randint(day_lower, min((today.timetuple().tm_yday), day_upper)-2)

        hour_init = rdm.randint(hour_lower*misc.hour_inc, hour_upper*misc.hour_inc)/misc.hour_inc #initial hour selection
    else:
        hwm_day = datetime.now().timetuple().tm_yday
        year = today.year
        hour_init = round(today.minute/4)/15

    day_offset, ut_hour = select_utc_sounding_time(hour_init)
    hwm_day += day_offset
    sounding_date = datetime(year, 1, 1) + timedelta(days=hwm_day - 1)
    year = sounding_date.year
    hwm_day = sounding_date.timetuple().tm_yday
    rockpy_day, rockpy_month = sounding_date.day, sounding_date.month

    global rand_date_dict
    rand_date_dict = {
        "hwm_day": hwm_day,
        "year": year,
        "rockpy_day": rockpy_day,
        "rockpy_month": rockpy_month,
        "ut_hour": ut_hour
    }

    if debug:
        status_update("rand_wind_date completed", newline=True)

def set_wind_env():
    status_update("Setting wind environments")

    global hwm
    global max_alt_uwyo 

    def u_wyo(): #I know func inside func is chud but ill fix it later. 
        status_update("Setting RocketPy U Wyoming wind environment (lower)")

        global env
        env = Environment(
            latitude=spaceport.lat,
            longitude=spaceport.long,
            elevation=spaceport.elev,
            date=(rand_date_dict["year"], rand_date_dict["rockpy_month"], rand_date_dict["rockpy_day"], rand_date_dict["ut_hour"]) #timezone is UTC by default
        )

        status_update("Scraping U Wyoming sounding database")
        env.set_atmospheric_model( #real University of Wyoming measured metereological data. Model only reached 32976m altitude. 
            type="wyoming_sounding",
            file=f"https://weather.uwyo.edu/wsgi/sounding?datetime={rand_date_dict["year"]}-{rand_date_dict["rockpy_month"]}-{rand_date_dict["rockpy_day"]}%20{rand_date_dict["ut_hour"]}:00:00&id=72365" 
            #For some reason, I couldn't access U Wyoming sounding over Purdue network, so I installed a VPN (I recommend Proton VPN since it's free and gets the job done). 
        )

    retry = 0 #retry counter for how many times the wind builder attempts to load a new radiosonde. 
    while retry < 3: #try setting the environment. If a sounding for a particular date isn't available, try again until it works.
        try:  
            rand_wind_date()
            u_wyo()
            retry = 0
            break
        except(
            ImportError
        ):
            retry += 1
            if retry >= 3:
                print()
                print("Attempted to load a radiosonde 3 times and failed.")
                print("Please inspect the network connection and radiosonde database.")
                print("Closing program...")
                sys.exit()
            else:
                continue

    max_alt_uwyo = round(env._max_expected_height)

    status_update("Setting NASA High Wind Model 2014 wind environment (upper)")
    hwm = HWM14(
        altlim=[0, lookup.altmax/1000], #note that hwm works in km, not m
        altstp=steps.hwm,

        year=rand_date_dict["year"],
        day=rand_date_dict["hwm_day"],
        ut=rand_date_dict["ut_hour"], 

        glat=spaceport.lat,
        glon=spaceport.long,

        ap=[-1, 10], #some magnetic field stuff, not sure what it does or why it matters
        option=1,
        verbose=False
    )

    hwm_altitudes_km = np.arange(
    0,
    150 + steps.hwm,
    steps.hwm
    )

    hwm_altitudes_m = hwm_altitudes_km * 1000

    global hwmV_x
    global hwmV_y
    
    hwmV_x = interp1d(
        hwm_altitudes_m,
        hwm.Uwind,
        kind="linear",
        bounds_error=True
    )

    hwmV_y = interp1d(
        hwm_altitudes_m,
        hwm.Vwind,
        kind="linear",
        bounds_error=True
    )

    if debug:
        status_update("set_wind_env completed", newline=True)

def ussa_df(low, high, step): #geometric? altitude in meters
    z = np.arange(low, (high+1), step)
    ussa_df = ussa1976.compute(z).to_dataframe()
    return ussa_df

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

def get_force_comp(C_d, A, vector, rho): #gets component force of air resistance. The vector must be RELATIVE velocity. 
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

def select_utc_sounding_time(mst_hour: float) -> tuple[int, int]:
    """Return the UTC day offset and nearest 00/12 UTC sounding hour."""
    ut = mst_hour + 7
    remainder = ut % 12
    if remainder > 6:
        selected = (ut - remainder) + 12
    else:
        selected = ut - remainder

    selected_utc = int(round(selected))
    day_offset, ut_hour = divmod(selected_utc, 24)
    return day_offset, ut_hour

"""
A note about build_wind_vector_uwyoming:

This wind vector generator is now a hybrid of u wyoming radiosonde and nasa's HWM2014. The transition between the two occurs at maxalt.
Like many other things in this script, we need to make the wind vectors interpolated. 

Optimization is also in the gutter so that will need fixed before attempting monte carlo scale computing (what else is new)
"""

def build_wind_vector():
    """Builds horizontal wind components from rocketpy and U Wyoming measurements"""

    status_update("Building wind vectors")

    set_wind_env()
    minalt = spaceport.elev
    maxalt = max_alt_uwyo
    df = pd.DataFrame({"Altitude (m)": _z_lookup})
    df["V_x (m/s)"] = np.nan
    df["V_y (m/s)"] = np.nan

    altarray_rp = np.arange(minalt, maxalt + 1, steps.rp_env)

    df.loc[altarray_rp, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
        env.wind_velocity_x(altarray_rp),
        env.wind_velocity_y(altarray_rp)
    ))
    
    altarray_hwm = np.arange(maxalt + 1, max_alt_lookup + 1, (steps.hwm*1000)) #hwm works in km

    df.loc[altarray_hwm, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
        hwmV_x(altarray_hwm),
        hwmV_y(altarray_hwm)
    ))

    if debug:
        status_update("build_wind_vector completed", newline=True)

    return df

def get_wmean_wind(): #finds the weighted average magnitude of wind vector (weighted according to air density)
    status_update("Calculating weighted mean wind magnitude")

    x_square = ((wind_global["V_x (m/s)"][round(spaceport.elev):round(flight.apogee)])**2)
    y_square = ((wind_global["V_y (m/s)"][round(spaceport.elev):round(flight.apogee)])**2)
    weight = (_ussa_lookup_df['rho'][round(spaceport.elev):round(flight.apogee)]/_rho_interp(spaceport.elev))
    n = (len(wind_global["V_x (m/s)"][round(spaceport.elev):round(flight.apogee)]))

    wmean = (np.sum(((x_square+y_square)**0.5)*weight))/n
    return wmean
    #I apologize for how long this line is

def summary_stats(df): #in_df is the dataframe of a single simulation. out_df is the running dataframe of summary stats. 
    status_update("Generating summary stats")

    global summary_df
    global Summary_Path
    Summary_Path = output_dir_main / output_dir_summary / f"Summary_Stats_(generated_on):_{datetime.now().replace(microsecond=0)}.csv".replace(" ", "_")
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

def Cd_lateral(diameter, length, nose_length, tube_length, fin_area):
    IN = dart.IN
    D = diameter * IN
    L_nose = nose_length * IN
    L_tube = tube_length * IN
    A_fin = fin_area * IN**2

    A_tube = L_tube * D
    LD = tube_length / diameter
    kappa = np.interp(LD, [1,2,5,10,20,40,100],[0.63,0.68,0.74,0.82,0.91,0.98,1]) #what is this?

    Cd_tube = 1.2 * kappa

    A_nose = (2/3) * L_nose * D
    Cd_nose = dart.Cd_nose

    A_fins = 2 * A_fin
    Cd_fins = dart.Cd_fins

    A_lat = A_tube + A_nose + A_fins
    CdA = Cd_tube *A_tube + Cd_nose * A_nose + Cd_fins *A_fins
    C_d_lat = CdA / A_lat

    return C_d_lat, A_lat
    
def descent_sim(dt: float, toggle_wind_bool=True):
    """Simulate descent in fixed timesteps and save the recorded states to CSV.

    ``dt`` is the simulation timestep in seconds
    """

    status_update("Starting new simulation")

    global out_df
    out_df = pd.DataFrame(output_format) #reset out_df each time

    drymass = dart.drymass
    C_d_z = dart.Cd_nose
    C_d_lat, A_lat = Cd_lateral(dart.diameter, dart.length, dart.nose_length, dart.tube_length, dart.fin_area)
    A_z = (((dart.diameter*dart.IN/2)**2)*math.pi)
    alt_initial = flight.apogee

    t = 0
    x = 0
    y = 0
    alt = alt_initial
    V_x = 0
    V_y = 0
    V_z = 0

    dep_complete = False #has deployment completed?
    dep_started = False #has deployment started
    dep_time = 0 #time elapsed since deployment

    if toggle_wind_bool: #allows us to turn on/off the wind vector thing
        #Wind_vectors = build_wind_vector(Wind_seedx, Wind_seedy, build_wind_grad(Wind_grad_mag))
        Wind_vectors = build_wind_vector() 
    else:
        Wind_vectors = pd.DataFrame(np.zeros((max_alt_lookup, 3)))
        Wind_vectors = Wind_vectors.rename(columns={0: "Altitude (m)", 1: "V_x (m/s)", 2: "V_y (m/s)"})

    status_update("Simulating descent")
    while alt > spaceport.elev:
        # Record the current state before advancing to the next timestep.
        #empty strings are a work in progress.
        rho = get_Density(alt)
        # Wind values are looked up at the nearest whole-meter altitude.
        if alt < flight.depalt and not dep_complete: #I tried this and wind air resistance reaches nearly 10,000 N at deployment. That doesn't feel right.
            dep_time += dt
            C_d_z, A_z, dep_started, dep_complete = parachute.deploy(Cd_i=dart.Cd_nose, A_i=(((dart.diameter*dart.IN/2)**2)*math.pi), Cd_f=dart.parachute_Cd, A_f=dart.parachute_area, t=dep_time)
        Wind_x = np.interp(
            alt,
            Wind_vectors["Altitude (m)"],
            Wind_vectors["V_x (m/s)"]
            )
        Wind_y = np.interp(
                    alt,
                    Wind_vectors["Altitude (m)"],
                    Wind_vectors["V_y (m/s)"]
                    )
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
    global wind_global 
    wind_global = Wind_vectors

    if debug:
        status_update("descent_sim completed", newline=True)

    #out_df.to_csv(Output_Path)

def plot_descent(df): #needs work to be more comprehensive. I should probably add a graph of raw wind vectors over time. 
    """Save a time-series plot for each recorded simulation quantity."""

    status_update("Plotting descent")

    x = df["Time (s)"]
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
            plt.savefig(output_dir_main / output_dir_sub / f"{str(key).replace(" ", "_").replace("/", "_per_")}_vs_Time_{trial_no}:_{date_seed_str}.png", bbox_inches="tight")
            plt.close("all")

    if debug:
        status_update("plot_descent completed", newline=True)

def plot_scatter():
    global summary_df
    x = summary_df["Touchdown X-coordinate (m)"]
    y = summary_df["Touchdown Y-coordinate (m)"]
    max_axis = max(max(summary_df["Touchdown X-coordinate (m)"]), max(summary_df["Touchdown Y-coordinate (m)"]))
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
    plt.savefig(output_dir_main / output_dir_summary / f"Drift_Scatterplot_(generated_on):_{datetime.now().replace(microsecond=0)}.png", bbox_inches="tight")

def plot_hist():
    #I want to eventually make summary histograms from summary stats.
    pass

def monte_carlo(trials: int, dt: float, status_check=False):
    """
    Same parameters as descent_sim, except for Cd_lat and A_lat since they are calculated with Cd_lateral. Plus no. of trials. 
    """
    global main_str
    main_dir = Path(__file__).resolve().parent / "Simulations"

    for old_folder in main_dir.glob("Trial_*"): #replaces old folders with new ones. Each time the simulation runs, there's an auto commit so this won't cause us to lose old folders. 
        if old_folder.is_dir() and not old_folder.is_symlink():
            shutil.rmtree(old_folder)
        else:
            old_folder.unlink()

    for old_sum_folder in main_dir.glob("Summary_(generated_on):_*"):
        if old_sum_folder.is_dir() and not old_sum_folder.is_symlink():
            shutil.rmtree(old_sum_folder)
        else:
            old_sum_folder.unlink()
    
    for old_summary in main_dir.glob("Summary_Stats_(generated_on):_*.csv"):
        old_summary.unlink()

    for old_scatter in main_dir.glob("Drift_Scatterplot_(generated_on):_*.png"):
        old_scatter.unlink()

    global debug
    debug = status_check #if this is turned on, every function prints status updates of what it does. 
    drymass = dart.drymass
    C_d_z = dart.parachute_Cd
    A_z = dart.parachute_area
    alt_initial = flight.apogee
    C_d_lat, A_lat = Cd_lateral(dart.diameter, dart.length, dart.nose_length, dart.tube_length, dart.fin_area)
    print()
    status_update(
        f"Starting Monte Carlo sim of {trials} trials with timestep of {dt} seconds. "
        f'This will take about {misc.timeinit*trials} minutes.',
        newline=True,
    )
    print()
    global output_dir_main
    global output_dir_sub
    global output_dir_summary
    global date_seed_str
    global trial_no
    initial_remaining_seconds = misc.timeinit * 60 * trials
    main_str = (
        f"Trials completed: 0 of {trials} (0.00%). "
        f"About {initial_remaining_seconds / 60:.1f} minutes remaining"
    )
    status_update("Starting first trial")
    output_dir_main = Path(__file__).resolve().parent / "Simulations"
    output_dir_main.mkdir(parents=True, exist_ok=True)
    output_dir_summary = output_dir_main / f"Summary_(generated_on):_{datetime.now().replace(microsecond=0)}"
    output_dir_summary.mkdir(parents=True, exist_ok=True)
    elapsed_trial_seconds = 0.0
    for trial_no in range(1, trials+1):
        trialstart = time.perf_counter()
        descent_sim(dt)
        date_seed_str = f"{rand_date_dict["rockpy_month"]}-{rand_date_dict["rockpy_day"]}-{rand_date_dict["year"]}"
        output_dir_sub = output_dir_main / f"Trial_{trial_no}:_{date_seed_str}"
        output_dir_sub.mkdir(parents=True, exist_ok=True)
        plot_descent(out_df)
        summary_stats(out_df)
        status_update("Writing output to CSV")
        out_df.to_csv(output_dir_sub / f"output_{trial_no}:_{date_seed_str}.csv", index=False)
        elapsed_trial_seconds += time.perf_counter() - trialstart
        remaining_seconds = (
            elapsed_trial_seconds / trial_no * (trials - trial_no)
        )
        main_str = (
            f"Trials completed: {trial_no} of {trials} "
            f"({((trial_no/trials)*100):.2f}%). "
            f"About {remaining_seconds / 60:.1f} minutes remaining"
        )
        status_update("Trial output saved")

    print()
    main_str = "All trials complete. Saving results..."
    status_update("Writing summary to CSV")
    summary_df.to_csv(Summary_Path, index=False)

    plot_scatter()

    status_update("Writing about.txt")
    with open(output_dir_main / "about.txt", "w") as about: #write an about.txt file for the simulation.
        about.write(
            "---Simulation Info---\n"+
            "\n"+
            f"Generated on {datetime.now().replace(microsecond=0)}\n"+
            f"Ran {trials} trials with a timestep of {dt} second(s)\n"+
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

    print()
    main_str = ""
    if debug:
        status_update("monte_carlo completed", newline=True)

def main():
    print()
    monte_carlo(1, 0.1)
    auto_commit() #auto commit so we don't lose big sims
    #change this comment to force manual commit. Manual commit on 12/1/26
    status_update("Simulation complete!", newline=True)

    if debug:
        status_update("main completed", newline=True)

if __name__ == "__main__":
    main()
