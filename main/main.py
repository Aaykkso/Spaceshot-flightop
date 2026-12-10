"""main, uses all the separate python modules."""

print()
from main.process import (
    auto_commit,
    ignore_warnings,
    output_dir_main,
    output_dir_summary,
    status_update,
)
status_update("Importing libraries...")

"""Custom modules"""
import main.properties as properties
import main.simsettings as simsettings
import main.formats as formats
import main.atm_wind as atm_wind
import main.physics as physics
import main.analysis as analysis
import main.process as process

"""Public libraries"""
import math
import shutil
import time
from pathlib import Path
import numpy as np
import pandas as pd
import datetime
from datetime import datetime

status_update("Libraries imported succesfully")
ignore_warnings()

main_str = formats.main_str

def descent_sim(dt: float, toggle_wind_bool=True):
    """Simulate descent in fixed timesteps and save the recorded states to CSV.

    ``dt`` is the simulation timestep in seconds
    """
    global main_str

    status_update("Starting new simulation", prefix=main_str)

    global out_df
    out_df = pd.DataFrame(formats.output_format)

    drymass = properties.drymass
    C_d_z = properties.Cd_nose
    C_d_lat, A_lat = properties.cd_lateral(
        properties.diameter,
        properties.length,
        properties.nose_length,
        properties.tube_length,
        properties.fin_area,
    )
    A_z = (((properties.diameter * properties.IN / 2)**2) * math.pi)
    alt_initial = properties.apogee

    t = 0
    x = 0
    y = 0
    r = 0
    alt = alt_initial
    V_x = 0
    V_y = 0
    V_z = 0

    dep_complete = False #has deployment completed?
    dep_started = False #has deployment started?
    dep_time = 0 #time elapsed since deployment

    if toggle_wind_bool: #allows us to turn on/off the wind vector thing
        #Wind_vectors = build_wind_vector(Wind_seedx, Wind_seedy, build_wind_grad(Wind_grad_mag))
        Wind_vectors = atm_wind.build_wind_vector(dt=dt)
    else:
        Wind_vectors = pd.DataFrame(np.zeros((atm_wind.max_alt_lookup, 3)))
        Wind_vectors = Wind_vectors.rename(columns={0: "Altitude (m)", 1: "V_x (m/s)", 2: "V_y (m/s)"})
    atm_wind.Wind_vectors = Wind_vectors

    status_update("Simulating descent", prefix=main_str)
    while alt > properties.elev:
        # Record the current state before advancing to the next timestep.
        #empty strings are a work in progress.
        rho = atm_wind.get_density(alt)
        # Wind values are looked up at the nearest whole-meter altitude.
        if alt < properties.depalt and not dep_complete:
            dep_time += dt
            C_d_z, A_z, dep_started, dep_complete = properties.deploy_parachute(
                Cd_i=properties.Cd_nose,
                A_i=((properties.diameter * properties.IN / 2)**2) * math.pi,
                Cd_f=properties.parachute_Cd,
                A_f=properties.parachute_area,
                t=dep_time,
            )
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
        F_x = physics.get_force_comp(C_d_lat, A_lat, Wind_x-V_x, rho)
        F_y = physics.get_force_comp(C_d_lat, A_lat, Wind_y-V_y, rho)
        F_z = physics.get_force_comp(C_d_z, A_z, -V_z, rho)
        g_force = physics.get_g_force(drymass, alt)
        r = math.sqrt((x**2)+(y**2))
        out_df.loc[len(out_df)] = [t, x, y, r, alt, Wind_x, Wind_y, V_x, V_y, V_z, rho, g_force, physics.get_gravity(alt), F_x, F_y, F_z, physics.get_f_net_mag(F_x, F_y, F_z+g_force)]
        #update variables recursively, I don't know if the order is really correct
        t += dt
        V_x += physics.get_dV(drymass, physics.get_force_comp(C_d_lat, A_lat, Wind_x-V_x, rho), dt)
        V_y += physics.get_dV(drymass, physics.get_force_comp(C_d_lat, A_lat, Wind_y-V_y, rho), dt)
        V_z += physics.get_dV(drymass, physics.get_z_net(C_d_z, A_z, V_z, rho, drymass, alt), dt)
        x += physics.get_dP(V_x, dt)
        y += physics.get_dP(V_y, dt)
        alt += physics.get_dP(V_z, dt)
    global wind_global 
    wind_global = Wind_vectors

    if debug:
        status_update("descent_sim completed", newline=True, prefix=main_str)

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
    process.debug = status_check
    drymass = properties.drymass
    C_d_z = properties.parachute_Cd
    A_z = properties.parachute_area
    alt_initial = properties.apogee
    C_d_lat, A_lat = properties.cd_lateral(
        properties.diameter,
        properties.length,
        properties.nose_length,
        properties.tube_length,
        properties.fin_area,
    )
    print()
    status_update(
        f"Starting Monte Carlo sim of {trials} trials with timestep of {dt} seconds. "
        f'This will take about {simsettings.timeinit*trials} minutes.',
        newline=True,
    )
    print()
    global output_dir_main
    global output_dir_sub
    global output_dir_summary
    global date_seed_str
    global trial_no
    initial_remaining_seconds = simsettings.timeinit * 60 * trials
    main_str = (
        f"Trials completed: 0 of {trials} (0.00%). "
        f"About {initial_remaining_seconds / 60:.1f} minutes remaining"
    )
    formats.main_str = main_str
    status_update("Starting first trial", prefix=main_str)
    output_dir_main = Path(__file__).resolve().parent / "Simulations"
    output_dir_main.mkdir(parents=True, exist_ok=True)
    output_dir_summary = output_dir_main / f"Summary_(generated_on):_{datetime.now().replace(microsecond=0)}"
    output_dir_summary.mkdir(parents=True, exist_ok=True)
    process.output_dir_main = output_dir_main
    process.output_dir_summary = output_dir_summary
    analysis.Summary_Path = output_dir_summary / (
        f"Summary_Stats_(generated_on):_{datetime.now().replace(microsecond=0)}.csv"
    ).replace(" ", "_")
    elapsed_trial_seconds = 0.0
    atm_wind.rand_date_list() #set list of eligeable dates to choose from at program launch. 
    for trial_no in range(1, trials+1):
        trialstart = time.perf_counter()
        descent_sim(dt)
        date_seed_str = f"{atm_wind.rand_date_dict["rockpy_month"]}-{atm_wind.rand_date_dict["rockpy_day"]}-{atm_wind.rand_date_dict["year"]}_{atm_wind.rand_date_dict["ut_hour"]}:00_UTC"
        output_dir_sub = output_dir_main / f"Trial_{trial_no}:_{date_seed_str}"
        output_dir_sub.mkdir(parents=True, exist_ok=True)
        analysis.plot_descent(out_df, output_dir_sub, trial_no, date_seed_str)
        analysis.summary_stats(out_df)
        status_update("Writing output to CSV", prefix=main_str)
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
        formats.main_str = main_str
        status_update("Trial output saved", prefix=main_str)

    print()
    main_str = "All trials complete. Saving results..."
    formats.main_str = main_str
    status_update("Writing summary to CSV", prefix=main_str)
    analysis.summary_df.to_csv(analysis.Summary_Path, index=False)

    analysis.plot_scatter(touchdown=True)
    analysis.plot_scatter(touchdown=False)

    status_update("Writing about.txt", prefix=main_str)
    analysis.write_about(trials, dt)

    print()
    main_str = ""
    formats.main_str = main_str
    if debug:
        status_update("monte_carlo completed", newline=True, prefix=main_str)

def main(trials, dt):
    print()
    monte_carlo(trials, dt)
    auto_commit() #auto commit so we don't lose big sims
    #change this comment to force manual commit. Manual commit on 12/8/2026
    status_update("Simulation complete!", newline=True, prefix=main_str)

    if debug:
        status_update("main completed", newline=True, prefix=main_str)

if __name__ == "__main__":
    main()