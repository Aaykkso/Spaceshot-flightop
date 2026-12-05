"""Store atmosphere and wind environment functions here"""

"""Custom modules"""
import main.formats as formats
import main.process as process
import main.simsettings as simsettings
from main.process import savework
from main.properties import spaceport
from main.simsettings import steps, lookup, randdate, misc
from main.process import terminal

"""Public libraries"""
import random as rdm
import sys
import numpy as np
import pandas as pd
import ussa1976
from requests.exceptions import RequestException
from rocketpy import Environment
from pyhwm2014 import HWM14
import datetime
from datetime import datetime, timedelta
from scipy.interpolate import interp1d

today = datetime.now()

class atm:
    max_alt_lookup = lookup.altmax
    _z_lookup = np.arange(0, (max_alt_lookup+steps.ussa), steps.ussa) #Precompute density values so each simulation step can use interpolation.
    _ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
    _rho_interp = interp1d(_ussa_lookup_df['z'], _ussa_lookup_df['rho'], kind='linear', fill_value="extrapolate")

    def get_Density(alt):
        """Returns air density at a given altitude using the pre-computed interpolator."""
        rho = float(atm._rho_interp(alt))
        return rho

class wind:
    Wind_vectors = pd.DataFrame()
    rand_date_dict = {}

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

    def rand_wind_date(): #gets a random date unless user specifies ranges with day_lower and day_upper
        terminal.status_update("Selecting random simulation date", prefix=formats.main_str)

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

        day_offset, ut_hour = wind.select_utc_sounding_time(hour_init)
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

        if terminal.debug:
            terminal.status_update("rand_wind_date completed", newline=True, prefix=formats.main_str)

    def set_wind_env(dt=None):
        terminal.status_update("Setting wind environments", prefix=formats.main_str)

        global hwm
        global max_alt_uwyo 

        def u_wyo(): #I know func inside func is chud but ill fix it later. 
            terminal.status_update("Setting RocketPy U Wyoming wind environment (lower)", prefix=formats.main_str)

            global env
            env = Environment(
                latitude=spaceport.lat,
                longitude=spaceport.long,
                elevation=spaceport.elev,
                date=(rand_date_dict["year"], rand_date_dict["rockpy_month"], rand_date_dict["rockpy_day"], rand_date_dict["ut_hour"]) #timezone is UTC by default
            )

            terminal.status_update("Scraping U Wyoming sounding database", prefix=formats.main_str)
            env.set_atmospheric_model( #real University of Wyoming measured metereological data. Model only reached 32976m altitude. 
                type="wyoming_sounding",
                file=f"https://weather.uwyo.edu/wsgi/sounding?datetime={rand_date_dict["year"]}-{rand_date_dict["rockpy_month"]}-{rand_date_dict["rockpy_day"]}%20{rand_date_dict["ut_hour"]}:00:00&id=72365" 
                #For some reason, I couldn't access U Wyoming sounding over Purdue network, so I installed a VPN (I recommend Proton VPN since it's free and gets the job done). 
            )

        retry = 0 #retry counter for how many times the wind builder attempts to load a new radiosonde. 
        while retry < misc.uwyo_retry_lim: #try setting the environment. If a sounding for a particular date isn't available, try again until it works.
            try:  
                wind.rand_wind_date()
                u_wyo()
                retry = 0
                break
            except (ImportError, RequestException):
                retry += 1
                if retry >= misc.uwyo_retry_lim:
                    import main.analysis as analysis #import statement goes here to avoid circular import
                    from main.analysis import wmean, summary, plots
                    print()
                    print(f"Attempted to load a radiosonde {misc.uwyo_retry_lim} times and failed.")
                    print("Please inspect the network connection and radiosonde database.")
                    print("Analyzing and saving existing progress...")
                    analysis.summary_df.to_csv(analysis.Summary_Path, index=False) #if an import error persists, save existing work. 
                    if not analysis.summary_df.empty:
                        plots.plot_scatter()
                    summary.write_about(dt=dt, run_error=True)
                    savework.auto_commit()
                    print("Closing program...")
                    sys.exit()
                else:
                    continue

        max_alt_uwyo = round(env._max_expected_height)

        terminal.status_update("Setting NASA High Wind Model 2014 wind environment (upper)", prefix=formats.main_str)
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
        (lookup.altmax/1000) + steps.hwm,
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

        if terminal.debug:
            terminal.status_update("set_wind_env completed", newline=True, prefix=formats.main_str)

    def build_wind_vector(dt=None):
        """Builds horizontal wind components from rocketpy and U Wyoming measurements"""

        terminal.status_update("Building wind vectors", prefix=formats.main_str)

        wind.set_wind_env(dt=dt)
        minalt = spaceport.elev
        maxalt = max_alt_uwyo
        df = pd.DataFrame({"Altitude (m)": atm._z_lookup})
        df["V_x (m/s)"] = np.nan
        df["V_y (m/s)"] = np.nan

        altarray_rp = np.arange(minalt, maxalt + 1, steps.rp_env)

        df.loc[altarray_rp, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
            env.wind_velocity_x(altarray_rp),
            env.wind_velocity_y(altarray_rp)
        ))
        
        altarray_hwm = np.arange(maxalt + 1, atm.max_alt_lookup + 1, (steps.hwm*1000)) #hwm works in km

        df.loc[altarray_hwm, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
            hwmV_x(altarray_hwm),
            hwmV_y(altarray_hwm)
        ))

        if terminal.debug:
            terminal.status_update("build_wind_vector completed", newline=True, prefix=formats.main_str)

        return df
