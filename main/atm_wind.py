"""Store atmosphere and wind environment functions."""

import datetime
import random as rdm
import sys
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import ussa1976
from pyhwm2014 import HWM14
from requests.exceptions import RequestException
from rocketpy import Environment
from scipy.interpolate import interp1d

import main.formats as formats
import main.process as process
import main.simsettings as simsettings
from main.properties import elev as spaceport_elev
from main.properties import lat as spaceport_lat
from main.properties import long as spaceport_long

today = datetime.now()

max_alt_lookup = simsettings.altmax
_z_lookup = np.arange(0, max_alt_lookup + simsettings.ussa, simsettings.ussa)
_ussa_lookup_df = ussa1976.compute(_z_lookup).to_dataframe().reset_index()
_rho_interp = interp1d(
    _ussa_lookup_df["z"],
    _ussa_lookup_df["rho"],
    kind="linear",
    fill_value="extrapolate",
)

Wind_vectors = pd.DataFrame()
rand_date_dict = {}


def get_density(alt):
    return float(_rho_interp(alt))


def select_utc_sounding_time(mst_hour: float) -> tuple[int, int]:
    ut = mst_hour + 7
    remainder = ut % 12
    selected = (ut - remainder) + 12 if remainder > 6 else (ut - remainder)
    selected_utc = int(round(selected))
    return divmod(selected_utc, 24)


def rand_date_list():
    """Sets list of all possible dates based on ranges in simsettings.py"""
    global date_df
    year_list = np.arange(simsettings.year_lower, simsettings.year_upper + 1)
    day_list = np.arange(simsettings.day_lower, simsettings.day_upper + 1)
    hour_list = np.arange(
        simsettings.hour_lower,
        simsettings.hour_upper + (1 / simsettings.hour_inc),
        1 / simsettings.hour_inc,
    )
    for hour in hour_list: #make the hour portion of date_df represent the hour that gets selected from select_utc_sounding_time()
        index = np.where(hour_list == hour)[0]
        hour_list[index] = select_utc_sounding_time(hour)[1] #select_utc_sounding_time returns a tuple

    date_df = pd.DataFrame(
        (
            (year, day, hour)
            for year in year_list
            for day in day_list
            for hour in hour_list
        ),
        columns=("year", "day", "hour"),
    )
    date_df = date_df.loc[
        ~(
            (date_df["year"] == today.year)
            & (date_df["day"] >= today.timetuple().tm_yday)
        )
    ].reset_index(drop=True)

    date_df = date_df.drop_duplicates()


def rand_wind_date_new():
    global date_df
    global rand_date_dict
    global dates_exhausted

    dates_exhausted = False
    if simsettings.is_today:
        year = today.year
        hwm_day = today.timetuple().tm_yday
        hour_init = today.hour + round(today.minute / 4) / 15
    else:
        if date_df.empty:
            dates_exhausted = True
            raise RuntimeError(
                "Eligible dates for random selection have been exhausted.\n"
                "Please expand date range or reduce trial count."
            )
        irand = rdm.choice(date_df.index)
        selected_date = date_df.loc[irand]
        year = int(selected_date["year"])
        hwm_day = int(selected_date["day"])
        hour_init = float(selected_date["hour"])
        date_df = date_df.drop(index=irand) #remove date from eligiable list once selected

    day_offset, ut_hour = select_utc_sounding_time(hour_init)
    sounding_date = datetime(year, 1, 1) + timedelta(days=hwm_day - 1 + day_offset)
    year = sounding_date.year
    hwm_day = sounding_date.timetuple().tm_yday

    rand_date_dict = {
        "hwm_day": hwm_day,
        "year": year,
        "rockpy_day": sounding_date.day,
        "rockpy_month": sounding_date.month,
        "ut_hour": ut_hour,
    }


def rand_wind_date():
    process.status_update("Selecting random simulation date", prefix=formats.main_str)
    global rand_date_dict

    if not simsettings.is_today:
        year = rdm.randint(simsettings.year_lower, simsettings.year_upper)
        if year != today.year:
            hwm_day = rdm.randint(simsettings.day_lower, simsettings.day_upper)
        else:
            hwm_day = rdm.randint(
                simsettings.day_lower,
                min(today.timetuple().tm_yday, simsettings.day_upper) - 2,
            )
        hour_init = rdm.randint(
            simsettings.hour_lower * simsettings.hour_inc,
            simsettings.hour_upper * simsettings.hour_inc,
        ) / simsettings.hour_inc
    else:
        hwm_day = datetime.now().timetuple().tm_yday
        year = today.year
        hour_init = round(today.minute / 4) / 15

    day_offset, ut_hour = select_utc_sounding_time(hour_init)
    hwm_day += day_offset
    sounding_date = datetime(year, 1, 1) + timedelta(days=hwm_day - 1)
    year = sounding_date.year
    hwm_day = sounding_date.timetuple().tm_yday

    rand_date_dict = {
        "hwm_day": hwm_day,
        "year": year,
        "rockpy_day": sounding_date.day,
        "rockpy_month": sounding_date.month,
        "ut_hour": ut_hour,
    }

    if process.debug:
        process.status_update("rand_wind_date completed", newline=True, prefix=formats.main_str)


def set_wind_env(dt=None):
    process.status_update("Setting wind environments", prefix=formats.main_str)
    global env, max_alt_uwyo, hwm, hwmV_x, hwmV_y

    def u_wyo():
        global env
        process.status_update("Setting RocketPy U Wyoming wind environment (lower)", prefix=formats.main_str)
        env = Environment(
            latitude=spaceport_lat,
            longitude=spaceport_long,
            elevation=spaceport_elev,
            date=(
                rand_date_dict["year"],
                rand_date_dict["rockpy_month"],
                rand_date_dict["rockpy_day"],
                rand_date_dict["ut_hour"],
            ),
        )
        process.status_update("Scraping U Wyoming sounding database", prefix=formats.main_str)
        env.set_atmospheric_model(
            type="wyoming_sounding",
            file=(
                f"https://weather.uwyo.edu/wsgi/sounding?"
                f"datetime={rand_date_dict['year']}-{rand_date_dict['rockpy_month']}-"
                f"{rand_date_dict['rockpy_day']}%20{rand_date_dict['ut_hour']}:00:00&id=72365"
            ),
        )

    retry = 0
    while retry < simsettings.uwyo_retry_lim:
        try:
            rand_wind_date_new()
            u_wyo()
            retry = 0
            break
        except (ImportError, RequestException, RuntimeError):
            retry += 1
            if retry >= simsettings.uwyo_retry_lim:
                print()
                print(f"Attempted to load a radiosonde {simsettings.uwyo_retry_lim} times and failed.")
                print("Please inspect the network connection and radiosonde database.")
                process.quit_early()
            elif dates_exhausted:
                print()
                print("Eligeable dates for random selection have been exhausted.\nPlease expand date range or reduce trial count.")
                process.quit_early()

    max_alt_uwyo = round(env._max_expected_height)
    process.status_update("Setting NASA High Wind Model 2014 wind environment (upper)", prefix=formats.main_str)
    hwm = HWM14(
        altlim=[0, simsettings.altmax / 1000],
        altstp=simsettings.hwm,
        year=rand_date_dict["year"],
        day=rand_date_dict["hwm_day"],
        ut=rand_date_dict["ut_hour"],
        glat=spaceport_lat,
        glon=spaceport_long,
        ap=[-1, 10],
        option=1,
        verbose=False,
    )

    hwm_altitudes_km = np.arange(0, (simsettings.altmax / 1000) + simsettings.hwm, simsettings.hwm)
    hwm_altitudes_m = hwm_altitudes_km * 1000
    hwmV_x = interp1d(hwm_altitudes_m, hwm.Uwind, kind="linear", bounds_error=True)
    hwmV_y = interp1d(hwm_altitudes_m, hwm.Vwind, kind="linear", bounds_error=True)

    if process.debug:
        process.status_update("set_wind_env completed", newline=True, prefix=formats.main_str)


def build_wind_vector(dt=None):
    process.status_update("Building wind vectors", prefix=formats.main_str)
    set_wind_env(dt=dt)

    minalt = spaceport_elev
    maxalt = max_alt_uwyo
    df = pd.DataFrame({"Altitude (m)": _z_lookup})
    df["V_x (m/s)"] = np.nan
    df["V_y (m/s)"] = np.nan

    altarray_rp = np.arange(minalt, maxalt + 1, simsettings.rp_env)
    df.loc[altarray_rp, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
        env.wind_velocity_x(altarray_rp),
        env.wind_velocity_y(altarray_rp),
    ))

    altarray_hwm = np.arange(maxalt + 1, max_alt_lookup + 1, simsettings.hwm * 1000)
    df.loc[altarray_hwm, ["V_x (m/s)", "V_y (m/s)"]] = np.column_stack((
        hwmV_x(altarray_hwm),
        hwmV_y(altarray_hwm),
    ))

    if process.debug:
        process.status_update("build_wind_vector completed", newline=True, prefix=formats.main_str)
    return df
