"""Store settings for simulation that aren't timestep or number of trials here."""

class steps:
    rp_env = 1 #rocketpy environment interval in m
    hwm = 0.001 #hwm wind measurement interval in km
    ussa = 1 #ussa atmospheric measurement step in m

class lookup:
    altmax = 150000 #maximum altitude lookup in m

class randdate:
    is_today = False
    year_lower = 2016
    year_upper = 2026
    day_lower = 91 #April 1
    day_upper = 121 #May 1
    hour_lower = 8 #8AM MST
    hour_upper = 20 #8PM MST

class misc:
    timeinit = 1 #initial estimate of how long one sim takes in minutes
    hour_inc = 4 #inverse of increment of hour sampling. E.g. 4 = every 15 min, 3 = every 20 min. Must be int.
    toggle_wind_bool = True #turn wind on or off
    uwyo_retry_lim = 10