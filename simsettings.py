"""
Store settings for simulation that aren't timestep or number of trials here.
"""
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
    hour = 12 #hour of the day of launch in mst, 0-24

class misc:
    timeinit = 1 #initial estimate of how long one sim takes in minutes