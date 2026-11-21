"""
Store settings for simulation that aren't timestep or number of trials here.
"""
class steps:
    hwm = 0.01 #hwm wind measurement interval in km
    ussa = 1 #ussa atmospheric measurement step in m

class lookup:
    altmax = 150000 #maximum altitude lookup in m