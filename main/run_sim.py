import main.main as main

"""
Run monte carlo sim here:

Trials = number of trials
dt = simulation timestep (in seconds)

all other settings can be found under simsettings.py with dart properties under properties.py
"""

main.main(
    trials = 150,
    dt = 0.1
)