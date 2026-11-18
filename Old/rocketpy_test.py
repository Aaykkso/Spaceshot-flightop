import numpy as np
import pandas as pd
import rocketpy
from rocketpy import Environment, Rocket, Flight, Parachute

env = Environment(
    latitude=32.9861293888,
    longitude=-106.97166278,
    date=(2026, 11, 16, 12)
)

env.set_atmospheric_model(
    type="wyoming_sounding",
    file="https://weather.uwyo.edu/wsgi/sounding?datetime=2026-11-16%2012:00:00&id=72365&src=BUFR&type=TEXT:LIST"
)

for alt in np.arange(2000, 10000, 100):
    print(env.wind_velocity_x(alt))
