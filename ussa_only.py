"""
This is a clean script that only uses the USSA1976 library. 
For reference, I inspected the source code and the library gives outputs accurate to any desired precision of an altitude input. 
In other words, we control the altitude step. 
"""

import math
import sys
import scipy
import inspect
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ussa1976
from scipy.integrate import quad

Thrust_Curve_Path = "SuperLokiHeadBATES_thrust.csv"

def ussa_df(low, high, step): #geometric? altitude in meters
    z = np.arange(low, (high+1), step)
    ussa_df = ussa1976.compute(z).to_dataframe()

#still working on this