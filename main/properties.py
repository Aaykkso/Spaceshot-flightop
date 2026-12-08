"""Store all the physical properties of the rocket or dart here"""

import numpy as np

drymass = 6.12
parachute_area = 0.292
parachute_Cd = 0.97

IN = 0.0254
Cd_nose = 0.9
Cd_fins = 1.2

diameter = 1.625
length = 48.16
nose_length = 16
tube_length = 32.16
fin_area = 4.8

apogee = 123505.57
depalt = 24384
depdelay = 0.5

elev = 1402
lat = 32.9861293888
long = -106.97166278


def cd_lateral(diameter, length, nose_length, tube_length, fin_area):
    D = diameter * IN
    L_nose = nose_length * IN
    L_tube = tube_length * IN
    A_fin = fin_area * IN**2

    A_tube = L_tube * D
    LD = tube_length / diameter
    kappa = np.interp(LD, [1, 2, 5, 10, 20, 40, 100], [0.63, 0.68, 0.74, 0.82, 0.91, 0.98, 1])

    Cd_tube = 1.2 * kappa
    A_nose = (2/3) * L_nose * D
    A_fins = 2 * A_fin
    A_lat = A_tube + A_nose + A_fins
    CdA = Cd_tube * A_tube + Cd_nose * A_nose + Cd_fins * A_fins

    return CdA / A_lat, A_lat


def deploy_parachute(Cd_i, A_i, Cd_f, A_f, t, delay=depdelay):
    """Return drag coefficient, area, and deployment status."""
    complete = False
    started = True
    if t < delay and t >= 0:
        prod_i = Cd_i * A_i
        ratio_i = Cd_i / A_i
        prod_f = Cd_f * A_f
        ratio_f = Cd_f / A_f
        prod_m = prod_i * ((prod_f / prod_i) ** (t / delay))
        ratio_m = ratio_i + (ratio_f / ratio_i) * t
        Cd_m = prod_m * ratio_m
        A_m = prod_m / ratio_m
    elif t >= delay:
        Cd_m = Cd_f
        A_m = A_f
        complete = True
    else:
        Cd_m = Cd_i
        A_m = A_i
        started = False
    return Cd_m, A_m, started, complete



