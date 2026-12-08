"""Physics functions stored here"""

import math


def get_gravity(alt):
    return (6.674 * (10**-11)) * (5.972 * (10**24)) / (((6.371 * (10**6)) + alt)**2)


def get_g_force(drymass, alt):
    return -get_gravity(alt) * drymass


def get_force_comp(C_d, A, vector, rho):
    return 0.5 * rho * C_d * A * (vector * abs(vector))


def get_z_net(C_d, A, vector, rho, drymass, alt):
    return get_force_comp(C_d, A, -vector, rho) + get_g_force(drymass, alt)


def get_f_net_mag(F_x, F_y, F_z):
    return math.sqrt((F_x**2) + (F_y**2) + (F_z**2))


def get_dV(drymass, F_vector, dt):
    return (F_vector / drymass) * dt


def get_dP(V, dt):
    return V * dt