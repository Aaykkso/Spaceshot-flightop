"""
Store all the physical properties of the rocket or dart here. 
"""

class dart:   
    drymass = 6.12 #dry mass of dart in kg

    parachute_area = 0.292 #m^2
    parachute_Cd = 0.97 #drag coefficient of parachute

    IN = 0.0254 #sanuthi wrote this I don't know exactly what it means
    Cd_nose = 0.9
    Cd_fins = 1.2

    diameter = 1.625 #units?
    length = 48.16
    nose_length = 16
    tube_length = 32.16
    fin_area = 4.8

class flight:
    apogee = 123505.57 #RAS Aero apogee in m

class spaceport:
    elev = 1402 #elevation of spaceport america, in m
    lat = 32.9861293888 #lattitude of spaceport america
    long = -106.97166278 #longtitude of spaceport america



