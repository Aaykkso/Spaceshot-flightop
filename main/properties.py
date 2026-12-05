"""Store all the physical properties of the rocket or dart here"""

import numpy as np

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

    def Cd_lateral(diameter, length, nose_length, tube_length, fin_area):
        IN = dart.IN
        D = diameter * IN
        L_nose = nose_length * IN
        L_tube = tube_length * IN
        A_fin = fin_area * IN**2

        A_tube = L_tube * D
        LD = tube_length / diameter
        kappa = np.interp(LD, [1,2,5,10,20,40,100],[0.63,0.68,0.74,0.82,0.91,0.98,1]) #what is this?

        Cd_tube = 1.2 * kappa

        A_nose = (2/3) * L_nose * D
        Cd_nose = dart.Cd_nose

        A_fins = 2 * A_fin
        Cd_fins = dart.Cd_fins

        A_lat = A_tube + A_nose + A_fins
        CdA = Cd_tube *A_tube + Cd_nose * A_nose + Cd_fins *A_fins
        C_d_lat = CdA / A_lat

        return C_d_lat, A_lat

class flight:
    apogee = 123505.57 #RAS Aero apogee in m
    depalt = 24384 #alt for deployment event (m), aka 80k feet
    depdelay = 0.5 #parachute delay in s

class parachute:
    def deploy(Cd_i, A_i, Cd_f, A_f, t, delay=flight.depdelay): #As soon as I understand the context to the dart aerodynamic properties, I can set defaults to the parameters. 
        """
        Parameters
        t: time ellapsed since start of deployment event
        delay: how long it takes for the parachute to deploy
        Cd_i: initial drag coefficient (Cd of dart flying downwards)
        A_i: initial frontal area
        Cd_f: final drag coefficient (Cd of parachute)
        A_f: final area (area of parachute)
        """
        #I would like to use the Pflantz-Ludtke inflation model but papers on it are blocked behind paywalls
        complete = False #is deployment complete?
        started = True #has deployment started?
        if t < delay and t >= 0: #check if deployment event is actually happening
            prod_i = Cd_i*A_i #prod = product of drag coefficient and area
            ratio_i = Cd_i/A_i #ratio between drag coefficient and area. 
            prod_f = Cd_f*A_f
            ratio_f = Cd_f/A_f

            prod_m = prod_i*((prod_f/prod_i)**(t/delay)) #prod_m = intermediate product (the parachute is still inflating)
            ratio_m = ratio_i + (ratio_f/ratio_i)*t #interpolation of the drag-area ratio

            Cd_m = prod_m*ratio_m
            A_m = prod_m/ratio_m
        elif t >= delay:
            Cd_m = Cd_f
            A_m = A_f
            complete = True
        elif t < 0:
            Cd_m = Cd_i
            A_m = A_i
            started = False
        return Cd_m, A_m, started, complete
        
class spaceport:
    elev = 1402 #elevation of spaceport america, in m
    lat = 32.9861293888 #lattitude of spaceport america
    long = -106.97166278 #longtitude of spaceport america



