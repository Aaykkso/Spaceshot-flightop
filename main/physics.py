"""Physics functions stored here"""

import math

class g:
    def get_Gravity(alt): #this formula a lil sus
        """Return gravitational acceleration at altitude ``alt`` in meters."""
        g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
        return g

class gforce:
    def get_g_force(drymass, alt):
        """Return the signed gravitational force on the vehicle at altitude ``alt``."""
        F_g = -g.get_Gravity(alt)*drymass
        return F_g

class comp:
    def get_force_comp(C_d, A, vector, rho): #gets component force of air resistance. The vector must be RELATIVE velocity. 
        """Return the drag-force magnitude for one velocity component."""
        F = 0.5*rho*C_d*A*(vector*(abs(vector)))
        return F

class phys:
    def get_z_net(C_d, A, vector, rho, drymass, alt):
        """Combine vertical drag and gravity to get the net vertical force."""
        F_z_net = comp.get_force_comp(C_d, A, -vector, rho) + gforce.get_g_force(drymass, alt) #get_force_comp must have -vector since the z-wind is the opposite direction relative to rocket velocity.  
        return F_z_net

    def get_f_net_mag(F_x, F_y, F_z):
        """Return the magnitude of the resultant force from its three components."""
        F_net = math.sqrt((F_x**2)+(F_y**2)+(F_z**2)) 
        return F_net

    def get_dV(drymass, F_vector, dt): #gets change in velocity
        """Return the velocity change from force ``F_vector`` over timestep ``dt``."""
        dV = (F_vector/drymass)*dt
        return dV

    def get_dP(V, dt): #gets change in position
        """Return the position change at velocity ``V`` over timestep ``dt``."""
        dP = V*dt
        return dP