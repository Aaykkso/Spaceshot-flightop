import math

#everything in metric units for now

molarms = 28.97
#molar mass of atmospheric air
R = 8.314
#ideal gas constant

#get_Temp_Press has 3 different equations for 3 different tiers of atmosphere. Realistically, there should be a fourth for altitudes closer to 100km. 
def get_Temp_Press(alt):
    if alt > 25000: #Upper stratosphere
        t = (-131.21 + 0.00299*alt)+(273.15)
        press = 2.488*((t/(216.6))**-11.388)
    elif (alt <= 25000) and (alt > 11000): #Lower stratosphere
        t = -56.46 + 273.15
        press = 22.65*((math.e)**(1.73-0.000157*alt))
    elif alt <= 11000: #Troposphere
        t = 15.04 + 273.15 - (0.00649*alt)
        press = 101.29*((t/288.08)**5.256)
    return t, press #pressure in kPa

def get_Density(alt):
    rho = ((get_Temp_Press(alt)[1])*molarms)/(R*(get_Temp_Press(alt)[0])) #density of air in kg/(m^3)
    return rho

def get_Gravity(alt):
    g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
    return g

def get_Terminal_Velocity(m, alt, a, Cd):    
    Terminal_Velocity = math.sqrt(float((2*m*(get_Gravity(alt)))/((get_Density(alt))*a*Cd))) #terminal velocity, m/s. 
    return Terminal_Velocity

def run_Calcs():
    print()
    print("---Inputs---")
    print()
    m = float(input("Enter mass of rocket in kg: "))
    a = (float(input("Enter cross-sectional area of rocket in cm^2: ")))/10000 #Converts cm^2 to m^2
    Cd = float(input("Enter drag coefficient of rocket: "))
    alt = float(input("Enter altitude in m: "))
    print()
    print("---Preliminary Calculations---")
    print()
    print(f"The temperature at {alt}m above sea level is {get_Temp_Press(alt)[0]:.4f}K")
    print(f"The air pressure at {alt}m above sea level is {get_Temp_Press(alt)[1]:.4f}kPa")
    print(f"The air density at {alt}m above sea level is {get_Density(alt):.4f}kg/(m^3)")
    print(f"The gravitational acceleration at {alt}m above sea level is {get_Gravity(alt):.4f}m/(s^2)")
    print()
    print("---Final Calculations---")
    print()
    print(f"The terminal velocity of your rocket is {get_Terminal_Velocity(m, alt, a, Cd):.4f}m/s")
    print()
    print("End of calculations.")

run_Calcs()  