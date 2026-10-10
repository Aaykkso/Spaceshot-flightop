import math
import sys

#everything in metric units for now

R = 8.314
#ideal gas constant
global_altitude = 0
#global variable for altitude
global_run_again = "N"
#Y/N string if the user wants to run program again
earth_radius = 6356750
#earth radius in m, used for 1st function
alt_inc_upper = [11, 20, 32, 47, 51, 71, 84.852, 0] #0 fixes underflow error
#read abbreviated 1976 US Standard Atmosphere (appendix A)
lapse_list = [-6.5, 0, 1, 2.8, 0, -2.8, -2]
#slopes basically
standard_temp_list = [288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65]
#in K

#get_Temp_Press has 3 different equations for 3 different tiers of atmosphere. Realistically, there should be a fourth for altitudes closer to 100km. 
def convert_Geomet_Geopot(alt): #this is really weird but read up on the difference between geometric and geopotential altitude
    Geopotential = (alt*earth_radius)/(alt+earth_radius)
    return Geopotential

def get_Molar_Mass(alt): #piecewise linear model for molar mass of atmospheric air. See 1976 US Standard Atmosphere page 28
    if alt < 86000:
        molar_mass = 28.97 + ((28.95-28.97)*(alt)) #under 86km, difference in air composition is near negligeable
    elif alt >= 86000:
        molar_mass = 28.95 + ((26.21-28.95)*(alt-86000))
    return molar_mass

def get_Temp(alt):
    Geopot = convert_Geomet_Geopot(alt)
    for val in alt_inc_upper:
        index = alt_inc_upper.index(val)
        if index == 7:
            break #Makes sure the for loop doesn't read the last 0
        if (Geopot < (val*1000)) and (Geopot >= (alt_inc_upper[index-1])*1000):
            temp = standard_temp_list[index] + (((lapse_list[index])*(Geopot-(1000*(alt_inc_upper[index-1]))))/1000)
    return temp

def get_Press(alt):
    t = get_Temp(alt)
    if alt > 25000: #Upper stratosphere
        press = 2.488*((t/(216.6))**-11.388)
    elif (alt <= 25000) and (alt > 11000): #Lower stratosphere
        press = 22.65*((math.e)**(1.73-0.000157*alt))
    elif alt <= 11000: #Troposphere
        press = 101.29*((t/288.08)**5.256)
    return t, press #pressure in kPa

def get_Density(alt):
    rho = ((get_Press(alt))*(get_Molar_Mass(alt)))/(R*(get_Temp(alt))) #density of air in kg/(m^3)
    return rho

def get_Gravity(alt):
    g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
    return g

def get_Terminal_Velocity(m, alt, a, Cd):    
    Terminal_Velocity = math.sqrt(float((2*m*(get_Gravity(alt)))/((get_Density(alt))*a*Cd))) #terminal velocity, m/s. 
    return Terminal_Velocity

def main():
    print()
    print("Please select one or more of the following calculations:")
    print()
    print("1 - Temperature")
    print("2 - Pressure")
    print("3 - Density")
    print("4 - Gravity")
    print("5 - Terminal Velocity")
    print()
    selection = input("Enter your choice(s) by numbered index as comma-separated values: ").replace(" ", "").split(",")
    print()
    global_altitude = float(input("Enter altitude in m: "))
    print()
    for index in selection:
        if index == "1":
            print(f"The temperature at {global_altitude}m above sea level is {get_Temp(global_altitude):.4f}K")
        elif index == "2":
            print(f"The air pressure at {global_altitude}m above sea level is {get_Press(global_altitude):.4f}kPa")
        elif index == "3":
            print(f"The air density at {global_altitude}m above sea level is {get_Density(global_altitude):.4f}kg/(m^3)")
        elif index == "4":
            print(f"The gravitational acceleration at {global_altitude}m above sea level is {get_Gravity(global_altitude):.4f}m/(s^2)")
        elif index == "5":
            if len(selection) > 1:
                print()
            print("Terminal velocity requires some additional data...")
            m = float(input("Enter mass of rocket in kg: "))
            a = (float(input("Enter cross-sectional area of rocket in cm^2: ")))/10000 #Converts cm^2 to m^2
            Cd = float(input("Enter drag coefficient of rocket: "))
            print()
            print(f"The terminal velocity of your rocket is {get_Terminal_Velocity(m, global_altitude, a, Cd):.4f}m/s")
        else: 
            print("One of your selection inputs was invalid. Try again and enter only an integer 1-5")
    print()
    answer = input("End of calculations. Would you like to run this program again? (Y/N): ")
    return answer.strip().upper() in {"Y", "YES"}

#Call main and loop as many times as the user wants
while main():
    pass
print("Closing program.")
sys.exit()