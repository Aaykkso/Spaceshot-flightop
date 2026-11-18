import math
import sys
import scipy
import inspect
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ussa1976
from scipy.integrate import quad

#everything in metric units for now

R = 8.31432
#ideal gas constant
big_R = 8314.32
#other ideal gas constant
g_sea = 9.80665
#gravity at sea level, m/s^2
molar_sea = 28.9644
#molar mass at sea level
global_altitude = 0
#global variable for altitude
global_run_again = "N"
#Y/N string if the user wants to run program again
earth_radius = 6356750
#earth radius in m, used for 1st function
alt_inc_upper = [11, 20, 32, 47, 51, 71, 84.852, 0] #0 fixes underflow error
#read abbreviated 1976 US Standard Atmosphere (appendix A)
#max altitude from RAS Aero sim is 123.5km
lapse_list = [-6.5, 0, 1, 2.8, 0, -2.8, -2]
#slopes for temperature basically
standard_temp_list = [288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65]
#in K
standard_press_list = [101325, 22632.06, 5474.89, 868.02, 110.91, 66.94, 3.96]
#in Pa (not kPA)
molar_ratio = [1.000000, 0.999996, 0.999989, 0.999971, 0.999941, 0.999909, 0.999870, 0.999829, 0.999786, 0.999741, 0.999694, 0.999641, 0.999579]
#see table 8 in US Standard 1976
molar_ratio_alt_list = list(range(80000, 86500, 500))
#discrete altitude list
gas_name_list = ["N2", "O", "O2", "Ar", "He"]
#name of constituent gasses at 86km
num_dens_base_list = [(1.129794*(10**20)), (8.6*(10**16)), (3.030898*(10**19)), (1.351400*(10**18)), (7.5817*(10**10))]
#per cubic meter
temp86 = 186.8673
#temp at 86km, kelvin
avogadro = 6.02214076 * (10**23) 
#Avogadro number
CSV_path = "ussa_output.CSV"

M_i_dict = {
    "N2": 28.0134,
    "O": 15.9994,
    "O2": 31.9988,
    "Ar": 39.948,
    "He": 4.0026
}


alpha_dict = {
    "N2": 0.00,
    "O": 0.00,
    "O2": 0.00,
    "Ar": 0.00,
    "He": -0.40
}

a_i_dict = {
    "O": 6.986 * (10**20),
    "O2": 4.863 * (10**20),
    "Ar": 4.487 * (10**20),
    "He": 1.700 * (10**21)
}

b_i_dict = {
    "N2": 0.750,
    "O": 0.750,
    "O2": 0.750,
    "Ar": 0.870,
    "He": 0.691
}


flux_coeffs_dict = {
    "O": {
        "Q": -5.809644 * (10**-4),
        "q": -3.416248 * (10**-3),  # Діє тільки для 86 <= Z <= 97 км (при Z > 97 q = 0)
        "U": 56.90311,
        "u": 97.0,
        "W": 2.706240 * (10**-5),
        "w": 5.008765 * (10**-4)
    },
    "O2": {
        "Q": 1.366212 * (10**-4),
        "q": 0,
        "U": 86.000,
        "u": 0,
        "W": 8.333333 * (10**-5),
        "w": 0
    },
    "Ar": {
        "Q": 9.434079 * (10**-5),
        "q": 0,
        "U": 86.000,
        "u": 0,
        "W": 8.333333 * (10**-5),
        "w": 0
    },
    "He": {
        "Q": -2.457369 * (10**-4),
        "q": 0,
        "U": 86.000,
        "u": 0,
        "W": 6.666667 * (10**-4),
        "w": 0
    }
}

#get_Temp_Press has 3 different equations for 3 different tiers of atmosphere. Realistically, there should be a fourth for altitudes closer to 100km. 
def convert_Geomet_Geopot(alt): #this is really weird but read up on the difference between geometric and geopotential altitude
    Geopotential = (alt*earth_radius)/(alt+earth_radius)
    return Geopotential

def get_Eddie_Diff(alt):
    K7 = 1.2*(10**2)
    if (alt >= 86000) and (alt < 95000):
        K = K7
    elif (alt >= 95000) and (alt < 115000):
        alt = alt/1000
        K = K7*math.exp(1-((400)/(400-((alt-95)**2))))
    elif alt >= 115000:
        K = 0
    return K

def get_Num_Dens(gas, alt):
    index = gas_name_list.index(gas)
    num_dens_base = num_dens_base_list[index]
    num_dens = num_dens_base*(temp86/get_Temp(alt))*math.exp() #add integral

def get_Molar_Mass(alt): #piecewise linear model for molar mass of atmospheric air. See 1976 US Standard Atmosphere page 28 (this needs some work).
    if alt < 80000: #GEOMETRIC altitude!!!
        molar_mass = molar_sea
    elif (alt >= 80000) and (alt <86000): #this still needs some work and I also need to put it in desmos. 
        index_lower = molar_ratio_alt_list.index(alt-(alt%500)) 
        molar_mass = (molar_ratio[index_lower] + (((molar_ratio[(index_lower)+1]-molar_ratio[index_lower])/500)*(alt%500)))*molar_sea #linear equations to interpolate between values on table 8.
    elif alt >= 86000:
        print("AAARRRGHH we need to do stuff above 86km") #yes
        molar_mass = "Error: needs fixing above 86km"
    return molar_mass

def get_Temp(alt):
    Geopot = convert_Geomet_Geopot(alt)
    if alt < 86000:
        for val in alt_inc_upper:
            index = alt_inc_upper.index(val)
            if index == 7:
                break #Makes sure the for loop doesn't read the last 0
            if (Geopot < (val*1000)) and (Geopot >= (alt_inc_upper[index-1])*1000):
                temp = standard_temp_list[index] + (((lapse_list[index])*(Geopot-(1000*(alt_inc_upper[index-1]))))/1000)
    elif alt >= 86000 and alt < 91000:
        temp = 186.8673
    elif (alt >= 91000) and (alt < 110000):
        Tc = 263.1905
        A = -76.3232
        alpha = -19.9429
        Z = 91000
        temp = Tc + A*(math.sqrt(1-((((alt-Z)/1000)/alpha)**2)))
    return temp


def get_Press(alt): #see appendix A of abbreviated document and desmos graph. 
    Geopot = convert_Geomet_Geopot(alt)
    for val in alt_inc_upper:
            index = alt_inc_upper.index(val)
            if index == 7:
                break #Makes sure the for loop doesn't read the last 0
            if (Geopot < (val*1000)) and (Geopot >= (alt_inc_upper[index-1])*1000):
                if lapse_list[index] != 0:
                    press = ((standard_press_list[index])*((get_Temp(alt))/(standard_temp_list[index]))**((-1*g_sea*molar_sea)/(R*lapse_list[index]))/1000)
                else:
                    press = ((standard_press_list[index])*math.exp((-1*g_sea*molar_sea*(Geopot-(1000*(alt_inc_upper[index-1]))))/(big_R*standard_temp_list[index]))/1000)
    return press #in kPa

def get_Density(alt):
    rho = ((get_Press(alt))*(get_Molar_Mass(alt)))/(R*(get_Temp(alt))) #density of air in kg/(m^3)
    return rho

def get_Gravity(alt):
    g = ((6.674*(10**-11))*(5.972*(10**24))/(((6.371*(10**6))+alt)**2))
    return g

def get_Terminal_Velocity(m, alt, a, Cd):    
    Terminal_Velocity = math.sqrt(float((2*m*(get_Gravity(alt)))/((get_Density(alt))*a*Cd))) #terminal velocity, m/s. 
    return Terminal_Velocity


#Equation number 8
def get_Molecular_Diff(gas, alt):
    
    if gas not in a_i_dict or gas not in b_i_dict:
        return 0.0
        
    
    T = get_Temp(alt)
    press_Pa = get_Press(alt) * 1000.0 
    
    sum_ni = (press_Pa * avogadro) / (R * T)

    a_i = a_i_dict[gas]
    b_i = b_i_dict[gas]
    
    #  D_i = (a_i * T^b_i) / sum(n_i)
    if sum_ni > 0:
        D_i = (a_i * (T ** b_i)) / sum_ni
    else:
        D_i = 0.0
        
    return D_i

#Equation 20
def get_Mean_Molecular_Weight(alt):
    total_numerator = 0
    total_denominator = 0
    
    for gas in gas_name_list:
        n_i = get_Num_Dens(gas, alt) 
        M_i = M_i_dict[gas]         
        
        total_numerator += n_i * M_i
        total_denominator += n_i
        
    mean_molar_mass = total_numerator / total_denominator
    return mean_molar_mass


#Equation 36
def get_f_Z(gas, alt, current_M):
    g = get_Gravity(alt)
    T = get_Temp(alt)
    K = get_Eddie_Diff(alt)
    D_i = get_Molecular_Diff(gas, alt)
    
    M_i = M_i_dict[gas]
    alpha_i = alpha_dict[gas]
    
    dT_dZ = 0.0  # Градієнт температури (нульовий на ділянці з постійною температурою)
    
    if (D_i + K) == 0 or D_i == 0:
        return 0.0
        
    term = (g / (R * T)) * (D_i / (D_i + K)) * (M_i + (current_M * K / D_i) + alpha_i * (R / g) * dT_dZ)
    return term


#Equation 35
def get_Num_Density(gas, alt):
    if alt <= 86000:
        index = gas_name_list.index(gas)
        return num_dens_base_list[index]
    
func_dict = { #needs work, see function below
    "Geopotential Altitude": convert_Geomet_Geopot,
    "Eddie Diff": get_Eddie_Diff,
    "Number Density": get_Num_Dens,
    "Molar Mass": get_Molar_Mass,
    "Temperature": get_Temp,
    "Pressure": get_Press,
    "Density": get_Density,
    "Gravity": get_Gravity,
    "Terminal Velocity": get_Terminal_Velocity,
}

#this is supposed to be a function that makes plots using matplotlib, but it doesn't really work :(
def plot(x_values, y_function, *, xlabel=None, ylabel=None, title=None): 
    parameters = inspect.signature(y_function).parameters.values()
    x_parameter = next(
        (
            parameter.name
            for parameter in parameters
            if parameter.kind
            in (inspect.Parameter.POSITIONAL_ONLY, inspect.Parameter.POSITIONAL_OR_KEYWORD)
        ),
        None,
    )
    if x_parameter is None:
        raise ValueError("The plotted function must accept an x-value parameter.")

    x_label = {"alt": "Altitude"}.get(
        x_parameter.lower(), x_parameter.replace("_", " ").title()
    )
    y_label = next(
        (name for name, function in func_dict.items() if function is y_function),
        getattr(y_function, "__name__", type(y_function).__name__)
        .removeprefix("get_")
        .replace("_", " ")
        .title(),
    )
    xlabel = xlabel or x_label
    ylabel = ylabel or y_label
    title = title or f"{ylabel} vs. {xlabel}"

    y_values = [y_function(x) for x in x_values]

    fig, ax = plt.subplots()
    ax.plot(x_values, y_values)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.grid(True)
    fig.savefig("temperature_vs_altitude.png", dpi=150)

def test_ussa(low, high, step):
    z = np.arange(low, (high+1), step)
    ussa1976.compute(z).to_dataframe().to_csv(CSV_path)

def main():
    print()
    print("Please select one or more of the following calculations:")
    print()
    print("1 - Temperature")
    print("2 - Pressure")
    print("3 - Density")
    print("4 - Gravity")
    print("5 - Molar Mass of Air")
    print("6 - Terminal Velocity")
    print()
    selection = input("Enter your choice(s) by numbered index as comma-separated values: ").replace(" ", "").split(",")
    print()
    global_altitude = float(input("Enter altitude in m: "))
    print()
    for index in selection: #this needs fixing
        if index == "1":
            print(f"The temperature at {global_altitude}m above sea level is {get_Temp(global_altitude):.4f}K")
        elif index == "2":
            print(f"The air pressure at {global_altitude}m above sea level is {get_Press(global_altitude):.4f}kPa")
        elif index == "3":
            print(f"The air density at {global_altitude}m above sea level is {get_Density(global_altitude):.4f}kg/(m^3)")
        elif index == "4":
            print(f"The gravitational acceleration at {global_altitude}m above sea level is {get_Gravity(global_altitude):.4f}m/(s^2)")
        elif index == "5":
            print(f"The molar mass of air at {global_altitude}m above sea level is {get_Molar_Mass(global_altitude):.4f}g/mol")
        elif index == "6":
            if len(selection) > 1:
                print()
            print("Terminal velocity requires some additional data...")
            m = float(input("Enter mass of rocket in kg: "))
            a = (float(input("Enter cross-sectional area of rocket in cm^2: ")))/10000 #Converts cm^2 to m^2
            Cd = float(input("Enter drag coefficient of rocket: "))
            print()
            print(f"The terminal velocity of your rocket is {get_Terminal_Velocity(m, global_altitude, a, Cd):.4f}m/s")
        else: 
            print("One of your selection inputs was invalid. Try again and enter only an integer 1-6")
            print(f"You entered: {selection}")
    print()
    #print("USSA 1976 Library Calculations:")
    #test_ussa(0, 120000, 100)
    print()
    answer = input("End of calculations. Would you like to run this program again? (Y/N): ")
    return answer.strip().upper() in {"Y", "YES"}

#Call main and loop as many times as the user wants
while main():
    pass
print("Closing program.")
sys.exit()