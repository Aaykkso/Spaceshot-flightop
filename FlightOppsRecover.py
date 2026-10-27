import inspect
import math
import matplotlib.pyplot as plt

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
    if gas not in gas_name_list:
        raise ValueError(f"Unknown gas '{gas}'. Supported gases are: {', '.join(gas_name_list)}")
    if alt < 0:
        raise ValueError("Altitude cannot be negative.")
    index = gas_name_list.index(gas)
    num_dens_base = num_dens_base_list[index]
    num_dens = num_dens_base * (temp86 / get_Temp(alt))
    return num_dens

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

func_dict = {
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
            print("One of your selection inputs was invalid. Try again and enter only an integer 1-5")
    print()
    answer = input("End of calculations. Would you like to run this program again? (Y/N): ")
    return answer.strip().upper() in {"Y", "YES"}


#Call main and loop as many times as the user wants
while main():
    pass
print("Closing program.")
sys.exit()


plot(
    range(0, 110000, 500),
    get_Density,
)
