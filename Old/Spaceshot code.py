
import math
import bisect
from functools import lru_cache

# All calculations use metric units.

# Universal gas constant in J/(mol*K).
R = 8.31432

# Molar mass of air at sea level in kg/mol.
M0 = 0.0289644

# Gravitational acceleration at sea level in m/s^2.
G0 = 9.80665

# Effective radius of Earth in meters.
EARTH_RADIUS = 6356766.0

# Geopotential altitudes at the bases of atmospheric layers, in meters.
H_BASES = (
    0.0, 11000.0, 20000.0, 32000.0,
    47000.0, 51000.0, 71000.0
)

# Standard temperature at each layer base, in kelvin.
TEMP_BASES = (
    288.15, 216.65, 216.65, 228.65,
    270.65, 270.65, 214.65
)

# Standard pressure at each layer base, in pascals.
PRESS_BASES_PA = (
    101325.0, 22632.06, 5474.889,
    868.0187, 110.9063, 66.93887, 3.95642
)

# Temperature lapse rates in K/m.
LAPSE_K_PER_M = (
    -0.0065, 0.0, 0.001, 0.0028,
    0.0, -0.0028, -0.002
)

# Molecular-weight ratios from the US Standard Atmosphere 1976.
# Values correspond to geometric altitudes from 80 to 86 km.
M_RATIOS = (
    1.000000, 0.999996, 0.999989,
    0.999971, 0.999941, 0.999909,
    0.999870, 0.999829, 0.999786,
    0.999741, 0.999694, 0.999641,
    0.999579
)

# Molar masses of the five atmospheric gases in kg/mol.
SPECIES_MOLAR_MASS_KG = {
    "N2": 0.0280134,
    "O": 0.01599939,
    "O2": 0.0319988,
    "Ar": 0.039948,
    "He": 0.0040026
}

# Number densities of the five gases at 86 km.
# Units are molecules per cubic meter.
NUMBER_DENSITY_AT_86KM = {
    "N2": 1.129794e20,
    "O": 8.6e16,
    "O2": 3.030898e19,
    "Ar": 1.351400e18,
    "He": 7.581730e14
}


# Checks whether the entered altitude is valid.
def _validate_altitude(z):

    if not math.isfinite(z) or not 0 <= z <= 1000000:
        raise ValueError(
            "Altitude must be between 0 and 1,000,000 meters."
        )


# Converts geometric altitude to geopotential altitude.
def geometric_to_geopotential(z):

    return (EARTH_RADIUS * z) / (EARTH_RADIUS + z)


# Calculates molar mass below 86 km.
def _molar_mass_low(z):

    # Molar mass remains constant below 80 km.
    if z < 80000:
        return M0

    # Determines the position in the 500-meter interval table.
    offset = (z - 80000) / 500.0

    # Finds the lower index without exceeding the table.
    i = min(int(offset), len(M_RATIOS) - 2)

    # Finds the fractional distance between two entries.
    fraction = offset - i

    # Interpolates the molecular-weight ratio.
    ratio = (
        M_RATIOS[i]
        + fraction * (M_RATIOS[i + 1] - M_RATIOS[i])
    )

    # Converts the ratio into molar mass.
    return M0 * ratio


# Calculates atmospheric properties below 86 km.
def _lower_layer(z):

    # Converts geometric altitude to geopotential altitude.
    h = geometric_to_geopotential(z)

    # Identifies the atmospheric layer containing the altitude.
    idx = max(
        0,
        min(bisect.bisect_right(H_BASES, h) - 1, 6)
    )

    # Calculates molecular-scale temperature.
    t_m = (
        TEMP_BASES[idx]
        + LAPSE_K_PER_M[idx] * (h - H_BASES[idx])
    )

    # Uses the exponential pressure equation for constant temperature.
    if LAPSE_K_PER_M[idx] == 0:

        p = PRESS_BASES_PA[idx] * math.exp(
            -G0 * M0 * (h - H_BASES[idx])
            / (R * TEMP_BASES[idx])
        )

    # Uses the power-law pressure equation for changing temperature.
    else:

        p = PRESS_BASES_PA[idx] * (
            t_m / TEMP_BASES[idx]
        ) ** (
            -G0 * M0 / (R * LAPSE_K_PER_M[idx])
        )

    # Calculates molar mass at this altitude.
    molar_mass = _molar_mass_low(z)

    # Corrects kinetic temperature for molecular-weight changes.
    t = t_m * (molar_mass / M0)

    # Calculates density using the ideal gas law.
    rho = p * molar_mass / (R * t)

    # Returns temperature, pressure, density, and molar mass.
    return t, p, rho, molar_mass


# Caches upper-atmosphere calculations to improve efficiency.
@lru_cache(maxsize=256)
def _upper_layer(z):

    # Imports the scientific libraries needed above 86 km.
    try:
        import numpy as np
        import ussa1976

    # Displays instructions if a required library is missing.
    except ImportError as exc:
        raise RuntimeError(
            "Upper-atmosphere calculations require ussa1976. "
            "Install with: py -3.13 -m pip install numpy ussa1976"
        ) from exc

    # Uses the US Standard Atmosphere 1976 reference model.
    # Calculates temperature, pressure, and density at altitude z.
    ds = ussa1976.compute(
        z=np.array([z], dtype=float),
        variables=["t", "p", "rho"]
    )

    # Extracts temperature in kelvin.
    t = float(ds["t"].values[0])

    # Extracts pressure in pascals.
    p = float(ds["p"].values[0])

    # Extracts density in kg/m^3.
    rho = float(ds["rho"].values[0])

    # Calculates molar mass using the ideal gas law.
    molar_mass = (rho * R * t) / p

    # Returns the four atmospheric properties.
    return t, p, rho, molar_mass


# Selects the appropriate atmospheric model for an altitude.
def atmosphere(z):

    # Checks that the altitude is valid.
    _validate_altitude(z)

    # Uses the lower atmospheric equations below 86 km.
    if z < 86000:
        return _lower_layer(z)

    # Uses the reference model at and above 86 km.
    else:
        return _upper_layer(z)


# Calculates atmospheric temperature in kelvin.
def get_Temp(z):

    return atmosphere(z)[0]


# Calculates atmospheric pressure in kilopascals.
def get_Press(z):

    return atmosphere(z)[1] / 1000.0


# Calculates atmospheric density in kg/m^3.
def get_Density(z):

    return atmosphere(z)[2]


# Calculates molar mass in g/mol.
def get_Molar_Mass(z):

    return atmosphere(z)[3] * 1000.0


# Calculates gravitational acceleration at a given altitude.
def get_Gravity(z):

    # Validates the altitude.
    _validate_altitude(z)

    # Uses the inverse-square gravity equation.
    g = G0 * (
        EARTH_RADIUS / (EARTH_RADIUS + z)
    ) ** 2

    return g


# Calculates the local terminal velocity of the rocket.
def get_Terminal_Velocity(mass_kg, altitude_m, area_m2, cd):

    # Prevents invalid inputs.
    if mass_kg <= 0 or area_m2 <= 0 or cd <= 0:
        raise ValueError(
            "Mass, area, and drag coefficient must be positive."
        )

    # Calculates gravity at the selected altitude.
    g = get_Gravity(altitude_m)

    # Calculates air density at the selected altitude.
    rho = get_Density(altitude_m)

    # Calculates terminal velocity using force balance.
    terminal_velocity = math.sqrt(
        (2 * mass_kg * g) / (rho * area_m2 * cd)
    )

    return terminal_velocity


# Independently calculates temperature above 86 km.
# This is an analytical reference and is not used by atmosphere().
def get_Upper_Temp_Analytic(z):

    # Restricts the calculation to the upper atmosphere.
    if not 86000 <= z <= 1000000:
        raise ValueError(
            "This function applies only from 86 to 1,000 km."
        )

    # From 86 to 91 km, temperature remains constant.
    if z < 91000:
        return 186.8673

    # From 91 to 110 km, temperature follows an elliptical equation.
    elif z < 110000:

        return 263.1905 - 76.3232 * math.sqrt(
            1 - ((z - 91000) / 19942.9) ** 2
        )

    # From 110 to 120 km, temperature increases linearly.
    elif z < 120000:

        return 240.0 + 0.012 * (z - 110000)

    # Above 120 km, temperature follows an exponential model.
    else:

        # Calculates the transformed altitude.
        xi = (
            (z - 120000) * (EARTH_RADIUS + 120000)
            / (EARTH_RADIUS + z)
        )

        # Calculates thermospheric temperature in kelvin.
        return 1000.0 - 640.0 * math.exp(-1.875e-5 * xi)


# Main function containing the user interface.
def main():

    # Stores the six available calculations.
    options = {
        "1": "Temperature",
        "2": "Pressure",
        "3": "Density",
        "4": "Gravity",
        "5": "Molar Mass of Air",
        "6": "Terminal Velocity"
    }

    # Repeats the program until the user chooses to stop.
    while True:

        print()
        print("Please select one or more of the following calculations:")
        print()

        # Displays all available calculations.
        for key, label in options.items():
            print(f"{key} - {label}")

        print()

        # Accepts comma-separated calculation selections.
        selection = input(
            "Enter your choice(s) as comma-separated values: "
        ).replace(" ", "").split(",")

        print()

        try:

            # Checks that every selection is valid.
            if not selection or any(
                choice not in options for choice in selection
            ):
                raise ValueError(
                    "Enter only valid selections from 1 to 6."
                )

            # Requests the geometric altitude in meters.
            altitude = float(input("Enter altitude in m: "))

            # Checks that the altitude is supported.
            _validate_altitude(altitude)

            print()

            # Calculates atmospheric properties once.
            t, p, rho, molar_mass = atmosphere(altitude)

            # Processes each requested calculation.
            for index in dict.fromkeys(selection):

                # Temperature calculation.
                if index == "1":

                    print(
                        f"The temperature at {altitude} m "
                        f"is {t:.4f} K"
                    )

                # Pressure calculation.
                elif index == "2":

                    print(
                        f"The pressure at {altitude} m "
                        f"is {p / 1000:.6e} kPa"
                    )

                # Density calculation.
                elif index == "3":

                    print(
                        f"The density at {altitude} m "
                        f"is {rho:.6e} kg/m^3"
                    )

                # Gravity calculation.
                elif index == "4":

                    gravity = get_Gravity(altitude)

                    print(
                        f"The gravity at {altitude} m "
                        f"is {gravity:.4f} m/s^2"
                    )

                # Molar mass calculation.
                elif index == "5":

                    print(
                        f"The molar mass at {altitude} m "
                        f"is {molar_mass * 1000:.4f} g/mol"
                    )

                # Terminal velocity calculation.
                elif index == "6":

                    print()
                    print("Terminal velocity requires additional data.")

                    # Requests the rocket mass in kilograms.
                    mass = float(input("Enter rocket mass in kg: "))

                    # Requests the reference area in square centimeters.
                    area_cm2 = float(
                        input("Enter cross-sectional area in cm^2: ")
                    )

                    # Converts area into square meters.
                    area = area_cm2 / 10000.0

                    # Requests the drag coefficient.
                    Cd = float(input("Enter drag coefficient: "))

                    # Calculates terminal velocity.
                    velocity = get_Terminal_Velocity(
                        mass, altitude, area, Cd
                    )

                    print()
                    print(
                        f"The local terminal velocity is "
                        f"{velocity:.4f} m/s"
                    )

            print()

        # Handles invalid inputs or missing libraries.
        except (ValueError, RuntimeError, OverflowError) as error:

            print(f"Error: {error}")

        # Asks whether the user wants to repeat the calculations.
        print()
        answer = input(
            "End of calculations. Run again? (Y/N): "
        ).strip().upper()

        # Exits if the user does not select yes.
        if answer not in ("Y", "YES"):
            break

    print("Closing program.")


# Starts the program only when this file is executed directly.
if __name__ == "__main__":
    main()
