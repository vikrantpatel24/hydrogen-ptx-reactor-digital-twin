"""
CO2 methanation kinetics, Equations (14), (15), (18), (19)
Martinez Molina, Kern & Jess (2016)
"""

import numpy as np
from reactor_parameters import R, C_CO2, C_H2, C_CH4, C_H2O, inlet_Temperature_K

# Arrhenius parameters (Eq. 15)
k_0 = 6.76e5               # mol^0.5 m^1.5/(kg_cat*s)
E_A = 8.39e4               # J/mol

# Reaction orders (Eq. 14)
order_CO2 = 0.3
order_H2 = 0.2

# Equilibrium standard pressure
standard_pressure = 1e5    # Pa

# Numerical regularization of fractional power at depletion
# Changes the rate magnitude, not equilibrium, below this concentration.
concentration_floor = 1e-6  # mol/m³


def rate_constant(Temperature_K):
    # Arrhenius equation: temperature in Kelvin
    return k_0 * np.exp(-E_A / (R * Temperature_K))


def equilibrium_constant(Temperature_K):
    # Equation (19): correlation uses Celsius inside ln(T).
    Temperature_C = Temperature_K - 273.15
    if not 150 <= Temperature_C <= 600:
        raise ValueError("Temperature outside Eq. 19 range (150-600 °C).")
    K_p = np.exp(123.2 - 19.353 * np.log(Temperature_C))
    # Delta_n = -2; convert dimensionless K_p to K_c in m^6/mol^2
    K_c = K_p * (standard_pressure / (R * Temperature_K))**(-2)
    return K_p, K_c


def reaction_rate(Temperature_K, C_CO2, C_H2, C_CH4, C_H2O):
    # Positive rate = CO2 consumption; mol/(kg_cat*s)
    k = rate_constant(Temperature_K)
    K_p, K_c = equilibrium_constant(Temperature_K)

    # Guard the temporary trial states of the implicit ODE solver.
    # This benchmark is strongly H2-rich; it is not H2-limited.
    C_H2 = max(C_H2, concentration_floor)
    C_CH4 = max(C_CH4, 0.0)
    C_H2O = max(C_H2O, 0.0)

    # Algebraic rearrangement of r_forward - r_backward:
    # r_net = k*C_H2^0.2*(C_CO2 - C_CO2_equilibrium)/C_CO2^0.7
    C_CO2_equilibrium = C_CH4 * C_H2O**2 / (K_c * C_H2**4)
    denominator = max(C_CO2, concentration_floor)**(1 - order_CO2)
    r_net = k * C_H2**order_H2 * (C_CO2 - C_CO2_equilibrium) / denominator
    return r_net


if __name__ == "__main__":
    print("CO2 METHANATION KINETICS")
    print("-----------------------")
    print(f"Rate constant: {rate_constant(inlet_Temperature_K):.8e}")
    K_p, K_c = equilibrium_constant(inlet_Temperature_K)
    print(f"Equilibrium constant Kp: {K_p:.8e}")
    print(f"Equilibrium constant Kc: {K_c:.8e} m^6/mol^2")
    rate = reaction_rate(inlet_Temperature_K, C_CO2, C_H2, C_CH4, C_H2O)
    print(f"Inlet reaction rate: {rate:.8e} mol/(kg_cat*s)")
