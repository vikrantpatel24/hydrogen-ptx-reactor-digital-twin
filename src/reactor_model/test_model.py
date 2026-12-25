"""
Independent small checks of kinetics, species, energy and momentum balances.
Run: python src/reactor_model/test_model.py
"""

import numpy as np
from reactor_parameters import (
    inlet_Temperature_K, pressure_Pa, inlet_molar_flows, molar_masses,
    C_CO2, C_H2, C_CH4, C_H2O, coolant_Temperature_K, m_dot_total
)
from kinetics import rate_constant, equilibrium_constant, reaction_rate
from species_balance import atom_matrix, stoichiometric_coefficients, species_balance
from energy_balance import energy_balance
from pressure_drop import pressure_gradient
from reactor_solver import solve_reactor, physical_checks

# Arrhenius temperature dependence and inlet forward rate
assert rate_constant(500.0) > rate_constant(450.0)
rate = reaction_rate(inlet_Temperature_K, C_CO2, C_H2, C_CH4, C_H2O)
expected_rate = rate_constant(inlet_Temperature_K) * C_CO2**0.3 * C_H2**0.2
assert np.isclose(rate, expected_rate, rtol=1e-12)

# Equilibrium condition: forward and reverse rates equal
_, K_c = equilibrium_constant(inlet_Temperature_K)
C_CH4_eq, C_H2O_eq, C_H2_eq = 0.5, 1.0, 20.0
C_CO2_eq = C_CH4_eq * C_H2O_eq**2 / (K_c * C_H2_eq**4)
assert abs(reaction_rate(inlet_Temperature_K, C_CO2_eq, C_H2_eq,
                         C_CH4_eq, C_H2O_eq)) < 1e-14

# Reaction stoichiometry conserves carbon, hydrogen, oxygen and mass
assert np.all(atom_matrix @ stoichiometric_coefficients == 0)
assert abs(molar_masses @ stoichiometric_coefficients) < 1e-15
derivatives, extent_rate = species_balance(inlet_molar_flows(300),
                                           inlet_Temperature_K, pressure_Pa)
assert extent_rate > 0
assert np.allclose(derivatives, stoichiometric_coefficients * extent_rate)

# Wall heat transfer and pressure-gradient signs
dT_dz, heat_generated, heat_removed = energy_balance(coolant_Temperature_K, m_dot_total, 0)
assert dT_dz == heat_generated == heat_removed == 0
assert pressure_gradient(0.1, 0.1) < 0

# Integrated reactor checks
for flow in [300, 150]:
    solution = solve_reactor(flow)
    physical_checks(solution)
    X_CO2 = 1 - solution.y[0, -1] / solution.y[0, 0]
    assert -1e-9 <= X_CO2 <= 1 + 1e-9

print("All model tests PASSED.")
