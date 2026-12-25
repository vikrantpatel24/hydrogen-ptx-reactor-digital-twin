"""
Simultaneous solution of species, energy and optional momentum balances.
"""

import numpy as np
from scipy.integrate import solve_ivp
from reactor_parameters import (
    reactor_length, inlet_Temperature_K, pressure_Pa, molar_masses,
    inlet_molar_flows, cp_gas, reaction_enthalpy
)
from species_balance import species_balance, gas_properties, atom_matrix
from energy_balance import energy_balance
from pressure_drop import pressure_gradient


def reactor_equations(z, state, use_ergun, isothermal):
    # State: 4 species flows, temperature, pressure, integrated removed heat
    n_dot = state[:4]
    Temperature_K = state[4]
    pressure = state[5]

    if pressure <= 0:
        raise ValueError("Non-positive pressure.")

    derivatives, reaction_per_length = species_balance(n_dot, Temperature_K, pressure)
    m_dot_total = np.dot(n_dot, molar_masses)

    dTemperature_dz, heat_generated, heat_removed = energy_balance(
        Temperature_K, m_dot_total, reaction_per_length
    )

    # Optional isothermal comparison: thermostat removes all reaction heat.
    if isothermal:
        dTemperature_dz = 0.0
        heat_removed = heat_generated

    # Paper neglects pressure drop. Ergun is an optional sensitivity.
    dPressure_dz = 0.0
    if use_ergun:
        _, _, density, superficial_velocity = gas_properties(n_dot, Temperature_K, pressure)
        dPressure_dz = pressure_gradient(density, superficial_velocity)

    return np.concatenate((derivatives, [dTemperature_dz, dPressure_dz, heat_removed]))


def solve_reactor(flow_L_h, use_ergun=False, isothermal=False,
                  rtol=1e-8, max_step=0.005):
    n_dot_inlet = inlet_molar_flows(flow_L_h)

    # Boundary conditions at z = 0
    initial_state = np.concatenate((n_dot_inlet,
                                    [inlet_Temperature_K, pressure_Pa, 0.0]))
    z = np.linspace(0, reactor_length, 451)

    solution = solve_ivp(
        reactor_equations, (0, reactor_length), initial_state,
        args=(use_ergun, isothermal), method="Radau", t_eval=z,
        rtol=rtol, atol=[1e-13]*4 + [1e-7, 1e-3, 1e-8], max_step=max_step
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    return solution


def physical_checks(solution):
    n_dot = solution.y[:4]
    n_dot_inlet = n_dot[:, 0]
    Temperature_K = solution.y[4]
    pressure = solution.y[5]
    cumulative_heat_removed = solution.y[6]

    # Conservation of atoms and mass at all axial positions
    atom_flows = atom_matrix @ n_dot
    atom_error = np.max(np.abs(atom_flows - atom_flows[:, [0]]))
    mass_flows = molar_masses @ n_dot
    mass_error = np.max(np.abs(mass_flows - mass_flows[0]))

    # Constant cp and reaction enthalpy: exact integral energy check
    heat_generated = -reaction_enthalpy * (n_dot_inlet[0] - n_dot[0])
    sensible_heat = mass_flows[0] * cp_gas * (Temperature_K - Temperature_K[0])
    energy_error = np.max(np.abs(heat_generated - sensible_heat - cumulative_heat_removed))

    if np.min(n_dot) < -1e-12:
        raise ValueError("Negative species flow beyond numerical tolerance.")
    assert np.min(pressure) > 0
    assert np.min(Temperature_K) >= 423.15
    assert np.max(Temperature_K) <= 873.15
    assert atom_error < 1e-10
    assert mass_error < 1e-12
    assert energy_error < 1e-5

    return atom_error, mass_error, energy_error
