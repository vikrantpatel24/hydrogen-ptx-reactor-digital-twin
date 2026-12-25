"""
Steady plug-flow species balances for a packed-bed reactor.
Species order: CO2, H2, CH4, H2O.
"""

import numpy as np
from reactor_parameters import R, reactor_area, catalyst_bulk_density, molar_masses
from kinetics import reaction_rate

# CO2 + 4 H2 -> CH4 + 2 H2O
stoichiometric_coefficients = np.array([-1.0, -4.0, 1.0, 2.0])

# Rows: carbon, hydrogen and oxygen atoms per molecule
atom_matrix = np.array([[1, 0, 1, 0],
                        [0, 2, 4, 2],
                        [2, 0, 0, 1]])


def gas_properties(n_dot, Temperature_K, pressure_Pa):
    # Local properties: molar flow and volume change during reaction.
    n_dot_total = np.sum(n_dot)
    mole_fractions = n_dot / n_dot_total
    C_total = pressure_Pa / (R * Temperature_K)
    concentrations = mole_fractions * C_total
    flow_m3_s = n_dot_total * R * Temperature_K / pressure_Pa
    mass_flow = np.dot(n_dot, molar_masses)
    density = mass_flow / flow_m3_s
    superficial_velocity = flow_m3_s / reactor_area
    return concentrations, flow_m3_s, density, superficial_velocity


def species_balance(n_dot, Temperature_K, pressure_Pa):
    concentrations, _, _, _ = gas_properties(n_dot, Temperature_K, pressure_Pa)
    C_CO2, C_H2, C_CH4, C_H2O = concentrations
    r_net = reaction_rate(Temperature_K, C_CO2, C_H2, C_CH4, C_H2O)

    # mol/(kg_cat*s) * kg_cat/m³_bed * m² = mol/(s*m)
    # Bulk catalyst density includes voids; do not multiply by (1 - porosity).
    reaction_per_length = r_net * catalyst_bulk_density * reactor_area

    # Individual balances d(n_dot_i)/dz
    dn_dot_CO2_dz = -reaction_per_length
    dn_dot_H2_dz = -4 * reaction_per_length
    dn_dot_CH4_dz = reaction_per_length
    dn_dot_H2O_dz = 2 * reaction_per_length

    derivatives = np.array([dn_dot_CO2_dz, dn_dot_H2_dz,
                            dn_dot_CH4_dz, dn_dot_H2O_dz])
    return derivatives, reaction_per_length
