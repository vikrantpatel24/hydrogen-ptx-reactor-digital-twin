"""
Cross-section-averaged energy balance for a wall-cooled packed bed.
This is a 1D reduction, not the paper's 2D radial model.
"""

from reactor_parameters import (
    reactor_diameter, reactor_perimeter, reaction_enthalpy,
    lambda_rad, alpha_wall_internal, alpha_wall_external,
    cp_gas, coolant_Temperature_K
)

# Radial bed resistance for area-average temperature:
# U_bed = 8*lambda_rad / D (uniform volumetric heat source approximation).
# Wall metal resistance neglected as in the paper.
U_bed = 8 * lambda_rad / reactor_diameter
U_overall = 1 / (1 / U_bed + 1 / alpha_wall_internal + 1 / alpha_wall_external)


def energy_balance(Temperature_K, m_dot_total, reaction_per_length):
    # Thermal energy produced per meter of catalyst bed (W/m)
    heat_generated = -reaction_enthalpy * reaction_per_length

    # Heat removed by the coolant per meter of bed (W/m)
    heat_removed = U_overall * reactor_perimeter * (Temperature_K - coolant_Temperature_K)

    # Steady energy balance: m_dot * cp * dT/dz = Q_gen - Q_removed
    dTemperature_dz = (heat_generated - heat_removed) / (m_dot_total * cp_gas)
    return dTemperature_dz, heat_generated, heat_removed
