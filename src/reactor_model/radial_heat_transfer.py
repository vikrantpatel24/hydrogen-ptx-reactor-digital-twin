"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Radial Heat Transfer
"""

import numpy as np

from reactor_parameters import (
    lambda_rad,
    alpha_wall_internal,
    alpha_wall_external,
    coolant_Temperature_K
)

from reactor_grid_2d import (
    n_radial_cells,
    dr,
    radial_face_perimeters
)


def radial_heat_transfer(temperature):

    # Heat flow through radial faces per unit
    # axial reactor length (W/m)
    heat_flow = np.zeros(n_radial_cells + 1)

    # Centerline symmetry boundary condition
    heat_flow[0] = 0.0

    # Heat conduction through internal radial faces
    for i in range(1, n_radial_cells):

        temperature_difference = (
            temperature[i] - temperature[i - 1]
        )

        heat_flow[i] = (
            -lambda_rad
            * radial_face_perimeters[i]
            * temperature_difference / dr
        )

    # Thermal resistance between the outer cell
    # centre and the coolant
    R_conduction = (dr / 2) / lambda_rad

    R_internal = 1 / alpha_wall_internal

    R_external = 1 / alpha_wall_external

    R_total = R_conduction + R_internal + R_external

    # Effective outer-cell heat-transfer coefficient
    U_wall = 1 / R_total

    # Heat removed through the reactor wall
    heat_flow[-1] = (
        U_wall
        * radial_face_perimeters[-1]
        * (temperature[-1] - coolant_Temperature_K)
    )

    # Net radial heat input into each annular cell
    net_heat = heat_flow[:-1] - heat_flow[1:]

    return net_heat, heat_flow[-1]


if __name__ == "__main__":

    print("\nRADIAL HEAT TRANSFER")
    print("--------------------")

    # Test 1: Bed temperature equals coolant temperature
    temperature = np.full(
        n_radial_cells,
        coolant_Temperature_K
    )

    net_heat, wall_heat = radial_heat_transfer(
        temperature
    )

    assert np.allclose(net_heat, 0)
    assert np.isclose(wall_heat, 0)

    print("Uniform temperature test PASSED")

    # Test 2: Hot catalyst bed
    temperature = np.full(
        n_radial_cells,
        coolant_Temperature_K + 10
    )

    net_heat, wall_heat = radial_heat_transfer(
        temperature
    )

    # Radial energy conservation
    energy_error = abs(np.sum(net_heat) + wall_heat)

    assert wall_heat > 0
    assert energy_error < 1e-10

    print(f"Wall heat removal: {wall_heat:.4f} W/m")
    print(f"Energy balance error: {energy_error:.3e} W/m")

    print("Radial energy conservation PASSED")