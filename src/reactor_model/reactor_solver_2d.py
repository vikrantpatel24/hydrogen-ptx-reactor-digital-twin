
"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Coupled Axial-Radial Reactor Solver
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix

from reactor_parameters import (
    reactor_length,
    molar_masses,
    cp_gas,
    reaction_enthalpy
)

from reactor_grid_2d import (
    n_radial_cells,
    z,
    r_centres
)

from reactor_equations_2d import (
    initial_state_2d,
    reactor_equations_2d
)

from species_balance import atom_matrix


def jacobian_sparsity():

    # Define sparse Jacobian structure
    n = n_radial_cells

    pattern = lil_matrix(
        (5*n + 1, 5*n + 1),
        dtype=bool
    )

    for i in range(n):

        # Local species and temperature coupling
        local = list(range(4*i, 4*i + 4)) + [4*n + i]

        for row in local:
            pattern[row, local] = True

        # Radial temperature coupling
        if i > 0:
            pattern[4*n + i, 4*n + i - 1] = True

        if i < n - 1:
            pattern[4*n + i, 4*n + i + 1] = True

    # Wall heat removal
    pattern[-1, 5*n - 1] = True

    return pattern.tocsc()


def solve_reactor_2d(flow_L_h):

    # Initial conditions
    initial_state = initial_state_2d(flow_L_h)

    # Solve coupled differential equations
    solution = solve_ivp(
        reactor_equations_2d,
        (0.0, reactor_length),
        initial_state,
        method="Radau",
        t_eval=z,
        rtol=1e-8,
        atol=[1e-14]*(4*n_radial_cells)
             + [1e-7]*n_radial_cells
             + [1e-8],
        max_step=0.005,
        jac_sparsity=jacobian_sparsity()
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    return solution


def physical_checks_2d(solution):

    n = n_radial_cells

    # Extract species molar flow rates
    flows = solution.y[:4*n].reshape(n, 4, -1)

    # Extract temperature field
    temperature = solution.y[4*n:5*n]

    cumulative_heat_removed = solution.y[-1]

    # Atom and mass flow rates
    atom_flows = np.einsum(
        "as,isz->iaz", atom_matrix, flows
    )

    mass_flows = np.einsum(
        "s,isz->iz", molar_masses, flows
    )

    # Atom conservation
    atom_error = np.max(np.abs(
        atom_flows - atom_flows[:, :, :1]
    ))

    # Mass conservation
    mass_error = np.max(np.abs(
        mass_flows - mass_flows[:, :1]
    ))

    # Total CO2 consumed
    CO2_consumed = np.sum(
        flows[:, 0, :1] - flows[:, 0, :],
        axis=0
    )

    # Total reaction heat generated
    heat_generated = -reaction_enthalpy * CO2_consumed

    # Sensible heat difference
    sensible_heat = np.sum(
        mass_flows[:, :1] * cp_gas
        * (temperature - temperature[:, :1]),
        axis=0
    )

    # Energy conservation
    energy_error = np.max(np.abs(
        heat_generated
        - sensible_heat
        - cumulative_heat_removed
    ))

    assert np.all(np.isfinite(solution.y))
    assert np.min(flows) >= -1e-12
    assert atom_error < 1e-10
    assert mass_error < 1e-12
    assert energy_error < 1e-5

    return atom_error, mass_error, energy_error


if __name__ == "__main__":

    for flow_L_h in [300, 150]:

        print(f"\nSOLVING 2D REACTOR: {flow_L_h} L/h", flush=True)

        solution = solve_reactor_2d(flow_L_h)

        atom_error, mass_error, energy_error = (
            physical_checks_2d(solution)
        )

        n = n_radial_cells

        flows = solution.y[:4*n].reshape(n, 4, -1)

        temperature = solution.y[4*n:5*n]

        # Sum species flow rates across radial cells
        total_flows = np.sum(flows, axis=0)

        # CO2 conversion
        CO2_conversion = (
            1 - total_flows[0, -1] / total_flows[0, 0]
        )

        # Identify hotspot position
        i_r, i_z = np.unravel_index(
            np.argmax(temperature),
            temperature.shape
        )

        print(f"CO2 conversion: {100*CO2_conversion:.4f} %")

        print(f"Outlet CH4 molar flow: {total_flows[2,-1]:.8e} mol/s")

        print(f"Maximum cell temperature: {temperature[i_r,i_z]-273.15:.4f} °C")

        print(f"Hotspot axial position: {solution.t[i_z]:.4f} m")

        print(f"Hotspot radial position: {r_centres[i_r]:.4f} m")

        print(f"Wall heat removal: {solution.y[-1,-1]:.5f} W")

        print(f"Maximum atom error: {atom_error:.3e} mol atoms/s")

        print(f"Maximum mass error: {mass_error:.3e} kg/s")

        print(f"Maximum energy error: {energy_error:.3e} W")

        print("2D reactor conservation checks PASSED")

    print("\n2D REACTOR SOLVER COMPLETED")
