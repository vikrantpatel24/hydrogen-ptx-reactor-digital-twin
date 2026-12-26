import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp

from reactor_parameters import (
    R,
    pressure_Pa,
    inlet_Temperature_K,
    reactor_area,
    reactor_length,
    catalyst_bulk_density,
    molar_masses,
    inlet_molar_flows,
)

from kinetics import reaction_rate

flow_L_h = 300

T = inlet_Temperature_K
P = pressure_Pa

nu = np.array([-1.0, -4.0, 1.0, 2.0])

n_in = inlet_molar_flows(flow_L_h)

def local_state(X):
    n = n_in + nu * n_in[0] * X
    x = n / np.sum(n)
    C = x * P / (R * T)

    return n, C


def governing_equation(z, state):
    X = state[0]

    _, C = local_state(X)

    r = reaction_rate(T, *C)

    dX_dz = (
        r
        * catalyst_bulk_density
        * reactor_area
        / n_in[0]
    )

    return [dX_dz]


z = np.linspace(0, reactor_length, 451)

solution = solve_ivp(
    governing_equation,
    (0, reactor_length),
    [0.0],
    t_eval=z,
    method="BDF",
    rtol=1e-10,
    atol=1e-13
)

assert solution.success, solution.message

X = solution.y[0]

n = (
    n_in[None, :]
    + X[:, None] * n_in[0] * nu[None, :]
)

x = n / np.sum(n, axis=1, keepdims=True)

mass_flows = n * molar_masses
mass_total = np.sum(mass_flows, axis=1)

Y = mass_flows / mass_total[:, None]

rates = np.array([
    reaction_rate(T, *(xi * P / (R * T)))
    for xi in x
])

atom_matrix = np.array([
    [1, 0, 1, 0],
    [0, 2, 4, 2],
    [2, 0, 0, 1]
])

atom_flows = n @ atom_matrix.T

mass_error = np.max(
    np.abs(mass_total - mass_total[0])
)

element_error = np.max(
    np.abs(atom_flows - atom_flows[0])
)

print("\nISOTHERMAL REACTIVE REFERENCE")
print("-" * 50)

print(f"Temperature [K]:       {T:.2f}")
print(f"Flow rate [L/h]:       {flow_L_h}")
print(f"Pressure [Pa]:         {P:.2f}")

print(f"Inlet rate:            {rates[0]:.10e}")
print(f"Outlet rate:           {rates[-1]:.10e}")

print(f"CO2 conversion [%]:    {100 * X[-1]:.8f}")

print("\nOutlet mass fractions:")

for name, value in zip(
    ["CO2", "H2", "CH4", "H2O"], Y[-1]
):
    print(f"{name:5s}: {value:.10f}")

print(f"\nMass balance error:    {mass_error:.10e}")
print(f"Element balance error: {element_error:.10e}")

assert np.min(n) >= -1e-12
assert mass_error < 1e-12
assert element_error < 1e-12

output = (
    Path(__file__).resolve().parents[2]
    / "results"
    / "phase5"
)

output.mkdir(parents=True, exist_ok=True)

data = np.column_stack(
    (z, X, x, Y, rates)
)

np.savetxt(
    output / "isothermal_reactive_reference_300Lh.csv",
    data,
    delimiter=",",
    header=(
        "z_m,X_CO2,"
        "x_CO2,x_H2,x_CH4,x_H2O,"
        "Y_CO2,Y_H2,Y_CH4,Y_H2O,"
        "reaction_rate_mol_kgcat_s"
    ),
    comments=""
)

print("\nISOTHERMAL REFERENCE COMPLETED")
print(f"Results saved to: {output}")