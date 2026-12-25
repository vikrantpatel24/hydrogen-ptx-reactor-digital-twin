"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Axial integration sensitivity study
"""

from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp

from reactor_parameters import reactor_length
from reactor_grid_2d import n_radial_cells, z
from reactor_equations_2d import initial_state_2d, reactor_equations_2d
from reactor_solver_2d import jacobian_sparsity, physical_checks_2d


def solve_axial_case(flow_L_h, max_step, rtol, atol_scale):

    n = n_radial_cells

    # Absolute tolerances for molar flows, temperature and wall heat
    atol = np.array([1e-14]*(4*n) + [1e-7]*n + [1e-8])
    atol = atol * atol_scale

    solution = solve_ivp(
        reactor_equations_2d,
        (0.0, reactor_length),
        initial_state_2d(flow_L_h),
        method="Radau",
        t_eval=z,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        jac_sparsity=jacobian_sparsity()
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    physical_checks_2d(solution)

    # Total CO2 conversion along the reactor
    flows = solution.y[:4*n].reshape(n, 4, -1)

    CO2_total = np.sum(flows[:, 0, :], axis=0)

    conversion = 100 * (1 - CO2_total / CO2_total[0])

    # Centerline temperature estimated using axial symmetry
    temperature = solution.y[4*n:5*n]

    centerline = (9*temperature[0] - temperature[1]) / 8

    peak_index = np.argmax(centerline)

    return conversion, centerline, solution.t[peak_index], solution.nfev


def main():

    # Keep radial grid and output positions fixed
    assert n_radial_cells == 20, "Use 20 radial cells for this study."

    configurations = [
        ("baseline", 0.00500, 1e-8, 1.0),
        ("half_step", 0.00250, 1e-8, 1.0),
        ("quarter_step", 0.00125, 1e-8, 1.0),
        ("reference", 0.00125, 1e-9, 0.1)
    ]

    rows = []

    for flow_L_h in [300, 150]:

        cases = []

        for name, max_step, rtol, atol_scale in configurations:

            print(f"Solving {flow_L_h} L/h - {name}...", flush=True)

            X, T, hotspot_z, nfev = solve_axial_case(
                flow_L_h, max_step, rtol, atol_scale
            )

            cases.append((name, max_step, rtol, atol_scale,
                          X, T, hotspot_z, nfev))

        # Finest tested integration, not the exact solution
        X_ref = cases[-1][4]
        T_ref = cases[-1][5]

        for name, max_step, rtol, atol_scale, X, T, hotspot_z, nfev in cases:

            row = {
                "flow_L_h": flow_L_h,
                "case": name,
                "radial_cells": n_radial_cells,
                "max_step_mm": max_step * 1000,
                "rtol": rtol,
                "atol_scale": atol_scale,
                "outlet_conversion_pct": X[-1],
                "peak_centerline_C": np.max(T) - 273.15,
                "hotspot_z_m": hotspot_z,
                "outlet_conversion_difference_pp": abs(X[-1] - X_ref[-1]),
                "max_conversion_profile_difference_pp": np.max(abs(X - X_ref)),
                "max_centerline_profile_difference_K": np.max(abs(T - T_ref)),
                "function_evaluations": nfev
            }

            rows.append(row)

    # Save the results
    output_directory = Path(__file__).resolve().parents[2] / "results" / "phase2"

    output_directory.mkdir(parents=True, exist_ok=True)

    output_file = output_directory / "axial_integration_study.csv"

    with open(output_file, "w", newline="", encoding="utf-8") as file:

        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print("\nAXIAL INTEGRATION SENSITIVITY STUDY")

    print("Flow | Case         | Step (mm) | Max X diff (pp) | Max T diff (K)")

    for row in rows:

        print(
            f"{row['flow_L_h']:4d} | "
            f"{row['case']:12s} | "
            f"{row['max_step_mm']:9.3f} | "
            f"{row['max_conversion_profile_difference_pp']:15.3e} | "
            f"{row['max_centerline_profile_difference_K']:14.3e}"
        )

    print(f"\nResults saved to: {output_file}")


if __name__ == "__main__":
    main()