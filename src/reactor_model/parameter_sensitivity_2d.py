"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: One-at-a-time parameter sensitivity
This is a diagnostic study, not experimental calibration.
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import kinetics
import radial_heat_transfer as heat_transfer
import reactor_equations_2d as equations
import reactor_solver_2d as solver

from reactor_grid_2d import n_radial_cells
from validation import experimental_results


def solve_case(flow_L_h, parameter, factor):

    # Modify only local module variables for this simulation.
    # Restore them afterwards, even if the solver fails.
    targets = {
        "lambda_rad": [(heat_transfer, "lambda_rad")],
        "alpha_wall_internal": [(heat_transfer, "alpha_wall_internal")],
        "cp_gas": [(equations, "cp_gas"), (solver, "cp_gas")],
        "kinetic_prefactor": [(kinetics, "k_0")]
    }

    changes = targets.get(parameter, [])
    original = [(module, name, getattr(module, name))
                for module, name in changes]

    try:

        for module, name, value in original:
            setattr(module, name, value * factor)

        solution = solver.solve_reactor_2d(flow_L_h)
        solver.physical_checks_2d(solution)

    finally:

        for module, name, value in original:
            setattr(module, name, value)

    return solution


def main():

    assert n_radial_cells == 20

    project_directory = Path(__file__).resolve().parents[2]
    output_directory = project_directory / "results" / "phase2"
    output_directory.mkdir(parents=True, exist_ok=True)

    data = np.genfromtxt(
        project_directory / "data" / "experimental"
        / "figure4_axial_temperature_approx.csv",
        delimiter=",", names=True, dtype=None, encoding="utf-8"
    )

    parameters = [
        "lambda_rad",
        "alpha_wall_internal",
        "cp_gas",
        "kinetic_prefactor"
    ]

    configurations = [("baseline", 1.0)]

    for parameter in parameters:
        for factor in [0.8, 1.2]:
            configurations.append((parameter, factor))

    rows = []
    n = n_radial_cells

    for flow_L_h in [300, 150]:

        measured = data[data["flow_L_h"] == flow_L_h]

        z_exp = measured["z_m_approx"]
        T_exp = measured["centerline_T_C_approx"]

        assert len(z_exp) > 0

        for parameter, factor in configurations:

            print(f"Solving {flow_L_h} L/h | {parameter} | {factor:.1f}",
                  flush=True)
            solution = solve_case(flow_L_h, parameter, factor)

            # Overall CO2 conversion
            flows = solution.y[:4*n].reshape(n, 4, -1)

            CO2_total = np.sum(flows[:, 0, :], axis=0)

            X = 100 * (1 - CO2_total[-1] / CO2_total[0])

            # Centerline temperature
            temperature = solution.y[4*n:5*n]

            T_centerline = (
                (9*temperature[0] - temperature[1]) / 8 - 273.15
            )

            i_peak = np.argmax(T_centerline)

            # Experimental comparison
            assert np.all(
                (z_exp >= solution.t[0]) &
                (z_exp <= solution.t[-1])
            )

            T_pred = np.interp(
                z_exp, solution.t, T_centerline
            )

            RMSE = np.sqrt(np.mean((T_pred - T_exp)**2))

            measured_X = 100 * experimental_results[flow_L_h][0]

            row = {
                "flow_L_h": flow_L_h,
                "parameter": parameter,
                "factor": factor,
                "conversion_pct": X,
                "conversion_error_pp": X - measured_X,
                "peak_centerline_C": T_centerline[i_peak],
                "hotspot_z_m": solution.t[i_peak],
                "temperature_RMSE_K": RMSE
            }

            # Calculate changes relative to baseline
            if parameter == "baseline":

                baseline = row.copy()

            row["delta_conversion_pp"] = (
                X - baseline["conversion_pct"]
            )

            row["delta_peak_K"] = (
                T_centerline[i_peak] - baseline["peak_centerline_C"]
            )

            rows.append(row)

    # Export sensitivity results
    output_file = (
        output_directory / "parameter_sensitivity_2d.csv"
    )

    with open(output_file, "w", newline="", encoding="utf-8") as file:

        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Sensitivity plots
    fig, axes = plt.subplots(
        2, 2, figsize=(12, 8),
        layout="constrained"
    )

    labels = [
        "Radial conductivity",
        "Internal wall coefficient",
        "Gas heat capacity",
        "Kinetic prefactor"
    ]

    for i, flow in enumerate([300, 150]):

        for j, (quantity, xlabel) in enumerate([

            (
                "delta_peak_K",
                "Change in peak centerline temperature (K)"
            ),
            (
                "delta_conversion_pp",
                "Change in outlet conversion (pp)"
            )

        ]):

            ax = axes[i, j]

            positions = np.arange(len(parameters))

            for factor, offset, label in [

                (0.8, -0.18, "-20%"),
                (1.2, 0.18, "+20%")

            ]:

                values = [
                    next(
                        row[quantity] for row in rows
                        if row["flow_L_h"] == flow
                        and row["parameter"] == parameter
                        and row["factor"] == factor
                    )
                    for parameter in parameters
                ]

                ax.barh(
                    positions + offset,
                    values,
                    height=0.36,
                    label=label
                )

            ax.set_yticks(positions, labels)
            ax.invert_yaxis()

            ax.axvline(
                0, color="black", linewidth=0.8
            )

            ax.set_title(f"{flow} L/h")
            ax.set_xlabel(xlabel)
            ax.grid(axis="x", alpha=0.25)
            ax.legend()

    fig.suptitle(
        "One-at-a-time parameter sensitivity (not a fit)"
    )

    fig.savefig(
        output_directory / "parameter_sensitivity_2d.png",
        dpi=300
    )

    plt.close(fig)

    # Display sensitivity results
    print("\nPARAMETER SENSITIVITY STUDY")
    print("Flow | Parameter           | Factor | X (%)   | Peak (C) | RMSE (K)")

    for row in rows:

        print(
            f"{row['flow_L_h']:4d} | "
            f"{row['parameter']:19s} | "
            f"{row['factor']:6.2f} | "
            f"{row['conversion_pct']:7.3f} | "
            f"{row['peak_centerline_C']:8.3f} | "
            f"{row['temperature_RMSE_K']:8.3f}"
        )

    print(f"\nResults saved to: {output_file}")

    print("Original model parameters were restored.")


if __name__ == "__main__":

    main()