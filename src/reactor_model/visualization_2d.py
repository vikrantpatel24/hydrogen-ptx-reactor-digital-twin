
"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Two-Dimensional Scientific Visualization
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reactor_parameters import R, pressure_Pa

from reactor_grid_2d import (
    n_radial_cells,
    r_faces,
    r_centres
)

from reactor_solver_2d import (
    solve_reactor_2d,
    physical_checks_2d
)


def extract_fields(solution):

    n = n_radial_cells

    # Extract local species molar flow rates
    flows = solution.y[:4*n].reshape(n, 4, -1)

    # Extract temperature field
    temperature_K = solution.y[4*n:5*n]

    # Local mole fractions
    total_flows = np.sum(flows, axis=1)

    mole_fractions = flows / total_flows[:, None, :]

    # Local gas concentrations
    C_total = pressure_Pa / (R * temperature_K)

    concentrations = mole_fractions * C_total[:, None, :]

    # Local CO2 conversion
    conversion = 1 - flows[:, 0, :] / flows[:, 0, :1]

    return temperature_K, concentrations, conversion


def export_field(solution, fields, flow_L_h, output_directory):

    temperature_K, concentrations, conversion = fields

    # Generate spatial coordinates
    Z, RR = np.meshgrid(solution.t, r_centres)

    # Combine numerical results
    data = np.column_stack((
        Z.ravel(),
        RR.ravel(),
        temperature_K.ravel(),
        (temperature_K - 273.15).ravel(),
        concentrations[:, 0, :].ravel(),
        concentrations[:, 1, :].ravel(),
        concentrations[:, 2, :].ravel(),
        concentrations[:, 3, :].ravel(),
        conversion.ravel()
    ))

    # Export original axisymmetric half-domain
    np.savetxt(
        output_directory / f"{flow_L_h}Lh_2D_fields.csv",
        data,
        delimiter=",",
        comments="",
        header="z_m,r_m,T_K,T_C,C_CO2_mol_m3,C_H2_mol_m3,C_CH4_mol_m3,C_H2O_mol_m3,X_CO2",
        fmt="%.10e"
    )


def mirror_field(field):

    # Mirror axisymmetric solution for visualization
    return np.concatenate(
        (field[::-1, :], field),
        axis=0
    )


def plot_field(cases, output_directory, quantity):

    fig, axes = plt.subplots(
        2, 1,
        figsize=(10, 6),
        sharex=True,
        sharey=True,
        layout="constrained"
    )

    # Temperature visualization
    if quantity == "temperature":

        arrays = [
            fields[0] - 273.15
            for _, fields in cases.values()
        ]

        vmin = min(np.min(a) for a in arrays)
        vmax = max(np.max(a) for a in arrays)

        cmap = "inferno"

        colorbar_label = "Temperature (°C)"

        filename = "temperature_contours_2d.png"

    # CO2 concentration visualization
    else:

        arrays = [
            fields[1][:, 0, :]
            for _, fields in cases.values()
        ]

        vmin = 0.0
        vmax = max(np.max(a) for a in arrays)

        cmap = "viridis"

        colorbar_label = "CO2 concentration (mol/m³)"

        filename = "CO2_concentration_contours_2d.png"

    # Mirrored radial cell boundaries in mm
    radial_faces_mm = 1000 * np.concatenate((
        -r_faces[:0:-1],
        r_faces
    ))

    for ax, (flow_L_h, (solution, fields)), field in zip(
        axes, cases.items(), arrays
    ):

        # Axial visualization cell boundaries
        z_faces = np.concatenate((
            [solution.t[0]],
            (solution.t[:-1] + solution.t[1:]) / 2,
            [solution.t[-1]]
        ))

        # Generate two-dimensional field plot
        mesh = ax.pcolormesh(
            z_faces,
            radial_faces_mm,
            mirror_field(field),
            shading="flat",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax
        )

        # Reactor centerline
        ax.axhline(
            0,
            color="white",
            linestyle="--",
            linewidth=0.6
        )

        ax.set_title(f"{flow_L_h} L/h")

        ax.set_ylabel("Transverse position (mm)")
        ax.set_yticks([-20, -10, 0, 10, 20])

        ax.set_xlim(solution.t[0], solution.t[-1])

        ax.set_ylim(
            radial_faces_mm[0],
            radial_faces_mm[-1]
        )

        ax.set_aspect("auto")

    axes[-1].set_xlabel("Axial position (m)")

    fig.suptitle(
        "Axisymmetric solution (mirrored; not to scale)"
    )

    fig.colorbar(
        mesh,
        ax=axes,
        label=colorbar_label
    )

    fig.savefig(
        output_directory / filename,
        dpi=300
    )

    plt.close(fig)


if __name__ == "__main__":

    # Output directory
    output_directory = (
        Path(__file__).resolve().parents[2]
        / "results"
        / "phase2"
    )

    output_directory.mkdir(
        parents=True,
        exist_ok=True
    )

    cases = {}

    # Simulate both operating conditions
    for flow_L_h in [300, 150]:

        print(f"Generating 2D results: {flow_L_h} L/h")

        solution = solve_reactor_2d(flow_L_h)

        physical_checks_2d(solution)

        fields = extract_fields(solution)

        export_field(
            solution,
            fields,
            flow_L_h,
            output_directory
        )

        cases[flow_L_h] = (solution, fields)

    # Generate scientific contour plots
    plot_field(cases, output_directory, "temperature")

    plot_field(cases, output_directory, "CO2")

    print("\n2D CONTOUR PLOTS GENERATED SUCCESSFULLY")

    print(f"Results saved to: {output_directory}")
