"""
Hydrogen Power-to-X Reactor Digital Twin

Phase 3: OpenFOAM Mesh Sensitivity Study

Independent radial and axial refinement
of the isothermal packed-bed reactor.
"""

import re
import csv
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path


# Project directories
project_directory = Path(__file__).resolve().parents[2]

output_directory = (
    project_directory / "results" / "phase3" / "mesh_study"
)

log_directory = output_directory / "logs"


# Reactor and gas properties
reactor_length = 0.9
bed_porosity = 0.4
particle_diameter = 0.0026

rho_mix = 0.08850659
dynamic_viscosity = 1.1e-5

superficial_velocity = 0.10070


# Analytical Ergun pressure drop
darcy_coefficient = (
    150 * (1 - bed_porosity)**2
    / (bed_porosity**3 * particle_diameter**2)
)

forchheimer_coefficient = (
    3.5 * (1 - bed_porosity)
    / (bed_porosity**3 * particle_diameter)
)

ergun_pressure_drop = reactor_length * (
    dynamic_viscosity
    * darcy_coefficient
    * superficial_velocity

    + 0.5
    * rho_mix
    * forchheimer_coefficient
    * superficial_velocity**2
)


# Mesh configurations
mesh_configurations = {
    "radial_coarse": (10, 450),
    "baseline": (20, 450),
    "radial_fine": (40, 450),
    "axial_coarse": (20, 225),
    "axial_fine": (20, 900),
    "combined_fine": (40, 900)
}


# Extract final numerical value from a log
def extract_value(pattern, log_text):

    values = re.findall(pattern, log_text, re.MULTILINE)

    if not values:

        raise ValueError(f"Missing log entry: {pattern}")

    return float(values[-1])


results = []

print("\nOPENFOAM MESH SENSITIVITY STUDY")
print("------------------------------")

print(f"Analytical Ergun pressure drop: {ergun_pressure_drop:.6f} Pa")


# Analyse individual mesh configurations
for case_name, (radial_cells, axial_cells) in mesh_configurations.items():

    case_directory = log_directory / case_name

    mesh_log = (case_directory / "log.checkMesh").read_text(
        encoding="utf-8"
    )

    solver_log = (case_directory / "log.simpleFoam").read_text(
        encoding="utf-8"
    )


    # Verify mesh quality and solver convergence
    assert "Mesh OK." in mesh_log, (
        f"Mesh quality check failed: {case_name}"
    )

    assert "SIMPLE solution converged" in solver_log, (
        f"Solver did not converge: {case_name}"
    )


    # Extract actual cell count and cell zone size
    total_cells = int(extract_value(
        r"^\s*cells:\s+(\d+)",
        mesh_log
    ))

    packed_bed_cells = int(extract_value(
        r"^\s*packedBed\s+(\d+)\s+",
        mesh_log
    ))


    # Cell count consistency
    expected_cells = radial_cells * axial_cells

    assert total_cells == expected_cells

    assert packed_bed_cells == total_cells


    # Extract mesh quality parameters
    max_aspect_ratio = extract_value(
        r"Max aspect ratio\s*=\s*([-+0-9.eE]+)",
        mesh_log
    )

    max_nonorthogonality = extract_value(
        r"Mesh non-orthogonality Max:\s*([-+0-9.eE]+)",
        mesh_log
    )

    max_skewness = extract_value(
        r"Max skewness\s*=\s*([-+0-9.eE]+)",
        mesh_log
    )


    # Extract inlet and outlet pressure
    inlet_pressure = extract_value(
        r"areaAverage\(inlet\) of p = ([-+0-9.eE]+)",
        solver_log
    )

    outlet_pressure = extract_value(
        r"areaAverage\(outlet\) of p = ([-+0-9.eE]+)",
        solver_log
    )


    # Convert kinematic pressure into physical pressure
    cfd_pressure_drop = rho_mix * (
        inlet_pressure - outlet_pressure
    )


    # Numerical convergence
    iterations = int(extract_value(
        r"SIMPLE solution converged in (\d+) iterations",
        solver_log
    ))

    execution_time = extract_value(
        r"ExecutionTime\s*=\s*([-+0-9.eE]+)",
        solver_log
    )


    # Relative error against analytical solution
    relative_error = (
        abs(cfd_pressure_drop - ergun_pressure_drop)
        / ergun_pressure_drop
        * 100
    )


    # Store results
    results.append({
        "case": case_name,
        "radial_cells": radial_cells,
        "axial_cells": axial_cells,
        "total_cells": total_cells,
        "packed_bed_cells": packed_bed_cells,
        "max_aspect_ratio": max_aspect_ratio,
        "max_nonorthogonality_deg": max_nonorthogonality,
        "max_skewness": max_skewness,
        "iterations": iterations,
        "execution_time_s": execution_time,
        "pressure_drop_CFD_Pa": cfd_pressure_drop,
        "pressure_drop_Ergun_Pa": ergun_pressure_drop,
        "relative_error_pct": relative_error
    })


# Combined fine grid as numerical reference
fine_reference = next(
    row["pressure_drop_CFD_Pa"]
    for row in results
    if row["case"] == "combined_fine"
)


# Calculate deviation from the finest mesh
for row in results:

    row["fine_grid_deviation_pct"] = (
        abs(row["pressure_drop_CFD_Pa"] - fine_reference)
        / abs(fine_reference)
        * 100
    )

    print(f"\nCase: {row['case']}")
    print(f"Total cells: {row['total_cells']}")
    print(f"Pressure drop: {row['pressure_drop_CFD_Pa']:.6f} Pa")
    print(f"Ergun error: {row['relative_error_pct']:.6f} %")
    print(f"Fine grid deviation: {row['fine_grid_deviation_pct']:.6f} %")
    print(f"Iterations: {row['iterations']}")
    print(f"Execution time: {row['execution_time_s']:.3f} s")


# Export mesh sensitivity results
csv_path = output_directory / "openfoam_mesh_sensitivity.csv"

with open(csv_path, "w", newline="", encoding="utf-8") as file:

    writer = csv.DictWriter(
        file,
        fieldnames=results[0].keys()
    )

    writer.writeheader()
    writer.writerows(results)


# Separate radial and axial refinement
radial_results = sorted(
    [row for row in results if row["axial_cells"] == 450],
    key=lambda row: row["radial_cells"]
)

axial_results = sorted(
    [row for row in results if row["radial_cells"] == 20],
    key=lambda row: row["axial_cells"]
)


# Create mesh sensitivity plots
fig, axes = plt.subplots(2, 2, figsize=(13, 9))


# Radial mesh sensitivity
axes[0, 0].plot(
    [row["radial_cells"] for row in radial_results],
    [row["pressure_drop_CFD_Pa"] for row in radial_results],
    "o-",
    label="OpenFOAM"
)

axes[0, 0].axhline(
    ergun_pressure_drop,
    linestyle="--",
    color="black",
    label="Ergun"
)

axes[0, 0].set_xlabel("Number of radial cells")
axes[0, 0].set_ylabel("Pressure drop (Pa)")
axes[0, 0].set_title("Radial Mesh Sensitivity")
axes[0, 0].legend()


# Axial mesh sensitivity
axes[0, 1].plot(
    [row["axial_cells"] for row in axial_results],
    [row["pressure_drop_CFD_Pa"] for row in axial_results],
    "s-",
    color="tab:orange",
    label="OpenFOAM"
)

axes[0, 1].axhline(
    ergun_pressure_drop,
    linestyle="--",
    color="black",
    label="Ergun"
)

axes[0, 1].set_xlabel("Number of axial cells")
axes[0, 1].set_ylabel("Pressure drop (Pa)")
axes[0, 1].set_title("Axial Mesh Sensitivity")
axes[0, 1].legend()


# Analytical pressure drop error
case_names = [
    row["case"].replace("_", " ")
    for row in results
]

relative_errors = [
    row["relative_error_pct"]
    for row in results
]

axes[1, 0].bar(case_names, relative_errors)

axes[1, 0].set_ylabel("Relative error (%)")
axes[1, 0].set_title("Deviation from Ergun Equation")
axes[1, 0].tick_params(axis="x", rotation=30)


# Computational cost
execution_times = [
    row["execution_time_s"]
    for row in results
]

axes[1, 1].bar(
    case_names,
    execution_times,
    color="tab:green"
)

axes[1, 1].set_ylabel("Execution time (s)")
axes[1, 1].set_title("Computational Cost")
axes[1, 1].tick_params(axis="x", rotation=30)


for ax in axes.flat:

    ax.grid(alpha=0.25)

    ax.ticklabel_format(
        axis="y",
        style="plain",
        useOffset=False
    )


fig.suptitle("OpenFOAM Packed-Bed Reactor Mesh Sensitivity")

fig.tight_layout()

fig.savefig(
    output_directory / "openfoam_mesh_convergence.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    output_directory / "openfoam_mesh_convergence.pdf",
    bbox_inches="tight"
)

plt.close(fig)


print("\nOPENFOAM MESH STUDY COMPLETED")

print(f"Results saved to: {output_directory}")