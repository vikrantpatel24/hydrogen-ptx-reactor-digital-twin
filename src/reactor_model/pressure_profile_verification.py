"""
Hydrogen Power-to-X Reactor Digital Twin

Phase 3: Axial Pressure Profile Verification

Comparison of OpenFOAM pressure profiles
with analytical Ergun pressure profiles.
"""

import csv
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path


# Project directories
project_directory = Path(__file__).resolve().parents[2]

output_directory = project_directory / "results" / "phase3"

paraview_directory = output_directory / "paraview"


# Reactor properties
reactor_length = 0.9
bed_porosity = 0.4
particle_diameter = 0.0026

rho_mix = 0.08850659
dynamic_viscosity = 1.1e-5


# Darcy resistance coefficient
darcy_coefficient = (
    150 * (1 - bed_porosity)**2
    / (bed_porosity**3 * particle_diameter**2)
)


# Forchheimer resistance coefficient
forchheimer_coefficient = (
    3.5 * (1 - bed_porosity)
    / (bed_porosity**3 * particle_diameter)
)


# Analytical Ergun pressure profile
def analytical_pressure(z, superficial_velocity):

    viscous_gradient = (
        dynamic_viscosity
        * darcy_coefficient
        * superficial_velocity
    )

    inertial_gradient = (
        0.5
        * rho_mix
        * forchheimer_coefficient
        * superficial_velocity**2
    )

    total_gradient = viscous_gradient + inertial_gradient

    pressure = total_gradient * (reactor_length - z)

    return pressure


# Read ParaView pressure profile
def read_pressure_profile(file_path):

    with open(file_path, encoding="utf-8-sig") as file:

        reader = csv.DictReader(file)

        columns = reader.fieldnames

        if "pressure_Pa" not in columns:

            raise ValueError(
                f"Pressure column not found. Columns: {columns}"
            )

        z_values = []
        pressure_values = []

        for row in reader:

            # Skip invalid sampling points
            if "vtkValidPointMask" in row:

                if float(row["vtkValidPointMask"]) == 0:
                    continue

            # Actual axial coordinate
            if "Points:2" in row:

                z = float(row["Points:2"])

            elif "arc_length" in row:

                # Sampling line starts at z = 0.001 m
                z = float(row["arc_length"]) + 0.001

            else:

                raise ValueError(
                    "Axial coordinate column not found."
                )

            pressure = float(row["pressure_Pa"])

            if np.isfinite(z) and np.isfinite(pressure):

                z_values.append(z)
                pressure_values.append(pressure)

    z_values = np.array(z_values)
    pressure_values = np.array(pressure_values)

    if len(z_values) < 2:

        raise ValueError("Insufficient valid sampling points.")

    sorting_indices = np.argsort(z_values)

    z_values = z_values[sorting_indices]

    pressure_values = pressure_values[sorting_indices]

    if z_values.min() < -1e-6 or z_values.max() > reactor_length + 1e-6:

        raise ValueError("Sampling points outside reactor domain.")

    return z_values, pressure_values


# Operating conditions
operating_conditions = {
    150: 0.05035,
    300: 0.10070
}


# Store results
summary_results = []
profile_results = []


# Create comparison figure
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

colors = {
    150: "tab:blue",
    300: "tab:red"
}


print("\nAXIAL PRESSURE PROFILE VERIFICATION")
print("-----------------------------------")


for flow_L_h, velocity in operating_conditions.items():

    file_path = (
        paraview_directory
        / f"{flow_L_h}Lh_axial_pressure_profile.csv"
    )

    z, pressure_cfd = read_pressure_profile(file_path)

    pressure_ergun = analytical_pressure(z, velocity)


    # Pressure deviations
    pressure_error = pressure_cfd - pressure_ergun

    absolute_error = np.abs(pressure_error)


    # Statistical verification metrics
    MAE = np.mean(absolute_error)

    RMSE = np.sqrt(np.mean(pressure_error**2))

    maximum_error = np.max(absolute_error)


    # Analytical and CFD pressure gradients
    analytical_gradient = (
        analytical_pressure(0.0, velocity)
        / reactor_length
    )

    slope, intercept = np.polyfit(z, pressure_cfd, 1)

    cfd_gradient = -slope

    gradient_error = (
        abs(cfd_gradient - analytical_gradient)
        / analytical_gradient
        * 100
    )


    # Print results
    print(f"\nFlow rate: {flow_L_h} L/h")

    print(f"Sampling points: {len(z)}")

    print(f"MAE: {MAE:.6f} Pa")

    print(f"RMSE: {RMSE:.6f} Pa")

    print(f"Maximum absolute error: {maximum_error:.6f} Pa")

    print(
        f"Analytical pressure gradient: "
        f"{analytical_gradient:.6f} Pa/m"
    )

    print(
        f"CFD pressure gradient: "
        f"{cfd_gradient:.6f} Pa/m"
    )

    print(f"Pressure gradient error: {gradient_error:.6f} %")


    # Store statistical results
    summary_results.append({
        "flow_L_h": flow_L_h,
        "sampling_points": len(z),
        "MAE_Pa": MAE,
        "RMSE_Pa": RMSE,
        "maximum_error_Pa": maximum_error,
        "analytical_gradient_Pa_m": analytical_gradient,
        "CFD_gradient_Pa_m": cfd_gradient,
        "gradient_error_pct": gradient_error
    })


    # Store individual profile data
    for i in range(len(z)):

        profile_results.append({
            "flow_L_h": flow_L_h,
            "z_m": z[i],
            "pressure_CFD_Pa": pressure_cfd[i],
            "pressure_Ergun_Pa": pressure_ergun[i],
            "pressure_error_Pa": pressure_error[i]
        })


    # Plot pressure profiles
    axes[0].plot(
        z,
        pressure_cfd,
        color=colors[flow_L_h],
        linewidth=2,
        label=f"OpenFOAM — {flow_L_h} L/h"
    )

    axes[0].plot(
        z,
        pressure_ergun,
        color=colors[flow_L_h],
        linestyle="--",
        linewidth=1.5,
        label=f"Ergun — {flow_L_h} L/h"
    )


    # Plot absolute pressure error
    axes[1].plot(
        z,
        absolute_error,
        color=colors[flow_L_h],
        label=f"{flow_L_h} L/h"
    )


# Pressure profile plot settings
axes[0].set_xlabel("Axial position (m)")
axes[0].set_ylabel("Gauge pressure (Pa)")
axes[0].set_title("Axial Pressure Profiles")
axes[0].set_xlim(0, reactor_length)
axes[0].legend()
axes[0].grid(alpha=0.3)


# Error plot settings
axes[1].set_xlabel("Axial position (m)")
axes[1].set_ylabel("Absolute pressure error (Pa)")
axes[1].set_title("Pressure Profile Deviation")
axes[1].set_xlim(0, reactor_length)
axes[1].legend()
axes[1].grid(alpha=0.3)


fig.suptitle("OpenFOAM–Ergun Pressure Profile Verification")

fig.tight_layout()


# Save comparison figures
fig.savefig(
    output_directory / "axial_pressure_verification.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    output_directory / "axial_pressure_verification.pdf",
    bbox_inches="tight"
)

plt.close(fig)


# Export complete pressure comparison
with open(
    output_directory / "axial_pressure_comparison.csv",
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=profile_results[0].keys()
    )

    writer.writeheader()
    writer.writerows(profile_results)


# Export verification metrics
with open(
    output_directory / "axial_pressure_metrics.csv",
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=summary_results[0].keys()
    )

    writer.writeheader()
    writer.writerows(summary_results)


print("\nAXIAL PRESSURE VERIFICATION COMPLETED")

print(f"Results saved to: {output_directory}")