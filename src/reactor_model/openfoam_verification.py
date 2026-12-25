"""
Hydrogen Power-to-X Reactor Digital Twin

Phase 3: OpenFOAM Pressure Drop Verification

Comparison of Darcy-Forchheimer CFD results
with the analytical Ergun equation.
"""

import re
import csv
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path


# Project directories
project_directory = Path(__file__).resolve().parents[2]

output_directory = project_directory / "results" / "phase3"
log_directory = output_directory / "logs"

output_directory.mkdir(parents=True, exist_ok=True)


# Physical properties used in OpenFOAM cases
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


# Analytical Ergun pressure drop
def ergun_pressure_drop(superficial_velocity):

    viscous_pressure_drop = (
        dynamic_viscosity
        * darcy_coefficient
        * superficial_velocity
        * reactor_length
    )

    inertial_pressure_drop = (
        0.5
        * rho_mix
        * forchheimer_coefficient
        * superficial_velocity**2
        * reactor_length
    )

    total_pressure_drop = (
        viscous_pressure_drop
        + inertial_pressure_drop
    )

    return total_pressure_drop


# Read OpenFOAM simulation log
def read_openfoam_log(log_path):

    log_text = log_path.read_text(encoding="utf-8")

    inlet_pressure = re.findall(
        r"areaAverage\(inlet\) of p = ([-+0-9.eE]+)",
        log_text
    )

    outlet_pressure = re.findall(
        r"areaAverage\(outlet\) of p = ([-+0-9.eE]+)",
        log_text
    )

    iterations = re.findall(
        r"SIMPLE solution converged in (\d+) iterations",
        log_text
    )

    if not inlet_pressure or not outlet_pressure:
        raise ValueError(f"Pressure data missing: {log_path}")

    if not iterations:
        raise ValueError(f"Simulation not converged: {log_path}")

    p_inlet = float(inlet_pressure[-1])
    p_outlet = float(outlet_pressure[-1])

    # Convert kinematic pressure to physical pressure
    pressure_drop = rho_mix * (p_inlet - p_outlet)

    return pressure_drop, int(iterations[-1])


# Experimental operating conditions
operating_conditions = {
    150: 0.05035,
    300: 0.10070
}


results = []

print("\nOPENFOAM PRESSURE DROP VERIFICATION")
print("----------------------------------")

print(f"Darcy coefficient: {darcy_coefficient:.4f} 1/m²")
print(f"Forchheimer coefficient: {forchheimer_coefficient:.4f} 1/m")


# Compare analytical and CFD results
for flow_L_h, velocity in operating_conditions.items():

    log_path = log_directory / f"{flow_L_h}Lh_simpleFoam.log"

    pressure_drop_cfd, iterations = read_openfoam_log(log_path)

    pressure_drop_ergun = ergun_pressure_drop(velocity)

    relative_error = (
        abs(pressure_drop_cfd - pressure_drop_ergun)
        / pressure_drop_ergun
        * 100
    )

    # Numerical verification criterion
    status = "PASSED" if relative_error < 1.0 else "FAILED"

    print(f"\nFlow rate: {flow_L_h} L/h")
    print(f"Superficial velocity: {velocity:.5f} m/s")
    print(f"SIMPLE iterations: {iterations}")
    print(f"Analytical pressure drop: {pressure_drop_ergun:.4f} Pa")
    print(f"CFD pressure drop: {pressure_drop_cfd:.4f} Pa")
    print(f"Relative error: {relative_error:.4f} %")
    print(f"Verification: {status}")

    results.append({
        "flow_L_h": flow_L_h,
        "superficial_velocity_m_s": velocity,
        "iterations": iterations,
        "ergun_pressure_drop_Pa": pressure_drop_ergun,
        "cfd_pressure_drop_Pa": pressure_drop_cfd,
        "relative_error_pct": relative_error,
        "status": status
    })


# Export verification results
csv_path = output_directory / "pressure_drop_verification.csv"

with open(csv_path, "w", newline="", encoding="utf-8") as file:

    writer = csv.DictWriter(
        file,
        fieldnames=results[0].keys()
    )

    writer.writeheader()
    writer.writerows(results)


# Extract plotting data
flow_rates = [row["flow_L_h"] for row in results]

pressure_ergun = [
    row["ergun_pressure_drop_Pa"] for row in results
]

pressure_cfd = [
    row["cfd_pressure_drop_Pa"] for row in results
]

relative_errors = [
    row["relative_error_pct"] for row in results
]


# Pressure drop comparison
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

x = np.arange(len(flow_rates))
width = 0.35

axes[0].bar(
    x - width / 2,
    pressure_ergun,
    width,
    label="Analytical Ergun"
)

axes[0].bar(
    x + width / 2,
    pressure_cfd,
    width,
    label="OpenFOAM CFD"
)

axes[0].set_xticks(x)
axes[0].set_xticklabels(flow_rates)
axes[0].set_xlabel("Reference flow rate (L/h)")
axes[0].set_ylabel("Pressure drop (Pa)")
axes[0].set_title("Pressure Drop Comparison")
axes[0].legend()
axes[0].grid(axis="y", alpha=0.3)


# Relative error comparison
bars = axes[1].bar(
    x,
    relative_errors,
    width=0.45,
    color="steelblue"
)

axes[1].set_xticks(x)
axes[1].set_xticklabels(flow_rates)
axes[1].set_xlabel("Reference flow rate (L/h)")
axes[1].set_ylabel("Absolute relative error (%)")
axes[1].set_title("CFD Verification Error")
axes[1].bar_label(bars, fmt="%.4f%%", padding=3)
axes[1].set_ylim(0, max(relative_errors) * 1.3)
axes[1].grid(axis="y", alpha=0.3)


fig.suptitle("Isothermal Packed-Bed Reactor Verification")

fig.tight_layout()

fig.savefig(
    output_directory / "pressure_drop_verification.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    output_directory / "pressure_drop_verification.pdf",
    bbox_inches="tight"
)

plt.close(fig)


print("\nOPENFOAM VERIFICATION COMPLETED")
print(f"Results saved to: {output_directory}")