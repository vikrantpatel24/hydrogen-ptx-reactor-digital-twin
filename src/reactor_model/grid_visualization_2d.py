
"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Radial Grid Convergence Visualization
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Results directory
results_directory = (
    Path(__file__).resolve().parents[2]
    / "results"
    / "phase2"
)

# Load grid study results
data = np.genfromtxt(
    results_directory / "radial_grid_study.csv",
    delimiter=",",
    names=True
)

# Create scientific plots
fig, axes = plt.subplots(
    2, 2,
    figsize=(12, 8),
    layout="constrained"
)

for flow_L_h in [300, 150]:

    # Select operating condition
    case = data[data["flow_L_h"] == flow_L_h]

    # Sort according to radial grid resolution
    case = np.sort(case, order="radial_cells")

    cells = case["radial_cells"]

    label = f"{flow_L_h} L/h"

    linestyle = "-" if flow_L_h == 300 else "--"

    marker = "o" if flow_L_h == 300 else "s"

    # Plot 1: Peak centerline temperature
    axes[0, 0].plot(
        cells,
        case["peak_centerline_C"],
        marker=marker,
        linestyle=linestyle,
        label=label
    )

    # Plot 2: Outlet CO2 conversion
    axes[0, 1].plot(
        cells,
        case["outlet_conversion_pct"],
        marker=marker,
        linestyle=linestyle,
        label=label
    )

    # Exclude zero reference-grid error on logarithmic axes
    non_reference = cells < np.max(cells)

    # Plot 3: Maximum temperature profile deviation
    axes[1, 0].semilogy(
        cells[non_reference],
        case["max_centerline_profile_difference_K"][
            non_reference
        ],
        marker=marker,
        linestyle=linestyle,
        label=label
    )

    # Plot 4: Maximum conversion profile deviation
    axes[1, 1].semilogy(
        cells[non_reference],
        case["max_conversion_profile_difference_pp"][
            non_reference
        ],
        marker=marker,
        linestyle=linestyle,
        label=label
    )

# Plot labels and titles
axes[0, 0].set_title("Peak Centerline Temperature")
axes[0, 0].set_ylabel("Temperature (°C)")

axes[0, 1].set_title("Outlet CO2 Conversion")
axes[0, 1].set_ylabel("Conversion (%)")

axes[1, 0].set_title("Temperature Profile Deviation")
axes[1, 0].set_ylabel("Maximum deviation (K)")

axes[1, 1].set_title("Conversion Profile Deviation")
axes[1, 1].set_ylabel("Maximum deviation (percentage points)")

# Common plot formatting
for ax in axes.flat:

    ax.set_xlabel("Number of radial cells")

    ax.set_xscale("log", base=2)

    ax.set_xticks(
        [10, 20, 40, 80],
        labels=["10", "20", "40", "80"]
    )

    ax.grid(True, which="both", alpha=0.3)

    ax.legend()

# Figure title
fig.suptitle(
    "Radial Grid Sensitivity Study",
    fontsize=15
)

# Export plots
fig.savefig(
    results_directory / "radial_grid_convergence.png",
    dpi=300
)

fig.savefig(
    results_directory / "radial_grid_convergence.pdf"
)

plt.close(fig)

print("Grid convergence plots generated successfully.")
print(f"Results saved to: {results_directory}")
