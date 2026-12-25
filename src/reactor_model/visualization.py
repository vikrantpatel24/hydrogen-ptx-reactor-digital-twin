"""
Scientific plots and CSV exports.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reactor_parameters import coolant_Temperature_K
from species_balance import gas_properties


def export_results(solution, output_directory, case_name):
    z = solution.t
    flows = solution.y[:4]
    Temperature_K = solution.y[4]
    pressure = solution.y[5]
    heat_removed = solution.y[6]
    conversion = (flows[0, 0] - flows[0]) / flows[0, 0]
    mole_fractions = flows / np.sum(flows, axis=0)

    properties = [gas_properties(flows[:, i], Temperature_K[i], pressure[i])
                  for i in range(len(z))]
    concentrations = np.array([p[0] for p in properties])
    volumes = np.array([p[1] for p in properties])
    density = np.array([p[2] for p in properties])
    velocity = np.array([p[3] for p in properties])

    data = np.column_stack((z, flows.T, mole_fractions.T, concentrations,
                           Temperature_K, Temperature_K - 273.15, pressure,
                           conversion, volumes, density, velocity, heat_removed))
    header = ("z_m,n_dot_CO2_mol_s,n_dot_H2_mol_s,n_dot_CH4_mol_s,n_dot_H2O_mol_s,"
              "y_CO2,y_H2,y_CH4,y_H2O,C_CO2_mol_m3,C_H2_mol_m3,C_CH4_mol_m3,C_H2O_mol_m3,"
              "T_K,T_C,pressure_Pa,X_CO2,flow_m3_s,density_kg_m3,velocity_m_s,heat_removed_W")
    np.savetxt(output_directory / f"{case_name}.csv", data, delimiter=",",
               header=header, comments="", fmt="%.10e")


def plot_profiles(cases, output_directory):
    # Per-case species flow, composition, temperature, conversion and pressure.
    for case_name, solution in cases.items():
        z = solution.t
        flows = solution.y[:4]
        Temperature_C = solution.y[4] - 273.15
        conversion = (flows[0, 0] - flows[0]) / flows[0, 0]
        mole_fractions = flows / np.sum(flows, axis=0)

        fig, axes = plt.subplots(2, 3, figsize=(13, 7.5), constrained_layout=True)
        for i, species in enumerate(["CO2", "H2", "CH4", "H2O"]):
            axes[0, 0].plot(z, 1000 * flows[i], label=species)
            axes[0, 1].plot(z, 100 * mole_fractions[i], label=species)
        axes[0, 0].set_ylabel("Molar flow (mmol/s)")
        axes[0, 1].set_ylabel("Mole fraction (%)")
        axes[0, 0].legend()
        axes[0, 1].legend()
        axes[0, 2].plot(z, 100 * conversion)
        axes[0, 2].set_ylabel("CO2 conversion (%)")
        axes[1, 0].plot(z, Temperature_C, label="1D bed mean")
        axes[1, 0].axhline(coolant_Temperature_K - 273.15, linestyle="--", label="Coolant")
        axes[1, 0].set_ylabel("Temperature (°C)")
        axes[1, 0].legend()
        axes[1, 1].plot(z, (solution.y[5, 0] - solution.y[5]) / 100)
        axes[1, 1].set_ylabel("Pressure loss (mbar)")
        axes[1, 2].plot(z, solution.y[6])
        axes[1, 2].set_ylabel("Cumulative removed heat (W)")
        for ax in axes.flat:
            ax.set_xlabel("Axial position (m)")
            ax.grid(alpha=0.25)
        fig.suptitle(case_name.replace("_", " "))
        fig.savefig(output_directory / f"{case_name}.png", dpi=180)
        plt.close(fig)


def plot_validation(rows, output_directory):
    # Reported conversions only; do not treat paper's 2D values as experiments.
    values = np.array(rows)
    x = np.arange(len(values))
    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
    ax.bar(x - 0.24, 100 * values[:, 1], 0.24, label="1D model")
    ax.bar(x, 100 * values[:, 2], 0.24, label="Experiment (Fig. 4)")
    ax.bar(x + 0.24, 100 * values[:, 3], 0.24, label="Published 2D model")
    ax.set_xticks(x, [f"{v:.0f} L/h" for v in values[:, 0]])
    ax.set_ylabel("Outlet CO2 conversion (%)")
    ax.set_ylim(0, 108)
    ax.legend(loc="lower right")
    ax.grid(axis="y", alpha=0.25)
    fig.savefig(output_directory / "experimental_conversion_comparison.png", dpi=180)
    plt.close(fig)


def plot_temperature_comparison(cases, output_directory):
    # The measurements are centerline temperatures, while the 1D model
    # predicts a bed-mean temperature; differences are qualitative only.
    from pathlib import Path
    data_path = (Path(__file__).resolve().parents[2] / "data" / "experimental"
                 / "figure4_axial_temperature_approx.csv")
    data = np.genfromtxt(data_path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True, sharey=True)
    for ax, flow_L_h in zip(axes, [300, 150]):
        solution = cases[f"{flow_L_h}Lh_wall_cooled"]
        points = data[data["flow_L_h"] == flow_L_h]
        ax.plot(solution.t, solution.y[4] - 273.15, label="1D bed mean")
        ax.scatter(points["z_m_approx"], points["centerline_T_C_approx"], marker="s",
                   color="black", s=22, label="Measured centerline (approx.)")
        ax.axhline(coolant_Temperature_K - 273.15, ls="--", color="gray", label="Coolant")
        ax.set_title(f"{flow_L_h} L/h")
        ax.set_xlabel("Axial position (m)")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("Temperature (°C)")
    axes[0].legend(fontsize=8)
    fig.suptitle("Qualitative comparison: different spatial temperature definitions")
    fig.savefig(output_directory / "centerline_temperature_comparison.png", dpi=180)
    plt.close(fig)
