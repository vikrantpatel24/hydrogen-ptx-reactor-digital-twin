"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Preliminary experimental validation
Reference: Martinez Molina, Kern & Jess (2016), Figure 4a and 4c
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reactor_grid_2d import n_radial_cells
from reactor_solver_2d import solve_reactor_2d, physical_checks_2d
from validation import experimental_results


def save_csv(path, rows):

    with open(path, "w", newline="", encoding="utf-8") as file:

        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():

    project_directory = Path(__file__).resolve().parents[2]

    output_directory = project_directory / "results" / "phase2"

    output_directory.mkdir(parents=True, exist_ok=True)

    # Approximate experimental points from the published figure
    data_path = (
        project_directory / "data" / "experimental"
        / "figure4_axial_temperature_approx.csv"
    )

    experiment = np.genfromtxt(
        data_path,
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8"
    )

    n = n_radial_cells

    assert n == 20, "Use the selected 20-cell radial grid."

    point_results = []
    summary = []

    fig, axes = plt.subplots(
        1, 2, figsize=(12, 4.8),
        sharey=True, layout="constrained"
    )

    for ax, flow_L_h in zip(axes, [300, 150]):

        print(f"Validating {flow_L_h} L/h...", flush=True)

        solution = solve_reactor_2d(flow_L_h)

        physical_checks_2d(solution)

        # 2D centerline temperature from radial symmetry
        temperature = solution.y[4*n:5*n]

        T_centerline_C = (
            (9*temperature[0] - temperature[1]) / 8 - 273.15
        )

        z_model = solution.t

        # Overall conversion from summed annular molar flows
        flows = solution.y[:4*n].reshape(n, 4, -1)

        CO2_total = np.sum(flows[:, 0, :], axis=0)

        conversion_2d = 100 * (
            1 - CO2_total[-1] / CO2_total[0]
        )

        # Read original 1D wall-cooled solution
        data_1d = np.genfromtxt(
            project_directory / "results" / "phase1"
            / f"{flow_L_h}Lh_wall_cooled.csv",
            delimiter=",",
            names=True
        )

        conversion_1d = 100 * data_1d["X_CO2"][-1]

        measured_X, published_X = experimental_results[flow_L_h]

        measured_X *= 100
        published_X *= 100

        # Experimental temperature data
        selected = experiment[
            experiment["flow_L_h"] == flow_L_h
        ]

        assert len(selected) > 0

        z_exp = selected["z_m_approx"]
        T_exp = selected["centerline_T_C_approx"]

        assert np.all(np.isfinite(z_exp))
        assert np.all(np.isfinite(T_exp))

        assert np.all(
            (z_exp >= z_model[0]) & (z_exp <= z_model[-1])
        )

        # Interpolate prediction at experimental positions
        T_pred = np.interp(z_exp, z_model, T_centerline_C)

        # Signed temperature error
        error = T_pred - T_exp

        # Statistical error metrics
        MAE = np.mean(np.abs(error))

        RMSE = np.sqrt(np.mean(error**2))

        mean_bias = np.mean(error)

        max_error = np.max(np.abs(error))

        # Individual temperature comparisons
        for point, predicted, deviation in zip(
            selected, T_pred, error
        ):

            point_results.append({
                "flow_L_h": flow_L_h,
                "z_m_approx": point["z_m_approx"],
                "experimental_T_C_approx":
                    point["centerline_T_C_approx"],
                "predicted_centerline_T_C": predicted,
                "signed_error_K": deviation,
                "source": point["source"],
                "method": point["method"]
            })

        # Model peak and highest selected experimental point
        i_model = np.argmax(T_centerline_C)
        i_exp = np.argmax(T_exp)

        summary.append({
            "flow_L_h": flow_L_h,
            "number_of_experimental_points": len(z_exp),
            "temperature_MAE_K": MAE,
            "temperature_RMSE_K": RMSE,
            "temperature_mean_bias_K": mean_bias,
            "temperature_max_abs_error_K": max_error,

            "model_peak_centerline_C":
                T_centerline_C[i_model],

            "model_peak_z_m":
                z_model[i_model],

            "highest_selected_experimental_T_C_approx":
                T_exp[i_exp],

            "highest_selected_experimental_z_m_approx":
                z_exp[i_exp],

            "model_conversion_1D_pct": conversion_1d,
            "model_conversion_2D_pct": conversion_2d,
            "measured_conversion_pct": measured_X,
            "published_2D_conversion_pct": published_X,

            "model_1D_conversion_error_pp":
                conversion_1d - measured_X,

            "model_2D_conversion_error_pp":
                conversion_2d - measured_X
        })

        # Experimental centerline comparison
        ax.plot(
            z_model, T_centerline_C,
            linewidth=2,
            label="Python 2D centerline"
        )

        ax.plot(
            data_1d["z_m"], data_1d["T_C"],
            "--",
            label="Python 1D bed mean"
        )

        ax.scatter(
            z_exp, T_exp,
            color="black",
            marker="o",
            label="Experiment (approx.)",
            zorder=3
        )

        ax.set_title(f"{flow_L_h} L/h")
        ax.set_xlabel("Axial position (m)")
        ax.grid(alpha=0.25)

    axes[0].set_ylabel("Temperature (°C)")
    axes[0].legend(fontsize=9)

    fig.suptitle(
        "Axial temperature comparison with published measurements"
    )

    fig.savefig(
        output_directory / "centerline_validation_2d.png",
        dpi=300
    )

    plt.close(fig)

    # Outlet conversion comparison
    fig, ax = plt.subplots(
        figsize=(8, 5),
        layout="constrained"
    )

    positions = np.arange(len(summary))
    width = 0.19

    for offset, key, label in [

        (-1.5, "measured_conversion_pct", "Experiment"),
        (-0.5, "published_2D_conversion_pct", "Published 2D"),
        (0.5, "model_conversion_1D_pct", "Python 1D"),
        (1.5, "model_conversion_2D_pct", "Python 2D")

    ]:

        bars = ax.bar(
            positions + offset*width,
            [row[key] for row in summary],
            width,
            label=label
        )

        ax.bar_label(
            bars, fmt="%.2f", fontsize=8, padding=2
        )

    ax.set_xticks(
        positions,
        [f"{row['flow_L_h']} L/h" for row in summary]
    )

    ax.set_ylabel("Outlet CO2 conversion (%)")
    ax.set_ylim(0, 115)
    ax.legend(loc="lower center", ncol=2)
    ax.grid(axis="y", alpha=0.25)

    fig.savefig(
        output_directory / "conversion_validation_2d.png",
        dpi=300
    )

    plt.close(fig)

    # Export validation results
    save_csv(
        output_directory / "temperature_validation_points_2d.csv",
        point_results
    )

    save_csv(
        output_directory / "validation_metrics_2d.csv",
        summary
    )

    print("\nPRELIMINARY EXPERIMENTAL VALIDATION")

    for row in summary:

        print(f"\n{row['flow_L_h']} L/h")

        print(f"Temperature MAE: {row['temperature_MAE_K']:.4f} K")

        print(f"Temperature RMSE: {row['temperature_RMSE_K']:.4f} K")

        print(f"Temperature mean bias: {row['temperature_mean_bias_K']:+.4f} K")

        print(f"Maximum absolute temperature error: {row['temperature_max_abs_error_K']:.4f} K")

        print(f"Peak modeled centerline: {row['model_peak_centerline_C']:.4f} °C")

        print(f"Model hotspot position: {row['model_peak_z_m']:.4f} m")

        print(f"Highest selected experimental point: {row['highest_selected_experimental_T_C_approx']:.2f} °C")

        print(f"Position of that selected point: {row['highest_selected_experimental_z_m_approx']:.4f} m")

        print(f"Measured conversion: {row['measured_conversion_pct']:.2f} %")

        print(f"Published 2D conversion: {row['published_2D_conversion_pct']:.2f} %")

        print(f"Python 1D conversion: {row['model_conversion_1D_pct']:.4f} %")

        print(f"Python 2D conversion: {row['model_conversion_2D_pct']:.4f} %")

        print(f"2D conversion error: {row['model_2D_conversion_error_pp']:+.4f} pp")

    print("\nComparison complete. Temperature points are visual estimates.")

    print("1D bed mean is shown for context, not scored against centerline measurements.")

    print(f"Results saved to: {output_directory}")


if __name__ == "__main__":

    main()