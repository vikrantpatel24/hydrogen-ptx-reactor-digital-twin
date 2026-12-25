"""
Phase 1: Run the complete numerical reactor model.
"""

import numpy as np
from pathlib import Path
from reactor_solver import solve_reactor, physical_checks
from energy_balance import U_overall
from validation import conversion_comparison
from visualization import (export_results, plot_profiles, plot_validation,
                           plot_temperature_comparison)


def main():
    # Project output path (independent of current working directory)
    output_directory = Path(__file__).resolve().parents[2] / "results" / "phase1"
    output_directory.mkdir(parents=True, exist_ok=True)

    print("HYDROGEN POWER-TO-X REACTOR DIGITAL TWIN")
    print("PHASE 1 - ONE-DIMENSIONAL REACTOR MODEL")
    print("-------------------------------------")
    print(f"Overall heat-transfer coefficient: {U_overall:.4f} W/(m²*K)")

    # Run both published reference cases without pressure drop
    cases = {}
    comparison_rows = []
    summary_rows = []
    for flow_L_h in [300, 150]:
        for model in ["wall_cooled", "ergun_sensitivity", "isothermal"]:
            name = f"{flow_L_h}Lh_{model}"
            solution = solve_reactor(flow_L_h, use_ergun=(model == "ergun_sensitivity"),
                                     isothermal=(model == "isothermal"))
            atom_error, mass_error, energy_error = physical_checks(solution)

            # Outlet conversion
            X_CO2 = (solution.y[0, 0] - solution.y[0, -1]) / solution.y[0, 0]
            max_T_C = np.max(solution.y[4]) - 273.15
            hotspot_position = solution.t[np.argmax(solution.y[4])]
            delta_p = solution.y[5, 0] - solution.y[5, -1]

            print(f"\n{flow_L_h} L/h - {model}")
            print(f"CO2 Conversion: {100 * X_CO2:.4f} %")
            print(f"Outlet CH4 molar flow: {solution.y[2, -1]:.8e} mol/s")
            print(f"Maximum temperature (bed mean): {max_T_C:.4f} °C")
            print(f"Hotspot position: {hotspot_position:.4f} m")
            print(f"Pressure drop: {delta_p:.4f} Pa")
            print(f"Maximum atom balance error: {atom_error:.3e} mol atoms/s")
            print(f"Maximum mass balance error: {mass_error:.3e} kg/s")
            print(f"Maximum energy balance error: {energy_error:.3e} W")
            print("Physical consistency checks passed.")

            if model == "wall_cooled":
                experiment, paper_model, error_pp = conversion_comparison(flow_L_h, X_CO2)
                print(f"Measured conversion: {100 * experiment:.2f} %")
                print(f"Published 2D conversion: {100 * paper_model:.2f} %")
                print(f"1D minus experiment: {error_pp:+.4f} percentage points")
                comparison_rows.append([flow_L_h, X_CO2, experiment, paper_model, error_pp])

                # Numerical convergence check (tighter tolerance and smaller step)
                refined = solve_reactor(flow_L_h, rtol=1e-9, max_step=0.0025)
                physical_checks(refined)
                conversion_refined = 1 - refined.y[0, -1] / refined.y[0, 0]
                max_difference_pp = 100 * abs(X_CO2 - conversion_refined)
                temperature_difference_K = np.max(np.abs(solution.y[4] - refined.y[4]))
                print(f"Refinement conversion difference: {max_difference_pp:.3e} pp")
                print(f"Refinement max temperature difference: {temperature_difference_K:.3e} K")
                assert max_difference_pp < 0.01 and temperature_difference_K < 0.01

            summary_rows.append((name, X_CO2, max_T_C, hotspot_position, delta_p,
                                 solution.y[2,-1], atom_error, mass_error, energy_error))
            cases[name] = solution
            export_results(solution, output_directory, name)

    # Save experimental comparison without fabricated data
    np.savetxt(output_directory / "experimental_conversion_comparison.csv",
               comparison_rows, delimiter=",", comments="",
               header="flow_L_h,conversion_1D,conversion_measured,conversion_published_2D,error_percentage_points",
               fmt="%.10g")

    import csv
    with open(output_directory / "case_summary.csv", "w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["case", "X_CO2", "T_max_C", "hotspot_z_m", "pressure_drop_Pa",
                         "CH4_out_mol_s", "atom_error_mol_s", "mass_error_kg_s", "energy_error_W"])
        writer.writerows(summary_rows)

    plot_profiles(cases, output_directory)
    plot_validation(comparison_rows, output_directory)
    plot_temperature_comparison(cases, output_directory)
    print("\nPHASE 1 NUMERICAL MODEL COMPLETED")
    print(f"Results saved to: {output_directory}")
    print("Comparison is preliminary; 1D bed-average temperatures are not centerline measurements.")


if __name__ == "__main__":
    main()
