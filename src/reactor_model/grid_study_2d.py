
"""
Hydrogen Power-to-X Reactor Digital Twin
Phase 2: Radial Grid Independence Study
"""

from pathlib import Path
import os
import sys
import json
import csv
import subprocess
import numpy as np


def run_single_grid():

    from reactor_grid_2d import (
        n_radial_cells,
        dr
    )

    from reactor_solver_2d import (
        solve_reactor_2d,
        physical_checks_2d
    )

    n = n_radial_cells

    results = []

    for flow_L_h in [300, 150]:

        # Solve the reactor model
        solution = solve_reactor_2d(flow_L_h)

        # Verify physical conservation
        physical_checks_2d(solution)

        # Extract species flow rates
        flows = solution.y[:4*n].reshape(n, 4, -1)

        # Extract temperature field
        temperature = solution.y[4*n:5*n]

        # Total CO2 molar flow rate
        CO2_total = np.sum(flows[:, 0, :], axis=0)

        # Axial CO2 conversion profile
        conversion = 100 * (
            1 - CO2_total / CO2_total[0]
        )

        # Estimate centerline temperature using
        # quadratic extrapolation and radial symmetry
        centerline = (
            9 * temperature[0] - temperature[1]
        ) / 8 - 273.15

        # Determine hotspot position
        peak_index = np.argmax(centerline)

        # Store numerical results
        results.append({
            "flow_L_h": flow_L_h,
            "radial_cells": n,
            "dr_mm": 1000 * dr,

            "outlet_conversion_pct":
                float(conversion[-1]),

            "peak_centerline_C":
                float(centerline[peak_index]),

            "hotspot_z_m":
                float(solution.t[peak_index]),

            "wall_heat_W":
                float(solution.y[-1, -1]),

            "conversion_profile":
                conversion.tolist(),

            "centerline_profile":
                centerline.tolist()
        })

    # Transfer results to the main grid study
    print(
        "GRID_STUDY_RESULT=" + json.dumps(results)
    )


def main():

    # Radial grid configurations
    grid_sizes = [10, 20, 40, 80]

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

    results = []

    # Simulate each radial grid in a separate process
    for n in grid_sizes:

        print(
            f"Solving grid with {n} radial cells...",
            flush=True
        )

        # Configure radial resolution
        env = os.environ.copy()

        env["PTX_RADIAL_CELLS"] = str(n)

        env["OPENBLAS_NUM_THREADS"] = "1"

        env["PYTHONIOENCODING"] = "utf-8"

        # Execute simulation
        completed = subprocess.run(
            [
                sys.executable,
                str(Path(__file__).resolve()),
                "--worker"
            ],
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8"
        )

        # Check simulation status
        if completed.returncode != 0:

            raise RuntimeError(
                completed.stdout + completed.stderr
            )

        # Extract numerical results
        marker = "GRID_STUDY_RESULT="

        line = next(
            line
            for line in completed.stdout.splitlines()
            if line.startswith(marker)
        )

        results.extend(
            json.loads(line[len(marker):])
        )

    # Compare each grid with the finest grid
    rows = []

    for case in results:

        # Select reference grid
        ref = next(
            r for r in results
            if r["flow_L_h"] == case["flow_L_h"]
            and r["radial_cells"] == max(grid_sizes)
        )

        # Store scalar engineering quantities
        row = {
            k: v
            for k, v in case.items()
            if k not in [
                "conversion_profile",
                "centerline_profile"
            ]
        }

        # Outlet conversion deviation
        row["outlet_conversion_difference_pp"] = abs(
            case["outlet_conversion_pct"]
            - ref["outlet_conversion_pct"]
        )

        # Maximum axial conversion profile deviation
        row["max_conversion_profile_difference_pp"] = float(
            np.max(np.abs(
                np.array(case["conversion_profile"])
                - np.array(ref["conversion_profile"])
            ))
        )

        # Maximum centerline temperature deviation
        row["max_centerline_profile_difference_K"] = float(
            np.max(np.abs(
                np.array(case["centerline_profile"])
                - np.array(ref["centerline_profile"])
            ))
        )

        rows.append(row)

    # Export grid study results
    with open(
        output_directory / "radial_grid_study.csv",
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0])
        )

        writer.writeheader()

        writer.writerows(rows)

    # Display numerical results
    print("\nRADIAL GRID SENSITIVITY STUDY")

    print(
        "Flow | Cells | Outlet X (%) | "
        "Peak centerline (C) | Max profile diff (K)"
    )

    for row in rows:

        print(
            f"{row['flow_L_h']:4d} | "
            f"{row['radial_cells']:5d} | "
            f"{row['outlet_conversion_pct']:12.6f} | "
            f"{row['peak_centerline_C']:18.6f} | "
            f"{row['max_centerline_profile_difference_K']:20.6f}"
        )

    print(
        f"\nResults saved to: "
        f"{output_directory / 'radial_grid_study.csv'}"
    )


if __name__ == "__main__":

    if "--worker" in sys.argv:

        run_single_grid()

    else:

        main()
