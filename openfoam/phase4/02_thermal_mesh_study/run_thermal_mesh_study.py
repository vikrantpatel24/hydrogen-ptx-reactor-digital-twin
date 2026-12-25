from pathlib import Path
import shutil
import subprocess
import csv
import re
import sys

# Project directories

root = Path.cwd()

baseline = root / "phase4/01_wall_cooled_nonreacting_300Lh_fluxCheck"
source = root / "phase3/04_mesh_study"
study = root / "phase4/02_thermal_mesh_study"

# Mesh configurations

cases = [
    ("radial_coarse", 10, 450, 135),
    ("radial_fine", 40, 450, 135),
    ("axial_coarse", 20, 225, 137),
    ("axial_fine", 20, 900, 136),
    ("combined_fine", 40, 900, 140)
]

# Thermal properties

k = 0.27
h_internal = 170.0
h_external = 2503.0
T_coolant = 445.15

h_wall = 1.0 / (1.0/h_internal + 1.0/h_external)

b = 0.01998096443

results = []

# Execute OpenFOAM commands

def run_command(command, case, logfile):

    with open(case / logfile, "w") as log:

        result = subprocess.run(
            command,
            cwd=case,
            stdout=log,
            stderr=subprocess.STDOUT
        )

    if result.returncode != 0:
        print((case / logfile).read_text()[-2000:])
        raise RuntimeError(f"Failed: {case.name}")

# Extract numerical results

def extract(pattern, text):
    return float(re.findall(pattern, text)[-1])

def collect_results(name, case, nr, nz):

    run_command(
        ["postProcess", "-func", "fieldMinMax(T)", "-latestTime"],
        case,
        "log.minMax"
    )

    run_command(
        [sys.executable, "thermal_energy_balance.py"],
        case,
        "log.energyBalancePython"
    )

    thermal_log = (case / "log.scalarTransportFoam").read_text()
    minmax_log = (case / "log.minMax").read_text()
    energy_log = (case / "log.energyBalancePython").read_text()

    outlet_T = extract(
        r"areaAverage\(outlet\) of T = ([-+0-9.eE]+)",
        thermal_log
    )

    bed_T = extract(
        r"volAverage\(region0\) of T = ([-+0-9.eE]+)",
        thermal_log
    )

    wall_heat = extract(
        r"reactorWall\s+Convection:.*?\n\s*Conduction:\s*([-+0-9.eE]+)",
        energy_log
    )

    results.append({
        "case": name,
        "radial_cells": nr,
        "axial_cells": nz,
        "total_cells": nr*nz,
        "T_min_K": extract(r"min\(T\) = ([-+0-9.eE]+)", minmax_log),
        "T_max_K": extract(r"max\(T\) = ([-+0-9.eE]+)", minmax_log),
        "T_outlet_K": outlet_T,
        "T_bed_K": bed_T,
        "T_bed_excess_K": bed_T - T_coolant,
        "wall_heat_W": wall_heat,
        "energy_error_percent": extract(
            r"Energy imbalance:\s*([-+0-9.eE]+)",
            energy_log
        )
    })

# Collect existing baseline results

print("Collecting baseline results...", flush=True)

collect_results("baseline", baseline, 20, 450)

# Read the verified baseline files

T_template = (baseline / "0/T").read_text()

energy_template = (
    baseline / "thermal_energy_balance.py"
).read_text()

# Run the remaining five cases

for name, nr, nz, iteration in cases:

    print(f"\nRunning {name}: {nr} x {nz}", flush=True)

    source_case = source / name
    case = study / name

    for folder in ["0", "constant", "system"]:
        (case / folder).mkdir(parents=True, exist_ok=True)

    # Reuse the exact pressure-corrected solution

    shutil.copytree(
        source_case / "constant/polyMesh",
        case / "constant/polyMesh",
        dirs_exist_ok=True
    )

    for field in ["U", "phi"]:
        shutil.copy2(
            source_case / str(iteration) / field,
            case / "0" / field
        )

    # Reuse thermal dictionaries

    shutil.copy2(
        baseline / "constant/transportProperties",
        case / "constant/transportProperties"
    )

    for filename in ["controlDict", "fvSchemes", "fvSolution"]:
        shutil.copy2(
            baseline / "system" / filename,
            case / "system" / filename
        )

    # Recalculate Robin wall boundary coefficient

    a = b * (nr - 1) / nr

    delta = b - (2/3)*(b**3-a**3)/(b**2-a**2)

    fraction = h_wall*delta / (k + h_wall*delta)

    T_new = re.sub(
        r"valueFraction\s+uniform\s+[-+0-9.eE]+;",
        f"valueFraction uniform {fraction:.12f};",
        T_template
    )

    (case / "0/T").write_text(T_new)

    # Adapt energy balance calculations to mesh resolution

    energy_code = energy_template.replace(
        'read_values(T_text, "internalField", 9000)',
        f'read_values(T_text, "internalField", {nr*nz})'
    )

    energy_code = energy_code.replace(
        "delta_inlet = 0.9 / (2 * 450)",
        f"delta_inlet = 0.9 / (2 * {nz})"
    )

    energy_code = energy_code.replace(
        "a = b * 19 / 20",
        f"a = b * {nr-1} / {nr}"
    )

    (case / "thermal_energy_balance.py").write_text(energy_code)

    print(f"Wall valueFraction = {fraction:.9f}", flush=True)

    run_command(
        ["scalarTransportFoam"],
        case,
        "log.scalarTransportFoam"
    )

    collect_results(name, case, nr, nz)

    print(f"{name}: completed", flush=True)

# Compare against the finest mesh

reference = next(
    row for row in results if row["case"] == "combined_fine"
)

for row in results:

    row["wall_heat_deviation_percent"] = 100 * abs(
        row["wall_heat_W"] - reference["wall_heat_W"]
    ) / reference["wall_heat_W"]

    row["bed_excess_deviation_percent"] = 100 * abs(
        row["T_bed_excess_K"] - reference["T_bed_excess_K"]
    ) / reference["T_bed_excess_K"]

# Save results

output = study / "thermal_mesh_study_summary.csv"

with open(output, "w", newline="") as file:

    writer = csv.DictWriter(file, fieldnames=results[0].keys())

    writer.writeheader()
    writer.writerows(results)

print("\nTHERMAL MESH STUDY COMPLETED\n")

print(f'{"Case":<18} {"Cells":>8} {"Tbed [K]":>12} '
      f'{"Qwall [W]":>12} {"Qwall dev %":>12} {"Energy err %":>14}')

for r in results:

    print(
        f'{r["case"]:<18} '
        f'{r["total_cells"]:>8} '
        f'{r["T_bed_K"]:>12.6f} '
        f'{r["wall_heat_W"]:>12.8f} '
        f'{r["wall_heat_deviation_percent"]:>12.5f} '
        f'{r["energy_error_percent"]:>14.8f}'
    )

print(f"\nResults saved to: {output}")
