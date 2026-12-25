import csv
import math
from pathlib import Path

from thermal_energy_balance import (
    mesh, time, read_file, read_list,
    read_values, face_area,
    owners, patches, T_cells, phi_patches
)

# Cell geometry

n_cells = len(T_cells)

x = read_values(read_file(time / "Cx"), "internalField", n_cells)
y = read_values(read_file(time / "Cy"), "internalField", n_cells)
z = read_values(read_file(time / "Cz"), "internalField", n_cells)
V = read_values(read_file(time / "V"), "internalField", n_cells)

# Internal face fluxes and connectivity

neighbours = list(map(
    int, read_list(mesh / "neighbour").split()
))

phi_internal = read_values(
    read_file(time / "phi"),
    "internalField",
    len(neighbours)
)

output = Path("reference_input")
output.mkdir(exist_ok=True)

# Export cell data

with open(output / "cells.csv", "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "cell_id", "x", "y", "z",
        "volume", "T_openfoam"
    ])

    for i in range(n_cells):
        writer.writerow([
            i, x[i], y[i], z[i], V[i], T_cells[i]
        ])

# Export face data

from thermal_energy_balance import faces
import re

with open(output / "faces.csv", "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "face_id", "owner", "neighbour",
        "patch", "area", "distance",
        "phi", "direction"
    ])

    # Internal faces

    for f, n in enumerate(neighbours):

        p = owners[f]

        distance = math.sqrt(
            (x[n]-x[p])**2 +
            (y[n]-y[p])**2 +
            (z[n]-z[p])**2
        )

        direction = (
            "axial"
            if abs(z[n]-z[p]) > abs(x[n]-x[p])
            else "radial"
        )

        writer.writerow([
            f, p, n, "internal",
            face_area(faces[f]),
            distance,
            phi_internal[f],
            direction
        ])

    # Physical boundary faces

    for name in ["inlet", "outlet", "reactorWall"]:

        data = patches[name]

        count = int(re.search(
            r"nFaces\s+(\d+)", data
        ).group(1))

        start = int(re.search(
            r"startFace\s+(\d+)", data
        ).group(1))

        flux = read_values(
            phi_patches[name], "value", count
        )

        for j in range(count):

            f = start + j
            p = owners[f]

            if name == "inlet":
                distance = z[p]
                direction = "axial"

            elif name == "outlet":
                distance = 0.9 - z[p]
                direction = "axial"

            else:
                distance = 0.01998096443 - x[p]
                direction = "radial"

            writer.writerow([
                f, p, -1, name,
                face_area(faces[f]),
                distance,
                flux[j],
                direction
            ])

print("\nREFERENCE DATA EXPORT COMPLETED")
print(f"Cells: {n_cells}")
print(f"Internal faces: {len(neighbours)}")
print(f"Output: {output.resolve()}")
