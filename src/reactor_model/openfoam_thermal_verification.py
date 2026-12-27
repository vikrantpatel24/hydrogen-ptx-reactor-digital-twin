from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


# Directories

root = Path(__file__).resolve().parents[2]

output_directory = root / "results/phase4"
input_directory = output_directory / "reference_input"


# Physical properties

rho = 0.08850659
cp = 8380.0
k = 0.27

T_inlet = 465.15
T_coolant = 445.15

h_internal = 170.0
h_external = 2503.0

h_wall = 1 / (1/h_internal + 1/h_external)

theta_inlet = T_inlet - T_coolant


# Read CFD data

cells = np.genfromtxt(
    input_directory / "cells.csv",
    delimiter=",",
    names=True
)

with open(input_directory / "faces.csv") as file:
    faces = list(csv.DictReader(file))

n_cells = len(cells)

z = cells["z"]
volume = cells["volume"]

T_openfoam = cells["T_openfoam"]

assert np.array_equal(
    cells["cell_id"],
    np.arange(n_cells)
)


# Finite volume solver

def solve_temperature(axial_diffusion):

    rows = []
    columns = []
    coefficients = []

    rhs = np.zeros(n_cells)

    def add_coefficient(row, column, value):

        rows.append(row)
        columns.append(column)
        coefficients.append(value)


    for face in faces:

        p = int(face["owner"])
        n = int(face["neighbour"])

        area = float(face["area"])
        distance = float(face["distance"])
        phi = float(face["phi"])

        patch = face["patch"]
        direction = face["direction"]

        # Convective coefficient

        F = rho * cp * phi

        # Conductive coefficient

        D = k * area / distance

        if direction == "axial" and not axial_diffusion:
            D = 0.0


        # Internal faces

        if n >= 0:

            # Upwind convection

            if F >= 0:

                add_coefficient(p, p, F)
                add_coefficient(n, p, -F)

            else:

                add_coefficient(p, n, F)
                add_coefficient(n, n, -F)

            # Central diffusion

            add_coefficient(p, p, D)
            add_coefficient(p, n, -D)

            add_coefficient(n, n, D)
            add_coefficient(n, p, -D)


        # Inlet: fixed temperature

        elif patch == "inlet":

            add_coefficient(p, p, D)

            rhs[p] += (D - F) * theta_inlet


        # Outlet: zero temperature gradient

        elif patch == "outlet":

            add_coefficient(p, p, F)


        # Reactor wall: Robin boundary condition

        elif patch == "reactorWall":

            G_wall = area / (distance/k + 1/h_wall)

            wall_factor = 1 / (1 + h_wall*distance/k)

            add_coefficient(
                p, p, G_wall + F*wall_factor
            )


    # Assemble sparse matrix

    A = coo_matrix(
        (coefficients, (rows, columns)),
        shape=(n_cells, n_cells)
    ).tocsr()

    # Solve temperature excess

    theta = spsolve(A, rhs)

    return theta + T_coolant


# Solve both Python models

print("Solving isotropic thermal model...")

T_python_isotropic = solve_temperature(
    axial_diffusion=True
)

print("Solving radial-only thermal model...")

T_python_radial = solve_temperature(
    axial_diffusion=False
)


# Evaluate physical results

def evaluate_temperature(T, axial_diffusion):

    theta = T - T_coolant

    Q_inlet_conv = 0.0
    Q_inlet_cond = 0.0
    Q_outlet = 0.0
    Q_wall = 0.0
    Q_wall_conv = 0.0

    outlet_T = []
    outlet_areas = []


    for face in faces:

        p = int(face["owner"])

        patch = face["patch"]
        area = float(face["area"])
        distance = float(face["distance"])
        phi = float(face["phi"])

        F = rho * cp * phi


        if patch == "inlet":

            Q_inlet_conv -= F * theta_inlet

            if axial_diffusion:

                Q_inlet_cond += (
                    k * area / distance
                    * (theta_inlet - theta[p])
                )


        elif patch == "outlet":

            Q_outlet += F * theta[p]

            outlet_T.append(T[p])
            outlet_areas.append(area)


        elif patch == "reactorWall":

            G_wall = area / (distance/k + 1/h_wall)

            wall_factor = 1 / (1 + h_wall*distance/k)

            Q_wall += G_wall * theta[p]

            Q_wall_conv += F * wall_factor * theta[p]


    Q_in = Q_inlet_conv + Q_inlet_cond

    residual = Q_in - Q_outlet - Q_wall - Q_wall_conv

    return {
        "T_bed_K": np.average(T, weights=volume),
        "T_outlet_K": np.average(
            outlet_T, weights=outlet_areas
        ),
        "T_min_cell_K": np.min(T),
        "T_max_cell_K": np.max(T),
        "Q_inlet_conv_W": Q_inlet_conv,
        "Q_inlet_cond_W": Q_inlet_cond,
        "Q_wall_W": Q_wall,
        "Q_outlet_W": Q_outlet,
        "energy_error_percent": (
            100 * abs(residual) / abs(Q_in)
        )
    }


models = {
    "OpenFOAM": evaluate_temperature(
        T_openfoam, True
    ),
    "Python isotropic": evaluate_temperature(
        T_python_isotropic, True
    ),
    "Python radial only": evaluate_temperature(
        T_python_radial, False
    )
}


# Compare Python and OpenFOAM

difference = T_python_isotropic - T_openfoam

rmse = np.sqrt(
    np.average(difference**2, weights=volume)
)

max_error = np.max(np.abs(difference))

wall_heat_error = 100 * abs(
    models["Python isotropic"]["Q_wall_W"]
    - models["OpenFOAM"]["Q_wall_W"]
) / models["OpenFOAM"]["Q_wall_W"]


# Save numerical results

with open(
    output_directory / "thermal_reference_summary.csv",
    "w", newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=["model"] + list(models["OpenFOAM"])
    )

    writer.writeheader()

    for name, result in models.items():

        writer.writerow({
            "model": name,
            **result
        })


# Calculate axial mean temperature profiles

z_unique, groups = np.unique(
    np.round(z, 9),
    return_inverse=True
)

V_axial = np.bincount(
    groups, weights=volume
)


def axial_mean(T):

    return np.bincount(
        groups,
        weights=T * volume
    ) / V_axial


T_axial_foam = axial_mean(T_openfoam)

T_axial_isotropic = axial_mean(
    T_python_isotropic
)

T_axial_radial = axial_mean(
    T_python_radial
)


# Save axial profiles

np.savetxt(
    output_directory / "thermal_axial_comparison.csv",
    np.column_stack([
        z_unique,
        T_axial_foam,
        T_axial_isotropic,
        T_axial_radial
    ]),
    delimiter=",",
    header="z_m,T_OpenFOAM_K,T_Python_isotropic_K,T_Python_radial_K",
    comments=""
)


# Plot thermal comparison

fig, axes = plt.subplots(
    1, 2, figsize=(12, 5)
)

for ax in axes:

    ax.plot(
        z_unique,
        T_axial_foam - T_coolant,
        label="OpenFOAM",
        color="black",
        linewidth=2.5
    )

    ax.plot(
        z_unique,
        T_axial_isotropic - T_coolant,
        "--",
        label="Python isotropic",
        color="tab:blue",
        linewidth=2
    )

    ax.plot(
        z_unique,
        T_axial_radial - T_coolant,
        "-.",
        label="Python radial only",
        color="tab:red",
        linewidth=2
    )

    ax.set_xlabel("Axial position z [m]")
    ax.set_ylabel("Temperature excess [K]")
    ax.grid(alpha=0.25)
    ax.legend()

axes[0].set_title("Full reactor length")
axes[0].set_xlim(0, 0.9)

axes[1].set_title("Inlet cooling region")
axes[1].set_xlim(0, 0.1)

fig.suptitle(
    "Non-reacting packed-bed reactor - Thermal verification"
)

fig.tight_layout()

fig.savefig(
    output_directory / "thermal_reference_comparison.png",
    dpi=300
)

plt.close(fig)


# Display final results

print("\nTHERMAL CROSS-VERIFICATION")

for name, result in models.items():

    print(f"\n{name}")

    for key, value in result.items():
        print(f"{key:25s}: {value:.10f}")


print("\nPYTHON ISOTROPIC vs OPENFOAM")

print(f"Temperature RMSE [K]: {rmse:.10f}")

print(f"Maximum absolute error [K]: {max_error:.10f}")

print(f"Wall heat transfer error [%]: {wall_heat_error:.8f}")

print("\nTHERMAL VERIFICATION COMPLETED")

print(f"Results saved to: {output_directory}")