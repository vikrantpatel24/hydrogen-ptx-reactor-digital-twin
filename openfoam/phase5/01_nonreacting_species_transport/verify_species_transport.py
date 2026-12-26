from pathlib import Path
import re
import csv

rho = 0.08850659
D = 5e-5
delta_z = 0.9 / (2 * 450)
n_cells = 9000


def read_text(path):
    text = path.read_text()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def read_list(path):
    text = read_text(path).split("}", 1)[1]
    match = re.search(r"\d+\s*\(", text)
    return text[match.end():text.rfind(")")]


def read_values(text, name, count):
    uniform = re.search(
        rf"\b{name}\s+uniform\s+([^;]+);",
        text
    )

    if uniform:
        return [float(uniform.group(1))] * count

    nonuniform = re.search(
        rf"\b{name}\s+nonuniform\s+\S+\s+\d+\s*\((.*?)\)\s*;",
        text, re.S
    )

    if not nonuniform:
        raise ValueError(f"Cannot read {name}")

    values = list(map(float, nonuniform.group(1).split()))

    assert len(values) == count
    return values


def patch_text(text, name):
    return re.search(
        rf"\b{name}\s*\{{([^}}]*)\}}",
        text, re.S
    ).group(1)


def verify(case_name):

    case = Path(case_name)
    mesh = case / "constant/polyMesh"

    points = [
        tuple(map(float, p.split()))
        for p in re.findall(
            r"\(([^()]*)\)", read_list(mesh / "points")
        )
    ]

    faces = [
        list(map(int, f.split()))
        for f in re.findall(
            r"\d+\s*\(([^()]*)\)",
            read_list(mesh / "faces")
        )
    ]

    owners = list(map(int, read_list(mesh / "owner").split()))

    boundary = read_text(mesh / "boundary")

    def get_faces(name):
        patch = patch_text(boundary, name)

        n = int(re.search(r"nFaces\s+(\d+)", patch).group(1))
        start = int(re.search(r"startFace\s+(\d+)", patch).group(1))

        return list(range(start, start + n))

    def face_area(index):
        p = [points[i] for i in faces[index]]

        return abs(sum(
            p[i][0] * p[(i+1) % len(p)][1]
            - p[(i+1) % len(p)][0] * p[i][1]
            for i in range(len(p))
        )) / 2

    inlet = get_faces("inlet")
    outlet = get_faces("outlet")

    T_text = read_text(case / "20/T")
    T_old = read_text(case / "15/T")

    Y = read_values(T_text, "internalField", n_cells)
    Y_old = read_values(T_old, "internalField", n_cells)

    phi_path = case / "20/phi"

    if not phi_path.exists():
        phi_path = case / "0/phi"

    phi_text = read_text(phi_path)

    Y_in = read_values(
        patch_text(T_text, "inlet"), "value", len(inlet)
    )

    # Outlet zeroGradient: boundary equals owner cell.
    Y_out = [Y[owners[f]] for f in outlet]

    phi_in = read_values(
        patch_text(phi_text, "inlet"), "value", len(inlet)
    )

    phi_out = read_values(
        patch_text(phi_text, "outlet"), "value", len(outlet)
    )

    A_in = [face_area(f) for f in inlet]
    A_out = [face_area(f) for f in outlet]

    Y_in_avg = sum(y*a for y,a in zip(Y_in,A_in)) / sum(A_in)
    Y_out_avg = sum(y*a for y,a in zip(Y_out,A_out)) / sum(A_out)

    mass_in_conv = -rho * sum(
        p*y for p,y in zip(phi_in,Y_in)
    )

    mass_in_diff = rho * D * sum(
        a * (yb - Y[owners[f]]) / delta_z
        for a,yb,f in zip(A_in,Y_in,inlet)
    )

    mass_in = mass_in_conv + mass_in_diff

    mass_out = rho * sum(
        p*y for p,y in zip(phi_out,Y_out)
    )

    error = abs(mass_in - mass_out) / abs(mass_in) * 100

    inlet_spread = max(Y_in) - min(Y_in)
    outlet_spread = max(Y_out) - min(Y_out)

    mixing = (
        100 * (1 - outlet_spread / inlet_spread)
        if inlet_spread > 1e-10 else None
    )

    result = {
        "case": case_name,
        "Y_inlet_average": Y_in_avg,
        "Y_outlet_average": Y_out_avg,
        "Y_min_cell": min(Y),
        "Y_max_cell": max(Y),
        "inlet_spread": inlet_spread,
        "outlet_spread": outlet_spread,
        "mixing_percent": mixing,
        "inlet_convective_kg_s": mass_in_conv,
        "inlet_diffusive_kg_s": mass_in_diff,
        "total_inlet_kg_s": mass_in,
        "total_outlet_kg_s": mass_out,
        "mass_error_percent": error,
        "max_change_15_to_20": max(
            abs(a-b) for a,b in zip(Y,Y_old)
        )
    }

    print(f"\n{case_name.upper()}")
    print("-" * 50)

    for name,value in result.items():
        if isinstance(value, float):
            print(f"{name:28s}: {value:.12g}")
        else:
            print(f"{name:28s}: {value}")

    return result


results = [
    verify("uniform"),
    verify("radial_profile")
]

with open("species_verification_summary.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys())
    writer.writeheader()
    writer.writerows(results)

print("\nSPECIES VERIFICATION COMPLETED")
print("Saved: species_verification_summary.csv")
