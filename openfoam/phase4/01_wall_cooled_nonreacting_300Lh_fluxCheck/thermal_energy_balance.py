from pathlib import Path
import math
import re

# Physical properties

rho = 0.08850659
cp = 8380.0
k = 0.27
T_coolant = 445.15

mesh = Path("constant/polyMesh")
time = Path("20")

# Read OpenFOAM ASCII files

def read_file(path):
    text = path.read_text()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)

def read_list(path):
    text = read_file(path)
    return re.search(
        r"\}\s*\d+\s*\((.*)\)\s*;?\s*$",
        text, re.S
    ).group(1)

def read_values(text, name, count):
    uniform = re.search(
        rf"\b{name}\s+uniform\s+([^;]+);", text
    )

    if uniform:
        return [float(uniform.group(1))] * count

    nonuniform = re.search(
        rf"\b{name}\s+nonuniform\s+\S+\s+\d+\s*\((.*?)\)\s*;",
        text, re.S
    )

    if nonuniform:
        values = list(map(float, nonuniform.group(1).split()))
        assert len(values) == count
        return values

    return None

def read_patches(text):
    return dict(re.findall(
        r"(\w+)\s*\{([^{}]*)\}", text, re.S
    ))

# Mesh geometry

points = [
    tuple(map(float, p.split()))
    for p in re.findall(r"\(([^()]*)\)", read_list(mesh / "points"))
]

faces = [
    list(map(int, f.split()))
    for f in re.findall(r"\d+\s*\(([^()]*)\)", read_list(mesh / "faces"))
]

owners = list(map(int, read_list(mesh / "owner").split()))

patches = read_patches(read_list(mesh / "boundary"))

# Calculate actual face area from mesh vertices

def face_area(face):
    p0 = points[face[0]]
    area = 0.0

    for j in range(1, len(face) - 1):
        a = [points[face[j]][i] - p0[i] for i in range(3)]
        b = [points[face[j+1]][i] - p0[i] for i in range(3)]

        cross = [
            a[1]*b[2] - a[2]*b[1],
            a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0]
        ]

        area += 0.5 * math.sqrt(sum(x*x for x in cross))

    return area

# Read temperature and face flux

T_text = read_file(time / "T")
phi_text = read_file(time / "phi")

T_cells = read_values(T_text, "internalField", 9000)

T_patches = read_patches(T_text.split("boundaryField", 1)[1])
phi_patches = read_patches(phi_text.split("boundaryField", 1)[1])

# Normal distances for the existing 20 x 450 mesh

delta_inlet = 0.9 / (2 * 450)

b = max(p[0] for p in points)
a = b * 19 / 20

delta_wall = b - (2/3) * (b**3-a**3) / (b**2-a**2)

total = 0.0
sum_absolute = 0.0

print("\nTHERMAL ENERGY BALANCE")
print("Positive heat flow = outward\n")

for name, data in patches.items():

    n = int(re.search(r"nFaces\s+(\d+)", data).group(1))
    start = int(re.search(r"startFace\s+(\d+)", data).group(1))

    if n == 0:
        continue

    cells = owners[start:start+n]
    T_owner = [T_cells[i] for i in cells]

    T_face = read_values(T_patches[name], "value", n)

    if T_face is None:
        if name in ("inlet", "reactorWall"):
            raise ValueError(f"Missing temperature values: {name}")
        T_face = T_owner

    flux = read_values(phi_patches[name], "value", n)

    if flux is None:
        if name not in ("wedgeMinus", "wedgePlus", "axis"):
            raise ValueError(f"Missing face flux: {name}")
        flux = [0.0] * n

    areas = [
        face_area(faces[i])
        for i in range(start, start+n)
    ]

    Q_conv = rho * cp * sum(
        q * (T - T_coolant)
        for q, T in zip(flux, T_face)
    )

    Q_cond = 0.0

    if name in ("inlet", "reactorWall"):
        delta = delta_inlet if name == "inlet" else delta_wall

        Q_cond = k * sum(
            A * (Tc - Tf) / delta
            for A, Tc, Tf in zip(areas, T_owner, T_face)
        )

    Q_net = Q_conv + Q_cond

    total += Q_net
    sum_absolute += abs(Q_net)

    print(name)
    print(f"  Convection: {Q_conv:.10f} W")
    print(f"  Conduction: {Q_cond:.10f} W")
    print(f"  Net:        {Q_net:.10f} W")

error = 100 * abs(total) / (0.5 * sum_absolute)

print("\nFINAL RESULTS")
print(f"Energy residual:  {total:.10f} W")
print(f"Energy imbalance: {error:.8f} %")
