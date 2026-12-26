"""Field and mesh utilities for the project's 20 by 450 straight wedge."""
import math
import csv
import gzip
import re

def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def foam_file(path, kind, body):
    path.write_text(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n"
        f"    class {kind};\n    object {path.name};\n}}\n\n"
        + body.strip() + "\n", encoding="ascii")


def read(path):
    if path.exists():
        data = path.read_text(encoding="utf-8")
    else:
        with gzip.open(str(path)+".gz", "rt", encoding="utf-8") as f:
            data = f.read()
    data = re.sub(r"/\*.*?\*/|//[^\n]*", "", data, flags=re.S)
    require(not re.search(r"\bformat\s+binary\s*;", data), f"Need ASCII input in {path}")
    return data


def mesh_list(path):
    s = read(path).split("}", 1)[1]
    m = re.search(r"(\d+)\s*\(", s)
    require(m, f"Could not read the mesh list in {path}")
    return int(m[1]), s[m.end():s.rfind(")")]


def patch(text, name):
    match = re.search(r"\b"+re.escape(name)+r"\s*\{([^{}]*)\}", text, re.S)
    require(match, f"Patch {name} missing")
    return match[1]


def values(text, name, n):
    match = re.search(r"\b"+name+r"\s+uniform\s+([^;\s]+)\s*;", text)
    if match:
        data = [float(match[1])]*n
    else:
        m = re.search(r"\b"+name+r"\s+nonuniform\s+\S+\s+(\d+)\s*\(([^()]*)\)\s*;", text)
        require(m and int(m[1]) == n, f"Cannot read {name} of length {n}")
        data = [float(x) for x in m[2].split()]
    require(len(data) == n and all(map(math.isfinite, data)), f"Invalid {name} values")
    return data


def geometry(case):
    # For this straight, extruded wedge, each cell is a prism. Recover its
    # volume from its two axial faces, independent of cell numbering.
    folder = case/"constant/polyMesh"
    np, pts = mesh_list(folder/"points")
    points = [tuple(map(float, s.split())) for s in re.findall(r"\(([^()]*)\)", pts)]
    nf, fs = mesh_list(folder/"faces")
    faces = [list(map(int, s.split())) for s in re.findall(r"\d+\s*\(([^()]*)\)", fs)]
    owners = list(map(int, mesh_list(folder/"owner")[1].split()))
    neigh = list(map(int, mesh_list(folder/"neighbour")[1].split()))
    require(len(points)==np and len(faces)==len(owners)==nf, "Unsupported mesh format")
    nc = max(max(owners), max(neigh))+1
    require(nc == 9000, f"Expected the 9000-cell mesh, got {nc} cells")
    sections = [[] for _ in range(nc)]
    for i, face in enumerate(faces):
        vertices = [points[v] for v in face]
        z = vertices[0][2]
        if any(abs(v[2]-z)>1e-10 for v in vertices):
            continue
        area = 0.5*abs(sum(a[0]*b[1]-b[0]*a[1]
                           for a,b in zip(vertices,vertices[1:]+vertices[:1])))
        if area == 0:
            continue
        sections[owners[i]].append((z,area))
        if i < len(neigh):
            sections[neigh[i]].append((z,area))
    volumes, centers = [], []
    for c, ends in enumerate(sections):
        require(len(ends)==2, f"Expected two axial faces on cell {c}")
        (z0,a0),(z1,a1) = sorted(ends)
        require(z1>z0 and math.isclose(a0,a1,rel_tol=1e-6), f"Nonprismatic cell {c}")
        volumes.append((z1-z0)*(a0+a1)*0.5)
        centers.append(0.5*(z0+z1))
    v_expected = 0.5*0.02**2*math.sin(math.radians(5))*0.9
    require(math.isclose(sum(volumes),v_expected,rel_tol=1e-5), "Unexpected wedge volume")
    boundary = read(folder/"boundary")
    flux = read(case/"0/phi").split("boundaryField",1)[1]
    ends = {}
    for name in ("inlet","outlet","reactorWall"):
        block = patch(boundary,name)
        n = int(re.search(r"\bnFaces\s+(\d+)",block)[1])
        start = int(re.search(r"\bstartFace\s+(\d+)",block)[1])
        phi = values(patch(flux,name),"value",n)
        if name == "reactorWall":
            require(sum(map(abs,phi)) < 1e-14, "Detected flow through reactorWall")
            continue
        direction = -1 if name=="inlet" else 1
        require(n==20 and all(direction*f>0 for f in phi), f"Check {name} flux direction or face count")
        ends[name] = [(owners[start+j], direction*f) for j,f in enumerate(phi)]
    # Measure each rectangular wall-face area directly.
    wall = patch(boundary,"reactorWall")
    start = int(re.search(r"startFace\s+(\d+)",wall)[1])
    size = int(re.search(r"nFaces\s+(\d+)",wall)[1])
    require(size==450,"Expected 450 wall faces")
    areas = []
    for face in faces[start:start+size]:
        vv=[points[i] for i in face]
        width=max(v[1] for v in vv)-min(v[1] for v in vv)
        length=max(v[2] for v in vv)-min(v[2] for v in vv)
        areas.append(width*length)
    ends["wall"]=list(zip(owners[start:start+size],areas))
    require(math.isclose(sum(areas),0.9*0.04*math.sin(math.radians(2.5)),rel_tol=1e-5),
            "Unexpected wall area")
    return volumes, centers, ends


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


