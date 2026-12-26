#!/usr/bin/env python3
"""Isothermal methanation heat-source verification for Phase 5.2, 300 L/h.

Only Python 3's standard library is needed. Default inputs are both cases
in ~/OpenFOAM/hydrogen-ptx-reactor/phase5/02_isothermal_reactive_300Lh/run_001.
This postprocessor never runs the solver or changes its input cases.

For the specified 20 x 450 straight, 5-degree wedge, this checks cellwise
kinetic heat against the cumulative CO2 flux loss at all 450 axial layers.
It assumes fixed phi, upwind convection, scalar diffusion, a zero-gradient
outlet, impermeable side walls, and the same isothermal, single-reaction
model and molar masses as packedBedSpeciesFoam. Quantities in W refer to the
mesh wedge. No full-cylinder factor or extra catalyst/void multiplier is used.
"""
import argparse
import csv
import gzip
import math
from pathlib import Path
import re
import shutil
import sys

PHASE5 = Path.home()/"OpenFOAM"/"hydrogen-ptx-reactor"/"phase5"
INPUT = "02_isothermal_reactive_300Lh"
OUTPUT = "03_isothermal_heat_release_300Lh"
CASES = (("no_diffusion", 0.0), ("diffusion_5e-5", 5e-5))
LENGTH, NZ, NR = 0.9, 450, 20
DZ = LENGTH/NZ
DELTA_H = -165000.0  # J per mol of CO2 converted, constant model enthalpy
HEAT_TOL_PCT = 0.1  # proposed numerical criterion, relative to total heat
# These match packedBedSpeciesFoam.C and the isothermal plug-flow reference.
RHO, BULK, P, TEMP, RGAS = 0.08850659, 650.0, 100000.0, 445.15, 8.31446
M = (0.044009, 0.002016, 0.016043, 0.018015)
FEED = (0.03, 0.97, 0.0, 0.0)
NU = (-1.0, -4.0, 1.0, 2.0)
MW = sum(x*m for x, m in zip(FEED, M))
YIN = FEED[0]*M[0]/MW
CTOT = P/(RGAS*TEMP)
K = 6.76e5*math.exp(-83900.0/(RGAS*TEMP))
KC = math.exp(123.2-19.353*math.log(TEMP-273.15))*(1e5/(RGAS*TEMP))**-2
J_PER_KG = -DELTA_H/M[0]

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
    return volumes, centers, ends


def source(y):
    # Independent calculation from conversion and stoichiometric molar flows.
    # Return CO2 consumption in kg/(m^3_bed s). No gas-void multiplier.
    progress = 1.0-min(max(y,0.0),YIN)/YIN
    mol = [x+v*FEED[0]*progress for x,v in zip(FEED,NU)]
    c,h,m,w = [amount*CTOT/sum(mol) for amount in mol]
    h = max(h,1e-6)
    equilibrium = m*w*w/(KC*h**4)
    return BULK*M[0]*K*h**0.2*(c-equilibrium)/max(c,1e-6)**0.7


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def axial_fluxes(case, y, vol, layers, ends, yin, D):
    """CO2 mass flux across each axial plane, positive toward increasing z."""
    mesh = case/"constant/polyMesh"
    owner = list(map(int, mesh_list(mesh/"owner")[1].split()))
    neighbour = list(map(int, mesh_list(mesh/"neighbour")[1].split()))
    phi_text = read(case/"0/phi")
    require(re.search(r"dimensions\s*\[\s*0\s+3\s+-1(?:\s+0){4}\s*\]", phi_text),
            "Expected volumetric phi [m3/s]")
    phi = values(phi_text, "internalField", len(neighbour))
    conv = [0.0]*(NZ+1)
    diff = [0.0]*(NZ+1)
    count = [0]*(NZ+1)
    for (i, q), f in zip(ends["inlet"], yin):
        require(layers[i]==0, "Inlet is outside the first layer")
        conv[0] += RHO*q*f
        diff[0] += RHO*D*(vol[i]/DZ)*(f-y[i])/(DZ/2)
        count[0] += 1
    for i, q in ends["outlet"]:
        require(layers[i]==NZ-1, "Outlet is outside the last layer")
        conv[NZ] += RHO*q*y[i]  # zero diffusive outlet flux
        count[NZ] += 1
    for i,j,q in zip(owner, neighbour, phi):
        if layers[i]==layers[j]:
            continue  # fluxes within the same axial slab cancel in its balance
        if layers[i] > layers[j]:
            i,j,q = j,i,-q
        k = layers[j]
        require(k-layers[i]==1 and math.isclose(vol[i],vol[j],rel_tol=1e-6),
                "Expected adjacent, equal-area prisms across an axial face")
        conv[k] += RHO*q*(y[i] if q>=0 else y[j])
        diff[k] += RHO*D*(vol[i]/DZ)*(y[i]-y[j])/DZ
        count[k] += 1
    require(all(v==NR for v in count), "Expected 20 faces on every cross-section")
    return conv,diff


def fraction_position(heat, fraction):
    """Linear interpolation of cumulative heat within a cell layer."""
    target = math.fsum(heat)*fraction
    previous = 0.0
    for k,q in enumerate(heat):
        if q>0 and previous+q>=target:
            return DZ*(k+(target-previous)/q)
        previous += q
    raise ValueError("Could not locate heat-release fraction")


def export_case(case, dest, qdot):
    # A separate ParaView case, containing a single saved solution at t=20.
    # Patch values are for display only. All integrations use cell data.
    shutil.copytree(case/"constant/polyMesh", dest/"constant/polyMesh")
    shutil.copytree(case/"system", dest/"system")
    (dest/"20").mkdir()
    shutil.copy2(case/"20/YCO2", dest/"20/YCO2")
    body = """dimensions [1 -1 -3 0 0 0 0];
internalField nonuniform List<scalar>
@SIZE@
(
@VALUES@
);
boundaryField
{
    inlet       { type zeroGradient; }
    outlet      { type zeroGradient; }
    reactorWall { type zeroGradient; }
    wedgeMinus  { type wedge; }
    wedgePlus   { type wedge; }
    axis        { type empty; }
}
"""
    body = body.replace("@SIZE@",str(len(qdot))).replace(
        "@VALUES@", "\n".join(format(q,".15g") for q in qdot))
    foam_file(dest/"20/Qdot", "volScalarField", body)
    saved = values(read(dest/"20/Qdot"),"internalField",len(qdot))
    require(all(math.isclose(a,b,rel_tol=1e-12) for a,b in zip(saved,qdot)),
            "Qdot round-trip check failed")
    (dest/"heat_release.foam").touch()


def process(case, D, dest):
    properties = read(case/"constant/transportProperties")
    dt = re.search(r"\bDT\s+(?:\[[^\]]+\]\s*)?([^;]+);", properties)
    require(dt and math.isclose(float(dt[1]), D), "Unexpected diffusivity in "+str(case))
    schemes = re.sub(r"\s+", "", read(case/"system/fvSchemes"))
    require("div(phi,YCO2)Gaussupwind;" in schemes, "Expected Gauss upwind")
    vol,z,ends = geometry(case)
    n = len(vol)
    field = read(case/"20/YCO2")
    y = values(field,"internalField",n)
    yold = values(read(case/"15/YCO2"),"internalField",n)
    drift = max(abs(a-b) for a,b in zip(y,yold))
    require(min(y)>=0 and max(y)<=YIN, "Out-of-bounds CO2 field")
    yin = values(patch(field,"inlet"),"value",NR)
    require(max(abs(a-YIN) for a in yin)<1e-10, "Inlet mass fraction differs from solver feed")
    for patchname in ("reactorWall","outlet"):
        require(re.search(r"\btype\s+zeroGradient\s*;",patch(field,patchname)),
                "Expected zeroGradient at "+patchname)
    layers = [int(zz/DZ) for zz in z]
    require(all(0<=i<NZ and abs((i+0.5)*DZ-zz)<1e-8 for i,zz in zip(layers,z)),
            "Expected the original uniform axial mesh")
    conv,diff = axial_fluxes(case,y,vol,layers,ends,yin,D)
    flow = [a+b for a,b in zip(conv,diff)]
    # source() already includes the bulk catalyst loading, kg_cat per m3_bed.
    qdot = [J_PER_KG*source(a) for a in y]
    require(all(math.isfinite(q) and q>=0 for q in qdot),
            "Expected a net exothermic source in this isothermal benchmark")
    heat = [0.0]*NZ
    volume = [0.0]*NZ
    for v,q,k in zip(vol,qdot,layers):
        heat[k] += q*v
        volume[k] += v
    total = math.fsum(heat)
    via_flux = J_PER_KG*(flow[0]-flow[-1])
    require(total>0 and via_flux>0, "Expected positive heat release")
    rows = []
    cumulative = 0.0
    for i,power in enumerate(heat):
        k = i+1
        cumulative += power
        flux_power = J_PER_KG*(flow[0]-flow[k])
        rows.append(dict(z_center_m=(i+0.5)*DZ, z_end_m=k*DZ,
                         Qdot_mean_W_m3_bed=power/volume[i], wedge_layer_W=power,
                         wedge_cumulative_W=cumulative, fraction_released=cumulative/total,
                         CO2_conv_end_kg_s=conv[k], CO2_diff_end_kg_s=diff[k],
                         cumulative_from_flux_W=flux_power,
                         cumulative_residual_W=cumulative-flux_power))
    max_error = 100*max(abs(row["cumulative_residual_W"]) for row in rows)/total
    ok = drift<1e-6 and max_error<HEAT_TOL_PCT
    row = dict(case=case.name, D_m2_s=D, delta_H_J_mol=DELTA_H,
               CO2_conv_in_kg_s=conv[0], CO2_diff_in_kg_s=diff[0],
               CO2_out_kg_s=flow[-1], CO2_conversion_pct=100*(1-flow[-1]/flow[0]),
               Q_wedge_integrated_W=total, Q_wedge_from_flux_W=via_flux,
               Qdot_mean_W_m3_bed=total/math.fsum(vol), Qdot_min_W_m3_bed=min(qdot),
               Qdot_max_W_m3_bed=max(qdot), z50_m=fraction_position(heat,0.5),
               z90_m=fraction_position(heat,0.9), max_change_15_to_20=drift,
               end_mismatch_pct=100*abs(total-via_flux)/total,
               max_cumulative_mismatch_pct=max_error, status="PASS" if ok else "REVIEW")
    export_case(case,dest,qdot)
    write_csv(dest/"axial_heat_release.csv",rows)
    print("\n"+case.name)
    for name,value in row.items():
        if isinstance(value,float):
            print(f"{name:33s} {value:.11g}")
    print(f"{'status':33s} {row['status']}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase5",type=Path,default=PHASE5,help="Phase 5 root directory")
    parser.add_argument("--run",default="run_001",help="Phase 5.2 run folder, e.g. run_002")
    args = parser.parse_args()
    require(re.fullmatch(r"run_[0-9]+",args.run), "Expected run_NNN")
    root = args.phase5.expanduser().resolve()
    src = root/INPUT/args.run
    for name,_ in CASES:
        for part in ("0/phi","15/YCO2","20/YCO2","constant/polyMesh/boundary"):
            require((src/name/part).is_file(),"Missing input: "+str(src/name/part))
    parent = root/OUTPUT/args.run
    parent.mkdir(parents=True,exist_ok=True)
    dest = next(parent/f"check_{i:03d}" for i in range(1,10000)
                if not (parent/f"check_{i:03d}").exists())
    dest.mkdir()
    print("Writing fresh results to",dest)
    shutil.copy2(Path(__file__).resolve(),dest/Path(__file__).name)
    rows = [process(src/name,D,dest/name) for name,D in CASES]
    write_csv(dest/"heat_summary.csv",rows)
    print("\nHeat release only at 445.15 K. Power in W refers to the 5-degree mesh wedge.")
    print("Full summary:",dest/"heat_summary.csv")
    return 0 if all(row["status"]=="PASS" for row in rows) else 1


if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,RuntimeError,IndexError,StopIteration) as error:
        sys.exit(f"Heat-source check stopped: {error}")
