#!/usr/bin/env python3
"""Phase 5.2 isothermal CO2 benchmark for the 300 L/h, 5 degree wedge.

Run with Python 3 in the same WSL shell as the compiled packedBedSpeciesFoam.
The WSL solver run uses only the standard library. The source case stays untouched.
Use --help for the case path, optional diffusion test and offline checks.
"""
from pathlib import Path
import argparse
import csv
import gzip
import math
import re
import shutil
import subprocess
import sys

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
SOLVER = "packedBedSpeciesFoam"
PFR = 94.99509337
# Independent steady FV solutions on the saved Phase 4 reference_input mesh.
FV_TARGETS = {0.0: 94.94389773, 5e-5: 94.87784239}
BASE = Path.home()/"OpenFOAM"/"hydrogen-ptx-reactor"/"phase5"
SOURCE = "01_nonreacting_species_transport/uniform"
DEST = "02_isothermal_reactive_300Lh"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def foam_file(path, kind, body):
    path.write_text(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n"
        f"    class {kind};\n    object {path.name};\n}}\n\n"
        + body.strip() + "\n", encoding="ascii")


def prepare(src, case, diffusivity):
    case.mkdir(parents=True, exist_ok=False)
    (case/"0").mkdir()
    (case/"system").mkdir()
    shutil.copytree(src/"constant/polyMesh", case/"constant/polyMesh", symlinks=False)
    for field in ("U", "phi"):
        shutil.copy2(src/"0"/field, case/"0"/field)
    foam_file(case/"0/YCO2", "volScalarField", """
dimensions [0 0 0 0 0 0 0];
internalField uniform @YIN@;
boundaryField
{
    inlet       { type fixedValue; value uniform @YIN@; }
    outlet      { type zeroGradient; }
    reactorWall { type zeroGradient; }
    wedgeMinus  { type wedge; }
    wedgePlus   { type wedge; }
    axis        { type empty; }
}
""".replace("@YIN@", format(YIN, ".16g")))
    foam_file(case/"constant/transportProperties", "dictionary",
              f"DT [0 2 -1 0 0 0 0] {diffusivity:.12g};")
    foam_file(case/"system/controlDict", "dictionary", """
application packedBedSpeciesFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 20;
deltaT 0.1;
writeControl timeStep;
writeInterval 50;
purgeWrite 0;
writeFormat ascii;
writePrecision 14;
writeCompression off;
timeFormat general;
timePrecision 8;
runTimeModifiable false;
""")
    foam_file(case/"system/fvSchemes", "dictionary", """
ddtSchemes           { default Euler; }
gradSchemes          { default Gauss linear; }
divSchemes           { default none; div(phi,YCO2) Gauss upwind; }
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
""")
    foam_file(case/"system/fvSolution", "dictionary", """
solvers
{
    YCO2
    {
        solver PBiCGStab;
        preconditioner DILU;
        tolerance 1e-11;
        relTol 0;
    }
}
""")
    (case/"reactor_300Lh.foam").touch()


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


def assess(case):
    volumes, zc, ends = geometry(case)
    n = len(volumes)
    dt = re.search(r"\bDT\s+(?:\[[^\]]+\]\s*)?([^;]+);", read(case/"constant/transportProperties"))
    D = float(dt[1])
    require(D in FV_TARGETS, f"No reference for diffusivity {D}")
    field = read(case/"20/YCO2")
    y = values(field,"internalField",n)
    previous = values(read(case/"15/YCO2"),"internalField",n)
    inlet_y = values(patch(field,"inlet"),"value",len(ends["inlet"]))
    require(max(abs(v-YIN) for v in inlet_y)<1e-10,"The inlet differs from the solver feed")
    inlet = RHO*sum(q*f for (_,q),f in zip(ends["inlet"],inlet_y))
    # Each inlet prism has area V/(2*z_center) and boundary distance z_center.
    diff = RHO*D*sum(volumes[i]*(f-y[i])/(2*zc[i]**2)
                     for (i,_),f in zip(ends["inlet"],inlet_y))
    total = inlet+diff
    qout = sum(q for _,q in ends["outlet"])
    yout = sum(q*y[i] for i,q in ends["outlet"])/qout
    outlet = RHO*qout*yout
    consumed = math.fsum(v*source(f) for v,f in zip(volumes,y))
    balance = abs(total-outlet-consumed)/total*100
    drift = max(abs(a-b) for a,b in zip(y,previous))
    x = 100*(1-outlet/total)
    gap = x-FV_TARGETS[D]
    flow_error = abs(qout/sum(q for _,q in ends["inlet"])-1)*100
    ok = {"bounds": min(y)>=-1e-9 and max(y)<=YIN+1e-9,
          "steady": drift<1e-6, "flow": flow_error<1e-4,
          "species": balance<0.1, "same_mesh": abs(gap)<0.01}
    result = {
        "diffusivity_m2_s": D, "YCO2_in": YIN, "YCO2_out_flux_weighted":yout,
        "YCO2_min":min(y),"YCO2_max":max(y),"max_change_15_to_20":drift,
        "volume_flow_error_percent":flow_error,
        "wedge_CO2_in_conv_kg_s":inlet,"wedge_CO2_in_diff_kg_s":diff,
        "wedge_CO2_out_kg_s":outlet,"wedge_CO2_consumed_kg_s":consumed,
        "CO2_balance_error_percent":balance,"conversion_percent":x,
        "same_mesh_FV_percent":FV_TARGETS[D],"difference_FV_pp":gap,
        "plug_flow_percent": PFR if D==0 else "",
        "difference_plug_flow_pp": x-PFR if D==0 else "",
        "status":"PASS" if all(ok.values()) else "REVIEW: "+", ".join(a for a,b in ok.items() if not b)}
    with (case/"verification.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f, fieldnames=list(result))
        writer.writeheader()
        writer.writerow(result)
    print(f"\n{case}\n{'-'*56}")
    for key,value in result.items():
        if value!="":
            print(f"{key:31s} {value:.12g}" if isinstance(value,float) else f"{key:31s} {value}")
    return all(ok.values())


def recompute(folder):
    """Optional SciPy check with the exported Phase 4 geometry and frozen phi.

    Example from the Windows repository root:
      python openfoam/phase5/02_isothermal_reactive_300Lh/run_001/driver.py --reference results/phase4/reference_input
    The normal WSL solver run uses only Python's standard library.
    """
    try:
        import numpy as np
        from scipy.integrate import solve_ivp
        from scipy.sparse import coo_matrix, diags
        from scipy.sparse.linalg import spsolve
    except ImportError as exc:
        raise RuntimeError("Only --reference requires NumPy and SciPy.") from exc

    cells = np.genfromtxt(folder/"cells.csv", delimiter=",", names=True)
    with (folder/"faces.csv").open(newline="") as stream:
        faces = list(csv.DictReader(stream))
    n = len(cells)
    require(n==9000 and np.array_equal(cells["cell_id"], np.arange(n)), "Check reference cell IDs")
    volume = cells["volume"]
    require(np.all(volume>0) and len(faces)==18020, "Expected the baseline Phase 4 export")

    def rate(conversion):
        flows = np.array(FEED)[:,None]+np.array(NU)[:,None]*FEED[0]*conversion
        co2,h2,ch4,h2o = CTOT*flows/flows.sum(axis=0)
        h2 = np.maximum(1e-6,h2)
        return K*h2**0.2*(co2-ch4*h2o**2/(KC*h2**4))/np.maximum(co2,1e-6)**0.7

    feed_co2 = FEED[0]*1e5*0.300/(3600*RGAS*293.15)
    pfr = solve_ivp(lambda z,x: BULK*math.pi*0.02**2*rate(x)/feed_co2, (0,0.9), [0.0],
                    rtol=1e-11,atol=1e-13,method="DOP853")
    require(pfr.success,pfr.message)
    print(f"Continuous plug flow: {100*pfr.y[0,-1]:.9f}%")
    for D,target in FV_TARGETS.items():
        rows,cols,data=[],[],[]
        rhs=np.zeros(n)
        inlet,outlet=[],[]
        def add(i,j,value):
            rows.append(i)
            cols.append(j)
            data.append(value)
        for f in faces:
            i,j=int(f["owner"]),int(f["neighbour"])
            phi=float(f["phi"])
            g=D*float(f["area"])/float(f["distance"])
            if j>=0:
                add(i,i,max(phi,0)+g)
                add(i,j,min(phi,0)-g)
                add(j,i,-max(phi,0)-g)
                add(j,j,-min(phi,0)+g)
            elif f["patch"]=="inlet":
                inlet.append((i,-phi,g))
                add(i,i,g)
                rhs[i]+=(g-phi)*YIN
            elif f["patch"]=="outlet":
                outlet.append((i,phi))
                add(i,i,phi)
            else:
                require(abs(phi)<1e-16,"The wedge side boundaries must be impermeable")
        matrix=coo_matrix((data,(rows,cols)),shape=(n,n)).tocsr()
        def uptake(field):
            return volume*(BULK*M[0]/RHO)*rate(1-field/YIN)
        # Steady nonlinear FV solve. Start from the plug-flow profile. Use
        # damped Newton updates with an independently assembled Jacobian.
        y=YIN*(1-np.interp(cells["z"],pfr.t,pfr.y[0]))
        eps=1e-7
        for iteration in range(40):
            derivative=(uptake(y+eps)-uptake(y-eps))/(2*eps)
            update=spsolve(matrix+diags(derivative),rhs-matrix@y-uptake(y))
            limit=1.0
            while np.min(y+limit*update)<0 or np.max(y+limit*update)>YIN:
                limit*=0.5
                require(limit>1e-8,"Newton update outside the physical interval")
            y+=limit*update
            if np.max(np.abs(update))<1e-12:
                break
        else:
            raise RuntimeError("Steady FV reference did not converge")
        require(np.isfinite(y).all(), "Nonfinite reference solution")
        in_total=sum(q*YIN+g*(YIN-y[i]) for i,q,g in inlet)
        out_total=sum(q*y[i] for i,q in outlet)
        x=100*(1-out_total/in_total)
        error=100*abs(in_total-out_total-uptake(y).sum())/in_total
        print(f"DT={D:g} m2/s   conversion={x:.9f}%   CO2 imbalance={error:.3g}%")
        require(error<1e-6 and abs(x-target)<1e-4,"The exported data differ from the benchmark.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase5",type=Path,default=BASE,help="WSL phase5 directory")
    parser.add_argument("--diffusion",action="store_true",help="Also run the 5e-5 m2/s sensitivity case")
    parser.add_argument("--reference",type=Path,metavar="CSV_FOLDER",
                        help="Recompute targets from Phase 4 reference_input with NumPy and SciPy")
    parser.add_argument("--check-only",type=Path,metavar="CASE",help="Recheck an existing case without running")
    parser.add_argument("--setup-only",action="store_true",help="Only write and check case inputs")
    args = parser.parse_args()
    if args.reference:
        return recompute(args.reference.resolve())
    if args.check_only:
        return 0 if assess(args.check_only.resolve()) else 1
    root=args.phase5.expanduser().resolve()
    src=root/SOURCE
    for part in ("0/U","0/phi","constant/polyMesh/boundary"):
        require((src/part).is_file(),f"Missing Phase 5.1 input: {src/part}")
    solver=shutil.which(SOLVER)
    require(args.setup_only or solver, "Open the OpenFOAM v2312 shell where which packedBedSpeciesFoam worked.")
    dest=root/DEST
    dest.mkdir(exist_ok=True)
    run=next(dest/f"run_{i:03d}" for i in range(1,10000) if not (dest/f"run_{i:03d}").exists())
    run.mkdir()
    print(f"Run directory: {run}",flush=True)
    shutil.copy2(Path(__file__).resolve(),run/"driver.py")
    success=True
    for D in ([0.,5e-5] if args.diffusion else [0.]):
        case=run/("no_diffusion" if D==0 else "diffusion_5e-5")
        prepare(src,case,D)
        geometry(case)
        if args.setup_only:
            print("Inputs ready:",case)
            continue
        log=case/("log."+SOLVER)
        print(f"Running {solver} with DT={D:g}. Log: {log}",flush=True)
        with log.open("w") as stream:
            proc=subprocess.run([solver],cwd=case,stdout=stream,stderr=subprocess.STDOUT)
        if proc.returncode or not (case/"20/YCO2").is_file():
            print("\n".join(log.read_text(errors="replace").splitlines()[-35:]),file=sys.stderr)
            raise RuntimeError(f"Solver did not produce 20/YCO2. See {log}")
        success=assess(case) and success
    return 0 if success else 1


if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,RuntimeError,IndexError,StopIteration) as error:
        sys.exit(f"Phase 5.2 stopped: {error}")
