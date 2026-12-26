#!/usr/bin/env python3
"""Build and run Phase 5.4, or recheck saved results. Standard library only."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from foam_io import foam_file, geometry, patch, read, require, values, write_csv

HERE = Path(__file__).resolve().parent
PHASE5 = Path.home()/"OpenFOAM"/"hydrogen-ptx-reactor"/"phase5"
SOLVER = "packedBedThermalFoam"
CASES = (("no_diffusion",0.),("diffusion_5e-5",5e-5))
SOURCE = "02_isothermal_reactive_300Lh"
DEST = "04_coupled_reactive_300Lh"
RHO, CP, LAMBDA = 0.08850659, 8380., 0.27
MCO2, HEAT = 0.044009, 165000.
YIN = .03*MCO2/(.03*MCO2+.97*.002016)
T0 = 445.15
H = 1/(1/170.+1/2503.)
WALL_DISTANCE = 0.00049525467  # normal distance, radial cell 20, baseline wedge
WEIGHT = H*WALL_DISTANCE/(LAMBDA + H*WALL_DISTANCE)


def prepare(src,case,D):
    case.mkdir()
    (case/"0").mkdir()
    (case/"system").mkdir()
    shutil.copytree(src/"constant/polyMesh",case/"constant/polyMesh")
    for f in ("U","phi","YCO2"):
        shutil.copy2(src/"0"/f,case/"0"/f)
    initial = read(case/"0/YCO2")
    require(max(abs(x-YIN) for x in values(initial,"internalField",9000))<1e-10,
            "Expected uniform Phase 5.2 initial CO2")
    require(max(abs(x-YIN) for x in values(patch(initial,"inlet"),"value",20))<1e-10,
            "CO2 feed differs from kinetics header")
    geometry(case)
    foam_file(case/"constant/transportProperties","dictionary",
              f"Dspecies [0 2 -1 0 0 0 0] {D:g};")
    foam_file(case/"0/T","volScalarField", """
dimensions [0 0 0 1 0 0 0];
internalField uniform @T@;
boundaryField
{
    inlet { type fixedValue; value uniform @T@; }
    outlet { type zeroGradient; }
    reactorWall
    {
        type mixed;
        refValue uniform @T@;
        refGradient uniform 0;
        valueFraction uniform @W@;
        value uniform @T@;
    }
    wedgeMinus { type wedge; }
    wedgePlus { type wedge; }
    axis { type empty; }
}
""".replace("@T@",str(T0)).replace("@W@",format(WEIGHT,".15g")))
    foam_file(case/"0/Qdot","volScalarField","""
dimensions [1 -1 -3 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type zeroGradient; }
    reactorWall { type zeroGradient; }
    wedgeMinus { type wedge; }
    wedgePlus { type wedge; }
    axis { type empty; }
}
""")
    foam_file(case/"system/controlDict","dictionary","""
application packedBedThermalFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 25;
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
    foam_file(case/"system/fvSchemes","dictionary","""
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,YCO2) Gauss upwind;
    div(phi,T) Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    foam_file(case/"system/fvSolution","dictionary","""
solvers
{
    YCO2
    {
        solver PBiCGStab;
        preconditioner DILU;
        tolerance 1e-11;
        relTol 0;
    }
    T
    {
        solver PBiCGStab;
        preconditioner DILU;
        tolerance 1e-11;
        relTol 0;
    }
}
""")
    (case/"coupled_300Lh.foam").touch()


def run_cmd(cmd, directory,log,env=None):
    with log.open("w") as stream:
        r=subprocess.run(cmd,cwd=directory,env=env,stdout=stream,
                         stderr=subprocess.STDOUT,check=False)
    if r.returncode:
        print("\n".join(log.read_text(errors="replace").splitlines()[-45:]),file=sys.stderr)
        raise RuntimeError(f"{cmd[0]} returned {r.returncode}. See {log}")


def build(run):
    require(shutil.which("wmake"), "Use the same OpenFOAM WSL shell as Phase 5.2. No wmake on PATH.")
    binary_dir=run/"bin"
    binary_dir.mkdir(exist_ok=True)
    env=os.environ.copy()
    # Only the subprocess sees the local bin path. Leave user solvers untouched.
    env["FOAM_USER_APPBIN"]=str(binary_dir)
    print("Compiling",SOLVER,"in",run/SOLVER,flush=True)
    run_cmd(["wmake"],run/SOLVER,run/"log.wmake",env)
    exe=binary_dir/SOLVER
    require(exe.is_file(),f"wmake did not produce {exe}. Check {run/'log.wmake'}")
    return exe


def compute_heat(y,T):
    # Re-evaluate nonlinear kinetics at the saved state without the solver's
    # source linearisation. Moles are on a one-mol-feed basis.
    require(423.15<=T<=873.15, "Temperature outside the kinetic correlation")
    e=.03*(1-min(1.,max(0.,y/YIN)))
    ctot=1.e5/(8.31446*T)
    factor=ctot/(1-2*e)
    c=.03*factor*max(0.,y)/YIN
    h=(.97-4*e)*factor
    m=e*factor
    eq=4*m**3*ctot**2/(math.exp(123.2-19.353*math.log(T-273.15))*h**4)
    k=6.76e5*math.exp(-83900/(8.31446*T))
    return HEAT*650*k*h**.2*(c-eq)/max(c,1.e-6)**.7


def assess(case,D):
    vol,z,ends=geometry(case)
    n=len(vol)
    fields={f:read(case/"25"/f) for f in ("YCO2","T","Qdot")}
    y,T,q=(values(fields[f],"internalField",n) for f in ("YCO2","T","Qdot"))
    def drift(f,arr):
        old=values(read(case/"20"/f),"internalField",n)
        return max(abs(a-b) for a,b in zip(arr,old))
    dy=drift("YCO2",y)
    dT=drift("T",T)
    # Net CO2 entering includes axial molecular diffusion at the Dirichlet face.
    total_flow=sum(f for _,f in ends["outlet"])
    yfeed=values(patch(fields["YCO2"],"inlet"),"value",20)
    in_conv=RHO*sum(f*b for (_,f),b in zip(ends["inlet"],yfeed))
    in_diff=RHO*D*sum(vol[i]*(b-y[i])/(2*z[i]**2) for (i,_),b in zip(ends["inlet"],yfeed))
    m_in=in_conv+in_diff
    m_out=RHO*sum(f*y[i] for i,f in ends["outlet"])
    conversion=100*(1-m_out/m_in)
    j=max(range(n),key=lambda i:T[i])
    Tbed=math.fsum(t*v for t,v in zip(T,vol))/math.fsum(vol)
    Tout=sum(f*T[i] for i,f in ends["outlet"])/total_flow
    # Sensible heat relative to the feed temperature. Losses are positive.
    Qgen=math.fsum(a*v for a,v in zip(q,vol))
    require(Qgen>0,"Expected net exothermic heat release")
    Qout=RHO*CP*total_flow*(Tout-T0)
    Qinlet=LAMBDA*sum(vol[i]*(T[i]-T0)/(2*z[i]**2) for i,_ in ends["inlet"])
    Twall=values(patch(fields["T"],"reactorWall"),"value",len(ends["wall"]))
    Qwall=H*math.fsum(a*(t-T0) for (_,a),t in zip(ends["wall"],Twall))
    q_kin=[compute_heat(a,b) for a,b in zip(y,T)]
    Qkin=math.fsum(a*v for a,v in zip(q_kin,vol))
    err_q=100*math.fsum(abs(a-b)*v for a,b,v in zip(q,q_kin,vol))/Qgen
    err_mass=100*abs(m_in-m_out-Qkin*MCO2/HEAT)/m_in
    err_energy=100*abs(Qgen-Qwall-Qinlet-Qout)/Qgen
    # Compare against a separately implemented sparse FV solution.
    with (case.parent/"reference"/(case.name+".csv")).open(newline="") as stream:
        reference=list(csv.DictReader(stream))
    require(len(reference)==n and all(int(r["cell_id"])==i and abs(z[i]-float(r["z_m"]))<1e-6
                                      for i,r in enumerate(reference)), "Check reference cell IDs")
    with (case.parent/"reference/summary.csv").open(newline="") as stream:
        ref=next(r for r in csv.DictReader(stream) if float(r["D"])==D)
    def wrmse(arr,key):
        return math.sqrt(math.fsum((a-float(r[key]))**2*v
                                    for a,r,v in zip(arr,reference,vol))/math.fsum(vol))
    rmse_y=wrmse(y,"YCO2")
    rmse_T=wrmse(T,"T_K")
    gap=conversion-float(ref["conversion_pct"])
    peak_gap=T[j]-float(ref["Tmax_K"])
    z_gap=z[j]-float(ref["peak_z_m"])
    flow_error=100*abs(total_flow/sum(f for _,f in ends["inlet"])-1)
    tests={
        "steady":dy<1.e-6 and dT<1.e-4,
        "bounds":min(y)>=-1.e-9 and max(y)<=YIN+1.e-9 and min(T)>=T0-1.e-4,
        "flow":flow_error<1.e-4,
        "species":err_mass<0.1, "energy":err_energy<0.1, "kinetics":err_q<0.1,
        "conversion":abs(gap)<0.02, "field_T":rmse_T<0.01,
        "field_Y":rmse_y<1.e-4, "hotspot":abs(peak_gap)<0.02 and abs(z_gap)<.00201}
    row=dict(case=case.name,D_m2_s=D,CO2_conversion_pct=conversion,
             CO2_out_flux_weighted=m_out/(RHO*total_flow),
             T_peak_K=T[j],T_peak_C=T[j]-273.15,hotspot_z_m=z[j],
             hotspot_x_m=float(reference[j]["x_m"]),peak_cell_id=j,
             T_bed_K=Tbed,T_out_K=Tout,
             Q_generation_W=Qgen,Q_wall_loss_W=Qwall,
             Q_inlet_conduction_loss_W=Qinlet,Q_out_sensible_W=Qout,
             CO2_in_conv_kg_s=in_conv,CO2_in_diff_kg_s=in_diff,CO2_out_kg_s=m_out,
             CO2_balance_error_pct=err_mass,energy_balance_error_pct=err_energy,
             Qdot_kinetics_L1_pct=err_q,flow_error_pct=flow_error,
             max_change_T_K=dT,max_change_Y=dy,
             T_RMSE_K=rmse_T,Y_RMSE=rmse_y,delta_conversion_pp=gap,
             delta_peak_K=peak_gap,delta_z_m=z_gap,
             status="PASS" if all(tests.values()) else "REVIEW: "+", ".join(k for k,v in tests.items() if not v))
    layers=[[] for _ in range(450)]
    for i,zz in enumerate(z):
        layers[int(zz/.002)].append(i)
    axial=[]
    for group in layers:
        require(len(group)==20,"Unexpected axial topology")
        core=min(group,key=lambda i:vol[i])
        vr=sum(vol[i] for i in group)
        def mean(arr):
            return sum(arr[i]*vol[i] for i in group)/vr
        axial.append(dict(z_m=z[core],T_inner_cell_K=T[core],T_section_K=mean(T),
                          T_max_K=max(T[i] for i in group),YCO2_section=mean(y),
                          Qdot_section_W_m3=mean(q),T_inner_reference_K=reference[core]["T_K"]))
    write_csv(case/"axial_profile.csv",axial)
    write_csv(case/"verification.csv",[row])
    print("\n"+case.name+"     (power in W for the 5-degree wedge)")
    for k in ("CO2_conversion_pct","CO2_out_flux_weighted","T_peak_K","T_peak_C",
              "hotspot_z_m","T_bed_K","T_out_K","Q_generation_W","Q_wall_loss_W",
              "Q_inlet_conduction_loss_W","Q_out_sensible_W","CO2_balance_error_pct",
              "energy_balance_error_pct","Qdot_kinetics_L1_pct","max_change_T_K",
              "max_change_Y","T_RMSE_K","Y_RMSE","delta_conversion_pp"):
        print(f"{k:30s} {row[k]:.10g}")
    print("status                        ",row["status"],flush=True)
    return row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase5",type=Path,default=PHASE5,help="WSL project phase5 directory")
    parser.add_argument("--source-run",default="run_001",help="Phase 5.2 input run name")
    parser.add_argument("--setup-only",action="store_true",help="Set up cases without OpenFOAM")
    parser.add_argument("--check-only",type=Path,help="Reassess a completed Phase 5.4 run directory")
    args=parser.parse_args()
    base=args.phase5.expanduser().resolve()
    if args.check_only:
        run=args.check_only.expanduser().resolve()
    else:
        require(Path(args.source_run).name==args.source_run and args.source_run.startswith("run_"),
                "Expected a run_NNN folder name")
        src=base/SOURCE/args.source_run
        for name,_ in CASES:
            for file in ("0/U","0/phi","0/YCO2","constant/polyMesh/boundary"):
                require((src/name/file).is_file(),"Missing Phase 5.2 input "+str(src/name/file))
        if not args.setup_only:
            require(shutil.which("wmake"),"No wmake on PATH. Open the v2312 shell used in Phase 5.2.")
        parent=base/DEST
        parent.mkdir(parents=True,exist_ok=True)
        run=next(parent/f"run_{i:03d}" for i in range(1,10000) if not (parent/f"run_{i:03d}").exists())
        run.mkdir()
        print("New Phase 5.4 run:",run,flush=True)
        for folder in (SOLVER,"reference"):
            shutil.copytree(HERE/folder,run/folder,ignore=shutil.ignore_patterns("linux*","*.o","*.dep"))
        for file in ("run.py","foam_io.py","reference_fv.py","README.md"):
            shutil.copy2(HERE/file,run/file)
        for name,D in CASES:
            prepare(src/name,run/name,D)
        if args.setup_only:
            print("Both cases ready. No solver was executed.")
            return 0
        exe=build(run)
    rows=[]
    for name,D in CASES:
        case=run/name
        if not args.check_only:
            print("Running",name,"...",flush=True)
            run_cmd([str(exe)],case,case/("log."+SOLVER))
        rows.append(assess(case,D))
        write_csv(run/"coupled_summary.csv",rows)
    print("Summary:",run/"coupled_summary.csv")
    return 0 if all(row["status"]=="PASS" for row in rows) else 1


if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,RuntimeError,IndexError,StopIteration) as error:
        sys.exit(f"Phase 5.4 stopped: {error}")
