#!/usr/bin/env python3
"""Phase 6.4b: audit completed 150 L/h frozen-flow cases; never run OpenFOAM.

Uses validated Phase 5.4 geometry and kinetics helpers, but reads the actual
150 L/h face fluxes and compares against Phase 6.4a at the SAME flow.
All heat rates are for the 5-degree wedge. Python 3 standard library.
"""
import argparse
import csv
import filecmp
import importlib.util
import math
from pathlib import Path
import re
import shutil
import sys
import tempfile

CASES = (("no_diffusion", 0.0), ("diffusion_5e-5", 5e-5))
ROOT = Path.home() / "OpenFOAM/hydrogen-ptx-reactor"
REPO = Path("/mnt/c/Users/vikra/Desktop/gitHub Projects/hydrogen-ptx-reactor-digital twin")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write(path, data):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def normalized(path):
    return re.sub(r"(?m)^\s*location\s+[^;]+;\s*$", "", path.read_text())


def same_mesh(a, b):
    for name in ("points", "faces", "owner", "neighbour", "boundary"):
        check(filecmp.cmp(a/"constant/polyMesh"/name, b/"constant/polyMesh"/name, shallow=False),
              f"Mesh differs: {name}: {a} versus {b}")


def load_helpers(base):
    sys.path.insert(0, str(base))
    import foam_io as io
    spec = importlib.util.spec_from_file_location("phase54_driver", base/"run.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return io, mod


def flux(io, path):
    f = io.read(path)
    check(re.search(r"dimensions\s*\[\s*0\s+3\s+-1\s+0\s+0\s+0\s+0\s*\]", f),
          f"Not volumetric face flux: {path}")
    return (
        io.values(f, "internalField", 17530),
        [-x for x in io.values(io.patch(f, "inlet"), "value", 20)],
        io.values(io.patch(f, "outlet"), "value", 20),
    )


def compare_values(a, b, label):
    check(len(a) == len(b), f"{label}: different lengths")
    scale = max(max(map(abs, a)), max(map(abs, b)), 1e-30)
    check(max(abs(x-y) for x,y in zip(a,b)) <= 1e-9*scale, f"{label}: values differ")


def audit(case, D, source, baseline, geo, reference, io, m):
    vol, z, ends = geo
    n = len(vol)
    same_mesh(source, case)
    same_mesh(baseline, case)
    for name in ("U", "phi"):
        check(normalized(source/"135"/name) == normalized(case/"0"/name),
              f"{case.name}: transferred {name} differs from Phase 3")
    config = io.read(case/"constant/transportProperties")
    match = re.search(r"Dspecies\s*\[[^]]+\]\s*([^;\s]+)\s*;", config)
    check(match and math.isclose(float(match[1]), D, rel_tol=1e-10, abs_tol=1e-15),
          f"{case.name}: unexpected species diffusivity")
    f0, fi, fo = flux(io, case/"0/phi")
    for a,b in zip((f0,fi,fo),flux(io,case/"25/phi")):
        compare_values(a,b,"Frozen flux at final time")
    fb, bi, bo = flux(io, baseline/"0/phi")
    # Phase 5 geometry pairs faces in patch order; check this with the known
    # baseline fluxes before substituting the independently solved new fluxes.
    compare_values([f for _,f in ends["inlet"]],bi,"Baseline inlet face ordering/flux")
    compare_values([f for _,f in ends["outlet"]],bo,"Baseline outlet face ordering/flux")
    inlet = [(i,f) for (i,_),f in zip(ends["inlet"],fi)]
    outlet = [(i,f) for (i,_),f in zip(ends["outlet"],fo)]
    check(all(f>0 for _,f in inlet+outlet), "Unexpected inlet/outlet reverse flow")
    fields = {k:io.read(case/"25"/k) for k in ("YCO2","T","Qdot")}
    y,T,q = (io.values(fields[k],"internalField",n) for k in ("YCO2","T","Qdot"))
    check(all(math.isfinite(a) for arr in (y,T,q) for a in arr), "Nonfinite fields")
    def drift(k,arr):
        old = io.values(io.read(case/"20"/k),"internalField",n)
        return max(abs(a-b) for a,b in zip(arr,old))
    dy,dT = drift("YCO2",y),drift("T",T)
    total_in,total_out = math.fsum(fi),math.fsum(fo)
    yfeed = io.values(io.patch(fields["YCO2"],"inlet"),"value",20)
    check(max(abs(b-m.YIN) for b in yfeed)<1e-10,"Inlet composition mismatch")
    in_conv = m.RHO*math.fsum(f*b for (_,f),b in zip(inlet,yfeed))
    in_diff = m.RHO*D*math.fsum(vol[i]*(b-y[i])/(2*z[i]**2) for (i,_),b in zip(inlet,yfeed))
    m_in = in_conv+in_diff
    m_out = m.RHO*math.fsum(f*y[i] for i,f in outlet)
    check(m_in>0,"Nonpositive CO2 inlet")
    j = max(range(n),key=lambda i:T[i])
    Tbed = math.fsum(t*v for t,v in zip(T,vol))/math.fsum(vol)
    Tout = math.fsum(f*T[i] for i,f in outlet)/total_out
    Qgen = math.fsum(a*v for a,v in zip(q,vol))
    check(Qgen>0,"Expected net exothermic heat release")
    Qout = m.RHO*m.CP*total_out*(Tout-m.T0)
    Qinlet = m.LAMBDA*math.fsum(vol[i]*(T[i]-m.T0)/(2*z[i]**2) for i,_ in inlet)
    Twall = io.values(io.patch(fields["T"],"reactorWall"),"value",len(ends["wall"]))
    Qwall = m.H*math.fsum(a*(t-m.T0) for (_,a),t in zip(ends["wall"],Twall))
    qkin = [m.compute_heat(a,b) for a,b in zip(y,T)]
    Qkin = math.fsum(a*v for a,v in zip(qkin,vol))
    err_q = 100*math.fsum(abs(a-b)*v for a,b,v in zip(q,qkin,vol))/Qgen
    err_mass = 100*abs(m_in-m_out-Qkin*m.MCO2/m.HEAT)/m_in
    err_mass_saved = 100*abs(m_in-m_out-Qgen*m.MCO2/m.HEAT)/m_in
    err_energy = 100*abs(Qgen-Qwall-Qinlet-Qout)/Qgen
    flow_error = 100*abs(total_out/total_in-1)
    expected = (150/3.6e6)*(445.15/293.15)*math.sin(math.radians(5))/(2*math.pi)
    nominal_error = 100*abs(total_in/expected-1)
    tests = dict(steady=dy<1e-6 and dT<1e-4,
                 bounds=min(y)>=-1e-9 and max(y)<=m.YIN+1e-9 and min(T)>=m.T0-1e-4,
                 flow=flow_error<1e-4,nominal_flow=nominal_error<1,
                 species=err_mass<.1 and err_mass_saved<.1,energy=err_energy<.1,kinetics=err_q<.1)
    scaled = [x*.5 for a in (fb,bi,bo) for x in a]
    actual = [x for a in (f0,fi,fo) for x in a]
    check(len(scaled)==len(actual),"Flux arrays differ in size")
    flux_l1 = 100*math.fsum(abs(a-b) for a,b in zip(actual,scaled))/math.fsum(map(abs,scaled))
    row = dict(case=case.name,D_m2_s=D,flow_reference_Lh=150,wedge_vol_flow_m3_s=total_in,
               nominal_flow_error_pct=nominal_error,flow_balance_error_pct=flow_error,
               flux_L1_vs_half_Phase5_pct=flux_l1,
               CO2_conversion_pct=100*(1-m_out/m_in),CO2_out_flux_weighted=m_out/(m.RHO*total_out),
               T_peak_K=T[j],T_peak_C=T[j]-273.15,hotspot_z_m=z[j],
               hotspot_x_m=float(reference[j]["x_m"]),peak_cell_id=j,T_bed_K=Tbed,T_out_K=Tout,
               Q_generation_W=Qgen,Q_wall_loss_W=Qwall,Q_inlet_conduction_loss_W=Qinlet,Q_out_sensible_W=Qout,
               CO2_in_conv_kg_s=in_conv,CO2_in_diff_kg_s=in_diff,CO2_out_kg_s=m_out,
               CO2_balance_error_pct=err_mass,CO2_balance_saved_source_error_pct=err_mass_saved,
               energy_balance_error_pct=err_energy,Qdot_kinetics_L1_pct=err_q,
               max_change_T_K=dT,max_change_Y=dy,
               status="PASS" if all(tests.values()) else "REVIEW: "+", ".join(k for k,v in tests.items() if not v))
    layers=[[] for _ in range(450)]
    for i,zz in enumerate(z):
        layers[int(zz/.002)].append(i)
    axial=[]
    for group in layers:
        check(len(group)==20,"Unexpected baseline layer topology")
        core=min(group,key=lambda i:vol[i])
        vr=math.fsum(vol[i] for i in group)
        def mean(arr):
            return math.fsum(arr[i]*vol[i] for i in group)/vr
        axial.append(dict(z_m=z[core],T_inner_cell_K=T[core],T_section_K=mean(T),
                          T_max_K=max(T[i] for i in group),YCO2_section=mean(y),Qdot_section_W_m3=mean(q)))
    return row,axial


def comparison(cfd, py, axial, profile):
    result = dict(case=cfd["case"],D_m2_s=cfd["D_m2_s"],flow_reference_Lh=150)
    check(len(profile)==len(axial),"Python profile and CFD layer count differ")
    for a,b in zip(axial,profile):
        check(abs(a["z_m"]-float(b["z_m"]))<1e-6,"Python/CFD axial coordinates differ")
    for key in ("CO2_conversion_pct","CO2_out_flux_weighted","T_peak_K","hotspot_z_m","Q_wall_loss_W","Q_generation_W","wedge_vol_flow_m3_s"):
        p=float(py[key]); c=cfd[key]
        result["python_"+key]=p
        result["openfoam_"+key]=c
        result["delta_"+key]=c-p
    result["wall_heat_delta_pct"]=100*result["delta_Q_wall_loss_W"]/result["python_Q_wall_loss_W"]
    for key in ("T_section_K","YCO2_section","Qdot_section_W_m3"):
        result["axial_RMSE_"+key]=math.sqrt(math.fsum((a[key]-float(b[key]))**2 for a,b in zip(axial,profile))/len(axial))
    tests=(abs(result["delta_CO2_conversion_pct"])<.02,
           abs(result["delta_T_peak_K"])<.02,
           abs(result["delta_hotspot_z_m"])<.00201,
           abs(result["wall_heat_delta_pct"])<.1)
    result["python_status"]=py["status"]
    result["openfoam_status"]=cfd["status"]
    result["agreement_status"]="PASS" if all(tests) and py["status"]==cfd["status"]=="PASS" else "REVIEW"
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--repo",type=Path,default=REPO)
    p.add_argument("--out",type=Path,default=None)
    a=p.parse_args()
    base=a.root/"phase5/04_coupled_reactive_300Lh/run_001"
    source=a.root/"phase3/03_isothermal_porous_150Lh"
    run=a.root/"phase6/04_operating_flow_150Lh/run_001"
    screening=a.repo/"results/phase6/operating_flow"
    out=a.out or a.repo/"results/phase6/operating_flow_openfoam_150Lh"
    check(not out.exists(),f"Output already exists; choose a fresh --out: {out}")
    pyrows=rows(screening/"operating_flow_summary.csv")
    io,m=load_helpers(base)
    audits=[]; comparisons=[]; profiles={}
    for name,D in CASES:
        baseline=base/name
        # Do not let the original geometry helper write into historical cases.
        with tempfile.TemporaryDirectory() as td:
            tmp=Path(td)
            shutil.copytree(baseline/"0",tmp/"0")
            shutil.copytree(baseline/"constant",tmp/"constant")
            geo=io.geometry(tmp)
        reference=rows(base/"reference"/(name+".csv"))
        vol,z,ends=geo
        check(len(vol)==9000 and len(reference)==9000 and all(
            int(r["cell_id"])==i and abs(z[i]-float(r["z_m"]))<1e-6 for i,r in enumerate(reference)),
            "Baseline geometry/reference cell IDs do not agree")
        row,axial=audit(run/name,D,source,baseline,geo,reference,io,m)
        py=[r for r in pyrows if float(r["flow_reference_Lh"])==150 and float(r["D_m2_s"])==D]
        check(len(py)==1,"Expected exactly one 150 L/h Python result")
        profile=rows(screening/"profiles"/("flow_150Lh_"+name+".csv"))
        comp=comparison(row,py[0],axial,profile)
        audits.append(row); comparisons.append(comp); profiles[name]=axial
        print(f"{name}: X={row['CO2_conversion_pct']:.10f}%  Tmax={row['T_peak_K']:.8f} K  "
              f"z={row['hotspot_z_m']:.4f} m  Qwall={row['Q_wall_loss_W']:.9f} W  {row['status']}")
        print(f"  mass error={row['CO2_balance_error_pct']:.4g}%  energy error={row['energy_balance_error_pct']:.4g}%")
        print(f"  OpenFOAM minus Python: dX={comp['delta_CO2_conversion_pct']:+.7g} pp  "
              f"dT={comp['delta_T_peak_K']:+.7g} K  agreement={comp['agreement_status']}")
    out.mkdir(parents=True,exist_ok=False)
    write(out/"openfoam_verification.csv",audits)
    write(out/"python_openfoam_comparison.csv",comparisons)
    for name,profile in profiles.items():
        write(out/(name+"_axial_profile.csv"),profile)
    (out/"README.txt").write_text(
        "Phase 6.4b: 150 L/h independent porous-flow phi, coupled species/energy with frozen flux.\n"
        "Only saved fields were read. Geometry and kinetics use verified Phase 5 helpers; no 300 L/h thermal/species reference was used.\n"
        "Conversion includes diffusive inlet CO2 transport, consistent with Phase 5. All powers are 5-degree wedge values.\n"
        "Numerical PASS uses Phase 5 conservation, steady-state and bounds limits plus a 1% nominal-flow check.\n"
        "Agreement PASS uses earlier project thresholds: conversion 0.02 percentage points, peak T 0.02 K, hotspot 0.00201 m, wall heat 0.1%.\n"
        "Agreement REVIEW is not necessarily a failure of the 150 L/h numerical solution. Axial RMSE is layer-wise, not cell-wise.\n"
        "Direct face-flux L1 comparison uses half the Phase 5 baseline (proxy for scaled flux) on internal/inlet/outlet faces.\n"
        "Differences vs Phase 6.4a combine the flux-field change and any remaining implementation differences; not experimental validation.\n",
        encoding="utf-8")
    print("SAVED:",out)
    return 0 if all(r["status"]=="PASS" for r in audits) and all(r["agreement_status"]=="PASS" for r in comparisons) else 1


if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,RuntimeError,IndexError,KeyError,ImportError) as err:
        sys.exit(f"Phase 6.4b stopped: {err}")
