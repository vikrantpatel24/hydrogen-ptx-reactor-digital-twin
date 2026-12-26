#!/usr/bin/env python3
"""Exploratory Phase 6.3 one-factor sensitivity on the verified 9,000-cell mesh.

Independent Python finite-volume implementation; use in Windows venv with
NumPy, SciPy and Matplotlib. Parameters are sensitivity ranges, not measured
uncertainties, calibrated values or experimental validation.
"""
import argparse
import csv
from dataclasses import dataclass, replace
from pathlib import Path
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,factorized

RHO=0.08850659
CP=8380.
TB=445.15
KTH=.27
H=1/(1/170.+1/2503.)
WCO2=.044009
YIN=.03*WCO2/(.03*WCO2+.97*.002016)
R=8.31446
HEAT=165000.
SCALE=HEAT/(WCO2*CP)
BULK=650.

@dataclass(frozen=True)
class Parameters:
    case: str
    factor: str
    multiplier: float
    D: float
    rate: float=1.
    k: float=KTH
    h: float=H
    floor: float=1e-6

def cases():
    cases=[]
    for tag,D in (("D0",0.),("D5em5",5e-5)):
        b=Parameters(tag+"_baseline","baseline",1.,D)
        cases.append(b)
        for key,label,base in (("rate","kinetics",1.),("k","conductivity",KTH),("h","wall_coefficient",H)):
            for f in (.8,1.2):
                cases.append(replace(b,case=f"{tag}_{label}_{f:g}",factor=label,multiplier=f,**{key:base*f}))
    for D in (1e-5,2.5e-5,1e-4):
        cases.append(Parameters(f"D_sweep_{D:g}","diffusivity",D/5e-5,D))
    for f in (.1,10.):
        cases.append(Parameters(f"D5em5_floor_{f:g}","concentration_floor",f,5e-5,floor=1e-6*f))
    return cases

class Mesh:
    def __init__(self,folder):
        self.cells=np.genfromtxt(folder/"cells.csv",delimiter=",",names=True)
        self.V=self.cells["volume"]
        self.N=len(self.V)
        if self.N!=9000 or not np.array_equal(self.cells["cell_id"],np.arange(self.N)):
            raise ValueError("Expected verified 9000-cell reference mesh and order")
        with (folder/"faces.csv").open(newline="",encoding="utf-8-sig") as f:
            faces=list(csv.DictReader(f))
        self.i=np.array([int(f["owner"]) for f in faces]);self.j=np.array([int(f["neighbour"]) for f in faces])
        self.a=np.array([float(f["area"]) for f in faces]);self.d=np.array([float(f["distance"]) for f in faces])
        self.p=np.array([float(f["phi"]) for f in faces]);self.patch=np.array([f["patch"] for f in faces])
        self.inlet=self.patch=="inlet";self.outlet=self.patch=="outlet";self.wall=self.patch=="reactorWall"
        self.inner=self.j>=0
        if not (self.inlet.sum()==20 and self.outlet.sum()==20 and self.wall.sum()==450):
            raise ValueError("Unexpected patch geometry")
        if not np.all(np.isfinite(self.V)) or np.any(self.V<=0) or np.any(self.d<=0):
            raise ValueError("Invalid reference geometry")
        if np.max(abs(self.p[self.wall]))>1e-18:
            raise ValueError("Wall flux must be zero")
        fi=-self.p[self.inlet].sum();fo=self.p[self.outlet].sum()
        if fi<=0 or abs(fo/fi-1)>1e-6:raise ValueError("Reference flow imbalance")
        self.z=self.cells["z"]
        self.layers=np.rint(self.z/.002-.5).astype(int)
        if not np.all(np.bincount(self.layers,minlength=450)==20):raise ValueError("Unexpected axial layers")
        self.zi=(np.arange(450)+.5)*.002
        self.layerV=np.bincount(self.layers,weights=self.V)
    def assemble(self,D,thermal,k,h):
        i,j=self.i[self.inner],self.j[self.inner]
        p=self.p[self.inner];g=D*self.a[self.inner]/self.d[self.inner]
        up=np.maximum(p,0)+g;down=np.minimum(p,0)-g
        diag=np.zeros(self.N);b=np.zeros(self.N)
        ii=self.i[self.inlet];gi=D*self.a[self.inlet]/self.d[self.inlet]
        np.add.at(diag,ii,gi)
        if not thermal:np.add.at(b,ii,(gi-self.p[self.inlet])*YIN)
        np.add.at(diag,self.i[self.outlet],self.p[self.outlet])
        if thermal:np.add.at(diag,self.i[self.wall],self.a[self.wall]/(1/h+self.d[self.wall]/k)/(RHO*CP))
        ids=np.arange(self.N)
        A=coo_matrix((np.concatenate((up,down,-up,-down,diag)),
                      (np.concatenate((i,i,j,j,ids)),np.concatenate((i,j,i,j,ids)))),shape=(self.N,self.N)).tocsr()
        return A,b

def split_source(y,theta,p):
    T=TB+theta
    if np.min(T)<423.15 or np.max(T)>873.15:raise ValueError("Outside benchmark equilibrium correlation range")
    extent=.03*(1-np.clip(y,0,YIN)/YIN)
    ctot=1e5/(R*T)
    multiplier=ctot/(1-2*extent)
    co2_per_y=multiplier*.03/YIN
    hydrogen=(.97-4*extent)*multiplier
    k=p.rate*6.76e5*np.exp(-83900/(R*T))
    kc=np.exp(123.2-19.353*np.log(T-273.15))/ctot**2
    eq=4*(extent*multiplier)**3/(kc*hydrogen**4)
    coeff=BULK*WCO2/RHO*k*hydrogen**.2/np.maximum(co2_per_y*y,p.floor)**.7
    return coeff*co2_per_y,coeff*eq

def solve(mesh,p):
    A,b=mesh.assemble(p.D,False,p.k,p.h)
    B,_=mesh.assemble(p.k/(RHO*CP),True,p.k,p.h)
    V=mesh.V
    y=np.full(mesh.N,YIN);theta=np.zeros(mesh.N)
    dt=.1
    inv=factorized((B+diags(V/dt)).tocsc())
    for it in range(1,751):
        a,c=split_source(y,theta,p)
        yn=spsolve(A+diags(V*(a+1/dt)),b+V*(c+y/dt))
        removal=a*yn-c
        tn=inv(V*(theta/dt+SCALE*removal))
        if not np.all(np.isfinite(yn)) or not np.all(np.isfinite(tn)):
            raise RuntimeError("Nonfinite solution")
        dy=np.max(abs(yn-y));dT=np.max(abs(tn-theta))
        y,theta=yn,tn
        if it>=60 and dy<1e-13 and dT<1e-11:break
    a,c=split_source(y,theta,p);source=a*y-c
    q=RHO*CP*SCALE*source;heat=V@q
    if heat<=0:raise ValueError("Expected positive net heat generation")
    residual_Y=np.linalg.norm(A@y-b+V*source,1)*RHO/(heat*WCO2/HEAT)
    residual_T=np.linalg.norm(B@theta-SCALE*V*source,1)*RHO*CP/heat
    ii,oi,wi=mesh.i[mesh.inlet],mesh.i[mesh.outlet],mesh.i[mesh.wall]
    inlet=RHO*np.sum(-mesh.p[mesh.inlet]*YIN+p.D*mesh.a[mesh.inlet]/mesh.d[mesh.inlet]*(YIN-y[ii]))
    exit_flux=RHO*np.sum(mesh.p[mesh.outlet]*y[oi]);flow_out=mesh.p[mesh.outlet].sum()
    loss_in=p.k*np.sum(mesh.a[mesh.inlet]*theta[ii]/mesh.d[mesh.inlet])
    loss_wall=np.sum(mesh.a[mesh.wall]*theta[wi]/(1/p.h+mesh.d[mesh.wall]/p.k))
    loss_out=np.sum(mesh.p[mesh.outlet]*theta[oi])*RHO*CP
    peak=int(np.argmax(theta))
    masserr=100*abs(inlet-exit_flux-heat*WCO2/HEAT)/inlet
    energyerr=100*abs(loss_wall+loss_out+loss_in-heat)/abs(heat)
    ok=(max(residual_Y,residual_T)<1.e-7 and y.min()>=-1e-10 and y.max()<=YIN+1e-10
        and theta.min()>=-1e-4 and masserr<.1 and energyerr<.1 and dy<1e-6 and dT<1e-4)
    out=dict(case=p.case,factor=p.factor,multiplier=p.multiplier,D_m2_s=p.D,rate_factor=p.rate,
             k_W_m_K=p.k,h_W_m2_K=p.h,conc_floor_mol_m3=p.floor,iterations=it,
             CO2_conversion_pct=100*(1-exit_flux/inlet),CO2_out_flux_weighted=exit_flux/(RHO*flow_out),
             T_peak_K=TB+theta[peak],hotspot_z_m=mesh.z[peak],hotspot_x_m=mesh.cells["x"][peak],
             T_bed_K=TB+V@theta/sum(V),T_out_K=TB+loss_out/(RHO*CP*flow_out),
             Q_generation_W=heat,Q_wall_loss_W=loss_wall,Q_inlet_loss_W=loss_in,Q_out_W=loss_out,
             CO2_balance_error_pct=masserr,energy_balance_error_pct=energyerr,
             species_relative_L1=residual_Y,heat_relative_L1=residual_T,last_change_Y=dy,last_change_T_K=dT,
             status="PASS" if ok else "REVIEW")
    profile=np.column_stack((mesh.zi,TB+np.bincount(mesh.layers,weights=V*theta)/mesh.layerV,
                             np.bincount(mesh.layers,weights=V*y)/mesh.layerV,
                             np.bincount(mesh.layers,weights=V*q)/mesh.layerV))
    return out,profile

def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)

def plot(out,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors=["#386c9b","#ce7736"]
    fig,ax=plt.subplots(2,2,figsize=(11,7),layout="constrained")
    factors=("kinetics","conductivity","wall_coefficient")
    for j,key in enumerate(("CO2_conversion_pct","T_peak_K")):
        for i,D in enumerate((0.,5e-5)):
            axis=ax[j,i]
            base=next(r for r in rows if r["factor"]=="baseline" and r["D_m2_s"]==D)
            for k,f in enumerate(factors):
                for off,scale in ((-.17,.8),(.17,1.2)):
                    r=next(r for r in rows if r["factor"]==f and r["D_m2_s"]==D and r["multiplier"]==scale)
                    if base["status"]==r["status"]=="PASS":
                        axis.barh(k+off,r[key]-base[key],height=.32,color=colors[off>0],label=f"{(scale-1)*100:+.0f}%" if k==0 else None)
            axis.set_yticks(range(3),["Kinetic rate","Conductivity","Wall coefficient"])
            axis.axvline(0,color="black",lw=.8);axis.grid(axis="x",alpha=.22)
            axis.set_title("D = 0" if i==0 else "D = 5 × 10⁻⁵ m²/s")
            axis.set_xlabel("Conversion change (percentage points)" if j==0 else "Peak temperature change (K)")
            axis.legend(loc="best")
    fig.suptitle("One-factor sensitivity · 300 L/h · exploratory ±20% perturbations")
    fig.savefig(out/"parameter_sensitivity.png",dpi=300,bbox_inches="tight")
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout="constrained")
    rr=sorted([r for r in rows if r["status"]=="PASS" and r["factor"] in ("diffusivity","baseline")],key=lambda r:r["D_m2_s"])
    for j,key in enumerate(("CO2_conversion_pct","T_peak_K")):
        ax[j].plot([r["D_m2_s"]*1e5 for r in rr],[r[key] for r in rr],"-o",color=colors[0])
        ax[j].set(xlabel="Species diffusivity (10⁻⁵ m²/s)",ylabel="Conversion (%)" if j==0 else "Peak temperature (K)")
        ax[j].grid(alpha=.25)
    fig.suptitle("Common species diffusivity sensitivity · 300 L/h")
    fig.savefig(out/"diffusivity_sensitivity.png",dpi=300,bbox_inches="tight");plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=Path("results/phase4/reference_input"))
    parser.add_argument("--out",type=Path,default=Path("results/phase6/parameter_sensitivity"))
    parser.add_argument("--baseline-only",action="store_true")
    parser.add_argument("--no-plots",action="store_true")
    args=parser.parse_args()
    mesh=Mesh(args.input)
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"profiles").mkdir()
    rows=[]
    for p in cases():
        if args.baseline_only and p.factor!="baseline":continue
        row,profile=solve(mesh,p)
        rows.append(row)
        np.savetxt(args.out/"profiles"/(p.case+".csv"),profile,delimiter=",",header="z_m,T_section_K,YCO2_section,Qdot_section_W_m3",comments="",fmt="%.12g")
        write_csv(args.out/"sensitivity_raw.csv",rows)
        print(f"{p.case:27s} X={row['CO2_conversion_pct']:.8f}% Tpeak={row['T_peak_K']:.5f}K z={row['hotspot_z_m']:.4f}m Qwall={row['Q_wall_loss_W']:.7f}W {row['status']}",flush=True)
    bs={r["D_m2_s"]:r for r in rows if r["factor"]=="baseline"}
    expected={0.:(99.63515216,456.2897015),5e-5:(100.,456.337014)}
    for D,base in bs.items():
        x,t=expected[D]
        if base["status"]!="PASS" or abs(base["CO2_conversion_pct"]-x)>.02 or abs(base["T_peak_K"]-t)>.02:
            raise ValueError("Baseline failed cross-verification against Phase 5.4 OpenFOAM")
    for r in rows:
        base=bs.get(r["D_m2_s"],bs[5e-5])
        r["comparison_baseline"]=base["case"]
        r["conversion_delta_pp"]=r["CO2_conversion_pct"]-base["CO2_conversion_pct"]
        r["peak_delta_K"]=r["T_peak_K"]-base["T_peak_K"]
        r["hotspot_delta_m"]=r["hotspot_z_m"]-base["hotspot_z_m"]
        r["wall_heat_delta_pct"]=100*(r["Q_wall_loss_W"]/base["Q_wall_loss_W"]-1)
    write_csv(args.out/"parameter_sensitivity_summary.csv",rows)
    if not args.no_plots and not args.baseline_only:plot(args.out,rows)
    print("SENSITIVITY STUDY COMPLETED:",args.out)
    print("PASS is numerical only. Factors are exploratory; no calibration or validation claimed.")
    return 0 if all(r["status"]=="PASS" for r in rows) else 1

if __name__=="__main__":
    raise SystemExit(main())
