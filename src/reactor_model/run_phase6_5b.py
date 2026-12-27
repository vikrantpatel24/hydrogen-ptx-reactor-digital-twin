#!/usr/bin/env python3
"""Phase 6.5b: model-form diagnostics, no fitting or new CFD cases.

Compare isotropic vs radial-only heat dispersion and 3.0 vs 3.5 mol% CO2
at 150 and 300 L/h. Dspecies=0 to match the paper's neglect of species
dispersion. Reuse verified Phase 6.3 mesh and finite-volume species operator.
The 3.5% feed is a literature ambiguity test, not a confirmed Fig. 4 condition.
"""
import argparse
import csv
from pathlib import Path
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,factorized
import run_phase6_3 as base

M_H2=.002016
M_CO2=base.WCO2
FLOWS=(150,300)


def read(path):
    with path.open(newline="",encoding="utf-8-sig") as f:return list(csv.DictReader(f))

def write(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def feed(x):
    molar_mass=x*M_CO2+(1-x)*M_H2
    rho=base.RHO*molar_mass/(.03*M_CO2+.97*M_H2)
    return x*M_CO2/molar_mass,rho

def thermal_matrix(mesh,rho,axial):
    # The verified mesh is orthogonal in z and has radial rings.
    # Radial conductivity stays at the published benchmark value.
    i,j=mesh.i[mesh.inner],mesh.j[mesh.inner]
    same_layer=mesh.layers[i]==mesh.layers[j]
    if np.any(~same_layer & (abs(mesh.layers[i]-mesh.layers[j])!=1)):
        raise ValueError("Unexpected internal-face topology")
    k=np.where(same_layer,base.KTH,axial)
    conductance=k*mesh.a[mesh.inner]/mesh.d[mesh.inner]/(rho*base.CP)
    phi=mesh.p[mesh.inner]
    up=np.maximum(phi,0)+conductance
    down=np.minimum(phi,0)-conductance
    diag=np.zeros(mesh.N)
    np.add.at(diag,mesh.i[mesh.inlet],axial*mesh.a[mesh.inlet]/mesh.d[mesh.inlet]/(rho*base.CP))
    np.add.at(diag,mesh.i[mesh.outlet],mesh.p[mesh.outlet])
    np.add.at(diag,mesh.i[mesh.wall],
              mesh.a[mesh.wall]/(1/base.H+mesh.d[mesh.wall]/base.KTH)/(rho*base.CP))
    ar=np.arange(mesh.N)
    return coo_matrix((np.concatenate((up,down,-up,-down,diag)),
                       (np.concatenate((i,i,j,j,ar)),np.concatenate((i,j,i,j,ar)))),
                      shape=(mesh.N,mesh.N)).tocsr()

def rates(y,theta,feed_x,yin,rho):
    T=base.TB+theta
    if np.any(T<423.15) or np.any(T>873.15):raise ValueError("Kinetic temperature range")
    extent=feed_x*(1-np.clip(y,0,yin)/yin)
    ctot=1e5/(base.R*T)
    multiplier=ctot/(1-2*extent)
    co2_per_y=multiplier*feed_x/yin
    hydrogen=(1-feed_x-4*extent)*multiplier
    k=6.76e5*np.exp(-83900/(base.R*T))
    kc=np.exp(123.2-19.353*np.log(T-273.15))/ctot**2
    eq=4*(extent*multiplier)**3/(kc*hydrogen**4)
    coefficient=base.BULK*M_CO2/rho*k*hydrogen**.2/np.maximum(co2_per_y*y,1e-6)**.7
    return coefficient*co2_per_y,coefficient*eq

def solve(mesh,flow,x,axial,exp):
    yin,rho=feed(x); V=mesh.V
    A,b=mesh.assemble(0.,False,base.KTH,base.H)
    b=b*(yin/base.YIN) # change only feed boundary of the D=0 species operator
    B=thermal_matrix(mesh,rho,axial)
    if x==.03 and axial==base.KTH:
        # Exact agreement with existing isotropic discretization is mandatory.
        Bref,_=mesh.assemble(base.KTH/(base.RHO*base.CP),True,base.KTH,base.H)
        diff=(B-Bref).data
        if diff.size and np.max(np.abs(diff))>1e-12:raise ValueError("Baseline thermal assembly mismatch")
    y=np.full(mesh.N,yin);theta=np.zeros(mesh.N)
    dt=.1
    inv=factorized((B+diags(V/dt)).tocsc())
    scale=base.HEAT/(M_CO2*base.CP)
    for it in range(1,751):
        a,c=rates(y,theta,x,yin,rho)
        yn=spsolve(A+diags(V*(a+1/dt)),b+V*(c+y/dt))
        removal=a*yn-c
        tn=inv(V*(theta/dt+scale*removal))
        if not np.all(np.isfinite(yn)) or not np.all(np.isfinite(tn)):raise ValueError("Nonfinite solution")
        dy=np.max(abs(yn-y));dT=np.max(abs(tn-theta))
        y,theta=yn,tn
        if it>=60 and dy<1e-13 and dT<1e-11:break
    a,c=rates(y,theta,x,yin,rho)
    source=a*y-c
    q=rho*base.CP*scale*source
    heat=V@q
    if heat<=0:raise ValueError("Expected net exothermic heat")
    ii,oi,wi=mesh.i[mesh.inlet],mesh.i[mesh.outlet],mesh.i[mesh.wall]
    min_co2=rho*np.sum(-mesh.p[mesh.inlet])*yin
    mout=rho*np.sum(mesh.p[mesh.outlet]*y[oi])
    qin=axial*np.sum(mesh.a[mesh.inlet]*theta[ii]/mesh.d[mesh.inlet])
    qwall=np.sum(mesh.a[mesh.wall]*theta[wi]/(1/base.H+mesh.d[mesh.wall]/base.KTH))
    qout=rho*base.CP*np.sum(mesh.p[mesh.outlet]*theta[oi])
    masserr=100*abs(min_co2-mout-heat*M_CO2/base.HEAT)/min_co2
    energyerr=100*abs(heat-qin-qwall-qout)/heat
    res_y=np.linalg.norm(A@y-b+V*source,1)*rho/(heat*M_CO2/base.HEAT)
    res_T=np.linalg.norm(B@theta-scale*V*source,1)*rho*base.CP/heat
    peak=int(np.argmax(theta))
    center=np.array([base.TB+theta[g[np.argmin(mesh.cells["x"][g])]] for g in
                     (np.flatnonzero(mesh.layers==k) for k in range(450))])
    ez=np.array([float(r["z_m_approx"]) for r in exp if float(r["flow_L_h"])==flow])
    et=np.array([float(r["centerline_T_C_approx"]) for r in exp if float(r["flow_L_h"])==flow])
    if len(ez)!=8 or np.min(ez)<mesh.zi.min() or np.max(ez)>mesh.zi.max():raise ValueError("Unexpected experimental data")
    err=np.interp(ez,mesh.zi,center)-273.15-et
    ok=(max(res_y,res_T)<1e-7 and y.min()>=-1e-10 and y.max()<=yin+1e-10 and theta.min()>=-1e-4
        and masserr<.1 and energyerr<.1 and dy<1e-6 and dT<1e-4)
    name=("isotropic" if axial>0 else "radial_only")+("_3p0" if x==.03 else "_3p5")
    row=dict(flow_reference_Lh=flow,case=name,CO2_feed_mol_pct=100*x,D_m2_s=0.,
             k_radial_W_m_K=base.KTH,k_axial_W_m_K=axial,rho_kg_m3=rho,cp_J_kg_K=base.CP,
             CO2_conversion_pct=100*(1-mout/min_co2),T_peak_K=base.TB+theta[peak],
             hotspot_z_m=mesh.z[peak],Q_generation_W=heat,Q_wall_loss_W=qwall,Q_inlet_loss_W=qin,
             Q_out_W=qout,reference_temperature_RMSE_K=float(np.sqrt(np.mean(err**2))),
             reference_temperature_bias_K=float(np.mean(err)),CO2_balance_error_pct=masserr,
             energy_balance_error_pct=energyerr,species_relative_L1=res_y,heat_relative_L1=res_T,
             last_change_Y=dy,last_change_T_K=dT,iterations=it,status="PASS" if ok else "REVIEW")
    profile=np.column_stack((mesh.zi,center,base.TB+np.bincount(mesh.layers,weights=V*theta)/mesh.layerV,
                            np.bincount(mesh.layers,weights=V*y)/mesh.layerV))
    return row,profile

def plots(out,rows,profiles,exp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors={"isotropic_3p0":"#246b96","radial_only_3p0":"#0d9488","isotropic_3p5":"#bc7436","radial_only_3p5":"#9d5a91"}
    labels={"isotropic_3p0":"3.0% · isotropic","radial_only_3p0":"3.0% · radial only",
            "isotropic_3p5":"3.5% · isotropic","radial_only_3p5":"3.5% · radial only"}
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    for col,flow in enumerate(FLOWS):
        er=[r for r in exp if float(r["flow_L_h"])==flow]
        ax[0,col].scatter([float(r["z_m_approx"]) for r in er],[float(r["centerline_T_C_approx"]) for r in er],
                          c="black",marker="x",label="Figure 4 visual estimates",zorder=5)
        for name,c in colors.items():
            p=profiles[flow,name]
            ax[0,col].plot(p[:,0],p[:,1]-273.15,color=c,label=labels[name],lw=1.5)
            rr=next(r for r in rows if r["flow_reference_Lh"]==flow and r["case"]==name)
            ax[1,col].scatter(rr["CO2_conversion_pct"],rr["reference_temperature_RMSE_K"],color=c,s=65,label=labels[name])
        ax[0,col].set(title=f"{flow} L/h",xlabel="Axial position (m)",ylabel="Near-axis temperature (°C)",xlim=(0,.9))
        ax[1,col].set(xlabel="CO₂ conversion (%)",ylabel="RMSE vs selected Figure 4 points (K)")
        ax[1,col].axvline(100 if flow==150 else 90,color="black",ls="--",lw=1,label="Rounded published conversion")
        for a in ax[:,col]:a.grid(alpha=.22);a.legend(frameon=False,fontsize=7)
    fig.suptitle("Phase 6.5b | Model-form and feed ambiguity diagnostics (no fitting)",fontsize=14,fontweight="bold")
    fig.savefig(out/"model_form_comparison.png",dpi=300,bbox_inches="tight");plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=None)
    parser.add_argument("--no-plots",action="store_true")
    args=parser.parse_args()
    root=args.repo
    out=args.out or root/"results/phase6/model_form_diagnostics"
    if out.exists():raise ValueError(f"Output exists: {out}; choose a fresh --out")
    mesh=base.Mesh(root/"results/phase4/reference_input")
    exp=read(root/"data/experimental/figure4_axial_temperature_approx.csv")
    screening=read(root/"results/phase6/operating_flow/operating_flow_summary.csv")
    phi0=mesh.p.copy()
    rows=[];profiles={}
    # Recheck the existing model before any alternate formulation.
    for flow in (300,150):
        mesh.p=phi0*(flow/300.)
        for x,axial in ((.03,base.KTH),(.03,0.),(.035,base.KTH),(.035,0.)):
            row,p=solve(mesh,flow,x,axial,exp)
            if row["case"]=="isotropic_3p0":
                r=next(r for r in screening if float(r["flow_reference_Lh"])==flow and float(r["D_m2_s"])==0.)
                if row["status"]!="PASS" or abs(row["CO2_conversion_pct"]-float(r["CO2_conversion_pct"]))>.02 or abs(row["T_peak_K"]-float(r["T_peak_K"]))>.02:
                    raise ValueError(f"{flow} L/h baseline no longer matches Phase 6.4a")
                ref=row
            row["delta_conversion_vs_baseline_pp"]=row["CO2_conversion_pct"]-ref["CO2_conversion_pct"]
            row["delta_Tpeak_vs_baseline_K"]=row["T_peak_K"]-ref["T_peak_K"]
            row["delta_RMSE_vs_baseline_K"]=row["reference_temperature_RMSE_K"]-ref["reference_temperature_RMSE_K"]
            rows.append(row);profiles[flow,row["case"]]=p
            print(f"{flow} L/h {row['case']:17s} X={row['CO2_conversion_pct']:.6f}% Tpeak={row['T_peak_K']:.5f}K RMSE={row['reference_temperature_RMSE_K']:.4f}K {row['status']}",flush=True)
    out.mkdir(parents=True,exist_ok=False);(out/"profiles").mkdir()
    write(out/"model_form_summary.csv",rows)
    for (flow,name),p in profiles.items():
        np.savetxt(out/"profiles"/f"{flow}Lh_{name}.csv",p,delimiter=",",header="z_m,T_inner_cell_K,T_section_K,YCO2_section",comments="",fmt="%.12g")
    if not args.no_plots:plots(out,rows,profiles,exp)
    (out/"README.txt").write_text(
        "Diagnostic model-form study; no fitted parameters or new momentum solutions. 150 L/h phi is scaled from 300 L/h, verified at that point in Phase 6.4b for the original closures.\n"
        "Dspecies=0 (paper neglects mass dispersion). Axial thermal conductivity is either the original 0.27 W/m/K or zero (the paper neglects axial heat dispersion). Radial conductivity and wall coefficient unchanged.\n"
        "3.0 mol% CO2 is Figure 4's stated feed. 3.5% is the alternative described in Section 2.2, not verified as the Figure 4 condition. Balance H2. Density scales with inlet molar mass at fixed pressure and temperature; Cp stays fixed deliberately.\n"
        "RMSE versus eight approximate Figure 4 centerline temperature points uses inner-cell temperatures, not exact centerline temperatures. For 3.5% this is a sensitivity diagnostic, not validation. PASS is numerical only. All powers are 5-degree wedge values.\n"
        "Reference: Martinez Molina, Kern and Jess, 2016, DOI 10.1002/ceat.201500614, Sections 2.2, 3 and Figure 4.\n",encoding="utf-8")
    print("SAVED:",out)
    return 0 if all(r["status"]=="PASS" for r in rows) else 1

if __name__=="__main__":
    raise SystemExit(main())
