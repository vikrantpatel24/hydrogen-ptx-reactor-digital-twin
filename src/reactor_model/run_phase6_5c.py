#!/usr/bin/env python3
"""Phase 6.5c: conservative sensible-enthalpy and heat-transfer closures.

No fitted parameters. Uses verified mesh, frozen volumetric inlet flux
converted to a fixed mass flux at reference density, 3 mol% CO2 and D=0,
radial-only conduction (paper's approximation), and ideal-gas NASA7 Cp.
Not a full variable-density momentum solver.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
import run_phase6_3 as base
import run_phase6_5b as diag

# Low-temperature NASA7 Cp/R coefficients (200-1000 K).
# GRI-Mech 3.0 data distributed by Cantera:
# https://www.cantera.org/dev/examples/input/gri30.html
# Order: CO2, H2, CH4, H2O. No change to reaction kinetics.
COEFF=np.array([
    [2.35677352,8.98459677e-3,-7.12356269e-6,2.45919022e-9,-1.43699548e-13],
    [2.34433112,7.98052075e-3,-1.9478151e-5,2.01572094e-8,-7.37611761e-12],
    [5.14987613,-.0136709788,4.91800599e-5,-4.84743026e-8,1.66693956e-11],
    [4.19864056,-2.0364341e-3,6.52040211e-6,-5.48797062e-9,1.77197817e-12]])
M=np.array([.044009,.002016,.016043,.018015])
NU=np.array([-1.,-4.,1.,2.])
X=.03
YIN=base.YIN
RHO=base.RHO
T0=base.TB
FLOWS=(300,150)
CASES=("radial_constant","variable_cp","consistent_enthalpy","enthalpy_flow_transfer")

def read(path):
    with path.open(newline="",encoding="utf-8-sig") as f:return list(csv.DictReader(f))

def write(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def cp_average(T,Tr):
    # Integral of each Cp polynomial divided by T-Tr, with a continuous
    # value at T=Tr. Returns average molar Cp, J/(mol K), species x cells.
    T=np.atleast_1d(T)
    if np.min(T)<200 or np.max(T)>1000 or not 200<=Tr<=1000:
        raise ValueError("NASA7 low-temperature range exceeded")
    powers=np.stack([sum(T**j*Tr**(n-j) for j in range(n+1))/(n+1) for n in range(5)])
    return base.R*(COEFF@powers)

def massfrac(y):
    # The single reaction conserves mass exactly with these molecular masses.
    yc=np.clip(y,0,YIN)
    extent=(YIN-yc)/M[0]
    ys=np.stack([yc,1-YIN+NU[1]*M[1]*extent,M[2]*extent,2*M[3]*extent])
    if np.any(ys<-1e-12) or np.max(abs(ys.sum(axis=0)-1))>1e-10:
        raise ValueError("Stoichiometric mass fractions inconsistent")
    return ys

def c_eff(y,theta,variable):
    if not variable:return np.full_like(theta,base.CP)
    return np.sum(massfrac(y)*(cp_average(T0+theta,T0)/M[:,None]),axis=0)

def release_at_inlet():
    delta_h=float(NU@cp_average(np.array([T0]),298.15)[:,0])*(T0-298.15)
    return base.HEAT-delta_h

def conductance(mesh,kr,h):
    i,j=mesh.i[mesh.inner],mesh.j[mesh.inner]
    radial=mesh.layers[i]==mesh.layers[j]
    g=kr*radial*mesh.a[mesh.inner]/mesh.d[mesh.inner]
    wall=mesh.i[mesh.wall]
    gw=mesh.a[mesh.wall]/(1/h+mesh.d[mesh.wall]/kr)
    return coo_matrix((np.concatenate((g,-g,-g,g,gw)),
                       (np.concatenate((i,i,j,j,wall)),np.concatenate((i,j,i,j,wall)))),
                      shape=(mesh.N,mesh.N)).tocsr(),gw

def solve(mesh,flow,case,exp):
    variable=case!="radial_constant"
    heat=release_at_inlet() if case in ("consistent_enthalpy","enthalpy_flow_transfer") else base.HEAT
    # Paper Sec. 4.4: approximately 10% dynamic contribution in this low-Re
    # regime. Diagnostic linear scaling of that part, not an exact re-fit
    # or complete reproduction of Eqs. 7,9,22.
    multiplier=.9+.1*flow/300 if case=="enthalpy_flow_transfer" else 1.
    kr=base.KTH*multiplier
    hi=170.*multiplier
    h=1/(1/hi+1/2503.)
    K,gw=conductance(mesh,kr,h)
    A,b=mesh.assemble(0.,False,base.KTH,base.H)
    V=mesh.V;dt=.1
    y=np.full(mesh.N,YIN);theta=np.zeros(mesh.N)
    for it in range(1,751):
        a,c=diag.rates(y,theta,X,YIN,RHO)
        yn=spsolve(A+diags(V*(a+1/dt)),b+V*(c+y/dt))
        removal=a*yn-c
        cold=c_eff(y,theta,variable)
        cn=c_eff(yn,theta,variable)
        q=RHO*heat/M[0]*removal
        # Sensible enthalpy is h_s=C_eff(Y,T)*(T-Tin). Upwind MASS flux
        # transports h_s, so changes in mixture composition remain in the
        # energy balance. Lag C_eff, iterate to steady state.
        C=diags(cn)
        lhs=RHO*(A@C+diags(V*cn/dt))+K
        tn=spsolve(lhs,RHO*V*cold*theta/dt+V*q)
        if not np.all(np.isfinite(yn)) or not np.all(np.isfinite(tn)):raise ValueError("Nonfinite state")
        dy=np.max(abs(yn-y));dT=np.max(abs(tn-theta))
        y,theta=yn,tn
        if it>=60 and dy<1e-13 and dT<1e-11:break
    a,c=diag.rates(y,theta,X,YIN,RHO)
    q=RHO*heat/M[0]*(a*y-c)
    qgen=V@q
    if qgen<=0:raise ValueError("Nonpositive net heat release")
    ce=c_eff(y,theta,variable)
    hs=ce*theta
    oi=mesh.i[mesh.outlet];wi=mesh.i[mesh.wall]
    mi=RHO*(-mesh.p[mesh.inlet].sum())*YIN
    mo=RHO*np.sum(mesh.p[mesh.outlet]*y[oi])
    qw=gw@theta[wi]
    qo=RHO*np.sum(mesh.p[mesh.outlet]*hs[oi])
    errY=100*abs(mi-mo-qgen*M[0]/heat)/mi
    errT=100*abs(qgen-qw-qo)/qgen
    resY=np.linalg.norm(A@y-b+V*(a*y-c),1)*RHO/(qgen*M[0]/heat)
    resT=np.linalg.norm(RHO*A@hs+K@theta-V*q,1)/qgen
    peak=int(np.argmax(theta))
    center=np.array([T0+theta[g[np.argmin(mesh.cells["x"][g])]] for g in
                     (np.flatnonzero(mesh.layers==k) for k in range(450))])
    ee=[r for r in exp if float(r["flow_L_h"])==flow]
    ez=np.array([float(r["z_m_approx"]) for r in ee]);et=np.array([float(r["centerline_T_C_approx"]) for r in ee])
    if len(ez)!=8 or ez.min()<mesh.zi.min() or ez.max()>mesh.zi.max():raise ValueError("Unexpected validation points")
    errors=np.interp(ez,mesh.zi,center)-273.15-et
    ok=(max(resY,resT)<1e-7 and errY<.1 and errT<.1 and dy<1e-6 and dT<1e-4
        and y.min()>=-1e-10 and y.max()<=YIN+1e-10 and theta.min()>=-1e-4)
    row=dict(flow_reference_Lh=flow,case=case,CO2_feed_mol_pct=3,D_m2_s=0.,
             heat_release_reference_J_mol=heat,k_radial_W_m_K=kr,h_internal_W_m2_K=hi,
             h_overall_W_m2_K=h,cp_eff_min_J_kg_K=float(ce.min()),cp_eff_max_J_kg_K=float(ce.max()),
             CO2_conversion_pct=100*(1-mo/mi),T_peak_K=T0+theta[peak],hotspot_z_m=mesh.z[peak],
             Q_generation_W=qgen,Q_wall_loss_W=qw,Q_out_W=qo,
             reference_temperature_RMSE_K=float(np.sqrt(np.mean(errors**2))),
             reference_temperature_bias_K=float(np.mean(errors)),CO2_balance_error_pct=errY,
             energy_balance_error_pct=errT,species_relative_L1=resY,heat_relative_L1=resT,
             max_change_Y=dy,max_change_T_K=dT,iterations=it,status="PASS" if ok else "REVIEW")
    profile=np.column_stack((mesh.zi,center,T0+np.bincount(mesh.layers,weights=V*theta)/mesh.layerV,
                            np.bincount(mesh.layers,weights=V*ce)/mesh.layerV))
    return row,profile

def plots(out,rows,profiles,exp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels=("Constant Cp","Variable Cp, fixed heat","Consistent enthalpy","+ flow-dependent heat transfer")
    colors=("#426b9e","#459783","#b57234","#8d5d9c")
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    for col,flow in enumerate(FLOWS):
        er=[r for r in exp if float(r["flow_L_h"])==flow]
        ax[0,col].scatter([float(r["z_m_approx"]) for r in er],[float(r["centerline_T_C_approx"]) for r in er],
                          c="black",marker="x",label="Figure 4 visual estimates",zorder=5)
        for name,label,color in zip(CASES,labels,colors):
            p=profiles[flow,name]
            ax[0,col].plot(p[:,0],p[:,1]-273.15,color=color,lw=1.5,label=label)
            rr=next(r for r in rows if r["flow_reference_Lh"]==flow and r["case"]==name)
            ax[1,col].scatter(rr["CO2_conversion_pct"],rr["reference_temperature_RMSE_K"],color=color,s=65,label=label)
        ax[0,col].set(title=f"{flow} L/h",xlabel="Axial position (m)",ylabel="Near-axis temperature (°C)",xlim=(0,.9))
        ax[1,col].set(xlabel="CO₂ conversion (%)",ylabel="RMSE vs selected Figure 4 points (K)")
        ax[1,col].axvline(90 if flow==300 else 100,color="black",ls="--",lw=1,label="Rounded published conversion")
        for a in ax[:,col]:a.grid(alpha=.22);a.legend(frameon=False,fontsize=7)
    fig.suptitle("Phase 6.5c | Conservative enthalpy and heat-transfer closure sensitivity",fontsize=14,fontweight="bold")
    fig.savefig(out/"physical_closure_comparison.png",dpi=300,bbox_inches="tight");plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=None)
    parser.add_argument("--no-plots",action="store_true")
    args=parser.parse_args();root=args.repo
    out=args.out or root/"results/phase6/physical_closure_diagnostics"
    if out.exists():raise ValueError(f"Output exists: {out}; choose a fresh --out")
    mesh=base.Mesh(root/"results/phase4/reference_input")
    exp=read(root/"data/experimental/figure4_axial_temperature_approx.csv")
    previous=read(root/"results/phase6/model_form_diagnostics/model_form_summary.csv")
    phi0=mesh.p.copy()
    rows=[];profiles={}
    print(f"Reference reaction heat corrected from 298.15 K to {T0:.2f} K: {release_at_inlet()/1000:.5f} kJ/mol",flush=True)
    for flow in FLOWS:
        mesh.p=phi0*(flow/300.)
        for case in CASES:
            row,p=solve(mesh,flow,case,exp)
            if case=="radial_constant":
                ref=next(r for r in previous if float(r["flow_reference_Lh"])==flow and r["case"]=="radial_only_3p0")
                if row["status"]!="PASS" or abs(row["CO2_conversion_pct"]-float(ref["CO2_conversion_pct"]))>.02 or abs(row["T_peak_K"]-float(ref["T_peak_K"]))>.02:
                    raise ValueError(f"{flow} L/h constant-Cp radial-only baseline mismatch vs Phase 6.5b")
                reference=row
            row["delta_conversion_vs_baseline_pp"]=row["CO2_conversion_pct"]-reference["CO2_conversion_pct"]
            row["delta_Tpeak_vs_baseline_K"]=row["T_peak_K"]-reference["T_peak_K"]
            row["delta_RMSE_vs_baseline_K"]=row["reference_temperature_RMSE_K"]-reference["reference_temperature_RMSE_K"]
            rows.append(row);profiles[flow,case]=p
            print(f"{flow} L/h {case:24s} X={row['CO2_conversion_pct']:.6f}% Tpeak={row['T_peak_K']:.5f} K RMSE={row['reference_temperature_RMSE_K']:.4f} K {row['status']}",flush=True)
    out.mkdir(parents=True,exist_ok=False);(out/"profiles").mkdir()
    write(out/"physical_closure_summary.csv",rows)
    for (flow,name),p in profiles.items():
        np.savetxt(out/"profiles"/f"{flow}Lh_{name}.csv",p,delimiter=",",header="z_m,T_inner_cell_K,T_section_K,cp_effective_section_J_kg_K",comments="",fmt="%.12g")
    if not args.no_plots:plots(out,rows,profiles,exp)
    (out/"README.txt").write_text(
        "Phase 6.5c: ideal-gas Cp and conservative sensible-enthalpy flux; no calibration.\n"
        "3% CO2 feed, D=0, radial-only heat conduction. Fixed mass flux from Phase 6.4 scaled momentum flux, not variable-density CFD.\n"
        "The first case reproduces Phase 6.5b radial-only constant-Cp results. The second isolates mixture Cp while intentionally holding the heat source at 165 kJ/mol referenced to inlet; it is a diagnostic only. The third applies Kirchhoff correction from 298.15 K to inlet to avoid inconsistent sensible-enthalpy reference.\n"
        "NASA7 Cp from GRI-Mech 3.0 via Cantera, https://www.cantera.org/dev/examples/input/gri30.html; valid 200-1000 K. Existing kinetic law unchanged.\n"
        "Fourth case uses approximate flow-dependent transfer: 90% static + 10% dynamic at 300 L/h, linear scaling of dynamic part. Based on Section 4.4 discussion, Martinez Molina et al. (2016), DOI 10.1002/ceat.201500614; not an exact reconstruction of full transport correlations.\n"
        "Temperature RMSE compares near-axis cell values with eight approximate visually extracted centerline points per flow. No fitting. PASS means numerical conservation, convergence and bounds only. All integrated powers are 5-degree wedge values.\n",encoding="utf-8")
    print("SAVED:",out);return 0 if all(r["status"]=="PASS" for r in rows) else 1

if __name__=="__main__":raise SystemExit(main())
