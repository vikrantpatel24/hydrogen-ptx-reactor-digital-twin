#!/usr/bin/env python3
"""Compare saved OpenFOAM inner-cell temperatures to approximate Figure 4 data.

Run from repository root. No CFD run, parameter changes, or calibration.
Requires NumPy and Matplotlib (same environment as Phase 6.4).
"""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES=(("no_diffusion",0.),("diffusion_5e-5",5e-5))
COLORS=("#246b96","#bb713a")

def read(p):
    with p.open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write(p,rr):
    with p.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]))
        w.writeheader();w.writerows(rr)

def arr(rows,key):
    return np.array([float(r[key]) for r in rows])

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=None)
    a=parser.parse_args()
    root=a.repo
    out=a.out or root/"results/phase6/experimental_validation"
    if out.exists():raise ValueError(f"Output exists: {out}; choose a fresh --out")
    exp=read(root/"data/experimental/figure4_axial_temperature_approx.csv")
    samples=[];summary=[]
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained",sharex="col",sharey="row")
    for col,flow in enumerate((300,150)):
        er=[x for x in exp if float(x["flow_L_h"])==flow]
        z=arr(er,"z_m_approx");te=arr(er,"centerline_T_C_approx")
        if len(z)!=8 or np.any(np.diff(z)<=0):
            raise ValueError(f"Unexpected experimental points at {flow} L/h")
        ax[0,col].scatter(z,te,marker="x",c="#222222",s=50,label="Figure 4 visual estimates",zorder=5)
        for (case,D),color in zip(CASES,COLORS):
            if flow==300:
                path=root/"openfoam/phase5/04_coupled_reactive_300Lh/run_001"/case/"axial_profile.csv"
            else:
                path=root/"results/phase6/operating_flow_openfoam_150Lh"/(case+"_axial_profile.csv")
            rows=read(path)
            zc=arr(rows,"z_m");tc=arr(rows,"T_inner_cell_K")-273.15
            if len(zc)!=450 or np.any(np.diff(zc)<=0) or not np.all(np.isfinite(tc)) or z.min()<zc.min() or z.max()>zc.max():
                raise ValueError(f"Unexpected CFD axial profile: {path}")
            pred=np.interp(z,zc,tc);err=pred-te
            row=dict(flow_L_h=flow,case=case,D_m2_s=D,n_approx_points=len(z),
                     MAE_K=float(np.mean(abs(err))),RMSE_K=float(np.sqrt(np.mean(err**2))),
                     bias_K=float(np.mean(err)),max_absolute_error_K=float(np.max(abs(err))),
                     CO2_conversion_reference_pct=90 if flow==300 else 100,
                     source=str(path.relative_to(root)))
            summary.append(row)
            for x,e,t,d in zip(z,te,pred,err):
                samples.append(dict(flow_L_h=flow,case=case,D_m2_s=D,z_m_approx=x,
                                    experimental_T_C_approx=e,openfoam_inner_cell_T_C=t,error_K=d))
            label="D = 0" if D==0 else "D = 5 × 10⁻⁵ m²/s"
            ax[0,col].plot(zc,tc,color=color,label=label,lw=1.7)
            ax[1,col].plot(z,err,color=color,marker="o",ms=3,label=label)
            print(f"{flow} L/h {case}: MAE={row['MAE_K']:.4f} K, RMSE={row['RMSE_K']:.4f} K, bias={row['bias_K']:+.4f} K")
        ax[0,col].set_title(f"{flow} L/h (20 °C, 1 bar reference)")
        ax[0,col].set_ylabel("Near-axis temperature (°C)")
        ax[0,col].legend(frameon=False,fontsize=8)
        ax[1,col].axhline(0,color="black",lw=.8)
        ax[1,col].set(xlabel="Axial position (m)",ylabel="CFD minus approximate experiment (K)")
        for axis in ax[:,col]:axis.grid(alpha=.2);axis.set_xlim(0,.9)
    fig.suptitle("Phase 6.5a | Preliminary experimental temperature assessment",fontsize=15,fontweight="bold")
    out.mkdir(parents=True,exist_ok=False)
    write(out/"temperature_validation_summary.csv",summary)
    write(out/"temperature_validation_points.csv",samples)
    fig.savefig(out/"experimental_temperature_comparison.png",dpi=300,bbox_inches="tight")
    plt.close(fig)
    (out/"README.txt").write_text(
        "Source: Martinez Molina, Kern and Jess (2016), Chemical Engineering & Technology 39, 2404-2415, DOI 10.1002/ceat.201500614, Figure 4a,c.\n"
        "The existing experimental CSV contains eight visually estimated points at each flow, not raw measurements.\n"
        "OpenFOAM innermost cell values are linearly interpolated in z and compared to approximate centerline measurements. They are a near-axis proxy, not exactly reconstructed centerline values.\n"
        "CFD profiles: Phase 5.4 at 300 L/h, Phase 6.4b at 150 L/h. The signed error is CFD minus experiment.\n"
        "Figure 4 reports rounded measured conversions of 90% (300 L/h) and 100% (150 L/h), and 3% CO2 feed; Section 2.2 says 3.5%. The discrepancy in feed specification is unresolved.\n"
        "No physical model coefficients were fitted or changed. This is diagnostic comparison, not experimental validation of the full operating envelope.\n",
        encoding="utf-8")
    print("SAVED:",out)

if __name__=="__main__":
    main()
