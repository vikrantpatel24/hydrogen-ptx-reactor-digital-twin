#!/usr/bin/env python3
"""Create Phase 6.4b figures using the saved Python and OpenFOAM CSVs.

Run from the repository root with its Python environment (matplotlib required).
Does not run a solver or modify the original data.
"""
import argparse
import csv
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIFF = (0., 5e-5)
NAMES = ("no_diffusion", "diffusion_5e-5")
LABELS = ("D = 0", "D = 5 × 10⁻⁵ m²/s")
COLORS = ("#246b96", "#bb713a")


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def vals(rows, key):
    return [float(r[key]) for r in rows]


def by_diff(rows, D):
    out = [r for r in rows if float(r["D_m2_s"]) == D]
    if len(out) != 1:
        raise ValueError(f"Expected one row for D={D:g}, found {len(out)}")
    return out[0]


def save(fig, path):
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("SAVED:", path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results/phase6"))
    args = parser.parse_args()
    screening = args.results/"operating_flow"
    target = args.results/"operating_flow_openfoam_150Lh"
    audits = read(target/"openfoam_verification.csv")
    comparison = read(target/"python_openfoam_comparison.csv")
    flow_rows = read(screening/"operating_flow_summary.csv")
    for D in DIFF:
        c, v = by_diff(comparison,D), by_diff(audits,D)
        if float(c["flow_reference_Lh"]) != 150 or float(v["flow_reference_Lh"]) != 150:
            raise ValueError("Phase 6.4b figures require the 150 L/h cases")
        print(f"D={D:g}: numerical {v['status']}; agreement {c['agreement_status']}")

    plt.rcParams.update({"font.size":10, "axes.spines.top":False, "axes.spines.right":False,
                         "axes.labelsize":10, "axes.titlesize":12, "figure.dpi":120})
    # 1. Independent CFD momentum flux versus scaled-flux Python axial profiles.
    fig,ax=plt.subplots(3,2,figsize=(10,9),layout="constrained",sharex=True)
    fields=("T_section_K","YCO2_section","Qdot_section_W_m3")
    ylabels=("Layer mean temperature (K)","Layer mean CO₂ mass fraction","Layer mean heat source (W/m³)")
    for i,(name,D,label) in enumerate(zip(NAMES,DIFF,LABELS)):
        py=read(screening/"profiles"/f"flow_150Lh_{name}.csv")
        cfd=read(target/f"{name}_axial_profile.csv")
        z=vals(py,"z_m"); zc=vals(cfd,"z_m")
        if len(z)!=len(zc) or any(abs(a-b)>1e-6 for a,b in zip(z,zc)):
            raise ValueError("Python and CFD axial profiles have different coordinates")
        for j,(key,ylabel) in enumerate(zip(fields,ylabels)):
            a=ax[j,i]
            a.plot(z,vals(py,key),color=COLORS[0],lw=2,label="Python - scaled flux")
            a.plot(zc,vals(cfd,key),color=COLORS[1],lw=1,ls="--",marker="o",ms=2.5,
                   markevery=max(1,len(zc)//20),label="OpenFOAM - actual flux")
            a.set_ylabel(ylabel); a.grid(alpha=.22); a.set_xlim(0,.9)
            if j==0:a.set_title(label);a.legend(frameon=False,fontsize=8)
            if j==2:a.set_xlabel("Axial position (m)")
    fig.suptitle("150 L/h | Python-OpenFOAM axial profiles",fontsize=15,fontweight="bold")
    save(fig,target/"axial_profile_comparison.png")

    # 2. Numerical errors and agreement scaled to their independent thresholds.
    fig,ax=plt.subplots(1,2,figsize=(11,4.8),layout="constrained")
    groups=[
        (audits, ("CO2_balance_error_pct","energy_balance_error_pct","Qdot_kinetics_L1_pct","flow_balance_error_pct"),
         ("CO₂ conservation","Energy conservation","Kinetic source","Flow conservation"),(.1,.1,.1,1e-4),"OpenFOAM numerical errors"),
        (comparison, ("delta_CO2_conversion_pct","delta_T_peak_K","delta_hotspot_z_m","wall_heat_delta_pct"),
         ("CO₂ conversion","Peak temperature","Hotspot position","Wall heat loss"),(.02,.02,.00201,.1),"Python-OpenFOAM differences")
    ]
    for a,(data,keys,labels,tols,title) in zip(ax,groups):
        a.axvline(1,color="#a62e2e",ls="--",lw=1.3,label="Acceptance limit")
        maximum=1.
        for D,label,color,offset in zip(DIFF,LABELS,COLORS,(-.13,.13)):
            r=by_diff(data,D)
            ratios=[abs(float(r[k]))/t for k,t in zip(keys,tols)]
            if not all(math.isfinite(x) for x in ratios):
                raise ValueError("Nonfinite error ratio")
            maximum=max(maximum,*ratios)
            for k,ratio in enumerate(ratios):
                a.scatter(ratio,k+offset,s=49,color=color,marker="o" if D==0 else "s",
                          label=label if k==0 else None,zorder=3)
        a.set_xscale("symlog",linthresh=1e-8,linscale=.65)
        a.set_xlim(0,maximum*1.35);a.set_yticks(range(len(labels)),labels=labels)
        a.invert_yaxis();a.set_title(title);a.set_xlabel("Absolute error / acceptance limit")
        a.grid(axis="x",alpha=.22)
        a.legend(frameon=False,fontsize=8,loc="best")
    fig.suptitle("150 L/h | Numerical verification and cross-model agreement",fontsize=15,fontweight="bold")
    save(fig,target/"verification_and_agreement.png")

    # 3. Place the independently solved 150 L/h point in the screening context.
    fig,ax=plt.subplots(2,2,figsize=(10,7),layout="constrained")
    keys=("CO2_conversion_pct","T_peak_K","hotspot_z_m","Q_wall_loss_W")
    labels=("CO₂ conversion (%)","Peak temperature (K)","Hotspot axial position (m)","Wall heat loss (W, 5° wedge)")
    for a,key,ylabel in zip(ax.ravel(),keys,labels):
        for D,label,color in zip(DIFF,LABELS,COLORS):
            data=sorted([r for r in flow_rows if float(r["D_m2_s"])==D and r["status"]=="PASS"],
                        key=lambda r:float(r["flow_reference_Lh"]))
            a.plot(vals(data,"flow_reference_Lh"),vals(data,key),"-o",lw=1.6,ms=4,color=color,
                   label=label+" (Python)")
            c=by_diff(audits,D)
            a.scatter(150,float(c[key]),s=92,marker="D",facecolors="none",edgecolors=color,lw=1.7,
                      label=label+" (OpenFOAM)",zorder=4)
        a.set(xlabel="Reference flow (L/h)",ylabel=ylabel,xticks=[150,225,300,375,450])
        a.grid(alpha=.22)
    ax[0,0].legend(frameon=False,fontsize=7.5)
    fig.suptitle("Operating-flow screening | independent OpenFOAM check at 150 L/h",
                 fontsize=14,fontweight="bold")
    save(fig,target/"operating_flow_verified_point.png")
    print("Plots complete. OpenFOAM check is at 150 L/h only; other screening points do not have new momentum solutions.")


if __name__=="__main__":
    main()
