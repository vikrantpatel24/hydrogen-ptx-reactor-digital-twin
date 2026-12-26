#!/usr/bin/env python3
"""Phase 5.6: reproduce publication-ready figures from verified Phase 5 data.

Extract in WSL using only the standard library. If matplotlib is unavailable,
render the extracted data with --plot-only in the existing Windows venv.
No solver run, change to source files, interpolation, or fabricated data.
"""
import argparse
import csv
import math
from pathlib import Path
import shutil
import sys

ROOT = Path.home() / "OpenFOAM/hydrogen-ptx-reactor/phase5"
CASES = ("no_diffusion", "diffusion_5e-5")
FIELDS = ("T", "YCO2", "YH2", "YCH4", "YH2O", "Qdot")
LABELS = ("D = 0", "D = 5 × 10⁻⁵ m²/s")
NZ, NR = 450, 20
DZ, DR = .002, .001

def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def extract(root, run, check, out):
    src = root / "04_coupled_reactive_300Lh" / run
    audit = root / "05_conservation_300Lh" / run / check
    sys.path.insert(0, str(src))
    import foam_io as io
    coupled = read_csv(src / "coupled_summary.csv")
    balance = read_csv(audit / "conservation_summary.csv")
    for rows in (coupled, balance):
        if set(r["case"] for r in rows) != set(CASES) or any(r["status"] != "PASS" for r in rows):
            raise ValueError("Both input cases must have passed verification.")
    out.mkdir(parents=True, exist_ok=False)
    shutil.copy2(src / "coupled_summary.csv", out)
    shutil.copy2(audit / "conservation_summary.csv", out)
    for name in CASES:
        case = audit / name
        vol, z, _ = io.geometry(src / name)  # unchanged original geometry with phi
        v = {field: io.values(io.read(case / "25" / field), "internalField", len(vol)) for field in FIELDS}
        cells = [[] for _ in range(NZ)]
        for i, zz in enumerate(z):
            k = int(round(zz / DZ - .5))
            if not (0 <= k < NZ and abs(zz - (k + .5)*DZ) < 1e-8):
                raise ValueError("Unexpected axial cell centers")
            cells[k].append(i)
        profiles, maps = [], []
        for k, ids in enumerate(cells):
            # Uniform radial wedge: cell area increases strictly with radial index.
            ids.sort(key=lambda i: vol[i])
            if len(ids) != NR or not all(math.isclose(vol[i]/vol[ids[0]], 2*j+1, rel_tol=1e-5) for j,i in enumerate(ids)):
                raise ValueError("Unexpected radial grading; refusing to build map.")
            total = sum(vol[i] for i in ids)
            rec = {"z_m": (k+.5)*DZ}
            for field in FIELDS:
                rec[field+"_volume_mean"] = sum(vol[i]*v[field][i] for i in ids)/total
            rec["T_max_K"] = max(v["T"][i] for i in ids)
            rec["T_inner_cell_K"], rec["T_outer_cell_K"] = v["T"][ids[0]], v["T"][ids[-1]]
            profiles.append(rec)
            for j,i in enumerate(ids):
                maps.append({"z_m":z[i], "radial_cell":j+1, "nominal_r_mid_m":(j+.5)*DR,
                             **{f:v[f][i] for f in FIELDS}})
        expected = next(r for r in coupled if r["case"] == name)
        if abs(max(v["T"])-float(expected["T_peak_K"])) > 1e-5:
            raise ValueError("Peak temperature does not match verified summary")
        path = out / name
        path.mkdir()
        write_csv(path / "axial_profiles.csv", profiles)
        write_csv(path / "cell_fields.csv", maps)
        for f in ("axial_conservation.csv", "species_balance.csv"):
            shutil.copy2(case / f, path)
        print(f"{name}: 9000 cells, 450 axial layers exported; peak T = {max(v['T']):.6f} K")
    (out / "README.txt").write_text(
        "Phase 5.6 | 300 L/h | OpenFOAM time 25 | 20 x 450 straight 5-degree wedge\n"
        "T, YCO2 and Qdot: directly solved/stored Phase 5.4 fields.\n"
        "YH2, YCH4 and YH2O: reconstructed stoichiometrically assuming common diffusivity.\n"
        "Axial cell profiles are volume-weighted over each layer, not flux-weighted.\n"
        "Conversion curve is based on net CO2 flux (convection plus diffusion) at axial planes.\n"
        "Maps show unsmoothed cells versus nominal radial grid coordinate at exaggerated aspect ratio.\n"
        "All heat powers and mass flow rates are for the 5-degree computational wedge.\n"
        "This is numerical verification/post-processing, not experimental validation.\n",
        encoding="utf-8")
    print("Data exported to:", out)

def render(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.grid":True,"grid.alpha":.18,"figure.dpi":125,"savefig.dpi":300})
    colors = ("#276B9B", "#D47733")
    prof = [read_csv(out / n / "axial_profiles.csv") for n in CASES]
    axial = [read_csv(out / n / "axial_conservation.csv") for n in CASES]
    cells = [read_csv(out / n / "cell_fields.csv") for n in CASES]
    balance = read_csv(out / "conservation_summary.csv")
    bal = {r["case"]:r for r in balance}
    def col(rows, key): return np.array([float(r[key]) for r in rows])
    def save(fig, filename):
        fig.savefig(out / filename, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print("Saved:", filename)
    fig, ax = plt.subplots(2, 1, figsize=(9,7), sharex=True, layout="constrained")
    for i, p in enumerate(prof):
        z=col(p,"z_m")
        ax[0].plot(z,col(p,"T_volume_mean"),color=colors[i],label=LABELS[i])
        ax[0].plot(z,col(p,"T_max_K"),color=colors[i],ls="--",alpha=.85)
        flux=col(axial[i],"CO2_net_kg_s")
        ax[1].plot(col(axial[i],"z_m"),100*(1-flux/flux[0]),color=colors[i],label=LABELS[i])
    ax[0].set_ylabel("Temperature (K)")
    ax[0].set_title("Axial temperature (solid: layer mean; dashed: layer maximum)")
    ax[0].legend()
    ax[1].set(xlabel="Axial position z (m)",ylabel="Net CO₂ conversion (%)",ylim=(-2,102),xlim=(0,.9))
    ax[1].legend()
    fig.suptitle("Coupled methanation · 300 L/h")
    save(fig,"temperature_conversion.png")
    fig, ax = plt.subplots(2,2,figsize=(10,7),sharex=True,layout="constrained")
    for axis, sp in zip(ax.flat,("CO2","H2","CH4","H2O")):
        for i,p in enumerate(prof):
            axis.plot(col(p,"z_m"),col(p,"Y"+sp+"_volume_mean"),color=colors[i],label=LABELS[i])
        axis.set_title(sp + (" (solved)" if sp=="CO2" else " (reconstructed)"))
        axis.set(xlabel="z (m)",ylabel="Mean mass fraction",xlim=(0,.9))
    ax[0,0].legend()
    fig.suptitle("Species profiles · 300 L/h · volume-weighted layer means")
    save(fig,"species_profiles.png")
    for field, unit, cmap, filename in (
        ("T","Temperature (K)","inferno","temperature_fields.png"),
        ("Qdot","Heat source (kW/m³ bed)","magma","heat_release_fields.png")):
        values=[col(rows,field).reshape(NZ,NR).T/(1000 if field=="Qdot" else 1) for rows in cells]
        lo=min(v.min() for v in values); hi=max(v.max() for v in values)
        fig, ax=plt.subplots(2,1,figsize=(10,5.4),sharex=True,layout="constrained")
        for i,axis in enumerate(ax):
            im=axis.pcolormesh(np.linspace(0,.9,NZ+1),np.linspace(0,20,NR+1),values[i],cmap=cmap,vmin=lo,vmax=hi,shading="flat")
            axis.set_title(LABELS[i],loc="left")
            axis.set_ylabel("Nominal r (mm)")
            axis.grid(False)
        ax[-1].set_xlabel("Axial position z (m)")
        fig.colorbar(im,ax=ax,label=unit)
        fig.suptitle(unit+" · 300 L/h · radial aspect exaggerated")
        save(fig,filename)
    fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    for i,a in enumerate(axial):
        z=col(a,"z_m")
        ax[0].plot(z,col(a,"Q_cumulative_W"),color=colors[i],label=LABELS[i]+" generation")
        ax[0].plot(z,col(a,"Qwall_cumulative_W"),color=colors[i],ls="--",label=LABELS[i]+" wall")
    ax[0].set(xlabel="z (m)",ylabel="Cumulative heat (W)",title="Axial heat accumulation")
    ax[0].legend(fontsize=8)
    keys=("Q_generation_W","Q_wall_W","Q_inlet_loss_W","Q_out_W")
    x=np.arange(len(keys))
    for i,n in enumerate(CASES):
        ax[1].bar(x+(i-.5)*.34,[float(bal[n][k]) for k in keys],.34,color=colors[i],label=LABELS[i])
    ax[1].set_xticks(x,["Generated","Wall loss","Inlet loss","Outlet"],rotation=18)
    ax[1].set(ylabel="Heat (W)",title="Integrated energy budget")
    ax[1].legend(fontsize=8)
    fig.suptitle("Thermal energy balance · all powers for 5° wedge")
    save(fig,"heat_balance.png")
    print("POST-PROCESSING COMPLETED")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase5",type=Path,default=ROOT)
    p.add_argument("--run",default="run_001")
    p.add_argument("--check",default="check_001")
    p.add_argument("--output",type=Path)
    p.add_argument("--plot-only",type=Path)
    args=p.parse_args()
    if args.plot_only:
        render(args.plot_only)
        return
    root=args.phase5.expanduser().resolve()
    out=args.output or root/"06_reactive_postprocessing_300Lh"/args.run/args.check
    extract(root,args.run,args.check,out)
    try:
        render(out)
    except ImportError:
        print("Data complete. Matplotlib/NumPy not available: run --plot-only on this data directory in the Windows venv.")

if __name__=="__main__":
    main()
