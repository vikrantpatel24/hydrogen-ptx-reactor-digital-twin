#!/usr/bin/env python3
"""Phase 5.5: species, elemental and energy budgets on the Phase 5.4 fields.

Uses the verified 300 L/h wedge and the exact Phase 5.4 run's foam_io.py/run.py.
Python standard library only. Reconstructs species via the single-reaction
closure; this does not represent four independently solved transport equations.
Writes a separate copy of the final OpenFOAM case for ParaView.
"""
import argparse
import csv
import importlib.util
import math
from pathlib import Path
import re
import shutil
import sys

ROOT=Path.home()/"OpenFOAM"/"hydrogen-ptx-reactor"/"phase5"
M=(.044009,.002016,.016043,.018015)
SPECIES=("CO2","H2","CH4","H2O")
NU=(-1.,-4.,1.,2.)
ELEMENTS={"C":(1,0,1,0),"H":(0,2,4,2),"O":(2,0,0,1)}
RHO,CP,K,HEAT=.08850659,8380.,.27,165000.
T0=445.15
H=1/(1/170.+1/2503.)
W=sum(x*m for x,m in zip((.03,.97,0.,0.),M))
FEED=(.03*M[0]/W,.97*M[1]/W,0.,0.)
NZ,NR,DZ=450,20,.002


def reconstruct(y):
    extent=(FEED[0]-y)/M[0]
    return (y,FEED[1]-4*M[1]*extent,M[2]*extent,2*M[3]*extent)


def axial_flux(case,io,layers,vol,ends,y,feed,diffusivity):
    """Signed convective and diffusive fluxes, toward increasing z.
    Multiply by rho for species mass; rho*cp for temperature excess."""
    mesh=case/"constant/polyMesh"
    owner=list(map(int,io.mesh_list(mesh/"owner")[1].split()))
    neigh=list(map(int,io.mesh_list(mesh/"neighbour")[1].split()))
    phi=io.values(io.read(case/"0/phi"),"internalField",len(neigh))
    conv=[0.]*(NZ+1)
    diff=[0.]*(NZ+1)
    count=[0]*(NZ+1)
    for i,p in ends["inlet"]:
        conv[0]+=p*feed
        diff[0]+=diffusivity*vol[i]/DZ*(feed-y[i])/(DZ/2)
        count[0]+=1
    for i,p in ends["outlet"]:
        conv[-1]+=p*y[i]
        count[-1]+=1
    for i,j,p in zip(owner,neigh,phi):
        if layers[i]==layers[j]:
            continue
        if layers[i]>layers[j]:
            i,j,p=j,i,-p
        k=layers[j]
        io.require(k-layers[i]==1 and math.isclose(vol[i],vol[j],rel_tol=1e-6),
                   "Unexpected mesh connectivity")
        conv[k]+=p*(y[i] if p>=0 else y[j])
        diff[k]+=diffusivity*vol[i]/DZ*(y[i]-y[j])/DZ
        count[k]+=1
    io.require(all(x==NR for x in count),"Expected 20 faces per axial plane")
    return conv,diff


def cumul(arr):
    out=[0.]
    for v in arr:
        out.append(out[-1]+v)
    return out


def process(case,D,dest,io,solver):
    vol,z,ends=io.geometry(case)
    n=len(vol)
    fields={f:io.read(case/"25"/f) for f in ("YCO2","T","Qdot")}
    y,T,q=(io.values(fields[f],"internalField",n) for f in ("YCO2","T","Qdot"))
    L=[int(zz/DZ) for zz in z]
    io.require(all(0<=i<NZ and abs((i+.5)*DZ-zz)<1e-8 for i,zz in zip(L,z)),
               "Unexpected axial layers")
    species=list(zip(*(reconstruct(v) for v in y)))
    sum_error=max(abs(sum(v)-1) for v in zip(*species))
    minY=min(min(a) for a in species)
    maxY=max(max(a) for a in species)
    io.require(minY>=-1e-9 and maxY<=1+1e-9,"Species closure outside physical bounds")
    flux=[]
    for a,b in zip(species,FEED):
        c,d=axial_flux(case,io,L,vol,ends,a,b,D)
        flux.append([RHO*(x+j) for x,j in zip(c,d)])
    # Integrated rates from the cell Qdot saved by the coupled solver.
    q_recalc=[solver.compute_heat(a,b) for a,b in zip(y,T)]
    layer_heat=[0.]*NZ
    layer_wall=[0.]*NZ
    for v,p,k in zip(vol,q,L):
        layer_heat[k]+=v*p
    Q=cumul(layer_heat)
    Rmol=[v/HEAT for v in Q]
    io.require(Q[-1]>0,"Expected net exothermic source")
    for (i,A),tw in zip(ends["wall"],io.values(io.patch(fields["T"],"reactorWall"),"value",NZ)):
        layer_wall[L[i]]+=H*A*(tw-T0)
    wall=cumul(layer_wall)
    sensible,conduction=axial_flux(case,io,L,vol,ends,[v-T0 for v in T],0.,K/(RHO*CP))
    eflow=[RHO*CP*(a+b) for a,b in zip(sensible,conduction)]
    sp_errors=[]
    for i in range(4):
        # Normalize by stoichiometric throughput; product feed may be zero.
        denom=max(abs(flux[i][0]),abs(NU[i]*M[i]*Rmol[-1]),1e-30)
        err=max(abs(flux[i][k]-flux[i][0]-NU[i]*M[i]*Rmol[k]) for k in range(NZ+1))
        sp_errors.append(100*err/denom)
    total=[sum(f[k] for f in flux) for k in range(NZ+1)]
    masserr=100*max(abs(v-total[0]) for v in total)/total[0]
    atom={}
    atomerr={}
    for e,counts in ELEMENTS.items():
        atom[e]=[sum(counts[i]*flux[i][k]/M[i] for i in range(4)) for k in range(NZ+1)]
        atomerr[e]=100*max(abs(v-atom[e][0]) for v in atom[e])/abs(atom[e][0])
    energy_res=[eflow[k]-eflow[0]+wall[k]-Q[k] for k in range(NZ+1)]
    energy_err=100*max(abs(v) for v in energy_res)/Q[-1]
    kinetics_err=100*math.fsum(abs(a-b)*v for a,b,v in zip(q,q_recalc,vol))/Q[-1]
    row=dict(case=case.name,D_m2_s=D,CO2_conversion_pct=100*(1-flux[0][-1]/flux[0][0]),
             outlet_CO2_mass_fraction=sum(f*y[i] for i,f in ends["outlet"])/sum(f for i,f in ends["outlet"]),
             max_sum_Y_error=sum_error,min_Y=minY,max_Y=maxY,
             max_total_mass_error_pct=masserr,max_C_error_pct=atomerr["C"],
             max_H_error_pct=atomerr["H"],max_O_error_pct=atomerr["O"],
             max_CO2_balance_error_pct=sp_errors[0],max_H2_balance_error_pct=sp_errors[1],
             max_CH4_balance_error_pct=sp_errors[2],max_H2O_balance_error_pct=sp_errors[3],
             max_cumulative_energy_error_pct=energy_err,Qdot_kinetics_L1_pct=kinetics_err,
             Q_generation_W=Q[-1],Q_wall_W=wall[-1],Q_inlet_loss_W=-eflow[0],
             Q_out_W=eflow[-1],net_CH4_generation_kg_s=flux[2][-1]-flux[2][0])
    ok=(sum_error<1e-10 and max(masserr,*atomerr.values(),*sp_errors,energy_err,kinetics_err)<.1)
    row["status"]="PASS" if ok else "REVIEW"
    dest.mkdir()
    out=[]
    for k in range(NZ+1):
        a={"z_m":k*DZ}
        a.update({f"{s}_net_kg_s":flux[i][k] for i,s in enumerate(SPECIES)})
        a.update({f"{e}_mol_atoms_s":atom[e][k] for e in ELEMENTS})
        a.update(mass_kg_s=total[k],Q_cumulative_W=Q[k],Qwall_cumulative_W=wall[k],
                 cumulative_energy_residual_W=energy_res[k])
        out.append(a)
    io.write_csv(dest/"axial_conservation.csv",out)
    io.write_csv(dest/"species_balance.csv",[
        dict(species=s,molar_mass_kg_mol=M[i],inlet_net_kg_s=flux[i][0],
             outlet_net_kg_s=flux[i][-1],reaction_kg_s=NU[i]*M[i]*Rmol[-1],
             balance_error_max_pct=sp_errors[i]) for i,s in enumerate(SPECIES)])
    # Separate visualization case retains original CO2, temperature, Qdot and
    # adds reconstructed species at time 25 with the same patch types as CO2.
    shutil.copytree(case/"constant",dest/"constant")
    shutil.copytree(case/"system",dest/"system")
    (dest/"25").mkdir()
    for f in fields:
        shutil.copy2(case/"25"/f,dest/"25"/f)
    for i,name in enumerate(SPECIES[1:],start=1):
        field="Y"+name
        body=("dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n"
              +str(n)+"\n(\n"+"\n".join(format(v,".16g") for v in species[i])+"\n);\n"
              +"boundaryField\n{\n"
              +f"inlet {{ type fixedValue; value uniform {FEED[i]:.16g}; }}\n"
              +"outlet { type zeroGradient; }\nreactorWall { type zeroGradient; }\n"
              +"wedgeMinus { type wedge; }\nwedgePlus { type wedge; }\naxis { type empty; }\n}\n")
        io.foam_file(dest/"25"/field,"volScalarField",body)
        back=io.values(io.read(dest/"25"/field),"internalField",n)
        io.require(max(abs(a-b) for a,b in zip(back,species[i]))<1e-14,"Field export mismatch")
    (dest/"species_and_temperature.foam").touch()
    print("\n"+case.name)
    for k,v in row.items():
        print(f"{k:35s} {v:.11g}" if isinstance(v,float) else f"{k:35s} {v}")
    return row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase5",type=Path,default=ROOT)
    parser.add_argument("--run",default="run_001")
    args=parser.parse_args()
    base=args.phase5.expanduser().resolve()
    if not re.fullmatch(r"run_\d+",args.run): raise ValueError("Expected run_NNN")
    src=base/"04_coupled_reactive_300Lh"/args.run
    sys.path.insert(0,str(src))
    import foam_io as io
    spec=importlib.util.spec_from_file_location("phase54_driver",src/"run.py")
    solver=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(solver)
    target=base/"05_conservation_300Lh"/args.run
    target.mkdir(parents=True,exist_ok=True)
    dest=next(target/f"check_{i:03d}" for i in range(1,10000) if not (target/f"check_{i:03d}").exists())
    dest.mkdir()
    shutil.copy2(Path(__file__),dest/Path(__file__).name)
    rows=[process(src/name,D,dest/name,io,solver) for name,D in solver.CASES]
    io.write_csv(dest/"conservation_summary.csv",rows)
    print("\nSummary:",dest/"conservation_summary.csv")
    print("All fluxes and heat powers refer to the 5-degree wedge.")
    print("H2, CH4 and H2O fields are reconstructed from the common-diffusivity stoichiometric closure.")
    return 0 if all(row["status"]=="PASS" for row in rows) else 1


if __name__=="__main__":
    try: sys.exit(main())
    except (OSError,ValueError,RuntimeError,IndexError,StopIteration) as error:
        sys.exit(f"Phase 5.5 stopped: {error}")
