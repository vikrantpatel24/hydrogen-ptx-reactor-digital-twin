#!/usr/bin/env python3
"""Independent steady finite-volume reference for the 300 L/h wedge.
Usage: python reference_fv.py PATH_TO_PHASE4_REFERENCE_INPUT --out CHECK_DIR
Optional reference regeneration only. Requires NumPy and SciPy.
"""
import argparse
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve, factorized

RHO=0.08850659
CP=8380.0
TB=445.15
KTH=0.27
H=1/(1/170.+1/2503.)
WCO2=0.044009
YIN=0.03*WCO2/(0.03*WCO2+0.97*0.002016)
R=8.31446
HEAT=165000.
SCALE=HEAT/(WCO2*CP)
BULK=650.


def split_source(y,theta):
    # Derive [CO2,H2,CH4,H2O] from 1 mol fresh feed, local P and local T.
    T=TB+theta
    if np.min(T)<423.15 or np.max(T)>873.15:
        raise ValueError("Outside equilibrium correlation range")
    extent=0.03*(1-np.clip(y,0,YIN)/YIN)
    ctot=1.e5/(R*T)
    multiplier=ctot/(1-2*extent)
    co2_per_y=multiplier*0.03/YIN
    hydrogen=(0.97-4*extent)*multiplier
    k=6.76e5*np.exp(-83900/(R*T))
    kc=np.exp(123.2-19.353*np.log(T-273.15))/ctot**2
    eq=4*(extent*multiplier)**3/(kc*hydrogen**4)
    coeff=BULK*WCO2/RHO*k*hydrogen**0.2/np.maximum(co2_per_y*y,1.e-6)**0.7
    return coeff*co2_per_y,coeff*eq


def assemble(faces,N,D,thermal):
    entries=[]
    b=np.zeros(N)
    for f in faces:
        i=int(f['owner']);j=int(f['neighbour'])
        area=float(f['area']);dist=float(f['distance']);p=float(f['phi'])
        g=D*area/dist
        if j>=0:
            up=max(0,p)+g
            down=min(0,p)-g
            entries.extend(((i,i,up),(i,j,down),(j,i,-up),(j,j,-down)))
        elif f['patch']=='inlet':
            entries.append((i,i,g))
            if not thermal:
                b[i]+=(g-p)*YIN
        elif f['patch']=='outlet':
            entries.append((i,i,p))
        elif f['patch']=='reactorWall' and thermal:
            assert abs(p)<1.e-18
            entries.append((i,i,area/(1/H+dist/KTH)/(RHO*CP)))
        else:
            assert abs(p)<1.e-18
    i,j,v=zip(*entries)
    return coo_matrix((v,(i,j)),shape=(N,N)).tocsr(),b


def solve(folder,D,save,initial=None,steps=350,dt=0.1,verbose=False):
    cells=np.genfromtxt(folder/"cells.csv",delimiter=",",names=True)
    with (folder/"faces.csv").open(newline="") as stream:
        faces=list(csv.DictReader(stream))
    V=cells["volume"]
    N=len(V)
    assert N==9000 and np.array_equal(cells["cell_id"],np.arange(N))
    A,b=assemble(faces,N,D,False)
    B,_=assemble(faces,N,KTH/(RHO*CP),True)
    y=np.full(N,YIN) if initial is None else initial.copy()
    theta=np.zeros(N)
    inv=factorized((B+diags(V/dt)).tocsc())
    # Damped segregated iterations to the steady root. Check both nonlinear
    # residuals against the fully re-evaluated *unlagged* source at the end.
    history=[]
    for it in range(1,steps+1):
        a,c=split_source(y,theta)
        next_y=spsolve(A+diags(V*(a+1/dt)),b+V*(c+y/dt))
        removal=a*next_y-c
        next_theta=inv(V*(theta/dt+SCALE*removal))
        dy=np.max(abs(next_y-y))
        dT=np.max(abs(next_theta-theta))
        theta=next_theta
        y=next_y
        if it%50==0:
            history.append((it,dy,dT,theta.max(),y.min()))
            if verbose: print(history[-1],flush=True)
        if it>=60 and dy<1e-13 and dT<1e-11: break
    a,c=split_source(y,theta)
    source=a*y-c
    q=RHO*CP*SCALE*source
    heat=V@q
    residual_Y=np.linalg.norm(A@y-b+V*source,1)*RHO/(heat*WCO2/HEAT)
    residual_T=np.linalg.norm(B@theta-SCALE*V*source,1)*(RHO*CP)/heat
    if max(residual_Y,residual_T)>1.e-7 or y.min() < -1e-10 or y.max()>YIN+1e-10:
        raise RuntimeError(f"Check residuals {residual_Y} {residual_T}")
    inlet=exit_flux=loss_in=loss_wall=loss_out=flow_out=0.
    for f in faces:
        i=int(f["owner"]); p=float(f["phi"]);area=float(f["area"]);dist=float(f["distance"])
        if f['patch']=='inlet':
            inlet+=RHO*(-p*YIN + D*area/dist*(YIN-y[i]))
            loss_in+=KTH*area*theta[i]/dist
        elif f['patch']=='outlet':
            exit_flux+=RHO*p*y[i]
            flow_out+=p
            loss_out+=p*theta[i]*RHO*CP
        elif f['patch']=='reactorWall':
            loss_wall+=area*theta[i]/(1/H+dist/KTH)
    peak=np.argmax(theta)
    summary=dict(D=D,conversion_pct=100*(1-exit_flux/inlet),Tmax_K=TB+theta[peak],
        peak_z_m=cells['z'][peak],peak_x_m=cells['x'][peak],Tbed_K=TB+V@theta/sum(V),
        Tout_K=TB+loss_out/(RHO*CP*flow_out),Qgen_W=heat,Qwall_W=loss_wall,
        Qinlet_loss_W=loss_in,Qout_W=loss_out,CO2_error_pct=100*abs(inlet-exit_flux-heat*WCO2/HEAT)/inlet,
        energy_error_pct=100*abs(loss_wall+loss_out+loss_in-heat)/abs(heat),
        species_relative_L1=residual_Y,heat_relative_L1=residual_T)
    print(summary,flush=True)
    save.mkdir(parents=True,exist_ok=True)
    name="no_diffusion" if not D else "diffusion_5e-5"
    np.savetxt(save/(name+".csv"),np.column_stack((cells["cell_id"],cells["x"],cells["z"],y,theta+TB,q)),
          header="cell_id,x_m,z_m,YCO2,T_K,Qdot_W_m3",delimiter=",",fmt=["%d"]+["%.13g"]*5,comments="")
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--out",type=Path,default=Path("reference_recomputed"))
    opts=parser.parse_args()
    rows=[solve(opts.input,D,opts.out,verbose=True) for D in (0.,5e-5)]
    with (opts.out/"summary.csv").open("w",newline="") as stream:
        out=csv.DictWriter(stream,fieldnames=rows[0].keys());out.writeheader();out.writerows(rows)
