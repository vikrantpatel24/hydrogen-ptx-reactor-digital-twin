#!/usr/bin/env python3
"""Phase 6.4a: operating-flow screening, independent Python finite volumes.

Reuse the Phase 6.3 model and frozen conservative 300 L/h flux. For screening
only, multiply every face flux by nominal reference-flow ratio. This does not
solve momentum again or model composition-dependent density. 150 and 300 L/h
are prior experimental benchmark points; other flows are exploratory.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
import run_phase6_3 as model

FLOWS=(150,225,300,375,450)
DIFF=(0.,5e-5)
BENCHMARK={150:100.,300:90.}
CFD_BASE={0.:(99.63515216,456.2897015),5e-5:(100.,456.337014)}

def write(path,rows):
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def plot(out,rows,profiles):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors=['#356f9f','#ba7133']
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for axis,key,label in zip(ax.ravel(),('CO2_conversion_pct','T_peak_K','hotspot_z_m','Q_wall_loss_W'),
                              ('CO₂ conversion (%)','Peak cell temperature (K)','Hotspot position (m)','Wall heat transfer (W, 5° wedge)')):
        for D,color in zip(DIFF,colors):
            rr=sorted([r for r in rows if r['D_m2_s']==D and r['status']=='PASS'],key=lambda r:r['flow_reference_Lh'])
            axis.plot([r['flow_reference_Lh'] for r in rr],[r[key] for r in rr],'-o',color=color,label='D = 0' if D==0 else 'D = 5 × 10⁻⁵ m²/s')
        axis.set(xlabel='Reference flow rate (L/h)',ylabel=label,xticks=FLOWS);axis.grid(alpha=.22)
    ax[0,0].scatter(list(BENCHMARK),list(BENCHMARK.values()),marker='x',s=75,color='black',label='Earlier reported experiment',zorder=4)
    ax[0,0].legend(fontsize=9);ax[0,1].legend(fontsize=9)
    fig.suptitle('Operating-flow screening · fixed transport properties and kinetic law')
    fig.savefig(out/'operating_flow_summary.png',dpi=300,bbox_inches='tight');plt.close(fig)

    fig,ax=plt.subplots(2,2,figsize=(11,7),layout='constrained')
    palette=plt.get_cmap('viridis')(np.linspace(.12,.85,len(FLOWS)))
    for i,D in enumerate(DIFF):
        for flow,c in zip(FLOWS,palette):
            p=profiles.get((flow,D))
            if p is None:continue
            ax[0,i].plot(p[:,0],p[:,1],color=c,label=f'{flow} L/h')
            ax[1,i].plot(p[:,0],p[:,2],color=c)
        ax[0,i].set_title('D = 0' if D==0 else 'D = 5 × 10⁻⁵ m²/s')
        ax[0,i].set_ylabel('Layer mean temperature (K)');ax[1,i].set_ylabel('Layer mean CO₂ mass fraction')
        for axis in ax[:,i]:axis.set(xlabel='Axial position (m)',xlim=(0,.9));axis.grid(alpha=.22)
        ax[0,i].legend(fontsize=8)
    fig.suptitle('Axial profiles · scaled conservative flux, not new momentum solutions')
    fig.savefig(out/'operating_flow_profiles.png',dpi=300,bbox_inches='tight');plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path('results/phase4/reference_input'))
    parser.add_argument('--out',type=Path,default=Path('results/phase6/operating_flow'))
    parser.add_argument('--no-plots',action='store_true')
    args=parser.parse_args()
    mesh=model.Mesh(args.input)
    p0=mesh.p.copy()
    flow0=-float(p0[mesh.inlet].sum())
    # Nominal 300 L/h at reference conditions, expanded to 445.15 K at 1 bar,
    # times faceted 5° wedge/full circular area ratio. Sanity check only.
    expected=(300/3.6e6)*(445.15/293.15)*math.sin(math.radians(5))/(2*math.pi)
    if abs(flow0/expected-1)>.01:raise ValueError('300 L/h reference flux differs from expected flow convention')
    args.out.mkdir(parents=True,exist_ok=False);(args.out/'profiles').mkdir()
    rows=[];profiles={}
    # Recheck both 300 L/h baselines before attempting any new flow.
    for flow in (300,150,225,375,450):
        mesh.p=p0*(flow/300.)
        actual_in=-float(mesh.p[mesh.inlet].sum());actual_out=float(mesh.p[mesh.outlet].sum())
        if abs(actual_out/actual_in-1)>1e-6:raise ValueError('Scaled flux not conservative')
        for D in DIFF:
            name=f'flow_{flow}Lh_'+('no_diffusion' if D==0 else 'diffusion_5e-5')
            p=model.Parameters(name,'reference_flow',flow/300.,D)
            row,profile=model.solve(mesh,p)
            # Retain exact outlet mass fraction even if conversion rounds to 100%.
            row=dict(flow_reference_Lh=flow,flux_multiplier=flow/300.,wedge_vol_flow_m3_s=actual_in,
                     nominal_empty_bed_space_time_s=float(mesh.V.sum())/actual_in,
                     wedge_CH4_net_generation_kg_s=row['Q_generation_W']*.016043/model.HEAT,
                     flow_balance_error_pct=100*abs(actual_out/actual_in-1),
                     reported_experimental_conversion_pct=BENCHMARK.get(flow,''),
                     conversion_minus_reported_experiment_pp=row['CO2_conversion_pct']-BENCHMARK[flow] if flow in BENCHMARK else '',
                     **row)
            rows.append(row)
            np.savetxt(args.out/'profiles'/f'{name}.csv',profile,delimiter=',',header='z_m,T_section_K,YCO2_section,Qdot_section_W_m3',comments='',fmt='%.12g')
            if row['status']=='PASS':profiles[(flow,D)]=profile
            write(args.out/'operating_flow_summary.csv',rows)
            print(f"{flow:3d} L/h D={D:g} X={row['CO2_conversion_pct']:.8f}% Yout={row['CO2_out_flux_weighted']:.5g} Tmax={row['T_peak_K']:.5f}K z={row['hotspot_z_m']:.4f}m Qwall={row['Q_wall_loss_W']:.7f}W {row['status']}",flush=True)
            if flow==300:
                x,t=CFD_BASE[D]
                if row['status']!='PASS' or abs(row['CO2_conversion_pct']-x)>.02 or abs(row['T_peak_K']-t)>.02:raise ValueError('300 L/h baseline no longer matches OpenFOAM')
    rows.sort(key=lambda r:(r['flow_reference_Lh'],r['D_m2_s']))
    write(args.out/'operating_flow_summary.csv',rows)
    if not args.no_plots:plot(args.out,rows,profiles)
    (args.out/'README.txt').write_text('''Phase 6.4a: exploratory steady operating-flow screening.
Fluxes are scaled from the 300 L/h conservative frozen-flow baseline, not obtained
from new momentum solutions. Same kinetic law, common species diffusivity,
constant density and heat capacity, same wall condition and geometry. No tuning.
Flow labels refer to the prior reference-flow convention (293.15 K, 1 bar).
All integrated powers and methane generation rates refer to the 5-degree wedge.
Empty-bed space time = geometric wedge volume / frozen volumetric inlet flux;
this is not a pore-gas residence time or physical transient result.
Earlier reported experimental conversions (150: 100%, 300: 90%) are rounded
benchmark values from project documentation, not new experimental measurements.
PASS = numerical conservation, convergence and bounds only.
''',encoding='utf-8')
    print('OPERATING FLOW SCREENING COMPLETED:',args.out)
    print('PASS is numerical only. Scaled fluxes are not new CFD momentum solutions.')
    return 0 if all(r['status']=='PASS' for r in rows) else 1

if __name__=='__main__':
    raise SystemExit(main())
