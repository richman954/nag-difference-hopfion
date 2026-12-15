"""Descriptive checks decided after seeing the primary locations. No fitted rules."""
import csv
from pathlib import Path
import sys
from itertools import combinations
import numpy as np
from evaluate import gap, read, save

def main(folder):
    locked={x['case']:x for x in read(folder/'locked.csv')}
    snap={x['case']:x for x in read(folder/'snapshot.csv')}
    forecasts={}
    for b,r in locked.items():
        forecasts[b]=read(folder/(b+'140.csv'))[0]
    rows=[]
    for a,b in combinations(locked,2):
        A,B=locked[a],locked[b]
        if a[0]==b[0]:category='same geometry'
        elif a[1]==b[1] and abs(float(A['forecast_gap'])-float(B['forecast_gap']))<=.25:
            category='gap caliper'
        else:continue
        def delta(key,src=locked):return abs(float(src[a][key])-float(src[b][key]))
        with np.load(folder/'raw'/(a+'_early.npz')) as u,np.load(folder/'raw'/(b+'_early.npz')) as v:
            distance=np.linalg.norm(u['xyz']-v['xyz'],axis=-1)
            z=np.log(u['J'])-np.log(v['J'])
            velocity=np.linalg.norm([delta(k,snap) for k in ['ux','uy','uz']])
            shift=gap(forecasts[a]['peak'],forecasts[b]['peak']) if forecasts[a]['peak'] and forecasts[b]['peak'] else ''
            rows.append(dict(kind=category,first=a,second=b,predicted_gap_delta=delta('forecast_gap'),
                start_energy_delta=delta('energy0',forecasts),start_xyz_max=distance[0].max(),
                start_logJ_max=abs(z[0]).max(),cutoff_xyz_rms=(np.mean(distance[-1]**2))**.5,
                cutoff_logJ_rms=(np.mean(z[-1]**2))**.5,instant_velocity_delta=velocity,
                variation_delta=delta('total_variation'),signed_delta=delta('signed'),late_shift=shift))
    save(folder/'pair_diagnostics.csv',rows)
    controls=[]
    for b,r in locked.items():
        a=forecasts[b]['peak']
        if not a:continue
        for name,pred in [('fixed 225',225),('earlier angle lookup',180 if float(r['angle'])<=-61 else 223)]:
            controls.append(dict(case=b,rule=name,predicted=pred,observed=a,error=gap(a,pred),hit=int(gap(a,pred)<=15)))
    save(folder/'posthoc.csv',controls)

if __name__=='__main__':main(Path(sys.argv[1]))
