"""Extra matching probes through time 112 only. No outcome reader."""
from base import *
from features import measure
from scipy.spatial import cKDTree
from collections import OrderedDict
CAL=OrderedDict(gap=.15,point_gap=.18,axial=.25,lateral=.25,curvature=.006,radius=.12,speed=.010,closing=.010,logJ=.02,logsv=.012)
def pair(a,b):
    diff={k:float(b[k])-float(a[k]) for k in CAL}
    d=np.abs(np.array(list(diff.values()))/np.array(list(CAL.values())))
    return dict(geo=int(max(d[:6])<=1),velocity=int(max(d[:8])<=1),core=int(max(d)<=1),
                geomax=max(d[:6]),velmax=max(d[:8]),coremax=max(d),rms=np.sqrt(np.mean(d[:8]**2)),**diff)
def fixed(i):
    return design()[2*i]
def modified(i,n,v):
    r=fixed(i).copy();r['case']=n
    r['axial']=v[0];r['radius']+=v[1];r['lateral']+=v[2]
    r['X']+=v[3];r['XZ']+=v[4]
    return r
def snap(n,t):
    return next(z for z in read(R/(n+'_obs.csv')) if int(z['t'])==t)
def probe(i,n,v):
    p=R/(n+'_probe.csv')
    if p.exists():return read(p)
    r=modified(i,n,v)
    d=W/n;d.mkdir(exist_ok=True)
    launch(r,d,0,0,H)
    a=np.deg2rad(r['pulse_angle'])
    pulse(d/'state.bin',d,H,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,1)
    launch(r,d,-1,112,H)
    vals=[]
    for t in range(92,113,4):
        state=d/f'at{t}.bin'
        try:o,q=measure(state,H)
        except (ValueError,AssertionError):break
        vals.append(dict(case=n,t=t,source=sha(state),**dict(zip(['ax0','rad0','lat0','X0','XZ0'],v)),**o))
    write(p,vals);release(n)
    return read(p)
def best(i,n,obs):
    rows=[]
    for a in [92,96,100,104]:
        for b in obs:
            if int(b['t'])-a<8:continue
            m=pair(snap(fixed(i)['case'],a),b)
            rows.append(dict(index=i,case=n,ta=a,tb=int(b['t']),**m))
    return rows
def key(r):
    return (-int(r['geo']),-int(r['velocity']),-int(r['core']),float(r['rms']))
def show(i,j,v):
    n=f'M{i+1}{j:02d}'
    obs=probe(i,n,v)
    z=sorted(best(i,n,obs),key=key)
    if z:
        a=z[0];print(n,v,a['ta'],a['tb'],*(round(a[w],3) for w in ('geomax','velmax','coremax','rms')),flush=True)
    return obs,z
first=[9.8,-.12,.28,0.,0.]
steps=[.20,.12,.16,.18,.18]
if __name__=='__main__':
    for i in [0,1,2,3]:
        show(i,0,first)
    for j in range(5):
        v=first.copy();v[j]+=steps[j]
        show(0,j+1,v)
