"""V2 and V6 exploratory geometry replay. Run in persist after continue_gp.py:
. ./env.sh
OMP_NUM_THREADS=3 python shape.py

Use new solver copies writing only selected times. No change to the time
advance. Check each output against the native-step trace, input checkpoint
hash and the gate. The angle between vector-area axes is unsigned. Distances
use the original simulation coordinates and reconstructed polygon vertices.
The centroid is an exact arclength-weighted polyline average. The contact
proxy is the midpoint of the nearest ring and line vertices. The centroid
and midpoint changes use absolute position relative to the pre-loss sample
without correcting for the background motion. They do not measure identity
or irreversible damage. Displacement, length and area are in dimensionless
units. Each row uses the native last pre-loss frame, first return or final
frame. The curves have ordered vertices. Close only the ring in plotting.
"""
from pathlib import Path
from shutil import copyfile
import numpy as np
from screen import W,H,P,R,topcheck as tc,launch,sp,sha,read,write
from forecast import verify

names2=['V2a0c','V2a0f','V2b0c','V2b0f']
names6=[n.replace('V2','V6') for n in names2]
requested=names2+names6
folder=W/'shape'
def times(n):
    q=read(R/(n+'_trace.csv'))
    ix=next(i for i,x in enumerate(q) if x['nloops']=='0')
    jx=next(j for j,x in enumerate(q) if j>ix and x['nloops']=='1')
    assert all(x['agree']=='1' for x in q) and ix>0
    return dict(pre=q[ix-1],returning=q[jx],final=q[-1])
def replay():
    verify()
    folder.mkdir(exist_ok=True)
    names=requested
    ticks=sorted(set(round(float(r['t'])*10) for n in names for r in times(n).values()))
    src=(P/'solver/gp.cpp').read_text()
    old='bool out= tick==0 || tick>=104*sub;'
    assert src.count(old)==1
    out='bool out= '+' || '.join(f'(tick*10=={v}*sub)' for v in ticks)+';'
    (folder/'gp.cpp').write_text(src.replace(old,out))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',folder/'gp.cpp','-o',folder/'gp'],check=True)
    launch.__globals__['W']=folder
    for n in names:
        path=folder/n
        path.mkdir(exist_ok=True)
        s=W/n/'at104.bin'
        assert sha(s)==next(x['source'] for x in read(R/'features.csv') if x['case']==n)
        r=next(c for c in read(R/'accepted.csv') if c['case']==n[:-1])
        par={k:float(v) for k,v in r.items() if k not in ['family','case']}
        checkpoint=path/'state.bin'
        copyfile(s,checkpoint)
        launch(par,path,104,220,H if n.endswith('c') else .625)
        checkpoint.unlink()
        print('Done',n,flush=True)

def geometry(n,row):
    h=H if n.endswith('c') else .625
    p=folder/n/f"{round(float(row['t'])*10):05d}.bin"
    check=tc.measure(p,h,full=True)
    assert all(str(v)==row[k] for k,v in check.items()),(n,p,check,row)
    z,s=tc._index(h)
    samples=tc._read(p,z)
    table=tc._lookup(z);table[samples['id']]=np.arange(len(samples))
    try:
        q,f=tc._faces(samples,z,s,table,True)
        lines,loops,bad=tc._trace(samples,h,z,s,q,f)
    finally:
        table[samples['id']]=-1
    assert not bad and len(loops)==len(lines)==1
    x,d=tc.clean(loops[0],True)
    dd=np.diff(d)
    center=np.average((x[1:]+x[:-1])/2,weights=dd,axis=0)
    area=np.cross(x[:-1]-center,x[1:]-center).sum(0)/2
    axis=area/np.linalg.norm(area)
    delta=x[:-1,None]-lines[0][None]
    dist=np.linalg.norm(delta,axis=2)
    i,j=np.unravel_index(dist.argmin(),dist.shape)
    at=(x[i]+lines[0][j])/2
    assert np.isclose(dist[i,j],check['gap']) and np.isclose(d[-1],check['length'])
    eq=np.array([np.interp(np.arange(256)/256*d[-1],d,u) for u in x.T]).T
    eq-=eq.mean(0)
    rg=np.mean(np.sum(eq**2,axis=1))**.5
    eq/=rg
    return dict(length=d[-1],rg=rg,area=np.linalg.norm(area),center=center,axis=axis,at=at,eq=eq,ring=loops[0],line=lines[0])
def shape_rms(a,b):
    """Remove translation and RMS radius. Optimize over traversal reversal,
    256 cyclic shifts and proper 3D rotations. Zero for identical polygons
    at matching sample origins. The result has no physical time direction.
    """
    best=np.inf
    for y in [b,b[::-1]]:
        for j in range(len(y)):
            x=np.roll(y,j,axis=0)
            u,_,vh=np.linalg.svd(x.T@a)
            rot=u@np.diag([1.,1.,np.linalg.det(u@vh)])@vh
            best=min(best,np.linalg.norm(x@rot-a)/len(y)**.5)
    return best
def audit(n,curves=None):
    rows=[]
    for k,r in times(n).items():
        g=geometry(n,r)
        if curves is not None:
            for component in ['ring','line']:
                pts=g[component]
                for i,(x,y,z) in enumerate(pts):
                    curves.append(dict(case=n,snapshot=k,component=component,i=i,x=x,y=y,z=z))
        if k=='pre':ref=g
        a=shape_rms(ref['eq'],g['eq'])
        if k=='pre':assert a<1.e-10
        d=dict(case=n,snapshot=k,t=r['t'],length=g['length'],fraction_before=g['length']/ref['length'],
            rms_radius=g['rg'],projected_vector_area=g['area'],vertex_gap=r['gap'],wall_margin=r['wall'],
            center_displacement=np.linalg.norm(g['center']-ref['center']),
            nearest_midpoint_displacement=np.linalg.norm(g['at']-ref['at']),
            acute_axis_deg=np.degrees(np.arccos(np.clip(abs(g['axis']@ref['axis']),0,1))),
            aligned_relative_rms=a)
        for m in ['center','axis','at']:
            d.update({m+'_'+c:v for c,v in zip('xyz',g[m])})
        rows.append(d)
    return rows
def summarize():
    rows=[];curves=[]
    for n in requested:
        rows.extend(audit(n,curves))
    if requested==names6:
        rows=read(R/'shape.csv')[:12]+rows
        curves=[v for v in read(R/'curves.csv') if v['case'].startswith('V2')]+curves
    write(R/'shape.csv',rows)
    write(R/'curves.csv',curves)
    for n in set(r['case'] for r in rows):
        for p in (folder/n).glob('*.bin'):p.unlink()
if __name__=='__main__':
    replay()
    summarize()
