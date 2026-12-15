"""Initializations and independent topology extraction for the clock / state study."""
from run import H,W,sha,read,write,energy,pulse,launch
import sys,subprocess as sp,numpy as np
from pathlib import Path
from outcomes import topcheck,ticks,endpoint
P=Path(__file__).resolve().parent
R=P/'raw';S=P/'results'
TPS=[96,104,112]; LEADS=[9.5,13.5]
def design():
    out=[]
    for i,(angle,s) in enumerate(zip([11,71,192,253],[9.11,9.02,9.17,9.04])):
        rng=np.random.default_rng([629414,i])
        rad=rng.uniform(7.94,8.06)
        params=dict(family='P'+str(i+1),theta=angle,x=-10.+rng.uniform(-.13,.13),radius=rad,lateral=rad+s,phi=rng.uniform(0,360),
            pulse_angle=angle+rng.uniform(-20,20),**dict(zip(['A','X','Y','Z','XZ'],rng.uniform(-.11,.11,5))))
        for ax,lbl in [(8.8,'a'),(9.8,'b')]:
            out.append(dict(case=params['family']+lbl,**params,axial=ax))
    return out
def compile_gp():
    W.mkdir(exist_ok=True,parents=True)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',P/'solver/gp.cpp','-o',W/'gp'],check=True)
def summary(q):
    v=endpoint(q,180)
    return dict(outcome=v['verdict'],time=v['t_first'] if v['verdict']=='first_gap' else '',first_contact=v['t_first'],
            gapmin=v['min_gap'],disagree=sum(1-int(r['agree']) for r in q),last_loops=int(q[-1]['nloops']))
def check(n,h,e,source=None,t0=0):
    d=W/n
    prefix=read(R/(source+'_trace.csv')) if source else []
    q=[prefix[i] if tick<=10*t0 else topcheck.measure(d/f'{tick:05d}.bin',h) for i,tick in enumerate(ticks)]
    v=summary(q)
    confirm=[1400,1800]
    if v['first_contact']!='':
        now=round(10*float(v['first_contact']))
        confirm.extend([now-2,now,now+10])
    for tick in confirm:
        if tick in ticks and tick>t0*10:assert topcheck.measure(d/f'{tick:05d}.bin',h,full=True)==q[ticks.index(tick)]
    stats=read(d/('late.csv' if source else 'diagnostics.csv'))
    drift=max(abs(float(j['energy'])-e) for j in stats if float(j['energy'])>0)
    write(R/(n+'_trace.csv'),q)
    return dict(case=n,**v,energy0=e,drift=drift)
def release(n,control=False):
    for f in (W/n).glob('*.bin'):
        if control and (f.name.startswith('at') or f.name.startswith('density')):continue
        f.unlink()
def free(r,fine):
    h=.625 if fine else H
    n=r['case']+('r' if fine else '')
    d=W/n;d.mkdir(exist_ok=True)
    if (R/(n+'_outcome.csv')).exists():return
    launch(r,d,0,0,h)
    E=float(read(d/'diagnostics.csv')[0]['energy'])
    a=np.deg2rad(r['pulse_angle'])
    amp=pulse(d/'state.bin',d,h,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,1)
    launch(r,d,-1,180,h)
    F=float(read(d/'diagnostics.csv')[0]['energy'])
    assert abs(F-E-6)<.0002
    v=check(n,h,F)
    write(R/(n+'_outcome.csv'),[dict(**v,work=F-E,amplitude=amp)])
    release(n,True)
    print(n,v['outcome'],v['time'],v['disagree'],flush=True)
if __name__=='__main__':
    compile_gp()
    write(R/'inputs.csv',design())
    for q in design():free(q,False)
    for q in design()[:2]:free(q,True)
