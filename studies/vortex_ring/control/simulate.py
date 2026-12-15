"""Unforced screening and common GP branch routines. All state arrays stay in RUN."""
from pathlib import Path
from run import H,W,sha,read,write,energy,pulse,launch
import os,sys,subprocess as sp, numpy as np
import outcomes
from outcomes import topcheck,ticks,classify
P=Path(__file__).resolve().parent
R=P/'raw'
S=P/'results'
TIMES=[80,88,96,104,112]
ANGLES=[12,72,104,159,193,251,287,342,67,194]
def compile_gp():
    W.mkdir(exist_ok=True,parents=True)
    src=(P.parent/'transport/model/gp.cpp').read_text()
    src=src.replace('resume<0 && tick%(8*sub)==0 && tick<48*sub','resume<0 && tick%(4*sub)==0 && tick>=72*sub && tick<=112*sub')
    assert 'tick>=72*sub' in src
    path=W/'ctrl.cpp';path.write_text(src)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',path,'-o',W/'gp'],check=True)
def design(i):
    rng=np.random.default_rng([524162,i]); a=ANGLES[i]
    return dict(parent=f'D{i}',theta=a,x=-10.+rng.uniform(-.20,.20),radius=rng.uniform(7.9,8.10),
        axial=rng.uniform(9.00,9.65),phi=rng.uniform(0,360),pulse_angle=a+rng.uniform(-22,22),
        **dict(zip(['A','X','Y','Z','XZ'],rng.uniform(-.11,.11,5))))
def endpoint(n,h,reference,parent=None,t0=0):
    d=W/n
    prefix=read(R/(parent+'_trace.csv')) if parent else []
    rows=[prefix[i] if t<=10*t0 else topcheck.measure(d/f'{t:05d}.bin',h) for i,t in enumerate(ticks)]
    verdict=classify(rows)
    write(R/(n+'_trace.csv'),rows)
    check=[1400,1800]
    if verdict['time']!='':
        tick=round(10*float(verdict['time']));check.extend([tick-2,tick,tick+10])
    for step in check:
        if step in ticks and step>10*t0:assert topcheck.measure(d/f'{step:05d}.bin',h,full=True)==rows[ticks.index(step)]
    energy_rows=read(d/('late.csv' if parent else 'diagnostics.csv'))
    drift=max(abs(float(x['energy'])-reference) for x in energy_rows if float(x['energy'])>0)
    e=dict(case=n,**verdict,final_loops=rows[-1]['nloops'],energy0=reference,max_drift=drift)
    write(R/(n+'_outcome.csv'),[e])
    return e
def free(r,n,h):
    d=W/n;d.mkdir(exist_ok=True)
    if (R/(n+'_outcome.csv')).exists():return read(R/(n+'_outcome.csv'))[0]
    launch(r,d,0,0,h)
    e=float(read(d/'diagnostics.csv')[0]['energy'])
    a=np.deg2rad(r['pulse_angle'])
    c=pulse(d/'state.bin',d,h,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,1)
    launch(r,d,-1,180,h)
    E=float(read(d/'diagnostics.csv')[0]['energy'])
    assert abs(E-e-6)<.0002
    write(R/(n+'_power.csv'),[dict(case=n,base=e,amplitude=c,work=E-e)])
    return endpoint(n,h,E)
def thin(n,keep=False):
    for p in (W/n).glob('*.bin'):
        if keep and p.name.startswith('at'):continue
        p.unlink()
def search():
    compile_gp()
    allrows=[];chosen=[]
    for i in range(len(ANGLES)):
        r=design(i);left,right=8.77,9.65
        for j in range(9):
            mid=(left+right)/2
            n=r['parent']+str(j)
            r['lateral']=r['radius']+mid
            e=free(r,n,H);time=float(e['time'] or 'inf')
            win=e['outcome']=='first_gap' and 140<time<=172
            allrows.append(dict(**r,attempt=j,selected=int(win),**e))
            write(R/'screen.csv',allrows)
            print(n,round(mid,4),e['outcome'],time,win,flush=True)
            thin(n,keep=win)
            if win:
                chosen.append(dict(**r,case=n))
                write(R/'enrolled.csv',chosen)
                break
            if e['outcome']=='first_gap' and time<=140:left=mid
            else:right=mid
        if len(chosen)==6:break
    assert len(chosen)>=3
    (R/'search_complete').write_text(sha(R/'enrolled.csv')+'\n')
if __name__=='__main__':search()
