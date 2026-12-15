"""Evolve one saved preparation with no additional forcing, then measure connectivity."""
from prepare import OUT, sim, CONFIG, run
from engine import np, sha, write, read, shutil, sys
import topcheck, confirm, tracking
from lock import windows

def connectivity(rows,horizon):
    ticks=tuple(range(610,750,10))+tuple(range(750,horizon*10+1,2))
    assert len(ticks)==len(rows)
    summary=topcheck.classify(rows,ticks=ticks)
    if horizon==140:
        assert confirm.classify(rows)['verdict']==summary['verdict']
    elif summary['n_single']==len(rows):
        tail=np.mean([float(x['gap']) for x in rows if float(x['t'])>=horizon-10])
        summary['rebound']=float(tail)-summary['min_gap']
        ok=(summary['t_min']<horizon-10 and summary['min_margin']>3 and summary['rebound']>=1)
        summary['verdict']='no_gap' if ok else 'unresolved'
    return summary

def locate(b,d,rows):
    if any(int(x['nloops'])!=1 or int(x['nopen'])!=1 or int(x['agree'])!=1
           for x in rows if float(x['t'])<=100):return '', 'topology'
    with np.load(sim.data/(b+'_early.npz')) as f:prev=f['xyz'][-1]
    z=[]
    sim.orient(b)
    for t in range(49,101):
        x,j,_,_,_=sim.observe(d,t)
        u,prev=tracking._step(prev,x)
        if t>=97:z.append(tracking.sample(np.log(j)[None,:],u[None,:])[0])
    np.save(OUT/(b+'_late.npy'),np.array(z))
    return int(windows(np.trapezoid(z,axis=0)/3).argmin()),'eligible'

def branch(b,horizon=140):
    d=sim.rd/(b+'late')
    d.mkdir(exist_ok=True)
    src=sim.rd/b/'state.bin'
    locked=next(x for x in read(OUT/'locked.csv') if x['case']==b)
    assert sha(src)==locked['state_digest']
    shutil.copyfile(src,d/'state.bin')
    run(b,d,48,horizon)
    ticks=tuple(range(610,750,10))+tuple(range(750,horizon*10+1,2))
    rows=[topcheck.measure(d/f'{t:05d}.bin',sim.h) for t in ticks]
    report=connectivity(rows,horizon)
    name=b+str(horizon)
    if horizon==180:
        original=read(OUT/(b+'140_trace.csv'))
        assert all(all(str(x[k])==y[k] for k in y) for x,y in zip(rows[:340],original))
    write(OUT/(name+'_trace.csv'),rows)
    try:peak,reason=locate(b,d,rows)
    except (ValueError,AssertionError,IndexError,np.linalg.LinAlgError) as exc:
        peak,reason='',f'tracking {type(exc).__name__} {exc}'
    for r in rows:
        when=float(r['t'])
        if when in (report['t_min'],report['t_before'],report['t_first'],horizon):
            src=d/f'{round(10*when):05d}.bin'
            assert topcheck.measure(src,sim.h,full=True)==r
    e0=float(read(sim.data/(b+'_energy.csv'))[0]['energy'])
    e1=float(read(d/'late.csv')[-1]['energy'])
    res=dict(case=b,horizon=horizon,peak=peak,location=reason,energy0=e0,energy_end=e1,
             verdict=report['verdict'],first_join=report['t_first'],rebound=report['rebound'],
             min_gap=report['min_gap'],min_wall=report['min_margin'])
    write(OUT/(name+'.csv'),[res])
    print(res,flush=True)
    shutil.rmtree(d)

if __name__=='__main__':
    for b in CONFIG:
        if not (OUT/(b+'140.csv')).exists():branch(b)
    for b in CONFIG:
        if read(OUT/(b+'140.csv'))[0]['verdict']=='unresolved' and not (OUT/(b+'180.csv')).exists():
            branch(b,180)
