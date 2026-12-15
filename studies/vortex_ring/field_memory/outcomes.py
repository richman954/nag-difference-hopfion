"""Read post-cutoff fields with two connectivity methods, no model scores."""
from observe import frame
from simulate import *
import topcheck, confirm, tracking, time
IDX=(np.arange(240)[:,None]+np.arange(30))%240
ticks=tuple(range(610,750,10))+tuple(range(750,1801,2))
def endpoint(rows,horizon):
    tick=tuple(i for i in ticks if i<=10*horizon)
    assert len(rows)==len(tick)
    m=topcheck.classify(rows,ticks=tick)
    if m['n_single']==len(rows):
        m['rebound']=np.mean([float(x['gap']) for x in rows if float(x['t'])>=horizon-10])-m['min_gap']
        m['verdict']='no_gap' if (m['t_min']<horizon-10 and m['min_margin']>3 and m['rebound']>=1) else 'unresolved'
    if horizon==140:
        assert confirm.classify(rows)['verdict']==m['verdict']
    else:
        # The same independent code with both the clock and the tail shifted.
        import inspect
        ns=dict(vars(confirm))
        ns['CLOCK']=tuple(t//2 for t in tick)
        src=inspect.getsource(confirm.classify).replace('130*5','170*5').replace('138*5, 139*5, 140*5','178*5, 179*5, 180*5')
        exec(src,ns)
        assert ns['classify'](rows)['verdict']==m['verdict']
    return m
def locate(y):
    assert y.shape==(4,240) and np.all(np.isfinite(y))
    return int(np.trapezoid(y,axis=0)[IDX].mean(1).argmin())
def follow(path,code,h):
    with np.load(R/(code+'_early.npz')) as data:x=data['x']
    z=[]
    for t in range(49,101):
        q,j,*_=frame(path,t,h)
        u,x=tracking._step(x,q[:240])
        if t>=97:z.append(tracking.sample(np.log(j[:240])[None],u[None])[0])
    np.save(R/(code+'_late.npy'),np.stack(z))
    return locate(np.stack(z))
def one(code,h):
    d=W/code
    assert sha(d/'state.bin')==(d/'late.done').read_text()
    rows=[topcheck.measure(d/f'{t:05d}.bin',h) for t in ticks]
    write(R/(code+'_trace.csv'),rows)
    m=endpoint(rows[:340],140)
    n=endpoint(rows,180)
    v=m if m['verdict']!='unresolved' else n
    for r in rows:
        if float(r['t']) in (v['t_min'],v['t_before'],v['t_first'],140,180):
            assert topcheck.measure(d/f"{round(10*r['t']):05d}.bin",h,full=True)==r
    loc='';reason='ineligible topology'
    if all(int(x['nloops'])==int(x['nopen'])==int(x['agree'])==1 for x in rows if float(x['t'])<=100):
        try:loc=follow(d,code,h);reason='eligible'
        except (ValueError,AssertionError,np.linalg.LinAlgError) as err:
            reason=f'{type(err).__name__} {err}'
    diags=read(d/'late.csv')
    with np.load(R/(code+'_early.npz')) as f:E0=f['E0']
    energy=np.array([float(x['energy']) for x in diags if int(10*float(x['t']))%100==0 and float(x['energy'])>0])
    assert len(energy)==14
    res=dict(case=code,late=loc,reason=reason,primary=m['verdict'],through180=n['verdict'],outcome=v['verdict'],
        first=v['t_first'],gap=v['min_gap'],min_wall=v['min_margin'],disagreements=sum(1-int(x['agree']) for x in rows),
        max_energy_drift=np.max(abs(energy/E0-1)),end_drift=energy[-1]/E0-1)
    write(R/(code+'_result.csv'),[res])
    print(code,loc,reason,v['verdict'],v['t_first'],res['disagreements'],round(res['max_energy_drift'],6),flush=True)
def codes():
    return [r['case'] for r in designs()]+['S%dP0f'%k for k in range(4)]
if __name__=='__main__':
    for code in codes():
        if (R/(code+'_result.csv')).exists(): continue
        while not (W/code/'late.done').exists():time.sleep(.8)
        one(code,.625 if code.endswith('f') else 5/7)
