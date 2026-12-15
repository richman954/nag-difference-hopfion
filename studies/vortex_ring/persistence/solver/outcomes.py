"""Read post-cutoff fields with two connectivity methods, no model scores."""
from observe import frame
from run import *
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
def classify(rows):
    m=endpoint(rows[:340],140)
    n=endpoint(rows,180)
    v=m if m['verdict']!='unresolved' else n
    if {m['verdict'],n['verdict']}=={'first_gap','no_gap'}:raise ValueError('conflict')
    return dict(v140=m['verdict'],v180=n['verdict'],outcome=v['verdict'],time=v['t_first'],gap=v['min_gap'],
               wall=v['min_margin'],disagreements=sum(1-int(x['agree']) for x in rows))
def terminal(code,h,parent=None,start=48):
    d=W/code
    prefix=read(R/(parent+'_trace.csv')) if parent else []
    rows=[prefix[i] if t<=start*10 else topcheck.measure(d/f'{t:05d}.bin',h) for i,t in enumerate(ticks)]
    write(R/(code+'_trace.csv'),rows)
    report=classify(rows)
    if report['time']!='':
        first=int(round(float(report['time'])*10))
        inspect=[first-2,first,first+10]
    else:inspect=[]
    for tick in [*inspect,1400,1800]:
        if tick in ticks and tick>start*10:assert topcheck.measure(d/f'{tick:05d}.bin',h,full=True)==rows[ticks.index(tick)]
    ck=read(d/'late.csv')
    energies=[float(q['energy']) for q in ck if float(q['energy'])>0]
    if parent:E0=float(read(R/(code+'_power.csv'))[0]['after'])
    else:
        a=read(R/(code+'_power.csv'))[0]
        E0=float(a['base'])+float(a['work'])
    stat=dict(case=code,**report,energy_max=max(abs(v/E0-1) for v in energies))
    write(R/(code+'_outcome.csv'),[stat])
    print(code,report['outcome'],report['time'],report['disagreements'],stat['energy_max'],flush=True)
    return stat
if __name__=='__main__':
    fine='fine' in sys.argv
    for r,sign,n in names(fine):
        if (R/(n+'_outcome.csv')).exists():continue
        while not (W/n/'late').exists():time.sleep(.75)
        terminal(n,.625 if fine else H)
