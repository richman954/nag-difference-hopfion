"""Prepare, lock and evaluate separate branches from unforced fields."""
from simulate import *
from features import measure
from forecast import features,predict,truth_dev,outcome
from scipy.spatial import cKDTree
import time
def params(r):
    return {k:(float(v) if k not in ['parent','case'] else v) for k,v in r.items()}
def view(name,h):
    path=R/(name+'_observations.csv')
    if path.exists():return read(path)
    values=[]
    for t in range(72,113,4):
        src=W/name/f'at{t}.bin'
        obs,q=measure(src,h)
        ring,line=q[:240],q[240:]
        gaps,k=cKDTree(line).query(ring);j=gaps.argmin()
        moving=ring[j].copy()
        moving[0]+=12.5
        moving[1:]=(ring[j,1:]+line[k[j],1:])/2
        if t==80:anchor=moving.copy()
        row=dict(case=name,t=t,source=sha(src),**obs)
        for key,center in [('fixed',anchor if t>=80 else None),('moving',moving)]:
            z=['']*6 if center is None else [*center,np.linalg.norm(q-center,axis=1).min()-7.5,
                    center[0]-moving[0],np.linalg.norm(center[1:]-moving[1:])]
            row.update({key+'_'+a:b for a,b in zip(['x','y','z','clearance','dx','transverse'],z)})
        values.append(row)
    write(path,values)
    return read(path)
def enrolled(stage):
    rows=read(R/'enrolled.csv')
    if stage=='dev':
        assert len(rows)>=2
        return rows[:2]
    if stage=='test':
        assert (R/'search_complete').read_text().strip()==sha(R/'enrolled.csv')
        return rows[2:]
    assert stage=='fine'
    row=rows[2].copy();row['case']+='r'
    return [row]
def lock(stage):
    if (R/(stage+'.lock')).exists():verify(stage);return
    selected=enrolled(stage)
    data=[];names=['screening.sha256','models.sha256','intervene.py']
    for r in selected:
        n=r['case']
        if stage=='fine':
            free(params(r),n,.625)
            thin(n,True)
            assert outcome(n)['outcome']=='first_gap' and float(outcome(n)['time'])>112
        data.extend(view(n,.625 if stage=='fine' else H))
        names.append('raw/'+n+'_observations.csv')
    cases=features(data)
    assert len(cases)==9*len(selected)
    assert not any((R/(r['key']+'_outcome.csv')).exists() for r in cases)
    write(R/(stage+'_design.csv'),cases)
    pred=predict(cases) if stage=='dev' else predict(cases,read(R/'dev_design.csv'),truth_dev())
    write(R/(stage+'_forecasts.csv'),pred)
    names.extend(['raw/'+stage+'_design.csv','raw/'+stage+'_forecasts.csv'])
    if stage!='dev':
        names+=['raw/dev.lock','raw/dev_actual.csv']
    (R/(stage+'.lock')).write_text(''.join(sha(P/f)+'  '+f+'\n' for f in names))
    print(stage,'LOCK',sha(R/(stage+'.lock')),len(cases),'planned',sum(r['eligible'] for r in cases),'eligible',flush=True)
def verify(stage):
    for path in [R/(stage+'.lock'),P/'screening.sha256',P/'models.sha256']:
        for row in path.read_text().splitlines():
            dig,p=row.split('  ')
            assert sha(P/p)==dig,p
def drive(s,r,h):
    n=s['key'];parent=s['case'];t=int(s['t']);src=W/parent/f'at{t}.bin'
    if (R/(n+'_outcome.csv')).exists():return outcome(n)
    assert sha(src)==s['source']
    d=W/n;d.mkdir(exist_ok=True)
    center=np.array([float(s[k]) for k in 'xyz'])
    _,field=energy.load(src,h)
    base=energy.diagnostic(field,h)
    amp=pulse(src,d,h,center,7.5,35.,-1)
    _,new=energy.load(d/'state.bin',h)
    E=energy.diagnostic(new,h)
    assert abs(E-base-35)<.0002 and amp<0
    write(R/(n+'_power.csv'),[dict(case=n,parent=parent,t=t,amplitude=amp,base=base,work=E-base,source=sha(src))])
    launch(r,d,t,180,h)
    e=endpoint(n,h,E,parent,t)
    thin(n)
    return e
def branch(stage):
    from forecast import classify_effect
    verify(stage)
    spec={r['case']:params(r) for r in enrolled(stage)}
    actual=[]
    for s,f in zip(read(R/(stage+'_design.csv')),read(R/(stage+'_forecasts.csv')),strict=True):
        assert s['key']==f['key'] and s['source']==f['source']
        if not int(s['eligible']):continue
        n=s['case']
        z=drive(s,spec[n],.625 if stage=='fine' else H)
        b=outcome(n);effect,shift=classify_effect(b,z)
        row=dict(key=s['key'],case=n,t=s['t'],policy=s['policy'],natural=b['time'],verdict=z['outcome'],
            join=z['time'] if z['outcome']=='first_gap' else '',shift=shift,effect=effect,final_loops=z['final_loops'])
        actual.append(row)
        print(stage,s['key'],z['outcome'],effect,shift,flush=True)
    write(R/(stage+'_actual.csv'),actual)
if __name__=='__main__':
    if sys.argv[1]=='view':view(sys.argv[2],H)
    else:(lock if sys.argv[1]=='lock' else branch)(sys.argv[2])
