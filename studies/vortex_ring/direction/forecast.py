"""Frozen prospective models. No future test state is read here."""
from collections import Counter
from screen import *
from events import evaluate,state
from tracked import analyze
motion=['gap','point_gap','axial','lateral','curvature','radius','speed','closing','projection']
J=motion+['logJ'];JA=J+['logA'];JH=J+['netJ','tvJ']
models={'constant':[], 'motion':motion,'J':J,'JA':JA,'J_copy':J+['logJ'],'JA_residual':JA,'J_history':JH,
        'JA_current':JH+['logA'],'JA_signed':JH+['logA','netA'],
        'JA_absolute':JH+['logA','tvA'],'JA_history':JH+['logA','netA','tvA']}
bounds=dict(join=(0,1),first=(104,180),joined=(0,76),duration=(0,76),recurrence=(0,1),recovery=(0,1),recurrence_transfer=(0,1))
def parent(n):
    if n.startswith('M'):return 'P'+n[1]
    return n[:3] if n.startswith('G') else n[:2]
def vector(rows):
    assert [int(x['t']) for x in rows]==list(range(88,105,4))
    z={k:float(rows[-1][k]) for k in motion}
    j=np.array([float(v['logJ']) for v in rows])
    b=np.array([float(v['logsv']) for v in rows])
    for k,vs in [('J',j),('A',j-2*b)]:
        z['log'+k]=vs[-1];z['net'+k]=vs[-1]-vs[0];z['tv'+k]=abs(np.diff(vs)).sum()
    assert np.isfinite(list(z.values())).all()
    return z
def trainset():
    out=[]
    for f in sorted(T.glob('*_trace.csv')):
        n=f.stem[:-6];t=n.split('_')[0]
        r,runs=evaluate(n,read(f))
        assert not r['unknown'] and not r['wall']
        out.append(dict(family=parent(n),mesh='training',transfer=int(t!=n),**r,**vector(read(T/(t+'_obs.csv')))))
    assert len(out)==94 and sum(not v['transfer'] for v in out)==78
    return out
def fit(tr,held,task):
    fld=task.split('_')[0]
    a=[r for r in tr if r[fld]!='' and (not r['transfer'] or task=='recurrence_transfer')]
    assert not set(r['family'] for r in a)&set(r['family'] for r in held)
    cnt=Counter(v['family'] for v in a);w=np.array([1/len(cnt)/cnt[v['family']] for v in a])
    y=np.array([float(v[fld]) for v in a])
    out=[dict(case=r['case'],mesh=r['mesh'],family=r['family'],target=task,training=len(a),parents=len(cnt),
              positives=int(sum(y)) if bounds[task]==(0,1) else '') for r in held]
    for name,cols in models.items():
        pred=np.repeat(w@y,len(held))
        if cols and np.ptp(y):
            mat=lambda q:np.array([[r[k] for k in cols] for r in q],dtype=float)
            x=mat(a);b=mat(held)
            if name=='JA_residual':
                reg=lambda z:np.column_stack((np.ones(len(z)),z[:,:-1]))
                root=np.sqrt(w)
                proj=np.linalg.lstsq(reg(x)*root[:,None],x[:,-1]*root,rcond=None)[0]
                b[:,-1]-=reg(b)@proj
                x[:,-1]-=reg(x)@proj
            mu=w@x;sd=np.sqrt(w@((x-mu)**2)).clip(1e-9)
            std=lambda b:np.clip((b-mu)/sd,-4,4)
            u=std(x);cen=w@u;u=u-cen
            beta=np.linalg.solve(u.T@(w[:,None]*u)+.25*np.eye(len(cols)),u.T@(w*(y-w@y)))
            pred=pred+(std(b)-cen)@beta
        for item,p in zip(out,np.clip(pred,*bounds[task]),strict=True):item[name]=round(float(p),10)
    return out
def historical(z):
    preds=[]
    for fam in sorted(set(r['family'] for r in z)):
        train=[r for r in z if r['family']!=fam]
        held=[r for r in z if r['family']==fam and not r['transfer']]
        for task in bounds:preds+=fit(train,held,task)
    return preds
def eligible():
    rows=read(R/'accepted.csv')
    bycase={};features=[];checks=[];tracked=[]
    assert len(rows)%4==0 and len(set(x['case'] for x in rows))==len(rows)
    for r in rows:
        n=r['case'];z=read(R/(n+'_obs.csv'));work=read(R/(n+'_work.csv'))[0]
        assert float(work['requested'])==.4/4**int(r['level']) and abs(float(work['work'])-float(work['requested']))<.0002
        prefix=read(R/(n+'_prefix.csv'))
        assert len(prefix)==(81 if n[-1]=='c' else 161) and all(state(v)=='separate' and float(v['wall'])>3 for v in prefix)
        assert z[0]['source']==work['source']==read(R/(r['family']+r['mesh']+'_base.csv'))[0]['source']
        bycase[n]=z[-1]
        features.append(dict(**r,at104=z[-1]['source'],at88=z[0]['source'],work=work['work'],**vector(z)))
        tracked.extend(analyze(n,R/(n+'_ring.npz')))
    for i in range(0,len(rows),4):
        g=rows[i:i+4]
        assert len(set(v['family'] for v in g))==len(set(v['level'] for v in g))==1
        for m,p,q in [('c',0,1),('f',2,3)]:
            a,b=g[p]['case'],g[q]['case']
            assert a.endswith(m) and b.endswith(m) and a[2]=='p' and b[2]=='m'
            gate=match(bycase[a],bycase[b]);assert gate['worst']<=1
            checks.append(dict(family=a[:2],mesh=m,plus=a,minus=b,level=g[p]['level'],**gate))
    return features,checks,tracked
def compute(d):
    Z=trainset();X,Q,U=eligible()
    pred=[p for k in bounds for p in fit(Z,X,k)]
    for k,rows in [('training',Z),('features',X),('gates',Q),('tracked',U),('forecasts',pred),('crossval',historical(Z))]:
        write(d/(k+'.csv'),rows)
def verify():
    for f in ['initial.sha256','screen.sha256','prospective.sha256']:
        for a in (P/f).read_text().splitlines():
            h,s=a.split('  ');assert h==sha(P/s),s
def freeze():
    assert (W/'screened').exists() and not list(R.glob('*_trace.csv')) and not (P/'prospective.sha256').exists()
    compute(R)
    sources=['initial.sha256','screen.sha256','forecast.py','forward.py','events.py','predict.md','tracked.py','env.sh','score.py']
    files=[P/f for f in sources]+list(T.glob('*csv'))+list(R.glob('*csv'))+list(R.glob('*npz'))+list((P/'solver').glob('*.py'))
    (P/'prospective.sha256').write_text(''.join(sha(f)+'  '+str(f.relative_to(P))+'\n' for f in sorted(files)))
    verify()
    print('Frozen through 104',len(read(R/'features.csv')),sha(P/'prospective.sha256'),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:verify();compute(Path(sys.argv[1]))
    else:freeze()
