"""Prospective probabilities from previously simulated unforced paths only."""
from classify import *
from match import pair,CAL
from base import sha
from collections import Counter
from scipy.special import expit
from scipy.optimize import minimize
geom=['gap','point_gap','axial','lateral','curvature','radius','speed','closing','projection']
fields=['logJ','logsv','accel','accel_proj','rel15_net','rel25_net','gradnet','gradin','gradout']
allx=geom+fields
model={'constant':[], 'motion':geom, 'present':allx, 'signed':allx+['net_'+k for k in allx],
       'absolute':allx+['tv_'+k for k in allx], 'both':allx+[a+k for a in ['net_','tv_'] for k in allx]}
targets=['verified','long10','cond10','long2','long20','back20','back40']
def vector(rows,cutoff=104):
    selected=[r for r in rows if cutoff-16<=int(r['t'])<=cutoff]
    assert [int(r['t']) for r in selected]==list(range(cutoff-16,cutoff+1,4))
    z={}
    for k in allx:
        u=np.array([float(x[k]) for x in selected])
        z[k]=u[-1];z['net_'+k]=u[-1]-u[0];z['tv_'+k]=abs(np.diff(u)).sum()
        z['excess_'+k]=z['tv_'+k]-abs(z['net_'+k])
    return z
def parent(n):
    if n.startswith('M'):return 'P'+n[1]
    if n.startswith('G'):return n[:3]
    return n[:2]
def archive():
    ds=[]
    for p in sorted(T.glob('*_obs.csv')):
        n=p.name.split('_')[0]
        a,b=classify(n,read(T/(n+'_trace.csv')),104,180,2,'archive',parent(n),'coarse')
        ds.append(dict(**a,**vector(read(p))))
    assert len(ds)==66
    return ds
def gate():
    eligible=[];tests=[]
    a=read(R/'accepted.csv')
    for u,v in zip(a[::2],a[1::2],strict=True):
        assert u['family']==v['family']
        for mesh in 'cf':
            x,y=[read(R/(row['case']+mesh+'_obs.csv')) for row in [u,v]]
            test=pair(x[-1],y[-1])
            assert test['core'] and int(x[-1]['t'])==int(y[-1]['t'])==104
            tests.append(dict(family=u['family'],mesh=mesh,A=x[-1]['name'],B=y[-1]['name'],**test))
            for q in (x,y):
                eligible.append(dict(case=q[-1]['name'],family=u['family'],mesh=mesh,source=q[-1]['source'],**vector(q)))
    assert len(set(v['case'] for v in eligible))==len(eligible)
    return eligible,tests
def fit(train,held,field):
    tr=[z for z in train if z[field]!='']
    assert not {z['family'] for z in tr}&{z['family'] for z in held}
    y=np.array([float(z[field]) for z in tr])
    cnt=Counter(z['family'] for z in tr)
    w=np.array([1/len(cnt)/cnt[z['family']] for z in tr])
    out=[]
    for z in held:
        out.append(dict(case=z['case'],family=z['family'],mesh=z['mesh'],target=field,n_train=len(tr),events_train=int(y.sum())))
    for name,cols in model.items():
        if not cols or len(set(y))==1:p=np.full(len(out),w@y)
        else:
            def mat(d):return np.array([[float(v[k]) for k in cols] for v in d])
            x=mat(tr);ok=np.isfinite(x)
            mu=w@np.where(ok,x,0)/(w@ok).clip(1e-10)
            sd=np.sqrt(w@np.where(ok,(x-mu)**2,0)/(w@ok).clip(1e-10)).clip(1e-10)
            # Keep scaling for the present block identical when history is added.
            def norm(z):
                a=np.where(np.isfinite(z),(z-mu)/sd,0)
                return np.column_stack([np.ones(len(a)),np.clip(a,-4.,4.)/np.sqrt(len(allx))])
            x=norm(x)
            def loss(b):
                z=x@b
                return w@(np.logaddexp(0.,z)-y*z)+.0125*b[1:]@b[1:],x.T@(w*(expit(z)-y))+.025*np.r_[0.,b[1:]]
            opt=minimize(loss,np.zeros(x.shape[1]),jac=True,method='BFGS',tol=1e-9)
            assert np.linalg.norm(opt.jac)<1.e-6
            p=expit(norm(mat(held))@opt.x)
        for a,v in zip(out,p):a[name]=round(float(v),10)
    return out
def predictions(train,held):return [r for target in targets for r in fit(train,held,target)]
def verify():
    for line in (R/'prospective.lock').read_text().splitlines():
        digest,k=line.split('  ')
        assert sha(P/k)==digest,k
def freeze():
    assert not list(R.glob('*_trace.csv')) and not (R/'prospective.lock').exists()
    e,g=gate();d=archive();f=predictions(d,e)
    for k,a in [('qualified',g),('features',e),('forecasts',f)]:write(R/(k+'.csv'),a)
    files=[P/z for z in ['plan.md','predict.md','base.py','screen.py','match.py','forecast.py','classify.py','continue_gp.py']]
    files+=list((P/'solver').glob('*.py'))+[P/'solver/gp.cpp']+list(T.glob('*.csv'))+list(R.glob('*.csv'))
    (R/'prospective.lock').write_text(''.join(sha(k)+'  '+str(k.relative_to(P))+'\n' for k in sorted(files)))
    verify();print('locked',len(e),len(g),sha(R/'prospective.lock'),flush=True)
if __name__=='__main__':freeze()
