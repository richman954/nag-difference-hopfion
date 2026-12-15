"""Fixed binary forecast, trained entirely on the earlier control study."""
from base import *
from collections import Counter
from scipy.special import expit
from scipy.optimize import minimize
G=['gap','invgap','curvature','radius','axial','lateral','speed','closing','projection']
A=['logJ','logsv','accel','accel_proj','rel15_net','rel25_net','gradnet','gradin','gradout']
SITE=['dx','transverse']
Z=G+SITE+A
D=['signed_'+k for k in G+A]
V=['variation_'+k for k in G+A]
BLOCKS=dict(clock=['t'],travel=['t']+SITE,B=G+SITE,field=Z,signed=Z+D,variation=Z+V,both=Z+D+V,timeB=['t']+G+SITE,timeboth=['t']+Z+D+V)
OFFSETS=[10.5,13.5]
def training():
    d=[];a=[]
    for stage in ['dev','test']:
        d.extend(read(P/'prior'/(stage+'_design.csv')))
        a.extend(read(P/'prior'/(stage+'_actual.csv')))
    labels={r['key']:r['effect'] for r in a if r['effect']!='unresolved'}
    data=[r for r in d if r['key'] in labels]
    assert len(data)==51
    y=np.array([labels[r['key']]=='harm' for r in data],float)
    cnt=Counter(r['case'] for r in data)
    weights=np.array([1/(len(cnt)*cnt[r['case']]) for r in data])
    return data,y,weights
def logistic(cols,held):
    train,y,w=training()
    assert not set(z['case'] for z in held)&set(r['case'] for r in train)
    def matrix(a):return np.array([[float(q[k]) for k in cols] for q in a])
    x=matrix(train);q=matrix(held)
    valid=np.isfinite(x)
    mu=(w@np.where(valid,x,0))/(w@valid).clip(1.e-12)
    sd=np.sqrt(w@(np.where(valid,x-mu,0)**2)).clip(1e-9)
    def standard(c):
        values=np.clip(np.where(np.isfinite(c),(c-mu)/sd,0),-4,4)/np.sqrt(len(cols))
        return np.column_stack([np.ones(len(c)),values])
    x=standard(x);q=standard(q)
    def obj(b):
        z=x@b
        return w@(np.logaddexp(0,z)-y*z)+.0125*(b[1:]@b[1:]), x.T@(w*(expit(z)-y))+.025*np.r_[0,b[1:]]
    opt=minimize(obj,np.zeros(x.shape[1]),method='BFGS',jac=True,tol=1e-10)
    assert np.linalg.norm(opt.jac)<1.e-7
    return expit(q@opt.x)
def predict(cases):
    out=[{**{k:r[k] for k in ('key','case','family','mesh','panel','axial0','t','lead','source')},'pilot':int(int(r['t'])>=104)} for r in cases]
    for name,keys in BLOCKS.items():
        for z,p in zip(out,logistic(keys,cases)):
            z[name]=round(float(p),10)
    for s in out:s['warn']=int(s['both']>=.2)
    return out
def readings(rows,t):
    z=[r for r in rows if t-16<=int(r['t'])<=t]
    assert [int(r['t']) for r in z]==list(range(t-16,t+1,4))
    v=z[-1];f={}
    for k in G+A:
        y=np.array([float(r[k]) for r in z])
        f[k]=y[-1]
        for start,prefix in [(2,''),(0,'long_')]:
            step=np.diff(y[start:]);net=y[-1]-y[start];variation=abs(step).sum()
            f[prefix+'signed_'+k]=net;f[prefix+'variation_'+k]=variation
            f[prefix+'excess_'+k]=variation-abs(net)
    return f
