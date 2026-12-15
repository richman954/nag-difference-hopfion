"""Predict a three-way contrast with the unforced branch, using only pre-pulse measurements."""
import numpy as np
from collections import Counter
from pathlib import Path
from simulate import TIMES,read,write,R
LABELS=['harm','neutral','help']
G=['gap','invgap','curvature','radius','axial','lateral','speed','closing','projection']
SITE=['dx','transverse']
A=['logJ','logsv','accel','accel_proj','rel15_net','rel25_net','gradnet','gradin','gradout']
FAMILY=['clock','B','field','signed','variation','both','time_B','time_both']
def covariates():
    d=['signed_'+k for k in A]
    a=['variation_'+k for k in A]
    return dict(clock=['t'],B=G+SITE,field=G+SITE+A,signed=G+SITE+A+d,variation=G+SITE+A+a,
                both=G+SITE+A+d+a,time_B=['t']+G+SITE,time_both=['t']+G+SITE+A+d+a)
def classify_effect(b,z,threshold=2):
    assert b['outcome']=='first_gap'
    if z['outcome']=='no_gap':return 'help',''
    if z['outcome']!='first_gap':return 'unresolved',''
    shift=round(float(z['time'])-float(b['time']),2)
    return ('help' if shift>=threshold else 'harm' if shift<=-threshold else 'neutral'),shift
def features(rows):
    records=[]
    for row in rows:
        name=row['case']
        for t in TIMES:
            series=[z for z in rows if z['case']==name and t-8<=int(z['t'])<=t]
            if int(row['t'])!=t:continue
            assert [int(k['t']) for k in series]==[t-8,t-4,t]
            for policy in (['shared'] if t==80 else ['fixed','moving']):
                tag='moving' if policy=='shared' else policy
                key=name+'_'+str(t)+policy[0]
                f=dict(key=key,case=name,t=t,policy=policy,source=row['source'])
                for k in ['x','y','z','clearance','dx','transverse']:f[k]=float(row[tag+'_'+k])
                f['eligible']=int(f['clearance']>=1.)
                for k in G+A+['rel15_in','rel15_out','rel25_in','rel25_out']:
                    values=np.array([float(z[k]) for z in series])
                    f[k]=values[-1]
                    f['signed_'+k]=values[-1]-values[0]
                    f['variation_'+k]=np.abs(np.diff(values)).sum()
                records.append(f)
    return records
def fit(train,labels,held,cols):
    # Standardized multi-response ridge with average training kernel diagonal <= 1.
    def matrix(a):return np.array([[float(r[k]) for k in cols] for r in a])
    x=matrix(train);q=matrix(held)
    assert len(x)>0
    w=Counter(z['case'] for z in train)
    weights=np.array([1/(w[z['case']]*len(w)) for z in train])
    valid=np.isfinite(x)
    mu=(weights@np.where(valid,x,0))/(weights@valid).clip(1.e-12)
    sd=np.sqrt(weights@(np.where(valid,x-mu,0)**2)).clip(1e-9)
    def standard(c):return np.clip(np.where(np.isfinite(c),(c-mu)/sd,0),-4,4)/np.sqrt(len(cols))
    x=standard(x);q=standard(q)
    y=np.eye(3)[[LABELS.index(k) for k in labels]]
    base=weights@y
    beta=np.linalg.solve((x.T*weights)@x+.25*np.eye(len(cols)),(x.T*weights)@(y-base))
    p=np.maximum(0,base+q@beta)
    return p/p.sum(1,keepdims=True)
def predict(held,train=None,truth=None):
    rows=[dict(key=z['key'],case=z['case'],t=z['t'],policy=z['policy'],eligible=z['eligible'],source=z['source'],
               pilot='help' if int(z['t'])<=96 else 'harm') for z in held]
    if train is not None:
        train=[z for z in train if truth.get(z['key']) in LABELS]
        labels=[truth[z['key']] for z in train]
        assert not set(z['case'].rstrip('r') for z in train)&set(z['case'].rstrip('r') for z in held)
        for model,cols in covariates().items():
            score=fit(train,labels,held,cols)
            for row,p in zip(rows,score):
                row[model]=LABELS[np.argmax(p)]
                row.update({model+'_'+k:round(float(x),10) for k,x in zip(LABELS,p)})
    return rows
def outcome(n):return read(R/(n+'_outcome.csv'))[0]
def truth_dev():
    return {z['key']:classify_effect(outcome(z['case']),outcome(z['key']))[0] for z in read(R/'dev_design.csv') if int(z['eligible'])}
