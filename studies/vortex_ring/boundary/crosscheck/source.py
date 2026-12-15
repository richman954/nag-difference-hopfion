"""Optional source rebuild. Pass Clock_state_replay.zip and Vortex_memory_replay.zip."""
from collections import Counter
from io import BytesIO, StringIO
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import csv
import sys
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

CLOCK = '90f9790a0036953e201ca0d1ce1552382336104d21c9fcd6662b0c7886255760'
MEMORY = '94a68cfae340e856c27152f7e9518eae17e622e093e42277cbd52b91860c890d'
CAP = dict(gap=.15,point_gap=.18,axial=.25,lateral=.25,curvature=.006,radius=.12,
           speed=.01,closing=.01,logJ=.02,logsv=.012)
ROOT = Path(__file__).resolve().parent

def save(filename, rows):
    with (ROOT/filename).open('w',newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)

def table(z, name):
    return list(csv.DictReader(StringIO(z.read(name).decode())))

def clock(z):
    records=[]
    for name in sorted(z.namelist()):
        if not name.endswith('_trace.csv'):continue
        q=table(z,name)
        assert [float(a['t']) for a in q]==list(range(61,75))+[x/5 for x in range(375,901)]
        for a in q:
            assert a['nopen']==a['wopen']==a['agree']=='1'
            assert a['nloops']==a['cycles'] in ('0','1') and a['bad']==a['ambiguous']=='0'
        bits=''.join(str(1-int(a['nloops'])) for a in q)
        records.append(dict(case=Path(name).name[:-10],joined=bits))
    save('indicators.csv',records)
    forecasts=[{k:a[k] for k in ('case','key','clock','both')} for a in table(z,'phase/raw/main_forecasts.csv') if a['panel']=='balanced']
    save('warnings.csv',forecasts)
    pairs=[]
    for n in (3,4):
        for suffix in ('','r'):
            a,b=f'P{n}a{suffix}',f'M{n}11{suffix}'
            def obs(case,t):
                return next(x for x in table(z,f'phase/raw/{case}_obs.csv') if int(x['t'])==t)
            x,y=obs(a,96),obs(b,104)
            pairs.append(dict(A=a,B=b,**{k:float(y[k])-float(x[k]) for k in CAP}))
    save('pair_deltas.csv',pairs)

def measure(e, late):
    """Reconstruct features and the location target from the two measurement files."""
    def norm(x): return np.sqrt(np.einsum('ij,ij->i',x,x))
    def window(x):
        return np.mean([np.roll(x,-j,axis=0) for j in range(30)],axis=0)
    ring=e['x']
    dr=e['line'][None,:,:]-ring[:,None,:]
    nearest=(dr**2).sum(axis=-1).argmin(axis=1)
    gap=dr[np.arange(240),nearest]
    d=norm(gap)
    u=ring-np.roll(ring,8,axis=0)
    v=np.roll(ring,-8,axis=0)-ring
    k=2*norm(np.cross(u,v))/(norm(u)*norm(v)*norm(u+v))
    a=np.column_stack((d,1/d,k,norm(ring-ring.mean(axis=0)),abs(gap[:,0]),norm(gap[:,1:])))
    vel=e['v'][:240]
    rel=vel-e['v'][240+nearest]
    b=np.column_stack((a,norm(vel),(gap*rel).sum(axis=1)/d,norm(gap-50*rel)))
    c=np.column_stack((b,e['logj'][-1],np.log(e['sv']),e['inner'],e['outer']))
    arc=window(e['logj'].T)
    increments=np.diff(arc,axis=1)
    blocks=[]
    for change in (increments,abs(increments)):
        s=change.reshape(240,6,8).sum(axis=2)
        blocks.append(s-s.mean(axis=1,keepdims=True))
    f=np.column_stack((window(c),arc[:,-1]-arc[:,0],abs(increments).sum(axis=1),*blocks))
    loc=window(np.average(late,axis=0,weights=(1,2,2,1))).argmin()
    return f,int(loc)

def ridge(train, truth, weights, test):
    """Solve an augmented least-squares system independently of original normal equations."""
    w=weights/weights.sum()
    center=np.average(train,axis=0,weights=w)
    sd=np.maximum(1e-10,np.average((train-center)**2,axis=0,weights=w)**.5)
    X=(train-center)/sd
    intercept=np.average(truth,weights=w)
    m=np.vstack((np.sqrt(w)[:,None]*X,.5*np.eye(X.shape[1])))
    r=np.r_[np.sqrt(w)*(truth-intercept),np.zeros(X.shape[1])]
    beta=np.linalg.lstsq(m,r,rcond=None)[0]
    return intercept+((test-center)/sd)@beta

def memory(z):
    rows=table(z,'vortex_memory/scores/case_forecasts.csv')
    assert len(rows)==40
    xs=[]
    for r in rows:
        n='vortex_memory/records/'+r['case']
        with np.load(BytesIO(z.read(n+'_early.npz')),allow_pickle=False) as early:
            late=np.load(BytesIO(z.read(n+'_late.npy')),allow_pickle=False)
            f,l=measure(early,late)
        assert l==int(r['late']) and f[:,0].argmin()==int(r['nearest48'])
        q=table(z,n+'_trace.csv')
        assert all(a['agree']=='1' and a['nopen']==a['wopen']=='1' for a in q)
        assert any(a['nloops']=='0' for a in q)==(r['outcome']=='first_gap')
        xs.append(f)
    X=np.stack(xs)
    parent=Counter(r['parent'] for r in rows)
    w=np.array([1/parent[r['parent']] for r in rows])
    sectors=np.array([int(r['sector']) for r in rows])
    loc=np.array([int(r['late']) for r in rows])
    idx=(np.arange(240)-loc[:,None]+120)%240-120
    y=np.exp(-idx**2/450)
    binary=np.array([{'first_gap':1.,'no_gap':0.}[r['outcome']] for r in rows])
    maxerr=0.
    for sector in range(4):
        test=sectors==sector
        train=~test
        for model,end in zip('ABCD',(6,9,17,31)):
            arc=X[:,:,:end]
            closest=arc[np.arange(len(rows)),X[:,:,0].argmin(axis=1)]
            p=ridge(closest[train],binary[train],w[train],closest[test]).clip(0,1)
            s=ridge(arc[train].reshape(-1,end),y[train].ravel(),np.repeat(w[train],240),arc[test])
            for j,i in enumerate(np.flatnonzero(test)):
                assert s[j].argmax()==int(rows[i][model+'_location'])
                maxerr=max(maxerr,abs(p[j]-float(rows[i][model+'_reconnection_score'])))
    assert maxerr<1e-8,maxerr
    print('Refitted 160 binary and 160 location predictions. Maximum score error',maxerr)
    save('memory.csv',rows)

if __name__=='__main__':
    for f,digest,fn in zip(sys.argv[1:],(CLOCK,MEMORY),(clock,memory),strict=True):
        assert sha256(Path(f).read_bytes()).hexdigest()==digest
        with ZipFile(f) as z:fn(z)
