"""Independent post-cutoff ring and line verifier.

Reads only sparse solver snapshots after time 60. Each x-fastest sorted
record contains flat int32 ID and real and imaginary float32 values.
Use python -B topcheck.py FOLDER H CODE TRACE.csv or --test.
Sampling is integer 61..140, plus every 0.2 over 75..140.

Adapted from localflux/kit/{lategrid,after,classify}.py. The two graph
methods use the same numerical field. Their agreement is an internal
cross-check. Absence of a sampled event cannot exclude sub-sample events.
"""
import json
from pathlib import Path
from collections import defaultdict
import csv, math, sys, threading
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix

ORIGIN = np.array([-40.,-30.,-55.])
BOX = np.array([80.,80.,80.])
TICKS = tuple(i for i in range(610,1401) if i%10==0 or (750<=i<=1400 and i%2==0))
DTYPE = np.dtype([('id','<i4'),('r','<f4'),('i','<f4')])
_cache = threading.local()

def _index(h):
    if not np.isfinite(h) or not 0 < h <= 1:
        raise ValueError('Invalid grid step')
    n = np.rint(BOX/h).astype(int)+1
    if np.max(np.abs((n-1)*h-BOX))>1e-6:
        raise ValueError('Spacing incompatible with domain')
    return n, np.array([1,n[0],n[0]*n[1]])

def _lookup(n):
    size = int(np.prod(n))
    if getattr(_cache,'length',0) != size:
        _cache.table = np.full(size,-1,dtype=np.int32)
        _cache.length = size
    return _cache.table

def _read(path, n):
    data = np.fromfile(path,dtype=DTYPE)
    if not len(data) or Path(path).stat().st_size != data.nbytes:
        raise ValueError(f"Empty or truncated snapshot {path}")
    i=data['id']
    if i[0]<0 or i[-1]>=int(np.prod(n)) or np.any(np.diff(i)<=0):
        raise ValueError(f"Snapshot IDs incompatible with grid {path}")
    if not (np.all(np.isfinite(data['r'])) and np.all(np.isfinite(data['i']))):
        raise ValueError(f"Invalid complex samples {path}")
    return data


def _faces(v,n,stride,look,full):
    """Keep possible zero faces. Each coordinate must straddle zero for
    some retained vertices. Use a tolerance wider than the tie displacement.
    Missing vertices get a null mask. Full mode bypasses the optimization.
    """
    idx=v['id']
    q=idx[:,None]//stride%n
    x,y=v['r'],v['i']
    bits=np.empty(len(idx)+1,dtype=np.uint8)
    bits[-1]=0
    eps=4.e-7
    bits[:-1]=((x>=-eps).astype(np.uint8) | ((x<=eps).astype(np.uint8)<<1) |
               ((y>=-eps).astype(np.uint8)<<2) | ((y<=eps).astype(np.uint8)<<3))
    faces=[]
    for d in range(3):
        i,j=(d+1)%3,(d+2)%3
        a=np.flatnonzero((q[:,i]<n[i]-1)&(q[:,j]<n[j]-1))
        start=idx[a]
        b=look[start+stride[i]]; c=look[start+stride[j]];e=look[start+stride[i]+stride[j]]
        if not full:
            f=(bits[a]|bits[b]|bits[c]|bits[e])==15
            a,b,c,e=a[f],b[f],c[f],e[f]
        faces.append((a,b,c,e))
    return q,faces

def cross(a,b):
    return a.real*b.imag-a.imag*b.real
def _trace(v,h,n,stride,q,faces):
    # Triangulate each square and solve for simultaneous real and imaginary zeros.
    idx=v['id']
    z=v['r'].astype(float)+1j*v['i']+(1.71e-7+2.19e-7j)
    A=[];B=[];P=[]
    for d,(a,b,c,e) in enumerate(faces):
        start=idx[a]
        for l,m,w in ((a,b,e),(a,e,c)):
            u=cross(z[m],z[w]);s=cross(z[w],z[l]);t=cross(z[l],z[m])
            ids=np.flatnonzero((l>=0)&(m>=0)&(w>=0)&(u*s>0)&(u*t>0))
            if len(ids)==0:continue
            p=(q[l[ids]]*u[ids,None]+q[m[ids]]*s[ids,None]+q[w[ids]]*t[ids,None])/(u+s+t)[ids,None]
            A.extend(np.where(p[:,d]<n[d]-1.5,start[ids],-1).tolist())
            B.extend(np.where(p[:,d]>.5,start[ids]-stride[d],-1).tolist())
            P.append(p)
    if not P:return [],[],1
    P=np.concatenate(P)*h+np.array([-40.,-30.,-55.])
    # Net crossing parity for a square with two opposite directed crossings is zero.
    # Drop this unresolved subface excursion, which can produce a four-edge cube.
    counts=defaultdict(list)
    for k,ab in enumerate(zip(A,B)):counts[ab].append(k)
    drop={k for g in counts.values() if len(g)>1 for k in g}
    if drop:
        keep=[i for i in range(len(A)) if i not in drop]
        A=[A[i] for i in keep];B=[B[i] for i in keep];P=P[keep]
    adj=defaultdict(list)
    for r,(a,b) in enumerate(zip(A,B)):
        adj[a].append(r);adj[b].append(r)
    ends=adj.pop(-1,[])
    bad=sum(len(ids)!=2 for ids in adj.values())
    if bad or len(ends)<2 or len(ends)%2:return [],[],max(bad,1)
    used=set();loops=[];lines=[]
    for first in ends+list(range(len(A))):
        if first in used:continue
        here=first;into=A[first] if B[first]<0 else B[first]
        nodes=[]
        while here not in used:
            used.add(here);nodes.append(here)
            if into<0:break
            r1,r2=adj[into]
            here=r2 if here==r1 else r1
            into=B[here] if A[here]==into else A[here]
        if A[first]<0 or B[first]<0:lines.append(P[nodes])
        else:loops.append(P[nodes])
    return lines,loops,0
def clean(p,closed):
    if closed:p=np.vstack([p,p[0]])
    l=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
    ids=np.r_[True,np.diff(l)>1e-10]
    p,l=p[ids],l[ids]
    return p,l
def extent(loop):
    p,l=clean(loop,True)
    return float(l[-1])

def _winding(data,n,stride,q,faces):
    # Oriented winding on full plaquettes without diagonals or fitted roots.
    idx=data['id']
    phi=np.angle((data['r']+1j*data['i']).astype(complex))
    start=[];end=[]
    for d,(a,b,c,e) in enumerate(faces):
        r=idx[a]
        ids=np.column_stack([a,b,e,c])
        full=np.all(ids>=0,axis=1)
        phase=phi[ids[full]]
        dif=np.roll(phase,-1,axis=1)-phase
        wraps=-np.rint(dif/(2*np.pi)).sum(axis=1)
        pick=wraps!=0
        v=r[full][pick]
        if len(v):
            # include real boundary terminals as separate nodes outside image
            w=q[a[full][pick],d]
            below=v-stride[d];above=v.copy()
            below[w==0]=-(v[w==0]+1)*3-d
            above[w==n[d]-1]=-(v[w==n[d]-1]+1)*3-d
            start.extend(below);end.extend(above)
    u,ij=np.unique([start,end],return_inverse=True)
    mat=coo_matrix((np.ones(len(start)),ij.reshape(2,-1)),shape=(len(u),len(u))).tocsr()
    ct,comp=connected_components(mat,directed=False);degree=np.bincount(ij.ravel())
    inside=[];boundaries=0;broken=0
    for i in range(ct):
        ok=comp==i
        if (u[ok]<0).any():
            terminal=ok & (u<0)
            if terminal.sum()!=2 or not np.all(degree[terminal]==1) or not np.all(degree[ok & ~terminal]==2):
                broken+=1
            boundaries+=1
        elif np.all(degree[ok]==2):inside.append(int(sum(ok)))
        else:broken+=1
    return dict(cycles=len(inside),edges=max(inside+[0]),open_components=boundaries,ambiguous=broken)
def measure(path,h,full=False):
    path=Path(path)
    n,stride=_index(h)
    data=_read(path,n)
    lookup=_lookup(n)
    lookup[data['id']]=np.arange(len(data),dtype=np.int32)
    try:
        xyz,faces=_faces(data,n,stride,lookup,full)
        lines,loops,bad=_trace(data,h,n,stride,xyz,faces)
        q=_winding(data,n,stride,xyz,faces)
    finally:
        lookup[data['id']]=-1
    ok=not bad and not q['ambiguous'] and q['cycles']==len(loops) and len(lines)==q['open_components']
    stat=dict(t=int(path.stem)/10.,nloops=len(loops),cycles=q['cycles'],nopen=len(lines),
      wopen=q['open_components'],bad=bad,ambiguous=q['ambiguous'],agree=int(ok),edges=q['edges'])
    if len(loops)==1 and ok:
        ring=loops[0]
        margin=np.min([ring-ORIGIN,BOX+ORIGIN-ring])
        g=min([cKDTree(l).query(ring)[0].min() for l in lines],default=np.nan)
        stat.update(gap=g,wall=margin,length=extent(ring))
    else:stat.update(gap='',wall='',length='')
    stat.update(open_length=sum(clean(l,False)[1][-1] for l in lines))
    return stat

def classify(rows,code='',ticks=TICKS):
    """Per-case assessment. Reject an incomplete trace, retain unresolved cases."""
    rows=list(rows)
    t,gap,wall,length,ol=[np.array([float(r[k]) if r[k]!='' else np.nan for r in rows])
                          for k in ('t','gap','wall','length','open_length')]
    if not np.array_equal(t,np.asarray(ticks)/10):
        raise ValueError('The required post-cutoff grid is incomplete or unordered')
    def col(k):
        return np.array([int(r[k]) for r in rows])
    nloop,nopen=col('nloops'),col('nopen')
    consistent=((col('bad')==0)&(col('ambiguous')==0)&(nloop==col('cycles'))&(nopen==col('wopen')))
    if not np.array_equal(consistent.astype(int),col('agree')):
        raise ValueError('Trace graph flags do not match the counts')
    agree=consistent&(nopen==1)
    single=agree&(nloop==1)
    zero=agree&(nloop==0)
    if np.any(single&(~np.isfinite(gap+wall+length)|(length<=0)|(gap<0))) or not np.isfinite(ol).all():
        raise ValueError('Missing geometry on resolved frame')
    j=np.flatnonzero(np.isfinite(gap))
    a=int(j[gap[j].argmin()]) if len(j) else None
    out=dict(code=code,verdict='unresolved',n_single=int(single.sum()),n_missing=int(zero.sum()),
             min_gap=float(gap[a]) if len(j) else '',min_margin=float(np.nanmin(wall)) if np.isfinite(wall).any() else '',
             t_min=float(t[a]) if len(j) else '',before_tail=int(bool(len(j)) and t[a]<130),
             t_before='',t_first='',before_gap='',before_wall='',length_ratio='',raw_diff='',rebound='')
    if single.all() and np.min(wall)>3:
        diff=float(np.mean(gap[t>=130])-np.min(gap))
        out.update(raw_diff=diff,rebound=diff if out["before_tail"] else "")
        if diff>=1 and out['before_tail']:out['verdict']='no_gap'
    if np.any(zero):
        i=np.flatnonzero(zero)[0]
        prev=np.flatnonzero(single[:i])
        if not len(prev):return out
        j=prev[-1]
        length_ratio=(ol[i]-ol[j])/length[j]
        out.update(t_before=t[j],t_first=t[i],before_gap=gap[j],before_wall=wall[j],length_ratio=length_ratio)
        end=np.searchsorted(t,t[i]+1.-1.e-9)
        ok=(single[:i].all() and j==i-1 and end<len(t) and zero[i:end+1].all() and gap[j]<=2 and wall[j]>3 and t[i]-t[j]<=1.00001 and length_ratio>=.5)
        if ok:out['verdict']='first_gap'
    return out

def replay(path,code=''):
    with Path(path).open(newline='') as f:
        return classify(csv.DictReader(f),code)

def report(folder,h,code,dest):
    """Read a completed run, write all frame measurements and return the verdict."""
    rows=[measure(Path(folder)/f'{tick:05d}.bin',h) for tick in TICKS]
    result=classify(rows,code)
    with Path(dest).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    assert replay(dest,code)==result
    return result

def _tests():
    # Two manufactured sparse fields, one isolated line with and without a
    # disjoint circular loop. Check both readers against both known counts.
    n,stride=_index(.5)
    line=np.indices((n[2],7,7)).reshape(3,-1)[::-1].T+[34,38,0]
    ring=np.indices((7,33,33)).reshape(3,-1)[::-1].T+[61,42,86]
    for expected,pts in enumerate((line,np.vstack([line,ring]))):
        ids=np.sort(pts@stride)
        x,y,z=(ids[:,None]//stride%n).T
        v=(x-37.314)+1j*(y-41.271)
        if expected:
            v=v*((np.hypot(x-77.21,y-58.19)-12.27)+1j*(z-89.3))
        a=np.empty(len(v),DTYPE)
        a['id']=ids;a['r']=v.real;a['i']=v.imag
        idx=_lookup(n)
        idx[ids]=np.arange(len(ids))
        try:
            for full in (False,True):
                q,f=_faces(a,n,stride,idx,full)
                L,K,bad=_trace(a,.5,n,stride,q,f)
                b=_winding(a,n,stride,q,f)
                assert len(L)==b['open_components']==1 and len(K)==b['cycles']==expected
                assert not (bad or b['ambiguous'])
        finally:
            idx[ids]=-1
    print('Line and ring controls passed with and without face screening.')
    def demo():
        return [dict(t=k/10,nloops=1,nopen=1,wopen=1,cycles=1,bad=0,agree=1,ambiguous=0,
                     wall=4.,length=50.,open_length=90.,gap=1.+.1*abs(k/10-102)) for k in TICKS]
    def gone(row):
        row.update(nloops=0,cycles=0,gap='',wall='',length='',open_length=135.)
    assert len(TICKS)==340
    rows=demo()
    assert classify(rows)['verdict']=='no_gap'
    rows[0]['wall']=2.99
    assert classify(rows)['verdict']=='unresolved'
    for row in rows:row.update(wall=4.,gap=1.)
    assert classify(rows)['verdict']=='unresolved'
    rows=demo()
    i=TICKS.index(1020)
    gone(rows[i])
    assert classify(rows)['verdict']=='unresolved'
    for row in rows[i:i+6]:gone(row)
    assert classify(rows)['verdict']=='first_gap'
    rows[i]['open_length']=110.
    assert classify(rows)['verdict']=='unresolved'
    rows[i]['open_length']=135.
    rows[i-1]['gap']=2.01
    assert classify(rows)['verdict']=='unresolved'
    rows[i-1]['gap']=1.
    rows[i+1].update(agree=0,bad=1)
    assert classify(rows)['verdict']=='unresolved'
    try:
        classify(rows[1:])
    except ValueError:
        pass
    else:
        raise AssertionError('Missing time accepted')
    print('Rebound, contact, persistence, transfer, graph and time controls passed.')

if __name__=='__main__':
    if sys.argv[1:]==['--test']:_tests()
    elif len(sys.argv)==5:
        _,folder,h,code,dest=sys.argv
        print(json.dumps(report(folder,float(h),code,dest)))
    elif len(sys.argv)==3:print(json.dumps(replay(*sys.argv[1:])))
    else:raise SystemExit('Use python topcheck.py FOLDER H CODE TRACE.csv or python topcheck.py TRACE.csv CODE')
