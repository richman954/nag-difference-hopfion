"""Follow zeros of the complex field across triangular faces. No score or outcome data here."""
import numpy as np
from pathlib import Path
from collections import defaultdict
YSPAN=80
from functools import lru_cache

@lru_cache(maxsize=2)
def indexer(h):
    n=np.rint(np.array([80,YSPAN,80])/h).astype(int)+1
    assert max(abs((n-1)*h - np.array([80,YSPAN,80]))) < 1e-6, h
    return n, np.array([1,n[0],n[0]*n[1]]), np.full(np.prod(n),-1,np.int32)
def getfile(root,run,t):
    return Path(root)/run/('%05d.bin'%round(10*t))
def read(file,h=.5):
    v=np.fromfile(file,dtype=[('id','<i4'),('r','<f4'),('i','<f4')])
    assert len(v) and np.all(np.diff(v['id'])>0)
    assert v['id'][0]>=0 and v['id'][-1]<np.prod(indexer(h)[0])
    return v
def cross(a,b):
    return a.real*b.imag-a.imag*b.real
def cores(v,h=.5,flip=False):
    # Each crossing labels a face shared between adjacent grid cubes. A tiny displacement breaks exact grid ties.
    n,stride,look=indexer(h)
    idx=v['id']
    z=v['r'].astype(float)+1j*v['i']+(1.71e-7+2.19e-7j)
    look[idx]=np.arange(len(v),dtype=np.int32)
    q=(idx[:,None]//stride)%n
    A=[];B=[];P=[]
    for d in range(3):
        i,j=(d+1)%3,(d+2)%3
        a=np.flatnonzero((q[:,i]<n[i]-1)&(q[:,j]<n[j]-1))
        start=idx[a]
        b=look[start+stride[i]]; c=look[start+stride[j]];e=look[start+stride[i]+stride[j]]
        # Triangulate each square consistently, solving for a simultaneous zero of both real and imaginary parts.
        if flip: a,b,c,e=b,a,e,c
        for l,m,w in ((a,b,e),(a,e,c)):
            u=cross(z[m],z[w]);s=cross(z[w],z[l]);t=cross(z[l],z[m])
            ids=np.flatnonzero((l>=0)&(m>=0)&(w>=0)&(u*s>0)&(u*t>0))
            if len(ids)==0:continue
            p=(q[l[ids]]*u[ids,None]+q[m[ids]]*s[ids,None]+q[w[ids]]*t[ids,None])/(u+s+t)[ids,None]
            A.extend(np.where(p[:,d]<n[d]-1.5,start[ids],-1).tolist())
            B.extend(np.where(p[:,d]>.5,start[ids]-stride[d],-1).tolist())
            P.append(p)
    look[idx]=-1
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
