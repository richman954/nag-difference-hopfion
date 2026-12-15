"""Exact rational bounds for a minor of a local cubic interpolant.

This tests a recorded polynomial, not the unknown continuum field.
Coordinates are in mesh cells. Physical derivatives include 1/h = 2.
"""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import csv,sys
import numpy as np
NODES=(-1,0,1,2)

def basis(i):
    p=[F(1)]
    for j in NODES:
        if i==j:continue
        p=[(-j*x+y)/(i-j) for x,y in zip(p+[F()], [F()]+p)]
    return p
COEFF=[basis(i) for i in NODES]

def shift(poly,a):
    # Coefficients in powers of (t-a) by Horner translation.
    q=[poly[-1]]
    for constant in poly[-2::-1]:
        q=[x*a+y for x,y in zip(q+[F()],[F()]+q)]
        q[0]+=constant
    return q

def bound(patch,center,radius):
    if radius<=0:raise ValueError('Radius must be positive')
    # Tensor product Lagrange polynomial, translated exactly to center.
    a=np.array([F(float(x)) for x in patch.ravel()],dtype=object).reshape(4,4,4)
    for pos in range(3):
        b=np.array([shift(p,center[pos]) for p in COEFF],dtype=object)
        a=np.tensordot(a,b,axes=([0],[0]))
    mean=[];error=[]
    for j in range(3):
        v=[0,0,0];v[j]=1
        mean.append(2*a[tuple(v)])
        error.append(sum(2*k[j]*abs(a[k])*radius**(sum(k)-1)
                   for k in product(range(4),repeat=3) if k[j] and sum(k)>=2))
    return mean,error

def check(w,center,radius=F(1,128)):
    # Invert the largest central minor, then enclose I - B A(x) in row norm.
    u,s=bound(w.real,center,radius);v,t=bound(w.imag,center,radius)
    def det(i,j):return u[i]*v[j]-u[j]*v[i]
    i,j=max(combinations(range(3),2),key=lambda p:abs(det(*p)))
    d=det(i,j)
    if not d:return 'none',None
    q=max(abs(v[j])*(s[i]+s[j])+abs(u[j])*(t[i]+t[j]),
          abs(v[i])*(s[i]+s[j])+abs(u[i])*(t[i]+t[j]))/abs(d)
    return 'xyz'[i]+'xyz'[j],q

def run(folder):
    with (folder/'locked.csv').open() as f:rows=list(csv.DictReader(f))
    result=[]
    for row in rows:
        b=row['case']
        with np.load(folder/'raw'/(b+'_early.npz')) as a,np.load(folder/(b+'_patch.npz')) as data:
            for site in ('initial','projected'):
                label=(int(row[site])+14)%240
                center=[2*(F(float(x))-y)-int(i) for x,y,i in
                       zip(a['xyz'][48,label],[-40,-30,-55],data['lower'][label])]
                axes,q=check(data['w'][label],center)
                result.append(dict(case=b,site=site,label=label,axes=axes,
                     radius_cells='1/128',norm_bound_rounded=float(q) if q is not None else '',
                     certified=int(q is not None and q<1)))
    with (folder/'certificates.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=result[0],lineterminator='\n')
        w.writeheader();w.writerows(result)
    return result
if __name__=='__main__':run(Path(sys.argv[1]))
