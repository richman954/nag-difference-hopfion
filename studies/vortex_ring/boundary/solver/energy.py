"""Energy-matched exterior ramps on the time-48 GP state, before any later observations."""
import hashlib
from pathlib import Path
import numpy as np
MODES={'pos':(15,1),'neg':(15,-1),'shift':(19,1),'early':(11,1),'reverse':(11,-1),'mild':(15,1),'remote':(11,1)}
def edge(n):
    q=np.ones(n);q[0]=q[-1]=.5
    return q
def load(path,h):
    nx,ny,nz=np.rint(np.array([80,80,80])/h).astype(int)+1
    a=np.fromfile(path,dtype=np.float32).reshape(2,nz,ny,((nx+17)//16)*16)
    return a,a[...,1:nx+1]
def blocks(v):
    for j in range(0,v.shape[1],6):
        r,b=v[:,j:j+6]
        yield j,r.astype(float)+1j*b.astype(float)
def diagnostic(v,h,links=False):
    """Grid Hamiltonian, with trapezoidal weights at reflecting boundaries."""
    nz,ny,nx=v.shape[1:];wz,wy,wx=map(edge,(nz,ny,nx))
    zprev=None;ke=pe=0.;a=np.zeros(nx-1,complex)
    for j,u in blocks(v):
        w=wz[j:j+len(u)]
        rho=u.real**2+u.imag**2
        pe+=np.einsum('zyx,z,y,x->',(rho-1)**2,w,wy,wx)
        ke+=np.einsum('zyx,z,y->',abs(np.diff(u,axis=2))**2,w,wy)
        ke+=np.einsum('zyx,z,x->',abs(np.diff(u,axis=1))**2,w,wx)
        ke+=np.einsum('zyx,y,x->',abs(np.diff(u,axis=0))**2,wy,wx)
        if zprev is not None:ke+=np.einsum('yx,y,x->',abs(u[0]-zprev)**2,wy,wx)
        zprev=u[-1].copy()
        if links:a+=np.einsum('zyx,z,y->x',np.conj(u[:,:,:-1])*u[:,:,1:],w,wy)
    e=float(ke*h/2+pe*h**3/4)
    return (e,a) if links else e
def sha256(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
