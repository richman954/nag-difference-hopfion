"""Pre-cutoff detector, with local-in-time velocity and two separate moving frames."""
from setup import *
import tracking, select_arc, meter
from localmeter import local,names,InvalidRadius
from scipy.ndimage import laplace
def project_rhs(a,q,h):
    u=a[0].astype(float)+1j*a[1].astype(float)
    f=.5j*(laplace(u)/h**2+(1.-abs(u)**2)*u)
    x=q/h
    i=np.floor(x).astype(int)
    for j in range(4):

        k=(i[:,None,:]+eg.offsets[None,:,:]).reshape(len(i),4,4,4,3)
        index=tuple(k[...,j] for j in (2,1,0))
        assert (k>0).all() and (k<np.array(u.shape)[::-1]-1).all()
        z,d=eg.interp(u[index],x-i,h);A=np.stack((d.real,d.imag),axis=1)
        if j<3:x=x+eg.normal(A,-np.stack((z.real,z.imag),axis=1))/h
    dz,_=eg.interp(f[index],x-i,h)
    assert np.max(abs(z))<1e-7
    return np.linalg.norm(np.cross(d.real,d.imag),axis=1),x*h,eg.normal(A,-np.stack((dz.real,dz.imag),axis=1)),np.max(np.linalg.norm(x*h-q,axis=1))
def arcweights(index,k,n):
    # Integrate overlap with unit bins about each integer label, including the seam.
    rel=(index-k+120)%240-120
    left=.5*(rel[:,(k-1)%240]+rel[:,k])
    right=.5*(rel[:,(k+n-1)%240]+rel[:,(k+n)%240])
    mid=k+.5*(left+right)
    dist=(np.arange(240)[None,:]-mid[:,None]+120)%240-120
    hh=(right-left)[:,None]/2
    w=np.clip(np.minimum(hh,dist+.5)-np.maximum(-hh,dist-.5),0,1)
    assert np.allclose(w.sum(1),right-left) and (w.sum(1)>0).all()
    return w
