"""Energy-matched exterior ramps on the time-48 GP state, before any later observations."""
import hashlib
from pathlib import Path
import numpy as np
MODES={'pos':(15,1),'neg':(15,-1),'shift':(19,1),'early':(11,1),'reverse':(11,-1),'mild':(15,1),'remote':(11,1)}
def edge(n):
    q=np.ones(n);q[0]=q[-1]=.5
    return q
def load(path,h):
    nx,ny,nz=np.rint(np.array([80,75,90])/h).astype(int)+1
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
def emit(basepath,outpath,h,mode):
    assert Path(basepath).resolve()!=Path(outpath).resolve()
    a,v=load(basepath,h)
    e,link=diagnostic(v,h,True)
    x=np.arange(v.shape[-1])*h-40
    def theta(start,dose):
        t=np.clip((x-start)/(39-start),0,1)
        return dose*t**4*(35+t*(-84+t*(70-20*t)))
    def delta(start,dose):
        d=np.diff(theta(start,dose))
        return float(h*np.real(np.sum(link*(-np.expm1(1j*d)))))
    target=delta(15,4.6)
    if mode=='remote':
        return _remote(a,v,h,x,theta(15,3.45),e,target,delta(15,3.45),outpath)
    start,sign=MODES[mode]
    lo=0.;hi=8.
    assert target>0 and delta(start,hi*sign)>target
    for _ in range(56):
        mid=.5*(lo+hi)
        if delta(start,mid*sign)<target:lo=mid
        else:hi=mid
    dose={'pos':4.6,'mild':3.45}.get(mode,sign*(lo+hi)/2)
    rot=np.exp(1j*theta(start,dose));maxerr=0.;last=-np.inf
    for j,u in blocks(v):
        rho=u.real**2+u.imag**2
        mask=rho.min((0,1))<.76
        if mask.any():last=max(last,x[mask].max())
        q=u*rot
        b=v[:,j:j+len(q)]
        b[0],b[1]=q.real,q.imag
        assert np.array_equal(u[...,x<=start],b[0][...,x<=start]+1j*b[1][...,x<=start])
        maxerr=max(maxerr,float(np.max(abs(b[0].astype(float)**2+b[1].astype(float)**2-rho))))
    clearance=float(start-last)
    assert np.isfinite(clearance) and clearance>=8 and maxerr<3e-7
    a.tofile(outpath)
    del b,v,a
    a,v=load(outpath,h)
    E=diagnostic(v,h);err=abs((E-e)/target-1)
    assert abs(E-e-delta(start,dose))<1.e-6*target
    assert mode=='mild' or err<1e-6
    return dict(mode=mode,h=float(h),start=start,width=39-start,dose=dose,base_energy=e,energy=E,added_energy=E-e,target_added=target,rel_error=err,core_clearance=clearance,density_error=maxerr,sha256=sha256(outpath))

def _remote(a,v,h,x,mild,e,target,mild_delta,outpath):
    """Keep mild exactly above z=-15 and through x=11. Dose is extra phase amplitude."""
    nz,ny,nx=v.shape[1:]
    z=np.arange(nz)*h-55
    start=11.;width=12.
    # Include one unchanged node on the two artificial crop faces. All omitted
    # links there and all half-weighted face terms cancel in energy differences.
    low=int(np.searchsorted(x,start,'right'))-1
    top=int(np.searchsorted(z,-15,'left'))+1
    def gate(u):
        t=np.clip(u,0.,1.)
        return t**4*(35+t*(-84+t*(70-20*t)))
    gx=gate((x-start)/width)
    gy=np.cos(8*np.pi*np.arange(ny)*h/75)
    gz=gate((-15-z)/15)
    shape=gz[:top,None,None]*gy[None,:,None]*gx[None,None,low:]
    assert (shape[-1]==0).all() and (shape[:,:,0]==0).all()
    rot=np.exp(1j*mild)
    crop=v[:,:top,:,low:]
    local=(crop[0].astype(float)+1j*crop[1].astype(float))*rot[low:]
    def restricted(dose):
        q=local*np.exp(1j*dose*shape)
        return diagnostic((q.view(float).reshape(q.shape+(2,))).transpose(3,0,1,2),h)
    baseline=restricted(0.)
    def delta(dose):return mild_delta+(restricted(dose)-baseline)
    lo=0.;hi=2.
    assert mild_delta<target<delta(hi)
    for _ in range(34):
        mid=(lo+hi)/2
        if delta(mid)<target:lo=mid
        else:hi=mid
    dose=(lo+hi)/2
    predicted=delta(dose)
    del crop,local
    maxerr=0.;last=-np.inf
    for j,u in blocks(v):
        rho=u.real**2+u.imag**2
        mask=rho.min((0,1))<.76
        if mask.any():last=max(last,x[mask].max())
        q=u*rot
        count=max(0,min(len(q),top-j))
        if count:q[:count,:,low:]*=np.exp(1j*dose*shape[j:j+count])
        b=v[:,j:j+len(q)];b[0],b[1]=q.real,q.imag
        assert np.array_equal(u[...,x<=start],b[0][...,x<=start]+1j*b[1][...,x<=start])
        maxerr=max(maxerr,float(np.max(abs(b[0].astype(float)**2+b[1].astype(float)**2-rho))))
    clearance=float(start-last)
    assert np.isfinite(clearance) and clearance>=8 and maxerr<3e-7
    a.tofile(outpath)
    del b,v,a
    a,v=load(outpath,h)
    E=diagnostic(v,h);err=abs((E-e)/target-1)
    assert abs(E-e-predicted)<1.e-6*target and err<1.e-6
    return dict(mode='remote',h=float(h),start=start,width=width,dose=dose,base_energy=e,energy=E,added_energy=E-e,target_added=target,rel_error=err,core_clearance=clearance,density_error=maxerr,sha256=sha256(outpath))
