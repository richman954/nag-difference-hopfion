from trials import *
import select_arc, tracking
C=np.array([-29.,-14.5,23.5]);R=3.5
def setting(code):
    return int(code[2:4]),(-1 if code[1] in ('m','n','l') else 1),(.00007 if code[1]=='l' else .003)
def emit(path,to,h,sign,target,center=C,radius=R):
    a,v=energy.load(path,h);e=energy.diagnostic(v,h)
    ci=(center-eg.origin)/h
    lo=np.floor(ci-radius/h).astype(int)-1;hi=np.ceil(ci+radius/h).astype(int)+2
    assert min(lo)>0 and min(np.array(v.shape[1:][::-1])-hi)>0
    x,y,z=[np.arange(i,j)-k for i,j,k in zip(lo,hi,ci)]
    r2=(x**2+y[None,:,None]**2+z[:,None,None]**2)*h*h
    shape=np.clip(1-r2/radius**2,0.,1.)
    slab=v[(slice(None),*tuple(slice(i,j) for i,j in zip(lo,hi))[::-1])]
    u=slab[0].astype(float)+1j*slab[1].astype(float)
    base=energy.diagnostic(slab,h)
    low=np.argwhere(v[0]**2+v[1]**2<.76)
    clearance=np.linalg.norm((low[:,::-1]-ci)*h,axis=1).min()-radius
    # A prior pulse can depress density without creating a vortex. The driver checks both actual zero curves on every launch.
    def step(m):
        q=u*np.exp(1j*(sign*m)*mode)
        slab[0]=q.real;slab[1]=q.imag
        return energy.diagnostic(slab,h)-base
    for n in range(150):
        power=4.+1e-7*n;mode=shape**power
        left=0.;right=1.;best=(1.,0)
        while step(right)<=target and right<2.5:right*=1.25
        assert step(right)>target
        for _ in range(46):
            mid=.5*(left+right);value=step(mid);best=min(best,(abs(value-target),mid))
            if value<target:left=mid
            else:right=mid
        if best[0]<target*4.6e-7:break
    assert best[0]<target*4.6e-7
    dose=best[1];step(dose)
    assert np.array_equal(slab[0][shape==0],u.real[shape==0]) and np.array_equal(slab[1][shape==0],u.imag[shape==0])
    err=np.max(abs(slab[0].astype(float)**2+slab[1].astype(float)**2-abs(u)**2))
    assert err<3.e-7
    a.tofile(to)
    added=energy.diagnostic(v,h)-e
    assert abs(added/target-1)<.49e-6
    return dict(added=added,target=target,phase=sign*dose,radius=radius,center=center.tolist(),power=power,
        clearance=clearance,density_error=err,state_in=sha(path),state_pulse=sha(to),energy_before=e)
