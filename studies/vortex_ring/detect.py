"""Pre-cutoff detector, with local-in-time velocity and two separate moving frames."""
from trials import *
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
def run(c):
    dest=raw/(c+'_flow.npz')
    if dest.exists():return
    a=get(c,'early');m=metadata(c);d=rd/c
    base=c[-1]=='U';h,psi,_=meter.inputs(d,a)
    arcs=m['arcs'];assert select_arc.select(a)[0]==arcs['O']
    if not base:ref=get(c[:-1]+'U','flow')
    lo,hi=np.loadtxt(d/'bounds',dtype=int).T;origin=eg.origin+h*lo
    assert np.array_equal(a['t'],np.arange(61))
    times=np.arange(240,301)/5
    p=a['xyz']-origin;j=times.astype(int);frac=(times-j)[:,None,None]
    q=p[j]*(1-frac)+p[np.minimum(60,j+1)]*frac
    J,pos,vel,err=map(np.stack,zip(*(project_rhs(psi[i],q[i],h) for i in range(61))))
    assert max(err)<.04
    label=tracking.track(pos,0)
    w=np.stack([arcweights(label,arcs[s],30) for s in ('O','N','A','F')]+[np.ones_like(label)],axis=1)
    flow=[];common=[];dense=[];bins=[]
    def integrate(y,wt):
        z=np.einsum('sk,rkd->srd',wt,y)
        assert np.nanmin(z[:,:,2])>0
        return z
    for i,t in enumerate(times):
        try:
            y=local(h,psi[i],pos[i],vel[i],64)
        except InvalidRadius as e:
            print(c,t,'exclude r=4, limit',e)
            y=np.full((3,240,len(names)),np.nan)
            y[:2]=local(h,psi[i],pos[i],vel[i],64,(2.,3.))
        flow.append(integrate(y,w[i]))
        bins.append(y[1,:,:3])
        fix=y if base else local(h,psi[i],ref['pos'][i],ref['vel'][i],64)
        common.append(integrate(fix,w[i] if base else ref['w'][i]))
        high=local(h,psi[i],pos[i],vel[i],128,(3.,))
        dense.append(integrate(high,w[i])[:,0])
        if i==0:
            z=local(h,psi[i][::-1]*np.array([-1.,1.])[:,None,None,None],pos[i],vel[i],64)
            np.testing.assert_allclose(y,z,atol=1e-12,rtol=1e-12)
            if not base:np.testing.assert_allclose(flow[i],ref['moving'][i],atol=1e-11,rtol=1e-12)
    data=dict(t=times,moving=flow,common=common,dense=dense,err=err,J=tracking.sample(np.log(J),label),bins=np.array(bins,dtype='f4'),label=label.astype('f4'))
    if base:data.update(pos=pos,vel=vel,w=w)
    np.savez_compressed(dest,**data)
    print('measured',c,max(err),flush=True)
    if os.getenv('DIST_KEEP')!='1':(d/'crop.bin').unlink()
if __name__=='__main__':
 for c in sys.argv[1:]:run(c)
