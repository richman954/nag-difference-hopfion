"""Build single-frame and history measurements without reading any post-cutoff data."""
from simulate import *
import earlygrid as eg, tracking, energy
from scipy.spatial import cKDTree
import time
eg.n=np.array([0.,1.,0.]); eg.axes=np.stack([eg.n,[0,0,1]])
def frame(path,t,h):
    vox=eg.cores.read(path/f'{t*10:05d}.bin',h)
    lines,loops,bad=eg.cores.cores(vox,h)
    if bad or len(lines)!=1 or len(loops)!=1:raise ValueError(f'bad topology at {t}')
    seed=eg.seeds(loops[0],lines[0],h)
    q,J,sv,D,ok,err,res,missing=eg.project(vox,seed,h)
    assert ok.all() and missing==0
    return q,J,sv,D,seed
def gather(field,p):
    v=field[:,p[:,:,2],p[:,:,1],p[:,:,0]]
    return v[0].astype(float)+1j*v[1].astype(float)
def stencil(v,x,h):
    q=(x-eg.origin)/h
    low=np.floor(q).astype(int)
    p=low[:,None]+eg.offsets[None,:]
    assert np.all(p>=0) and np.all(p<np.array(v.shape[1:][::-1]))
    return p,low,gather(v,p)
def vel(v,seed,q,D,h):
    p,lo,w=stencil(v,seed,h)
    assert np.all(p>=1) and np.all(p+1<np.array(v.shape[1:][::-1]))
    lap=sum(gather(v,p+d)+gather(v,p-d)-2*w for d in np.eye(3,dtype=int))/h**2
    ft=.5j*(lap+(1-abs(w)**2)*w)
    z=(q-eg.origin)/h-lo
    fs,grad=eg.interp(w.reshape(-1,4,4,4),z,h)
    np.testing.assert_allclose(D,np.stack([grad.real,grad.imag],axis=1),atol=1e-10)
    assert abs(fs).max()<1.e-6
    wt,_=eg.interp(ft.reshape(-1,4,4,4),z,h)
    return eg.normal(D,-np.stack([wt.real,wt.imag],axis=1))
def norm(x):return np.linalg.norm(x,axis=-1)
def unit(x):return x/norm(x)[...,None]
def dot(x,y):return (x*y).sum(-1)
def tube(v,x,h,rad):
    tang=unit(np.roll(x,-3,0)-np.roll(x,3,0))
    n=unit(np.cross(tang,[1.,0,0]))
    b=np.cross(tang,n)
    a=np.arange(12)*np.pi/6
    direction=n[:,None,:]*np.cos(a)[:,None]+b[:,None,:]*np.sin(a)[:,None]
    y=(x[:,None,:]+rad*direction).reshape(-1,3)
    _,lo,w=stencil(v,y,h)
    f,d=eg.interp(w.reshape(-1,4,4,4),(y-eg.origin)/h-lo,h)
    rho=np.abs(f)**2
    current=(np.conj(f)[:,None]*d).imag
    flux=dot(current,direction.reshape(-1,3))
    phase=flux/np.maximum(rho,1.e-8)
    return np.stack([u.reshape(240,12).mean(1) for u in (rho,flux,phase/rad)],1)
def early(code,h):
    path=W/code
    assert sha(path/'state.bin')==(path/'early.done').read_text()
    rows=read(path/'diagnostics.csv')
    assert len(rows)==49 and float(rows[-1]['t'])==48
    drift=float(rows[-1]['energy'])/float(rows[0]['energy'])-1
    assert abs(drift)<.001
    xy=[];j=[];m=[]
    for t in range(49):
        q,J,sv,D,seed=frame(path,t,h)
        xy.append(q[:240]); j.append(J[:240]);m.append(sv[:240])
    _,v=energy.load(path/'state.bin',h)
    velocities=vel(v,seed,q,D,h)
    x=q[:240];line=q[240:]
    logj=tracking.sample(np.log(j),tracking.track(xy,48))
    gap=cKDTree(line).query(x)[0]
    np.savez_compressed(R/(code+'_early.npz'),t=np.arange(49),x=x,line=line,v=velocities,
       sv=sv[:240],logj=logj,inner=tube(v,x,h,1.5),outer=tube(v,x,h,3.5),
       digest=sha(path/'state.bin'),E0=float(rows[0]['energy']),drift=drift)
    print(code,'near',int(gap.argmin()),'drift',round(drift,7),flush=True)
def run(fine=False):
    for r in designs():
        if fine and r['case'] not in ['S0P0','S1P0','S2P0','S3P0']:continue
        code=r['case']+('f' if fine else '')
        if (R/(code+'_early.npz')).exists():continue
        while not (W/code/'early.done').exists():time.sleep(.5)
        early(code,.625 if fine else 5/7)
if __name__=='__main__':run('fine' in sys.argv)
