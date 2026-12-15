"""Build single-frame and history measurements without reading any post-cutoff data."""
from pathlib import Path
import numpy as np
import earlygrid as eg, tracking, energy
from scipy.spatial import cKDTree
import time
eg.n=np.array([0.,1.,0.]); eg.axes=np.stack([eg.n,[0,0,1]])
def frame(path,t,h):
    vox=eg.cores.read(path/f'{t*10:05d}.bin',h)
    lines,loops,bad=eg.cores.cores(vox,h)
    if bad or len(lines)!=1 or len(loops)!=1:raise ValueError(f'bad topology at {t}')
    seed=eg.seeds(loops[0],lines[0],h)
    seed=np.vstack([seed[:240],seed[248:-8]])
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
RAD=np.array([1.5,2.5,3.5,4.5])
TT=np.arange(0,49,8)
def splitcurr(j,rho,v,n):
    a=dot(j,n)
    b=a-rho*dot(v,n)
    return np.stack([a,b],axis=-1)
def sampletube(field,x,v,h,r):
    ahead=np.roll(x,-8,0)-x
    behind=x-np.roll(x,8,0)
    tang=unit(ahead+behind)
    curvature=2*(unit(ahead)-unit(behind))/(norm(ahead)+norm(behind))[:,None]
    n=unit(np.cross(tang,[1.,0,0]))
    b=np.cross(tang,n)
    a=np.arange(24)*np.pi/12
    normal=n[:,None,:]*np.cos(a)[:,None]+b[:,None,:]*np.sin(a)[:,None]
    y=(x[:,None,:]+r*normal).reshape(-1,3)
    _,lo,w=stencil(field,y,h)
    f,d=eg.interp(w.reshape(-1,4,4,4),(y-eg.origin)/h-lo,h)
    rho=(np.abs(f)**2).reshape(240,-1)
    current=(np.conj(f)[:,None]*d).imag.reshape(240,-1,3)
    side=1.-r*dot(curvature[:,None,:],normal)
    assert side.min()>0
    flux=splitcurr(current,rho,v[:,None,:],normal)
    # Integral over azimuth per unit of arc length divided by 2*pi*r.
    def summarize(step):
        j=flux[:,::step]; weight=side[:,::step,None]
        pair=np.stack([np.maximum(-j,0),np.maximum(j,0)],axis=3)
        return (pair*weight[...,None]).mean(1)
    return summarize(1),summarize(2),flux.mean(1),rho.mean(1),side.min()
def one(r,n,h):
    p=W/n
    assert sha(p/'state.bin')==read(R/(n+'_power.csv'))[0]['digest']
    xyz=[];times=[]
    for t in range(49):
        q,J,sv,D,seed=frame(p,t,h)
        x=q[:240];xyz.append(x)
        if t%8==0:
            _,v=energy.load(p/(f'at{t}.bin' if t!=48 else 'state.bin'),h)
            vel0=vel(v,seed,q,D,h)
            tubes=[sampletube(v,x,vel0[:240],h,rad) for rad in RAD]
            times.append([np.stack(a) for a in zip(*tubes)])
    u=tracking.track(np.stack(xyz),48)[TT]
    flow,half,angular,rho,margin=map(np.stack,zip(*times))
    def align(z):
        return tracking.sample(z.swapaxes(1,2),u).swapaxes(1,2)
    # Differential length of adjacent transported labels relative to one current label step.
    stretch=((np.roll(u,-1,axis=1)-np.roll(u,1,axis=1)+120)%240-120)/2
    assert stretch.min()>0 and np.min(align(flow))> -1e-6
    line=q[240:]
    gap,k=cKDTree(line).query(x)
    np.savez_compressed(R/(n+'_motion.npz'),t=TT,r=RAD,x=x,line=line,v=vel0,j=J[:240],sv=sv[:240],
        u=u,flow=align(flow),half=align(half),angular=align(angular),rho=align(rho),stretch=stretch,
        area_min=margin.min())
    print(n,gap.argmin(),round(gap.min(),4),round(margin.min(),4),flush=True)
def allcases(fine):
    for r,sign,n in names(fine):
        if (R/(n+'_motion.npz')).exists():continue
        while not (W/n/'early').exists():time.sleep(.5)
        one(r,n,.625 if fine else H)
if __name__=='__main__':allcases('fine' in sys.argv)
