"""Early-only measurements on the common physical box with configurable spatial step.

readcase reads exactly integer snapshots 0 through 60. The velocities use central
differences at times 1 through 59 and thus do not use a later label. match assumes
the caller has held initial curves, smooth background, and numerical mesh fixed.
"""
from pathlib import Path
import math
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import uniform_filter1d
import earlygrid_cores as cores

n=np.array([.5,math.sqrt(.75),0.])
B=240
origin=np.array([-40.,-30.,-55.])
axes=np.stack([n,[0,0,1]])
offsets=np.indices((4,4,4)).reshape(3,-1).T-1
# Lagrange basis on -1, 0, 1, 2 in grid units
poly=np.linalg.inv(np.vander(np.arange(-1.,3.),4,increasing=True))
def interp(data,z,h):
    a,b,c=z.T
    def basis(x):
        one=np.ones_like(x);X=np.stack([one,x,x*x,x*x*x],1)
        d=np.stack([one*0,one,2*x,3*x*x],1)
        return X@poly,d@poly/h
    x,dx=basis(a);y,dy=basis(b);w,dw=basis(c)
    def apply(p,q,r):return np.einsum('pi,pj,pk,pijk->p',p,q,r,data,optimize=False)
    return apply(x,y,w),np.stack([apply(dx,y,w),apply(x,dy,w),apply(x,y,dw)],1)
def box(v,x,h):
    q=(x-origin)/h;low=np.floor(q).astype(int)
    N=np.rint(np.array([80,80,80])/h).astype(int)+1
    assert np.all(low>=1) and np.all(low<N-2)
    stride=np.array([1,N[0],N[0]*N[1]])
    nodes=(low@stride)[:,None]+(offsets@stride)
    ids=v['id'];loc=np.searchsorted(ids,nodes).clip(max=len(ids)-1)
    ok=ids[loc]==nodes
    val=v['r'].astype(float)+1j*v['i'].astype(float)
    a=val[loc]
    assert ok.all(), 'Missing outer corners. Increase the density cutoff when saving the early snapshots.'
    return a.reshape(-1,4,4,4),q-low,ok
def project(v,x,h):
    a,u,ok=box(v,x,h);q=u.copy()
    for j in range(4):
        w,d=interp(a,q,h)
        D=np.stack([d.real,d.imag],1)
        if j<3:
            rhs=-np.stack([w.real,w.imag],1)
            q+=normal(D,rhs)/h
    loc=x+(q-u)*h
    mag=np.linalg.norm(np.cross(d.real,d.imag),axis=1)
    sv=np.linalg.svd(D,compute_uv=False)
    assert np.max(np.abs(sv[:,0]*sv[:,1]-mag))<1e-10
    dx=np.linalg.norm(loc-x,axis=1)
    assert dx.max()<.2 and np.abs(w).max()<1.e-7
    return loc,mag,sv[:,1],D,ok.all(axis=1),float(dx.max()),float(np.abs(w).max()),int((~ok).sum())
def normal(D,y):
    W=D.transpose(0,2,1)
    return (W@np.linalg.solve(D@W,y[:,:,None]))[:,:,0]
def seeds(r,l,h):
    p,s=cores.clean(r,True)
    # Set the origin of arclength by crossing the positive transverse ray.
    center=np.average((p[1:]+p[:-1])/2,axis=0,weights=np.diff(s))
    x,y=(axes@(p-center).T)
    area=np.dot(x[:-1],y[1:])-np.dot(x[1:],y[:-1])
    if area<0:
        p=p[::-1];s=s[-1]-s[::-1];x=x[::-1];y=y[::-1]
    ii=np.flatnonzero((y[:-1]<=0)&(y[1:]>0)&(x[:-1]>0))
    assert len(ii)==1
    i=ii[0];z0=s[i]-y[i]*(s[i+1]-s[i])/(y[i+1]-y[i])
    u=(z0+np.arange(B)*s[-1]/B)%s[-1]
    ring=np.array([np.interp(u,s,v) for v in p.T]).T
    p,s=cores.clean(l,False)
    steps=round((s[-1]-4)/.25)
    line=np.array([np.interp(np.linspace(2,s[-1]-2,steps+1),s,v) for v in p.T]).T
    return np.vstack([ring,line])
def arcs(mask,L=1):
    if mask.all():return [np.ones_like(mask,dtype=bool)]
    n=mask.size; j=np.arange(n);start,=np.where(mask&~np.roll(mask,1));end,=np.where(~mask&np.roll(mask,1))
    return [(j-s)%n<m for s in start if (m:=((end-s)%n).min())>=L]
def filled(block,n):
    return np.logical_or.reduce(block) if block else np.zeros(n,dtype=bool)

def _snapshot(folder,t,h):
    if not (0 <= t <= 60 and int(t)==t):
        raise ValueError(f'Outside integer measurement window at {t}')
    return cores.read(Path(folder)/('%05d.bin'%int(10*t)),h)

def _trace(v,t,h):
    line,loops,bad=cores.cores(v,h,False)
    if bad or len(line)!=1 or len(loops)!=1:
        raise ValueError(f'Expected one loop and one line at {t}, got {len(loops)} loops, {len(line)} lines and bad={bad}.')
    q,m,sv,D,ok,dx,res,missing=project(v,seeds(loops[0],line[0],h),h)
    assert not missing and ok.all() and np.all(m>0) and np.all(sv>0)
    return q,m,sv,D,dx,res

def frame(folder,t,h=.5):
    """Return 240 ordered core positions, their J and smaller gradient singular value."""
    q,m,sv,*_=_trace(_snapshot(folder,t,h),t,h)
    return q[:B],m[:B],sv[:B]

def _hist(J):
    # Trailing 11-sample slopes of J at each position at t=10..60.
    S=np.lib.stride_tricks.sliding_window_view(J,11,axis=0)@np.arange(-5,6)/110.
    R=uniform_filter1d(S,7,axis=1,mode='wrap')
    down=np.stack([filled(arcs(x<-.0002,8),B) for x in R])
    return (S<0).mean(1),down.mean(1)

def readcase(folder,h=.5):
    """Read one unpulsed trajectory. Returns only scalars and arrays for easy NPZ export."""
    cache={}
    def f(t):
        if t not in cache:cache[t]=_snapshot(folder,t,h)
        return cache[t]
    rows=[];vel=[]
    for t in range(61):
        v=f(t)
        q,m,sv,D,dx,res=_trace(v,t,h)
        d,idx=cKDTree(q[B:]).query(q[:B])
        i=int(d.argmin());j=int(B+idx[i]);pair=q[[i,j]]
        g=(pair[0]-pair[1])/d[i]
        rows.append((q[:B],m[:B],sv[:B],i,d[i],q[j],dx,res))
        if 1<=t<=59:
            w=[]
            for time0 in (t-1,t+1):
                data,u,mask=box(f(time0),pair,h)
                assert mask.all()
                w.append(interp(data,u,h)[0])
            dt=(w[1]-w[0])*.5
            V=normal(D[[i,j]],-np.stack([dt.real,dt.imag],axis=1))
            vel.append([-g@(V[0]-V[1]),-n@(V[0]-V[1])])
        cache.pop(t-1,None)
    keys=('xyz','J','sigma','near','gap','line_near','max_shift','residual')
    out={k:np.stack(x) for k,x in zip(keys,zip(*rows))}
    vel=np.asarray(vel)
    raw,smooth=_hist(out['J'])
    out.update(h=float(h),t=np.arange(61),vel=vel,closure=vel[:,0],transverse=vel[:,1],
               raw=raw,smooth=smooth,logs=np.log(out['J']).mean(1))
    return out

def _rms(x):
    return np.sqrt((x*x).mean(axis=0))

def features(a):
    """Summaries that can also be passed to the previously specified baseline fit."""
    J=a['J'];v=a['vel'];logs=np.log(J).mean(1)
    assert J.shape==(61,240) and v.shape==(59,2) and a['gap'].shape==(61,)
    raw,width=_hist(J)
    d=dict(early_c=v[:50,0].mean(),early_t=v[:50,1].mean(),closure=v[-9:,0].mean(),
           transverse=v[-9:,1].mean(),gap=a['gap'][-1],logJ_slope=np.arange(-5,6)@logs[-11:]/110,
           level=logs[-11:].mean(),breadth=raw[-1],retained=width[-1],
           early_width=width[:39].mean(),early_log=logs[10:49].mean())
    return {k:float(value) for k,value in d.items()}

def match(a,b):
    """Reproduce the inherited pair thresholds. Caller enforces the common design.

    strict (passes) uses velocity, gap, trend, level and final extents. extended
    (history) additionally caps the two extent curves pointwise at t=10..48.
    full_history extends this cap to t=60. All are on unperturbed states.
    """
    if 'h' in a and 'h' in b:assert abs(a['h']-b['h'])<1e-10
    r,s=features(a),features(b)
    log1,log2=(np.log(z['J']).mean(1) for z in (a,b))
    diff=a['vel']-b['vel'];late=diff[-9:];dist=a['gap']-b['gap']
    full=_rms(diff);recent=_rms(late);mu=abs(late.mean(0))
    dg=lambda k:abs(r[k]-s[k])
    rel=dg('logJ_slope')/max(1.e-15,abs(r['logJ_slope']),abs(s['logJ_slope']))
    err=[full.max()/.01,recent.max()/.01,mu.max()/.003,_rms(dist)/.065,abs(dist[-1])/.065,
        dg('logJ_slope')/.0004,rel/.15,dg('level')/.015,dg('breadth')/.05,dg('retained')/.05]
    neg=max(r['logJ_slope'],s['logJ_slope'])<0
    ok=max(err)<=1+1e-10 and neg
    dr,dw=np.abs(np.array(_hist(a['J']))-np.array(_hist(b['J'])))
    pre=max(dr[:39].max(),dw[:39].max());total=max(dr.max(),dw.max())
    ext=ok and pre<=.05+1.e-10
    flags=dict(strict=int(ok),passes=int(ok),extended=int(ext),history=int(ext),
               full_history=int(ok and total<=.05+1.e-10),declining=int(neg),
               velocity=int(max(err[:3])<=1+1e-10),separation=int(max(err[3:5])<=1+1e-10),
               severity=int(max(err[5:8])<=1+1e-10 and neg),extent=int(max(err[8:])<=1+1e-10))
    metrics=dict(mean_diff=mu.max(),rms_c=full[0],rms_t=full[1],late_rms=recent.max(),peak_v=abs(diff).max(),
        gap_rms=_rms(dist),gap60=abs(dist[-1]),gap_peak=abs(dist).max(),logJ_slope_diff=dg('logJ_slope'),
        relative=rel,level_diff=dg('level'),logJ_rms=_rms(log1-log2),logJ_max=abs(log1-log2).max(),
        breadth=dg('breadth'),retained=dg('retained'),width_rms=_rms(dw),worst_ratio=max(err),
        pre_max=pre,full_max=total,raw_max=dr.max(),smooth_max=dw.max(),
        raw_pre_max=dr[:39].max(),smooth_pre_max=dw[:39].max())
    return {**flags,**{k:float(v) for k,v in metrics.items()}}
