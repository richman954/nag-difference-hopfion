"""Four nested, sector-blind predictors. No late files read."""
import numpy as np
from scipy.spatial import cKDTree
idx=(np.arange(240)[:,None]+np.arange(30))%240
def windows(x):return np.asarray(x)[idx].mean(1)
def norm(x):return np.linalg.norm(x,axis=-1)
def err(a,b):return abs((np.asarray(a)-b+120)%240-120)
def shift(x,n):return np.roll(x,n,axis=0)
def snapshot(x,line,v,j48,sv,inner,outer):
    """Features for currents and geometry at one instant, using no past states."""
    gap,k=cKDTree(line).query(x)
    dr=line[k]-x
    center=x.mean(0)
    rad=norm(x-center)
    fwd=shift(x,-8)-x; back=x-shift(x,8)
    curvature=2*norm(np.cross(fwd,back))/(norm(fwd)*norm(back)*norm(fwd+back))
    geom=windows(np.column_stack([gap,1/gap,curvature,rad,abs(dr[:,0]),norm(dr[:,1:])]))
    rel=v[:240]-v[240:][k]
    closing=(dr*rel).sum(1)/gap
    project=norm(dr-50*rel)
    motion=windows(np.column_stack([norm(v[:240]),closing,project]))
    local=windows(np.column_stack([j48,np.log(sv),inner]))
    wide=windows(outer)
    return geom,motion,local,wide
def history(logj):
    if logj.shape!=(49,240):raise ValueError('Expected t=0 through 48')
    return windows(logj.T).T
def extract(data):
    assert np.array_equal(data['t'],np.arange(49))
    z=data['logj']
    parts=snapshot(data['x'],data['line'],data['v'],z[-1],data['sv'],data['inner'],data['outer'])
    return (*parts,history(z))
def hist_features(delta):
    """Delta shape = case, time increment, cyclic arc."""
    n,t,k=delta.shape
    assert t==48 and k==240
    sums=delta.sum(1)[:,:,None]
    tv=np.abs(delta).sum(1)[:,:,None]
    def centered(m):
        blocks=m.reshape(n,6,8,k).sum(2)
        return (blocks-blocks.mean(1,keepdims=True)).transpose(0,2,1)
    return sums,tv,np.concatenate([centered(delta),centered(abs(delta))],2)
def shuffle(z,parents,rep,mode):
    # A single field-wide time permutation per family, including all its siblings.
    assert mode in ('increments','levels')
    rng=np.random.default_rng(np.random.SeedSequence([620619,rep,int(mode=='levels')]))
    ids,inv=np.unique(parents,return_inverse=True)
    if mode=='increments':
        order=np.stack([rng.permutation(48) for _ in ids])[inv]
        delta=np.diff(z,axis=1)
        return np.take_along_axis(delta,order[:,:,None],axis=1)
    order=np.stack([np.r_[0,rng.permutation(47)+1,48] for _ in ids])[inv]
    return np.diff(np.take_along_axis(z,order[:,:,None],axis=1),axis=1)
def join(*blocks):return np.concatenate(blocks,axis=-1)
def models(features):
    a,b,inner,outer,z=features
    B=join(a,b); c=join(B,inner,outer)
    net,tv,ordered=hist_features(np.diff(z,axis=1))
    h=join(net,tv,ordered)
    return dict(A=a,B=B,C=c,D=join(c,h),Cnet=join(c,net),Ctv=join(c,tv),Cboth=join(c,net,tv),
        Cinner=join(B,inner),Dinner=join(B,inner,h),Ahist=join(a,h),Bhist=join(B,h))
def weights(families):
    ids,inv,count=np.unique(families,return_inverse=True,return_counts=True)
    return 1/count[inv]/len(ids)
def fit(x,y,w,query,penalty=.25):
    """Weighted intercept and ridge fit. Statistics computed on training data only."""
    assert len(y)>0 and x.ndim==query.ndim==2
    w=w/w.sum()
    mu=w@x; mean=w@y
    sc=np.sqrt(w@((x-mu)**2)).clip(1.e-10)
    z=(x-mu)/sc
    mat=z.T*w
    coef=np.linalg.solve(mat@z+np.eye(x.shape[1])*penalty,mat@(y-mean))
    return mean+(query-mu)@(coef/sc)
def predict(X,near,targets,fam,sector,fine,penalty=.25):
    """Joint outer validation schedule, separate complete cases per task."""
    n=len(X)
    result=np.full((n,2),np.nan)
    local=X[np.arange(n),near]
    for s in range(4):
        hold=sector==s
        train=(~fine)&(~hold)
        assert not set(fam[hold]).intersection(fam[train])
        keep=train&np.isfinite(targets[:,0])
        y=np.exp(-.5*(err(np.arange(240),targets[keep,0,None])/15)**2)
        w=np.repeat(weights(fam[keep]),240)
        f=fit(X[keep].reshape(len(w),-1),y.ravel(),w,X[hold].reshape(hold.sum()*240,-1),penalty)
        result[hold,0]=f.reshape(-1,240).argmax(1)
        keep=train&np.isfinite(targets[:,1])
        result[hold,1]=fit(local[keep],targets[keep,1],weights(fam[keep]),local[hold],penalty).clip(0.,1.)
    return result
def baseline(near,targets,fam,sector,fine):
    y=np.zeros_like(targets)
    for s in range(4):
        hold=sector==s
        train=~fine&~hold
        keep=train&np.isfinite(targets[:,0])
        y[hold,0]=np.argmin(weights(fam[keep])@err(np.arange(240),targets[keep,0,None]))
        keep=train&np.isfinite(targets[:,1])
        y[hold,1]=weights(fam[keep])@targets[keep,1]
    return {'TrainConstant':y,'Fixed225':np.column_stack([np.full(len(y),225.),y[:,1]]),
            'Nearest':np.column_stack([near,y[:,1]])}
def losses(pred,truth):
    a=err(pred[:,0],truth[:,0])
    return np.column_stack([a,np.where(np.isfinite(a),a<=15,np.nan),(pred[:,1]-truth[:,1])**2])
