"""Paired deficit and plateau tests for the placement versus dilution study."""
import numpy as np

def rms(v):
    return np.sqrt(np.mean(v*v,axis=-1))

def positive(z):
    return np.maximum(z,0.)

def plateau(response):
    """All times indexed from zero. Readout only tests persistence after classification."""
    r=np.array(response,dtype=float)
    if r.shape!=(101,240) or not np.all(np.isfinite(r)):
        raise ValueError('Need complete tracked history through 100')
    scale=max(rms(r[48:81]))
    m=r[81:89].mean(0)
    early=rms(r[81:97]-m).max()
    shift=rms(r[89:97].mean(0)-m)
    hold=rms(r[97:101]-m).max()
    out=dict(peak=scale,spread_unscaled=early,shift_unscaled=shift,hold_unscaled=hold)
    def norm(v):
        if scale>0:return v/scale
        return 0. if v==0. else np.inf
    out.update(spread=norm(early),shift=norm(shift),hold=norm(hold),
               level=norm(rms(m)),t100=norm(rms(r[-1])))
    for name,k in [('strict',.5),('base',1.),('loose',2.)]:
        ok=(early<=.10*k*scale and shift<=.05*k*scale)
        out[name]=int(ok)
        out[name+'_persists']=int(ok and hold<=.10*k*scale)
    return out

def densest(profile,width=30):
    """Largest share in one fixed cyclic arc, after integration over time."""
    if profile.shape!=(240,) or (profile<0).any() or not np.isfinite(profile).all():
        raise ValueError('Expected one nonnegative label profile')
    total=profile.sum()
    if not total:return dict(start='',share='',mass=0.)
    arcs=np.convolve(np.r_[profile,profile[:width-1]],np.ones(width),'valid')
    i=int(np.argmax(arcs))
    return dict(start=i,share=arcs[i]/total,mass=arcs[i]/240)

def accum(y,start,stop):
    return np.trapezoid(y[start:stop+1],axis=0)

def cost(tracked):
    d=tracked[46:49].mean(axis=0)-tracked
    loss=positive(d)
    np.testing.assert_allclose(loss,.5*(d+abs(d)),rtol=0,atol=1e-14)
    return loss

def ratio(x,y):
    return 100*x/y if y!=0 else ''

def compare(x,y,lo,hi,masks):
    delta=x-y
    more=accum(positive(delta),lo,hi)
    less=accum(positive(-delta),lo,hi)
    d=more-less
    a=accum(x,lo,hi).mean()
    b=accum(y,lo,hi).mean()
    assert abs(d.mean()-(a-b))<1e-12
    parts={f'part_{k}':d[m].sum()/240 for k,m in masks.items()}
    assert abs(sum(parts.values())-(a-b))<1e-12
    z=delta[lo:hi+1].mean(1)
    return dict(diff=a-b,pct=ratio(a-b,b),additional=more.mean(),avoided=less.mean(),
                **parts,left=z[:-1].sum(),right=z[1:].sum(),
                alternate=np.trapezoid(z[::2],dx=2) if (hi-lo)%2==0 else '')
