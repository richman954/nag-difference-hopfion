"""Observe positions, transverse gradients, and directions from the same cubic as the earlier run."""
import numpy as np
import hashlib
from scipy.spatial import cKDTree
from pathlib import Path
import prep as p
from features import _core
from observe import eg, stencil, gather
from tensors import metrics
from recover import H,root,record
S=Path('samples');S.mkdir(exist_ok=True)
def norm(v):return np.linalg.norm(v,axis=-1)
def dot(a,b):return (a*b).sum(-1)
def window(i):return (i+np.arange(30))%240
def nearest(x,line,lv):
    a,b=line[:-1],np.diff(line,axis=0)
    d=x[:,None]-a[None,:]
    u=np.clip(dot(d,b)/dot(b,b),0,1)
    d=b[None]*u[...,None]-d
    j=np.argmin(dot(d,d),axis=1)
    return d[np.arange(len(x)),j],lv[j]+np.diff(lv,axis=0)[j]*u[np.arange(len(x)),j,None]
def measure(v,h,guide=None):
    k=round(5/h);field=v[:,k:-k,k:-k,k:-k]
    q,J,sv,vel,seed=_core(field,h)
    x=q[:240];y=q[240:];rv=vel[:240];lv=vel[240:]
    node,ind=cKDTree(y).query(x)
    dr,linev=nearest(x,y,lv)
    rel=rv-linev
    s=seed[:240];pts,lo,w=stencil(field,s,h)
    lap=sum(gather(field,pts+d)+gather(field,pts-d)-2*w for d in np.eye(3,dtype=int))/h**2
    ft=.5j*(lap+(1-abs(w)**2)*w)
    u=(x-eg.origin)/h-lo
    val,grad=eg.interp(w.reshape(-1,4,4,4),u,h)
    D=np.stack([grad.real,grad.imag],axis=1)
    z=metrics(D,dr,rel)
    np.testing.assert_allclose(J[:240],z['J'],atol=1.e-10)
    np.testing.assert_allclose(sv[:240],z['s2'],atol=1.e-10)
    assert np.max(abs(val))<1.e-7
    start=np.argmin(np.mean(node[window(np.arange(240)[:,None])],axis=1))
    # Interpolate current at sixteen evenly spaced directions on a transverse circle.
    t=z['tangent']
    d1=np.cross(t,np.eye(3)[np.argmin(abs(t),axis=1)]);d1/=norm(d1)[:,None]
    d2=np.cross(t,d1)
    phi=np.arange(16)*2*np.pi/16
    n=d1[:,None,:]*np.cos(phi)[None,:,None]+d2[:,None,:]*np.sin(phi)[None,:,None]
    a=(x[:,None,:]+n).reshape(-1,3)
    _,low,vals=stencil(field,a,h)
    f,g=eg.interp(vals.reshape(-1,4,4,4),(a-eg.origin)/h-low,h)
    curr=(f.conj()[:,None]*g).imag
    en=.5*(abs(g)**2).sum(1)+.25*(1-abs(f)**2)**2
    return dict(x=x,seed=s,lo=lo,u=u,w=w,ft=ft,D=D,residual=abs(val),line=y,linev=lv,rv=rv,
                dr=dr,rel=rel,node_dr=y[ind]-x,start=start,h=h,
                radial=dot(curr.reshape(240,16,3),n),shell_energy=en.reshape(240,16),
                shell_density=(abs(f)**2).reshape(240,16),**z)
def save(name,src,h,expected='',refcase=None,t=None):
    path=S/(name+'.npz')
    digest=p.sha(src)
    if expected:assert digest==expected,(src,expected,digest)
    if path.exists():
        with np.load(path) as a:assert str(a['digest'])==digest
        return
    _,field=p.full(src,h)
    z=measure(field,h)
    if refcase:
        dest=p.P/('raw' if refcase[-1] in 'cf' else 'resolution')
        with np.load(dest/(refcase+'_ring.npz')) as data:
            k=list(data['t']).index(t)
            for a,b in [('xyz','x'),('J','J'),('A','A'),('s2','s2')]:
                np.testing.assert_allclose(data[a][k],z[b],atol=1.e-10,rtol=1.e-10)
    z.update(digest=digest,dt=.2 if name.split('_')[0][-1]=='c' else .1)
    np.savez_compressed(path,**z)
def load(n):
    with np.load(S/(n+'.npz'),allow_pickle=False) as f:return dict(f)
def archived(old):
    for r in p.read(p.R/'features.csv'):
        n=r['case'];b=n[:2]+n[-1];h=H[n[-1]]
        save(b+'_88',old/b/'at88.bin',h,r['at88'],n,88)
        save(n+'_104',old/n/'at104.bin',h,r['at104'],n,104)
def series():
    for m,h in H.items():
        for sign in 'pm':
            n='N1'+sign+'0'+m
            d=root/n
            assert (d/'complete').exists(),n
            for r in record(n):
                t=int(r['t'])
                if t==88:src=root/('base'+m)/'at88.bin';name='N1'+m+'_88'
                else:src=d/f'at{t}.bin';name=n+'_'+str(t)
                save(name,src,h,r['source'],n,t)
            save(n+'_kick',d/'at88.bin',h)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:archived(Path(sys.argv[1]))
    else:series()
