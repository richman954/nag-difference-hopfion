"""Sharp-surface cross-check for the moving ring. All coordinates are local xyz.
psi is stored in time, component, z, y, x order. No late state is accepted.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates

def dot(x,y):
    return np.einsum('...i,...i->...',x,y)

def unit(x):
    m=np.sqrt(dot(x,x))
    if np.min(m)<1e-9:raise ValueError('Degenerate ring or reference frame')
    return x/m[...,None]

def separation_limit(p,tangent):
    """Test the offset against the other sampled points of the same ring.
    If d joins two points, |d-r n|^2-r^2 >= |d|^2-2r|d_perp|.
    A positive margin retains the original point as nearest in that pair.
    """
    d=p[:,None,:]-p[None,:,:]
    sq=dot(d,d)
    np.fill_diagonal(sq,np.inf)
    if sq.min()<1e-16:return 0.
    off=d-dot(d,tangent[:,None,:])[...,None]*tangent[:,None,:]
    return float(np.min(sq/np.maximum(1.e-16,2*np.sqrt(dot(off,off)))))

def link_fields(h,frame):
    a,b=np.asarray(frame,dtype=float)
    out=[a*a+b*b]
    for dim in (2,1,0): # physical x,y,z
        x,y=np.moveaxis(a,dim,0),np.moveaxis(b,dim,0)
        out.append(np.moveaxis((x[:-1]*y[1:]-x[1:]*y[:-1])/h,0,dim))
    return out

def evaluate(fields,world,h):
    # The vector components are each stored at the midpoint of their own edge.
    idx=np.moveaxis(world[...,::-1],-1,0)/h
    def at(a):
        z=map_coordinates(a,idx,order=1,prefilter=False,mode='constant',cval=np.nan)
        if not np.isfinite(z).all():raise ValueError('Shell exceeds the archived field window')
        return z
    rho=at(fields[0]);j=[]
    for d in range(3):
        idx[2-d]-=.5
        j.append(at(fields[1+d]))
        idx[2-d]+=.5
    return rho,np.stack(j,-1)

def measure(h,psi,q,radii=(2.,3.,4.),nphi=64,order=2):
    """Time means over 56..60 by trapezoid, ring arc by Gauss, angle by midpoints.
    Requires archived 48..60 positions and field windows sampled every 0.2.
    Does not alter the input arrays. Returns one dictionary per tube radius.
    """
    if len(psi)!=61 or len(q)!=61 or q.shape[-1]!=3 or psi.shape[1]!=2:
        raise ValueError('Expected a 48..60 input sampled every 0.2')
    u,w=np.polynomial.legendre.leggauss(order)
    n=q.shape[1];s=np.arange(n+1)
    su=(np.arange(n)[:,None]+.5*(u+1)).ravel()
    wt=np.tile(.5*w,n)
    t=np.linspace(48,60,61)
    qt=CubicSpline(t,q)(t[40:],1)
    sc=CubicSpline(s,np.asarray(q)[40:,s%n],axis=1,bc_type='periodic')
    speed=CubicSpline(s,qt[:,s%n],axis=1,bc_type='periodic')(su)
    c,d,e=sc(su),sc(su,1),sc(su,2)
    T=unit(d);ds=np.sqrt(dot(d,d))
    K=(e-dot(e,T)[...,None]*T)/(ds[...,None]**2)
    maxcurv=float(max(np.sqrt(dot(K,K)).max(),
              np.max(np.linalg.norm(np.cross(sc(s[:-1],1),sc(s[:-1],2)),axis=-1)
                      /np.linalg.norm(sc(s[:-1],1),axis=-1)**3)))
    limit=min(separation_limit(z,tan) for z,tan in zip(q[40:],unit(sc(s[:-1],1))))
    if max(radii)>=limit or max(radii)*maxcurv>=1:
        raise ValueError(f'Possible folded or overlapping surface, limits {limit}, {1/maxcurv}')
    # A plane normal fixes only the origin of the periodic angle.
    area_axis=unit(np.sum(np.cross(c-c.mean(1,keepdims=True),d)*wt[None,:,None],axis=1))
    X=unit(np.cross(T,area_axis[:,None,:]));Y=np.cross(T,X)
    angle=(np.arange(nphi)+.5)*2*np.pi/nphi
    cos=np.cos(angle)[None,:,None];sin=np.sin(angle)[None,:,None]
    sums=np.zeros((len(radii),11))
    for j in range(21):
        field=link_fields(h,psi[40+j])
        normal=cos*X[j,:,None,:]+sin*Y[j,:,None,:]
        bend=dot(K[j,:,None,:],normal)
        vn=dot(speed[j,:,None,:],normal)
        for k,r in enumerate(radii):
            dA=(2*np.pi*r/nphi)*(ds[j]*wt)[:,None]*(1-r*bend)
            rho,current=evaluate(field,c[j,:,None,:]+r*normal,h)
            lab=dot(current,normal)
            move=-rho*vn
            def split(a):
                return [np.sum(dA*np.maximum(-a,0)),np.sum(dA*np.maximum(a,0))]
            row=split(lab+move)+split(lab)+split(move)+split(-vn)
            row+=[np.sum(dA),np.sum(dA*lab),np.sum(dA*move)]
            sums[k]+=np.asarray(row)*(.5 if j in (0,20) else 1.)/20
    names='inward outward lab_in lab_out motion_in motion_out uniform_in uniform_out area lab_net motion_net'.split()
    ans=[]
    for r,row in zip(radii,sums):
        out=dict(radius=float(r),**dict(zip(names,map(float,row))))
        out.update(net=out['outward']-out['inward'],gross=out['outward']+out['inward'],
                   min_curvature_radius=1/maxcurv,paired_offset_limit=limit,area_factor_min=1-r*maxcurv)
        assert abs(out['net']-out['lab_net']-out['motion_net'])<1e-9
        ans.append(out)
    return ans
