"""Time-resolved lateral current on the moving tube, stored by centerline bin.
Reading the post-cutoff archives is unnecessary for this measurement.
"""
from trials import *
from sharp import dot,unit,separation_limit,link_fields,evaluate
from scipy.interpolate import CubicSpline
import meter
names=['inward','outward','area','lab_net','motion_net','lab_in','motion_in','sweep_in']
def local(h,psi,q,velocity,nphi,radii=(2.,3.,4.)):
    n=len(q); knots=np.arange(n+1)
    cs=CubicSpline(knots,q[knots%n],bc_type='periodic')
    vs=CubicSpline(knots,velocity[knots%n],bc_type='periodic')
    # Bin k spans k-1/2 to k+1/2. Gauss-Legendre integration in each bin.
    a,w=np.polynomial.legendre.leggauss(2)
    p=(np.arange(n)[:,None]+a*.5).ravel()
    wt=np.tile(w/2,n)
    c,d,e=cs(p),cs(p,1),cs(p,2)
    T=unit(d);ds=np.sqrt(dot(d,d))
    K=(e-dot(e,T)[:,None]*T)/dot(d,d)[:,None]
    normal_axis=unit(np.sum(np.cross(c-c.mean(0),d)*wt[:,None],axis=0))
    X=unit(np.cross(T,normal_axis));Y=np.cross(T,X)
    guard=min(separation_limit(q,unit(cs(knots[:-1],1))),1/np.max(np.linalg.norm(K,axis=1)))
    if guard<=max(radii):
        raise InvalidRadius(float(guard))
    angle=(np.arange(nphi)+.5)*2*np.pi/nphi
    N=X[:,None,:]*np.cos(angle)[None,:,None]+Y[:,None,:]*np.sin(angle)[None,:,None]
    bend=dot(K[:,None,:],N);vn=dot(vs(p)[:,None,:],N)
    fields=link_fields(h,psi);result=[]
    for r in radii:
        xy=c[:,None,:]+r*N
        rho,j=evaluate(fields,xy,h)
        cur=dot(j,N);move=-rho*vn;u=cur+move
        dA=(2*np.pi*r/nphi)*(ds*wt)[:,None]*(1-r*bend)
        def f(v):return (dA*v).reshape(n,2*nphi).sum(1)
        neg=lambda z:np.maximum(-z,0)
        row=np.stack([f(neg(u)),f(neg(-u)),f(1.),f(cur),f(move),f(neg(cur)),f(neg(move)),f(neg(-vn))],axis=1)
        assert np.max(abs(row[:,1]-row[:,0]-row[:,3]-row[:,4]))<1e-10
        result.append(row)
    return np.array(result)

class InvalidRadius(ValueError):
    pass
