"""Manufactured checks and optional audit on an archived trajectory."""
from pathlib import Path
import sys
import numpy as np
from tracking import track, sample

def check():
    n = 240
    a = np.arange(n)*2*np.pi/n
    t = np.arange(15)[:,None]
    center = 7
    # Normal expansion plus axial translation has exactly constant labels.
    r = 8+.02*t
    x = np.stack([r*np.cos(a), r*np.sin(a), .25*t+0*a], -1)
    z = 2+np.cos(2*a-.7)+0*t
    q = track(x, center)
    np.testing.assert_array_equal(q[center], np.arange(n))
    np.testing.assert_allclose(sample(x, q), x, rtol=0, atol=2.e-11)
    assert (q>=0).all() and (q<n).all()
    # Vary the indexing, direction, initial seam, and rigid observer frame.
    rng = np.random.default_rng(731)
    roll = rng.integers(-n,n,len(t)); roll[center]=0
    direction = rng.choice([-1,1],size=len(t));direction[center]=1
    index = (direction[:,None]*np.arange(n)+roll[:,None])%n
    rot, _ = np.linalg.qr(rng.normal(size=(3,3)))
    y = (x[t,index]@rot) + np.array([1.,-.3,2.5])
    qr = track(y, center)
    np.testing.assert_allclose(sample(z[t,index],qr), z, rtol=0, atol=2.e-11)
    # Sub-knot drift of the origin on a stationary circle.
    b = a + (t-center)*.173
    y = np.stack([8*np.cos(b),8*np.sin(b),0*b],-1)
    w = track(y, center)
    err = float(np.max(np.abs(sample(2+np.cos(2*b-.7), w)-z)))
    assert err < 1.e-7
    # Along a translating ring, a closest-point label changes in the plane.
    y=x.copy()
    y[:,:,0]+=.12*t
    v=track(y,center)
    assert np.max(abs((v-np.arange(n)+n/2)%n-n/2))>1.
    np.testing.assert_array_equal(v[:11],track(y[:11],center))
    np.testing.assert_array_equal(v[center:],track(y[center:],0))
    try:
        track(x*0,center)
    except ValueError:
        pass
    else:
        raise AssertionError("collapsed geometry should fail")
    print("Tracking controls passed. Fractional seam scalar max error",err)


def audit(path):
    with np.load(Path(path)) as f:
        x,j=f['xyz'],f['J']
    q=track(x,48)
    n=x.shape[1]
    np.testing.assert_array_equal(q[:56],track(x[:56],48))
    np.testing.assert_array_equal(sample(j,q)[48],j[48])
    # Preserve reference seam, vary all others.
    r=np.random.default_rng(221).integers(0,n,len(x));r[48]=0
    idx=(np.arange(n)+r[:,None])%n
    t=np.arange(len(x))[:,None]
    v=track(x[t,idx],48)
    near=sample(np.log(j),q)
    diff=float(abs(near-sample(np.log(j)[t,idx],v)).max())
    assert diff<1.e-10
    d=(q[-1]-q[48]+n/2)%n-n/2
    print(Path(path).name,"max knot offset at last time",float(np.max(abs(d))),
          "max log-J difference after relabeling",diff)
if __name__=="__main__":
    check()
    for path in sys.argv[1:]:audit(path)
