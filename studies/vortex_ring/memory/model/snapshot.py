"""Additional single-frame comparator using the sampled field at t=48 alone."""
from prepare import sim, OUT, CONFIG
from engine import np, read, write, sha
from forecast import windows
import earlygrid as eg
import energy

def sample(v,x,h):
    q=(x-eg.origin)/h
    lower=np.floor(q).astype(int)
    pts=lower[:,None]+eg.offsets[None,:]
    assert np.all(pts>=1) and np.all(pts+1<np.array(v.shape[1:][::-1]))
    def gather(indices):
        values=v[:,indices[:,:,2],indices[:,:,1],indices[:,:,0]]
        return values[0].astype(float)+1j*values[1].astype(float)
    w=gather(pts)
    lap=sum(gather(pts+d)+gather(pts-d)-2*w for d in np.eye(3,dtype=int))/h**2
    rhs=.5j*(lap+(1-abs(w)**2)*w)
    return w.reshape(-1,4,4,4),rhs.reshape(-1,4,4,4)
def estimate(x,j,w,rhs,h,lower):
    q=(x-eg.origin)/h
    f,grad=eg.interp(w,q-lower,h)
    ft,_=eg.interp(rhs,q-lower,h)
    D=np.stack([grad.real,grad.imag],axis=1)
    assert abs(f).max()<1.e-6
    np.testing.assert_allclose(np.linalg.norm(np.cross(grad.real,grad.imag),axis=1),j,atol=2.e-5)
    G=D.reshape(-1,3)
    target=-np.stack((ft.real,ft.imag),axis=1).ravel()
    u,_,rank,_=np.linalg.lstsq(G,target,rcond=None)
    assert rank==3
    dist=np.linalg.norm((x+50*u)[:,:2],axis=1)
    anchor=windows(dist).argmin() if dist.min()<=6 else windows(np.log(j)).argmax()
    return dict(estimate=anchor,instant_gap=dist.min(),instant_join=int(dist.min()<=6),
                ux=u[0],uy=u[1],uz=u[2],fit_rms=np.mean((G@u-target)**2)**.5)
def main(build):
    rows=[]
    for b in CONFIG:
        with np.load(sim.data/(b+'_early.npz')) as t:
            x,j=t['xyz'][-1],t['J'][-1]
            file=OUT/(b+'_patch.npz')
            if build:
                path=sim.rd/b/'state.bin'
                assert sha(path)==str(t['state48'])
                _,v=energy.load(path,sim.h)
                # The cubic tracker fixes its interpolation cell at the initial
                # polygonal seed, which can straddle a cell face after refinement.
                sim.orient(b)
                ids=np.flatnonzero(v[0].astype(float)**2+v[1].astype(float)**2<.82)
                vox=np.empty(len(ids),dtype=[('id','<i4'),('r','<f4'),('i','<f4')])
                vox['id']=ids
                vox['r']=v[0].ravel()[ids]
                vox['i']=v[1].ravel()[ids]
                lines,loops,bad=eg.cores.cores(vox,sim.h)
                assert len(lines)==len(loops)==1 and not bad
                seed=eg.seeds(loops[0],lines[0],sim.h)[:240]
                lower=np.floor((seed-eg.origin)/sim.h).astype(int)
                w,rhs=sample(v,seed,sim.h)
                np.savez_compressed(file,w=w,rhs=rhs,lower=lower)
            with np.load(file) as d:stats=estimate(x,j,d['w'],d['rhs'],sim.h,d['lower'])
        rows.append(dict(case=b,**stats))
    write(OUT/'snapshot.csv',rows)
if __name__=='__main__':
    import sys
    main('--build' in sys.argv)
