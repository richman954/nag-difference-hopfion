"""Run with no arguments for small arrays or with two input paths for the recording checks."""
from pathlib import Path
import sys,tempfile,itertools
from energy import MODES,diagnostic,sha256,emit,load
import numpy as np
def tiny():
    rng=np.random.default_rng(4833)
    for shape in ((3,5,2),(7,3,7),(13,5,9)):
        h=.47
        a=rng.normal(size=(2,*shape)).astype(np.float32)
        u=a[0].astype(float)+1j*a[1].astype(float)
        e=0.
        for at in np.ndindex(shape):
            w=1.;kin=0.
            for dim,i in enumerate(at):
                if i in (0,shape[dim]-1):w*=.5
                if i+1<shape[dim]:
                    q=list(at);q[dim]+=1
                    kin+=(2 if i==0 else 1)*abs(u[at]-u[tuple(q)])**2
            e+=w*(kin/(2*h*h)+.25*(1-abs(u[at])**2)**2)
        e*=h**3
        energy,link=diagnostic(a,h,True)
        assert abs(energy-e)<1.e-11*e
        phase=rng.normal(size=shape[-1]);b=u*np.exp(1j*phase)
        diff=diagnostic(np.stack([b.real,b.imag]),h)-e
        assert abs(diff+h*np.real(np.sum(link*np.expm1(1j*np.diff(phase)))))<1.e-11*e
    print('Reflecting stencil, slab boundaries and phase energy tested.')
# Fixed digests of the earlier, unmodified time-48 runs. Each entry is (S7,S14,S15).
DIGESTS=[
('1eafe36ec4622d51c5a3dee83a9176fd5c39c981a8bde8dbe834e958e2a659ce','7584f02e0acb7f039c0eda9f2189cd2a6889f98ea23ce031ec81b74ba157dc7e','27112b16a1f46b1148ff93590c6c5e144a1f26d686da9e80d78c87dceb8cae43'),
('3afa718267447547fee9a1789f3d22503061e866bb1b9b5dbcaf3f62c63be05b','bf02e60c42b54e51b0148e9de9ccdcbbe072b951ffac293973b9bc61229ee526','a1baf8485c1773f771b8b5bb2ece4ff30ff9632de1d656bc5f0f89696bf2b65e')]
def benchmark(bases):
    with tempfile.TemporaryDirectory() as tmp:
        dst=Path(tmp)/'initial'
        for h,base,expected in zip((.5,5/11),bases,DIGESTS,strict=True):
            assert sha256(base)==expected[0]
            records={}
            for mode in MODES:
                r=emit(base,dst,h,mode)
                print(r,flush=True)
                records[mode]=r
                if mode=='mild':
                    # Keep the exact historical mild write outside the added perturbation.
                    import shutil
                    shutil.copyfile(dst,Path(tmp)/'mild')
                if mode=='remote':
                    _,m=load(Path(tmp)/'mild',h)
                    _,q=load(dst,h)
                    end=int(np.searchsorted(np.arange(m.shape[-1])*h-40,11,'right'))
                    for j in range(m.shape[1]):
                        cut=m.shape[-1] if j*h-55>=-15 else end
                        assert np.array_equal(m[:,j,:,:cut],q[:,j,:,:cut])
                    del m,q,_
                # Check every affected cell for a common open half plane of its eight
                # vertices. Such a cell cannot contain a trilinear zero.
                _,v=load(dst,h)
                first=int(np.floor((r['start']+40)/h))-1
                for j in range(0,v.shape[1]-1,8):
                    u=v[:,j:j+9,:,first:].astype(float);a=u[0]+1j*u[1]
                    ref=a[:-1,:-1,:-1].conj()
                    for i,k,l in itertools.product((0,1),repeat=3):
                        z=a[i:i+ref.shape[0],k:k+ref.shape[1],l:l+ref.shape[2]]
                        assert np.min(np.real(z*ref))>0
                del v,_
            assert records['mild']['sha256']==expected[1] and records['pos']['sha256']==expected[2]
            assert records['mild']['rel_error']>.1
            assert all(abs(r['added_energy']/records['pos']['added_energy']-1)<1e-6 for m,r in records.items() if m!='mild')
            print('Historical digests reproduced. No trilinear zero in any ramp cell.',flush=True)
if __name__=='__main__':
    tiny()
    if sys.argv[1:]:benchmark(sys.argv[1:])
