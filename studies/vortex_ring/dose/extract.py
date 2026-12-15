"""Extract topology-screened core series, label histories and currents from fields."""
from setup import *
from detect import local, project_rhs, arcweights
from scipy.spatial import cKDTree
import json
def extract(c):
    b=c[:5];h=mesh(b);orient(b)
    d=rd/c; m=json.loads((data/(c+'.json')).read_text())
    assert sha(d/'state.bin')==m['state80']
    base=c.endswith('U')
    if base:
        a=eg.readcase(d,h)
        x,j,g=a['xyz'],a['J'],a['gap'];vel=a['vel']
    else:
        # Keep the common history only through 47 and recompute velocity from 48.
        with np.load(data/(b+'U.npz')) as u:
            x,j,g=[u[k][:49] for k in ('xyz','J','gap')]
            vel=u['vel'][:47]
        samples=[];extra=[]
        for t in range(48,61):
            v=eg._snapshot(d,t,h)
            q,val,_,D,*_=eg._trace(v,t,h)
            gap,idx=cKDTree(q[240:]).query(q[:240]);k=int(gap.argmin())
            if t>48:samples.append((q[:240],val[:240],gap[k]))
            if t<60:
                indices=[k,240+idx[k]];pair=q[indices];direction=(pair[0]-pair[1])/gap[k]
                y=[]
                for t0 in (t-1,t+1):
                    z,r,_=eg.box(eg._snapshot(d,t0,h),pair,h)
                    y.append(eg.interp(z,r,h)[0])
                dz=.5*(y[1]-y[0]);V=eg.normal(D[indices],-np.stack([dz.real,dz.imag],1))
                extra.append([-direction@(V[0]-V[1]),-eg.n@(V[0]-V[1])])
        x,j,g=[np.concatenate([old,np.stack(extra1)]) for old,extra1 in zip((x,j,g),zip(*samples))]
        vel=np.concatenate([vel,extra])
    later=[]
    for t in range(61,81):
        v=eg.cores.read(d/('%05d.bin'%(10*t)),h)
        q,val,*_=eg._trace(v,t,h)
        gap=cKDTree(q[240:]).query(q[:240])[0].min()
        later.append((q[:240],val[:240],gap))
    x,j,g=[np.concatenate([old,np.stack(new)]) for old,new in zip((x,j,g),zip(*later))]
    tracked=tracking.sample(np.log(j),tracking.track(x,48))
    assert tracked.shape==(81,240)
    flow=measure(c,x,h,d,m,base)
    # The complete field state and whole-field energy change are checked independently.
    stats=read(d/'late.csv');pref=read(rd/b/'diagnostics.csv')
    def val(row):return [float(row[name]) for name in ('t','mass','energy')]
    checks=[val(pref[0]),val(pref[-1])]+[val(v) for v in stats if float(v['t']) in (60,70,80)]
    if not base:
        ctrl=np.load(data/(b+'U.npz'))['checks']
        assert np.array_equal(ctrl[:2],checks[:2])
        error=(np.array(checks)[2:,2]-ctrl[2:,2]-m['added'])/m['added']
        print(c,'paired energy residual %',error*100,flush=True)
    np.savez_compressed(data/(c+'.npz'),xyz=x,J=j,gap=g,vel=vel,h=h,t=np.arange(81),tracked=tracked,checks=checks,**flow)
    print(c,'extraction complete',g.min(),flush=True)
    if c.startswith('B12'):
        # Preserve the initial endpoint separately. Release the field crop before continuing.
        later=rd/('later_'+c)
        later.mkdir(exist_ok=True);shutil.copyfile(d/'state.bin',later/'state.bin')
    if not os.environ.get('SPLIT_KEEP'):shutil.rmtree(d)
    if c.startswith('B12'):
        os.execl(sys.executable,sys.executable,'-B',str(P/'continuation.py'),c)
def measure(c,x,h,d,m,base):
    lo,hi=np.loadtxt(d/'bounds',dtype=int).T; origin=eg.origin+h*lo
    psi=np.memmap(d/'crop.bin',dtype=np.float32,mode='r').reshape((61,2,*(hi-lo)[::-1]))
    time=np.arange(240,301)/5;p=x-origin;idx=time.astype(int);a=(time-idx)[:,None,None]
    q=p[idx]*(1-a)+p[np.minimum(idx+1,60)]*a
    J,pos,vel,err=map(np.stack,zip(*(project_rhs(psi[i],q[i],h) for i in range(61))))
    assert max(err)<.05
    label=tracking.track(pos,0)
    w=np.stack([arcweights(label,s,30) for s in m['sites']],axis=1)
    path=rd/(c[:5]+'_ref.npz')
    if base:np.savez(path,pos=pos,vel=vel,w=w,lo=lo)
    else:
        ref=dict(np.load(path));assert np.array_equal(lo,ref['lo'])
    moving=[];common=[]
    for i,u in enumerate(psi):
        y=local(h,u,pos[i],vel[i],64,(3.,))[0]
        moving.append(w[i]@y)
        if base:common.append(moving[-1])
        else:common.append(ref['w'][i]@local(h,u,ref['pos'][i],ref['vel'][i],64,(3.,))[0])
    if not base:
        with np.load(data/(c[:5]+'U.npz')) as f:
            np.testing.assert_allclose(moving[0],f['moving'][0],atol=1e-10)
    dense=tracking.sample(np.log(J),label)
    sites=(np.asarray(m['sites'])[:,None]+np.arange(30))%240
    return dict(moving=moving,common=common,err=err,ft=time,dense=dense[:,sites].mean(2))
if __name__=='__main__':
 for c in sys.argv[1:]:extract(c)
