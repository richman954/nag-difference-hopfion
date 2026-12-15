"""Initial field, targeting, kick energies and evolution. No outcome fitter."""
from setup import *
from pulse import emit
import json
weights=.36*np.array([.032,.234,.115,.266,.034,.145,.900,.900,.900])
indices=(np.arange(240)[:,None]+np.arange(30))%240
def choose(b):
    orient(b)
    h=mesh(b);p=rd/b
    pts,levels=[],[]
    for t in range(38,49):
        x,j,_=eg.frame(p,t,h);pts.append(x);levels.append(j)
    z=tracking.sample(np.log(levels),tracking.track(pts,10))
    y=z[:,indices].mean(2)
    slopes=np.arange(-5,6)@y/110
    dist=lambda i:np.abs((np.arange(240)-i+120)%240-120)
    order=np.argsort(y[-1])
    w=next(i for i in order if slopes[i]<0)
    n=next(i for i in order if slopes[i]<0 and dist(w)[i]>=30)
    mid=x[indices[:,14:16]].mean(1)
    v=mid-x.mean(0);center=mid+7.8*v/np.linalg.norm(v,axis=1)[:,None]
    a=(2*w-n)%240
    assert (n-w)%240==30 and slopes[a]>slopes[n]
    lengths=np.linalg.norm(mid[[n,a]]-mid[w],axis=1)
    assert abs(lengths[1]/lengths[0]-1)<.01 and np.linalg.norm(center[w]-center[a])>7
    ii=[w,n,a]
    assert y[-1,a]>y[-1,n] and np.linalg.norm(center[w]-center[n])>7
    return dict(sites=list(map(int,ii)),centers=center[ii].tolist(),J=np.exp(y[-1,ii]).tolist(),slope=slopes[ii].tolist()),x
def branch(c):
    b=c[:5];h=mesh(b);p=rd/b;d=rd/c;mode=c[-1]
    d.mkdir(exist_ok=True);opt,x=choose(b)
    st=d/'state.bin';shutil.copyfile(p/'input48',st)
    opt.update(code=c,state48=sha(st),h=h,angle=angle(b))
    for t in range(49):
        f='%05d.bin'%(10*t)
        if not (d/f).exists():(d/f).symlink_to((p/f).resolve())
    lo=np.floor((x.min(0)-eg.origin-8.)/h).astype(int)
    hi=1+np.ceil((x.max(0)-eg.origin+8.)/h).astype(int)
    assert min(lo)>=0 and min(1+np.rint(np.array([80,75,90])/h)-hi)>=0
    np.savetxt(d/'bounds',np.stack([lo,hi],1),fmt='%d')
    assert not (d/'crop.bin').exists()
    kicks=[]
    if mode=='U':launch(d,b,48,80,True)
    else:
        which={'W':[0],'S':[0,1],'H':[0,2],'D':[0]}[mode]
        for j,work in enumerate(weights):
            t=48+j
            q=eg._trace(eg._snapshot(d,t,h),t,h)[0]
            for ix in which:
                center=np.array(opt['centers'][ix])
                margin=float(np.linalg.norm(q-center,axis=1).min()-2.6)
                assert margin>4
                tmp=d/'tmp.bin'
                event=emit(st,tmp,h,-1,work/(1 if mode=="W" else 2),center,2.6)
                tmp.replace(st)
                kicks.append(dict(t=t,site='WNH'[ix],margin=margin,**event))
            launch(d,b,t,t+1 if t<56 else 80,True)
    e={int(float(v['t'])):float(v['energy']) for v in read(d/'late.csv') if float(v['energy'])}
    spent=sum(v['added'] for v in kicks)
    assert abs(spent-(0 if mode=='U' else weights.sum()*(.5 if mode=="D" else 1.)))<1e-6
    opt.update(added=spent,events=kicks,energy=e,state80=sha(st))
    (data/(c+'.json')).write_text(json.dumps(opt,indent=2))
    print(c,opt['sites'],spent,e,flush=True)
if __name__=='__main__':
 for c in sys.argv[1:]:
    if len(c)==5:print(c,choose(c)[0],flush=True)
    else:branch(c)
