"""After the frozen cutoff, measure delayed compensation. No feedback to predictors."""
from trials import *
from detect import project_rhs,arcweights,local
import topcheck
def compile_late():
    s=(rd/'variant.cpp').read_text().replace('resume>=48 && end==60','resume==60 && tick<=68*sub')
    p=rd/'post.cpp';p.write_text(s)
    sp.run(['g++','-O3','-march=native','-mprefer-vector-width=512','-ffast-math','-fopenmp','-std=c++17','-DYSPAN=75',p,'-o',rd/'post'],check=True)
def analyze(c,d):
    b=c[:3];m=metadata(c);base=c[-1]=='U'
    u=get(c,'early');times=np.arange(300,341)/5
    lo,hi=np.loadtxt(d/'bounds',dtype=int).T;org=eg.origin+h*lo
    p=[u['xyz'][-1]]
    for i in range(61,69):
        line,loops,bad=eg.cores.cores(eg.cores.read(d/('%05d.bin'%(10*i)),h),h,False)
        assert not bad and len(line)==len(loops)==1
        p.append(eg.seeds(loops[0],line[0],h)[:240])
    p=np.stack(p)-org
    rawpsi=np.memmap(d/'crop.bin',dtype=np.float32,mode='r').reshape((41,2,*(hi-lo)[::-1]))
    j=times.astype(int)-60;a=(times%1)[:,None,None]
    q=p[j]*(1-a)+p[np.minimum(j+1,8)]*a
    J,pos,vel,err=map(np.stack,zip(*(project_rhs(rawpsi[i],q[i],h) for i in range(41))))
    assert max(err)<.15
    q=get(c,'flow')['label'][-1].astype(float)
    labels=[q];last=tracking.sample(pos[:1],q[None,:])[0]
    for x in pos[1:]:
        k,last=tracking._step(last,x);labels.append(k)
    labels=np.stack(labels)
    sites=['O','N','A']
    w=np.stack([arcweights(labels,m['arcs'][s],30) for s in sites],axis=1)
    if base:np.savez(rd/(b+'_surface.npz'),pos=pos,vel=vel,w=w)
    else:
        ref=dict(np.load(rd/(b+'_surface.npz')))
        lo_ref=np.floor((get(b+'U','early')['xyz'][-1].min(0)-eg.origin-6.5)/h).astype(int)
        ref['pos']+=(lo_ref-lo)*h
    def flux(field,x,v,wt):
        y=wt@local(h,field,x,v,64,(3.,))[0]
        return (y[:,0]-y[:,1])/y[:,2]
    moving=[];common=[]
    for i,psi in enumerate(rawpsi):
        moving.append(flux(psi,pos[i],vel[i],w[i]))
        common.append(moving[-1] if base else flux(psi,ref['pos'][i],ref['vel'][i],ref['w'][i]))
    logs=tracking.sample(np.log(J),labels)
    localJ=np.stack([logs[:,(m['arcs'][s]+np.arange(30))%240].mean(1) for s in sites],axis=1)
    np.savez_compressed(raw/(c+'_release.npz'),moving=moving,common=common,logJ=localJ,t=times,error=err)
    print(c,'release',max(err),flush=True)
def run(c):
    orient(c);p=rd/c;m=metadata(c);f=p/'state.bin';assert sha(f)==m['state60']
    end=68 if c.endswith('U') else 140
    d=rd/(c+'_hold');d.mkdir(exist_ok=True)
    if not (d/'state.bin').exists():(d/'state.bin').symlink_to(f)
    if not (d/'done').exists():
        x=get(c,'early')['xyz'][-1]
        lo=np.floor((x.min(0)-eg.origin-6.5)/h).astype(int)
        hi=1+np.ceil((x.max(0)-eg.origin+6.5)/h).astype(int)
        np.savetxt(d/'bounds',np.stack([lo,hi],1),fmt='%d')
        if (d/'crop.bin').exists():(d/'crop.bin').unlink()
        args=[rd/'post',d,m['angle'],h,10,end,10,-20,0,8,0,0,0,0,0,0,0,0,0,1,60]
        sp.run(list(map(str,args)),check=True,env=dict(os.environ,CROP='1'))
        assert sha(f)==m['state60'];(d/'done').touch()
    if end==140:
        r=topcheck.report(d,h,c,raw/(c+'_trace.csv'))
        print(c,r['verdict'],r['t_first'],r['rebound'],flush=True)
    else:assert m['state60']==metadata(c[:3])['state60']
    shutil.copyfile(d/'late.csv',P/'logs'/(c+'_late.csv'))
    analyze(c,d)
    if not os.environ.get('DIST_KEEP'):
        shutil.rmtree(d);f.unlink()
if __name__=='__main__':
 for c in sys.argv[1:]:
    if c=='build':compile_late()
    else:run(c)
