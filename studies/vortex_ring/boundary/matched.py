"""Follow-up. Extend the positive x wall on the same frozen field."""
from simulate import *
import topcheck as tc
from topology import state
def build():
    W.mkdir(parents=True,exist_ok=True)
    s=(P/'solver/gp.cpp').read_text()
    for a,b in [('if(resume<0 && (tick*5)', 'if(resume>0 && (tick*5)'),(' && !(resume>0 && tick==resume*sub)',''),('if(tick%(10*sub)==0 || tick==end*sub)', 'if(tick==104*sub || tick%(10*sub)==0 || tick==end*sub)')]:
        assert s.count(a)==1
        s=s.replace(a,b)
    (W/'extend.cpp').write_text(s)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17',W/'extend.cpp','-o',W/'extend'],check=True)
def inputs(src):
    h=5/7 if src[-1]=='c' else .625
    sub=5 if h==5/7 else 10
    d=W/(src+'_restart');d.mkdir(exist_ok=True)
    r=next(a for a in read(T/'accepted.csv') if a['case']==src[:-1])
    f=Path(os.environ['CHECKPOINTS'])/src/'at104.bin'
    digest=sha(f)
    if not os.environ.get('FRESH'):assert digest==read(T/(src+'_obs.csv'))[-1]['source']
    _,v=energy.load(f,h)
    low=float(np.sum(v[...,round(60/h):]**2,axis=0).min())
    assert low>.70
    for mode in ['same','mirror','flat']:
        name=src+'_'+mode
        if (R/(name+'_trace.csv')).exists():continue
        extra=0 if mode=='same' else 20
        ny=v.shape[1];nx=ny+round(extra/h)
        a=np.zeros((2,ny,ny,(nx+17)//16*16),dtype=np.float32)
        a[...,1:ny+1]=v
        if extra:a[...,ny+1:nx+1]=v[...,-2:-2-(nx-ny):-1] if mode=='mirror' else v[...,-1:]
        assert np.array_equal(a[...,1:ny+1],v)
        a.tofile(d/'state.bin')
        cmd=[W/'extend',d,r['theta'],h,sub,240,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),104,0,0,extra]
        sp.run(list(map(str,cmd)),check=True)
        tc.BOX=np.array([80.+extra,80.,80.])
        z=[tc.measure(d/f'{t:05d}.bin',h) for t in range(1040,2401,2)]
        old=read(T/(src+'_trace.csv'))
        old=[k for k in old if int(round(10*float(k['t'])))%2==0]
        expected=read(R/(src+'_X40_trace.csv')) if (R/(src+'_X40_trace.csv')).exists() else old
        if mode=='same':
            if not os.environ.get('FRESH'):assert all(all(str(q[k])==y[k] for k in q) for q,y in zip(z[:581],old,strict=True))
            if len(expected)>=len(z):assert all(all(str(q[k])==y[k] for k in q) for q,y in zip(z,expected[:len(z)],strict=True))
        for i,p in enumerate(z):
            if not i or i==len(z)-1 or state(p)!=state(z[i-1]):
                for j in [i,max(0,i-1)]:assert tc.measure(d/f'{1040+2*j:05d}.bin',h,True)==z[j]
        for k,l in [('gauges','gauges'),('late','diagnostics')]:shutil.copyfile(d/(k+'.csv'),R/(name+'_'+l+'.csv'))
        write(R/(name+'_source.csv'),[dict(name=name,checkpoint=digest,shared=hashlib.sha256(a[...,1:ny+1].tobytes()).hexdigest(),min_slab=low)])
        write(R/(name+'_trace.csv'),z)
        for file in d.glob('*.bin'):file.unlink()
        print(name,[(y['t'],state(y)) for x,y in zip(z,z[1:]) if state(x)!=state(y)],flush=True)
if __name__=='__main__':
    build()
    for name in ['V2a0c','V6a0c','V2a0f','V6a0f']:inputs(name)
