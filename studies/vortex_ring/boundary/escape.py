"""Does moving the particular exit face change late survival?"""
from simulate import *
from topology import state, _vertices
import topcheck as tc
def setup():
    s=(P/'solver/gp.cpp').read_text()
    for a,b in [('nz=ny,nx=ny+extra','nz=ny+extra,nx=ny'),('if(resume<0 && tick==104*sub)','if(resume>0 && tick==220*sub)'),('"/at104.bin"','"/at220.bin"'),(' && !(resume>0 && tick==resume*sub)','')]:
        assert s.count(a)==1
        s=s.replace(a,b)
    (W/'exit.cpp').write_text(s)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17',W/'exit.cpp','-o',W/'exit'],check=True)
def evolve(src):
    h=5/7 if src[-1]=='c' else .625
    sub=5 if h==5/7 else 10
    d=W/(src+'_exit');d.mkdir(parents=True,exist_ok=True)
    r=next(a for a in read(T/'accepted.csv') if a['case']==src[:-1])
    f=Path(os.environ['CHECKPOINTS'])/src/'at104.bin'
    if not os.environ.get('FRESH'):assert sha(f)==read(T/(src+'_obs.csv'))[-1]['source']
    def run(t,extra):
        cmd=[W/'exit',d,r['theta'],h,sub,300,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),t,0,0,extra]
        sp.run(list(map(str,cmd)),check=True)
    totals=[];original=read(R/(src+'_X40_trace.csv'))
    for mode in ['same','mirror','flat']:
        n=src+'_Z'+mode
        extra=0 if mode=='same' else 10
        tc.BOX=np.array([80.,80.,80.+extra])
        if mode=='same':
            shutil.copyfile(f,d/'state.bin')
            run(104,0)
            a,u=energy.load(d/'at220.bin',h)
            ny=u.shape[1];nx=ny
            pad=round(10/h)
            low=float(np.sum(u[:,-pad-1:]**2,axis=0).min())
            assert low>.7
        v=np.zeros((2,ny+round(extra/h),ny,a.shape[3]),dtype=np.float32)
        v[:,:ny,:,1:ny+1]=u
        if extra:
            v[:,ny:,:,1:ny+1]=u[:,-2:-2-pad:-1] if mode=='mirror' else u[:,-1:]
            v.tofile(d/'state.bin')
            run(220,extra)
        z=[tc.measure(d/f'{t:05d}.bin',h) for t in range(2200,3001,2)]
        if mode=='same':assert all(all(str(x[k])==y[k] for k in x) for x,y in zip(z,original[-401:],strict=True))
        for i,r0 in enumerate(z):
            if not i or i==len(z)-1 or state(z[i-1])!=state(r0):
                for j in {i,max(0,i-1)}:assert tc.measure(d/f'{2200+2*j:05d}.bin',h,True)==z[j]
        end=next(w for w in reversed(z) if state(w)==1)
        g=_vertices(d/f"{round(end['t']*10):05d}.bin",h,end)
        xmax=np.max(g['ring'][:,2])
        write(R/(n+'_trace.csv'),z)
        write(R/(n+'_diagnostics.csv'),[row for row in read(d/'late.csv') if float(row['t'])>=220 and float(row['mass'])>0])
        write(R/(n+'_vertices.csv'),[dict(case=n,i=j,x=x,y=y,z=zz) for j,(x,y,zz) in enumerate(g['ring'])])
        totals.append(dict(case=n,grid=src[-1],fill=mode,face=25+extra,hash220=hashlib.sha256(v[:,:ny,:,1:ny+1].tobytes()).hexdigest(),
               slab_min=low,energy=energy.diagnostic(v[...,1:ny+1],h),last_t=end['t'],maximum_z=xmax,clearance=25+extra-xmax))
        print(n,totals[-1],flush=True)
    write(R/(src+'_exit.csv'),totals)
    for x in d.glob('*.bin'):x.unlink()
if __name__=='__main__':
    setup()
    for grid in 'cf':evolve('V2a0'+grid)
