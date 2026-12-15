"""Adaptive late interventions only on delayed case. Never feed them to the forecast."""
from run import *
from observe import eg, cKDTree, norm
from outcomes import terminal
TIMES=(112,128,144,150)
def rebuild(r,code,h):
    # Unchanged integration with extra full arrays, verify original sparse files.
    src=(P/'model/gp.cpp').read_text()
    before='if(resume>0 && tick==80*sub){ofstream f(root+"/at80.bin",ios::binary);'
    assert src.count(before)==1
    src=src.replace(before,'''if(resume>0 && (tick==112*sub||tick==128*sub||tick==144*sub||tick==150*sub)){
        ofstream f(root+"/at"+to_string(tick/sub)+".bin",ios::binary);''')
    path=W/(code+'long');path.mkdir(exist_ok=True)
    (path/'record.cpp').write_text(src)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',path/'record.cpp','-o',path/'gp'],check=True)
    shutil.copyfile(W/code/'state.bin',path/'state.bin')
    import run
    run.W=path
    try:launch(r,path,48,150,h)
    finally:run.W=W
    for file in path.glob('0*.bin'):
        assert sha(file)==sha(W/code/file.name)
    return path
def cloud(src,h):
    _,v=energy.load(src,h)
    # Full checkpoint for the cubic stencil, sparse 0.70 seed graph as in the topology reader.
    ids=np.flatnonzero(v[0].astype(float)**2+v[1].astype(float)**2<.7)
    a=np.empty(len(ids),dtype=[('id','<i4'),('r','<f4'),('i','<f4')])
    a['id']=ids;a['r']=v[0].ravel()[ids];a['i']=v[1].ravel()[ids]
    lines,loops,bad=eg.cores.cores(a,h)
    assert not bad and len(lines)==len(loops)==1
    s=eg.seeds(loops[0],lines[0],h)
    s=np.vstack([s[:240],s[248:-8]])
    # Supply a dense shell for interpolation support, independent of seed threshold.
    keep=np.flatnonzero(v[0].astype(float)**2+v[1].astype(float)**2<1.6)
    full=np.empty(len(keep),dtype=a.dtype)
    full['id']=keep;full['r']=v[0].ravel()[keep];full['i']=v[1].ravel()[keep]
    return eg.project(full,s,h)[0],energy.diagnostic(v,h)
def run_series(fine=False):
    code='G41pr' if fine else 'G41p'
    h=.625 if fine else H
    r=next(a for a in design() if a['parent']=='G41')
    path=W/(code+'long')
    if not (path/'verified').exists():
        path=rebuild(r,code,h)
        (path/'verified').touch()
    for t in TIMES:
        name=code+str(t)+'b'
        if (R/(name+'_outcome.csv')).exists():continue
        if float(read(R/(code+'_outcome.csv'))[0]['time'] or 'inf')<=t:continue
        src=path/f'at{t}.bin'
        q,e=cloud(src,h)
        x,l=q[:240],q[240:];gap,k=cKDTree(l).query(x)
        j=gap.argmin();center=x[j].copy()
        center[0]+=8.5;center[1:]=(x[j,1:]+l[k[j],1:])/2; width=7.5
        while norm(q-center).min()<width+1:center[0]+=.25
        d=W/name;d.mkdir(exist_ok=True)
        c=pulse(src,d,h,center,width,35.,-1)
        _,new=energy.load(d/'state.bin',h)
        E=energy.diagnostic(new,h)
        assert abs(E-e-35)<2e-4
        launch(r,d,t,180,h)
        write(R/(name+'_power.csv'),[dict(case=name,parent=code,t=t,sign=-1,amp=c,x=center[0],y=center[1],z=center[2],radius=width,
             clearance=norm(q-center).min()-width,base=e,after=E,work=E-e,source=sha(src))])
        terminal(name,h,code,t)
if __name__=='__main__':run_series('fine' in sys.argv)
