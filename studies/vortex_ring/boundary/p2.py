"""Separately change dt and h for the selected prior P2a intervention."""
from simulate import *
from topology import state
import topcheck as tc
from scipy.spatial import cKDTree
from audit import summary,tables
def make():
    r=read(T/'p2.csv')[0];h=5/7;d=W/'P2bridge';d.mkdir(parents=True,exist_ok=True)
    s=(P/'solver/gp.cpp').read_text()
    a='if(resume<0 && tick==104*sub)'
    assert s.count(a)==1
    (W/'bridge.cpp').write_text(s.replace(a,'if(resume<0 && tick==112*sub)').replace('"/at104.bin"','"/at112.bin"'))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17',W/'bridge.cpp','-o',W/'bridge'],check=True)
    def run(t,end):
        cmd=[W/'bridge',d,r['theta'],h,10,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),t,0,0,0]
        sp.run(list(map(str,cmd)),check=True)
    def audit(n,start,E):
        z=[tc.measure(d/f'{k:05d}.bin',h) for k in range(1040,1801,2)]
        for i,v in enumerate(z):
            if not i or i+1==len(z) or state(v)!=state(z[i-1]):
                for j in (i,max(i-1,0)):assert tc.measure(d/f'{1040+2*j:05d}.bin',h,True)==z[j]
        write(R/(n+'_trace.csv'),z)
        vals=read(d/('late.csv' if start else 'diagnostics.csv'))
        drift=max(abs(float(q['energy'])-E) for q in vals if float(q['energy'])>0)
        print(n,[v['t'] for u,v in zip(z,z[1:]) if state(u)!=state(v)],drift,flush=True)
        return drift
    run(0,0)
    a,u=energy.load(d/'state.bin',h);e0=energy.diagnostic(u,h)
    angle=np.deg2rad(float(r['pulse_angle']))
    p=pulse(a,u,d,h,[12.5,10+8*np.cos(angle),-15+8*np.sin(angle)],11,6,1,0)
    e=energy.diagnostic(u,h);assert abs(e-e0-6)<.0002
    run(-1,180)
    baseline=audit('P2bridge',0,e)
    src=d/'at112.bin';q=measure(src,h)[1];x,l=q[:240],q[240:]
    dist,k=cKDTree(l).query(x);j=dist.argmin()
    mid=x[j].copy();mid[1:]=.5*(mid[1:]+l[k[j],1:])
    powers=[]
    for suffix,lead in [('n',10.5),('f',13.5)]:
        a,u=energy.load(src,h);before=energy.diagnostic(u,h)
        ctr=mid+[lead,0.,0.]
        clearance=np.linalg.norm(q-ctr,axis=1).min()-7.5
        assert clearance>=1
        amp=pulse(a,u,d,h,ctr,7.5,35,-1,0)
        E=energy.diagnostic(u,h);assert abs(E-before-35)<.0002 and amp<0
        run(112,180)
        n='P2bridge_112'+suffix
        drift=audit(n,112,E)
        powers.append(dict(case=n,prep=e-e0,prep_amp=p,control_drift=baseline,source=sha(src),clearance=clearance,work=E-before,energy=E,amplitude=amp,drift=drift,**dict(zip('xyz',ctr))))
    write(R/'p2_power.csv',powers)
    for f in d.glob('*.bin'):f.unlink()
def analyze(dest):
    result=[]
    for key,h,dt in [('P2a',5/7,.2),('P2bridge',5/7,.1),('P2ar',.625,.1)]:
        for suf,arm in [('', 'free'),('_112n','near'),('_112f','far')]:
            n=key+suf
            z=read((R if key=='P2bridge' else T)/(n+'_trace.csv'))
            z=[v for v in z if float(v['t'])>=104]
            row,episodes=summary(n,z,180)
            q=next((x for x in episodes if x['state']=='joined' and x['confirmed'] and x['span']>=2),None)
            if suf=='':reference=row
            assert row['other']==0 and row['open_multi']==0 and state(z[40])==1
            result.append(dict(case=n,h=h,dt=dt,arm=arm,onset=row['join'],first_span=episodes[1]['span'] if row['join']!='' else '',
                first2=q['start'] if q else '',back=row['first_return'],n_join=row['cycles'],joined=row['joined'],added=round(row['joined']-reference['joined'],3),
                final=row['at_end'],unknown=row['other']))
    tables(dest,'p2',result)
    for v in result:print(v['case'],v['onset'],v['joined'],v['added'],v['final'])
if __name__=='__main__':
    if sys.argv[1:] and sys.argv[1]=='run':make();analyze(S)
    else:analyze(Path(sys.argv[1]) if len(sys.argv)>1 else S)
