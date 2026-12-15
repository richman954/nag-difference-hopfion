"""Keep the logged discrete energy samples and compare paired numerical drift."""
from score import read,write,R,S,W
import sys
from pathlib import Path

def stage():
    z=[]
    for r in read(R/'features.csv'):
        n=r['case']
        src=W/n/'late.csv'
        for s in read(src):
            if float(s['mass'])>0:z.append(dict(case=n,t=s['t'],mass=s['mass'],energy=s['energy']))
    assert len(z)==28*14
    write(R/'conservation.csv',z)
def assess(d):
    v=read(R/'conservation.csv')
    inputs=read(R/'features.csv')
    drift={}; detail=[]
    for r in inputs:
        n=r['case'];u=read(R/(n+'_numeric.csv'))[0]
        t=[q for q in v if q['case']==n]
        assert [float(q['t']) for q in t]==list(range(110,241,10))
        z=[float(q['energy'])-float(u['energy']) for q in t]
        assert abs(max(map(abs,z))-float(u['drift']))<1e-9
        drift[n]=z
    for r in inputs:
        a=r['case']
        if a[2]!='p':continue
        b=a.replace('p','m')
        work=float(read(R/(a+'_work.csv'))[0]['requested'])
        for i,(x,y) in enumerate(zip(drift[a],drift[b],strict=True)):
            detail.append(dict(family=r['family'],mesh=r['mesh'],plus=a,minus=b,t=110+10*i,work=work,drift_p=x,drift_m=y,
                               pair_difference=x-y,relative_difference=abs(x-y)/work))
    write(d/'paired_energy.csv',detail)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--stage':
        stage()
    else:assess(Path(sys.argv[1]) if len(sys.argv)>1 else S)
