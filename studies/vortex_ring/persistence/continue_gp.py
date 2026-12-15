"""Continue matched states without additional forcing. Capture both steps at native cadence."""
from forecast import *
from screen import W,H,topcheck,launch,measure,copyfile,sp
from concurrent.futures import ThreadPoolExecutor
import shutil,sys
def compile_stage():
    root=W/'forward';root.mkdir(exist_ok=True,parents=True)
    source=(P/'solver/gp.cpp').read_text()
    pat='resume<0 && tick%(4*sub)==0 && tick>=88*sub && tick<=104*sub'
    assert source.count(pat)==1
    (root/'gp.cpp').write_text(source.replace(pat,'resume==104 && tick%(4*sub)==0 && tick>104*sub && tick<=168*sub'))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',root/'gp.cpp','-o',root/'gp'],check=True)
    launch.__globals__['W']=root
def audit(n,h,d):
    step=2 if h==H else 1
    q=[topcheck.measure(d/f'{t:05d}.bin',h) for t in range(1040,2201,step)]
    for i,r in enumerate(q):
        if i in [0,len(q)-1] or (i and state(r)!=state(q[i-1])):
            for j in {i,max(0,i-1)}:
                full=topcheck.measure(d/f'{1040+j*step:05d}.bin',h,full=True)
                assert full==q[j],(n,i,j)
    late=[]
    for t in range(108,169,4):
        path=d/f'at{t}.bin'
        status=state(q[(t*10-1040)//step])
        if status=='ring':
            try:
                v,_=measure(path,h)
                late.append(dict(t=t,source=sha(path),**v))
            except (ValueError,AssertionError):pass
    if late:write(R/f'{n}_later.csv',late)
    e=float(read(R/f'{n}_obs.csv')[0]['energy'])
    block=read(d/'late.csv')
    drift=max(abs(float(z['energy'])-e) for z in block if float(z['energy'])>0)
    write(R/f'{n}_sanity.csv',[dict(case=n,energy=e,drift=drift,native_step=step/10,
        n=len(q),late_observations=len(late),disagreement=sum(int(x['agree'])==0 for x in q))])
    write(R/f'{n}_trace.csv',q)
    for f in d.glob('*.bin'):
        if f.name not in ['at104.bin','01040.bin']:f.unlink()
    print('verified',n,len(q),len(late),flush=True)
def main():
    verify();e,g=gate()
    assert len(e)==len(read(R/'features.csv'))
    assert {r['source'] for r in e}=={r['source'] for r in read(R/'features.csv')}
    compile_stage()
    # Alternate grids. Ensure at most one extra completed solve waits for analysis.
    conf={r['case']:r for r in read(R/'accepted.csv')}
    with ThreadPoolExecutor(max_workers=1) as executor:
        job=None
        for case,r in conf.items():
            par={k:float(v) for k,v in r.items() if k not in ['family','case']}
            for mesh in 'cf':
                n=case+mesh;h=H if mesh=='c' else .625
                d=W/n
                if (R/f'{n}_trace.csv').exists():continue
                src=d/'at104.bin'
                assert sha(src)==next(x['source'] for x in e if x['case']==n)
                copyfile(src,d/'state.bin')
                launch(par,d,104,220,h)
                if job is not None:job.result()
                job=executor.submit(audit,n,h,d)
        if job is not None:job.result()
if __name__=='__main__':main()
