"""Read a locked set of time-104 checkpoints and evolve through 240 without forcing."""
from concurrent.futures import ThreadPoolExecutor
from forecast import *
def extract(r):
    n=r['case'];h=H[r['mesh']];d=W/n
    stride=2 if r['mesh']=='c' else 1
    q=[tc.measure(d/f'{k:05d}.bin',h) for k in range(1040,2401,stride)]
    assert all(str(v)==read(R/(n+'_prefix.csv'))[-1][k] for k,v in q[0].items())
    audited=set()
    for i,row in enumerate(q):
        if not i or row['t'] in (180,240) or state(row)!=state(q[i-1]):
            for j in (max(i-1,0),i):
                if j in audited:continue
                audited.add(j)
                assert tc.measure(d/f'{1040+stride*j:05d}.bin',h,True)==q[j]
    diag=[v for v in read(d/'late.csv') if float(v['mass'])>0]
    E=float(read(R/(n+'_work.csv'))[0]['energy'])
    energy180=energy.diagnostic(full(d/'at180.bin',h)[1],h)
    assert abs(energy180-float(next(v['energy'] for v in diag if float(v['t'])==180)))<.001
    drift=max(abs(float(v['energy'])-E) for v in diag)
    write(R/(n+'_numeric.csv'),[dict(case=n,source=r['at104'],energy=E,drift=drift,relative=drift/E,
        energy180=energy180,full_checks=len(audited),n=len(q),disputes=sum(1-int(v['agree']) for v in q))])
    write(R/(n+'_trace.csv'),q)
    for f in d.glob('*.bin'):
        if f.name not in ('at104.bin','01040.bin'):f.unlink()
    print('trace verified',n,len(q),flush=True)
def main():
    verify()
    z=read(R/'features.csv')
    assert all(sha(W/r['case']/'at104.bin')==r['at104'] for r in z)
    byname={r['family']:r for r in design()}
    with ThreadPoolExecutor(max_workers=1) as executor:
        job=None
        for r in z:
            n=r['case'];h=H[r['mesh']];d=W/n
            if (R/(n+'_trace.csv')).exists():continue
            shutil.copyfile(d/'at104.bin',d/'state.bin')
            run(byname[r['family']],h,d,104,240)
            print('reached 240',n,read(d/'late.csv')[-1]['elapsed_s'],flush=True)
            if job:job.result()
            job=executor.submit(extract,r)
        if job:job.result()
    print('finished all',len(z),flush=True)
if __name__=='__main__':main()
