"""Post-lock measurement audit. Inspect brief exceptions without changing labels."""
from score import *
from scipy.spatial.distance import pdist
U=P/'exceptions'

def retain(n,t):
    p=U/n
    p.mkdir(exist_ok=True,parents=True)
    h=H[n[-1]]
    ticks=sorted({i for j in t for i in range(j-2,j+3,2 if n.endswith("c") else 1)})
    if all((p/f'{i:05d}.bin').exists() for i in ticks):return
    d=W/('repeat_'+n)
    d.mkdir(exist_ok=True)
    row=next(s for s in read(R/'features.csv') if s['case']==n)
    assert sha(W/n/'at104.bin')==row['at104']
    shutil.copyfile(W/n/'at104.bin',d/'state.bin')
    run(next(s for s in design() if s['family']==n[:2]),h,d,104,(max(t)+11)//10)
    for i in ticks:shutil.copyfile(d/f'{i:05d}.bin',p/f'{i:05d}.bin')
    for f in d.glob('*.bin'):f.unlink()
    print('Retained',n,t,flush=True)

def run_audit(d):
    tc.ORIGIN=Z0.copy()
    result=[]
    for path in sorted(U.glob('*/*.bin')):
        name=path.parent.name;h=H[name[-1]];t=int(path.stem)/10
        old=next(y for y in read(R/(name+'_trace.csv')) if float(y['t'])==t)
        a=tc.measure(path,h,True)
        assert all(str(z)==old[k] for k,z in a.items())
        n,stride=tc._index(h);data=tc._read(path,n)
        lookup=tc._lookup(n);lookup[data['id']]=np.arange(len(data),dtype=np.int32)
        try:
            q,faces=tc._faces(data,n,stride,lookup,True)
            lines,loops,bad=tc._trace(data,h,n,stride,q,faces)
        finally:lookup[data['id']]=-1
        for j,l in enumerate(sorted(loops,key=tc.extent,reverse=True) or [None]):
            result.append(dict(case=name,t=t,h=h,state=state(a),agree=a['agree'],nloops=len(loops),cycles=a['cycles'],
                bad=bad,ambiguous=a['ambiguous'],loop=j+1 if l is not None else '',
                vertices=len(l) if l is not None else '',length=tc.extent(l) if l is not None else '',
                diameter=max(pdist(l)) if l is not None else '',diameter_cells=max(pdist(l))/h if l is not None else '',
                clearance=np.min([l-tc.ORIGIN,tc.BOX+tc.ORIGIN-l]) if l is not None else ''))
    if result:write(d/'exception_geometry.csv',result)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--retain':
        for v in sys.argv[2:]:
            n,t=v.split('=');retain(n,list(map(int,t.split(","))))
    else:run_audit(Path(sys.argv[1]) if len(sys.argv)>1 else S)
