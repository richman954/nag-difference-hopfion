"""Align wall origin with graph coordinates, leaving all other measurements intact."""
from forecast import *
import time
def check_prefix():
    bounds=[]
    for p in sorted(R.glob('*_prefix.csv')):
        margins=[float(t['wall']) for t in read(p) if t['wall']!='']
        if not margins:continue
        assert min(margins)-5>3
        bounds.append(dict(case=p.name.split('_')[0],original_min=min(margins),certified_lower=min(margins)-5))
    return bounds
def revised(d,n,h,q):
    # _trace has hard-coded Z0. A common translation leaves distances invariant.
    tc.ORIGIN=Z0.copy()
    checked=[];diff=[];stride=2 if n.endswith('c') else 1
    for i,r in enumerate(q):
        f=d/f'{1040+i*stride:05d}.bin'
        a=tc.measure(f,h)
        assert all(r[k]==str(a[k]) for k in r if k!='wall'),(n,i)
        if r['wall']!='':
            assert abs(float(r['wall'])-a['wall'])<=5.00000001
            diff.append(dict(t=r['t'],old_wall=r['wall'],corrected=a['wall']))
        if i==0 or i==len(q)-1 or state(r)!=state(q[i-1]):
            assert tc.measure(f,h,True)==a
        checked.append(a)
    write(R/(n+'_wall_audit.csv'),diff)
    target=R/(n+'_trace.csv')
    write(target.with_suffix('.tmp'),checked)
    target.with_suffix('.tmp').replace(target)
    (W/n/'aligned').touch()
    for p in d.glob('*.bin'):p.unlink()
def audit_all():
    out=check_prefix()
    for r in read(R/'features.csv'):
        n=r['case'];q=read(R/(n+'_trace.csv'));u=read(R/(n+'_wall_audit.csv'))
        prefix=read(R/(n+'_prefix.csv'))[-1]
        assert u[0]['old_wall']==prefix['wall']
        assert all(prefix[k]==q[0][k] for k in prefix if k!='wall')
        v=[a for a in q if a['wall']!='']
        for a,b in zip(v,u,strict=True):
            assert a['t']==b['t'] and a['wall']==b['corrected']
            assert abs(float(a['wall'])-float(b['old_wall']))<=5.00000001
    return out
def main():
    verify();check_prefix()
    for r in read(R/'features.csv'):
        n=r['case'];src=R/(n+'_trace.csv')
        if (W/n/'aligned').exists():continue
        for _ in range(3600):
            if src.exists():break
            time.sleep(1)
        time.sleep(.25)
        d=W/'review'/n;d.mkdir(exist_ok=True,parents=True)
        q=read(src);h=H[r['mesh']]
        if not all((d/f"{round(10*float(v['t'])):05d}.bin").exists() for v in q):
            # Repeat the same continuation when its sparse samples have expired.
            print('Regenerating for audit',n,flush=True)
            assert sha(W/n/'at104.bin')==r['at104']
            shutil.copyfile(W/n/'01040.bin',d/'01040.bin')
            shutil.copyfile(W/n/'at104.bin',d/'state.bin')
            run(next(a for a in design() if a['family']==n[:2]),h,d,104,240)
        revised(d,n,h,q)
        print('aligned',n,len(q),flush=True)
    write(S/'wall_bounds.csv',audit_all())
if __name__=='__main__':main()
