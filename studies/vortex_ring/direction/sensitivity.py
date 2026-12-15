"""Post-lock sensitivity. Require complete four-arm groups for each target.
Keep the original fitted models as they were. Report unresolved frames."""
from score import *
def report(d):
    cases=read(R/'features.csv')
    paths=read(d/'outcomes.csv')
    fv=read(R/'forecasts.csv')
    bad=[];output=[]
    for r in cases:
        n=r['case'];z=read(R/(n+'_trace.csv'))
        for i,x in enumerate(z):
            if state(x)=='unknown':
                bad.append(dict(case=n,previous=state(z[i-1]) if i else '',following=state(z[i+1]) if i+1<len(z) else '',**x))
    sample=[r for r in paths if r['step']=='0.2' and r['stop']=='180']
    for target in bounds:
        k=target.split('_')[0]
        families=sorted(set(r['family'] for r in sample))
        clean=[f for f in families if sum(ok(t,k) for t in sample if t['family']==f)==4]
        if not clean:continue
        for m in 'cf':
            x=[p for p in sample if p['mesh']==m and p['family'] in clean]
            val=next(row for row in losses(x,fv,m)[0] if row['target']==target)
            assert len(x)==len(clean)*2==val['n']
            output.append(dict(groups=' '.join(clean),**val))
    write(d/'complete_pairs.csv',output)
    if bad:write(d/'unresolved_frames.csv',bad)
    elif (d/'unresolved_frames.csv').exists():(d/'unresolved_frames.csv').unlink()
if __name__=='__main__':report(Path(sys.argv[1]) if len(sys.argv)>1 else S)
