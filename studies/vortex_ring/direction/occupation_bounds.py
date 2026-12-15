"""Post-lock sensitivity only. Bound paired MAE changes for unresolved samples.

For fixed x and y, |x-t|-|y-t| is monotone on t in either direction.
Its extrema are attained at the two endpoints of the occupation interval.
These are bounds for sampled counts with fixed trapezoidal weights, conditional
on the resolved samples, not bounds on true continuous-time topology.
"""
from score import *
def compute(d):
    v=read(d/'outcomes.csv')
    f={r['case']:r for r in read(R/'forecasts.csv') if r['target']=='joined'}
    cases=[];rows=[]
    for m,s in [('c','0.2'),('f','0.2'),('f','0.1')]:
        for old,new in [('J','JA'),('J_history','JA_history'),('J','JA_residual'),('JA_signed','JA_absolute')]:
            vals=[]
            for r in v:
                if r['mesh']!=m or r['step']!=s or r['wall']!='0' or float(r['open_multi'])!=0:continue
                if r['stop']!='180':continue
                n=r['case']; a=float(r['joined']); b=round(a+float(r['unknown']),6)
                def diff(t):return abs(float(f[n][new])-t)-abs(float(f[n][old])-t)
                vals.append(dict(test=new+' minus '+old,mesh=m,step=s,case=n,family=r['family'],low_joined=a,high_joined=b,
                          delta_min=min(diff(a),diff(b)),delta_max=max(diff(a),diff(b))))
            groups=set(r['family'] for r in vals)
            def avg(k):return np.mean([np.mean([r[k] for r in vals if r['family']==g]) for g in sorted(groups)])
            if vals:rows.append(dict(test=vals[0]['test'],mesh=m,step=s,n=len(vals),families=len(groups),
                            incomplete=sum(z['low_joined']<z['high_joined'] for z in vals),
                            lower=avg('delta_min'),upper=avg('delta_max')))
            cases+=vals
    write(d/'occupation_bounds.csv',rows)
    write(d/'occupation_bounds_cases.csv',cases)
if __name__=='__main__':compute(Path(sys.argv[1]) if len(sys.argv)>1 else S)
