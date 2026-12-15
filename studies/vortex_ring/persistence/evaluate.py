"""Family-balanced scoring and retrospective tests of duration, return and forecast quality."""
from forecast import *
import transfer
from decimal import Decimal
import sys
def leave_family(ds):
    out=[]
    for fam in sorted(set(d['family'] for d in ds)):
        inp=[r for r in ds if r['family']!=fam]
        out+=predictions(inp,[r for r in ds if r['family']==fam])
    return out
def scores(fitset,y,tag):
    lookup={r['case']:r for r in y}
    scores=[];calls=[]
    for t in targets:
        pred=[r for r in fitset if r['target']==t and r['case'] in lookup]
        for r in pred:
            calls.append(dict(dataset=tag,**r,actual=lookup[r['case']][t]))
        valid=[r for r in pred if lookup[r['case']][t]!='']
        group=sorted(set(r['family'] for r in valid))
        def loss(v,m):return (float(v[m])-float(lookup[v['case']][t]))**2
        def mean(p,m):
            return np.mean([loss(r,m) for r in valid if r['family']==p])
        for m in model:
            err=np.array([mean(p,m) for p in group])
            ref=np.array([mean(p,'present') for p in group])
            gain=ref-err
            omit=[np.mean(np.delete(gain,i)) for i in range(len(group))] if len(group)>1 else []
            scores.append(dict(dataset=tag,target=t,model=m,n=len(valid),families=len(group),
                positives=sum(lookup[r['case']][t] for r in valid),brier=np.mean(err) if len(err) else '',
                gain_vs_present=np.mean(gain) if len(err) else '',wins=sum(gain>1e-10),
                omit_min=min(omit) if omit else '',omit_max=max(omit) if omit else ''))
    return scores,calls
def summary(group,q):
    joined=[r for r in q if r['verified']==1]
    def frac(k):
        den=[r[k] for r in joined if r[k]!='']
        return len(den),sum(den),sum(den)/len(den) if den else ''
    row=dict(group=group,starts=len(q),families=len(set(r['family'] for r in q)),joined=len(joined),
        no_join=sum(r['verified']==0 for r in q),unresolved=sum(r['verified']=='' for r in q),
        returns=sum(r['regained'] for r in joined),return_episodes=sum(r['returns'] for r in q),
        first_returns_clear=sum(r['strictreturn']==1 for r in q),any_clear=sum(r['clear'] for r in q),
        rejoin=sum(r['rejoined'] for r in q),mean_joined=np.mean([r['joined'] for r in q]),
        mean_separate=np.mean([r['separate'] for r in q]),mean_unknown=np.mean([r['unknown'] for r in q]))
    for k in ['long2','long10','long20','back10','back20','back40','regained']:
        row[k+'_n'],row[k+'_yes'],row[k+'_fraction']=frac(k)
    return row
def comparisons(paths):
    a={z['case']:z for z in paths}
    contrasts=[]
    for v in read(T/'previous_cases.csv'):
        u=a[v['case']];b=a[v['key']]
        shift=b['joined']-u['joined'];unc=u['timing_halfwidth']+b['timing_halfwidth']
        contrasts.append(dict(case=v['case'],pulse=v['key'],panel=v['panel'],family=v['family'],t=v['t'],lead=v['lead'],mesh=v['mesh'],
             free_joined=u['joined'],pulse_joined=b['joined'],change=round(shift,4),bracket_low=round(shift-unc,4),bracket_high=round(shift+unc,4),
             free_first=u['first'],pulse_first=b['first'],free_return=u['first_return'],pulse_return=b['first_return']))
    return contrasts
def feature_summary(tags):
    out=[]
    for tag,ds in tags:
        for target in ['cond10','back20']:
            q=[r for r in ds if r[target]!='']
            for group in (0,1):
                b=[r for r in q if r[target]==group]
                for k in ['gap','point_gap','curvature','speed','closing','logJ','logsv','accel','gradnet','rel15_net','rel25_net','net_logJ','tv_logJ','excess_logJ','net_curvature','tv_curvature','tv_gradnet']:
                    v=[r[k] for r in b if k in r and np.isfinite(r[k])]
                    out.append(dict(dataset=tag,conditional_target=target,label=group,n=len(b),families=len(set(r['family'] for r in b)),
                                    metric=k,n_usable=len(v),median=np.median(v) if v else '',minimum=min(v) if v else '',maximum=max(v) if v else ''))
    return out
def audit_old(dest):
    events=[];controls=[]
    for n,*_ in oldcatalog():
        z=transfer.read_samples(T/(n+'_trace.csv'),Decimal(112),Decimal(180),Decimal('.2'))
        es,c=transfer.audit(n,z)
        events+=es;controls.append(c)
    write(dest/'transfer_edges.csv',events);write(dest/'transfer_paths.csv',controls)
    old,runs=oldpaths()
    lookup={v['case']:v for v in controls}
    for z in old:
        a=lookup[z['case']]
        assert a['n_losses']==z['n_joins'] and a['n_returns']==z['returns'] and not a['local_failures']
    write(dest/'pulse_comparison.csv',comparisons(old))
    return old,runs
def historical(dest):
    train=archive()
    write(dest/'archive_features.csv',train)
    scores0,calls=scores(leave_family(train),train,'historical')
    return train,scores0,calls
if __name__=='__main__':
    train,ss,fs=historical(S)
    write(S/'historical_scores.csv',ss)
    a,b=audit_old(S)
    for t in targets:print(t,[(z['model'],round(z['brier'],5)) for z in ss if z['target']==t])
    print(summary('legacy',a))
