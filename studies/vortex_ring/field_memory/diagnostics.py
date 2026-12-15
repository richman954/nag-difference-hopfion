"""Supplementary descriptive audits, including case-wise predictions for reuse."""
import sys
from compare import *
def checks(dest):
    cases=read(dest/'cases.csv')
    preds=read(dest/'predictions.csv')
    p={(r['case'],r['method']):r for r in preds}
    primary=[r for r in cases if r['fine']=='0']
    rows=[]
    for row in primary:
        n=row['case']
        out={k:row[k] for k in ('case','parent','sector','nearest48','late','primary','outcome','first','reason')}
        for method in ['A','B','C','D']:
            r=p[n,method]
            out[method+'_location']=int(float(r['location']))
            out[method+'_reconnection_score']=float(r['probability'])
        rows.append(out)
    table(dest/'case_forecasts.csv',rows)
    sector=np.array([int(r['sector']) for r in rows])
    fam=np.array([r['parent'] for r in rows])
    verified=np.array([r['outcome']!='unresolved' for r in primary])
    y=np.array([r['outcome']=='first_gap' for r in primary])
    valid=np.array([bool(r['late']) for r in primary])
    target=np.array([float(r['late'] or 'nan') for r in primary])
    overview=[]
    for s in [-1,0,1,2,3]:
        mask=(sector==s) if s>=0 else np.ones(len(y),bool)
        for m in ['TrainConstant','Fixed225','Nearest','A','B','C','D']:
            prob=np.array([float(p[r['case'],m]['probability']) for r in primary])
            site=np.array([float(p[r['case'],m]['location']) for r in primary])
            hits=(err(site,target)<=15)&valid&mask
            tp=(mask&verified&y&(prob>=.5)).sum()
            fp=(mask&verified&~y&(prob>=.5)).sum()
            a=mask&verified
            overview.append(dict(sector=s,model=m,eligible=(valid&mask).sum(),hits=hits.sum(),
                resolved=a.sum(),reconnect=(a&y).sum(),rebound=(a&~y).sum(),true_positive=tp,false_positive=fp,
                correct=(a&((prob>=.5)==y)).sum()))
    table(dest/'counts.csv',overview)
    x=[]
    for base in ['S0P0','S1P0','S2P0','S3P0','S0P3','S1P3']:
        code=base+('f' if base.endswith('0') else 'x')
        a,b=[read(R/(n+'_result.csv'))[0] for n in [base,code]]
        diff=err(float(a['late'] or 'nan'),float(b['late'] or 'nan'))
        x.append(dict(case=base,choice='planned' if base.endswith('0') else 'posthoc',primary=a['outcome'],
            refined=b['outcome'],site=a['late'],new_site=b['late'],change=diff,join=a['first'],new_join=b['first'],
            max_abs_sampled_energy_change=b['max_energy_drift']))
    table(dest/'refinement.csv',x)
    z=np.arange(240)
    error=err(z,target[valid,None])
    fixed=weights(fam[valid])@error
    table(dest/'fixed_site_audit.csv',[dict(site=i,MAE=fixed[i],hits=(error[:,i]<=15).sum()) for i in range(240)])
    # Compare within each outcome only as a descriptive diagnostic, never as a predictor.
    groups=[]
    for k in ['first_gap','no_gap','unresolved']:
        use=np.array([r['outcome']==k for r in primary])&valid
        if not use.any():continue
        for m in ['Nearest','A','B','C','D']:
            vals=np.array([float(p[r['case'],m]['MAE'] or 'nan') for r in primary])
            groups.append(dict(group=k,method=m,n=use.sum(),hits=(vals[use]<=15).sum(),MAE=weights(fam[use])@vals[use]))
    table(dest/'by_outcome.csv',groups)
if __name__=='__main__':checks(Path(sys.argv[1]))
