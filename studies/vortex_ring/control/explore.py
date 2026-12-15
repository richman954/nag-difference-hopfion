"""Post hoc diagnostics. These are kept separate from the frozen predictions."""
from summarize import *
def explore(out):
    ref=read(out/'cases.csv')
    dev=[r for r in ref if r['stage']=='dev' and r['effect'] in LABELS]
    test=[r for r in ref if r['stage']=='test' and r['effect'] in LABELS]
    def group(rows):return sorted({q['case'] for q in rows})
    def equal(rows,fn):
        return mean(mean(fn(r) for r in rows if r['case']==n) for n in group(rows))
    freq=[equal(dev,lambda q:float(q['effect']==k)) for k in LABELS]
    comparison=[]
    for method,p in [('always_help',[0.,0.,1.]),('parent_weighted_dev_rates',freq)]:
        best=LABELS[np.argmax(p)]
        score=equal(test,lambda r:sum((v-(r['effect']==c))**2 for v,c in zip(p,LABELS)))
        comparison.append(dict(method=method,n=len(test),correct=sum(z['effect']==best for z in test),loss=score,
                                **dict(zip(LABELS,p))))
    write(out/'comparators.csv',comparison)
    scores={r['model']:r for r in read(out/'test_scores.csv')}
    real=read(R/'test_forecasts.csv')
    bykey={r['key']:r for r in real}
    counts=[]
    for m in ['pilot']+FAMILY:
        for label in LABELS:
            counts.append(dict(model=m,actual=label,**{guess:sum(z['effect']==label and bykey[z['key']][m]==guess for z in test) for guess in LABELS}))
    write(out/'confusion.csv',counts)
    scores2=read(out/'test_parents.csv')
    diff=[]
    for a,b in [('B','field'),('B','both'),('time_B','time_both'),('field','signed'),('field','variation'),('signed','variation'),('clock','B')]:
        delta={n:float(next(z['loss'] for z in scores2 if z['case']==n and z['model']==a))-float(next(z['loss'] for z in scores2 if z['case']==n and z['model']==b)) for n in group(test)}
        use=[mean(v for m,v in delta.items() if m!=n) for n in delta]
        diff.append(dict(reference=a,new_model=b,gain=mean(delta.values()),parents_improved=sum(v>0 for v in delta.values()),drop_one_low=min(use),drop_one_high=max(use),**delta))
    write(out/'diagnostics.csv',diff)
    q=read(R/'angular.csv');checks=[]
    for t in range(72,113,4):
        subset=[r for r in q if int(r['t'])==t]
        assert len(subset)==7
        def g(z,k):return float(z['gradnet_'+str(k)])
        for z in subset:
            v=next(a for a in read(R/(z['case']+'_observations.csv')) if int(a['t'])==t)
            assert abs(g(z,24)-float(v['gradnet']))<1e-10
        primary=[z for z in subset if not z['case'].endswith('r')]
        checks.append(dict(t=t,pulse_time=int(t in TIMES),positive=sum(g(z,24)>0 for z in primary),
                      negative=sum(g(z,24)<0 for z in primary),fine_gradient=next(g(r,24) for r in subset if r['case'].endswith('r')),
                      min_gradient=min(g(z,24) for z in primary),max_gradient=max(g(z,24) for z in primary),
                      max_change_24_to_96=max(abs(g(z,24)-g(z,96)) for z in subset),
                      sign_disagreements=sum(np.sign(g(z,24))!=np.sign(g(z,96)) for z in subset)))
    write(out/'gradient.csv',checks)
    comparison=[]
    for t in TIMES:
        for cohort in ['dev','test','fine']:
            rows=[r for r in ref if r['stage']==cohort and int(r['t'])==t]
            resolved=[r for r in rows if r['effect'] in LABELS]
            comparison.append(dict(stage=cohort,t=t,**summary_row(rows),parents=len(group(rows)),
                         grad_positive=sum(float(r['gradnet'])>0 for r in rows),
                         benefit_fraction=mean(float(r['effect']=='help') for r in resolved) if resolved else ''))
    write(out/'clock.csv',comparison)
if __name__=='__main__':explore(Path(sys.argv[1]) if len(sys.argv)>1 else S)
