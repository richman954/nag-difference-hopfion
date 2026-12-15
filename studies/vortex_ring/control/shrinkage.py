"""Exploratory control for changes in ridge shrinkage when adding summaries."""
from summarize import *
from forecast import covariates,fit
def run(out):
    truth=truth_dev()
    test=read(R/'test_design.csv')
    tr=[r for r in read(R/'dev_design.csv') if truth.get(r['key']) in LABELS]
    for r in tr+test:r['blank']=0.
    rows=read(R/'test_actual.csv')
    y={r['key']:r['effect'] for r in rows if r['effect'] in LABELS}
    group=sorted(set(r['case'] for r in test))
    cols=covariates()
    table=[]
    for start,name in [('B','field'),('B','both'),('field','variation'),('field','signed'),('time_B','time_both')]:
        for scenario,keys in [('baseline',cols[start]),('zeros',cols[start]+['blank']*(len(cols[name])-len(cols[start]))),('added',cols[name])]:
            score=fit(tr,[truth[r['key']] for r in tr],test,keys)
            costs={p:[] for p in group}
            for r,q in zip(test,score):
                if r['key'] not in y:continue
                val=y[r['key']]
                costs[r['case']].append(sum((q[i]-(label==val))**2 for i,label in enumerate(LABELS)))
            means={k:float(mean(v)) for k,v in costs.items()}
            table.append(dict(base=start,extended=name,scenario=scenario,n_features=len(keys),loss=mean(means.values()),**means))
    write(out/'shrinkage.csv',table)
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else S)
