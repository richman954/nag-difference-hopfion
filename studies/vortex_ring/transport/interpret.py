"""Build transparent counts and the post hoc time-of-intervention table."""
from compare import *
def tables(out):
    tags=['G41p','G41pr']
    selection=[]
    def rows(n):
        return read(R/(n+'_trace.csv'))
    for name in tags:
        y=outcomes_file(name)
        for suffix in ('','48a','48b','80b','112b','128b','144b','150b'):
            n=name+suffix
            if suffix and int(suffix[:-1])>=float(y['time'] or 'inf'):continue
            a=outcomes_file(n); trace=rows(n)
            join=[int(q['nloops'])==0 and int(q['agree'])==1 and int(q['nopen'])==1 for q in trace]
            idx=np.flatnonzero(join)
            duration=''
            if len(idx):
                i=int(idx[0]);j=i
                while j+1<len(trace) and join[j+1]:j+=1
                duration=round(float(trace[j]['t'])-float(trace[i]['t']),3)
            p=read(R/(n+'_power.csv'))[0] if suffix else {}
            selection.append(dict(case=n,mesh='primary' if name=='G41p' else 'refined',
                start=p.get('t',''),sign=p.get('sign',''),added=p.get('work',''),min_clearance=p.get('clearance',''),
                verdict=a['outcome'],join_observation=a['time'],duration=duration,minimum_gap=a['gap'],loops_at_180=trace[-1]['nloops'],
                mean_gap_170_180=round(np.mean([float(z['gap']) for z in trace[-51:]]),6) if all(z['gap'] for z in trace[-51:]) else ''))
    table(out/'timing.csv',selection)
    obs=read(R/'present.csv');y=labels(obs);fam,folds=meta(obs)
    v=read(out/'forecasts.csv')
    counts=[]
    for key in ['frequency','gap','gap_closing','geometry','B','lab35_net','rel35_net','rel35_in','rel35_out','rel35_both','compact','one','two','three']:
        a=fmat(v,['score_'+key])[:,0]
        ok=np.isfinite(y)
        counts.append(dict(method=key,n=ok.sum(),true_join=np.sum((y==1)&(a>=.5)),false_join=np.sum((y==0)&(a>=.5)),
            missed=np.sum((y==1)&(a<.5)),true_rebound=np.sum((y==0)&(a<.5))))
    table(out/'counts.csv',counts)
    summary=[]
    for n in sorted(f.name[:-12] for f in R.glob('*_outcome.csv')):
        z=outcomes_file(n);last=rows(n)[-1]
        summary.append(dict(**z,final_loops=last['nloops'],final_open=last['nopen']))
    table(out/'all_trajectories.csv',summary)
if __name__=='__main__':tables(Path(sys.argv[1]))
