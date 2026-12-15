"""Retrospective model checks. This script was added after seeing the 8 new outcomes."""
from compare import *
def check(out):
    primary=read(R/'present.csv');u=read(R/'external_present.csv')
    saved=read(out/'new_cases.csv')
    matched={v['parent'] for v in read(R/'matching.csv') if int(v['matched'])}
    y=labels(u)
    assert all(a['case']==b['case'] for a,b in zip(u,saved,strict=True))
    rows=[]
    def score(k,p,train,base,source='retrospective'):
        e=(p-y)**2
        benefit=(base-y)**2-e
        leave=(benefit.sum()-benefit)/(len(y)-1)
        rows.append(dict(model=k,training_n=train,status=source,Brier=e.mean(),hits=sum((p>=.5)==y),
            gain_vs_B=benefit.mean(),improved=sum(benefit>1e-9),worse=sum(benefit< -1e-9),omit_one_min_gain=leave.min(),
            omit_one_max_gain=leave.max(),**{v['case']:val for v,val in zip(u,p)}))
    for key in ['B','rel35_out','rel35_in','lab35_net','rel35_net']:
        score(key,fmat(saved,[key])[:,0],48,fmat(saved,['B'])[:,0],'locked_predictions')
    for limited in (False,True):
        pool=[r for r in primary if r['parent'] in matched or not limited]
        g=meta(pool)[0]
        def predict(x):return fit(x[:len(pool)],labels(pool),g,x[len(pool):])
        both=pool+u
        b=predict(fmat(both,B))
        if not limited:
            for k in ['geometry','B_core']:
                score(k,predict(fmat(both,definitions()[k])),len(pool),b)
        else:
            x=fmat(both,definitions()['rel35_both']); h=hist_matrix(both)
            for k,p in [('B',b),('instant',predict(x)),('past_means',predict(np.column_stack([x,h.mean(1)]))),
                      ('ordered',predict(np.column_stack([x,h.reshape(len(both),-1)])))]:
                score(k,p,len(pool),b)
    table(out/'retrospective.csv',rows)
    combined=[]
    for src,observations,scored in [('grouped',primary,read(out/'forecasts.csv')),('new_angles',u,saved)]:
        for row,z in zip(observations,scored,strict=True):
            assert row['case']==z['case']
            obs=outcomes_file(row['case'])
            v=dict(panel=src,case=row['case'],background=row['parent'],degrees=row['degrees'],cutoff=48,
                   work=row['work'],arc_gap=row['gap'],closing_speed=row['closing'],
                   **{k:row[k] for k in ['lab35_net','rel35_net','rel35_in','rel35_out']},
                   outcome={'first_gap':'join','no_gap':'intact_rebound','unresolved':'unresolved'}[obs['outcome']],
                   first_join_time=obs['time'] if obs['outcome']=='first_gap' else '')
            for k in ['gap','gap_closing','B','lab35_net','rel35_net','rel35_in','rel35_out','rel35_both','compact']:
                v['score_'+k]=z[('score_' if src=='grouped' else '')+k]
            combined.append(v)
    table(out/'combined.csv',combined)
if __name__=='__main__':check(Path(sys.argv[1]))
