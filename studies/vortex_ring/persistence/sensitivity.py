"""Finite observed probabilities and no-assumption censoring bounds."""
from classify import *
def timing(rows,tag):
    q=[v for v in rows if v['verified']==1];out=[]
    for t in [10,20,40,60,80,100]:
        seen=negative=unresolved=0
        for r in q:
            # A witnessed return can be confirmed after crossing the lag.
            if r['return_lag']!='':
                if float(r['return_lag'])<=t:seen+=1
                else:negative+=1
            elif float(r['first_span'])>=t:negative+=1
            else:unresolved+=1
        assert seen+negative+unresolved==len(q)
        out.append(dict(group=tag,lag=t,first_joins=len(q),n_seen=seen,still_joined_at_lag=negative,unknown=unresolved,
            lower=seen/len(q) if q else '',upper=(seen+unresolved)/len(q) if q else ''))
    return out
def explore(dest,paths,runs,until):
    vols=[]
    for tag in ['old_free','old_pulse','old_other','new_coarse','new_fine']:
        rows=[v for v in paths if v['panel']==tag];vols+=timing(rows,tag)
    vols+=timing([v for v in paths if v['panel'].startswith('old')],'all_previous')
    write(dest/'return_bounds.csv',vols)
    checks=[]
    for m in ['c','f']:
        for q in sorted([v for v in until if v['mesh']==m],key=lambda z:z['case']):
            z=next(x for x in paths if x['case']==q['case'])
            checks.append(dict(case=q['case'],family=q['family'],mesh=m,first180=q['first'],first220=z['first'],
                returns180=q['returns'],returns220=z['returns'],clear180=q['clear'],clear220=z['clear'],
                joined180=q['joined'],joined220=z['joined'],added_joined=round(z['joined']-q['joined'],6),
                end180=q['end_state'],end220=z['end_state']))
    write(dest/'horizon.csv',checks)
    for every,subset in [('old',[p for p in paths if p['panel'].startswith('old')]),('new',[p for p in paths if p['panel'].startswith('new')])]:
        for p in subset:
            r=[x for x in runs if x['case']==p['case']]
            for a,b in zip(r[:-1],r[1:]):assert abs(b['start']-a['last']-p['step'])<1e-8
            assert abs(sum(x['mid_duration'] for x in r)-(p['stop']-p['start']))<1e-7
