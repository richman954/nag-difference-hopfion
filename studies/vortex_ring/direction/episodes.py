"""Post-lock arithmetic checks. No fits, new classifications or inclusion criteria."""
from score import read, write, R, S
from pathlib import Path
import sys

def check(d):
    obs=read(d/'outcomes.csv')
    inputs=read(R/'features.csv')
    lookup={r['case']:r for r in inputs}
    rows=[]; pairs=[]; num=[]
    for r in inputs:
        n=r['case']
        u=read(R/(n+'_numeric.csv'))[0]
        b=read(R/(n+'_work.csv'))[0]
        num.append(dict(case=n,work=b['work'],requested=b['requested'],error=abs(float(b['work'])-float(b['requested'])),
                        **{k:u[k] for k in ('energy','drift','relative','n','full_checks','disputes')},
                        drift_over_work=float(u['drift'])/float(b['work'])))
    for z in obs:
        if z['step']!='0.2':continue
        end=float(z['stop']);n=z['case']
        first=z['first']
        start_minus_half='';right='';size='';other=''
        if first!='' and z['duration']!='':
            start_minus_half=round(float(first)-.1,5)
            right=end if z['first_censored']=='1' else round(float(z['first_return'])-.1,5)
            size=round(right-start_minus_half,5)
            assert abs(size-float(z['duration']))<1e-8
            other=round(float(z['joined'])-size,5)
            assert other>=0
        rows.append(dict(case=n,stop=z['stop'],family=z['family'],mesh=z['mesh'],join=z['join'],
                         logA=lookup[n]['logA'],entry_mid=start_minus_half,exit_mid_or_stop=right,
                         censored=z['first_censored'],first_duration=size,other_joined=other,joined=z['joined'],
                         recurrence=z['recurrence'],recovery=z['recovery'],wall=z['wall'],unknown=z['unknown']))
    ix={(r['case'],r['stop']):r for r in rows}
    for p in rows:
        if p['case'][2]!='p':continue
        q=ix[p['case'].replace('p','m'),p['stop']]
        def delta(k):return round(float(p[k])-float(q[k]),10) if p[k]!='' and q[k]!='' else ''
        pairs.append(dict(family=p['family'],mesh=p['mesh'],stop=p['stop'],plus=p['case'],minus=q['case'],
                 flagged=int(any(float(x[k]) for x in (p,q) for k in ('wall','unknown'))),
                 both_complete=int(all(x['censored']=='0' and x['first_duration']!='' for x in (p,q))),
                 **{'delta_'+k:delta(k) for k in ['logA','join','entry_mid','exit_mid_or_stop','first_duration','other_joined','joined','recurrence','recovery']}))
    for key,val in [('episode_accounting',rows),('paired_accounting',pairs),('numerics',num)]:write(d/(key+'.csv'),val)

if __name__=='__main__':check(Path(sys.argv[1]) if len(sys.argv)>1 else S)
