"""Exploratory endpoint audit. Does a close approach or outward motion imply a switch?"""
from classify import *
from pathlib import Path
import sys

def contrast(dest):
    rows=[]
    for p in read(dest/'paths.csv'):
        n=p['case']
        old=p['panel'].startswith('old')
        z=grid(read((T if old else R)/(n+'_trace.csv')),int(p['start']),int(p['stop']),2)
        assert all(state(v)!='unknown' for v in z)
        # Measure proximity only in the initially separate interval.
        before=list(itertools.takewhile(lambda v:state(v)=='ring',z))
        distance=[float(v['gap']) for v in before]
        first=next((v['t'] for v in before if float(v['gap'])<=2),'')
        item=dict(case=n,panel=p['panel'],family=p['family'],mesh=p['mesh'],min_before=min(distance),
            below1=int(min(distance)<=1),below2=int(min(distance)<=2),first_le2=first,first_join=p['first'],
            return_t=p['first_return'],gap_change1='',gap_variation1='',rejoin6='',sustained2by6='',separate6='',gap6='',gap_end='',length_ratio_end='')
        if p['first_return']:
            b=float(p['first_return'])
            after=grid(z,int(p['start']),int(p['stop']),2)
            part=[x for x in after if b<=float(x['t'])<=b+6+1e-9]
            assert len(part)==31 and all(state(k)=='ring' for k in part[:6])
            gaps=[float(v['gap']) for v in part[:6]]
            separate=list(itertools.takewhile(lambda v:state(v)=='ring',part))
            rejoin=int(len(separate)<len(part))
            item.update(gap_change1=gaps[5]-gaps[0],gap_variation1=abs(np.diff(gaps)).sum(),rejoin6=rejoin,
                sustained2by6=int(clearance(separate,2,.2)!=''),separate6=1-rejoin,gap6=part[-1]['gap'])
            if state(z[-1])=='ring':
                item.update(gap_end=z[-1]['gap'],length_ratio_end=float(z[-1]['length'])/float(p['prior_ring']))
        rows.append(item)
    write(dest/'proximity.csv',rows)
    stats=[]
    for name,ls in [('earlier',[x for x in rows if x['panel'].startswith('old')])]+[(k,[x for x in rows if x['panel']==k]) for k in ['new_coarse','new_fine']]:
        ret=[x for x in ls if x['return_t']!='']
        stats.append(dict(group=name,n=len(ls),close2=sum(x['below2'] for x in ls),joined=sum(x['first_join']!='' for x in ls),
              close2_nojoin=sum(x['below2'] and x['first_join']=='' for x in ls),close1_nojoin=sum(x['below1'] and x['first_join']=='' for x in ls),
              returns=len(ret),widened1=sum(x['gap_change1']>0 for x in ret),rejoined6=sum(x['rejoin6'] for x in ret),
              widened_and_rejoined=sum(x['gap_change1']>0 and x['rejoin6'] for x in ret),sustained_by6=sum(x['sustained2by6'] for x in ret)))
    write(dest/'proximity_summary.csv',stats)
    for x in stats:print(x)
if __name__=='__main__':contrast(Path(sys.argv[1]) if len(sys.argv)>1 else S)
