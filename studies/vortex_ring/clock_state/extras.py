"""Retrospective paired tests and an endpoint sensitivity check. No training."""
import inspect
import numpy as np
import confirm
from base import R,read,write,ticks
from risks import predict
def strict(n):
    ns=dict(vars(confirm))
    ns['CLOCK']=tuple(t//2 for t in ticks)
    src=inspect.getsource(confirm.classify).replace('130*5','170*5').replace('138*5, 139*5, 140*5','178*5, 179*5, 180*5')
    exec(src,ns)
    return dict(case=n,**ns['classify'](read(R/(n+'_trace.csv'))))
def crossed(q):
    d={r['key']:r for r in q}
    out=[]
    for x in read(R/'selected.csv'):
        a='P'+str(int(x['index'])+1)+'a';b=x['case']
        for k in 'nf':
            row=dict(A=a,B=b,which=k)
            for who,n in [('A',a),('B',b)]:
                for t in (96,104):
                    arm=d[n+'_'+str(t)+k]
                    for z in ['effect','shift','natural','join','arrival','both','warn','gap','closing','variation_logJ']:
                        row[who+str(t)+'_'+z]=arm[z]
            if all(row[role+str(t)+'_shift']!='' for role in 'AB' for t in [96,104]):
                row['interaction']=round((row['B104_shift']-row['B96_shift'])-(row['A104_shift']-row['A96_shift']),2)
            else:row['interaction']=''
            out.append(row)
    return out
def validate(folder,q,originals,audit):
    stricts=[strict(n) for n in originals+[r['key'] for r in q]]
    assert all(d['verdict']==read(R/(d['case']+'_outcome.csv'))[0]['outcome'] for d in stricts)
    write(folder/'persistence.csv',stricts)
    write(folder/'cross.csv',crossed(q))
    relabel=read(R/'relabel.csv')
    assert len(relabel)==4
    for category,name in [('pulse','P2a_112n'),('free','P2a')]:
        a,b=[r for r in relabel if r['arm']==category]
        assert a['initial']==b['initial'] and a['final']==b['final']
        assert float(a['verified_join_lag'])==float(b['verified_join_lag'])==round(float(read(R/(name+'_outcome.csv'))[0]['time'])-112,3)
    d=next(v for v in read(R/'main_design.csv') if v['key']=='P2a_112n')
    counterfactual=predict([dict(d,t=t) for t in [96,112]])
    audit(read(R/'clock_scores.csv'),counterfactual)
    write(folder/'relabel.csv',relabel);write(folder/'clock_scores.csv',counterfactual)

def episodes(names):
    """Descriptive contiguous runs only. Do not erase or reclassify earlier contacts."""
    from itertools import groupby
    out=[]
    for n in names:
        trace=read(R/(n+'_trace.csv'))
        def kind(x):
            return int(x['nloops']) if int(x['agree']) and int(x['nopen'])==1 else -1
        for i,(k,g) in enumerate(groupby(trace,kind)):
            z=list(g);a=float(z[0]['t']);b=float(z[-1]['t'])
            out.append(dict(case=n,sequence=i,loops=k,start=a,last=b,observed_span=round(b-a,3),
                 frames=len(z),right_censored=int(b==180)))
    return out
