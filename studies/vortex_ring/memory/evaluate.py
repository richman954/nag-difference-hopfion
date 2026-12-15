"""Replay from sealed pilot records. Recompute forecasts before reading late data."""
from pathlib import Path
import csv
import sys
from math import isclose
from statistics import median
import numpy as np

def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def gap(i,j):
    return abs((int(i)-int(j)+120)%240-120)

def arc(z):
    """Equal-duration trapezoids, independently of the solver's rolling window."""
    if z.shape!=(4,240) or not np.isfinite(z).all():raise ValueError("Need four intact ring observations")
    y=(z[0]+2*z[1]+2*z[2]+z[3])/6
    return min(range(240),key=lambda j:sum(y[(j+k)%240] for k in range(30)))

def response(a):
    """Independent early dip and signed/absolute decomposition."""
    if len(a)!=49 or not np.isfinite(a).all():raise ValueError("History must end at 48")
    trough=min(range(1,39),key=a.__getitem__)
    drop=a[0]-a[trough]
    passed=drop>=.02 and min(a[-3:])-a[trough]>=.8*drop
    delta=np.diff(a)
    up=delta[delta>0].sum()
    down=-delta[delta<0].sum()
    return trough,int(passed),float(up-down),float(up+down),float(min(up,down))

def judge(rows,end):
    """Independent from the compiled field evolution. End is 140 or 180."""
    clocks=[*range(305,375,5),*range(375,end*5+1)]
    if end not in (140,180) or [float(r['t']) for r in rows]!=[i/5 for i in clocks]:
        raise ValueError('Incomplete clock')
    counts=[]
    for r in rows:
        agree=(int(r['nloops'])==int(r['cycles']) and int(r['nopen'])==int(r['wopen'])
               and int(r['bad'])==int(r['ambiguous'])==0)
        assert agree==bool(int(r['agree']))
        counts.append(int(r['nloops']) if agree and int(r['nopen'])==1 else None)
    intact=all(n==1 for n,k in zip(counts,clocks) if k<=500)
    k=next((i for i,x in enumerate(counts) if x!=1),len(rows))
    if k==len(rows):
        g=[float(r['gap']) for r in rows]
        tmin=clocks[g.index(min(g))]/5
        tail=g[-51:]
        growth=sum(tail)/51-min(g)
        clear=min(float(r['wall']) for r in rows)>3
        if clear and tmin<end-10 and growth>=1:return 'no_gap',intact
    elif k>0 and counts[k]==0:
        before=rows[k-1];first=rows[k]
        duration=next((i-1 for i in range(k,len(rows)) if counts[i]!=0),len(rows)-1)
        gain=float(first['open_length'])-float(before['open_length'])
        if (float(before['gap'])<=2 and float(before['wall'])>3 and
            gain>=.5*float(before['length']) and clocks[duration]-clocks[k]>=5):
            return 'first_gap',intact
    return 'unresolved',intact

def summarize(folder):
    predictions=read(folder/'locked.csv')
    runlist=[r['case'] for r in predictions]
    assert runlist==[str(i)+s for i in range(1,5) for s in 'pm']
    curves=read(folder/'curves.csv')
    snap={q['case']:q for q in read(folder/'snapshot.csv')}
    for r in predictions:
        sub=[q for q in curves if q['case']==r['case']]
        assert [int(v['time']) for v in sub]==list(range(49))
        results=response([float(v['weak_arc_logJ']) for v in sub])
        for val,key in zip(results,['trough','recovered','signed','total_variation','reversal']):
            assert isclose(val,float(r[key]),abs_tol=1.e-12)
        assert max(0,30-gap(r['initial'],r['projected']))==int(r['shared'])
    summary=[];scores=[]
    methods=['initial','weak','near','projected','drawdown','variation','net','combined','instant']
    for r in predictions:
        b=r['case']
        outcome=read(folder/(b+'140.csv'))[0]
        rows=read(folder/(b+'140_trace.csv'))
        verdict,valid=judge(rows,140)
        assert outcome['verdict']==verdict and outcome['case']==b
        final=verdict
        extra=''
        if verdict=='unresolved':
            longer=read(folder/(b+'180_trace.csv'))
            assert longer[:len(rows)]==rows
            extra,_=judge(longer,180)
            assert extra==read(folder/(b+'180.csv'))[0]['verdict']
            final=extra
        real=outcome['peak']
        if real!='':
            assert valid and arc(np.load(folder/(b+'_late.npy')))==int(real)
        else:assert not valid or outcome['location'].startswith('tracking')
        report={'case':b,'angle':r['angle'],'offset':r['offset'],'chirp':r['chirp'],
            'initial':r['initial'],'projected':r['projected'],'shared':r['shared'],
            'drop':r['drop'],'trough':r['trough'],'recovered':r['recovered'],
            'signed':r['signed'],'total_variation':r['total_variation'],'reversal':r['reversal'],
            'forecast_gap':r['forecast_gap'],'instant_gap':snap[b]['instant_gap'],
            'energy0':outcome['energy0'],'energy_drift':float(outcome['energy_end'])-float(outcome['energy0']),
            'peak':real,'verdict140':verdict,'verdict180':extra,
            'first_join':outcome['first_join'],'rebound140':outcome['rebound']}
        for k in ('angle_join','projected_join','instant_join'):
            flag=int(snap[b][k] if k=='instant_join' else r[k])
            report[k]=flag
            report[k+'_correct']='' if final=='unresolved' else int(flag==(final=='first_gap'))
        summary.append(report)
        for method in methods:
            pred=int(snap[b]['estimate'] if method=='instant' else r[method])
            err=gap(pred,real) if real!='' else ''
            scores.append(dict(case=b,rule=method,predicted=pred,observed=real,error=err,
                         hit=int(err<=15) if err!='' else ''))
    grouped=[]
    for key in methods:
        vals=[s for s in scores if s['rule']==key and s['hit']!='']
        paired=[{s['case'][-1]:s['hit'] for s in vals if s['case'][0]==str(i)} for i in range(1,5)]
        errors=[s['error'] for s in vals]
        grouped.append(dict(rule=key,eligible=len(vals),hits=sum(s['hit'] for s in vals),
            median_error=median(errors) if errors else '',both_hits=sum(len(p)==2 and all(p.values()) for p in paired),
            eligible_pairs=sum(len(p)==2 for p in paired)))
    save(folder/'results.csv',summary)
    save(folder/'scores.csv',scores)
    save(folder/'performance.csv',grouped)
if __name__=='__main__':summarize(Path(sys.argv[1]))
