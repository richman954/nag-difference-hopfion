"""Rescore the saved-data comparison without any imports from the original analyses."""
from pathlib import Path
from statistics import mean
from collections import defaultdict
import csv
import itertools
import sys

ROOT=Path(__file__).resolve().parent
TICKS=list(range(610,750,10))+list(range(750,1801,2))
CAP=dict(gap=.15,point_gap=.18,axial=.25,lateral=.25,curvature=.006,radius=.12,
         speed=.01,closing=.01,logJ=.02,logsv=.012)

def read(name):
    with (ROOT/name).open(newline='') as f:return list(csv.DictReader(f))

def save(dest,name,rows):
    with (dest/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def describe(bits):
    assert len(bits)==len(TICKS) and set(bits)<={'0','1'}
    track=list(zip(TICKS,map(int,bits)))
    assert all(s==0 for t,s in track if t<=1120)
    # Exact integer steps in twentieths of a model time unit.
    def occupancy(cut):
        return sum((s+r)*(b-a) for (a,s),(b,r) in zip(track,track[1:]) if a>=cut)
    frames=[list(seq) for s,seq in itertools.groupby(track,key=lambda v:v[1]) if s]
    starts=[seq[0][0] for seq in frames]
    ends=[seq[-1][0] for seq in frames]
    durations=[e-a for a,e in zip(starts,ends)]
    area=sum(2*t+2+2*int(e<1800) for t,e in zip(durations,ends))
    assert occupancy(610)==occupancy(1120)==area
    return dict(onset=starts[0] if starts else None,span=durations[0] if starts else None,
                back=ends[0]+2 if ends and ends[0]<1800 else None,episodes=len(frames),
                spans=sum(durations),area=area,final=int(bits[-1]=='0'),
                first2=next((a for a,l in zip(starts,durations) if l>=20),None))

def branches(paths):
    for prep in ('P1a','P2a'):
        for grid,tail in [('primary',''),('finer','r')]:
            name=prep+tail
            base=paths[name]
            for arm,code in [('unforced',''),('near pulse at 112','_112n'),('far pulse at 112','_112f')]:
                r=paths[name+code]
                yield dict(grid=grid,arm=arm,case=name+code,first_join=r['onset']/10,
                    first_shift=(r['onset']-base['onset'])/10,first_episode_span=r['span']/10,
                    first_loop_return=r['back']/10,joined_episodes=r['episodes'],
                    observed_joined_span=r['spans']/10,sampled_joined_time=r['area']/20,
                    sampled_time_change=(r['area']-base['area'])/20,first_two_unit_episode=r['first2']/10,
                    first_two_unit_shift=(r['first2']-base['first2'])/10,final_state=r['final'])

def decisions(paths):
    for x in read('warnings.csv'):
        a,b=paths[x['case']],paths[x['key']]
        assert (a['onset'] is None)==(b['onset'] is None)
        delta=b['onset']-a['onset'] if a['onset'] else 0
        warning=int(float(x['clock'])>=.2)
        assert warning==int(float(x['both'])>=.2)
        yield dict(case=x['key'],warning=warning,first_shift=delta/10 if a['onset'] else '',
            original_harm=int(delta<=-20),original_neutral=int(abs(delta)<20),
            extra_joined=(b['area']-a['area'])/20)

def locations():
    cases=read('memory.csv')
    assert len(cases)==40 and len(set(r['parent'] for r in cases))==32
    reference=None
    for name in ['sector_fixed','nearest48','A','B','C','D']:
        err=defaultdict(list)
        loss=defaultdict(list)
        hits=set()
        for r in cases:
            p=r['parent']
            sector=int(r['sector'])
            if name=='sector_fixed':start=(225+60*sector)%240
            elif name=='nearest48':start=int(r[name])
            else:
                start=int(r[name+'_location'])
                loss[p].append((float(r[name+'_reconnection_score'])-int(r['outcome']=='first_gap'))**2)
            d=abs((start-int(r['late'])+120)%240-120)
            err[p].append(d)
            if d<=15:hits.add(r['case'])
        if reference is None:reference=hits
        assert hits==reference
        sector_losses={'sector_'+str(s):round(mean(mean(v) for k,v in loss.items() if int(k[1])==s),10)
                       if loss else '' for s in range(4)}
        yield dict(method=name,hits=len(hits),hit_fraction=mean(mean(int(e<=15) for e in v) for v in err.values()),
            mae=mean(mean(v) for v in err.values()),brier=round(mean(mean(v) for v in loss.values()),10) if loss else '',
            **sector_losses)

def main(dst):
    dst.mkdir(parents=True,exist_ok=True)
    paths={r['case']:describe(r['joined']) for r in read('indicators.csv')}
    assert len(paths)==99 and sum(r['episodes'] for r in paths.values())==80
    assert sum(r['episodes']>0 for r in paths.values())==77
    print('61–180 and 112–180 joined times match exactly on all 99 paths, with 53,460 samples.')
    rows=list(branches(paths))
    save(dst,'reconstructed.csv',rows)
    assert all(r['final_state']==1 for r in rows)
    flags=list(decisions(paths))
    assert len(flags)==48
    save(dst,'decision_audit.csv',flags)
    fp=sum(r['warning'] and not r['original_harm'] for r in flags)
    fn=sum(not r['warning'] and r['original_harm'] for r in flags)
    harm=sum(r['original_harm'] for r in flags)
    alt=sum(r['original_neutral'] and r['extra_joined']>=2 for r in flags)
    assert (fp,fn,harm,alt)==(30,0,2,5)
    print('First-join warning cost for both rules',fp+4*fn,'and never warn',harm*4)
    print(alt,'of 46 originally neutral pulses increased occupancy by at least 2 units.')
    gates=[]
    for p in read('pair_deltas.csv'):
        failed=[k for k,c in CAP.items() if abs(float(p[k]))>c]
        split=int(bool(paths[p['A']]['episodes'])!=bool(paths[p['B']]['episodes']))
        gates.append(dict(A=p['A'],B=p['B'],passed=int(not failed),failed=' '.join(failed),speed=p['speed'],split=split))
    assert [(r['passed'],r['split']) for r in gates]==[(1,1),(1,0),(1,1),(0,1)]
    save(dst,'gates.csv',gates)
    scores=list(locations())
    assert all(r['hits']==27 and r['hit_fraction']==.71875 for r in scores)
    assert all(scores[-1]['sector_'+str(i)]>scores[-2]['sector_'+str(i)] for i in range(4))
    save(dst,'scores.csv',scores)
    print('All six methods localized the same 27/40 cases. Parent-weighted hit fraction 0.71875.')
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results')
