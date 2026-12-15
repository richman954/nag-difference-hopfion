"""Descriptive controls on the orientation of predictions across matched backgrounds.

Shuffles have no population interpretation. The fields use planned angle strata.
"""
import csv,itertools,math
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent/'tables'
def read(name):
    with (D/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def write(name,rows):
    with (D/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def err(x,y):return abs((x-y+120)%240-120)
def evaluate(x,truth):
    errors=[err(a,b) for a,b in zip(x,truth)]
    return sum(d<=15 for d in errors),sum(errors)
def run():
    rows=read('locations');cases=read('branches')
    stats=[];cross=[];labels=read('forecasts')
    for mode in ('local97','local90','local80','absolute','uniform'):
        for rule in ('combined','weak','initial','steep','reference','near','projected','pooled','angle_lookup'):
            subset={r['code']:r for r in rows if r['mode']==mode and r['method']==rule}
            blocks=[z['block'] for z in labels if all(z['block']+k in subset for k in 'UP')]
            if not blocks:continue
            p=[int(subset[b+'U']['predicted']) for b in blocks]
            u=[int(subset[b+'U']['observed']) for b in blocks]
            d=[int(subset[b+'P']['observed']) for b in blocks]
            a=[err(i,j)<=15 for i,j in zip(p,u)]
            b=[err(i,j)<=15 for i,j in zip(p,d)]
            keep=sum(i and j for i,j in zip(a,b))
            cross.append(dict(mode=mode,method=rule,n_pairs=len(p),unforced_hits=sum(a),disturbed_hits=sum(b),
                both=keep,lost=sum(a)-keep,gained=sum(b)-keep,neither=len(p)-sum(a)-sum(b)+keep))
            if mode!='local97' or rule not in ('combined','angle_lookup','projected','initial'):continue
            # Reassign the existing forecast labels among fields. Both arms of each
            # background always receive a single shared forecast.
            for arm,y in [('U',u),('P',d)]:
                actual,dist=evaluate(p,y)
                # Duplicated forecast values have equal permutation multiplicity.
                counts=Counter(evaluate(q,y) for q in set(itertools.permutations(p)))
                total=sum(counts.values())
                stats.append(dict(method=rule,arm=arm,n=len(y),hits=actual,mae=dist/len(y),
                    permutations=total,mean_shuffled_hits=sum(i*k for (i,j),k in counts.items())/total,
                    frac_ge=sum(k for (i,j),k in counts.items() if i>=actual)/total,
                    frac_mae_le=sum(k for (i,j),k in counts.items() if j<=dist)/total))
    write('retention',cross);write('reassignment',stats)
    checks=[]
    for arm in 'UP':
        settled=[q for q in cases if q['arm']==arm and q['verdict']!='unresolved']
        for rule in ('projected_join','angle_join'):
            tp=tn=fp=fn=0
            for row in settled:
                pred=int(row[rule]);actual=row['verdict']=='first_gap'
                tp+=int(pred and actual);tn+=int(not pred and not actual)
                fp+=int(pred and not actual);fn+=int(not pred and actual)
            checks.append(dict(arm=arm,rule=rule,resolved=len(settled),correct=tp+tn,
                true_join=tp,true_rebound=tn,false_join=fp,false_rebound=fn))
    write('direction',checks)
if __name__=='__main__':run()
