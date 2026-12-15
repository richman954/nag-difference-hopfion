"""Outcome-selected numerical stress tests. Keep separate from planned refinement."""
from branch import *
from select_pairs import chosen_configs, fixed, pair, snap
from sense import sample
def run():
    # Repeat the large shift on P2a and check the two matched free outcome splits.
    r=fixed(1);n=r['case']+'r'
    free(r,True);sample(r,True)
    if not (R/'stress.lock').exists():
        rows=[z for t in [104,112] for z in record(r,n,t,.625,'refinement')]
        freeze('stress',rows)
    execute('stress')
    pairs=[]
    for i in [2,3]:
        a=fixed(i);b=chosen_configs()[i]
        for c in [a,b]:
            free(c,True);sample(c,True)
        u=a['case']+'r';v=b['case']+'r'
        entry=dict(A=u,B=v,ta=96,tb=104,**pair(snap(u,96),snap(v,104)))
        for role,name in zip('AB',(u,v)):
            r=read(R/(name+'_outcome.csv'))[0]
            for k in ['outcome','time','last_loops']:entry[role+'_'+k]=r[k]
        pairs.append(entry);print(entry,flush=True)
    write(R/'fine_pairs.csv',pairs)
if __name__=='__main__':run()
