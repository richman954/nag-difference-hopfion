"""One selected opportunity per background. No free outcomes, post-launch measurements or labels enter select()."""
from refine import params
from match import *
def select():
    original=[];candidates=[];chosen=[]
    for i in range(4):
        a=fixed(i)['case'];b=design()[2*i+1]['case']
        # Both directions of the clock shift over the same interval.
        for ta in range(92,113,4):
            for tb in range(92,113,4):
                if abs(tb-ta)>=8:
                    original.append(dict(index=i,case=b,ta=ta,tb=tb,**pair(snap(a,ta),snap(b,tb))))
        poss=[]
        for p in sorted(R.glob(f'M{i+1}*_probe.csv')):
            n=p.name.split('_')[0]
            poss.extend(best(i,n,read(p)))
        candidates.extend(poss)
        chosen.append(min([z for z in poss if z['geo']],key=key))
    return original,candidates,chosen
def chosen_configs():
    return [modified(int(d['index']),d['case'],params(read(R/(d['case']+'_probe.csv'))[0]).tolist())
            for d in read(R/'selected.csv')]
if __name__=='__main__':
    from branch import record,freeze
    from sense import sample
    original,candidates,chosen=select()
    write(R/'axial_pairs.csv',original);write(R/'candidate_pairs.csv',candidates);write(R/'selected.csv',chosen)
    print('Axial-only:',len(original),sum(z['geo'] for z in original))
    pulses=[]
    for d,r in zip(chosen,chosen_configs(),strict=True):
        print('selected',d,flush=True)
        n=r['case'];a=fixed(d['index']);b=d['tb']
        free(r,False);sample(r,False)
        row=next(o for o in read(R/(n+'_probe.csv')) if int(o['t'])==b)
        assert row['source']==snap(n,b)['source']
        pulses.extend(record(r,n,b,H,'extra'))
        if d['ta'] not in TPS:pulses.extend(record(a,a['case'],d['ta'],H,'extra'))
    freeze('extra',pulses)
