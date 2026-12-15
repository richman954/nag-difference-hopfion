"""Exploratory full profile comparison, conditional on a fixed finite window.

Compare the shape, absolute size and largest 30-label arc of the positive
deficit with U. No outcome prediction, optimal rotation or time shifting.
"""
import numpy as np
from analysis import data,load,BLOCKS,ARMS
from scores import accum,cost,densest,positive
from engine import write
def compare_profiles(a,u):
    assert min(a.sum(),u.sum())>0
    s=densest(a);r=densest(u)
    i=s['start'];j=r['start']
    d=abs((i-j+120)%240-120)
    window=(np.arange(240)-j)%240<30
    pa=a/a.sum();pu=u/u.sum()
    similarity=np.minimum(pa,pu).sum()
    assert abs(similarity-1+abs(pa-pu).sum()/2)<1e-12
    return dict(peak_start=i,reference_start=j,separation=d,
                shared_labels=max(30-d,0),normalized_overlap=similarity,
                peak_share=s['share'],peak_mass=s['mass'],control_share=r['share'],
                at_control_share=pa[window].sum(),at_control_mass=a[window].sum()/240,
                at_control_diff=(a-u)[window].sum()/240,
                elsewhere_diff=(a-u)[~window].sum()/240)
def main():
    tab=[]
    for b in BLOCKS:
        if not b.startswith('B12'):continue
        loss={}
        for k in ARMS:
            _,m,v,_=load(b,k)
            loss[k]=cost(v)
        sites=(np.arange(240)[None,:]-np.array(load(b,'U')[1]['sites'])[:,None])%240<30
        for l,r in ((60,80),(80,100),(97,100)):
            u=accum(loss['U'],l,r)
            for k,y in loss.items():
                z=accum(y,l,r)
                extra=accum(positive(y-loss['U']),l,r)
                test=compare_profiles(z,u)
                hot=(np.arange(240)-test['peak_start'])%240<30
                targeted=sites[0]|sites[1]|sites[2]
                tab.append(dict(block=b,start=l,stop=r,arm=k,
                    overlap_any_site=int((hot&targeted).sum()),
                    extra_outside_sites=extra[~targeted].sum()/extra.sum() if extra.sum() else '',
                    **test))
    write(data/'profile.csv',tab)
if __name__=='__main__':main()
