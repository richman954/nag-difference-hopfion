"""Build binned signed contrasts. CSV cells are block averages, not time integrals."""
import numpy as np
from analysis import BLOCKS,load,data
from scores import cost
from engine import write
def make(partial=False):
    rows=[]
    for b in BLOCKS:
        if partial and not (data/(('late_' if b.startswith('B12') else '')+b+'H.npz')).exists():continue
        v={}
        for arm in 'DSH':
            _,m,q,_=load(b,arm)
            v[arm]=cost(q)
        first=(m['sites'][0]-90)%240
        labels=(first+np.arange(240))%240
        for arm in 'SH':
            raw=(v[arm]-v['D'])[60:]
            grouped=raw[:,labels].reshape(len(raw),48,5).mean(2)
            np.testing.assert_allclose(grouped.mean(1),raw.mean(1),atol=1e-14)
            for t,r in enumerate(grouped):
                rows.append(dict(block=b,arm=arm,t=t+60,first=first,
                               **{'bin'+str(i):x for i,x in enumerate(r)}))
    write(data/'maps.csv',rows)
if __name__=='__main__':
    import sys
    make('--partial' in sys.argv)
