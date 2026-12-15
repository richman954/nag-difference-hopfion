"""Post hoc description of whether the late arc was already deteriorating.
The early rankings were frozen. Selecting which rank to read uses the future.
"""
from engine import *
def run():
    folder=P/'tables'
    risk=read(folder/'risk.csv')
    rows=[]
    for b in read(folder/'branches.csv'):
        if not b['observed']:continue
        x=[r for r in risk if r['block']==b['code'][:2]]
        assert list(map(lambda q:int(q['start']),x))==list(range(240))
        pos=int(b['observed'])
        r=dict(code=b['code'],late_start=pos,declining_of_240=sum(float(v['steep'])>0 for v in x),logJ_slope_38_48=-float(x[pos]['steep']))
        for k in ('initial','weak','steep','near','reference'):
            r[k+'_rank']=1+sum(float(v[k])>float(x[pos][k]) for v in x)
        rows.append(r)
    write(folder/'visibility.csv',rows)
if __name__=='__main__':run()
