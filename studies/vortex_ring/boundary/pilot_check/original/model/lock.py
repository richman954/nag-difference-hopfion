"""Measure all forecasts and define gap matches without reading any late files."""
from itertools import combinations
from engine import np, write, read, sha
from prepare import sim, CONFIG, OUT
from forecast import idx, windows, features
import tracking

METHODS=('initial','weak','near','projected','drawdown','variation','net','combined')
def difference(a,b):
    return abs((int(a)-int(b)+120)%240-120)
def one(b,path):
    angle,offset,c=CONFIG[b]
    with np.load(path) as data:
        assert np.array_equal(data['t'],np.arange(49))
        x=data['xyz']
        f,v,gap,_=features(x,data['J'],data['sep'])
        z=tracking.sample(np.log(data['J']),tracking.track(x,48))
        state=str(data['state48'])
    m=np.stack([windows(a) for a in z])
    q=f['initial']
    a=m[:,q]
    delta=np.diff(m,axis=0)
    variation=np.sum(np.abs(delta),axis=0)
    net=m[-1]-m[0]
    fall=(np.maximum.accumulate(m,axis=0)-m).max(axis=0)
    f.update(drawdown=int(fall.argmax()),variation=int(variation.argmax()),net=int(net.argmin()))
    t=int(np.argmin(a[1:39]))+1
    depth=a[0]-a[t]
    regain=min(a[46:49])-a[t]
    out=dict(case=b,angle=angle,offset=offset,chirp=c,forecast_gap=gap,
        projected_join=int(gap<=6),angle_join=int(angle>-61),
        **{k:f[k] for k in METHODS},shared=max(0,30-difference(q,f['projected'])),
        trough=t,start=a[0],low=a[t],last_min=min(a[46:49]),end=a[-1],drop=depth,
        recovered=int(depth>=.02 and regain>=.8*depth),signed=net[q],total_variation=variation[q],
        reversal=(variation[q]-abs(net[q]))*.5,state_digest=state)
    curve=[dict(case=b,time=j,weak_arc_logJ=w,projected_arc_logJ=m[j,f['projected']]) for j,w in enumerate(a)]
    return out,curve

def main():
    rows=[];curves=[]
    for b in CONFIG:
        r,s=one(b,sim.data/(b+'_early.npz'))
        rows.append(r);curves.extend(s)
        print(b,r['initial'],r['projected'],round(r['forecast_gap'],4),round(r['drop'],5),r['recovered'])
    pairs=[dict(first=a['case'],second=b['case'],distance=abs(a['forecast_gap']-b['forecast_gap']),
                eligible=int(abs(a['forecast_gap']-b['forecast_gap'])<=.25))
        for a,b in combinations(rows,2) if a['chirp']==b['chirp']]
    for name,obj in [('locked',rows),('curves',curves),('calipers',pairs)]:write(OUT/(name+'.csv'),obj)
    print('Eligible matches:',[p for p in pairs if p['eligible']])
if __name__=='__main__':main()
