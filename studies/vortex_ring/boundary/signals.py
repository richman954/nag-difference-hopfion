"""Signed flow and paired density disturbance checks.

Compare common patch means only within the same mesh. Never pool reused controls.
Approach of a core to the patch can swamp its field signal.
"""
import numpy as np
from audit import P,R,S,read,tables,Path,sys
from functools import lru_cache
@lru_cache(4)
def load(case):
    z=np.loadtxt(R/(case+'_gauges.csv'),delimiter=',',skiprows=1)
    assert np.isfinite(z).all()
    return {x:z[z[:,1]==x] for x in (35,30,25,20)}
def hit(t,yes):
    a=np.where(np.convolve(yes.astype(int),np.ones(6),'valid')==6)[0]
    return int(a[0]) if len(a) else None
def f(q,key,default=1e6):return float(q[key]) if q[key]!='' else default
def signal(case,source,scope,tjoin,tret):
    changes=[];flows=[]
    a=load(case);b=load(source)
    for x in [35,30,25,20]:
        z=a[x];ref=b[x];t=z[:,0]
        assert np.array_equal(z[:,0:4],ref[:,0:4]) and np.allclose(np.diff(t),.2)
        assert len(t)==(1501 if t[0]==0 else 681)
        yy=z[:,2];zz=z[:,3];rho=z[:,4];flux=z[:,6]
        m=(t>=tjoin)&(t<tret)
        inbound=np.maximum(0,-flux);outbound=np.maximum(0,flux)
        event=hit(t,m&(flux<0)&(z[:,7]>.7))
        entry=dict(case=case,source=source,scope=scope,x=x,y=yy[0],z=zz[0])
        if m.any():
            valid=m&(z[:,7]>.7)
            flows.append(dict(**entry,first_clean_inward=t[event] if event is not None else '',n_samples=int(m.sum()),clear_samples=int(valid.sum()),
               inward_samples=int((valid&(flux<0)).sum()),min_rho=min(z[m,7]),mean_all_jx=z[m,5].mean(),mean_all_energy_flux=flux[m].mean(),
               mean_clean_inward=inbound[valid].mean() if valid.any() else '',mean_clean_outward=outbound[valid].mean() if valid.any() else '',
               clean_fraction=valid.sum()/m.sum(),net_clean_flux=flux[valid].mean() if valid.any() else ''))
        if case==source:continue
        diff=rho-ref[:,4]
        for thresh in [.0005,.001,.002]:
            j=hit(t,abs(diff)>thresh)
            row=dict(**entry,threshold=thresh)
            if j is not None:
                win=slice(j,j+6)
                low=min(z[win,7].min(),ref[win,7].min())
                row.update(start=t[j],confirmed=t[j+5],before_join=int(t[j+5]<tjoin),before_return=int(t[j+5]<tret),min_density=low,clear=int(low>.7),
                   signed_difference=diff[j],energy_flux=flux[win].mean(),reference_flux=ref[win,6].mean(),current=z[win,5].mean())
            else:row.update(start='',confirmed='',before_join=0,before_return=0,min_density='',clear=0)
            changes.append(row)
    return changes,flows
def main(d):
    allrows=[];flow=[];tot=[]
    for fname in ['boundary','matched']:
        if not (d/(fname+'.csv')).exists():continue
        for p in read(d/(fname+'.csv')):
            n=p['case'];label=p['source']
            scope=('restart' if fname=='matched' else ('all' if int(p['pad'])>0 else 'forward'))
            ctrl=label+('_same' if scope=='restart' else '_X40')
            t=f(p,'observed_separate',0)
            rows,out=signal(n,ctrl,scope,f(p,'observed_join',0),t)
            allrows+=rows;flow+=out
            if not rows:continue
            for thr in [.0005,.001,.002]:
                w=[v for v in rows if v['threshold']==thr]
                ts=[v['start'] for v in w]
                ok=all(t0!='' for t0 in ts)
                order=ok and all(b>a for a,b in zip(ts,ts[1:]))
                tot.append(dict(case=n,scope=scope,threshold=thr,**{'x'+str(v['x']):v['start'] for v in w},
                    sequential=int(order),all_clear=int(all(v['clear'] for v in w)),before_join=int(all(v['before_join'] for v in w)),
                    before_return=int(all(v['before_return'] for v in w)),strict_return=int(p['first_return']!=''),
                    inward_all=int(all(v.get('energy_flux',0)<0 for v in w)),inward_count=sum(v.get('energy_flux',0)<0 for v in w)))
    for k,rows in [('arrivals',allrows),('transport',flow),('signals',tot)]:tables(d,k,rows)
    print(len(tot),'threshold audits and',len(flow),'transport summaries')
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else S)
