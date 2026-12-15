"""Sensitivity of the finest-grid ranking to the endpoint and to temporal quadrature."""
from assess import *
from scipy.integrate import simpson
from residual import extended
def metrics(base,folder):
    series=[];rows=[]
    x={}
    for arm in ARMS:
        c=base+arm;d=extended(folder,c)
        sd,sg,parts=trace(d,json.loads((folder/(c+'.json')).read_text()))
        x[arm]=sd
    for comp in 'UWA':
        q=x['S']-x[comp]
        y=q.mean(1)
        ag=np.r_[0,np.cumsum((y[60:100]+y[61:101])/2)]
        z=x[comp].mean(1);baseint=np.r_[0,np.cumsum((z[60:100]+z[61:101])/2)]
        for t in range(61,101):
            series.append(dict(block=base,compare=comp,horizon=t,net=ag[t-60],percent=100*ag[t-60]/baseint[t-60],
                              instantaneous=y[t],win=int(ag[t-60]<0)))
        for lo,hi in ((60,80),(80,100),(60,100),(96,100)):
            u=y[lo:hi+1]
            gain=area((-q).clip(0).mean(1),lo,hi);loss=area(q.clip(0).mean(1),lo,hi)
            diff=area(y,lo,hi)
            assert abs(diff-loss+gain)<1.e-12
            k=area(z,lo,hi)
            opp=(np.sign(ag[21:])!=np.sign(ag[20]))
            rows.append(dict(block=base,reference=comp,start=lo,stop=hi,net=diff,pct=100*diff/k,
                             relief=gain,harm=loss,simpson=simpson(u,dx=1),even=np.trapezoid(u[::2],dx=2),
                             midpoint=2*u[1::2].sum(),min_horizon_after_80_with_reversed_order=81+int(np.argmax(opp)) if opp.any() else '',
                             W_contrib=area(q[:,parts['primary']].sum(1)/240,lo,hi),
                             N_contrib=area(q[:,parts['secondary']].sum(1)/240,lo,hi),
                             other_contrib=area(q[:,parts['other']].sum(1)/240,lo,hi)))
    return rows,series
if __name__=='__main__':
    r=[];s=[]
    for b in ('B1263','B1259'):
        if '--partial' in sys.argv and not (P/'data'/('late_'+b+'A.npz')).exists():continue
        rows,series=metrics(b,P/'data');r+=rows;s+=series
    if r:
        write(P/'data'/'horizon_effects.csv',r);write(P/'data'/'horizons.csv',s)
        for x in r:
            if x['reference']=='W':print(x['block'],x['start'],x['stop'],*[round(x[k],6) for k in ('net','pct','simpson','even','midpoint')])
