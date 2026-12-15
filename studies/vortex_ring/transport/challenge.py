"""Finite, postselected intervention test, excluded from forecasts."""
from run import *
from observe import frame, cKDTree, norm
from outcomes import terminal
import time
def trial(r,case,sign,t):
    name=case+str(t)+('a' if sign>0 else 'b')
    if (R/(name+'_outcome.csv')).exists():return read(R/(name+'_outcome.csv'))[0]
    d=W/name;d.mkdir(exist_ok=True)
    parent=W/case
    q,*_=frame(parent,t,H)
    x,l=q[:240],q[240:]
    gap,k=cKDTree(l).query(x)
    j=gap.argmin()
    center=x[j].copy()
    center[0]+=8.5
    center[1:]=(x[j,1:]+l[k[j],1:])/2
    width=7.5
    while norm(q-center).min()<width+1: center[0]+=.25
    src=parent/('state.bin' if t==48 else 'at80.bin')
    assert src.is_file() and (t!=48 or sha(src)==read(R/(case+"_power.csv"))[0]["digest"])
    _,field=energy.load(src,H)
    base=energy.diagnostic(field,H)
    c=pulse(src,d,H,center,width,35.,sign)
    _,new=energy.load(d/'state.bin',H)
    after=energy.diagnostic(new,H)
    assert abs(after-base-35)<2e-4
    launch(r,d,t,180,H)
    add=dict(case=name,parent=case,t=t,sign=sign,amp=c,x=center[0],y=center[1],z=center[2],radius=width,
       clearance=norm(q-center).min()-width,base=base,after=after,work=after-base,source=sha(src))
    write(R/(name+'_power.csv'),[add])
    return terminal(name,H,case,t)
def run():
    count=0
    for r,sign,n in names():
        if sign<0:continue
        f=R/(n+'_outcome.csv')
        while not f.exists():time.sleep(1.)
        if read(f)[0]['outcome']!='first_gap':continue
        count+=1
        for a in (1,-1):
            v=trial(r,n,a,48)
            if v['outcome']=='no_gap':trial(r,n,a,80)
        if count==4:break
if __name__=='__main__':run()
