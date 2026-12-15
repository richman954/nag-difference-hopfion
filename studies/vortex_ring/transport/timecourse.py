"""Post hoc current at intervention times in G41p. These late readings are never predictors in the primary study."""
from observe import *
from quadrature import compressed
def measure(code,t,h):
    src=W/code/'state.bin' if t==48 else W/(code if t==80 else code+'long')/f'at{t}.bin'
    _,field=energy.load(src,h)
    q=eg.cores.read(W/code/f'{10*t:05d}.bin',h)
    lines,loops,bad=eg.cores.cores(q,h)
    assert len(lines)==len(loops)==1 and not bad
    seed=eg.seeds(loops[0],lines[0],h)
    seed=np.vstack([seed[:240],seed[248:-8]])
    points,low,val=stencil(field,seed,h)
    ids=np.unique(points@np.array([1,field.shape[3],field.shape[3]*field.shape[2]]))
    full=np.empty(len(ids),dtype=[('id','<i4'),('r','<f4'),('i','<f4')])
    full['id']=ids;full['r']=field[0].ravel()[ids];full['i']=field[1].ravel()[ids]
    q,j,sv,D,*_=eg.project(full,seed,h)
    v=vel(field,seed,q,D,h)
    x=q[:240];l=q[240:]
    gap,k=cKDTree(l).query(x)
    speed=dot(l[k]-x,v[:240]-v[240:][k])/gap
    windows=(np.arange(240)[:,None]+np.arange(30))%240
    ids=windows[gap[windows].mean(1).argmin()]
    row=dict(case=code,t=t,point_gap=gap.min(),arc_gap=gap[ids].mean(),arc_closing=speed[ids].mean(),
             arc_logJ=np.log(j[ids]).mean(),source=sha(src))
    for radius in RAD:
        key=str(round(radius*10));valid=gap.min()>radius+h/2
        if valid:
            try:flux=sampletube(field,x,v[:240],h,radius)[0][ids].mean(0)
            except AssertionError:valid=False
        dense=compressed(field,x,v[:240],ids,h,radius) if valid else {}
        for mode,i in [('lab',0),('rel',1)]:
            row[mode+key+'_dense']=dense.get(mode+key+'_net_96','')
            for suf,s in [('in',0),('out',1),('net',2)]:
                row[mode+key+'_'+suf]='' if not valid else (flux[i,s] if s<2 else flux[i,1]-flux[i,0])
    return row
if __name__=='__main__':
    samples=[measure(n,t,h) for n,h in [('G41p',H),('G41pr',.625)] for t in [48,80,112,128,144,150]]
    write(R/'timecourse.csv',samples)
    for q in samples:print(*[q[k] for k in ['case','t','point_gap','arc_closing','arc_logJ','rel15_net','rel25_net','rel35_net']])
