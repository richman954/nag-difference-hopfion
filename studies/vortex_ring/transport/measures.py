"""Only load observations through the landmark."""
from run import *
from scipy.spatial import cKDTree
import itertools
def norm(x):return np.linalg.norm(x,axis=-1)
def rms(x):return np.sqrt(np.mean(x*x))
def extract(code):
    raw=read(R/(code+'_power.csv'))[0]
    with np.load(R/(code+'_motion.npz')) as data:
        t=data['t'];v=data['v'];x=data['x'];line=data['line']
        assert np.array_equal(t,np.arange(0,49,8)) and np.array_equal(data['r'],[1.5,2.5,3.5,4.5])
        assert str(raw['digest']) and data['area_min']>0
        gap,k=cKDTree(line).query(x)
        dr=line[k]-x; rel=v[:240]-v[240:][k]
        close=(dr*rel).sum(1)/gap
        a=np.roll(x,-8,axis=0)-x; b=x-np.roll(x,8,axis=0)
        curve=2*norm(np.cross(a,b))/(norm(a)*norm(b)*norm(a+b))
        idx=(np.arange(240)[:,None]+np.arange(30))%240
        nearest=gap[idx].mean(1).argmin()
        arc=idx[nearest]
        radius=norm(x-x.mean(0))
        vals=dict(gap=gap,invgap=1/gap,curvature=curve,radius=radius,axial=abs(dr[:,0]),lateral=norm(dr[:,1:]),
            speed=norm(v[:240]),closing=close,projection=norm(dr-50*rel),logJ=np.log(data['j']),logsv=np.log(data['sv']))
        core={k:float(y[arc].mean()) for k,y in vals.items()}
        core.update(start=int(nearest),work=float(raw['work']),base=float(raw['base']))
        stretch=data['stretch'][:,arc]
        weights=stretch/stretch.sum(1,keepdims=True)
        for kind,pref in [('flow',''),('half','lo_')]:
            sides=np.einsum('triab,ti->trab',data[kind][:,:,arc,:,:],weights)
            for j,r in enumerate((15,25,35,45)):
                for i,m in enumerate(['lab','rel']):
                    ins,outs=sides[:,j,i].T
                    for vname,value in [('in',ins),('out',outs),('net',outs-ins),('gross',ins+outs)]:
                        name=f'{pref}{m}{r}_{vname}'
                        core[name]=value[-1]
                        if not pref:
                            for tm,num in zip(t[:-1],value[:-1]):core[f'{name}_t{tm}']=num
                core[f'rho{r}']=data['rho'][-1,j,arc].mean()
                core[f'angular{r}']=data['angular'][-1,j,arc,0].mean()
        profiles=dict(shape=x,velocity=v[:240],curvature=curve,gap=gap,closing=close,work=float(raw['work']))
        return core,profiles
CAL=dict(shape=.03,velocity=.006,curvature=.004,gap=.04,closing=.012,work=.0001)
def records(fine=False):
    rows=[];pairs=[]
    for r,sign,n in names(fine):
        c,q=extract(n)
        assert abs(c['work']-6)<.0002 and c['gap']>4.5
        rows.append(dict(case=n,parent=r['parent'],sector=r['sector'],degrees=r['theta'],**c))
        if sign==1:ref=q;start=c['start']
        elif not fine:
            diff={k:rms(q[k]-ref[k]) for k in CAL}
            ds=abs((start-c['start']+120)%240-120)
            pairs.append(dict(parent=r['parent'],**diff,arcshift=ds,matched=int(ds<=3 and all(diff[k]<=CAL[k] for k in CAL))))
    return rows,pairs
if __name__=='__main__':
    rows,pairs=records()
    write(R/'present.csv',rows);write(R/'matching.csv',pairs)
    print(len(rows),'runs, matched',sum(p['matched'] for p in pairs))
    for k in CAL:print(k,max(p[k] for p in pairs))
