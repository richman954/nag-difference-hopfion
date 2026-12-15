"""Exploratory supplement. Seek all ten matches at 96/104, before any selected probe is driven."""
from find import *
from scipy.optimize import minimize
def params(d):
    return np.array([float(d[k]) for k in ['ax0','rad0','lat0','X0','XZ0']])
def propose_core(i,n):
    paths=[p for p in sorted(R.glob(f'M{i+1}*_probe.csv')) if int(p.name[2:4])<n and any(int(v['t'])==104 for v in read(p))]
    vectors=np.array([params(read(p)[0]) for p in paths])
    residuals=np.array([readvec(i,int(p.name[2:4]),104)-native(i,96) for p in paths])
    bestidx=np.argmin(np.max(abs(residuals),axis=1)+.3*np.mean(residuals**2,axis=1))
    x,err=vectors[bestidx],residuals[bestidx]
    scale=np.array([.20,.06,.09,.12,.14])
    delta=(vectors-x)/scale
    y=residuals-err
    mat=J(104)*scale
    w=1/(1+np.linalg.norm(delta,axis=1)*.4)
    mat+=np.linalg.solve(delta.T@(w[:,None]*delta)+.03*np.eye(5),delta.T@(w[:,None]*(y-delta@mat.T))).T
    lo=(np.array([9.25,-.27,-.05,-.24,-.24])-x)/scale
    hi=(np.array([10.3,.20,.58,.24,.24])-x)/scale
    def objective(d):
        u=err+mat@d
        return (u**6).sum()**(1/3)+.08*(d@d)+.04*(u@u)
    step=minimize(objective,np.zeros(5),method='L-BFGS-B',bounds=list(zip(np.maximum(lo,-1),np.minimum(hi,1))),tol=1e-11).x
    return np.round(x+scale*step,6)
if __name__=='__main__':
    done=set()
    for j in [10,11,12]:
        for i in range(4):
            if i in done:continue
            v=propose_core(i,j)
            obs,rows=show(i,j,v.tolist())
            if any(a['core'] for a in rows):done.add(i)
