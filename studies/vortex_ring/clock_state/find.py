"""Exploratory inverse search on unforced readings. No labels or pulse effects."""
from match import *
from scipy.optimize import lsq_linear
def readvec(i,j,t):
    r=next(v for v in read(R/f'M{i+1}{j:02d}_probe.csv') if int(v['t'])==t)
    return np.array([float(r[k]) for k in CAL])/np.array(list(CAL.values()))
def native(i,t):
    r=snap(fixed(i)['case'],t)
    return np.array([float(r[k]) for k in CAL])/np.array(list(CAL.values()))
def J(t):
    z=readvec(0,0,t)
    return np.column_stack([(readvec(0,j+1,t)-z)/steps[j] for j in range(5)])
def propose(i,ta,tb,iteration=0):
    lo=np.array([9.25,-.27,-.05,-.24,-.24]);hi=np.array([10.3,.20,.58,.24,.24])
    mat=J(tb); x=np.array(first);err=readvec(i,0,tb)-native(i,ta)
    # Use the measured response to a paired radius/offset change for this family.
    naive=snap(design()[i*2+1]['case'],tb)
    orig=np.array([float(naive[k]) for k in CAL])/np.array(list(CAL.values()))
    delta=np.array([0.,-.12,.28,0.,0.])
    mat+=np.outer(readvec(i,0,tb)-orig-mat@delta,delta)/(delta@delta)
    for j in range(iteration):
        p=R/f'M{i+1}{j+6:02d}_probe.csv'
        if not p.exists():continue
        if not any(int(v['t'])==tb for v in read(p)):continue
        r=read(p)[0]
        v=np.array([float(r[k]) for k in ['ax0','rad0','lat0','X0','XZ0']]);delta=v-x
        val=readvec(i,j+6,tb)-native(i,ta)
        if delta@delta>1e-8:mat+=np.outer(val-err-mat@delta,delta)/(delta@delta)
        x,err=v,val
    wt=np.array([1.,1.,1.35,1.35,1.,1.,1.,1.,.12,.12])
    u=np.diag([.5,1.25,1.,1.5,1.5])
    step=lsq_linear(np.vstack((wt[:,None]*mat,u)),np.r_[-err*wt,u@(first-x)],bounds=(lo-x,hi-x),tol=1.e-12).x
    return np.round(x+step,6),err+mat@step
def options(i,iter):
    trial=[]
    for ta,tb in [(96,104),(104,112),(100,108),(92,100),(92,104),(96,108),(100,112)]:
        v,rem=propose(i,ta,tb,iter)
        objective=np.mean(rem[:8]**2)**.5+max(abs(rem[:8]))*.6+.14*(ta not in [96,104])+.10*(tb not in [104,112])
        trial.append((objective,ta,tb,v,rem))
    return sorted(trial,key=lambda a:a[0])
if __name__=='__main__':
    for i in range(4):
        for cost,ta,tb,v,rem in options(i,0)[:3]:print(i,ta,tb,round(cost,2),v,rem[:8].round(2))
