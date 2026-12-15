"""Preflight only. Shift and add the previous small −66° response."""
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
def fit(x):
 t=x[:,0];on=np.arange(9)
 sel=(t>=4)&(t<=7)
 M=[];v=[]
 for ref,d in [(x[:,1],x[:,2]),(x[:,1],x[:,3])]:
    H=np.stack([np.interp(t-k,t,d,left=0) for k in on],axis=1)/.029
    # Keep the same units for the time mean and the smallest instantaneous current.
    M.extend(H[sel]); v.extend(ref[sel])
    M.append(np.trapezoid(H,x=t,axis=0)/12);v.append(0)
 a=-np.array(M);s=linprog(np.r_[np.zeros(len(on)),-1],A_ub=np.c_[a,np.ones(len(a))],b_ub=v,bounds=[(.05,.5)]*len(on)+[(None,None)],method='highs')
 print(s.x,'surrogate energy',3.6*s.x[:-1]**2)
 return s.x
if __name__=='__main__':fit(np.loadtxt(Path(__file__).with_name('calibration.csv'),delimiter=',',skiprows=1))
