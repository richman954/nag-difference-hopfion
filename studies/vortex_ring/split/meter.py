from engine import *
from scipy.interpolate import CubicSpline
def inputs(d,z):
 lo,hi=np.loadtxt(d/'bounds',dtype=int).T;h=float(z['h'])
 xyz=z['xyz'][48:61]-np.array([-40.,-30.,-55.])-lo*h
 q=CubicSpline(np.arange(48,61),xyz)(np.linspace(48,60,61))
 a=np.memmap(d/'crop.bin',dtype=np.float32,mode='r').reshape((61,2,*(hi-lo)[::-1]))
 return h,a,q
