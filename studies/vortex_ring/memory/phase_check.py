"""Local analytic control. Centered spatial differences, no time step."""
from math import sin
import numpy as np

def rates(c,h):
    if h<=0:
        raise ValueError("Positive spacing required")
    x,y,z=np.indices((5,5,5))*h-2*h
    w=(x+1j*y)*np.exp(.5j*c*(x*x+y*y-h*h))
    # Only samples within one step of the center enter the gradient.
    lap=sum(np.roll(w,1,i)+np.roll(w,-1,i)-2*w for i in range(3))/h**2
    rhs=.5j*(lap+(1-abs(w)**2)*w)
    def grad(q):
        d=np.array([(np.roll(q,-1,i)-np.roll(q,1,i))[2,2,2]/(2*h) for i in range(3)])
        return np.array([d.real,d.imag])
    D=grad(w)
    dD=grad(rhs)
    assert abs(rhs[2,2,2])<1e-13
    np.testing.assert_allclose(D,np.eye(2,3),atol=1e-13)
    answer=np.trace(np.linalg.solve(D@D.T,dD@D.T))
    a=c*h*h/2
    theory=-2*(sin(3*a)+sin(a))/(h*h)
    np.testing.assert_allclose(answer,theory,atol=1e-12,rtol=1e-12)
    return float(answer)

if __name__=='__main__':
    for h in (.5,.25,.125,.0625):
        print(h,rates(1,h),rates(-1,h))
