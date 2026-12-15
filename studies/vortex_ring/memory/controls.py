"""Numerical and negative controls run by replay.sh with NumPy available."""
from fractions import Fraction as F
import numpy as np
from certificate import check, basis, bound
from evaluate import response, arc
from phase_check import rates

def main():
    x,y,z=np.indices((4,4,4))-1
    zero=[F(0)]*3
    assert check(x+1j*y,zero)==('xy',0)
    assert check(x+1j*x,zero)[1] is None
    # The entire box must be regular. Here the (x,y) minor vanishes at x=0.
    q=check(x**2+1j*y,[F(1,256),F(0),F(0)])[1]
    assert q>=1
    v,e=bound(x*x*y+3*z,[F(1),F(2),F(1)],F(1,128))
    assert v==[8,2,6] and e[2]==0
    for j in (-1,0,1,2):
        for k in (-1,0,1,2):
            assert sum(c*k**i for i,c in enumerate(basis(j)))==int(k==j)
    for h in [.5,.25,.125,.0625]:
        assert abs(rates(1,h)+rates(-1,h))<1e-12
    dip=[0.,-.1]+[0.]*47
    rise=[0.,.1]+[0.]*47
    assert response(dip)[1]==1 and response(rise)[1]==0
    assert response(dip)[2:]==response(rise)[2:]
    for bad in (dip[:-1],dip+[0.]):
        try:response(bad)
        except ValueError:pass
        else:raise AssertionError("history length")
    a=np.zeros((4,240));a[:,(np.arange(30)+229)%240]=-1
    assert arc(a)==229
    print("Local rank, stencil, order, timing and circular controls passed.")
if __name__=='__main__':main()
