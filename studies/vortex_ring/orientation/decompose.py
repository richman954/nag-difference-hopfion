"""Post hoc arithmetic attribution. The decomposition has no causal interpretation."""
import csv
from pathlib import Path
import prep as p
from itertools import product
def build():
    table={(r['arm'],r['mesh'],r['t']):r for r in p.read(Path('results/timeline.csv'))}
    out=[]
    for m,t in product('ctfx',['88','92','96','100','104']):
        def get(a):
            row=table[a,m,t]
            q,align,x,y=(float(row['center_'+k]) for k in ['q','align','s1','s2'])
            gap=x**2-y**2
            assert abs(q-(x**2-align*gap))<1e-11
            return q,align,x**2,y**2,gap
        v,c,x0,y0,h0=get('parallel')
        w,d,x1,y1,h1=get('transverse')
        a=(c+d)/2
        scalar=(1-a)*(x1-x0)+a*(y1-y0)
        orientation=(c-d)*(h1+h0)/2
        assert abs(scalar+orientation-(w-v))<1e-11
        out.append(dict(mesh=m,t=t,q_parallel=v,q_transverse=w,delta_q=w-v,
            spectrum_term=scalar,alignment_term=orientation,abs_alignment_over_abs_total=abs(orientation/(w-v))))
    p.write(Path('results/decomposition.csv'),out)
if __name__=='__main__':build()
