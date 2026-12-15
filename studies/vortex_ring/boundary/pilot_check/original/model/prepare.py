"""Generate each matched initial preparation through t=48. No later data."""
import setup as sim
from engine import P, np, sha, os, sys
from pathlib import Path
from itertools import product

OUT = Path(os.environ['PILOT']).resolve()
sim.rd, sim.data = OUT/'scratch', OUT/'raw'
CONFIG = {}
for i,(angle,offset) in enumerate(product([-63.5,-60.5],[-.35,.35]),1):
    a=np.deg2rad(angle)
    for sign,c in [('p',.055),('m',-.055)]:
        label=str(i)+sign
        CONFIG[label]=(angle,offset,c)
        sim.designs[label]=dict(angle=angle,x=-20-offset*np.sin(a),y=offset*np.cos(a),
            R=8.,A=.04,X=-.03,Y=.02,Z=.03,XZ=.02)
def compile_model():
    sim.build()
    # Only the initial preparation and the duration of dense output differ.
    src=(P/'solver.cpp').read_text()
    assert src.count('if(pulse){')==1
    src=src.replace('if(pulse){','''
      // Squared distance to the initial circle. Taper to zero before the axis.
      const double d2=a*a+u*u;
      const double w=std::max(0.,1.-d2/36.);
      const double lateral=(v+rad)*(v+rad)+(z-15)*(z-15);
      const double env=w*w*w*w*exp(-lateral/32.);
      q*=1.-.035*env;
      zeta+=.5*pulse*d2*env;
      if(false){''').replace('tick<=140*sub','tick<=180*sub')
    (sim.rd/'ring.cpp').write_text(src)
    sim.sp.run(['g++','-O3','-fopenmp','-std=c++17','-ffast-math','-march=native',
        '-mprefer-vector-width=512','-DYSPAN=75',sim.rd/'ring.cpp','-o',sim.rd/'ring'],check=True)
def run(label,d,begin,end):
    angle,*args=sim.designs[label].values()
    sim.sp.run(list(map(str,[sim.rd/'ring',d,angle,sim.h,10,end,10,*args,
        CONFIG[label][-1],0,0,0,1,begin])),check=True)
def early(label):
    d=sim.rd/label
    d.mkdir(exist_ok=True)
    run(label,d,0,48)
    sim.pre(label)
if __name__=='__main__':
    compile_model()
    for k in CONFIG:
        if not (sim.data/(k+'_early.npz')).exists():early(k)
