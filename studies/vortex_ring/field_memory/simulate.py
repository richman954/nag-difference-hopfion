"""Run separate early and late stages. Initialize a ring with fixed +y,+z coordinates."""
from pathlib import Path
import os, sys, numpy as np, subprocess as sp, csv, shutil, hashlib
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'model'))
from engine import read, write, sha
R=P/'records'
W=Path(os.environ.get('RUN',str(P/'scratch'))).resolve()
W.mkdir(exist_ok=True,parents=True)
def designs():
    rows=[]
    for s in range(4):
        rng=np.random.default_rng(771126+s)
        amps=rng.permutation([0,.035,.035,.035,.035,.035,.035,.035])
        signs=rng.permutation([1,-1,1,-1,1,-1,0,0])
        weak=rng.permutation(np.arange(8))*45
        angles=rng.permutation([59.75,60.25,60.85,61.35,61.95,62.45,63.05,63.65])
        shifts=rng.permutation([-.34,.34,-.34,.34,-.17,.17,-.17,.17])
        for i,(ang,dy) in enumerate(zip(angles,shifts)):
            parent=f'S{s}P{i}'
            a=np.deg2rad(ang+rng.uniform(-.12,.12))
            d=20*np.cos(a)+rng.uniform(-.09,.09)
            b=20*np.sin(a)+dy
            phi=weak[i]+rng.uniform(-7,7)
            x,y,z=[-10.,7.31,-9.86]+rng.uniform(-.30,.30,3)
            rad=rng.uniform(7.90,8.10)
            bg=dict(zip(['A','X','Y','Z','XZ'],rng.uniform(-.10,.10,5)))
            chirp=.055*signs[i] if amps[i] else 0.
            cases=[('',chirp)]
            if chirp and sum(r['sector']==s and r['case'].endswith('b') for r in rows)<2:cases.append(('b',-chirp))
            for suffix,c in cases:
                rows.append(dict(case=parent+suffix,parent=parent,sector=s,axial=d,lateral=b,
                    phi=phi,amplitude=amps[i],chirp=c,x=x,y=y,z=z,radius=rad,**bg))
    return rows
def compile_solver():
    src=(P/'model'/'solver.cpp').read_text()
    start=src.index('    double xc=x-x0')
    end=src.index('      ur[l]=cr*cos',start)
    src=src[:start]+'''    // New parameter meanings: ang = sector, cx,cy = axial and radial offsets,
    // cz = ring height, width = position of weak site in radians.
    double u=x-x0,v=y-y0,w=z-cz;
    double X=u-cx,Y=v*cos(ang)+w*sin(ang)-cy;
    double a=rad-sqrt(v*v+w*w);
    double q=sqrt(p(X*X+Y*Y)*p(a*a+u*u));int l=k*s+j*pitch+i+1;
    {
      double zeta=amp*cos(M_PI*(x+40)/80.)*cos(M_PI*(y+30)/75.);
      zeta+=f2*cos(2*M_PI*(x+40)/80.)+g2*cos(2*M_PI*(y+30)/75.)+z2*cos(2*M_PI*(z+55)/90.)+xz*cos(M_PI*(x+40)/80.)*cos(2*M_PI*(z+55)/90.);
      double d2=a*a+u*u, t=max(0.,1.-d2/36.);
      double dy=v-rad*cos(width), dz=w-rad*sin(width);
      double env=t*t*t*t*exp(-(dy*dy+dz*dz)/32.);
      q*=1.-atof(argv[21])*env;
      zeta+=.5*pulse*d2*env;
      double cr=q*(X*a+Y*u),ci=q*(X*u-Y*a);
''' +src[end:]
    src=src.replace('argc!=21','argc!=22').replace('tick<=140*sub','tick<=180*sub').replace('?.82:.70','?.88:.70')
    src=src.replace(' if(!resume)for',' double weaken=atof(argv[21]);\n if(!resume)for').replace('1.-atof(argv[21])*env','1.-weaken*env')
    (W/'gp.cpp').write_text(src)
    sp.run(['g++','-O3','-fopenmp','-std=c++17','-ffast-math','-march=native','-mprefer-vector-width=512','-DYSPAN=75',W/'gp.cpp','-o',W/'gp'],check=True)
def launch(r,d,start,end,h=5/7):
    d.mkdir(exist_ok=True,parents=True)
    args=[W/'gp',d,90*r['sector'],h,5 if h==5/7 else 10,end,10,r['x'],r['y'],r['radius'],
        *[r[k] for k in ['A','X','Y','Z','XZ','chirp','axial','lateral','z']],np.deg2rad(r['phi']),start,r['amplitude']]
    sp.run(list(map(str,args)),check=True)
def batch(what='early',fine=False):
    rows=designs()
    if not fine and what=='early':
        compile_solver()
        write(R/'inputs.csv',rows)
    for r in rows:
        if fine and r['case'] not in ['S0P0','S1P0','S2P0','S3P0']:continue
        code=r['case']+('f' if fine else '')
        folder=W/code
        early=what=='early'
        flag=folder/(what+'.done')
        if flag.exists():continue
        print(what,code,flush=True)
        if not early:
            assert (folder/'early.done').read_text()==sha(folder/'state.bin')
            assert (R/(code+'_early.npz')).exists()
        launch(r,folder,0 if early else 48,48 if early else 180,.625 if fine else 5/7)
        flag.write_text(sha(folder/'state.bin'))
if __name__=='__main__':batch(sys.argv[1],'fine' in sys.argv)
