"""Centered 80-cube. Free GP evolution except for explicitly labeled restarts."""
from pathlib import Path
import sys,os,subprocess as sp, numpy as np, shutil
P=Path(__file__).resolve().parent
R=P/'raw'; S=P/'results'
W=Path(os.environ.get('RUN',P/'work')).resolve()
sys.path.insert(0,str(P/'model'))
from engine import sha,read,write
import energy
H=5/7
ANGLES=(16,74,106,164,196,254,286,344)
def design():
  rows=[]
  for k,theta in enumerate(ANGLES):
    rng=np.random.default_rng([241712,k])
    for j,offset in enumerate([17.035,17.365,17.735]):
      name=f'G{k}{j}'
      rows.append(dict(parent=name,theta=theta,sector=k,x=-10.+rng.uniform(-.25,.25),radius=8+rng.uniform(-.12,.12),
          axial=rng.uniform(8.93,9.99),lateral=offset+rng.uniform(-.105,.105),phi=rng.uniform(0,360),
          pulse_angle=theta+rng.uniform(-25,25),**dict(zip(['A','X','Y','Z','XZ'],rng.uniform(-.11,.11,5)))))
  return rows
def compile_gp():
  W.mkdir(exist_ok=True,parents=True)
  sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',P/'model/gp.cpp','-o',W/'gp'],check=True)
def launch(r,d,start,end,h):
  d.mkdir(exist_ok=True,parents=True)
  cmd=[W/'gp',d,r['theta'],h,5 if h==H else 10,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(r['phi']),start,0]
  sp.run(list(map(str,cmd)),check=True)
def pulse(src,d,h,xyz,width,work,sign):
  a,v=energy.load(src,h)
  # All changed nodes are in the interior. Include every affected link.
  ctr=(np.asarray(xyz)+[40,30,55])/h
  low=np.floor(ctr-width/h).astype(int)-1
  high=np.ceil(ctr+width/h).astype(int)+2
  assert np.min(low)>0 and np.all(high<np.array(v.shape[1:][::-1]))
  ix=tuple(slice(x,y) for x,y in zip(low[::-1],high[::-1]))
  u=v[(slice(None),)+ix]
  field=u[0].astype(float)+1j*u[1].astype(float)
  coords=np.indices(field.shape,dtype=float)
  r2=sum(((coords[i]+low[2-i]-ctr[2-i])*h/width)**2 for i in range(3))
  basis=np.maximum(0,1-r2)**4
  links=[];grads=[]
  for i in range(3):
    z=np.moveaxis(field,i,0)
    links.append((np.conj(z[:-1])*z[1:]).ravel())
    grads.append(np.diff(np.moveaxis(basis,i,0),axis=0).ravel())
  link=np.concatenate(links);grad=np.concatenate(grads)
  nz=grad!=0;link=link[nz];grad=grad[nz]
  def add(c):return h*np.real(link@(-np.expm1(1j*c*grad)))
  from scipy.optimize import brentq
  c=sign*brentq(lambda x:add(x*sign)-work,0,15)
  rotated=field*np.exp(1j*c*basis)
  u[0],u[1]=rotated.real,rotated.imag
  assert np.all(field[basis==0]==u[0][basis==0]+1j*u[1][basis==0])
  a.tofile(d/'state.bin')
  return c
def names(fine=False):
  for r in design():
    for sign,suf in [(1,'p'),(-1,'m')]:
      if fine and not (r['sector'] in (0,1,2,3) and r['parent'].endswith('1') and sign==1):continue
      yield r,sign,r['parent']+suf+('f' if fine else '')
def early(fine=False):
  if not fine:
    compile_gp()
    write(R/'inputs.csv',design())
  h=.625 if fine else H
  for r,sign,n in names(fine):
    d=W/n;base=W/r['parent']
    if fine:base=W/(r['parent']+'fine')
    if (d/'early').exists():continue
    d.mkdir(exist_ok=True)
    if not (base/'state.bin').exists():launch(r,base,0,0,h)
    e=float(read(base/'diagnostics.csv')[0]['energy'])
    angle=np.deg2rad(r['pulse_angle'])
    c=pulse(base/'state.bin',d,h,[12.5,10+8*np.cos(angle),-15+8*np.sin(angle)],11,6,sign)
    launch(r,d,-1,48,h)
    q=read(d/'diagnostics.csv')
    work=float(q[0]['energy'])-e
    drift=float(q[-1]['energy'])-float(q[0]['energy'])
    assert len(q)==49 and abs(work-6)<.0002 and abs(drift)<.2
    write(R/(n+'_power.csv'),[dict(case=n,amplitude=c,base=e,work=work,drift48=drift,digest=sha(d/'state.bin'))])
    (d/'early').touch()
    print(n,work,drift,flush=True)
def late(fine=False):
  for r,sign,n in names(fine):
    d=W/n
    if (d/'late').exists():continue
    assert (R/(n+'_motion.npz')).exists()
    assert sha(d/'state.bin')==read(R/(n+'_power.csv'))[0]['digest']
    launch(r,d,48,180,.625 if fine else H)
    (d/'late').touch()
    print(n,'late',flush=True)
if __name__=='__main__':
  (early if sys.argv[1]=='early' else late)('fine' in sys.argv)
