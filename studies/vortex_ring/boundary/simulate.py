"""Recreate finite-domain experiments with fixed lab coordinates."""
import numpy as np
import csv, shutil, hashlib, os, sys, subprocess as sp
from pathlib import Path
from engine import write,read,sha
from features import measure
import energy
P=Path(__file__).resolve().parent
R=P/'raw';S=P/'results';T=P/'reference'
W=Path(os.environ['WORKBOX']).resolve() if 'WORKBOX' in os.environ else Path('/tmp/wallcalc')
Z0=np.array([-40.,-30.,-55.])
def compile_gp():
    W.mkdir(parents=True,exist_ok=True)
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17',P/'solver/gp.cpp','-o',W/'gp'],check=True)
def pulse(a,v,d,h,xyz,width,work,sign,pad):
  # All changed nodes are in the interior. Include every affected link.
  ctr=(np.asarray(xyz)+[40,30,55])/h+pad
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
def design():
    configs={a['case']:a for a in read(T/'accepted.csv')}
    series=[]
    for grid,prep,controls in [('c','a',[(0,0),(0,10),(0,20)]),('c','b',[(0,0),(0,10),(0,20)]),('f','a',[(0,0),(0,10),(0,20)]),('c','a',[(5,0),(15,0)])]:
        for pad,extra in controls:
            for family in ['V2','V6']:
                label=family+prep+'0'+grid
                name=label+'_'+('X'+str(40+extra) if pad==0 else 'B'+str(80+pad*2))
                series.append(dict(name=name,source=label,grid=grid,family=family,prep=prep,h=5/7 if grid=='c' else .625,dt=.2 if grid=='c' else .1,pad=pad,extra=extra,front=40+pad+extra))
    return series
def make(v):
    name=v['name'];d=W/name;d.mkdir(exist_ok=True)
    r=next(a for a in read(T/'accepted.csv') if a['case']==v['source'][:-1])
    h=v['h'];pad=round(v['pad']/h);span=round(80/h)+1;ny=span+2*pad;nx=ny+round(v['extra']/h)
    def run(start,end):
        cmd=[W/'gp',d,r['theta'],h,round(1/v['dt']),end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),start,0,v['pad'],v['extra']]
        sp.run(list(map(str,cmd)),check=True)
    def field(f):
        a=np.fromfile(d/f,dtype=np.float32).reshape(2,ny,ny,((nx+17)//16)*16)
        return a,a[...,1:nx+1]
    def inner(u):return u[:,pad:pad+span,pad:pad+span,pad:pad+span]
    run(0,0)
    a,u=field('state.bin')
    theta=np.deg2rad(float(r['pulse_angle']))
    amp=pulse(a,u,d,h,[12.5,10+8*np.cos(theta),-15+8*np.sin(theta)],11,6,1,pad)
    digest=hashlib.sha256(inner(u).tobytes()).hexdigest()
    e0=float(read(d/'diagnostics.csv')[0]['energy'])
    ref=R/(v['source']+'_X40_initial.csv')
    if v['pad'] or v['extra']:assert read(ref)[0]['initial_hash']==digest
    e=energy.diagnostic(u,h)
    assert abs(e-e0-6)<.0002,(name,e-e0)
    initial=dict(**v,initial_hash=digest,work=e-e0,e0=e0,energy=e,amplitude=amp)
    write(R/(name+'_initial.csv'),[initial])
    print('start',name,flush=True)
    run(-1,300)
    for k in ['gauges','diagnostics']:shutil.copyfile(d/(k+'.csv'),R/(name+'_'+k+'.csv'))
    a,u=field('at104.bin')
    b=np.zeros((2,span,span,((span+17)//16)*16),dtype=np.float32)
    b[...,1:span+1]=inner(u)
    b.tofile(d/'crop.bin')
    try:features,_=measure(d/'crop.bin',h)
    except (ValueError,AssertionError) as e:features={'invalid':str(e) or 'incomplete core'}
    write(R/(name+'_state.csv'),[dict(name=name,**features)])
    for f in ['at104.bin','state.bin','crop.bin']:(d/f).unlink()
    (d/'ready').touch()
    print('solved',name,read(d/'diagnostics.csv')[-1]['elapsed_s'],flush=True)
if __name__=='__main__':
    compile_gp()
    write(R/'design.csv',design())
    for v in design():
        if (R/(v['name']+'_trace.csv')).exists() or (W/v['name']/'ready').exists():continue
        make(v)
