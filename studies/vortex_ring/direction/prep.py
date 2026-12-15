"""Recreate finite-domain experiments with fixed lab coordinates."""
import numpy as np
import csv, shutil, hashlib, os, sys, subprocess as sp
from pathlib import Path
from engine import write,read,sha

import energy
P=Path(__file__).resolve().parent
R=P/'raw';S=P/'results';T=P/'reference'
W=Path(os.environ['RUN']).resolve()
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
    rows=[]
    # Independent random phases, angle and ring radii, stratified offsets.
    for i,(angle,ax,lat) in enumerate([(14,8.80,9.08),(76,8.82,9.00),(155,9.45,9.15),(239,8.89,9.21),(315,9.66,8.98),(199,8.76,9.11),(294,8.69,9.03),(48,9.21,9.37)]):
        g=np.random.default_rng([8585721,i])
        rad=g.uniform(7.93,8.07)
        rows.append(dict(family='N'+str(i+1),theta=angle,x=-10+g.uniform(-.14,.14),radius=rad,
            axial=ax,lateral=rad+lat,phi=g.uniform(0,360),pulse_angle=angle+g.uniform(-20,20),
            **dict(zip(['A','X','Y','Z','XZ'],g.uniform(-.105,.105,5)))))
    return rows
H={'c':5/7,'f':.625}
def run(r,h,d,start,end):
    cmd=[W/'gp',d,r['theta'],h,5 if h==5/7 else 10,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),start,0,5,0]
    sp.run(list(map(str,cmd)),check=True)
def full(path,h):
    n=round(90/h)+1
    a=np.fromfile(path,dtype=np.float32).reshape(2,n,n,((n+17)//16)*16)
    return a,a[...,1:n+1]
def crop(path,h,dest):
    _,u=full(path,h);n=round(80/h)+1;k=round(5/h)
    b=np.zeros((2,n,n,((n+17)//16)*16),dtype=np.float32)
    b[...,1:n+1]=u[:,k:-k,k:-k,k:-k];b.tofile(dest)
def shared(r,m):
    h=H[m];n=r['family']+m;d=W/n;d.mkdir(exist_ok=True)
    if (R/(n+'_base.csv')).exists():return
    run(r,h,d,0,0)
    e0=float(read(d/'diagnostics.csv')[0]['energy'])
    a,u=full(d/'state.bin',h)
    q=np.deg2rad(r['pulse_angle'])
    amp=pulse(a,u,d,h,[12.5,10+8*np.cos(q),-15+8*np.sin(q)],11,6,1,round(5/h))
    run(r,h,d,-1,88)
    rows=read(d/'diagnostics.csv')
    E=float(rows[0]['energy']);assert abs(E-e0-6)<.0002
    (d/'state.bin').unlink()
    dest=R/(n+'_base.csv')
    write(dest,[dict(family=r['family'],grid=m,prep=E-e0,energy=E,amp=amp,energy88=float(rows[-1]['energy']),source=sha(d/'at88.bin'))])
    print('through 88:',n,rows[-1]['elapsed_s'],flush=True)
if __name__=='__main__':
    compile_gp()
    write(R/'backgrounds.csv',design())
    for r in design():
        for m in 'cf':shared(r,m)
