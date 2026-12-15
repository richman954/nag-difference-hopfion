"""Recover N1's early checkpoints without creating later states."""
import csv,shutil,subprocess,sys,os
from pathlib import Path
import numpy as np
import prep as p
from screen import observation
H=dict(c=5/7,t=5/7,f=5/8,x=5/9)
root=p.W
ref=p.P
record=lambda name: p.read((ref/('raw' if name[-1] in 'cf' else 'resolution'))/(name+'_obs.csv'))
def step(r,m,d,start,end):
    h=H[m]
    cmd=[root/'gp',d,r['theta'],h,5 if m=='c' else 10,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),start,0,5,0]
    subprocess.run(list(map(str,cmd)),check=True)
def shared(r,m):
    h=H[m];d=root/('base'+m);d.mkdir(exist_ok=True)
    cached=os.environ.get('PREEXISTING')
    b=d/'at88.bin'
    if b.exists():return b
    if m in 'cf' and cached:
        shutil.copyfile(Path(cached)/(r['family']+m)/'at88.bin',b)
    else:
        step(r,m,d,0,0)
        a,u=p.full(d/'state.bin',h)
        q=np.deg2rad(r['pulse_angle'])
        p.pulse(a,u,d,h,[12.5,10+8*np.cos(q),-15+8*np.sin(q)],11,6,1,round(5/h))
        step(r,m,d,-1,88)
    return b
def build(m):
    r=p.design()[0];h=H[m]
    b=shared(r,m)
    for s,sgn in [('p',1),('m',-1)]:
        name='N1'+s+'0'+m
        expected=record(name)
        assert p.sha(b)==expected[0]['source']
        obs,g=observation(b,h,name,88)
        i=(int(obs['start'])+15)%240
        d=root/name;d.mkdir(exist_ok=True)
        a,u=p.full(b,h)
        amp=p.pulse(a,u,d,h,g['xyz'][i],5,.4,sgn,round(5/h))
        if not (d/'at104.bin').exists():step(r,m,d,88,104)
        for row in expected[1:]:
            z=d/('at'+row['t']+'.bin')
            assert p.sha(z)==row['source'],(name,row['t'],p.sha(z),row['source'])
        print(name,'hashes OK',amp,flush=True)
        for z in d.glob('0*.bin'):z.unlink()
        (d/'complete').touch()
if __name__=='__main__':
    p.compile_gp()
    for m in 'xtcf':build(m)
