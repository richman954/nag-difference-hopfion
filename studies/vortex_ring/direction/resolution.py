"""Early-only resolution checks in a separate directory. Keep all forecasts fixed."""
from screen import *
U=P/'resolution'
def go(r,h,d,begin,end):
    cmd=[W/'gp',d,r['theta'],h,10,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),begin,0,5,0]
    sp.run(list(map(str,cmd)),check=True)
def new(h,code):
    r=design()[0];m=read(R/'accepted.csv')[0]
    assert m['family']==r['family']=='N1'
    work=.4/4**int(m['level'])
    d=W/('further'+code);d.mkdir(exist_ok=True,parents=True)
    tc.ORIGIN=Z0.copy()
    go(r,h,d,0,0)
    E0=float(read(d/'diagnostics.csv')[0]['energy'])
    a,u=full(d/'state.bin',h)
    q=np.deg2rad(r['pulse_angle'])
    pulse(a,u,d,h,[12.5,10+8*np.cos(q),-15+8*np.sin(q)],11,6,1,round(5/h))
    go(r,h,d,-1,88)
    E1=float(read(d/'diagnostics.csv')[0]['energy'])
    assert abs(E1-E0-6)<.0002
    shutil.copyfile(d/"at88.bin",d/"shared88.bin")
    results=[]
    for sign,s in [(1,'p'),(-1,'m')]:
        key='N1'+s+m['level']+code
        src=d/'shared88.bin';base,g=observation(src,h,key,88)
        j=(int(base['start'])+15)%240;point=g['xyz'][j]
        a,u=full(src,h);EA=energy.diagnostic(u,h)
        amp=pulse(a,u,d,h,point,5,work,sign,round(5/h))
        EB=energy.diagnostic(u,h);assert abs(EB-EA-work)<.0002
        go(r,h,d,88,104)
        assert base['source']==sha(src)
        seq=[tc.measure(d/f'{t:05d}.bin',h) for t in range(880,1041)]
        write(U/(key+'_prefix.csv'),seq)
        ok=all(x['agree'] and x['nloops']==x['cycles']==x['nopen']==x['wopen']==1 and not x['bad'] and not x['ambiguous'] and x['wall']>3 for x in seq)
        z=[base];track=[g]
        for t in range(92,105,4):
            a,b=observation(d/f'at{t}.bin',h,key,t)
            z.append(a);track.append(b)
        np.savez_compressed(U/(key+'_ring.npz'),t=np.arange(88,105,4),**{k:np.stack([v[k] for v in track]) for k in g})
        write(U/(key+'_obs.csv'),z)
        results.append(dict(case=key,h=h,dt=.1,work0=E1-E0,work=EB-EA,amplitude=amp,eligible=int(ok),initial_hash=base['source']))
        print(key,ok,z[-1]['logA'],flush=True)
    write(U/(code+'_info.csv'),results)
    for f in d.glob('*.bin'):f.unlink()
if __name__=='__main__':
    U.mkdir(exist_ok=True)
    for h,code in [(5/7,'t'),(5/9,'x')]:
        if not (U/(code+'_info.csv')).exists():new(h,code)
