from prep import *
import arc, topcheck as tc
import time
tc.ORIGIN=Z0-5
tc.BOX=np.full(3,90.)
CAL=dict(gap=.15,point_gap=.18,axial=.25,lateral=.25,curvature=.006,radius=.12,speed=.010,closing=.010,logJ=.02,logsv=.012)
def match(a,b):
    v={k:float(b[k])-float(a[k]) for k in CAL}
    d={k:abs(v[k])/c for k,c in CAL.items()};lim=max(d,key=d.get)
    return dict(worst=d[lim],limiting=lim,**v)
def observation(src,h,trial,t):
    dest=src.parent/'crop.bin'
    crop(src,h,dest)
    try:row,ring=arc.measure(dest,h)
    finally:dest.unlink()
    return dict(case=trial,family=trial[:2],mesh=trial[-1],t=t,source=sha(src),**row),ring
def ready(r,m):
    p=R/(r['family']+m+'_base.csv')
    for _ in range(1800):
        if p.exists() and p.stat().st_size>80:return
        time.sleep(1)
    raise ValueError('Missing time-88 control')
def attempt(r,m,level,sign):
    h=H[m];parent=r['family']+m
    key=r['family']+('p' if sign==1 else 'm')+str(level)+m
    d=W/key;d.mkdir(exist_ok=True)
    out=R/(key+'_obs.csv')
    if out.exists():return key,read(out)[-1]
    src=W/parent/'at88.bin'
    assert sha(src)==read(R/(parent+'_base.csv'))[0]['source']
    try:base,g=observation(src,h,key,88)
    except ValueError as err:
        write(R/(key+'_excluded.csv'),[dict(name=key,reason=str(err))]);return key,None
    j=(int(base['start'])+15)%240
    point=g['xyz'][j];e=.4/4**level
    a,u=full(src,h);e0=energy.diagnostic(u,h)
    amp=pulse(a,u,d,h,point,5,e,sign,round(5/h))
    E=energy.diagnostic(u,h);assert abs(E-e0-e)<.0002
    run(r,h,d,88,104)
    diag=read(d/'late.csv')
    drift=max(abs(float(v['energy'])-E) for v in diag if float(v['mass'])>0)
    write(R/(key+'_work.csv'),[dict(case=key,source=sha(src),requested=e,before=e0,energy=E,work=E-e0,sign=sign,amp=amp,drift=drift,idx=j,x=point[0],y=point[1],z=point[2])])
    seq=[tc.measure(W/parent/'00880.bin',h)]+[tc.measure(d/f'{t:05d}.bin',h) for t in range(880+(2 if m=='c' else 1),1041,2 if m=='c' else 1)]
    write(R/(key+'_prefix.csv'),seq)
    if not all(x['agree'] and x['nloops']==x['cycles']==x['nopen']==x['wopen']==1 and not x['bad'] and not x['ambiguous'] and x['wall']>3 for x in seq):
        return key,None
    z=[base];track=[g]
    for t in range(92,105,4):
        try:a,b=observation(d/f'at{t}.bin',h,key,t)
        except ValueError as err:
            write(R/(key+'_excluded.csv'),[dict(name=key,reason=str(err))]);return key,None
        z.append(a);track.append(b)
    np.savez_compressed(R/(key+'_ring.npz'),t=np.arange(88,105,4),**{k:np.stack([v[k] for v in track]) for k in g})
    write(out,z)
    return key,z[-1]
def release(key,keep):
    for f in (W/key).glob('*.bin'):
        if not keep or f.name not in ('at104.bin','01040.bin'):f.unlink()
def main():
    trials=[];eligible=[]
    for r in design():
        for m in 'cf':ready(r,m)
        for level in range(3):
            group=[];passed=True
            for m in 'cf':
                k1,a=attempt(r,m,level,1);k2,b=attempt(r,m,level,-1)
                group.extend([k1,k2])
                info=match(a,b) if a and b else dict(worst='',limiting='unavailable',**dict.fromkeys(CAL,''))
                good=int(info['worst']!='' and info['worst']<=1)
                trials.append(dict(family=r['family'],mesh=m,level=level,plus=k1,minus=k2,passed=good,**info))
                print(k1,k2,info['worst'],info['limiting'],flush=True)
                write(R/'trials.csv',trials)
                if not good:passed=False;break
            for k in group:release(k,passed)
            if passed:
                eligible.extend(dict(case=k,family=r['family'],mesh=k[-1],level=level) for k in group)
                write(R/'accepted.csv',eligible);break
    assert eligible
    (W/'screened').touch()
if __name__=='__main__':main()
