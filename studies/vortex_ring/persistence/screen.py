"""Run only through t=104, screening on both meshes before continuation."""
from match import *
from shutil import copyfile
def designs(i,side,level):
    rng=np.random.default_rng([371902,i])
    ang=[25,82,128,206,258,329,167,281,348][i]
    rad=rng.uniform(7.93,8.07)
    p=rng.uniform(-.105,.105,5)
    p[4]+=(-1 if side=='a' else 1)*.026/(2**level)
    return dict(case=f'V{i+1}{side}{level}',family=f'V{i+1}',theta=ang,x=-10+rng.uniform(-.14,.14),radius=rad,
        axial=[8.82,9.58,9.01,9.42,8.94,9.66,8.85,9.35,9.08][i],lateral=rad+[9.10,9.07,9.02,9.19,9.17,9.00,9.09,9.02,9.13][i],
        phi=rng.uniform(0,360),pulse_angle=ang+rng.uniform(-22,22),**dict(zip(['A','X','Y','Z','XZ'],p)))
def pre(r,mesh):
    n=r['case']+mesh
    h=H if mesh=='c' else .625
    d=W/n;d.mkdir(exist_ok=True)
    out=R/(n+'_obs.csv')
    if out.exists():return read(out)[-1]
    launch(r,d,0,0,h)
    a=np.deg2rad(r['pulse_angle'])
    e0=float(read(d/'diagnostics.csv')[0]['energy'])
    amp=pulse(d/'state.bin',d,h,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,1)
    launch(r,d,-1,104,h)
    e=float(read(d/'diagnostics.csv')[0]['energy'])
    assert abs(e-e0-6)<.0002
    z=[]
    for t in range(88,105,4):
        src=d/f'at{t}.bin';v,_=measure(src,h)
        z.append(dict(name=n,mesh=mesh,t=t,source=sha(src),prep=e-e0,energy=e,amp=amp,case=r['case'],family=r['family'],**{'start_'+k:r[k] for k in r if k not in ['case','family']},**v))
        if t!=104:src.unlink()
    write(out,z)
    (d/'state.bin').unlink()
    return read(out)[-1]
def main():
    compile_gp()
    accepted=[];rows=[]
    for i in range(9):
        if len(accepted)==12:break
        for level in range(3):
            states=[designs(i,s,level) for s in 'ab']
            both=True
            for mesh in 'cf':
                u={'name':states[0]['case']+mesh};v={'name':states[1]['case']+mesh}
                try:
                    u=pre(states[0],mesh);v=pre(states[1],mesh)
                except ValueError as exc:
                    if str(exc) not in ['Expected one regular open line and one closed ring','Degenerate or incomplete core projection']:raise
                    name=v['name'] if 't' in u else u['name']
                    d=W/name
                    snap=topcheck.measure(d/'01040.bin',H if mesh=='c' else .625,full=True)
                    write(R/(name+'_excluded.csv'),[dict(reason=str(exc),**snap)])
                    temp=dict.fromkeys(CAL,0.)
                    z=dict.fromkeys(pair(temp,temp),'');z.update(core=0,geo=0,velocity=0)
                    rows.append(dict(family='V'+str(i+1),level=level,mesh=mesh,A=u['name'],B=v['name'],**z))
                    print('input unavailable',name,flush=True);both=False;break
                z=pair(u,v)
                rows.append(dict(family=u['family'],level=level,mesh=mesh,A=u['name'],B=v['name'],**z))
                print(u['family'],level,mesh,round(z['coremax'],4),flush=True)
                both=both and z['core']==1
                if not both:break
            write(R/'screen.csv',rows)
            if both:
                accepted.extend(states)
                break
            for r in states:
                for mesh in 'cf':release(r['case']+mesh)
    write(R/'accepted.csv',accepted)
    print('accepted',len(accepted),flush=True)
if __name__=='__main__':main()
