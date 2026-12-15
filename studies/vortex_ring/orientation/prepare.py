"""Development screen on a single existing early GP state. No evolution beyond 104."""
import tempfile, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import prep as p,screen,events
from measure import metrics, load,save,stencil,eg,window
from recover import step,root,H
screen.tc.ORIGIN=p.Z0.copy()  # _trace's frame has a constant +5 translation
screen.tc.BOX=np.full(3,90.)
arms=['free','parallel','transverse','magnitude']
raw=Path('preparation');raw.mkdir(exist_ok=True)
def local(v,h):
    return h/2*sum((abs(np.diff(v,axis=k))**2).sum() for k in range(3))+h**3/4*((1-abs(v)**2)**2).sum()
def patch(m,arm):
    h=H[m];z=load('N1'+m+'_88')
    b=root/('base'+m)/'at88.bin'
    assert p.sha(b)==str(z['digest'])
    a,u=p.full(b,h)
    i=window(int(z['start']))[15];assert i==9
    ctr=(z['x'][i]-p.Z0+5)/h
    lo=np.floor(ctr-4/h).astype(int)-2;hi=np.ceil(ctr+4/h).astype(int)+3
    assert min(lo)>0 and max(hi)<u.shape[-1]
    sl=tuple(slice(l,r) for l,r in zip(lo[::-1],hi[::-1]))
    crop=u[(slice(None),)+sl]
    pos=np.indices(crop.shape[1:],dtype=float)[::-1]
    r=np.linalg.norm(pos+(lo-ctr)[:,None,None,None],axis=0)*h
    f=np.clip((r-2.6)/1.4,0,1);w=1-f**3*(10-15*f+6*f**2)
    old=crop[0].astype(float)+1j*crop[1].astype(float)
    scale=1.25 if arm=='magnitude' else 1.
    e=z['e'][i];y=np.cross(z['tangent'][i],e)
    if arm=='transverse':e,y=y,e
    target=z['s2'][i]**2/scale*np.outer(e,e)+z['s1'][i]**2*scale*np.outer(y,y)
    inv=np.linalg.pinv(z['D'][i])
    lam,Q=np.linalg.eigh(inv.T@target@inv)
    assert np.all(lam>0) and abs(np.prod(lam)-1)<1e-10
    np.testing.assert_allclose(z['D'][i].T@Q@np.diag(lam)@Q.T@z['D'][i],target,atol=1e-11)
    transformed=np.einsum('ji,j...->i...',Q,crop.astype(float))
    change=np.einsum('ij,j...->i...',Q,transformed*np.exp(.5*np.log(lam[:,None,None,None])*w))
    value=change[0]+1j*change[1];value[w==0]=old[w==0]
    if arm=='free':value=old.copy()
    return z,i,a,u,crop,old,value,w
def charge(m,arm):
    *_,old,v,w=patch(m,arm)
    return local(v,H[m])-local(old,H[m])
def current(a,b,h,w):
    def links(u,k):
        z=np.moveaxis(u,k,0)
        return (z[:-1].conj()*z[1:]).imag/h
    delta=[];inside=[];active=[]
    for k in range(3):
        y=np.moveaxis(w,k,0)
        delta.extend((links(b,k)-links(a,k)).flatten())
        inside.extend((np.minimum(y[:-1],y[1:])==1).flatten())
        active.extend((np.maximum(y[:-1],y[1:])>0).flatten())
    d=np.array(delta)
    return [np.mean(d[j]**2)**.5 for j in (inside,active)]
def configure(m,arm,work,d):
    h=H[m];z,i,a,u,crop,old,v,w=patch(m,arm)
    e0=p.energy.diagnostic(u,h)
    base=local(old,h);fn=lambda x:local(v*np.exp(1j*x*w),h)-base-work
    phase=0.
    if arm!='free':
        t=next(y/20 for y in range(1,161) if fn(y/20)>=0)
        phase=brentq(fn,t-.05,t)
    v*=np.exp(1j*phase*w)
    crop[0]=v.real;crop[1]=v.imag
    v=crop[0].astype(float)+1j*crop[1].astype(float)
    assert np.array_equal(v[w==0],old[w==0])
    de=p.energy.diagnostic(u,h)-e0
    assert abs(de-work)<.0002
    rms_core,rms_all=current(old,v,h,w)
    dm=(abs(v)**2-abs(old)**2).sum()*h**3
    k=round(5/h)
    _,lo,values=stencil(u[:,k:-k,k:-k,k:-k],z['seed'][[i]],h)
    val,g=eg.interp(values.reshape(-1,4,4,4),(z['x'][[i]]-eg.origin)/h-lo,h)
    D=np.stack([g.real,g.imag],axis=1)
    mt=metrics(D,z['dr'][[i]],z['rel'][[i]])
    a.tofile(d/'state.bin')
    name='P'+arm+m
    np.savez(raw/(name+'.npz'),D=D,position=z['x'][i],dr=z['dr'][i],lo=lo,values=values,phase=phase,
             w=w,old=old,changed=v,h=h,initial_D=z['D'][i],initial_rel=z['rel'][i])
    return dict(arm=arm,mesh=m,h=h,t=88,source=str(z['digest']),prepared=p.sha(d/'state.bin'),
            work_target=work,work=de,energy0=e0,phase=phase,dm=dm,current_core=rms_core,current_active=rms_all,
            align=mt['align'][0],q=mt['q'][0],residual=abs(val[0]),J=mt['J'][0],A=mt['A'][0],
            dlogJ=np.log(mt['J'][0]/z['J'][i]),dlogA=np.log(mt['A'][0]/z['A'][i]),
            delta_gradient=(mt['trace'][0]-z['trace'][i])*.5)
def run():
    costs={(g,a):charge(g,a) for g in 'ctfx' for a in arms}
    work=max(.4,math.ceil(11*max(costs.values()))/10)
    print(costs,'work',work,flush=True)
    p.write(raw/'costs.csv',[dict(mesh=m,arm=arm,raw_work=x) for (m,arm),x in costs.items()])
    for (m,arm),c in costs.items():
        name='P'+arm+m
        if (raw/(name+'_top.csv')).exists():continue
        with tempfile.TemporaryDirectory(dir=root) as folder:
            d=Path(folder);h=H[m]
            row=configure(m,arm,0 if arm=='free' else work,d)
            row['raw_work']=c
            print(name, {k:float(row[k]) for k in ['work','dm','align','dlogA','residual']},flush=True)
            p.write(raw/(name+'_prep.csv'),[row])
            step(p.design()[0],m,d,88,104)
            for t in (88,92,96,100,104):
                save(name+'_'+str(t),d/f'at{t}.bin',h,row['prepared'] if t==88 else '')
            logs=[{k:v for k,v in a.items() if k!='elapsed_s'} for a in p.read(d/'late.csv') if float(a['energy'])>0]
            p.write(raw/(name+'_energy.csv'),logs)
            rows=[]
            for tick in range(880+(2 if m=='c' else 1),1041,2 if m=='c' else 1):
                f=d/f'{tick:05d}.bin'
                r=screen.tc.measure(f,h);rows.append(dict(**r,classification=events.state(r),sha256=p.sha(f)))
            print('states',set(r['classification'] for r in rows),flush=True)
            p.write(raw/(name+'_top.csv'),rows)
if __name__=='__main__':run()
