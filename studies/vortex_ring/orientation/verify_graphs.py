"""Post hoc inspection of immediate fields and a single unusual sample, never a response endpoint."""
import tempfile,hashlib,sys,shutil
from pathlib import Path
from scipy.spatial.distance import pdist
from prepare import raw,H,root,p,arms,np,step,screen,events
tc=screen.tc
dest=Path('results')
def extract():
    masses=[]
    for m,h in H.items():
        a,u=p.full(root/('base'+m)/'at88.bin',h)
        weights=p.energy.edge(u.shape[-1])
        mass=sum(np.einsum('zyx,z,y,x->',abs(v)**2,weights[k:k+len(v)],weights,weights) for k,v in p.energy.blocks(u))*h**3
        masses.append(dict(mesh=m,mass=mass))
        for arm in arms:
            name='P'+arm+m
            info=p.read(raw/(name+'_prep.csv'))[0]
            a,u=p.full(root/('base'+m)/'at88.bin',h)
            with np.load(raw/(name+'.npz')) as z:
                lo=np.floor((z['position']-p.Z0+5)/h-4/h).astype(int)-2
                v=z['changed']
                cube=u[(slice(None),)+tuple(slice(i,i+n) for i,n in zip(lo[::-1],v.shape))]
                cube[0]=v.real;cube[1]=v.imag
            assert hashlib.sha256(a.tobytes()).hexdigest()==info['prepared']
            ids=np.flatnonzero(np.square(u[0],dtype=float)+np.square(u[1],dtype=float)<.88)
            vox=np.empty(len(ids),tc.DTYPE)
            vox['id']=ids;vox['r']=u[0].ravel()[ids];vox['i']=u[1].ravel()[ids]
            vox.tofile(raw/(name+'_immediate.bin'))
            if name=='Ptransversef':
                with tempfile.TemporaryDirectory(dir=root) as tmp:
                    d=Path(tmp)
                    a.tofile(d/'state.bin')
                    step(p.design()[0],m,d,88,90)
                    for k in (894,895,896):shutil.copyfile(d/f'{k:05d}.bin',raw/f'{k:05d}.bin')
    p.write(raw/'mass.csv',masses)
def replay():
    mass={a['mesh']:float(a['mass']) for a in p.read(raw/'mass.csv')}
    prep=p.read(dest/'preparations.csv');diag=p.read(dest/'diagnostics.csv')
    quality=[];checked=[];loops=[]
    for row in prep:
        m=row['mesh'];arm=row['arm'];name='P'+arm+m;h=H[m]
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'00880.bin'
            shutil.copyfile(raw/(name+'_immediate.bin'),path)
            st=tc.measure(path,h,True)
            assert events.state(st)=='separate'
            checked.append(dict(mesh=m,arm=arm,**st))
        seq=p.read(raw/(name+'_top.csv'))
        assert all(events.state(r)==r['classification'] for r in seq)
        minwall=min(float(s['wall']) for s in seq+[st] if s['wall']!='')
        bad=sum(int(r['agree'])!=1 for r in seq)
        other=sum(int(r['agree'])==1 and r['classification']!='separate' for r in seq)
        def last(a):return next(q for q in diag if q['arm']==a and q['mesh']==m and q['t']=='104')
        ex=last(arm);free=last('free')
        quality.append(dict(arm=arm,mesh=m,ambiguous=bad,other=other,separate=len(seq)-bad-other,
          min_wall_when_measurable=minwall,passes=int(not bad+other and minwall>3),
          mass_drift=float(ex['mass'])-mass[m]-float(row['dm']),mass_drift_minus_free=float(ex['mass'])-float(free['mass'])-float(row['dm']),
          energy_drift=float(ex['drift']),energy_drift_minus_free=float(ex['drift'])-float(free['drift'])))
    for k in (894,895,896):
        h=H['f'];path=raw/f'{k:05d}.bin'
        row=next(a for a in p.read(raw/'Ptransversef_top.csv') if int(round(float(a['t'])*10))==k)
        assert p.sha(path)==row['sha256']
        check=tc.measure(path,h,True)
        assert all(int(check[key])==int(row[key]) for key in ('nloops','cycles','nopen','wopen','agree'))
        n,stride=tc._index(h);data=tc._read(path,n);lookup=tc._lookup(n)
        lookup[data['id']]=np.arange(len(data),dtype=np.int32)
        try:
            q,ff=tc._faces(data,n,stride,lookup,True)
            l,c,bad=tc._trace(data,h,n,stride,q,ff)
        finally:lookup[data['id']]=-1
        for i,ring in enumerate(sorted(c,key=tc.extent,reverse=True)):
            loops.append(dict(t=k/10,loop=i+1,vertices=len(ring),length=tc.extent(ring),diameter=max(pdist(ring)),diameter_in_cells=max(pdist(ring))/h))
    p.write(dest/'immediate.csv',checked);p.write(dest/'quality.csv',quality);p.write(dest/'loop_check.csv',loops)
if __name__=='__main__':
    if '--extract' in sys.argv:extract()
    replay()
