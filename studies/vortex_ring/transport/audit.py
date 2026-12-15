"""Audit the compact replay, with no access to the volumetric solver scratch directory."""
from analysis import *
from outcomes import classify
from observe import splitcurr, sampletube
def geometry():
    # kinematic boost test at arbitrary samples
    rng=np.random.default_rng(18448)
    j=rng.normal(size=(45,3));rho=rng.uniform(.01,1.1,45)
    v=rng.normal(size=(45,3));u=rng.normal(size=3)
    normals=rng.normal(size=(45,3));normals/=norm(normals)[:,None]
    first=splitcurr(j,rho,v,normals)
    second=splitcurr(j+rho[:,None]*u,rho,v+u,normals)
    np.testing.assert_allclose(first[:,1],second[:,1],atol=2e-14)
    np.testing.assert_allclose(second[:,0]-first[:,0],rho*(normals@u),atol=2e-14)
    # A circle expanding at unit speed in a uniform stationary field.
    z=np.arange(240)*np.pi/120
    unit=np.stack([z*0,np.cos(z),np.sin(z)],axis=1)
    x=8*unit+[0,10,-15]
    field=np.zeros((2,113,113,113),dtype='f')
    field[0]=1
    for r in (1.5,2.5,3.5,4.5):
        pair,*_=sampletube(field,x,unit,H,r)
        q=pair[:,:,1]-pair[:,:,0]
        np.testing.assert_allclose(q[:,0],0,atol=2e-12)
        np.testing.assert_allclose(q[:,1],-r/16,atol=2e-12)
    print('PASS boost, sign, sidewall area and moving expanding ring')
def check_inputs():
    for f in ['design.sha256','extension.sha256','frozen.sha256']:
        for line in (P/f).read_text().splitlines():
            dig,p=line.split()
            assert sha(P/p)==dig,p
    obs,pairs=records()
    assert len(obs)==48 and len(pairs)==24
    for values,name in [(obs,'present'),(pairs,'matching')]:
        for r,t in zip(values,read(R/(name+'.csv')),strict=True):
            for k,v in r.items():
                if isinstance(v,str):assert v==t[k]
                else:np.testing.assert_allclose(float(t[k]),float(v),atol=1e-12)
    assert sum(x['matched'] for x in pairs)==23
    for z in obs:
        assert abs(z['work']-6)<.0002
        for f in ['lab','rel']:
            for r in (15,25,35,45):
                p=f+str(r)+'_'
                assert z[p+'in']>=0 and z[p+'out']>=0
                np.testing.assert_allclose(z[p+'out']-z[p+'in'],z[p+'net'],atol=1.e-12)
    print('PASS frozen inputs, present features, prespecified matching and current identities')
def leakage():
    d=read(R/'present.csv'); fam,fold=meta(d);y=labels(d)
    for f in range(4):
        loc=fold==f
        assert set(int(d[i]['degrees']) for i in np.where(loc)[0])=={(90*f-16)%360,90*f+16}
        assert not set(fam[loc])&set(fam[~loc])
    x=fmat(d,definitions()['rel35_both'])
    direct=cross(x,y,fam,fold)
    pred,_,_=nested(d,y)
    for k in range(4):
        test=fold==k
        changed=y.copy();changed[test]=1-changed[test]
        alt,_,_=nested(d,changed)
        for m in pred:np.testing.assert_array_equal(pred[m][test],alt[m][test])
        np.testing.assert_array_equal(cross(x,changed,fam,fold)[test],direct[test])
    h=hist_matrix(d)
    for rep in range(199):
        v=permute(h,fam,rep)
        np.testing.assert_array_equal(np.sort(v,axis=1),np.sort(h,axis=1))
        order=np.broadcast_to(np.arange(6)[None,:,None],h.shape)
        order=permute(order,fam,rep)
        np.testing.assert_array_equal(order[::2],order[1::2])
    print('PASS held-out grouping, held-out label changes, nested selection, 199 paired shuffles')
def check_outputs():
    paths=sorted(R.glob('*_outcome.csv'))
    counts=Counter()
    for path in paths:
        a=read(path)[0];name=a['case']
        t=read(R/(name+'_trace.csv'))
        assert len(t)==540
        b=classify(t)
        for k in b:assert str(b[k])==a[k],(name,k,b[k],a[k])
        assert float(a['energy_max'])<.001
        power=read(R/(name+'_power.csv'))[0]
        if 'clearance' in power:
            assert float(power['clearance'])>=1 and abs(float(power['work'])-35)<.0002
        else:assert abs(float(power['work'])-6)<.0002
        counts[b['outcome']]+=1
    print('PASS paired topology decisions and numerical drift on',len(paths),'traces (all panels)',counts)
if __name__=='__main__':
    geometry()
    if '--geometry' not in sys.argv:
        check_inputs();leakage();check_outputs()
