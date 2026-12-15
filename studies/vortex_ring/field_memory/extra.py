"""Secondary analyses specified after looking at early sectors. Keep separate."""
from compare import *
from observe import frame, tracking
from simulate import W
def derive():
    for row in designs():
        n=row['case']
        dest=R/(n+'_shape.npz')
        if dest.exists():continue
        xyz=[]; curvature=[]; distance=[]
        for t in range(49):
            q,*_=frame(W/n,t,5/7)
            x=q[:240]
            xyz.append(x)
            u=np.roll(x,-8,axis=0)-x;v=x-np.roll(x,8,axis=0)
            curvature.append(2*norm(np.cross(u,v))/(norm(u)*norm(v)*norm(u+v)))
            distance.append(cKDTree(q[240:]).query(x)[0])
        labels=tracking.track(xyz,48)
        np.savez_compressed(dest,curvature=tracking.sample(curvature,labels),distance=tracking.sample(distance,labels))
        print(n,flush=True)
def analyze(dest):
    info,features,fam,sector,ref,y,y140=load_data(False)
    near=features[0][:,:,0].argmin(1)
    c=models(features)['C']
    geom=models(features)['A']
    rows=[];margins=[]
    for ri,r in enumerate(info):
        n=r['case']
        if not np.isfinite(y[ri,0]):continue
        z=np.load(R/(n+'_late.npy'))
        level=windows(np.trapezoid(z,axis=0)/3)
        order=np.argsort(level)
        j=order[0]
        k=order[err(order,j)>=30][0]
        margins.append(dict(case=n,best=j,other=k,separation=err(j,k),margin=level[k]-level[j],relative=np.expm1(level[k]-level[j])))
    table(dest/'margins.csv',margins)
    for key in ['curvature','distance']:
        z=[]
        for ri,r in enumerate(info):
            with np.load(R/(r['case']+'_shape.npz')) as f:
                z.append(history(f[key]))
        z=np.stack(z)
        np.testing.assert_allclose(z[:,-1],geom[:,:,2 if key=='curvature' else 0],rtol=1.e-11)
        def score(X):
            loss=losses(predict(X,near,y,fam,sector,ref),y)
            return np.nanmean(familymeans(loss,fam,~ref)[1],axis=0)
        h=hist_features(np.diff(z,axis=1))
        for base,name in [(geom,'A'),(c,'C')]:
            for head,f in [('snapshot',base),('sum+TV',join(base,*h[:2])),('ordered',join(base,*h))]:
                rows.append(dict(history=key,base=name,condition=head,**bymetric(score(f))))
            rand=np.stack([score(join(base,*hist_features(shuffle(z,fam,k,'increments')))) for k in range(49)])
            rows.append(dict(history=key,base=name,condition='shuffled',**bymetric(rand.mean(0))))
    table(dest/'exploratory.csv',rows)
if __name__=='__main__':
    import sys
    if '--derive' in sys.argv:derive()
    else:analyze(Path(sys.argv[1]))
