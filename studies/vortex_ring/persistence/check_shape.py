"""Recheck sampled curves and the exploratory monotone-decline diagnostic."""
from pathlib import Path
from forecast import *
from shape import shape_rms
def audit(dest):
    curves=read(R/'curves.csv');info=read(R/'shape.csv')
    assert len(info)==24
    refs={}
    for r in info:
        n=r['case'];time=r['snapshot']
        def arr(component):
            return np.asarray([[float(z[k]) for k in 'xyz'] for z in curves if z['case']==n and z['snapshot']==time and z['component']==component])
        x=arr('ring');l=arr('line');tr=next(u for u in read(R/(n+'_trace.csv')) if u['t']==r['t'])
        assert len(x)>10 and len(l)>10 and int(tr['agree'])==1
        y=np.vstack([x,x[0]])
        step=np.linalg.norm(np.diff(y,axis=0),axis=1)
        c=np.average(.5*(y[1:]+y[:-1]),axis=0,weights=step)
        normal=np.cross(y[:-1]-c,y[1:]-c).sum(0)/2
        normal/=np.linalg.norm(normal)
        samples=np.array([np.interp(np.arange(256)/256*sum(step),np.r_[0,np.cumsum(step)],u) for u in y.T]).T
        samples-=samples.mean(0)
        samples/=np.mean(np.sum(samples**2,axis=1))**.5
        if time=='pre':refs[n]=c,normal,step.sum(),samples
        c0,a0,length,start=refs[n]
        assert np.isclose(step.sum(),float(tr['length']))
        assert np.isclose(np.linalg.norm(x[:,None]-l,axis=2).min(),float(tr['gap']))
        for k,v in dict(fraction_before=step.sum()/length,center_displacement=np.linalg.norm(c-c0),acute_axis_deg=np.degrees(np.arccos(np.clip(abs(normal@a0),0,1))),aligned_relative_rms=shape_rms(start,samples)).items():
            assert abs(float(r[k])-v)<.00001,(n,k,r[k],v)
    print('Verified',len(info),'native shape reconstructions and',len(curves),'vertices')
    samples=read(dest/'archive_features.csv')
    inputs=read(R/'features.csv')
    for x in inputs:
        x.update(verified=next(r['verified'] for r in read(dest/'at180.csv') if r['case']==x['case']))
    output=[]
    for cohort,ds in [('archive',samples)]+[(m,[x for x in inputs if x['mesh']==m]) for m in 'cf']:
        for x in ds:
            n=x['case']
            hist=[float(z['logJ']) for z in read((T if cohort=='archive' else R)/(n+'_obs.csv')) if 88<=int(z['t'])<=104]
            assert len(hist)==5
            mono=int(all(v<=0 for v in np.diff(hist)) and hist[-1]<hist[0])
            assert mono==int(float(x['excess_logJ'])<1e-10 and float(x['net_logJ'])<0)
            output.append(dict(cohort=cohort,case=n,verified=x['verified'],decline=mono,excess=float(x['excess_logJ']),**{f'logJ{88+4*i}':v for i,v in enumerate(hist)}))
    write(dest/'posthoc.csv',output)
if __name__=='__main__':
    import sys
    audit(Path(sys.argv[1]) if len(sys.argv)>1 else S)
