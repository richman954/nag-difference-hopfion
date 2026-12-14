from trials import *
import spatialcheck as sc
def predict(hist):
 assert hist.shape==(11,240)
 q=sc.forecast(hist);k=q['O']
 levels,fit=sc.profiles(hist);sl=fit[0]
 cand=sc.dist(k)>=30;decl=cand&(sl<0);cur=levels[-1]
 def take(v,ok):return int(np.argmin(np.where(ok,v,np.inf)))
 steep=take(sl,cand)
 projected=cur+6*sl
 worst=np.maximum(projected-levels[-3:].mean(0),projected-projected[k])
 return dict(neighbor=q['N'],positive=(k+30)%240,negative=(k-30)%240,steepest=steep,
             weakest=take(cur,decl) if decl.any() else steep,projected=take(worst,decl) if decl.any() else steep)
def freeze(c):
 z=get(c,'early')
 x=z['xyz'][38:49];y=z['J'][38:49]
 hist=tracking.sample(np.log(y),tracking.track(x,10))
 orig=sc.forecast(hist)['O']
 estimates=predict(hist)
 far=estimates['weakest']
 candidates=[j for j in range(240) if sc.dist(far)[j]>=60 and sc.dist(orig)[j]>=60]
 # Geometric separation from the open line and walls matters for clearance.
 ring=x[-1]; mids=(ring[(np.arange(240)+14)%240]+ring[(np.arange(240)+15)%240])/2
 vec=mids-ring.mean(0);centers=mids+7.8*vec/np.linalg.norm(vec,axis=1)[:,None]
 safe=[j for j in candidates if np.linalg.norm(centers[j,:2])>=9 and np.min(np.r_[centers[j]-eg.origin,eg.origin+[80,75,90]-centers[j]])>4]
 away=max(safe or candidates,key=lambda j:min(sc.dist(far)[j],sc.dist(orig)[j]))
 return dict(code=c,original=orig,**estimates,away=away,hist=hist)
if __name__=='__main__':
 for c in sys.argv[1:]:
    r=freeze(c);r.pop('hist');print(r)
def evaluate(c):
    f=freeze(c);hist=f.pop('hist')
    z=get(c,'early')
    logs=sc.from_arrays(z['xyz'][38:61],z['J'][38:61])
    np.testing.assert_array_equal(logs[:11],hist)
    actual,_=sc.analyze(logs)
    a,fit=sc.profiles(logs[:11]);s=fit[0];disjoint=sc.dist(f['original'])>=30
    available=disjoint&(s<0)
    ranks=np.argsort(np.argsort(np.where(available,a[-1],np.inf),kind='stable'),kind='stable')+1
    out1=[];details=[]
    for j in range(240):
        details.append(dict(code=c,start=j,logJ=a[-1,j],slope=s[j],disjoint=int(disjoint[j]),eligible=int(available[j]),rank=ranks[j] if available[j] else ''))
    for result in actual:
        k=result['first_start'];m=result['threshold_pct']
        row=dict(**f,eligible=int(available.sum()),fallback=int(not available.any()),threshold=m,first=result['onset'],observed=k)
        for key in ['weakest','neighbor','positive','negative','steepest','projected']:
            row[key+'_overlap']=int(sc.overlaps(f[key])[k]) if k is not None else ''
            row[key+'_hit']=int(row[key+'_overlap']>=15) if k is not None else ''
        # Rebuild the set of all candidate starts compatible with earliest confirmation.
        a1,s1=sc.profiles(logs);x=a1[11:];ref=a1[8:11].mean(0)
        loss=-100*np.expm1(x-ref);contrast=-100*np.expm1(x-x[:,f['original'],None])
        ok=(s1[1:]<0)&disjoint&(np.minimum(loss,contrast)>m+1.e-11)
        i,seq,mask=sc.earliest_chain(ok,x);assert seq[0]==k
        row.update(starts=int(mask.sum()),viable_hits=int(np.sum(mask&(sc.overlaps(f['weakest'])>=15))))
        out1.append(row)
    return out1,details
def run():
    sc.tests();rows=[];maps=[]
    for c in fresh:
        x,y=evaluate(c);rows+=x;maps+=y
        r=x[1];print(c,'original / forecast / observed / overlap',*[r[k] for k in ('original','weakest','observed','weakest_overlap','first','eligible')])
    for m in sc.THRESHOLDS:
        a=[v for v in rows if v['threshold']==m and v['first'] is not None]
        print(m,len(a),'qualifying', {k:sum(v[k+'_hit'] for v in a) for k in ('weakest','neighbor','positive','negative','steepest','projected')})
    write(out/'locations.csv',rows);write(out/'risk_map.csv',maps)
if __name__=='__main__' and len(sys.argv)==1:run()
