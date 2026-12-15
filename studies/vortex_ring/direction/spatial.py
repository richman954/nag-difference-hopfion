"""Spatial repeatability across meshes. Each registered arm keeps the same 240 geometric labels."""
from functools import lru_cache
from forecast import *
from tracked import _data,_flags,_differences,track,sample,THRESHOLDS
from resolution import U
@lru_cache(None)
def get(n):
    folder=U if n[-1] in 'tx' else R
    src=folder/(n+'_ring.npz')
    xyz,gap,logs=_data(src)
    raw=read(folder/(n+'_obs.csv'))
    start=int(raw[0]['start'])
    arclabel=(np.arange(240)-start)%240<30
    mapped=track(xyz,0)
    hist=sample(logs,mapped)
    for i,r in enumerate(raw):
        ids=(np.arange(30)+int(r['start']))%240
        np.testing.assert_allclose(logs[i,ids].mean(axis=0),[float(r[k]) for k in ('logJ','logsv','logA')],rtol=1e-9)
    return hist,arclabel,xyz[0],raw[-1]
def flags(key,e,width):
    logs,arc,*_=get(key)
    av=np.mean([np.roll(logs,i,axis=1) for i in range(-(width//2),width//2+1)],axis=0)
    return _flags(_differences(av),e)
def cover(mask,other,distance=1):
    near=np.logical_or.reduce([np.roll(other,j) for j in range(-distance,distance+1)])
    return int(np.sum(mask&near))
def ratio(u,v):return u/v if v else ''
def spatial(dest,extra=True):
    entries=read(R/'features.csv')
    keys=[r['case'][:-1] for r in entries if r['mesh']=='c']
    data=[];summaries=[];maps=[];under=[]
    for a in entries:
        n=a['case'];h,arc,x,v=get(n)
        dif=_differences(h);q=_flags(dif,.005)
        for i in range(240):
            maps.append(dict(case=n,initial_label=i,near=int(arc[i]),**{k:d[i] for k,d in dif.items()},**{k:int(d[i]) for k,d in q.items()}))
        rec=next(i for i in read(R/'tracked.csv') if i['case']==n and float(i['threshold'])==.005)
        for k in q:
            assert int(rec['n_all_'+k])==sum(q[k]) and int(rec['n_'+k])==sum(q[k]&arc)
    for a,b in (['cf','ct','tf','fx','cx'] if extra else ['cf']):
        pairs=keys if a+b=='cf' else keys[:2]
        for w in [1,5,15]:
            for e in (THRESHOLDS if w==1 else [.005]):
                for key in pairs:
                    n,m=key+a,key+b
                    hx,ix,px,rx=get(n);hy,iy,py,ry=get(m)
                    dist=np.linalg.norm(px-py,axis=1)
                    for k in ('dip','restored','hidden'):
                        x=flags(n,e,w)[k];y=flags(m,e,w)[k]
                        data.append(dict(pair=a+b,left=n,right=m,threshold=e,width=w,event=k,sites=240,left_count=int(x.sum()),right_count=int(y.sum()),
                            left_near=int(sum(x&ix)),right_near=int(sum(y&iy)),common=int(sum(x&y)),union=int(sum(x|y)),
                            left_within1=cover(x,y),right_within1=cover(y,x),max_xyz=dist.max(),uniform_shift_overlap=x.sum()*y.sum()/240))
                for k in ('dip','restored','hidden'):
                    rows=[r for r in data if r['pair']==a+b and r['threshold']==e and r['width']==w and r['event']==k]
                    vals={name:sum(x[name] for x in rows) for name in 'sites left_count right_count left_near right_near common union left_within1 right_within1 uniform_shift_overlap'.split()}
                    summaries.append(dict(pair=a+b,threshold=e,width=w,event=k,**vals,jaccard=ratio(vals['common'],vals['union']),max_xyz=max(x['max_xyz'] for x in rows)))
    for m in ('c','f'):
        z=[r for r in entries if r['mesh']==m]
        j,a=[np.array([float(r[k]) for r in z]) for k in ('logJ','logA')]
        under.append(dict(mesh=m,n=len(z),corr=np.corrcoef(a,j)[0,1],sd_logJ=j.std(),sd_logA=a.std(),
                 sd_log_s1=((j+a)/2).std(),sd_log_s2=((j-a)/2).std(),monotone=sum(abs(float(v['netA']))>float(v['tvA'])-1e-10 for v in z)))
    rank=[]
    for k in keys[::2]:
        def lookup(m,s):return float(get(k[:2]+s+k[-1]+m)[3]['logA'])
        p,q,u,v=[lookup(m,s) for m,s in [('c','p'),('c','m'),('f','p'),('f','m')]]
        rank.append(dict(family=k[:2],delta_c=p-q,delta_f=u-v,grid_plus=u-p,grid_minus=v-q,
            ordering_stable=int((p-q)*(u-v)>0),both_grid_changes_larger=int(min(abs(u-p),abs(v-q))>max(abs(p-q),abs(u-v)))))
    for key,data1 in [('overlap_by_arm',data),('overlap',summaries),('directional_sites',maps),('collinearity',under),('contrast',rank)]:
        write(dest/(key+'.csv'),data1)
    if not extra:return
    checks=[]
    for m in 'ctfx':
        n,o=keys[0]+m,keys[1]+m
        q,v=get(n)[3],get(o)[3]
        z=match(q,v)
        if m in 'tx':
            infos=read(U/(m+'_info.csv'))
            assert all(int(i['eligible'])==1 and abs(float(i['work'])-.4)<.0002 for i in infos)
        checks.append(dict(grid=m,h=dict(c=5/7,t=5/7,f=.625,x=5/9)[m],dt=.2 if m=='c' else .1,
            plus_A=np.exp(float(q['logA'])),minus_A=np.exp(float(v['logA'])),delta=float(q['logA'])-float(v['logA']),passed=int(z['worst']<=1),**z))
    write(dest/'refinement.csv',checks)
if __name__=='__main__':spatial(Path(sys.argv[1]) if len(sys.argv)>1 else S)
