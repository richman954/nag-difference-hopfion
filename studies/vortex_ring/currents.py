"""Signed transport, with and without motion. Ascertain before reading late records."""
from trials import *
def longest(t,good):
 changes=np.diff(np.r_[0,np.asarray(good,dtype=int),0])
 start=np.flatnonzero(changes==1);stop=np.flatnonzero(changes==-1)-1
 if len(start)==0:return '','',0.
 j=np.argmax(stop-start);i,k=start[j],stop[j]
 return t[i],t[k],round(float(t[k]-t[i]),3)
def net(z,mode,s,r):
 a=z[mode][:,s] if mode=='dense' else z[mode][:,s,r-2]
 return (a[:,0]-a[:,1])/a[:,2]
def screen(b,cases):
 ref=get(b+'U','flow');t=ref['t'];assert t[-1]==60
 rows=[];paths=[]
 for k in cases:
    c=b+k;z=get(c,'flow')
    assert np.array_equal(t,z['t'])
    m=metadata(c);ids=(np.arange(30)+m['arcs']['N'])%240
    resp=100*np.expm1((z['J'][:,ids]-ref['J'][:,ids]).mean(1))
    for site,s in enumerate('ONAW'):
        i=site if site<3 else 4
        for r in (2,3,4):
            for mode in (['moving','common','dense'] if r==3 else ['moving','common']):
                a=net(z,mode,i,r);u=net(ref,mode,i,r);d=a-u
                if not np.isfinite(a).all():continue
                assert abs(d[0])<1.e-10
                left,right,length=longest(t,(a>0)&(d>0))
                before=(t>=52)&(t<=55)
                row=dict(code=c,site=s,mode=mode,radius=r,start=left,stop=right,duration=length,
                    positive_episode=int(length>=2.),signed=np.trapezoid(a,t),unforced=np.trapezoid(u,t),
                    signed_change=np.trapezoid(d,t),gross=np.trapezoid(np.abs(a),t),
                    positive_change=np.trapezoid(d.clip(0),t),negative_change=np.trapezoid((-d).clip(0),t),
                    mean_52_55=np.trapezoid(a[before],t[before])/3,min_52_55=min(a[before]),
                    min_increment_52_55=min(d[before]),above_20ppm=longest(t,(a>2e-5)&(d>2e-5))[2])
                rows.append(row)
                if s=='N' and mode!='dense' and r==3:
                    for j,ts in enumerate(t):
                        paths.append(dict(code=c,mode=mode,t=ts,signed=a[j],control=u[j],change=d[j],J_change=resp[j]))
                    print(c,mode,'first, last, duration',left,right,length,'signed/extra',round(row['signed'],6),round(row['signed_change'],6),'min52_55',round(row['min_52_55'],6))
 return rows,paths
if __name__=='__main__':
 sets=[('B66','UT'),('G63','UTA'),('G59','UTA')]
 rows=[];paths=[]
 for b,full in sets:
    cases=[i for i in full if (raw/(b+i+'_flow.npz')).exists()]
    if not sys.argv[1:]:assert len(cases)==len(full)
    if cases:
        r,p=screen(b,cases);rows.extend(r);paths.extend(p)
 write(out/'delivery.csv',rows);write(out/'current_series.csv',paths)
