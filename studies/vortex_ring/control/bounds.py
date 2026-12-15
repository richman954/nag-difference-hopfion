"""Worst-case comparison across all assignments of the ambiguous held-out interventions."""
from summarize import read,write,S,R,sys,Path,LABELS,FAMILY,mean
import itertools
def bounds(out):
    frozen={r['key']:r for r in read(R/'test_forecasts.csv')}
    rows=[r for r in read(out/'cases.csv') if r['stage']=='test']
    assert len(rows)==36
    groups={r['case'] for r in rows}
    assert all(sum(z['case']==k for z in rows)==9 for k in groups)
    def err(r,m,y):
        f=frozen[r['key']]
        return sum((float(f[m+'_'+k])-int(y==k))**2 for k in LABELS)
    def gain(z,m,h,y):return err(z,m,y)-err(z,h,y)
    u=[r for r in rows if r['effect']=='unresolved']
    b=[]
    for a,h in [('B','both'),('B','field'),('time_B','time_both'),('clock','B'),('clock','both'),('field','signed'),('field','variation')]:
        d=[[gain(r,a,h,y) for y in (LABELS if r['effect']=='unresolved' else [r['effect']])] for r in rows]
        lo=mean(min(x) for x in d);hi=mean(max(x) for x in d)
        if len(u)<9:
            search=[mean(gain(r,a,h,r['effect'] if r['effect'] in LABELS else guess[u.index(r)]) for r in rows) for guess in itertools.product(LABELS,repeat=len(u))]
            assert abs(min(search)-lo)+abs(max(search)-hi)<1.e-12
        b.append(dict(reference=a,new_model=h,unresolved=len(u),assignments=3**len(u),min_gain=lo,max_gain=hi))
    write(out/'bounds.csv',b)
if __name__=='__main__':bounds(Path(sys.argv[1]) if len(sys.argv)>1 else S)
