"""Read an unforced snapshot. No predictions or intervention outcomes are used here."""
from base import *
from features import measure
from scipy.spatial import cKDTree
def sample(r,fine):
    n=r['case']+('r' if fine else '')
    h=.625 if fine else H;d=W/n
    target=R/(n+'_obs.csv')
    if target.exists():return
    rows=[];profiles={}
    for t in range(76,121,4):
        source=d/f'at{t}.bin'
        try:
            v,q=measure(source,h)
        except (ValueError,AssertionError) as e:
            print('stopped',n,t,str(e),flush=True)
            break
        x,line=q[:240],q[240:]
        dist,k=cKDTree(line).query(x);j=dist.argmin()
        a=(v['start']+np.arange(30))%240
        profiles['r'+str(t)]=np.column_stack([x[a]-x[a].mean(0),line[k[a]]-x[a]])
        mid=x[j].copy();mid[1:]=.5*(mid[1:]+line[k[j],1:])
        row=dict(case=n,family=r['family'],theta=r['theta'],axial0=r['axial'],mesh='fine' if fine else 'primary',t=t,source=sha(source),**v)
        for i,axis in enumerate('xyz'):
            row[axis]=mid[i];row['recv_'+axis]=x[j,i]
        for lead in LEADS:
            ctr=mid+[lead,0.,0.]
            row['clear'+str(int(lead))]=np.linalg.norm(q-ctr,axis=1).min()-7.5
        rows.append(row)
    assert rows
    np.savez_compressed(R/(n+'_profiles.npz'),**profiles)
    write(target,rows)
    print(n,len(rows),round(min(r['point_gap'] for r in rows),4),flush=True)
if __name__=='__main__':
    import time
    for fine,panel in [(False,design()),(True,design()[:2])]:
        for r in panel:
            name=r['case']+('r' if fine else '')
            while not (R/(name+'_outcome.csv')).exists():time.sleep(.5)
            sample(r,fine)
