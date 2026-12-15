"""Summaries using only extracted measurements. All arms kept, including failed delivery."""
from engine import *
import json
PANEL=['B'+str(grid)+str(theta) for grid in (10,11,12) for theta in (63,59)]
ARMS='UWSA'
WINDOWS=[(48,60),(48,68),(48,80),(60,80),(68,80),(76,80)]
def longest(t,x):
    z=np.diff(np.r_[0,np.asarray(x,int),0])
    start=np.flatnonzero(z==1);stop=np.flatnonzero(z==-1)-1
    if not len(start):return '','',0.
    i=np.argmax(stop-start)
    return t[start[i]],t[stop[i]],round(float(t[stop[i]]-t[start[i]]),2)
def mean_over(y,m):
    return y[:,m].mean(axis=1)
def net(d,frame):
    u=d[frame]
    assert np.allclose(u[...,1]-u[...,0],u[...,3]+u[...,4],atol=1e-9)
    assert np.isfinite(u).all() and (u[...,2]>0).all()
    return (u[...,0]-u[...,1])/u[...,2]
def trace(d,m):
    j=d['tracked']
    ref=j[46:49].mean(axis=0)
    signed=ref-j
    D=np.maximum(signed,0.)
    ids=np.arange(240)
    f=[(ids-k)%240<30 for k in m['sites']]
    pair=f[0]|f[1]
    assert pair.sum()==60 and not (f[2]&pair).any()
    parts=dict(whole=ids>=0,primary=f[0],secondary=f[1],away=f[2],both=pair,other=~pair)
    return D,signed,parts

def area(y,lo,hi):return np.trapezoid(y[lo:hi+1],axis=0)

def summarize(base,folder,partial=False):
    summary=[];flow=[];history=[];transport=[];comp=[]
    cases={};info={}
    for k in ARMS:
        c=base+k
        if partial and not (folder/(c+'.npz')).exists():continue
        with np.load(folder/(c+'.npz'),allow_pickle=False) as f:
            cases[k]={key:f[key] for key in f.files}
        info[k]=json.loads((folder/(c+'.json')).read_text())
    if not cases:return summary,flow,history,transport,comp
    u=cases['U']
    ud,_,parts=trace(u,info['U'])
    for k,d in cases.items():
        m=info[k];code=m['code']
        assert m['state48']==info['U']['state48']
        assert m['sites']==info['U']['sites']
        assert m['J'][0]<m['J'][1]<m['J'][2] and max(m['slope'][:2])<0
        for name in ('xyz','J','gap','tracked'):
            np.testing.assert_array_equal(d[name][:49],u[name][:49])
        actual=sum(v['added'] for v in m['events'])
        assert abs(actual-m['added'])<1e-10 and abs(actual-(0 if k=='U' else 1.26936))<1e-6
        assert len(m['events'])=={'U':0,'W':9,'S':18,'A':9}[k]
        if k=='S':
            assert abs(sum(r['added'] for r in m['events'] if r['site']=='W')-.63468)<1e-6
        assert all(v['margin']>4. and v['density_error']<3e-7 for v in m['events'])
        row=dict(code=code,angle=m['angle'],arm=k,h=m['h'],dt=(1/15 if base[1:3]=='12' else .1),added=actual,
                 min_gap=d['gap'].min(),min_J=d['J'][48:].min(),site_W=m['sites'][0],site_N=m['sites'][1],site_A=m['sites'][2],
                 min_clearance=min((v['margin'] for v in m['events']),default=''))
        check=d['checks'];np.testing.assert_array_equal(check[:,0],[0,48,60,70,80])
        row['peak_mass_drift_pct']=np.max(abs(check[:,1]/check[0,1]-1))*100
        row['peak_energy_drift']=np.max(abs(check[2:,2]-check[1,2]-actual))
        row['paired_error']=np.max(abs(check[2:,2]-u['checks'][2:,2]-actual))
        row['paired_error_pct']=row['paired_error']*100/actual if actual>0 else ''
        D,signed,masks=trace(d,m)
        assert all(np.array_equal(masks[q],parts[q]) for q in parts)
        H={'t':np.arange(81)}
        for region,mask in parts.items():
            y=mean_over(D,mask)
            H[region]=y; H[region+'_net']=mean_over(D-ud,mask)
            H[region+'_J_pct']=100*np.expm1(mean_over(d['tracked']-u['tracked'],mask))
            for lo,hi in WINDOWS:
                row[f'{region}_{lo}_{hi}']=area(y,lo,hi)
                row[f'{region}_net_{lo}_{hi}']=area(H[region+'_net'],lo,hi)
        for lo,hi in WINDOWS:
            assert abs(row[f'whole_{lo}_{hi}']-.25*row[f'both_{lo}_{hi}']-.75*row[f'other_{lo}_{hi}'])<1e-12
        for r,v in [('signed',signed),('absolute',abs(signed)),('loss',D),('gain',(-signed).clip(0))]:
            row[r+'_60_80']=area(v.mean(1),60,80)
        assert abs(row['loss_60_80']-.5*(row['absolute_60_80']+row['signed_60_80']))<1e-12
        H['rms_logJ_response']=np.sqrt(np.mean((d['tracked']-u['tracked'])**2,axis=1))
        row['tail_rms']=np.mean(H['rms_logJ_response'][76:81])
        row['last_rms']=H['rms_logJ_response'][-1]
        row['peak_rms']=max(H['rms_logJ_response'][48:])
        row['last_pct_of_peak']=100*row['last_rms']/row['peak_rms'] if k!='U' else ''
        row['whole_net_at80']=H['whole_net'][-1]
        history.extend(dict(code=code,**{key:v[i] for key,v in H.items()}) for i in range(46,81))
        summary.append(row)
        t=d['ft'];np.testing.assert_array_equal(t,np.arange(240,301)/5)
        for frame in ('moving','common'):
            y=net(d,frame);ref=net(u,frame);diff=y-ref
            np.testing.assert_allclose(diff[0],0,atol=1e-10)
            for i,target in enumerate('WNA'):
                a=y[:,i];v=diff[:,i]
                l,r,duration=longest(t,(a>0)&(v>0))
                flow.append(dict(code=code,site=target,frame=frame,start=l,end=r,duration=duration,
                     sustained=int(duration>=2),actual=np.trapezoid(a,t),extra=np.trapezoid(v,t),
                     extra_unsigned=np.trapezoid(abs(v),t),positive=np.trapezoid(a.clip(0),t),
                     duration_excess=longest(t,v>2e-5)[2],duration_strict=longest(t,(a>2e-5)&(v>2e-5))[2]))
                for j,tt in enumerate(t):
                    transport.append(dict(code=code,site=target,frame=frame,t=tt,actual=a[j],extra=v[j],
                        J_change_pct=100*np.expm1(d['dense'][j,i]-u['dense'][j,i])))
        # Common qualifying interval at BOTH adjacent sites and in BOTH frames.
        active=np.ones((len(t),2),bool)
        for frame in ('moving','common'):
            y=net(d,frame)[:,:2];active&=(y>0)&(y>net(u,frame)[:,:2])
        row['sustained_W']=longest(t,active[:,0])[2]
        row['sustained_N']=longest(t,active[:,1])[2]
        row['joint_sustained']=longest(t,active.all(1))[2]
    if 'S' in cases:
        s=next(r for r in summary if r['arm']=='S')
        for r in summary:
            if r['arm']=='S':continue
            c=dict(block=base,reference=r['arm'])
            for lo,hi in WINDOWS:
                for region in parts:
                    key=f'{region}_{lo}_{hi}'
                    c[key]=s[key]-r[key]
                    if region=='whole':c[f'pct_{lo}_{hi}']=100*c[key]/r[key] if r[key]>0 else ''
            for key in ['whole_net_at80','signed_60_80','absolute_60_80']:c[key]=s[key]-r[key]
            comp.append(c)
    return summary,flow,history,transport,comp

def main(folder,partial=False):
    data=[summarize(base,folder,partial) for base in PANEL]
    for name,cols in zip(('results','delivery','geometry','currents','split_minus'),zip(*data)):
        rows=sum(cols,[])
        if not rows:continue
        write(folder/(name+'.csv'),rows)
        if name=='results':
            for v in rows:
                print(v['code'],*[round(v[k],6) for k in ('whole_60_80','whole_net_60_80','both_net_60_80','other_net_60_80','whole_net_76_80','sustained_W','sustained_N','joint_sustained')])
if __name__=='__main__':main(P/'data','--partial' in sys.argv)
