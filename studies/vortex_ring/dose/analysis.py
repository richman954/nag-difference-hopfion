"""Measure transport, split the total contrast into two increments, and test settling."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from engine import write
import tracking,motion_audit
from scores import rms,positive,plateau,densest,accum,cost,ratio,compare
data=Path(__file__).resolve().parent/'data'
ARMS='UDSHW'
BLOCKS=motion_audit.BLOCKS
armsites={'D':'W','S':'WN','H':'WH','W':'W','U':''}
names=('placement','actual','transport','motion','curves','windows','pairs','balance','settling','sensitivity','residual')
def longest(mask):
    edges=np.diff(np.r_[False,mask,False].astype(int))
    run=np.flatnonzero(edges==-1)-np.flatnonzero(edges==1)
    return max(0,run.max(initial=0)-1)/5

def signed(y):
    assert y.shape==(61,3,8) and np.isfinite(y).all() and (y[:,:,2]>0).all()
    np.testing.assert_allclose(y[:,:,1]-y[:,:,0],y[:,:,3]+y[:,:,4],atol=1e-10)
    return (y[:,:,0]-y[:,:,1])/y[:,:,2]

def delivery(b,k,run,ctrl):
    # W and S reuse their original third distant site. Ignore it completely.
    positions='WN' if k in 'WS' else 'WNH'
    tests=[];rows=[]
    for site in armsites[k]:
        i=positions.index(site)
        row=dict(block=b,arm=k,site=site)
        masks=[]
        for frame in ('common','moving'):
            x=signed(run[frame])[:,i];u=signed(ctrl[frame])[:,i]
            assert abs(x[0]-u[0])<1.e-10
            delta=x-u
            f=np.minimum(x,delta)
            row[frame+'_units']=longest(f>0)
            row[frame+'_net']=np.trapezoid(x,dx=.2)
            row[frame+'_extra']=np.trapezoid(delta,dx=.2)
            masks.append(f)
        joint=np.min(masks,axis=0)
        tests.append(joint)
        row['both_units']=longest(joint>0)
        row['strict_units']=longest(joint>2e-5)
        rows.append(row)
    if not tests:return [],dict(simultaneous='',strict='')
    j=np.min(tests,axis=0)
    return rows,dict(simultaneous=longest(j>0),strict=longest(j>2e-5))

def assign(b,x,m):
    w,n,h=m['sites']
    assert (n-w)%240==(w-h)%240==30
    assert m['J'][2]>m['J'][1]>m['J'][0] and m['slope'][2]>m['slope'][1]
    p=x['xyz'][48];ids=(np.arange(240)[:,None]+np.arange(30))%240
    y=x['tracked'][38:49,ids].mean(2)
    slope=np.arange(-5,6)@y/110
    order=np.argsort(y[-1])
    assert w==next(i for i in order if slope[i]<0)
    assert n==next(i for i in order if slope[i]<0 and 30<=(i-w)%240<=210)
    np.testing.assert_allclose(np.exp(y[-1,[w,n,h]]),m['J'],rtol=1e-12)
    np.testing.assert_allclose(slope[[w,n,h]],m['slope'],rtol=1e-12)
    mid=p[ids[[w,n,h],14:16]].mean(1)
    chord=np.linalg.norm(mid[1:]-mid[0],axis=1)
    center=np.array(m['centers'])
    sources=np.linalg.norm(center[1:]-center[0],axis=1)
    spline=CubicSpline(np.arange(241),p[np.arange(241)%240],bc_type='periodic')
    arc=[np.linalg.norm(np.diff(spline(np.linspace(w+14.5,w+14.5+s,481)),axis=0),axis=1).sum() for s in (30,-30)]
    masks={k:(np.arange(240)-l)%240<30 for k,l in zip('WNH',[w,n,h])}
    masks['rest']=~np.logical_or.reduce(list(masks.values()))
    assert masks['rest'].sum()==150 and abs(chord[1]/chord[0]-1)<.01
    z=dict(block=b,angle=-int(b[3:]),h=5/int(b[1:3]),W=w,N=n,H=h)
    for i,k in enumerate('WNH'):
        z['J_'+k]=m['J'][i];z['slope_'+k]=m['slope'][i]
    z.update(health_pct=100*(m['J'][2]/m['J'][1]-1),slower_pct=100*(1-m['slope'][2]/m['slope'][1]))
    for k,r in [('arc',arc),('chord',chord),('sources',sources)]:
        z[k+'_N'],z[k+'_H']=r;z[k+'_pct']=100*(r[1]/r[0]-1)
    return masks,z

def load(b,k):
    c=b+k
    f=json.loads((data/(c+'.json')).read_text())
    with np.load(data/(c+'.npz')) as a:d=dict(a)
    assert f['code']==c and d['tracked'].shape==(81,240)
    assert np.array_equal(d['ft'],np.arange(240,301)/5)
    q=d['tracked']
    checks=d['checks']
    if b.startswith('B12'):
        with np.load(data/('late_'+c+'.npz')) as e:
            assert np.array_equal(e['t'],np.arange(81,101))
            # Preserve original labels across 80. Naively restarting the index at 80 would
            # silently change label identities, so continue the entire map from 48.
            xyz=np.vstack([d['xyz'][48:],e['xyz']])
            v=np.vstack([d['J'][48:],e['J']])
            full=tracking.sample(np.log(v),tracking.track(xyz,0))
            np.testing.assert_allclose(full[:33],q[48:],atol=1e-12)
            q=np.vstack([q,full[33:]])
            checks=np.vstack([checks,e['checks']])
            d['allgaps']=np.r_[d['gap'],e['gap']]
    else:d['allgaps']=d['gap']
    assert (d['allgaps']>0).all() and np.isfinite(q).all()
    return d,f,q,checks

def panel(b,out):
    fine=b.startswith('B12')
    intervals=[(60,80)]+([(80,100),(60,100),(97,100)] if fine else [])
    records,meta,arr,check={}, {}, {}, {}
    for k in ARMS:
        records[k],meta[k],arr[k],check[k]=load(b,k)
    masks,placement=assign(b,records['U'],meta['U'])
    out['placement'].append(placement)
    out['motion'].extend(motion_audit.audit(b,records))
    loss={};gate={}
    for k in ARMS:
        d=records[k];f=meta[k];q=arr[k];checks=check[k]
        assert f['state48']==meta['U']['state48']
        ix=2 if k in 'SW' else 3
        assert f['sites'][:ix]==meta['U']['sites'][:ix]
        for field in ('J','xyz','gap','tracked','vel'):
            keep=47 if field=='vel' else 49
            np.testing.assert_array_equal(d[field][:keep],records['U'][field][:keep])
        assert all(t['margin']>4 and t['density_error']<3.e-7 for t in f['events'])
        np.testing.assert_array_equal(checks[:,0],[0,48,*range(60,len(q),10)])
        change=checks[2:,2]-checks[1,2]-f['added']
        diff=checks[2:,2]-check['U'][2:,2]-f['added']
        items,summary=delivery(b,k,d,records['U'])
        out['transport'].extend(items)
        out['actual'].append(dict(block=b,arm=k,added=f['added'],
            weak=sum(x['added'] for x in f['events'] if x['site']=='W'),
            min_clearance=min((v['margin'] for v in f['events']),default=''),
            max_drift=max(abs(change)),paired=max(abs(diff)),paired_pct=ratio(max(abs(diff)),f['added']),
            mass_pct=100*max(abs(checks[:,1]/checks[0,1]-1)),min_gap=d['allgaps'][48:].min(),**summary))
        y=loss[k]=cost(q)
        response=q-arr['U']
        size=rms(response)
        peak=max(size[48:81])
        if k!='U' and fine:
            gate[k]=plateau(response)
            out['settling'].append(dict(block=b,arm=k,**gate[k]))
            local=sum(np.roll(response,-i,axis=1) for i in range(30))/30.
            common=np.broadcast_to(response.mean(1,keepdims=True),response.shape)
            for kind,test in [('arc',local),('mean',common)]:
                out['sensitivity'].append(dict(block=b,arm=k,mode=kind,**plateau(test)))
        for i in range(48,len(q)):
            out['curves'].append(dict(block=b,arm=k,t=i,deficit=y[i].mean(),
                excess=y[i].mean()-loss['U'][i].mean(),rms=size[i],gap=d['allgaps'][i],
                **{'loss_'+a:y[i,m].sum()/240 for a,m in masks.items()}))
        for l,r in intervals:
            w=accum(y,l,r)
            extra=accum(positive(y-loss['U']),l,r)
            avoided=accum(positive(loss['U']-y),l,r)
            z=q[46:49].mean(0)-q
            row=dict(block=b,arm=k,start=l,stop=r,loss=w.mean(),peak=peak,
                signed=accum(z,l,r).mean(),absolute=accum(abs(z),l,r).mean(),
                added_loss=extra.mean(),avoided_loss=avoided.mean())
            for region,mask in masks.items():
                row['added_'+region]=extra[mask].sum()/240
                row['avoided_'+region]=avoided[mask].sum()/240
            for prefix,prof in (('total',w),('extra',extra)):
                row.update({prefix+'_'+key:value for key,value in densest(prof).items()})
            out['windows'].append(row)
    for l,r in intervals:
        a={k:accum(v,l,r).mean() for k,v in loss.items()}
        for pair in motion_audit.PAIRS:
            k,j=pair
            item=compare(loss[k],loss[j],l,r,masks)
            out['pairs'].append(dict(block=b,pair=pair,start=l,stop=r,**item))
        save=a['W']-a['D']
        add=a['S']-a['D']
        reduction=a['W']-a['S']
        assert abs(save-add-reduction)<1e-12
        out['balance'].append(dict(block=b,start=l,stop=r,**a,
            saved_half_only=save,neighbor_cost=add,healthier_cost=a['H']-a['D'],
            saved_split=reduction,half_to_split_savings_pct=ratio(save,reduction),cost_pct_of_saving=ratio(add,save),
            S_beats_H_D=int(a['S']<min(a['D'],a['H'])),S_beats_U=int(a['S']<a['U'])))
    if fine:
        for k in 'DSHW':
            for tol in ('strict','base','loose'):
                ok=all(gate[j][tol+'_persists'] for j in 'DSH')
                if k=='W':ok=ok and gate['W'][tol+'_persists']
                out['residual'].append(dict(block=b,arm=k,tolerance=tol,
                    status='qualified' if ok else 'unresolved',
                    mean_excess_97_100=accum(loss[k]-loss['U'],97,100).mean()/3 if ok else ''))
    print('completed',b)
def main(partial=False):
    out={k:[] for k in names}
    for b in BLOCKS:
        if partial and not all((data/(('late_' if b.startswith('B12') else '')+b+k+'.npz')).exists() for k in ARMS):continue
        panel(b,out)
    for k,rows in out.items():
        if rows:write(data/(k+'.csv'),rows)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    main(p.parse_args().partial)
