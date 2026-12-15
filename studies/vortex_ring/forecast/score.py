"""Evaluate frozen arcs separately from connectivity. Distances use 240 cyclic labels."""
from setup import *
from forecast import prediction,idx,windows
import topcheck
results=P/'tables'
methods=['combined','weak','initial','weak_declining','steep','reference','near','projected','pooled','angle_lookup']
targets=['local97','local90','local80','absolute','uniform']
def distance(i,j):return abs((int(i)-int(j)+120)%240-120)
def endpoint(z,mode):
    """Return the 240 window scores (large = bad), profile and integrated total."""
    if len(z)<101:return None
    ref=z[46:49].mean(axis=0)
    start=dict(local97=97,local90=90,local80=80,absolute=97,uniform=97)[mode]
    v=z[start:101]
    if mode=='absolute':
        profile=-np.trapezoid(v,axis=0)/3
        return windows(profile),profile,None
    if mode=='uniform':ref=ref.mean()
    shortage=np.maximum(ref-v,0.)
    profile=np.trapezoid(shortage,axis=0)
    if profile.sum()<=1e-13:return None
    return windows(profile)*30,profile,float(profile.sum())
def history(c):
    b=c[:2]
    with np.load(data/(b+'_early.npz')) as e,np.load(data/(c+'_late.npz')) as l:
        axis=np.r_[e['t'],l['t']]
        assert np.array_equal(axis,np.arange(len(axis)))
        x,j,g=[np.concatenate((e[k],l[k])) for k in ('xyz','J','sep')]
        reason=str(l['reason'])
    assert np.isfinite(x).all() and j.min()>0 and g.min()>0
    # Track until the first loss of an invertible label projection.
    steps=np.zeros((len(x),240));steps[:49]=tracking.track(x[:49],48)
    last=x[48];end=49
    for t in range(49,len(x)):
        try:steps[t],last=tracking._step(last,x[t])
        except ValueError as error:
            reason=f'projection at {t} {error}';break
        end=t+1
    q=steps[:end]
    z=tracking.sample(np.log(j[:end]),q)
    xx=tracking.sample(x[:end],q)
    sep=tracking.sample(g[:end],q)
    return z,xx,sep,reason
def check_drive(c,row):
    m=json.loads((data/(c+'.json')).read_text())
    assert m['state48']==row['state48'] and m['code']==c
    events=m['events'];driven=c.endswith('P')
    assert len(events)==9*int(driven)
    assert abs(m['spent']-int(driven)*1.26936)<1e-6
    for t,e in enumerate(events):
        np.testing.assert_allclose(e['center'],[float(row[k]) for k in ('cx','cy','cz')],atol=1e-11)
        assert e['margin']>4 and e['density_error']<3e-7 and e['t']==48+t
        assert abs(e['added']/e['target']-1)<5e-7
    assert [q['t'] for q in m['checks']]==list(range(60,141,10))
    return m
def evaluate(c,row,tables):
    b=c[:2]
    outcome=topcheck.replay(data/(c+'_trace.csv'),c)
    tables['outcomes'].append(outcome)
    m=check_drive(c,row)
    z,xx,sep,reason=history(c)
    n=len(z);pre=z[46:49].mean(axis=0)
    valid=True
    # A location after verified or unresolved loss of topology is never scored.
    graph=read(data/(c+'_trace.csv'))
    for r in graph:
        if float(r['t'])<=100 and (int(r['agree'])!=1 or int(r['nloops'])!=1 or int(r['nopen'])!=1):valid=False
    valid=valid and n>=101
    hot=None;total=None;profile=None
    for mode in targets:
        e=endpoint(z,mode) if valid else None
        if e is None:continue
        mass,profile0,total0=e
        winner=int(np.argmax(mass))
        if mode=='local97':
            hot=winner;profile=profile0;total=total0
            tables['profiles'].extend(dict(code=c,label=j,loss=profile[j],window_share=mass[j]/total,
                start_ref=pre[j],late_logJ=np.trapezoid(z[97:101,j])/3) for j in range(240))
        for method in methods:
            a=int(row[method]);error=distance(a,winner)
            item=dict(code=c,mode=mode,method=method,predicted=a,observed=winner,
                error=error,overlap=max(0,30-error),hit=int(error<=15),
                share=mass[a]/total0 if total0 else '',best_share=mass[winner]/total0 if total0 else '',
                capture=mass[a]/mass[winner] if total0 else '',
                rank=1+int(sum(mass>mass[a]+1e-12)))
            tables['locations'].append(item)
    # Use the last accepted integer frame near the contact, never after loss.
    joined=outcome['verdict']=='first_gap'
    ti=n-1;contact='';lead='';span='';contact_hits=['','','']
    if joined:
        lead=float(outcome['t_first'])-ti
        if 0<lead<=2 and sep[-1].min()<2:
            contact=int(np.argmin(sep[-1]))
            contact_hits=[int(contact in idx[int(k)]) if k is not None else '' for k in (row['combined'],hot,row['weak'])]
            span=float(sep[-1,contact])
    tables['branches'].append(dict(code=c,angle=row['angle'],arm=c[-1],forecast=row['combined'],
        observed=hot if hot is not None else '',weak=row['weak'],initial=row['initial'],
        location_status='scored' if hot is not None else 'unavailable',geometry_through=ti,diagnostic=reason,
        verdict=outcome['verdict'],event=outcome['t_first'],rebound=outcome['rebound'],
        projected_join=row['predict_join'],angle_join=row['angle_join'],closest_label=contact,
        contact_lead=lead,label_gap=span,forecast_contact=contact_hits[0],peak_contact=contact_hits[1],
        weak_contact=contact_hits[2],total_loss=total/240 if total is not None else '',
        peak_share=windows(profile)[hot]*30/total if hot is not None else '',
        forecast_hit=int(distance(hot,row['combined'])<=15) if hot is not None else '',
        forecast_error=distance(hot,row['combined']) if hot is not None else ''))
    return dict(z=z,xyz=xx,profile=profile,hot=hot,meta=m,verdict=outcome['verdict'])
def pair(b,row,u,p):
    assert np.array_equal(u['z'][:49],p['z'][:49])
    a=int(row['combined']);arc=idx[a]
    delta=p['z'][49:61]-u['z'][49:61]
    response=np.sqrt(np.mean(delta**2,axis=0))
    local=windows(response)
    totals=[np.array([x['energy'] for x in d['meta']['checks']]) for d in (u,p)]
    work=p['meta']['spent']
    orig=float(read(data/(b+'_energy.csv'))[-1]['energy'])
    start=float(read(data/(b+'_energy.csv'))[0]['energy'])
    mass=float(read(data/(b+'_energy.csv'))[0]['mass'])
    maxdrift=max(abs(v['mass']/mass-1) for d in (u,p) for v in d['meta']['checks'])
    d=dict(block=b,angle=row['angle'],forecast=a,unforced=u['verdict'],disturbed=p['verdict'],
           work=work,min_clearance=min(e['margin'] for e in p['meta']['events']),
           energy_drift=max(abs(totals[0]-orig)),initial_energy=start,max_mass_rel_drift=maxdrift,
           paired_energy_pct=100*max(abs(totals[1]-totals[0]-work))/work,
           logJ_rms_at_target=float(np.sqrt(np.mean(delta[:,arc]**2))),
           biggest_response=int(np.argmax(local)),response_rank=int(1+np.sum(local>local[a]+1e-12)),
           early_max_shift=np.linalg.norm(u['xyz'][49:61]-p['xyz'][49:61],axis=2).max(),
           max_early_centroid_shift=np.linalg.norm(u['xyz'][49:61].mean(1)-p['xyz'][49:61].mean(1),axis=1).max())
    good=u['hot'] is not None and p['hot'] is not None
    d.update(peak_U=u['hot'],peak_P=p['hot'],displacement='',overlap_fraction='',retention='unavailable',net_change_pct='')
    if good:
        first=int(distance(u['hot'],a)<=15);second=int(distance(p['hot'],a)<=15)
        x,y=u['profile'],p['profile']
        d.update(displacement=distance(u['hot'],p['hot']),
            overlap_fraction=np.minimum(x/x.sum(),y/y.sum()).sum(),
            retention={ (1,1):'retained',(0,1):'gained',(1,0):'lost',(0,0):'missed_both'}[first,second],
            net_change_pct=100*(y.sum()/x.sum()-1))
    return d

def summarize(rows):
    final=[]
    for mode in targets:
        for arm in 'UP':
            for rule in methods:
                x=[r for r in rows if r['mode']==mode and r['method']==rule and r['code'][2]==arm]
                if not x:continue
                final.append(dict(mode=mode,arm=arm,method=rule,n=len(x),
                   hits=sum(r['hit'] for r in x),median_error=np.median([r['error'] for r in x]),
                   mean_error=np.mean([r['error'] for r in x]),
                   mean_capture=np.mean([r['capture'] for r in x]) if mode!='absolute' else '',
                   mean_share=np.mean([r['share'] for r in x]) if mode!='absolute' else ''))
    return final
def run(partial=False,dest=results):
    mult={k:[] for k in ('outcomes','locations','profiles','branches','pairs')}
    for row in read(results/'forecasts.csv'):
        b=row['block'];paired={}
        for k in 'UP':
            c=b+k
            if partial and not (data/(c+'_done')).exists():continue
            paired[k]=evaluate(c,row,mult)
        if len(paired)==2:
            r=pair(b,row,paired['U'],paired['P']);mult['pairs'].append(r)
            print(b,r['forecast'],r['peak_U'],r['peak_P'],r['retention'],r['unforced'],r['disturbed'])
    mult['summary']=summarize(mult['locations'])
    for k,v in mult.items():
        if v:write(dest/(k+'.csv'),v)
    return mult
if __name__=='__main__':
    run('--partial' in sys.argv)
