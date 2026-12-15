"""Post-intervention analysis. Recheck every endpoint, pulse work, history, and locked prediction."""
from branch import *
from select_pairs import select, fixed, snap, pair
from functools import lru_cache
from collections import defaultdict
def clean(v):
    return {k:('' if str(x).lower() in ['nan','-inf','inf'] else x) for k,x in v.items()}
def same(x,y):
    try:return np.isclose(float(x),float(y),atol=2.e-10,rtol=1.e-10,equal_nan=True)
    except (TypeError,ValueError):return str(x)==str(y)
def audit(a,b):
    assert len(a)==len(b)
    for x,y in zip(a,b,strict=True):
        assert x.keys()==y.keys()
        for k in x:assert same(x[k],y[k]),(k,x[k],y[k])
@lru_cache(None)
def outcome(n):
    q=read(R/(n+'_trace.csv'))
    row=read(R/(n+'_outcome.csv'))[0]
    assert len(q)==540 and row['case']==n
    for k,v in summary(q).items():assert same(row[k],v),(n,k)
    return row
def effect(a,b,z=2):
    i,j=a['outcome'],b['outcome']
    if 'unresolved' in (i,j):return 'unresolved'
    if i=='no_gap':return 'harm' if j=='first_gap' else 'neutral'
    if j=='no_gap':return 'help'
    diff=round(float(b['time'])-float(a['time']),3)
    return 'harm' if diff<=-z else 'help' if diff>=z else 'neutral'
def first(s,c):
    return next((k for k in range(len(s)-1) if min(s[k:k+2])>=c),'')
def one(d,f):
    n,k,t=d['case'],d['key'],int(d['t'])
    a,b=outcome(n),outcome(k)
    power=read(R/(k+'_power.csv'))[0]
    o=snap(n,t)
    assert o['source']==d['source']==f['source']==power['source']
    assert abs(float(power['work'])-35)<2e-4 and abs(float(a['work'])-6)<2e-4 and float(d['clearance'])>=1
    assert float(power['amp'])<0 and same(float(power['baseline'])+float(power['work']),b['energy0'])
    for name,v in readings(read(R/(n+'_obs.csv')),t).items():assert same(d[name],v)
    assert all(float(z)>t for z in [a['first_contact'],b['first_contact']] if z)
    ss=read(R/(k+'_sensor.csv'))
    assert [int(r['lag']) for r in ss]==list(range(17))
    q=[float(s['rms']) for s in ss]
    assert q[0]<1e-6 and min(q)>=0
    lag=first(q,.01)
    lim=min([float(x['first_contact']) for x in [a,b] if x['first_contact']]+[181])
    z=dict(key=k,case=n,family=d['family'],panel=d['panel'],mesh=d['mesh'],axial0=d['axial0'],t=t,lead=d['lead'],
         original=a['outcome'],natural=a['time'],verdict=b['outcome'],join=b['time'],
         shift=round(float(b['time'])-float(a['time']),3) if a['time'] and b['time'] else '',
         effect=effect(a,b),effect1=effect(a,b,1),effect4=effect(a,b,4),arrival=lag,lag005=first(q,.005),lag020=first(q,.02),
         confirmed_before=int(lag!='' and t+lag+1<lim),free_remaining=round(float(a['time'])-t,2) if a['time'] else '',
         first_contact=b['first_contact'],final_loops=b['last_loops'],disagree=b['disagree'],drift=b['drift'],work=power['work'],
         baseline=power['baseline'],amp=power['amp'],point_gap=o['point_gap'],valid25=o['valid25'],valid15=o['valid15'])
    z.update(f);z.update(d)
    return clean(z)
def rows(stage):
    verify(stage)
    ds=read(R/(stage+'_design.csv'));fs=read(R/(stage+'_forecasts.csv'))
    audit(fs,predict(ds))
    return [one(d,f) for d,f in zip(ds,fs,strict=True)]
def match_table(allrows):
    for name,computed in zip(['axial_pairs','candidate_pairs','selected'],select(),strict=True):
        audit(read(R/(name+'.csv')),computed)
    out=[];data={z['key']:z for z in allrows}
    for p in read(R/'selected.csv'):
        i=int(p['index']);a=fixed(i)['case'];b=p['case'];ta=int(p['ta']);tb=int(p['tb'])
        u=snap(a,ta);v=snap(b,tb)
        assert tb-ta>=8 and v['source']==next(w for w in read(R/(b+'_probe.csv')) if int(w['t'])==tb)['source']
        assert pair(u,v)['geo']==1
        qa=np.load(R/(a+'_profiles.npz'))['r'+str(ta)]
        qb=np.load(R/(b+'_profiles.npz'))['r'+str(tb)]
        # Translation removed on the ring only, choose order by the arc alone.
        def rms(q):return np.sqrt(np.mean(np.sum(q**2,axis=1)))
        diff=min((qb-qa,qb[::-1]-qa),key=lambda d:rms(d[:,:3]))
        for lead in 'nf':
            x=data[a+'_'+str(ta)+lead];y=data[b+'_'+str(tb)+lead]
            row=dict(family=x['family'],A=x['key'],B=y['key'],lead=x['lead'],ta=ta,tb=tb,core=p['core'],max_gate=p['coremax'],
                arc_rms=rms(diff[:,:3]),line_vector_rms=rms(diff[:,3:]))
            for field in ['original','natural','join','effect','shift','arrival','confirmed_before','both','warn','work','baseline','gap','point_gap',
                        'curvature','radius','axial','lateral','speed','closing','logJ','logsv','accel','gradnet']+[name+z for name in
                        ['signed_','variation_','excess_','long_signed_','long_variation_','long_excess_'] for z in ['curvature','radius','logJ','gradnet','closing']]:
                row[field+'_A'],row[field+'_B']=x[field],y[field]
            out.append(row)
    return out
def policies(z):
    return dict(never=0.,always=1.,pilot=float(z['pilot']),**{k:float(z[k]) for k in BLOCKS})
def metrics(q,m,tag,threshold=2):
    # Equal background weight. Unknowns use both possible binary labels in the bound.
    label={1:'effect1',2:'effect',4:'effect4'}[threshold]
    scores=[policies(z)[m] for z in q]
    w=np.array(scores)>=.2
    y=np.array([int(z[label]=='harm') if z[label]!='unresolved' else -1 for z in q])
    good=y!=-1
    miss=(y==1)&~w; false=(y==0)&w
    cost=4*miss+false
    lo=cost.sum();hi=lo+np.where(w[~good],1,4).sum()
    brier=(np.asarray(scores)-y)**2
    groups=np.array([z['family'] for z in q])
    def mean_by_bg(x):
        v=[np.mean(x[(groups==g)&good]) for g in sorted(set(groups)) if np.any((groups==g)&good)]
        return np.mean(v) if v else ''
    return dict(panel=tag,threshold=threshold,model=m,n=len(y),resolved=good.sum(),harms=sum(y==1),warnings=w.sum(),detected=sum((y==1)&w),
        missed=miss.sum(),false=false.sum(),cost=lo,upper=hi,per_trial=mean_by_bg(cost),brier=mean_by_bg(brier))
def policy_summary(data):
    tags=dict(primary=data,**{f:[r for r in data if r['family']==f] for f in sorted(set(z['family'] for z in data))})
    return [metrics(q,k,name,thr) for name,q in tags.items() for thr in [2,1,4] for k in policies(data[0])]
def contrast(rows):
    paired=[]
    for a,b in zip(rows[::2],rows[1::2],strict=True):
        assert a['source']==b['source'] and float(a['lead'])<float(b['lead'])
        p=dict(case=a['case'],t=a['t'],family=a['family'],near=a['key'],far=b['key'],mesh=a['mesh'],panel=a['panel'])
        for k in ['lag005','arrival','lag020','confirmed_before','effect','shift','join','center_distance','free_remaining']:
            p[k+'_n'],p[k+'_f']=a[k],b[k]
        p['clean_pair']=int(a['confirmed_before'] and b['confirmed_before'])
        paired.append(p)
    return paired
def grids(q):
    keys={r['key']:r for r in q}
    out=[]
    for b in q:
        if b['mesh']!='fine':continue
        a=keys[b['key'].replace('r_','_')]
        out.append(dict(primary=a['key'],fine=b['key'],selection=b['stage'],t=a['t'],lead=a['lead'],
            **{k+suffix:r[k] for k in ['original','natural','verdict','join','shift','arrival','effect','effect1','effect4','warn'] for suffix,r in [('_primary',a),('_fine',b)]}))
    return out
def report(folder):
    folder.mkdir(exist_ok=True,parents=True)
    q=[dict(**r,stage=stage) for stage in ['main','extra','cross','stress','tuned3','tuned4'] for r in rows(stage)]
    assert len(q)==80==len({r['key'] for r in q})
    primary=[r for r in q if r['panel']=='balanced']
    assert len(primary)==48 and all(v==12 for v in Counter(r['family'] for r in primary).values())
    assert len(set(r['source'] for r in q))==len(q)//2
    originals=sorted({r['case'] for r in q}|{k for row in read(R/'fine_pairs.csv') for k in [row['A'],row['B']]})
    for fp in read(R/'fine_pairs.csv'):
        a,b=fp['A'],fp['B']
        for k,v in pair(snap(a,int(fp['ta'])),snap(b,int(fp['tb']))).items():assert same(fp[k],v)
        assert fp['A_outcome']==outcome(a)['outcome'] and fp['B_outcome']==outcome(b)['outcome']
    for f in read(R/'field_residuals.csv'):
        assert f['sha_a']==snap(f['reference'],int(f['ta']))['source'] and f['sha_b']==snap(f['case'],int(f['tb']))['source']
    from extras import validate,episodes
    validate(folder,q,originals,audit)
    persistence={x['case']:x for x in read(folder/'persistence.csv')}
    write(folder/'episodes.csv',episodes(originals+[x['key'] for x in q]))
    for r in q:
        c=persistence[r['key']]
        r['join_span']=c['duration']
        r['strict_verdict']=c['strict_verdict']
        r['strict_effect']='unresolved' if 'unresolved' in [c['strict_verdict'],persistence[r['case']]['strict_verdict']] else r['effect']
    out=dict(cases=q,forecasts=policy_summary(primary),matched=match_table(q),distances=contrast(q),grids=grids(q),
        controls=[outcome(n) for n in originals],fine_pairs=read(R/'fine_pairs.csv'),fields=read(R/'field_residuals.csv'))
    for k,v in out.items():write(folder/(k+'.csv'),v)
    print('Audit OK.',len(q),'pulses,',len(originals),'control paths,',len(ticks)*(len(q)+len(originals)),'trace rows.')
    for tag in ['balanced','extra','refinement']:
        print(tag,Counter(r['effect'] for r in q if r['panel']==tag))
    for v in out['forecasts'][:len(policies(q[0]))]:
        print(v['model'],v['missed'],v['false'],v['cost'],round(v['brier'],5))
if __name__=='__main__':report(Path(sys.argv[1]) if len(sys.argv)>1 else S)
