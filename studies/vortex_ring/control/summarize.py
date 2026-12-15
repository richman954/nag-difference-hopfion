"""Reproduce every comparison from frozen predictions, pre-pulse summaries and compact traces."""
from simulate import R,S,read,write,sha,design,sys,np,Path,TIMES,classify
from forecast import predict,features,truth_dev,classify_effect,outcome,LABELS,FAMILY,G,A
from intervene import enrolled,verify
from collections import Counter
from statistics import mean
def summary_row(rows):
    counts=Counter(r['effect'] for r in rows)
    return dict(attempts=len(rows),**{k:counts[k] for k in LABELS+['unresolved']},
        rebounds=sum(r['verdict']=='no_gap' for r in rows),
        delays=sum(r['verdict']=='first_gap' and r['effect']=='help' for r in rows),
        final_loop=sum(int(r['final_loops'])==1 for r in rows))
def earlier(a,b):
    if 'unresolved' in {a['verdict'],b['verdict']}:return 'unresolved',''
    if a['verdict']==b['verdict']=='no_gap':return 'both_rebounded',''
    if a['verdict']=='no_gap':return 'fixed_rebounded',''
    if b['verdict']=='no_gap':return 'moving_rebounded',''
    delta=round(float(a['join'])-float(b['join']),2)
    return ('fixed_later' if delta>=2 else 'moving_later' if delta<=-2 else 'similar'),delta
def checks():
    attempts=read(R/'screen.csv'); si=0
    for i in range(10):
        if si==len(attempts):break
        l,h=8.77,9.65
        for j in range(9):
            row=attempts[si];si+=1;v=design(i)
            for k,w in v.items():assert (row[k]==w if isinstance(w,str) else float(row[k])==w),k
            assert int(row['attempt'])==j and row['case']==v['parent']+str(j)
            mid=(l+h)/2
            assert float(row['lateral'])==v['radius']+mid
            ground=outcome(row['case'])
            assert all(row[k]==value for k,value in ground.items())
            flag=ground['outcome']=='first_gap';t=float(ground['time'] or 'inf')
            assert int(row['selected'])==int(flag and 140<t<=172)
            if int(row['selected']):break
            if flag and t<=140:l=mid
            else:h=mid
    assert [r['case'] for r in attempts if int(r['selected'])]==[r['case'] for r in read(R/'enrolled.csv')]
    assert sha(R/'enrolled.csv')==(R/'search_complete').read_text().strip()
    return len(attempts)
def audit_traces():
    output=[]
    for p in sorted(R.glob('*_trace.csv')):
        n=p.name[:-10];q=read(p);v=outcome(n)
        assert len(q)==540 and all(v[k]==str(s) for k,s in classify(q).items()),n
        assert v['final_loops']==q[-1]['nloops']
        if v['outcome']=='no_gap':assert v['v180']=='no_gap',n
        power=read(R/(n+'_power.csv'))[0]
        work=float(power['work']);target=35 if '_' in n else 6
        assert abs(work-target)<2e-4 and abs(float(v['energy0'])-float(power['base'])-work)<1.e-7
        assert 0<=float(v['max_drift'])/float(v['energy0'])<0.001
        if target==35:
            parent=read(R/(power['parent']+'_trace.csv'))
            assert all(a==b for a,b in zip(q,parent) if float(a['t'])<=float(power['t']))
        output.append(dict(**v,work=work,abs_work_error=abs(work-target),relative_drift=float(v['max_drift'])/float(v['energy0'])))
    return output
def study(stage):
    verify(stage)
    observations=[]
    for c in enrolled(stage):
        n=c['case']; v=read(R/(n+'_observations.csv'))
        assert [int(z['t']) for z in v]==list(range(72,113,4))
        assert all(z['case']==n and len(z['source'])==64 for z in v)
        for z in v:
            for k in ('15','25'):
                if int(z['valid'+k]):
                    tag='rel'+k+'_'
                    assert abs(float(z[tag+'out'])-float(z[tag+'in'])-float(z[tag+'net']))<1.e-12
            if int(z['valid25']) and int(z['valid15']):
                assert abs(float(z['gradnet'])-float(z['gradout'])+float(z['gradin']))<1.e-12
        observations.extend(v)
    cases=features(observations)
    for s,r in zip(cases,read(R/(stage+'_design.csv')),strict=True):
        assert {k:str(v) for k,v in s.items()}==r
        for k in G+A:
            if np.isfinite(s[k]):assert np.isnan(s['variation_'+k]) or s['variation_'+k]+1e-12>=abs(s['signed_'+k])
    # Change later measurements and verify that prior proposals do not depend on them.
    for end in TIMES[:-1]:
        prior=[r for r in observations if int(r['t'])<=end]
        assert str(features(prior))==str([c for c in cases if c['t']<=end])
    guesses=predict(cases) if stage=='dev' else predict(cases,read(R/'dev_design.csv'),truth_dev())
    for s,r in zip(guesses,read(R/(stage+'_forecasts.csv')),strict=True):
        assert {k:str(v) for k,v in s.items()}==r
    seen=read(R/(stage+'_actual.csv'))
    assert [c['key'] for c in cases if c['eligible']]==[a['key'] for a in seen]
    combined=[]
    for c,f in zip(cases,guesses,strict=True):
        if not c['eligible']:continue
        a=next(z for z in seen if z['key']==c['key'])
        n=c['case'];base=outcome(n);z=outcome(c['key'])
        assert float(base['time'])>112
        effect,shift=classify_effect(base,z)
        assert (a['effect'],a['shift'],a['verdict'],a['natural'],a['final_loops'])==(effect,str(shift),z['outcome'],base['time'],z['final_loops'])
        assert a['join']==(z['time'] if z['outcome']=='first_gap' else '')
        power=read(R/(c['key']+'_power.csv'))[0]
        assert power['source']==c['source']==f['source'] and float(power['amplitude'])<0
        assert c['clearance']>=1. and int(power['t'])==c['t'] and power['parent']==n
        if c['policy']=='fixed':
            origin=next(q for q in cases if q['case']==n and q['t']==80)
            assert all(c[k]==origin[k] for k in 'xyz')
        else:assert c['dx']==c['transverse']==0
        row=dict(stage=stage,**a,pilot=f['pilot'],**{k:f.get(k,'') for k in FAMILY},clearance=c['clearance'],
            work=power['work'],**{k:c[k] for k in ['gap','closing','logJ','logsv','accel','accel_proj','gradnet','signed_logJ','variation_logJ','signed_gradnet','variation_gradnet','signed_accel','variation_accel']})
        row['effect1']=classify_effect(base,z,1)[0];row['effect4']=classify_effect(base,z,4)[0]
        combined.append(row)
    return combined,guesses
def scores(records,guesses):
    scores=[];byparent=[]
    for m in ['pilot']+FAMILY:
        losses=[];hits=[];right=0;total=0
        for case in sorted(set(z['case'] for z in records)):
            group=[r for r in records if r['case']==case and r['effect'] in LABELS]
            if not group:continue
            loss=[]
            for row in group:
                f=next(x for x in guesses if x['key']==row['key'])
                p=np.array([float(f[m]==k) if m=='pilot' else float(f[m+'_'+k]) for k in LABELS])
                assert abs(p.sum()-1)<1.e-8 and min(p)>=0
                loss.append(sum((p-np.array([int(k==row['effect']) for k in LABELS]))**2))
            hit=sum(r[m]==r['effect'] for r in group)
            total+=len(group);right+=hit;losses.append(float(mean(loss)));hits.append(hit/len(group))
            byparent.append(dict(model=m,case=case,n=len(group),correct=hit,loss=losses[-1]))
        if losses:
            scores.append(dict(model=m,n=total,parents=len(losses),correct=right,accuracy=mean(hits),loss=mean(losses)))
    return scores,byparent
def produce(out):
    out.mkdir(exist_ok=True,parents=True)
    screen=checks();traces=audit_traces()
    write(out/'trajectories.csv',traces)
    print('PASS screening and topology checks',screen,'screened',len(traces),'traces')
    panel=[];summary=[];site=[];sensitivity=[];times=[]
    for stage in ['dev','test','fine']:
        rows,guesses=study(stage)
        panel+=rows
        summary.append(dict(stage=stage,case='all',**summary_row(rows)))
        for delta in (1,2,4):
            key='effect' if delta==2 else 'effect'+str(delta)
            sensitivity.append(dict(stage=stage,threshold=delta,**summary_row([dict(r,effect=r[key]) for r in rows])))
        for n in sorted(set(z['case'] for z in rows)):
            group=[z for z in rows if z['case']==n]
            summary.append(dict(stage=stage,case=n,**summary_row(group)))
            for t in TIMES[1:]:
                pair=[z for z in group if int(z['t'])==t]
                if len(pair)!=2:continue
                a,b=pair
                assert a['policy']=='fixed' and b['policy']=='moving'
                decision,diff=earlier(a,b)
                site.append(dict(stage=stage,case=n,t=t,fixed=a['effect'],moving=b['effect'],comparison=decision,
                                 fixed_minus_moving=diff,fixed_outcome=a['verdict'],moving_outcome=b['verdict']))
        for t in TIMES:
            for policy in (['shared'] if t==80 else ['fixed','moving']):
                times.append(dict(stage=stage,t=t,policy=policy,**summary_row([r for r in rows if int(r['t'])==t and r['policy']==policy])))
        if stage!='dev':
            overall,individual=scores(rows,guesses)
            write(out/(stage+'_scores.csv'),overall);write(out/(stage+'_parents.csv'),individual)
        print('PASS predictions and effects',stage,len(rows))
    write(out/'cases.csv',panel);write(out/'summary.csv',summary);write(out/'placement.csv',site)
    write(out/'sensitivity.csv',sensitivity);write(out/'timing.csv',times)
    refined=[]
    for r in (z for z in panel if z['stage']=='fine'):
        a=next(z for z in panel if z['case']==r['case'][:-1] and z['t']==r['t'] and z['policy']==r['policy'])
        refined.append(dict(t=r['t'],policy=r['policy'],coarse=a['effect'],fine=r['effect'],coarse_join=a['join'],fine_join=r['join'],
            coarse_shift=a['shift'],fine_shift=r['shift'],coarse_verdict=a['verdict'],fine_verdict=r['verdict'],
            **{k:float(r[k])-float(a[k]) for k in ['gap','closing','accel','gradnet','logJ']}))
    write(out/'refinement.csv',refined)
if __name__=='__main__':produce(Path(sys.argv[1]) if len(sys.argv)>1 else S)
