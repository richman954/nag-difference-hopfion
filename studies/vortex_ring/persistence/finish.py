from evaluate import *
from pathlib import Path
import csv
def valids(e):
    return [[str(v) for v in z.values()] for z in e]
def crosscheck(original,ref):
    assert len(original)==len(ref)
    for x,y in zip(original,ref,strict=True):
        assert x.keys()==y.keys()
        for k in x:
            if str(x[k])==y[k]:continue
            assert np.isclose(float(x[k]),float(y[k]),atol=2e-10,rtol=0,equal_nan=True),(k,x[k],y[k])
def compare(old,new):
    out=[]
    for u,v in [(z,next(b for b in new if z['case'][:-1]==b['case'][:-1])) for z in old]:
        line=dict(case=u['case'][:-1],family=u['family'])
        for k in ['verified','first','first_span','long10','cond10','first_return','returns','clear','back20','back40','joined','separate','unknown','end_state']:
            line[k+'_base']=u[k];line[k+'_check']=v[k]
        line['delta_occupation']=round(v['joined']-u['joined'],4)
        out.append(line)
    return out
def exits(path,runs,trace):
    z=grid(trace,path['start'],path['stop'],2)
    rows=[]
    for i,x in enumerate(runs):
        if not i or x['state']!='ring' or not x['confirmed']:continue
        j=round((x['start']-path['start'])*5)
        point=np.array([float(r['gap']) for r in z[j:j+6]])
        assert len(point)==6
        again=(i+1<len(runs) and runs[i+1]['confirmed'] and runs[i+1]['state']=='line')
        rows.append(dict(case=path['case'],family=path['family'],panel=path['panel'],sequence=i,t=x['start'],separate_span=x['span'],censored=x['censored'],
             gap0=point[0],gap1=point[-1],signed_gap=point[-1]-point[0],tv_gap=abs(np.diff(point)).sum(),
             clear15=x['clear15_t'],clear2=x['clear_t'],clear3=x['clear30_t'],maximum=x['max_gap'],rejoin=int(again),
             rejoin_time=runs[i+1]['start'] if again else '',remaining=round(path['stop']-x['start'],4)))
    return rows
def later(n,reference):
    cutoff=reference['first']
    if not cutoff:return None
    r=read(R/(n+'_obs.csv'))
    f=R/(n+'_later.csv')
    if f.exists():r+=read(f)
    before=[v for v in r if 4<=cutoff-float(v['t'])<8]
    if not before:return None
    o=before[-1];t=int(o['t'])
    if t<104 or len([v for v in r if t-16<=int(v['t'])<=t])!=5:return None
    return dict(case=n,t=t,first=cutoff,lead=round(cutoff-t,3),cond10=reference['cond10'],back20=reference['back20'],family=n[:2],mesh=n[-1],**vector(r,t))
def main(dest):
    dest.mkdir(exist_ok=True,parents=True)
    verify();eligible,gates=gate()
    crosscheck(gates,read(R/'qualified.csv'));crosscheck(eligible,read(R/'features.csv'))
    train,metrics,calls=historical(dest)
    fcast=predictions(train,eligible);crosscheck(fcast,read(R/'forecasts.csv'))
    ps,runs=audit_old(dest)
    groups=[summary('all_archived',ps)]
    for tag in ['old_free','old_pulse','old_other']:groups.append(summary(tag,[r for r in ps if r['panel']==tag]))
    exits_all=[]
    for p in ps:
        n=p['case'];exits_all+=exits(p,[x for x in runs if x['case']==n],read(T/(n+'_trace.csv')))
    full=[];until=[];native=[];postdiag=[];eventtime=[]
    for e in eligible:
        n=e['case'];m=e['mesh'];tag='new_coarse' if m=='c' else 'new_fine'
        q=read(R/(n+'_trace.csv'))
        d=read(R/(n+'_sanity.csv'))[0]
        assert int(d['n'])==len(q)
        postdiag.append(d)
        u,r=classify(n,q,104,220,2,tag,e['family'],m)
        b,_=classify(n,q,104,180,2,tag,e['family'],m)
        exits_all+=exits(u,r,q)
        full.append(u);until.append(b);runs+=r
        if m=='f':native.append(classify(n,q,104,220,1,tag,e['family'],m)[0])
        aligned=later(n,u)
        if aligned:eventtime.append(aligned)
    from sensitivity import explore
    explore(dest,ps+full,runs,until)
    write(dest/'exits.csv',exits_all)
    write(dest/'paths.csv',ps+full);write(dest/'runs.csv',runs)
    write(dest/'at180.csv',until);write(dest/'native.csv',native);write(dest/'numerics.csv',postdiag)
    if eventtime:write(dest/'before_onset.csv',eventtime)
    write(dest/'mesh104_220.csv',compare([v for v in full if v['mesh']=='c'],[v for v in full if v['mesh']=='f']))
    # join preparation keys explicitly, avoiding any dependence on output sort
    write(dest/'cadence.csv',compare([v for v in full if v['mesh']=='f'],native))
    tags=[('historical',train)]
    for m in 'cf':
        x=[r for r in until if r['mesh']==m]
        y=[r for r in full if r['mesh']==m]
        groups.extend([summary(m+'180',x),summary(m+'220',y)])
        s,c=scores(fcast,x,'prospective_'+m)
        metrics+=s;calls+=c
        tags.append(('prospective_'+m,[r|next(b for b in eligible if b['case']==r['case']) for r in x]))
        if eventtime:tags.append(('pre_onset_'+m,[r for r in eventtime if r['mesh']==m]))
    write(dest/'counts.csv',groups)
    write(dest/'scores.csv',metrics);write(dest/'calls.csv',calls);write(dest/'conditions.csv',feature_summary(tags))
    write(dest/'historical_scores.csv',[z for z in metrics if z['dataset']=='historical'])
    print('validated',len(ps),'archive paths and',len(eligible),'prospective trajectories')
    for z in groups:print(*(z[k] for k in ['group','starts','joined','returns','rejoin','unresolved','mean_joined']))
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else S)
