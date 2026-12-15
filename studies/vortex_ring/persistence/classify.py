"""Independent of feature values. Classify sampled connectivity with explicit timing limits."""
import itertools,math
import numpy as np
from base import read,write,P,R,S
T=P/'archive'
def state(v):
    if any(int(v[k]) for k in ['bad','ambiguous']) or int(v['agree'])!=1:return 'unknown'
    if int(v['wopen'])!=1 or int(v['nopen'])!=1 or int(v['nloops'])!=int(v['cycles']):return 'unknown'
    return {0:'line',1:'ring'}.get(int(v['nloops']),'unknown')
def grid(q,start,stop,stride):
    u=[v for v in q if start<=float(v['t'])<=stop and int(round(10*float(v['t'])))%stride==0]
    assert [float(v['t']) for v in u]==[k/10 for k in range(10*start,10*stop+1,stride)]
    return u
def support(a,b):
    if {state(a),state(b)}!={'ring','line'}:return '',0
    sep,con=(a,b) if state(a)=='ring' else (b,a)
    g=(float(con['open_length'])-float(sep['open_length']))/float(sep['length'])
    return g,int(float(sep['gap'])<=2 and float(sep['wall'])>3 and g>=.5)
def clearance(v,g,dt):
    count=0
    for r in v:
        count=(count+1 if float(r['gap'])>=g else 0)
        if (count-1)*dt>=1-1e-8:return float(r['t'])
    return ''
def classify(name,q,start=104,stop=180,stride=2,panel='archive',family='',mesh=''):
    z=grid(q,start,stop,stride);dt=stride/10
    assert state(z[0])=='ring',name
    runs=[];offset=0
    for i,(s,group) in enumerate(itertools.groupby(z,state)):
        g=list(group);a,b=map(lambda v:float(v['t']),(g[0],g[-1]))
        term=int(b==stop);span=round(b-a,4)
        mid=round(span+dt/2*((i>0)+(1-term)),4)
        fraction,ok=support(z[offset-1],g[0]) if i else ('',1)
        valid=int(ok and span>=1)
        d=dict(case=name,sequence=i,state=s,start=a,last=b,span=span,mid_duration=mid,censored=term,confirmed=valid,
               max_gap=max(float(v['gap']) for v in g) if s=='ring' else '',clear=0,transfer=fraction,local_pass=ok,
               start_lo=round(a-(dt if i else 0),3),end_hi=round(b+(dt if not term else 0),3),
               duration_upper=round(span+dt*((i>0)+(1-term)),4) if not term else '',duration_min=span)
        for j,lim in enumerate((1.5,2.,3.)):
            t=clearance(g,lim,dt) if i and s=='ring' and valid else ''
            d[['clear15_t','clear_t','clear30_t'][j]]=t
            if lim==2:d['clear']=int(t!='')
        runs.append(d);offset+=len(g)
    qtime={k:round(sum(r['mid_duration'] for r in runs if r['state']==k),4) for k in ['ring','line','unknown']}
    assert abs(sum(qtime.values())-(stop-start))<1e-7
    j=runs[1] if len(runs)>1 else None
    verified=0 if not j else (1 if j['state']=='line' and j['confirmed'] else '')
    first=j['start'] if verified==1 else ''
    rev=[d for d in runs[1:] if d['confirmed'] and d['state']=='ring']
    l=[d for d in runs[1:] if d['confirmed'] and d['state']=='line']
    def long(k):
        if verified!=1:return verified
        return 1 if j['span']>=k else ('' if j['censored'] or runs[2]['state']=='unknown' else 0)
    ret=runs[2] if len(runs)>2 and verified==1 and runs[2]['state']=='ring' and runs[2]['confirmed'] else None
    lag=round(ret['start']-first,3) if ret else ''
    def back(k):
        if verified!=1:return ''
        if ret:return int(lag<=k)
        if j['span']>=k:return 0
        return ''
    # Measured occupation is a time integral of sampled states, not proof of continuous residence.
    cutoff=round((len(runs)-1)*dt/2,5)
    path=dict(case=name,panel=panel,family=family,mesh=mesh,start=start,stop=stop,step=dt,first=first,joined=qtime['line'],
       separate=qtime['ring'],unknown=qtime['unknown'],returns=len(rev),clear=int(any(d['clear'] for d in rev)),
       verified=verified,long10=long(10),end_state=runs[-1]['state'],strictreturn=ret['clear'] if ret else '',
       first_return=ret['start'] if ret else '',return_lag=lag,first_span=j['span'] if verified==1 else '',
       first_censored=j['censored'] if verified==1 else '',n_joins=len(l),changes=len(runs)-1,timing_halfwidth=cutoff,
       cond10=long(10) if verified==1 else '',long2=long(2),long20=long(20),back10=back(10),back20=back(20),back40=back(40),
       regained=int(ret is not None) if verified==1 else '',rejoined=int(len(l)>1),
       first_ring=float(z[0]['length']),last_ring=float(z[-1]['length']) if runs[-1]['state']=='ring' else '',
       end_ratio=float(z[-1]['length'])/float(z[0]['length']) if runs[-1]['state']=='ring' else '',
       prior_ring=float(z[sum(1 for v in z if float(v['t'])<first)-1]['length']) if verified==1 else '')
    return path,runs
def oldcatalog():
    allcases=[(v['key'],'old_pulse' if v['panel']=='balanced' else 'old_other',v['family'],v['mesh']) for v in read(T/'previous_cases.csv')]
    for r in read(T/'previous_controls.csv'):
        n=r['case']
        allcases.append((n,'old_free' if n.startswith('P') and not n.endswith('r') else 'old_other','P'+n[1],'fine' if n.endswith('r') else 'primary'))
    return allcases
def oldpaths():
    paths=[];runs=[]
    for n,p,f,m in oldcatalog():
        a,b=classify(n,read(T/(n+'_trace.csv')),112,180,2,p,f,m)
        paths.append(a);runs+=b
    return paths,runs
