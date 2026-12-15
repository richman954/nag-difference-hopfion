"""Connectivity and duration measurements, independent of the patch signals."""
from pathlib import Path
import sys,itertools,csv,hashlib,math
import numpy as np
from topology import state, geometry, shape_rms
from engine import read,write,sha
from simulate import P,R,S,T,design
CAL=dict(gap=.15,point_gap=.18,axial=.25,lateral=.25,curvature=.006,radius=.12,speed=.010,closing=.010,logJ=.02,logsv=.012)
def tables(d,key,rows):
    columns=list(dict.fromkeys(k for r in rows for k in r))
    if rows:write(d/(key+'.csv'),[{k:r.get(k,'') for k in columns} for r in rows])
def classify(z):
    if state(z)==1:return 'separate'
    if state(z)==0:return 'joined'
    if int(z['agree']) and int(z['nopen'])>1 and int(z['nloops'])==0:return 'open_multi'
    return 'other'
def edge(a,b):
    if {classify(a),classify(b)}!={'separate','joined'}:return '',0
    sep,ln=(a,b) if classify(a)=='separate' else (b,a)
    fraction=(float(ln['open_length'])-float(sep['open_length']))/float(sep['length'])
    return fraction,int(fraction>=.5 and float(sep['gap'])<=2 and float(sep['wall'])>3)
def sustained(group,field='gap',level=2):
    count=0
    for r in group:
        count=count+1 if float(r[field])>=level else 0
        if count==6:return float(r['t'])
    return ''
def intervals(name,trace,end):
    z=[r for r in trace if float(r['t'])<=end]
    assert [float(r['t']) for r in z]==[k/10 for k in range(1040,end*10+1,2)]
    i=0;out=[]
    for s,g in itertools.groupby(z,classify):
        seq=list(g);a=float(seq[0]['t']);b=float(seq[-1]['t'])
        ratio,proof=edge(z[i-1],seq[0]) if i else ('',0)
        span=round(b-a,3)
        item=dict(case=name,start=a,through=b,span=span,mid=round(span+.1*((i>0)+(b<end)),3),state=s,
           censored=int(b==end),transfer=ratio,confirmed=int(proof and span>=1),clear=sustained(seq) if s=='separate' and proof else '',
           wall_last=seq[-1]['wall'],gap_last=seq[-1]['gap'])
        out.append(item);i+=len(seq)
    assert np.isclose(sum(q['mid'] for q in out),end-104)
    return out
def summary(name,q,end):
    a=intervals(name,q,end)
    onset=a[1] if len(a)>1 and a[0]['state']=='separate' and a[1]['confirmed'] and a[1]['state']=='joined' else None
    ret=a[2] if onset and len(a)>2 and a[2]['confirmed'] and a[2]['state']=='separate' else None
    j=onset['start'] if onset else ''; t=ret['start'] if ret else ''
    obj=dict(case=name,stop=end,join=j,first_return=t,lag=round(t-j,3) if ret else '',clear=ret['clear'] if ret else '',
             return_span=ret['span'] if ret else '',survives40=int(ret['span']>=40) if ret and (not ret['censored'] or ret['span']>=40) else '',
             at_end=a[-1]['state'],cycles=sum(w['confirmed'] for w in a if w['state']=='joined'),read_disagree=sum(1-int(r['agree']) for r in q if float(r['t'])<=end))
    for s in ['joined','separate','open_multi','other']:
        obj[s]=round(sum(u['mid'] for u in a if u['state']==s),3)
    follow=[a[i-1] for i,u in enumerate(a) if i>0 and u['state']=='open_multi' and a[i-1]['state']=='separate']
    obj.update(first_multi=next((u['start'] for u in a if u['state']=='open_multi'),''),last_wall=follow[0]['wall_last'] if follow else '',last_gap=follow[0]['gap_last'] if follow else '')
    # Keep primary direct-transition rule intact even if the two readers lose a frame.
    k=next((k for k in range(2,len(a)) if a[k]['state']=='separate' and a[k]['span']>=1),None)
    obj['first_separate']=a[k]['start'] if k is not None and onset else ''
    if k is not None and onset and not ret and k==3 and a[2]['state']=='other':
        left=next(r for r in q if float(r['t'])==a[1]['through'])
        right=next(r for r in q if float(r['t'])==a[k]['start'])
        fraction,ok=edge(left,right)
        obj.update(bracket_open=a[1]['through'],bracket_close=a[k]['start'],bracket_transfer=fraction,bracket_support=ok)
    # Descriptive-only sequence. Never impute a missing edge in the strict chain.
    pos=next((i for i,w in enumerate(a) if w['state']=='joined' and w['span']>=1),None)
    after=next((i for i,w in enumerate(a) if pos is not None and i>pos and
                 w['state']=='separate' and w['span']>=1),None)
    obj.update(observed_join=a[pos]['start'] if pos is not None else '',
               observed_separate=a[after]['start'] if after is not None else '',
               independent_back=a[after]['start'] if after is not None and a[after]['confirmed'] else '')
    if after is not None and a[after]['confirmed'] and not ret:
        w=a[after]
        obj.update(first_separate=w['start'],clear=w['clear'],
                   survives40=int(w['span']>=40) if not w['censored'] or w['span']>=40 else '')
    return obj,a
def match(a,b):
    if 'invalid' in a or 'invalid' in b:return dict(passed=0,limiting='unavailable')
    differences={k:float(b[k])-float(a[k]) for k in CAL}
    severity={k:abs(differences[k])/c for k,c in CAL.items()}
    return dict(passed=int(max(severity.values())<=1),limiting=max(severity,key=severity.get),worst=max(severity.values()),**differences)
def diag(n):
    ds=[v for v in read(R/(n+'_diagnostics.csv')) if float(v['mass'])>0]
    r=dict(case=n,from_time=ds[0]['t'],energy=float(ds[0]['energy']),mass=float(ds[0]['mass']))
    for k in ['energy','mass']:
        r[k+'_drift']=max(abs(float(x[k])-r[k]) for x in ds)
        r[k+'_relative']=r[k+'_drift']/r[k]
    return r
def coords(a,k):return np.array([float(a[k+'_'+q]) for q in 'xyz'])
def reflection(name,front,q,info):
    if not q['first_return']:return {}
    x=coords(info['pre'],'at'); y=coords(info['returning'],'at')
    mirrored=x.copy();mirrored[0]=2*front-x[0]
    delay=np.linalg.norm(y-mirrored)*math.sqrt(2)
    return dict(image_lag=delay,return_minus_echo=q['lag']-delay,same_location_added_lag=2*(front-40)*math.sqrt(2))
def shapes(n):
    f=R/(n+'_shapes.csv');o={};gs={}
    if not f.exists():return o,gs
    curves=read(R/(n+'_curves.csv'))
    for r in read(f):
        label=r['snapshot']
        ring,line=[np.array([[float(v[k]) for k in 'xyz'] for v in curves if v['component']==c and v['snapshot']==label]) for c in ('ring','line')]
        g=geometry(ring,line)
        assert abs(g['length']-float(r['length']))<1e-8 and abs(g['gap']-float(r['vertex_gap']))<1e-8
        assert np.allclose(g['center'],coords(r,'center'),atol=1e-9)
        o[label]=r;gs[label]=g
    return o,gs
def geometry_shifts(n,base,gs):
    out=[]
    for label,g in gs.items():
        if label not in base:continue
        b=base[label]
        out.append(dict(case=n,snapshot=label,length=g['length'],base_length=b['length'],length_gain=g['length']-b['length'],
            center_shift=np.linalg.norm(g['center']-b['center']),axis_angle=np.degrees(np.arccos(np.clip(abs(g['axis']@b['axis']),0,1))),
            normalized_rms=shape_rms(b['eq'],g['eq'])))
    return out
def compare(base,row):
    for k in ['join','first_return','lag','joined','separate','other','open_multi']:
        row['delta_'+k]=round(row[k]-base[k],4) if row[k]!='' and base[k]!='' else ''
def main(dest,partial=False):
    dest.mkdir(exist_ok=True,parents=True)
    for manifest in ['design.sha256','added.sha256']:
        for l in (P/manifest).read_text().splitlines():
            sig,f=l.split('  ');assert sha(P/f)==sig
    primary=[];follow=[];runs=[];corr=[];gates=[];checks=[];old={};brains={};cases={};before=[]
    for v in design():
        n=v['name'];src=v['source'];base=src+'_X40'
        if partial and not (R/(n+'_trace.csv')).exists():continue
        z=read(R/(n+'_trace.csv'))
        cases[n]=z
        initial=read(R/(n+'_initial.csv'))[0];ref=read(R/(base+'_initial.csv'))[0]
        assert initial['initial_hash']==ref['initial_hash'] and abs(float(initial['work'])-6)<.0002
        if n==base:
            source=[x for x in read(T/(src+'_trace.csv')) if round(float(x['t'])*10)%2==0]
            assert len(source)==581
            if not partial and not __import__('os').environ.get('FRESH'):assert z[:581]==source
        a,b=[read(R/(m+'_state.csv'))[0] for m in (base,n)]
        gate=match(a,b)
        gates.append(dict(case=n,base=base,scope='domain',**gate))
        if v['prep']=='b':
            refa=n.replace('b0','a0')
            gates.append(dict(case=n,base=refa,scope='preparation',**match(read(R/(refa+'_state.csv'))[0],b)))
        u,episodes=summary(n,z,300);runs+=episodes
        q=summary(n,z,220)[0];before.append(q)
        x,g=shapes(n)
        if n==base:old[src]=u;brains[src]=g
        info=reflection(n,v['front'],u,x)
        corr+=geometry_shifts(n,brains[src],g)
        compare(old[src],u)
        if u['first_return']:assert u['first_return']==float(x['returning']['t'])
        checks.append(diag(n))
        row=dict(**v,**u,**info,matched104=gate['passed'],joined220=q['joined'],first_length=x.get('returning',{}).get('length',''),fraction=x.get('returning',{}).get('fraction_before',''),plus10_length=x.get('plus10',{}).get('length',''),initial_hash=initial['initial_hash'])
        primary.append(row)
    for src in ['V2a0c','V6a0c','V2a0f','V6a0f']:
        for mode in ['same','mirror','flat']:
            n=src+'_'+mode
            if partial and not (R/(n+'_trace.csv')).exists():continue
            z=read(R/(n+'_trace.csv'))
            u,episodes=summary(n,z,240);runs+=episodes
            info=read(R/(n+'_source.csv'))[0]
            if mode=='same':
                refrow=u;cmp=info['shared']
                if src+'_X40' in cases:assert cases[src+'_X40'][:681]==z
            assert info['shared']==cmp
            if not __import__('os').environ.get('FRESH'):assert info['checkpoint']==read(T/(src+'_obs.csv'))[-1]['source']
            compare(refrow,u);checks.append(diag(n))
            follow.append(dict(source=src,fill=mode,**u,shared=info['shared']))
    for k,d in [('boundary',primary),('intervals',runs),('matched',follow),('shifts',corr),('states104',gates),('numerics',checks),('at220',before)]:tables(dest,k,d)
    print('Checked',len(primary),'domain runs and',len(follow),'restarts,',len(runs),'intervals')
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else S,'--partial' in sys.argv)
