"""Assemble a single cross-study endpoint index. Keep measured fractions separate from causes."""
from audit import *
from topology import tc
def latecheck(d):
    cases=[];out=[]
    for v in design():
        n=v['name']
        if v['grid']=='c' and not v['pad']:continue
        f=R/(n+'_lateface.csv')
        if not f.exists():continue
        e=read(f)[0];u=read(R/(n+'_latevertices.csv'))
        x=np.array([[float(t[k]) for k in 'xyz'] for t in u])
        lo=np.array([-40,-30,-55])-v['pad'];hi=lo+80+v['pad']*2+[v['extra'],0,0]
        m=np.r_[x.min(0)-lo,hi-x.max(0)]
        assert abs(float(e['wall'])-m.min())<1e-8 and abs(tc.extent(x)-float(e['length']))<1e-8
        assert e['face']==['-x','-y','-z','+x','+y','+z'][np.argmin(m)]
        cases.append(e)
    tables(d,'late_faces',cases)
    for grid in 'cf':
        n='V2a0'+grid
        data=read(R/(n+'_exit.csv'))
        assert len(set(v['hash220'] for v in data))==1
        for i,e in enumerate(data):
            name=e['case']
            q=read(R/(name+'_trace.csv'))
            assert len(q)==401
            if not i:assert q==read(R/(n+'_X40_trace.csv'))[-401:]
            assert q[0]==read(R/(n+'_X40_trace.csv'))[-401]
            status=[classify(v) for v in q]
            times={s:sum((.1 if j==0 or j==400 else .2) for j,k in enumerate(status) if k==s) for s in ['separate','joined','open_multi','other']}
            assert np.isclose(sum(times.values()),80)
            last=next(z for z in reversed(q) if classify(z)=='separate')
            assert e['last_t']==last['t']
            z=read(R/(name+'_vertices.csv'))
            assert abs(max(float(v['z']) for v in z)-float(e['maximum_z']))<1e-8
            assert abs(float(last['wall'])-float(e['clearance']))<1e-8
            diag0=diag(name)
            out.append(dict(**e,initial_energy_difference=float(e['energy'])-float(data[0]['energy']),drift=diag0['energy_drift'],
                first_open=next((v['t'] for v in q if classify(v)=='open_multi'),''),final=classify(q[-1]),length_last=last['length'],last_gap=last['gap'],
                disagreements=sum(1-int(r['agree']) for r in q),**{s:round(k,2) for s,k in times.items()}))
    tables(d,'exit_face',out)
def index(d):
    rows=[]
    early={r["case"]:r["first_join"] for r in read(d/"early_check.csv") if r["first_join"]}
    for table in ['boundary','matched','exit_face','p2']:
        for r in read(d/(table+'.csv')):
            selected=table=='p2'
            rows.append(dict(study=table,case=r['case'],start=220 if table=='exit_face' else 104,
              stop=r.get('stop',180 if selected else 300),grid=r.get('grid',r.get('source','')[-1:]),h=r.get('h',''),dt=r.get('dt',''),
              first_join=r.get('join',r.get('onset','')),supplemental_join=early.get(r['case'],''),
              independent_return=r.get('independent_back',r.get('back','')),first_observed_join=r.get('observed_join',r.get('onset','')),
              first_observed_separation=r.get('observed_separate',r.get('back','')),return_sample=r.get('first_return',r.get('back','')),first_separate_after_join=r.get('first_separate',r.get('back','')),
              joined_time=r['joined'],delta_joined=r.get('delta_joined',r.get('added','')),separate_time=r.get('separate',round(76-float(r['joined']),2)),
              multiple_open_time=r.get('open_multi',0),unknown_time=r.get('other',r.get('unknown',0)),end_state=r.get('at_end',r.get('final','')),
              first_multiple_open=r.get('first_multi',r.get('first_open','')),reached_clearance_at=r.get('clear',''),return_40=r.get('survives40','')))
            x=rows[-1]
            if not x['h']:x.update(h=.625 if x['grid']=='f' else 5/7,dt=.1 if x['grid']=='f' else .2)
            if not x['grid']:x['grid']='f' if float(x['h'])==.625 else ('bridge' if float(x['dt'])==.1 else 'c')
            if selected:
                n=x['case'];q=read((R if 'bridge' in n else T)/(n+'_trace.csv'))
                u,_=summary(n,[v for v in q if float(v['t'])>=104],180)
                x.update(reached_clearance_at=u['clear'],return_40=u['survives40'])
            # Fixed observation time and the full first episode answer different questions.
            # Use strict edges or the checked pre-window onset. Never bridge a disputed frame.
            n=x['case']
            path=(T if selected and 'bridge' not in n else R)/(n+'_trace.csv')
            sequence=[q for q in read(path) if x['start']<=float(q['t'])<=float(x['stop'])]
            state_list=[classify(q) for q in sequence]
            assert len(sequence)==5*(int(x['stop'])-x['start'])+1
            counted=0.1*sum(int(a=='joined')+int(b=='joined') for a,b in zip(state_list,state_list[1:]))
            assert abs(counted-float(x['joined_time']))<1e-6
            first=x['first_join'] or x['supplemental_join']
            back=x['independent_return']
            x['first_complete_duration']=round(float(back)-float(first),3) if first and back else ''
            x['state_at_start']=state_list[0]
            x['observed_join_blocks']=sum(k=='joined' for k,_ in itertools.groupby(state_list))
            x['joined_plus_unresolved']=round(counted+float(x['unknown_time']),3)
            x['first_episode_sample_span']=''
            if first and back:
                x['first_episode_sample_span']=round(float(back)-.2-float(first),3)
            assert abs(sum(float(x[k]) for k in ['joined_time','separate_time','multiple_open_time','unknown_time'])-(int(x['stop'])-x['start']))<.00001
    tables(d,'endpoints',rows)
if __name__=='__main__':
    d=Path(sys.argv[1]) if len(sys.argv)>1 else S
    latecheck(d);index(d)
