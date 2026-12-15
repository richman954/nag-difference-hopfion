"""Check the scoring arithmetic by frame, expose concordance, summarize families."""
from score import *
import wall_fix
def runchecks(d,original=True):
    z=read(R/'features.csv');paths=read(d/'outcomes.csv')
    names=[r['case'] for r in z];assert len(set(names))==len(names)
    if original:write(d/'wall_bounds.csv',wall_fix.audit_all())
    maps=[];matched=[];precision=[];totals=[];flat=[]
    forecasts={(p['case'],p['target']):p for p in read(R/'forecasts.csv')}
    index={(r['case'],int(r['stop']),r['step']):r for r in paths}
    for obs in z:
        n=obs['case'];trace=read(R/(n+'_trace.csv'))
        numeric=read(R/(n+'_numeric.csv'))[0]
        assert numeric['source']==obs['at104']
        assert len(trace)==int(numeric['n'])
        for horizon in (180,240):
            for s in (['0.2','0.1'] if n.endswith('f') else ['0.2']):
                p=index[n,horizon,s]
                snaps=[x for x in trace if float(x['t'])<=horizon and round(10*float(x['t']))%round(float(s)*10)==0]
                # Independent raw component count for accepted, unambiguous samples.
                bits=[int(int(x['agree']) and int(x['wopen'])==int(x['nopen'])==1 and int(x['nloops'])==int(x['cycles'])==0 and not int(x['bad']) and not int(x['ambiguous'])) for x in snaps]
                joined=(2*sum(bits)-bits[0]-bits[-1])*float(s)/2
                assert abs(float(p['joined'])-joined)<1e-8
                assert abs(sum(float(p[k]) for k in ('joined','separate','open_multi','unknown'))-horizon+104)<1e-8
                if s=='0.2' and horizon==180:
                    for k in bounds:
                        field=k.split('_')[0];f=forecasts[n,k]
                        maps.append(dict(**f,observed=p[field],scored=int(ok(p,field)),wall=p['wall'],unknown=p['unknown']))
            row=index[n,horizon,'0.2']
            other=index[n[:-1]+'f',horizon,'0.2'] if n.endswith('c') else index[n,horizon,'0.1']
            precision.append(dict(case=n,stop=horizon,test='between_grids' if n.endswith('c') else 'fine_cadence',
               **{k:round(float(other[k])-float(row[k]),5) if row[k]!='' and other[k]!='' else '' for k in ['join','first','joined','duration','recurrence','recovery','first_return','unknown']}))
        flat.append(dict(**numeric,**{k:obs[k] for k in ['family','mesh','work','logJ','logA','netA','tvA']},
                        **{f'{k}{t}':index[n,t,'0.2'][k] for t in (180,240) for k in ['join','first','duration','first_return','joined','recurrence','recovery','recovery_t','first_censored','min_wall','wall','end_state','unknown']}))
    for end in [180,240]:
        for m,s in [('c','0.2'),('f','0.2'),('f','0.1')]:
            q=[p for p in paths if int(p['stop'])==end and p['step']==s and p['mesh']==m]
            assert len(q)*2==len(z)
            clean=[r for r in q if ok(r,'join')]
            a=[p for p in clean if p['join']=='1']
            totals.append(dict(stop=end,mesh=m,step=s,total=len(q),families=len(q)//2,
                wall=sum(int(x['wall']) for x in q),unknown=sum(float(p['unknown'])>0 for p in q),min_wall=min(float(p['min_wall']) for p in q),
                resolved=len(clean),joins=len(a),returns=sum(x['first_return']!='' for x in a),
                censored=sum(int(x['first_censored']) for x in a),eligible_recurrence=sum(x['recurrence']!='' for x in a),
                recurrent=sum(x['recurrence']=='1' for x in a),eligible_recovery=sum(x['recovery']!='' for x in a),sustained=sum(x['recovery']=='1' for x in a),
                final_separate=sum(x['end_state']=='separate' for x in q),mean_joined=np.mean([float(p['joined']) for p in q if ok(p,'joined')]) if any(ok(p,'joined') for p in q) else ''))
    ranks=read(d/'rank.csv')
    for (t,rule,k),rows in itertools.groupby(sorted(ranks,key=lambda x:(x['stop'],x['rule'],x['target'])),key=lambda x:(x['stop'],x['rule'],x['target'])):
        rows=list(rows);g=[p for p in rows if p['eligible']=='1']
        v=[p for p in g if p['correct']!='']
        w=[p for p in v if p['larger_than_grid_shift']=='1']
        matched.append(dict(stop=t,rule=rule,target=k,eligible=len(g),same_predictor_order=sum(p['predictor_agrees']=='1' for p in g),
                   response_diff_both=sum(p['at_least_step']=='1' for p in g),
                   scored=len(v),correct=sum(int(p['correct']) for p in v),
                   above_grid=len(w),correct_above_grid=sum(int(p['correct']) for p in w)))
    for key,val in [('forecast_check',maps),('cohort',totals),('matched',matched),('precision',precision),('paired_paths',flat)]:
        write(d/(key+'.csv'),val)
if __name__=='__main__':runchecks(Path(sys.argv[1]) if len(sys.argv)>1 else S,not os.environ.get('FRESH'))
