"""Supplementary checks of transfer, numerical sensitivity, interventions and individual pairs."""
from analysis import *
import time
def outcomes_file(n):return read(R/(n+'_outcome.csv'))[0]
def models_on_training(train,y):
    fam,folds=meta(train)
    scores={}
    for i in range(1,4):
        for c in itertools.combinations(POOL,i):
            p=cross(fmat(train,c),y,fam,folds)
            scores[c]=avg((p-y)**2,fam)
    best=min(scores.values())
    chosen=min((c for c in scores if scores[c]<=best+.01),key=lambda c:(len(c),scores[c]))
    return chosen
def evaluate_new(early=False):
    obs=read(R/'present.csv'); y=labels(obs)
    fam,folds=meta(obs)
    current=read(R/'external_present.csv')
    fixed=['frequency','B','gap','gap_closing','lab35_net','rel35_net','rel35_in','rel35_out','rel35_both','lab35_both','angular35','rel_all_net']
    compact=models_on_training(obs,y)
    cols={k:definitions()[k] for k in fixed}
    cols['compact']=compact
    predictions=[dict(case=q['case'],degrees=q['degrees'],selection='+'.join(compact)) for q in current]
    ok=np.isfinite(y)
    for key,subset in cols.items():
        p=fit(fmat(obs,subset)[ok],y[ok],fam[ok],fmat(current,subset))
        for row,value in zip(predictions,p):row[key]=value
    return predictions,cols
def freeze():
    assert not any((R/(r['case']+'_outcome.csv')).exists() for r in read(R/'external_present.csv'))
    records,cols=evaluate_new()
    table(R/'external_forecasts.csv',records)
    print('Locked new predictions',cols['compact'])
def transfer(out):
    prior=read(R/'previous.csv')
    new=read(R/'present.csv')
    y=labels(new);py=np.array([float(r['outcome']=='first_gap') for r in prior])
    lines=[]
    a,b=evaluate_new()
    saved=read(R/'external_forecasts.csv')
    for row,z in zip(a,saved,strict=True):
        assert z['case']==row['case'] and z['selection']==row['selection']
        for key in b:assert abs(float(z[key])-row[key])<1e-9
    test=labels(saved)
    for k,c in b.items():
        val=np.array([float(z[k]) for z in saved])
        lines.append(dict(model=k,features='+'.join(c),Brier=np.nanmean((test-val)**2),hits=sum((val>=.5)==test),n=np.isfinite(test).sum()))
    table(out/'new_angles.csv',lines)
    table(out/'new_cases.csv',[dict(**z,observed=outcomes_file(z['case'])['outcome']) for z in saved])
    panel=[]
    for panels,train,tval,evals,actual in [('old_to_cube',prior,py,new,y),('cube_to_old',new,y,prior,py)]:
        f,g=meta(train);ex,_=meta(evals)
        keep=np.isfinite(tval)
        for k in ['frequency','gap','gap_closing','geometry','B','lab35_net','rel35_net','rel35_in','rel35_out','rel35_both','angular35','rel_all_net']:
            cols=definitions()[k]
            pred=fit(fmat(train,cols)[keep],tval[keep],f[keep],fmat(evals,cols))
            panel.append(dict(direction=panels,model=k,Brier=avg((pred-actual)**2,ex),hits=sum((pred>=.5)==actual),n=np.isfinite(actual).sum()))
    table(out/'transfer.csv',panel)
def convergence(out):
    obs=read(R/'present.csv'); y=labels(obs);fam,folds=meta(obs)
    q=read(R/'quadrature.csv')
    val=[]
    for mode in ['lab','rel']:
        for rad in [15,25,35,45]:
            for kind in ['in','out','net','both']:
                col=definitions()[mode+str(rad)+'_'+kind]
                cols=col[len(B):]
                for nt in [12,24,48,96]:
                    a=fmat(q,[s+'_'+str(nt) for s in cols])
                    high=fmat(q,[s+'_96' for s in cols])
                    pred=cross(np.column_stack([fmat(obs,B),a]),y,fam,folds)
                    val.append(dict(frame=mode,radius=rad/10,component=kind,directions=nt,
                        Brier=avg((pred-y)**2,fam),max_diff=abs(a-high).max(),rms_diff=rms(a-high)))
    table(out/'quadrature.csv',val)
    counts=[]
    for f in ['lab','rel']:
        for r in [15,25,35,45]:
            a=fmat(obs,[f+str(r)+'_'+s for s in ['net','in','out']])
            counts.append(dict(frame=f,radius=r/10,n_inward=(a[:,0]<0).sum(),inward=a[:,1].mean(),outward=a[:,2].mean(),
                signed_net=a[:,0].mean(),net_min=a[:,0].min(),net_max=a[:,0].max()))
    table(out/'currents.csv',counts)
    fine=records(True)[0]
    vs=[]
    for r in fine:
        n=r['case'];k=n[:-1]
        ind=next(i for i,q in enumerate(obs) if q['case']==k)
        train=(folds!=folds[ind])&np.isfinite(y)
        x=dict(case=k,old=outcomes_file(k)['outcome'],refined=outcomes_file(n)['outcome'],time=outcomes_file(k)['time'],new_time=outcomes_file(n)['time'])
        for s in ['lab35_net','rel35_net','rel35_in','rel35_out','gap','closing']:
            x[s]=float(obs[ind][s]);x['ref_'+s]=float(r[s])
        for method in ['B','lab35_net','rel35_net','rel35_both','gap']:
            cols=definitions()[method]
            p=fit(fmat(obs,cols)[train],y[train],fam[train],fmat([obs[ind],r],cols))
            x['change_score_'+method]=p[1]-p[0]
        vs.append(x)
    table(out/'mesh.csv',vs)
def challenges(out):
    rows=[]
    paths=sorted(R.glob('G???[48]?[ab]_outcome.csv'))
    planned=[]
    for r,sign,n in names():
        if sign==1 and outcomes_file(n)['outcome']=='first_gap' and len(planned)<4:planned.append(n)
    for file in paths:
        val=read(file)[0]
        n=val['case'];spec=read(R/(n+'_power.csv'))[0]
        before=outcomes_file(spec['parent'])
        rows.append(dict(case=n,selection='planned' if spec['parent'] in planned else 'delayed',source=spec['parent'],
          t=spec['t'],sign=spec['sign'],work=spec['work'],clearance=spec['clearance'],original_join=before['time'],
          after=val['outcome'],new_join=val['time'] if val['outcome']=='first_gap' else '',shift=float(val['time'])-float(before['time']) if val['outcome']=='first_gap' else ''))
    table(out/'challenge.csv',rows)
def pairs(out):
    data=read(R/'present.csv')
    details=[]
    for i,pair in enumerate(read(R/'matching.csv')):
        a,b=data[2*i:2*i+2]
        u,v=outcomes_file(a['case']),outcomes_file(b['case'])
        assert pair['parent']==a['parent']==b['parent']
        details.append(dict(**pair,positive=u['outcome'],negative=v['outcome'],join_p=u['time'],join_m=v['time'],
            net_p=a['rel35_net'],net_m=b['rel35_net'],past_p=np.mean(hist_matrix([a])[0,:,1]-hist_matrix([a])[0,:,0]),
            past_m=np.mean(hist_matrix([b])[0,:,1]-hist_matrix([b])[0,:,0])))
    table(out/'pairs.csv',details)
def supplemental(dest):
    convergence(dest); challenges(dest); pairs(dest);transfer(dest)
if __name__=='__main__':
    if sys.argv[1]=='freeze':freeze()
    else:supplemental(Path(sys.argv[1]))
