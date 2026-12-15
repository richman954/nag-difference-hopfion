"""Prespecified grouped prediction comparisons. All transformations fit on training parents."""
from measures import *
from collections import Counter
from pathlib import Path
from argparse import ArgumentParser
B=['gap','invgap','curvature','radius','axial','lateral','speed','closing','projection']
POOL=['gap','radius','curvature','closing','speed','logJ','lab35_net','rel35_net','rel35_in','rel35_out']
def table(dest,rows):
    def fmt(v):
        if isinstance(v,(float,np.floating)):return round(float(v),10) if np.isfinite(v) else ''
        return v
    write(dest,[{k:fmt(v) for k,v in r.items()} for r in rows])
def fmat(obs,cols):
    return np.array([[float(r[k]) for k in cols] for r in obs])
def labels(obs,which='outcome'):
    return np.array([{'first_gap':1.,'no_gap':0.,'unresolved':np.nan}[read(R/(r['case']+'_outcome.csv'))[0][which]] for r in obs])
def meta(obs):
    fam=np.array([v['parent'] for v in obs]); folds=np.array([((int(v['sector'])+1)//2)%4 for v in obs])
    return fam,folds
def weight(g):
    names,ix,n=np.unique(g,return_inverse=True,return_counts=True)
    return 1/(n[ix]*len(n))
def fit(x,y,g,q,alpha=.25):
    assert np.isfinite(y).all() and len(y)
    w=weight(g);b=w@y
    if x.shape[1]==0:return np.full(len(q),b)
    mu=w@x
    sd=np.sqrt(w@((x-mu)**2)).clip(1e-10)
    z=(x-mu)/sd
    left=z.T*w
    coef=np.linalg.solve(left@z+alpha*np.eye(x.shape[1]),left@(y-b))
    return np.clip(b+(q-mu)@(coef/sd),0.,1.)
def cross(x,y,fam,folds,alpha=.25):
    p=np.full(len(y),np.nan)
    for k in np.unique(folds):
        test=folds==k;keep=(~test)&np.isfinite(y)
        assert not set(fam[keep])&set(fam[test])
        p[test]=fit(x[keep],y[keep],fam[keep],x[test],alpha)
    return p
def per_parent(loss,fam):
    names=np.unique(fam)
    return names,np.array([np.nanmean(loss[fam==n]) if np.isfinite(loss[fam==n]).any() else np.nan for n in names])
def avg(loss,fam):
    ok=np.isfinite(loss)
    return float(weight(fam[ok])@loss[ok]) if ok.any() else np.nan
def definitions():
    m={'frequency':[],'gap':['gap'],'gap_closing':['gap','closing'],'geometry':B[:6],'B':B,'B_core':B+['logJ','logsv']}
    for f in ['lab','rel']:
        for radius in (15,25,35,45):
            key=f+str(radius)
            for kind in ['net','in','out','gross','both']:
                m[key+'_'+kind]=B+([key+'_'+kind] if kind!='both' else [key+'_in',key+'_out'])
            m['angular'+str(radius)]=B+['angular'+str(radius)]
    m['both_frames']=B+['lab35_net','rel35_net']
    m['rel_all_net']=B+[f'rel{j}_net' for j in (15,25,35,45)]
    m['lab_all_net']=B+[f'lab{j}_net' for j in (15,25,35,45)]
    m['rel_all_both']=B+[f'rel{j}_{k}' for j in (15,25,35,45) for k in ('in','out')]
    for f in ['lab','rel']:
        for k in ['net','in','out','both']:
            m['lo_'+f+'35_'+k]=B+['lo_'+a for a in m[f+'35_'+k][len(B):]]
    return m
def nested(obs,y):
    """Inner selection never inspects held-out labels. No refit on test sector."""
    fam,folds=meta(obs); data=fmat(obs,POOL)
    pred={s:np.full(len(obs),np.nan) for s in ['one','two','three','compact']}
    selected=[]; ranks=[]
    for k in np.unique(folds):
        test=folds==k; train=(~test)&np.isfinite(y)
        assert not set(fam[test])&set(fam[train])
        scores={}
        for length in [1,2,3]:
            for cols in itertools.combinations(range(len(POOL)),length):
                z=data[train][:,cols]
                p=cross(z,y[train],fam[train],folds[train])
                scores[cols]=avg((p-y[train])**2,fam[train])
                ranks.append(dict(fold=k,size=length,features='+'.join(POOL[i] for i in cols),inner_loss=scores[cols]))
        best=min(scores.values())
        for count,key in enumerate(pred,1):
            if key=='compact':
                cols=min((a for a in scores if scores[a]<=best+.01),key=lambda c:(len(c),scores[c],c))
            else:cols=min((a for a in scores if len(a)==count),key=lambda c:(scores[c],c))
            pred[key][test]=fit(data[train][:,cols],y[train],fam[train],data[test][:,cols])
            selected.append(dict(fold=k,size=key,features='+'.join(POOL[i] for i in cols),inner_loss=scores[cols],
                test_loss=avg((y[test]-pred[key][test])**2,fam[test])))
    return pred,selected,ranks
def hist_matrix(obs):
    # parent, time, inward/outward
    return fmat(obs,[f'rel35_{direction}_t{t}' for t in range(0,48,8) for direction in ['in','out']]).reshape(len(obs),6,2)
def permute(h,fam,rep):
    rng=np.random.default_rng([214506,rep])
    names,idx=np.unique(fam,return_inverse=True)
    orders=np.stack([rng.permutation(6) for g in names])[idx]
    return np.take_along_axis(h,orders[:,:,None],1)
def history(obs,y):
    fam,folds=meta(obs)
    z=hist_matrix(obs)
    x=fmat(obs,definitions()['rel35_both'])
    def go(h):return cross(np.column_stack((x,h.reshape(len(y),-1))),y,fam,folds)
    allpred={'B':cross(x[:,:len(B)],y,fam,folds),'instant':cross(x,y,fam,folds),
        'past_means':go(z.mean(1)),'ordered':go(z)}
    loss={k:(v-y)**2 for k,v in allpred.items()}
    seq=[]
    for rep in range(199):
        seq.append((go(permute(z,fam,rep))-y)**2)
    loss['shuffled']=np.mean(seq,axis=0)
    return allpred,loss,[dict(rep=i,Brier=avg(l,fam)) for i,l in enumerate(seq)]
def summary(L,fam,folds):
    return [dict(method=k,Brier=avg(v,fam),**{f'fold{i}':avg(v[folds==i],fam[folds==i]) for i in np.unique(folds)}) for k,v in L.items()]
def differences(pairs,L,fam):
    rows=[]
    for a,b in pairs:
        ids,delta=per_parent(L[b]-L[a],fam)
        ok=np.isfinite(delta);delta=delta[ok];ids=ids[ok]
        rng=np.random.default_rng(70915)
        fold=np.array([((int(s[1])+1)//2)%4 for s in ids])
        draws=np.hstack([rng.choice(delta[fold==k],size=(10000,(fold==k).sum())) for k in np.unique(fold)])
        lo,hi=np.quantile(draws.mean(1),[.025,.975])
        rows.append(dict(model=a,reference=b,improvement=delta.mean(),p025=lo,p975=hi,
            folds_won=sum(delta[fold==k].mean()>0 for k in np.unique(fold)),
            parents_better=sum(delta>1e-10),parents_worse=sum(delta< -1e-10)))
    return rows
def assemble(dest):
    dest.mkdir(exist_ok=True,parents=True)
    obs=read(R/'present.csv')
    y=labels(obs)
    fam,fold=meta(obs)
    good={r['parent'] for r in read(R/'matching.csv') if int(r['matched'])==1}
    ids=np.isin(fam,list(good)); ym=y[ids]
    # Pairs need both endpoint labels for a matched analysis
    if not np.all(np.isfinite(ym)):
        ids=ids&~np.isin(fam,fam[~np.isfinite(y)]);ym=y[ids]
    sub=[r for r,m in zip(obs,ids) if m]
    fm,fom=meta(sub)
    hp,hl,perms=history(sub,ym)
    table(dest/'shuffles.csv',perms)
    table(dest/'history.csv',summary(hl,fm,fom))
    table(dest/'history_differences.csv',differences([('ordered','instant'),('ordered','past_means'),('ordered','shuffled'),('past_means','instant')],hl,fm))
    cp,selection,ranks=nested(obs,y)
    table(dest/'subsets.csv',ranks)
    table(dest/'selection.csv',selection)
    preds={k:cross(fmat(obs,c),y,fam,fold) for k,c in definitions().items()}
    preds.update(cp)
    loss={k:(v-y)**2 for k,v in preds.items()}
    table(dest/'main.csv',summary(loss,fam,fold))
    table(dest/'differences.csv',differences([('rel35_net','lab35_net'),('rel35_net','B'),('lab35_net','B'),
        ('rel35_both','B'),('rel35_in','rel35_out'),('compact','B'),('gap','B'),('rel_all_net','B')],loss,fam))
    forecasts=[];mi=0
    for i,r in enumerate(obs):
        out=read(R/(r['case']+'_outcome.csv'))[0]
        row=dict(case=r['case'],background=fam[i],degrees=r['degrees'],fold=fold[i],matched=int(ids[i]),
            t140=out['v140'],outcome=out['outcome'],join_time=out['time'],gap=r['gap'],closing=r['closing'],
            **{'score_'+k:v[i] for k,v in preds.items()},
            **{'hist_'+k:v[mi] if ids[i] else np.nan for k,v in hp.items()})
        forecasts.append(row);mi+=int(ids[i])
    table(dest/'forecasts.csv',forecasts)
    sensitivity=[]
    for key in ['B','rel35_net','lab35_net','rel35_both','gap','gap_closing','rel_all_net','rel_all_both']:
        for code,alt,pen in [('hold_one_angle',np.array([int(r['sector']) for r in obs]),.25),('penalty05',fold,.05),('penalty1',fold,1.)]:
            p=cross(fmat(obs,definitions()[key]),y,fam,alt,pen)
            sensitivity.append(dict(method=key,test=code,Brier=avg((p-y)**2,fam)))
    table(dest/'sensitivity.csv',sensitivity)
    print('Runs',Counter(r['outcome'] for r in forecasts),'fold sizes',Counter(fold))
    print('Opposite outcomes among matched pairs',sum(len(set(ym[fm==g]))==2 for g in np.unique(fm)))
    print('Selected',[(q['fold'],q['features']) for q in selection if q['size']=='compact'])
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--dest',type=Path,default=S)
    assemble(parser.parse_args().dest)
