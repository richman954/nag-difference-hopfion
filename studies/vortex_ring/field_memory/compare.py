"""Replay paired out-of-sector evaluation on saved numerical measurements."""
from simulate import R, P, read, write, designs
from predictors import *
from outcomes import codes
from pathlib import Path
from collections import Counter
from argparse import ArgumentParser
def table(path,rows):
    write(path,[{k:('' if not np.isfinite(v) else round(float(v),10)) if isinstance(v,(float,np.floating)) else v for k,v in r.items()} for r in rows])
def load_data(fine=True):
    names=codes() if fine else [r['case'] for r in designs()]
    rows=[read(R/(n+'_result.csv'))[0] for n in names]
    features=[];diag=[]
    for n,r in zip(names,rows):
        with np.load(R/(n+'_early.npz')) as z:
            f=extract(z)
            features.append(f)
            hist=f[-1]
            weak=hist[0].argmin()
            first=hist[:,weak]
            ymin=first[1:39].min()
            depth=first[0]-ymin
            site=f[0][:,0].argmin()
            diag.append(dict(**r,parent=n[:4],sector=int(n[1]),fine=int(n.endswith('f')),E0=float(z['E0']),
                weak=weak,nearest48=site,depth=depth,recovered=int(depth>=.02 and first[-3:].min()-ymin>=.8*depth),
                net=first[-1]-first[0],TV=abs(np.diff(first)).sum(),gap48=f[0][site,0],proj48=f[1][site,2]))
    features=tuple(np.stack(z) for z in zip(*features))
    parents=np.array([r['parent'] for r in diag])
    sectors=np.array([r['sector'] for r in diag])
    ref=np.array([bool(r['fine']) for r in diag])
    def targets(col):
        return np.array([[float(r['late'] or 'nan'),{'unresolved':np.nan,'first_gap':1.,'no_gap':0.}[r[col]]] for r in diag])
    return diag,features,parents,sectors,ref,targets('outcome'),targets('primary')
def familymeans(x,fam,keep):
    out=[]; ids=np.unique(fam[keep])
    for g in ids:
        z=x[(fam==g)&keep]
        out.append(np.nansum(z,0)/np.maximum(np.isfinite(z).sum(0),1).astype(float))
        out[-1][~np.isfinite(z).any(0)]=np.nan
    return ids,np.array(out)
def bymetric(vals):
    return dict(zip(['MAE','hit','Brier'],vals))
def evaluate(dest,fine=True,nperm=199,nlevel=49):
    dest.mkdir(exist_ok=True,parents=True)
    info,features,fam,sector,ref,y,y140=load_data(fine)
    base=~ref
    table(dest/'cases.csv',info)
    print(len(info),'including',ref.sum(),'refinements')
    print('140',Counter(r['primary'] for r in info if not r['fine']),'resolved extended',Counter(r['outcome'] for r in info if not r['fine']))
    raw=models(features)
    near=features[0][:,:,0].argmin(1)
    def run(x,label=y,penalty=.25):
        return predict(x,near,label,fam,sector,ref,penalty)
    preds=baseline(near,y,fam,sector,ref)
    preds.update({k:run(X) for k,X in raw.items()})
    loss={k:losses(v,y) for k,v in preds.items()}
    order_losses=[]
    ids,par=familymeans(loss['D'],fam,base)
    par_s=np.array([int(n[1]) for n in ids])
    def summary(a):
        return np.nanmean(familymeans(a,fam,base)[1],0)
    for mode,count,key in [('increments',nperm,'D_shuffle'),('levels',nlevel,'D_levels')]:
        permutations=[]
        for rep in range(count):
            delta=shuffle(features[-1],fam,rep,mode)
            h=hist_features(delta)
            x=join(raw['C'],*h)
            v=losses(run(x),y)
            order_losses.append(dict(mode=mode,rep=rep,**bymetric(summary(v))))
            permutations.append(v)
        loss[key]=np.mean(permutations,axis=0)
    table(dest/'shuffles.csv',order_losses)
    results=[]; sectors=[]; predictions=[]
    for key,arr in loss.items():
        score=summary(arr)
        print(key,score)
        results.append(dict(method=key,**bymetric(score)))
        for s in range(4):
            z=familymeans(arr,fam,base&(sector==s))[1]
            sectors.append(dict(method=key,sector=s,**bymetric(np.nanmean(z,0))))
        for i,r in enumerate(info):
            pred=preds[key][i] if key in preds else [np.nan,np.nan]
            predictions.append(dict(method=key,case=r['case'],location=pred[0],probability=pred[1],**bymetric(arr[i])))
    table(dest/'metrics.csv',results)
    table(dest/'sectors.csv',sectors)
    table(dest/'predictions.csv',predictions)
    # Fixed held-out predictions, no resampling of training sets.
    g=np.random.default_rng(660841)
    draws=np.hstack([g.choice(np.flatnonzero(par_s==s),size=(10000,(par_s==s).sum())) for s in range(4)])
    paired=[]
    for k,k0 in [('D','C'),('D','Cboth'),('D','D_shuffle'),('D','D_levels'),('C','B'),('B','A'),('Ahist','A'),('Bhist','B'),('Dinner','Cinner'),('D','A'),('D','Nearest'),('D','TrainConstant')]:
        a=familymeans(loss[k0]-loss[k],fam,base)[1]
        for j,col in [(0,'MAE'),(2,'Brier')]:
            v=a[:,j]
            lo,hi=np.nanpercentile(np.nanmean(v[draws],1),[2.5,97.5])
            paired.append(dict(model=k,comparator=k0,loss=col,improvement=np.nanmean(v),p025=lo,p975=hi,
                    wins=(v>1.e-12).sum(),ties=(abs(v)<=1e-12).sum(),losses=(v< -1.e-12).sum(),
                    sectors_better=sum(np.nanmean(v[par_s==s])>0 for s in range(4))))
    table(dest/'paired.csv',paired)
    # Additional robustness checks, informational only.
    extra=[]
    for cutoff,yy,penalty in [('through140',y140,.25),('less_penalty',y,.05),('more_penalty',y,1.)]:
        for k in ['A','B','C','D','Cboth']:
            extra.append(dict(check=cutoff,model=k,**bymetric(summary(losses(run(raw[k],yy,penalty),yy)))))
    table(dest/'sensitivity.csv',extra)
    pairs=[]
    for i,r in enumerate(info):
        if len(r['case'])<5:continue
        j=next(u for u,p in enumerate(info) if p['case']==r['parent'])
        pairs.append(dict(kind='mesh' if ref[i] else 'phase',first=fam[i],second=r['case'],
            gap48_diff=r['gap48']-info[j]['gap48'],E0_diff=r['E0']-info[j]['E0'],
            delta_net=r['net']-info[j]['net'],delta_TV=r['TV']-info[j]['TV'],
            location_difference=err(y[i,0],y[j,0]),outcomes=info[j]['outcome']+'/'+r['outcome'],
            **{k+'_move':err(v[i,0],v[j,0]) for k,v in preds.items() if k in ['A','B','C','D']},
            **{k+'_prob_change':v[i,1]-v[j,1] for k,v in preds.items() if k in ['A','B','C','D']}))
    table(dest/'pairs.csv',pairs)
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--dest',type=Path,default=P/'scores')
    ap.add_argument('--primary-only',action='store_true')
    args=ap.parse_args()
    evaluate(args.dest,not args.primary_only)
