"""Aggregate paired forecasts without pooling grid repeats or correlated arms."""
from forecast import *
from collections import defaultdict
import itertools
def actual(r,stop=180,stride=2):
    n=r['case']
    s,e=evaluate(n,read(R/(n+'_trace.csv')),stop,stride)
    return dict(family=r['family'],mesh=r['mesh'],level=r['level'],**s),e
def ok(x,key):
    return int(x['wall'])==0 and float(x['unknown'])==0 and x[key]!=''
def losses(outcomes,preds,mesh):
    groups=defaultdict(list);index={r['case']:r for r in outcomes}
    for p in preds:
        n=p['case'];task=p['target'];k=task.split('_')[0]
        if n not in index or not ok(index[n],k):continue
        r=index[n];y=float(r[k]);isbin=bounds[task][1]==1
        row=dict(mesh=mesh,case=n,family=p['family'],target=task,truth=y)
        groups[task].append(dict(**row,**{m:abs(float(p[m])-y)**(2 if isbin else 1) for m in models}))
    totals=[];individual=[];jack=[]
    for task in bounds:
        g=groups[task];individual+=g
        fam=sorted(set(x['family'] for x in g));n=len(fam)
        values={m:[np.mean([x[m] for x in g if x['family']==f]) for f in fam] for m in models}
        y=[x['truth'] for x in g]
        overall={k:np.mean(v) if n else '' for k,v in values.items()}
        effects={}
        for key,base,new in [('A','J','JA'),('history','J_history','JA_history')]:
            dx=np.array(values[new])-np.array(values[base])
            swap='';lo=hi=''
            if n and n<=12:
                signs=np.array(list(itertools.product([-1,1],repeat=n)))
                swap=float(np.mean(np.abs(signs@dx)>=abs(sum(dx))-1e-12))
            if n>1:
                jk=(sum(dx)-dx)/(n-1)
                lo,hi=min(jk),max(jk)
                for i,f in enumerate(fam):jack.append(dict(mesh=mesh,target=task,test=key,family=f,delta=dx[i],without=jk[i]))
            effects.update({key+'_delta':dx.mean() if n else '',key+'_wins':int(sum(dx < -1e-10)),key+'_lo':lo,key+'_hi':hi,key+'_swap':swap})
        totals.append(dict(mesh=mesh,target=task,n=len(g),families=n,metric='Brier' if bounds[task][1]==1 else 'MAE',
              positive=int(sum(y)) if bounds[task][1]==1 else '',varied=int(len(set(y))>1),**overall,**effects))
    return totals,individual,jack
def rankrows(features,tracked,outcomes):
    idx={x['case']:x for x in outcomes}
    ctr={x['case']:x for x in tracked if float(x['threshold'])==.005}
    rules=['logA','netA','tvA','minus_logJ','count','fraction']
    targets={'join':1,'first':-1,'joined':1,'duration':1,'recurrence':1,'recovery':-1}
    out=[]
    for z in features:
        n=z['case'];c=ctr[n]
        z.update(minus_logJ=-float(z['logJ']),count=c['n_all_hidden'],
            fraction=float(c['n_all_hidden'])/float(c['n_all_restored']) if c['n_all_restored'] and float(c['n_all_restored']) else '')
    for i in range(0,len(features),4):
        a,b,c,d=features[i:i+4]
        if any(z['case'] not in idx for z in [a,b,c,d]):continue
        assert (a['case'][2],b['case'][2],a['mesh'],c['mesh'])==('p','m','c','f')
        for name in rules:
            def sub(x,y):return float(x[name])-float(y[name]) if x[name]!='' and y[name]!='' else ''
            dc,df=sub(a,b),sub(c,d)
            if '' in (dc,df):continue
            for k,sgn in targets.items():
                x,y,u,v=[idx[z['case']] for z in (a,b,c,d)]
                good=all(ok(j,k) for j in (x,y,u,v))
                yc=yf=dg=spread=''
                if good:
                    yc=round(float(x[k])-float(y[k]),6);yf=round(float(u[k])-float(v[k]),6)
                    dg=max(abs(float(x[k])-float(u[k])),abs(float(y[k])-float(v[k])))
                    spread=int(min(abs(yc),abs(yf))>dg+1e-8)
                pred=int(dc*df>0)
                consistent=int(good and yc*yf>0)
                enough=int(consistent and min(abs(yc),abs(yf))>=.2)
                hit=int(dc*sgn*yc>0) if pred and enough else ''
                out.append(dict(family=a['family'],stop=x['stop'],rule=name,target=k,dc=dc,df=df,predictor_agrees=pred,
                    delta_c=yc,delta_f=yf,eligible=int(good),response_agrees=consistent,at_least_step=enough,correct=hit,
                    max_grid_shift=dg,larger_than_grid_shift=spread))
    return out
def main(dest):
    features=read(R/'features.csv');tracked=read(R/'tracked.csv');preds=read(R/'forecasts.csv')
    summaries=[];intervals=[];scores=[];detail=[];jack=[];rank=[]
    tr=[r for r in read(R/'training.csv') if not int(r['transfer'])]
    def collect(a,b,m):
        u,v,w=losses(a,b,m);scores.extend(u);detail.extend(v);jack.extend(w)
    collect(tr,read(R/'crossval.csv'),'historical')
    for stop in [180,240]:
        common=[]
        for r in features:
            for step in ([2,1] if r['mesh']=='f' else [2]):
                z,q=actual(r,stop,step);summaries.append(z);intervals.extend(q)
                if step==2:common.append(z)
        rank.extend(rankrows(features,tracked,common))
        if stop==180:
            for mesh in ('c','f','native_f'):
                rows=[r for r in summaries if r['mesh']==mesh[-1] and r['step']==(.1 if mesh=='native_f' else .2)]
                collect(rows,preds,mesh)
    for name,table in [('outcomes',summaries),('intervals',intervals),('scores',scores),('errors',detail),('influence',jack),('rank',rank)]:
        write(dest/(name+'.csv'),table)
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else S)
