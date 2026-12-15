"""Post-lock audit of how far the inputs transfer beyond the training sample."""
from forecast import *
def check(d):
    tr=read(R/'training.csv');b=read(R/'features.csv')
    out=[]
    for task in ('join','first'):
        a=[r for r in tr if r[task]!='' and not int(r['transfer'])]
        cnt=Counter(v['family'] for v in a);w=np.array([1/len(cnt)/cnt[v['family']] for v in a])
        mat=lambda q:np.array([[float(r[k]) for k in JA] for r in q])
        x=mat(a);y=mat(b);root=np.sqrt(w)
        X=lambda z:np.column_stack((np.ones(len(z)),z[:,:-1]))
        beta=np.linalg.lstsq(X(x)*root[:,None],x[:,-1]*root,rcond=None)[0]
        def ext(z):return np.column_stack((z,z[:,-1]-X(z)@beta))
        u=ext(x);mu=w@u;sd=np.sqrt(w@((u-mu)**2)).clip(1e-9)
        v=(ext(y)-mu)/sd
        for p,t in zip(b,v):
            out.append(dict(case=p['case'],training_set='all' if task=='join' else 'joiners',mesh=p['mesh'],
                    family=p['family'],outside_clip=int(abs(t[-1])>=4),**dict(zip(JA+['residual'],t))))
    write(d/'input_transfer.csv',out)
if __name__=='__main__':check(Path(sys.argv[1]) if len(sys.argv)>1 else S)
