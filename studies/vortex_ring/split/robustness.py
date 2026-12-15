"""Post hoc finite-sampling checks. No parameter selection."""
from assess import *
from scipy.integrate import simpson

def panel(base,folder):
    allrows=[];qual=[];data={}
    for arm in ARMS:
        c=base+arm
        with np.load(folder/(c+'.npz')) as d:
            a=dict(d)
        m=json.loads((folder/(c+'.json')).read_text())
        D,signed,parts=trace(a,m)
        data[arm]=D
        active=[]
        for surf in ('moving','common'):
            v=net(a,surf)
            if arm=='U':
                if surf=='moving':original=v
                np.testing.assert_allclose(v,original)
            for cut in (0,2e-5):
                good=(v>cut)&(v-original>cut)
                if cut:active.append(good)
        both=active[0]&active[1]
        lengths=[longest(a['ft'],both[:,i])[2] for i in range(3)]
        qual.append(dict(code=c,strict_W=lengths[0],strict_N=lengths[1],strict_A=lengths[2],
                         strict_both=longest(a['ft'],both[:,:2].all(1))[2]))
    for ref in 'UWA':
        d=data['S']-data[ref]
        y=d[60:].mean(1);t=np.arange(60,81)
        cp=np.r_[0.,np.cumsum(.5*(y[:-1]+y[1:]))]
        diffs=area(d,60,80)
        harm=area(d.clip(0),60,80).mean()
        relief=area((-d).clip(0),60,80).mean()
        assert abs(harm-relief-cp[-1])<1e-10
        y0=y[::2];ymid=y[1::2]
        allrows.append(dict(block=base,reference=ref,delta=cp[-1],positive=harm,avoided=relief,
            cancellation_fraction=1-abs(cp[-1])/(harm+relief),
            simpson=simpson(y,x=t),even=2*np.trapezoid(y0),midpoint=2*ymid.sum(),
            tmax=t[cp.argmax()],max_excess=cp.max(),tmin=t[cp.argmin()],min_excess=cp.min(),
            last=d[-1].mean(),n_higher=int((diffs>0).sum()),highest=float(diffs.max()),lowest=float(diffs.min()),
            W_contrib=diffs[parts['primary']].sum()/240,N_contrib=diffs[parts['secondary']].sum()/240,
            other_contrib=diffs[parts['other']].sum()/240))
    return allrows,qual

if __name__=='__main__':
    r=[];q=[]
    for base in PANEL:
        if '--partial' in sys.argv and not (P/'data'/(base+'A.npz')).exists():continue
        x,y=panel(base,P/'data');r+=x;q+=y
    write(P/'data'/'sensitivity.csv',r);write(P/'data'/'strict_delivery.csv',q)
    for a in r:
        print(a['block'],a['reference'],*[round(a[k],6) for k in ('delta','simpson','even','midpoint','cancellation_fraction')])
