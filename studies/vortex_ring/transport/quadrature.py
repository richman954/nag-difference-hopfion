"""Recheck sidewall sampling at t=48 and import the prior panel's measured values."""
from analysis import *
from observe import sampletube, norm, unit, dot, stencil, eg
from scipy.spatial import cKDTree
def finer(field,x,v,h,r):
    a=np.roll(x,-8,0)-x; b=x-np.roll(x,8,0)
    tang=unit(a+b)
    cv=2*(unit(a)-unit(b))/(norm(a)+norm(b))[:,None]
    u=unit(np.cross(tang,[1.,0,0]));w=np.cross(tang,u)
    phis=np.arange(96)*np.pi/48
    directions=np.cos(phis)[None,:,None]*u[:,None,:]+np.sin(phis)[None,:,None]*w[:,None,:]
    assert len(x)==240
    return cv,directions
def compressed(field,x,v,ids,h,r):
    cv,allnorm=finer(field,x,v,h,r)
    n=allnorm[ids]
    points=(x[ids,None,:]+r*n).reshape(-1,3)
    _,lo,c=stencil(field,points,h)
    f,d=eg.interp(c.reshape(len(points),4,4,4),(points-eg.origin)/h-lo,h)
    lab=dot((f.conj()[:,None]*d).imag,n.reshape(-1,3)).reshape(len(ids),96)
    relative=lab-abs(f.reshape(lab.shape))**2*dot(n,v[ids,None,:])
    amt=1-r*dot(cv[ids,None,:],n)
    assert amt.min()>0
    vals={}
    for step in [1,2,4,8]:
        for mode,j in [('lab',lab),('rel',relative)]:
            a=(j*amt)[:,::step]
            vals[f'{mode}{int(10*r)}_in_{96//step}']=np.maximum(-a,0).mean()
            vals[f'{mode}{int(10*r)}_out_{96//step}']=np.maximum(a,0).mean()
            vals[f'{mode}{int(10*r)}_net_{96//step}']=a.mean()
    return vals
def refine():
    rows=[]
    for o in read(R/'present.csv'):
        case=o['case'];row={'case':case}
        with np.load(R/(case+'_motion.npz')) as d:
            x=d['x'];v=d['v'][:240]
        _,field=energy.load(W/case/'state.bin',H)
        ids=(np.arange(30)+int(o['start']))%240
        for r in [1.5,2.5,3.5,4.5]:
            values=compressed(field,x,v,ids,H,r)
            for k,z in values.items():
                if k.endswith('_24'):assert abs(float(o[k[:-3]])-z)<1.e-10
                if k.endswith('_12'):assert abs(float(o['lo_'+k[:-3]])-z)<1.e-10
            row.update(values)
        rows.append(row)
    write(R/'quadrature.csv',rows)
def previous(directory):
    root=Path(directory);data=[]
    for case in read(root/'scores/cases.csv'):
        if int(case['fine']):continue
        n=case['case'];st=root/'states'/n/'state.bin'
        with np.load(root/'records'/(n+'_early.npz')) as z:
            assert sha(st)==str(z['digest'])
            x,l,v=z['x'],z['line'],z['v']
            j=z['logj'][-1];s=z['sv']
        field=np.fromfile(st,dtype=np.float32).reshape(2,127,106,128)[...,1:114]
        gaps,k=cKDTree(l).query(x)
        dr=l[k]-x;rel=v[:240]-v[240:][k]
        a=np.roll(x,-8,0)-x; b=x-np.roll(x,8,0)
        cv=2*norm(np.cross(a,b))/(norm(a)*norm(b)*norm(a+b))
        idx=(np.arange(240)[:,None]+np.arange(30))%240
        ii=gaps[idx].mean(1).argmin();ids=idx[ii]
        assert ii==int(case['nearest48'])
        q=dict(case=n,parent=n[:4],sector=int(n[1]),outcome=case['outcome'],digest=sha(st))
        for k,val in zip(B+['logJ','logsv'],[gaps,1/gaps,cv,norm(x-x.mean(0)),abs(dr[:,0]),norm(dr[:,1:]),norm(v[:240]),(rel*dr).sum(1)/gaps,norm(dr-50*rel),j,np.log(s)]):
            q[k]=val[ids].mean()
        for r in [1.5,2.5,3.5,4.5]:
            split,_,ang,rho,margin=sampletube(field,x,v[:240],H,r)
            key=str(int(10*r))
            for i,mode in enumerate(['lab','rel']):
                a,b=split[ids,i,:].mean(0)
                for suf,val in zip(('in','out','net','gross'),[a,b,b-a,b+a]):q[mode+key+'_'+suf]=val
            q['angular'+key]=ang[ids,0].mean()
        data.append(q)
    write(R/'previous.csv',data)
if __name__=='__main__':
    if len(sys.argv)==2:previous(sys.argv[1])
    else:refine()
