"""Recreate the archived eight-path figure without integrating the PDE.

Optional --plot renders the reference figure in a temporary directory. The
source image hash is the PNG listed by the repository's pinned manifest.
"""
from pathlib import Path
from hashlib import sha256
from itertools import product
import argparse, csv, shutil, subprocess, sys, tempfile
import numpy as np

ROOT = Path(__file__).resolve().parent
P = ROOT/'original'
R = P/'records'
MANIFEST = 'ea890fc1632c01af359cabe462c695a56f1b50464460f506c86d021ed619217a'
WINDOW = (np.arange(240)[:,None]+np.arange(30))%240


def rows(f):
    with f.open(newline='') as h:
        return list(csv.DictReader(h))


def save(f, data):
    with f.open('w',newline='') as h:
        w=csv.DictWriter(h, fieldnames=data[0], lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def verify_sources():
    f=P/'SHA256SUMS'
    assert digest(f)==MANIFEST
    expected={P/line[66:]:line[:64] for line in f.read_text().splitlines()}
    for path in P.rglob('*'):
        if path.is_file() and path!=f and '__pycache__' not in path.parts:
            assert digest(path)==expected[path], path
    return expected[P/'pilot.png']


def direct_check(b,data):
    """Recompute gradients directly from t=48 complex patches.

    Evaluate the tensor interpolating polynomial using product-form Lagrange
    weights, then take eigenvalues of the 2x2 gradient Gram matrix.
    """
    with np.load(R/f'{b}_patch.npz',allow_pickle=False) as patch:
        w=patch['w']
        xyz=2*(data['xyz'][48]-[-40,-30,-55])-patch['lower']
    basis=[]; dbasis=[]
    for z in xyz.T:
        vals=[];derivs=[]
        for i in [-1,0,1,2]:
            factors=[(z-j)/(i-j) for j in [-1,0,1,2] if j!=i]
            steps=[2/(i-j) for j in [-1,0,1,2] if j!=i]
            vals.append(np.prod(factors,axis=0))
            derivs.append(sum(steps[k]*factors[(k+1)%3]*factors[(k+2)%3] for k in range(3)))
        basis.append(np.array(vals).T)
        dbasis.append(np.array(derivs).T)
    grad=[]
    for k in range(3):
        weights=basis.copy()
        weights[k]=dbasis[k]
        grad.append(np.einsum('pi,pj,pk,pijk->p',*weights,w))
    grad=np.stack(grad,axis=1)
    D=np.stack([grad.real,grad.imag],axis=1)
    lam=np.linalg.eigvalsh(D@D.transpose(0,2,1))
    residuals=np.abs(np.sqrt(lam[:,0])-data['sv'][48])
    products=np.abs(np.sqrt(lam.prod(1))-data['J'][48])
    assert max(residuals.max(),products.max())<1e-10
    return residuals.max(),products.max()


def interpolate(values,u,tracking):
    """Sensitivity of scalar sampling with the geometric tracking map fixed."""
    logs=np.log(values)
    linear=np.stack([np.interp(row,np.arange(240),z,period=240) for row,z in zip(u,logs)])
    nearest=logs[np.arange(len(u))[:,None],np.rint(u).astype(int)%240]
    return {'cubic_log':tracking.sample(logs,u),'linear_log':linear,'nearest_log':nearest,
            'cubic_raw':np.log(tracking.sample(values,u))}


def main(dest,plot):
    assert __debug__, 'Run without optimization to keep assertions active'
    source_hash=verify_sources()
    sys.path.insert(0,str(P/'model'))
    import tracking
    dest.mkdir(exist_ok=True,parents=True)
    latelabel=[]; curves=rows(R/'curves.csv'); regenerated=[]; sites=[]; stats=[]
    conditions=rows(R/'locked.csv')
    for r in conditions:
        b=r['case']
        angle,offset=list(product([-63.5,-60.5],[-.35,.35]))[int(b[0])-1]
        assert [float(r[k]) for k in ['angle','offset','chirp']]==[angle,offset,.055 if b[1]=='p' else -.055]
        with np.load(R/'raw'/f'{b}_early.npz',allow_pickle=False) as data:
            x=data['xyz']
            assert x.shape==(49,240,3) and np.array_equal(data['t'],np.arange(49))
            assert str(data['state48'])==r['state_digest']
            sv_res,j_res=direct_check(b,data)
            q=tracking.track(x,48)
            z=tracking.sample(np.log(data['J']),q)
            weak=int(z[0][WINDOW].mean(1).argmin())
            dist=np.linalg.norm(x[48,:,None]-data['line48'][None,:],axis=2).min(1)
            np.testing.assert_allclose(dist,data['sep'][48],atol=1e-12,rtol=0)
            near=int(dist[WINDOW].mean(1).argmin())
            assert near==int(r['near'])==225 and weak==int(r['initial'])==106
            win=WINDOW[weak]
            means=z[:,win].mean(1)
            obs=[float(v['weak_arc_logJ']) for v in curves if v['case']==b]
            np.testing.assert_allclose(means,obs,atol=1e-12,rtol=0)
            regenerated.extend(dict(case=b,time=i,weak_arc_logJ=m) for i,m in enumerate(means))
            J=interpolate(data['J'],q[:,win],tracking)
            sigma=interpolate(data['sv'],q[:,win],tracking)
        late=np.load(R/f'{b}_late.npy',allow_pickle=False)
        assert late.shape==(4,240)
        lateavg=(np.array([1,2,2,1])@late)/6
        peak=int(lateavg[WINDOW].mean(1).argmin())
        assert peak==int(rows(R/f'{b}140.csv')[0]['peak'])
        latelabel.append(peak)
        shifts={k:(J[k][-3:]-J[k][0],sigma[k][-3:]-sigma[k][0]) for k in J}
        dj,ds=shifts['cubic_log']
        for i,label in enumerate(win):
            for t in range(3):
                sites.append(dict(case=b,label=label,t=t+46,J_ratio=np.exp(dj[t,i]),
                  smaller_ratio=np.exp(ds[t,i]),larger_ratio=np.exp(dj[t,i]-ds[t,i]),
                  anisotropy_ratio=np.exp(dj[t,i]-2*ds[t,i]),
                  smaller_down_all_methods=int(all(u[1][t,i]<0 for u in shifts.values()))))
        for method,(dj,ds) in shifts.items():
            err=abs((near-peak+120)%240-120)
            stats.append(dict(case=b,method=method,weak=weak,near=near,peak=peak,error=err,hit=int(err<=15),
               trough=np.argmin(means[1:39])+1,drop=means[0]-means[1:39].min(),J_above_all=(dj.min(0)>0).sum(),
               smaller_above_all=(ds.min(0)>0).sum(),smaller_below_all=(ds.max(0)<0).sum(),
               smaller_below_48=(ds[2]<0).sum(),larger_above_all=((dj-ds).min(0)>0).sum(),
               anisotropy_above_all=((dj-2*ds).min(0)>0).sum(),worst_smaller_ratio=np.exp(ds.min()),
               max_J_patch_error=j_res,max_smaller_patch_error=sv_res))
    assert latelabel==[190,191,219,218,219,219,224,225]
    save(dest/'pilot_summary.csv',stats)
    save(dest/'pilot_labels.csv',sites)
    for method in J:
        group=[v for v in stats if v['method']==method]
        print(method,{k:int(sum(v[k] for v in group)) for k in ['hit','J_above_all','smaller_above_all','smaller_below_all','smaller_below_48','larger_above_all','anisotropy_above_all']})
    if plot:
        with tempfile.TemporaryDirectory() as d:
            u=Path(d);(u/'records').mkdir()
            shutil.copyfile(P/'plot.py',u/'plot.py')
            save(u/'records/curves.csv',regenerated)
            for b,peak in zip(conditions,latelabel):
                save(u/'records'/(b['case']+'140.csv'),[dict(peak=peak)])
            subprocess.run([sys.executable,'-B',str(u/'plot.py')],check=True)
            got=digest(u/'pilot.png')
            print('Regenerated PNG',got,'archive',source_hash)
            assert got==source_hash, 'Check Matplotlib version, backend and fonts.'


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('dest',nargs='?',type=Path,default=ROOT)
    cli.add_argument('--plot',action='store_true')
    args=cli.parse_args()
    main(args.dest,args.plot)
