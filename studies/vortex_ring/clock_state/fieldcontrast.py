"""Exploratory present-field check, with no access to outcomes.

After regenerating the selected unforced checkpoints, run from phase/
    . ./env.sh
    python fieldcontrast.py

Use raw/selected.csv and the hashed saved *pre-launch* snapshots. Translate
the closest sampled ring point in each run to a common origin, preserving
the laboratory axes. Evaluate the same tensor cubic as in the core tracker
on a Cartesian ball at spacing 0.5 (primary radius 2.5, inner check 1.5).
Overlapping interpolated samples are quadrature sites, not independent data.
Align by a single optimal global phase. Relative discrepancies are
RMS(A-B)/sqrt((RMS(A)^2+RMS(B)^2)/2) for the complex field, density
and lab current Im(conj(psi) grad psi), using the vector norm per site.
Multiply by 100 for percent. All raw quantities use dimensionless GP units.

Sensitivity checks report the highest discrepancy across each state's six
self-translations by 0.1 along ±x, ±y and ±z. Also fit the second center
within ±0.25 per coordinate by minimizing complex field squared error
after phase alignment. This local fit is a registration diagnostic, with
no claim of global optimality. The self-shifts are reference scales, not
error bars. Even real discrepancies could reflect small residual geometric
differences, registration, interpolation or finite-grid effects.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from run import H, W, sha, read, write, energy
from observe import eg, stencil

RAW = Path(__file__).resolve().parent / 'raw'

def snapshot(name, t):
    row = next(v for v in read(RAW/f'{name}_obs.csv') if int(v['t']) == t)
    path = W / name / f'at{t}.bin'
    assert row['mesh'] == 'primary' and sha(path) == row['source']
    point = np.array([float(row['recv_'+k]) for k in 'xyz'])
    return energy.load(path, H)[1], point, row['source']

def evaluate(field, xyz):
    _, lo, w = stencil(field, xyz, H)
    f, d = eg.interp(w.reshape(-1,4,4,4), (xyz-eg.origin)/H-lo, H)
    assert np.isfinite(f).all() and np.isfinite(d).all()
    return f, d

def align(a,b):
    z = np.vdot(b, a)
    assert abs(z) > 1e-8
    return z/abs(z)

def channels(values):
    f, d = values
    return [f, abs(f)**2, (f.conj()[:,None]*d).imag]

def rms(x):
    return (np.vdot(x,x).real / len(x)) ** .5

def compare(a,b):
    left, right = channels(a), channels(b)
    phase = align(left[0],right[0])
    right[0] = right[0]*phase
    out = {}
    for tag,x,y in zip(['psi','rho','j'],left,right):
        denom = np.hypot(rms(x), rms(y)) / np.sqrt(2)
        assert denom > 1e-9
        out[tag+'_abs'] = rms(x-y)
        out[tag+'_rel'] = rms(x-y)/denom
    return out

def fit(a, field, xyz):
    def obj(shift):
        g, d = evaluate(field, xyz+shift)
        z = align(a[0],g)
        diff = z*g - a[0]
        # The phase derivative drops out at the minimizing phase.
        grad = 2*(diff.conj() @ (z*d)).real / len(g)
        return rms(diff)**2, grad
    zero = np.zeros(3)
    result = minimize(obj,zero,jac=True,method='L-BFGS-B',bounds=[(-.25,.25)]*3,
                      options={'gtol':1.e-9,'ftol':1.e-14,'maxls':50})
    assert result.success and result.fun <= obj(zero)[0]+1e-12
    return result.x, compare(a,evaluate(field,xyz+result.x))

def diagnose(p):
    name = 'P'+str(int(p['index'])+1)+'a'
    ta,tb = int(p['ta']),int(p['tb'])
    fa,xa,ha = snapshot(name,ta)
    fb,xb,hb = snapshot(p['case'],tb)
    assert ha != hb and tb-ta>=8
    coords = np.indices((11,)*3).reshape(3,-1).T*.5-2.5
    for radius in (2.5,1.5):
        d = coords[np.linalg.norm(coords,axis=1)<=radius]
        a = evaluate(fa,xa+d)
        b = evaluate(fb,xb+d)
        for values in (a,b):
            assert abs(values[0][len(d)//2]) < 1.e-6
            rotated = tuple(v*np.exp(.73j) for v in values)
            assert max(compare(values,rotated).values()) < 1.e-12
        raw = compare(a,b)
        displacements = np.vstack((np.eye(3),-np.eye(3)))*.1
        selftests = [compare(orig,evaluate(f,x+d+shift))
                     for orig,f,x in [(a,fa,xa),(b,fb,xb)] for shift in displacements]
        shift,fiterr = fit(a,fb,xb+d)
        if radius==2.5:
            ctrl,ctrlerr = fit(a,fa,xa+d+[.08,-.09,.04])
            assert ctrlerr['psi_rel']<1.e-5
        yield dict(reference=name,case=p['case'],ta=ta,tb=tb,radius=radius,sites=len(d),
                   **raw,**{'self_max_'+k:max(v[k] for v in selftests) for k in raw},
                   fit_dx=shift[0],fit_dy=shift[1],fit_dz=shift[2],
                   **{'fit_'+k:v for k,v in fiterr.items()},sha_a=ha,sha_b=hb)

if __name__ == '__main__':
    pairs = read(RAW/'selected.csv')
    rows = [v for p in pairs for v in diagnose(p)]
    write(RAW/'field_residuals.csv',rows)
    for r in rows:
        print(r['case'],r['radius'],*(f"{k}={r[k]:.3%}" for k in r if k.endswith('_rel')))
