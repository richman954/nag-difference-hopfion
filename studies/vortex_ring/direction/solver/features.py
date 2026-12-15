"""Pre-intervention observables extracted from one native GP field.

Make the transport study directory importable via PYTHONPATH. The only file
read by measure is the supplied, padded field checkpoint. At each observation
the nearest 30-label arc is selected anew. Changes between such readings can
include spatial migration as well as local evolution.

All derivatives are in dimensionless model units. The acceleration estimates
derive from the semidiscrete GP vector field at fixed spatial locations.
They do not follow a moving fluid particle or differentiate the coordinates
of a vortex. They are sensitive to spatial resolution and high frequencies.
"""
import numpy as np
from scipy.spatial import cKDTree

from observe import dot, eg, energy, gather, norm, sampletube, stencil, vel


def _core(field, h):
    """Extract one ring and one trimmed line, projecting on the full stencil."""
    density = np.square(field[0], dtype=float) + np.square(field[1], dtype=float)
    low = np.flatnonzero(density < 0.70)
    if not len(low):
        raise ValueError('No low-density seed for core tracing')
    vox = np.empty(len(low), dtype=[('id', '<i4'), ('r', '<f4'), ('i', '<f4')])
    vox['id'] = low
    vox['r'] = field[0].ravel()[low]
    vox['i'] = field[1].ravel()[low]
    lines, loops, bad = eg.cores.cores(vox, h)
    if bad or len(lines) != 1 or len(loops) != 1:
        raise ValueError('Expected one regular open line and one closed ring')
    seed = eg.seeds(loops[0], lines[0], h)
    seed = np.vstack([seed[:240], seed[248:-8]])
    p, _, _ = stencil(field, seed, h)
    _, nz, ny, nx = field.shape
    idx = np.unique(p @ np.array([1, nx, nx*ny]))
    full = np.empty(len(idx), dtype=vox.dtype)
    full['id'] = idx
    full['r'] = field[0].ravel()[idx]
    full['i'] = field[1].ravel()[idx]
    q, j, sv, D, ok, _, _, missing = eg.project(full, seed, h)
    if not ok.all() or missing or np.any(sv <= 0) or np.any(j <= 0):
        raise ValueError('Degenerate or incomplete core projection')
    return q, j, sv, vel(field, seed, q, D, h), seed


def _derivatives(field, seed, q, h):
    """Interpolate time derivatives obtained from a single 7-point GP stencil.

    For F(w) = i/2 [Lw + (1-|w|²)w] with the discrete Laplacian L, the
    second Eulerian derivative equals DF(w)[F(w)]. The stencil therefore
    needs two extra nodes of support in each direction. Complex products
    and spatial interpolation are evaluated in double precision.
    """
    p, lo, w = stencil(field, seed, h)
    if np.any(p < 2) or np.any(p + 2 >= np.array(field.shape[1:][::-1])):
        raise ValueError('Insufficient interior support for GP acceleration')
    axes = np.eye(3, dtype=int)

    def generator(points):
        a = gather(field, points)
        lap = sum(gather(field, points+d) + gather(field, points-d) - 2*a
                  for d in axes) / h**2
        return 0.5j * (lap + (1 - np.abs(a)**2)*a)

    ft = generator(p)
    lap_ft = sum(generator(p+d) + generator(p-d) - 2*ft for d in axes) / h**2
    ftt = 0.5j * (lap_ft + (1 - np.abs(w)**2)*ft - 2*np.real(w.conj()*ft)*w)
    z = (q - eg.origin)/h - lo
    return tuple(eg.interp(a.reshape(-1, 4, 4, 4), z, h)[0] for a in (ft, ftt))


def measure(src, h):
    """Return a flat numeric row and 240 ring points followed by line points.

    B reproduces the prior geometry and motion summaries. J and sv refer
    to the real/imaginary spatial Jacobian at the core. accel is the arc
    mean of |psi_tt|. accel_proj averages its signed component along psi_t
    (zero by convention where |psi_t| <= 1e-12). Both are invariant under
    a constant uniform phase. relXX_in and relXX_out are positive magnitudes
    integrated separately per lateral area in the moving frame, using 24
    azimuths and radius XX/10. Net is outward minus inward. gradnet, gradin
    and gradout are radial secants of these means, not divergences. An
    inadmissible tube has validity flag 0 and missing values (NaN).
    """
    _, field = energy.load(src, h)
    q, j, sv, v, seed = _core(field, h)
    x, line = q[:240], q[240:]
    gap, nearest = cKDTree(line).query(x)
    dr = line[nearest] - x
    rel = v[:240] - v[240:][nearest]
    windows = (np.arange(240)[:, None] + np.arange(30)) % 240
    start = int(gap[windows].mean(1).argmin())
    ids = windows[start]
    a, b = np.roll(x, -8, 0) - x, x - np.roll(x, 8, 0)
    curvature = 2*norm(np.cross(a, b))/(norm(a)*norm(b)*norm(a+b))
    quantities = dict(gap=gap, invgap=1/gap, curvature=curvature,
                      radius=norm(x-x.mean(0)), axial=abs(dr[:, 0]),
                      lateral=norm(dr[:, 1:]), speed=norm(v[:240]),
                      closing=dot(dr, rel)/gap, projection=norm(dr-50*rel),
                      logJ=np.log(j[:240]), logsv=np.log(sv[:240]))
    row = {k: float(a[ids].mean()) for k, a in quantities.items()}
    row.update(point_gap=float(gap.min()), start=start)
    ft, ftt = _derivatives(field, seed[ids], q[ids], h)
    proj = np.divide(np.real(ft.conj()*ftt), abs(ft),
                     out=np.zeros(len(ids)), where=abs(ft) > 1e-12)
    row.update(accel=float(np.abs(ftt).mean()), accel_proj=float(proj.mean()))
    if not np.isfinite(list(row.values())).all():
        raise ValueError('Non-finite primary measurement')
    for r, tag in [(1.5, '15'), (2.5, '25')]:
        valid = row['point_gap'] > r + h/2
        if valid:
            # The prior estimator requires a positive area element over
            # the whole tube. Invalid tubes must never count as zero flow.
            try:
                flow, _, _, _, margin = sampletube(field, x, v[:240], h, r)
            except AssertionError:
                valid = False
            else:
                valid = bool(margin > 0 and np.isfinite(flow).all())
        row['valid'+tag] = int(valid)
        incoming, outgoing = flow[ids, 1, :].mean(0) if valid else (np.nan, np.nan)
        for key, z in [('in', incoming), ('out', outgoing), ('net', outgoing-incoming)]:
            row['rel'+tag+'_'+key] = float(z)
    for key in ['net', 'in', 'out']:
        row['grad'+key] = (row['rel25_'+key]-row['rel15_'+key]) / (2.5-1.5)
    return row, q
