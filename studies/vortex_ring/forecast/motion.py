"""Whole-ring motion match for 61 time samples, independent of later outcomes.

Use motion.match(a, b) with earlygrid.readcase dictionaries. 'full_motion'
combines the inherited gate, common measured start and new motion tests.
An energy gate and shared initial-field provenance are separate caller checks.
"""
import numpy as np
import earlygrid

# Reuse the inherited distance and speed tolerances. Norms are Euclidean.
LIMITS = dict(center_max=.065, center_vmax=.010, center_vrms=.010,
              center_mean9=.003, normal_max_rms=.010, deform_max_rms=.010)


def _norm(x):
    return np.linalg.norm(x, axis=-1)


def _unit(x):
    w = _norm(x)[..., None]
    if (w <= 1.e-12).any():
        raise ValueError('Ill-defined segment or tangent in motion record')
    return x / w


def _backward(x):
    """Unit time step, output indexed by t - 1 for t = 1, ..., 60."""
    v = x[1:] - x[:-1]
    v[1:] = (3*x[2:] - 4*x[1:-1] + x[:-2]) / 2
    return v


def history(x):
    """Arc centroid, velocity and normal velocity of the sampled, ordered ring."""
    x = np.asarray(x, dtype=float)
    if x.shape != (61, 240, 3) or not np.isfinite(x).all():
        raise ValueError('Need a finite 61 by 240 by 3 position history')
    nxt = np.roll(x, -1, axis=1)
    dl = _norm(nxt-x)
    arc = dl / dl.sum(axis=1, keepdims=True)
    center = np.sum(arc[..., None] * ((x+nxt)/2), axis=1)
    drift = _backward(center)
    seg = _unit(nxt-x)
    tangent = _unit(seg + np.roll(seg, 1, axis=1))[1:]
    weight = (.5*(arc + np.roll(arc, 1, axis=1)))[1:]
    def normal(v):
        return v - tangent*np.sum(v*tangent, axis=2, keepdims=True)
    v = _backward(x)
    return dict(center=center, drift=drift, weight=weight,
                normal=normal(v), deform=normal(v-drift[:, None, :]))


def _inputs(q):
    req = dict(xyz=(61, 240, 3), J=(61, 240), gap=(61,), vel=(59, 2))
    data = {k: np.asarray(q[k], dtype=float) for k in req}
    if any(x.shape != req[k] or not np.isfinite(x).all() for k, x in data.items()):
        raise ValueError('Invalid sample counts or non-finite early measurements')
    if (data['J'] <= 0).any() or (data['gap'] <= 0).any():
        raise ValueError('Match requires regular separated early trajectories')
    if not np.array_equal(q['t'], np.arange(61)):
        raise ValueError('Expected integer times from zero through 60')
    data['h'] = float(q['h'])
    if not np.isfinite(data['h']) or data['h'] <= 0:
        raise ValueError('Invalid grid spacing')
    return data


def match(a, b):
    """Flat results. Motion uses endpoints only through the cutoff at 60."""
    a, b = _inputs(a), _inputs(b)
    if a['h'] != b['h']:
        raise ValueError('Do not pair different meshes')
    inherited = earlygrid.match(a, b)
    same = all(np.array_equal(a[k][:49], b[k][:49]) for k in ('xyz','J','gap'))
    same &= np.array_equal(a['vel'][:47], b['vel'][:47])
    one, two = (history(q['xyz']) for q in (a, b))
    dc = _norm(one['center']-two['center'])
    dv = one['drift'] - two['drift']
    weight = .5 * (one['weight'] + two['weight'])
    def spread(delta):
        return np.sqrt(np.sum(weight*(delta**2), axis=1))
    def pointwise(name):
        return spread(_norm(one[name]-two[name]))
    normal, deform = map(pointwise, ('normal','deform'))
    speed = spread(_norm(one['normal']) - _norm(two['normal']))
    diff = dict(center_max=dc.max(), center_vmax=_norm(dv).max(),
                center_vrms=np.sqrt(np.mean(_norm(dv)**2)),
                center_mean9=_norm(dv[-9:].mean(axis=0)),
                normal_max_rms=normal.max(), deform_max_rms=deform.max(),
                center_end=dc[-1], center_vend=_norm(dv[-1]),
                normal_overall_rms=np.sqrt(np.mean(normal**2)),
                normal_speed_max_rms=speed.max(),
                normal_speed_overall_rms=np.sqrt(np.mean(speed**2)))
    ratio = max(float(diff[k])/limit for k, limit in LIMITS.items())
    common = same and bool(inherited['full_history'])
    return dict(**inherited, **{k:float(v) for k,v in diff.items()},
                prefix_ok=int(same), motion_ratio=ratio,
                motion_ok=int(ratio <= 1), full_motion=int(common and ratio <= 1),
                motion_tenth=int(common and ratio <= .1))
