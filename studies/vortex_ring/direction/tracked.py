"""Early apparent restoration on a fixed set of labels and a moving detector.

Only the five observations 88, 92, 96, 100, 104 enter this diagnostic. The
nearest 30 consecutive samples at 88 are carried along by adjacent normal
projection onto the next periodic cubic curve. Geometric labels do not track
fluid particles. For comparison the moving arc minimizes mean gap anew each
time. It need not sample the same part of a loop. Means are means of logs,
and interpolation for tracked labels is spatial, on the logs.

At threshold e, 'dip' means log J fell below its initial value by at least e
at an interior observation. 'restored' additionally requires a strictly
positive rebound from that low and a final value within e below baseline or
higher. 'weak' means the smaller scale ended down by at least e in log units
and log A ended higher. 'hidden' means both restored and weak. At e=0 a
dip and weakening must still be strict. Thresholds are descriptive and
unvalidated. The same e changes the minimum dip, the allowable residual
deficit and the required directional decline, so counts need not be nested.
The 30 arc labels and the 240 whole-ring labels are correlated. None is an independent
replicate. If J is restored and the smaller scale falls, an increase in A
follows algebraically from log A = log J - 2 log s2.
"""
import numpy as np
from solver.tracking import sample, track

TIMES = (88, 92, 96, 100, 104)
THRESHOLDS = (.005, 0., .0025, .01)
EPS = 1.e-12  # avoid interpreting float roundoff as a strict change


def _differences(logs):
    # Axis 0 is time, final axis is log J, log s2, log A.
    delta = logs[-1] - logs[0]
    drop = logs[0, ..., 0] - logs[1:-1, ..., 0].min(axis=0)
    return dict(drop=drop, dlogJ=delta[..., 0], dlogs2=delta[..., 1],
                dlogA=delta[..., 2])


def _flags(d, e):
    dip = (d['drop'] > EPS) & (d['drop'] >= e - EPS)
    restored = dip & (d['dlogJ'] >= -e - EPS) & (d['dlogJ'] + d['drop'] > EPS)
    weak = ((d['dlogs2'] < -EPS) & (d['dlogs2'] <= -e + EPS)
            & (d['dlogA'] > EPS))
    return dict(dip=dip, restored=restored, weak=weak, hidden=restored & weak)


def _weaker_averages(all_labels, e):
    """Arithmetic means of A within and outside the original selection.

    Select on s2 alone, before comparing A, to avoid explicitly requiring
    an increase in A for this comparison. Shared dependence on s2 still
    couples the metrics. This is a description, not independent evidence.
    """
    r = dict(n_all_s2_lower='', mean_A88_lower='', mean_A104_lower='',
             mean_A88_all='', mean_A104_all='', A_higher_lower='',
             A_higher_vs_full_baseline='')
    if all_labels is None:
        return r
    ds = all_labels[-1, :, 1] - all_labels[0, :, 1]
    weaker = (ds < -EPS) & (ds <= -e + EPS)
    a0, a1 = np.exp(all_labels[[0, -1], :, 2])
    r.update(n_all_s2_lower=int(weaker.sum()), mean_A88_all=float(a0.mean()),
             mean_A104_all=float(a1.mean()))
    if weaker.any():
        start, end = float(a0[weaker].mean()), float(a1[weaker].mean())
        r.update(mean_A88_lower=start, mean_A104_lower=end,
                 A_higher_lower=int(end > start + EPS),
                 A_higher_vs_full_baseline=int(end > r['mean_A88_all'] + EPS))
    return r


def _data(path):
    with np.load(path, allow_pickle=False) as f:
        t, xyz, gap, J, s2, s1, A = (np.asarray(f[k], dtype=float)
                                    for k in ('t', 'xyz', 'gap', 'J', 's2', 's1', 'A'))
    if not np.array_equal(t, TIMES):
        raise ValueError('Expected observations at 88, 92, 96, 100, 104')
    if (xyz.shape != (5, 240, 3) or not np.isfinite(xyz).all()
            or any(x.shape != (5, 240) or not np.isfinite(x).all() or (x <= 0).any()
                   for x in (gap, J, s2, s1, A))):
        raise ValueError('Missing or invalid ring measurements')
    if ((s1 < s2).any() or not np.allclose(s1*s2, J, rtol=1e-9, atol=1e-13)
            or not np.allclose(s1/s2, A, rtol=1e-9, atol=1e-13)):
        raise ValueError('Inconsistent singular values, J or A')
    return xyz, gap, np.log(np.stack((J, s2, A), axis=-1))


def analyze(name, npzpath):
    """Return one row per tolerance. A positive drop is a decrease from 88.

    The moving arc start is an integer knot index. Arc spans are the sum of
    29 consecutive label spacings in knot units, initially 29. Min spacing
    uses the whole ring at all times. overlap104 counts original labels
    within the moving 30-knot arc at 104, using half-knot endpoint bins.
    order_check covers all 240 positions across all snapshots. Full-ring
    means give equal weight to each original label. n_* counts refer to
    the initial 30-point arc, n_all_* to all 240 labels. For comparison
    to the baseline, mean_A* uses arithmetic means after interpolation on
    logs. The lower subgroup includes all original labels where s2 has
    fallen by the specified tolerance. A_higher_lower compares its 104
    average with its own baseline. A_higher_vs_full_baseline compares the
    same average with all labels at 88. Neither comparison requires a dip.
    Failed label projections leave tracked fields blank and retain the
    moving summary with an explicit reason.
    """
    xyz, gap, logs = _data(npzpath)
    window = (np.arange(240)[:, None] + np.arange(30)) % 240
    starts = gap[:, window].mean(-1).argmin(-1)
    moving = logs[np.arange(5)[:, None], window[starts]]
    info = dict(start88=int(starts[0]), start104=int(starts[-1]),
                tracking_error='', order_check=0, min_spacing='', min_arc_span='',
                arc_span104='', overlap104='')
    tracked = all_labels = None
    try:
        # track checks that consecutive labels never coincide or swap
        # order, and that the labels still wind around the ring once.
        q = track(xyz, 0)
    except ValueError as err:
        info['tracking_error'] = str(err)
    else:
        u = q[:, window[starts[0]]]
        spacing = abs((np.roll(q, -1, 1) - q + 120) % 240 - 120)
        span = spacing[:, window[starts[0], :-1]].sum(1)
        inside = ((u[-1] - starts[-1] + .5) % 240 < 30)
        info.update(order_check=1, min_spacing=float(spacing.min()), min_arc_span=float(span.min()),
                    arc_span104=float(span[-1]), overlap104=int(inside.sum()))
        all_labels = sample(logs, q)
        tracked = all_labels[:, window[starts[0]]]
        np.testing.assert_allclose(all_labels[0], logs[0], rtol=1e-11, atol=1e-12)
        np.testing.assert_allclose(all_labels[..., 0] - 2*all_labels[..., 1], all_labels[..., 2],
                                   rtol=1e-9, atol=1e-11)
    rows = []
    for e in THRESHOLDS:
        row = dict(case=name, threshold=e, **info)
        for prefix, arc in [('moving', moving), ('tracked', tracked), ('full', all_labels)]:
            d = _differences((moving if arc is None else arc).mean(axis=1))
            row.update({prefix+'_'+k: float(v) if arc is not None else ''
                        for k, v in d.items()})
            row.update({prefix+'_'+k: int(v) if arc is not None else ''
                        for k, v in _flags(d, e).items()})
        for prefix, arc in [('n_', tracked), ('n_all_', all_labels)]:
            flags = _flags(_differences(moving if arc is None else arc), e)
            row.update({prefix+k: int(v.sum()) if arc is not None else ''
                        for k, v in flags.items()})
        row.update(_weaker_averages(all_labels, e))
        rows.append(row)
    return rows
