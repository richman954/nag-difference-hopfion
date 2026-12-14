"""Compare concurrent and lagged weakening on tracked synthetic closed rings.

The historical panel needs NumPy. New tracks also use SciPy.
See method.md for the exact definitions and limits.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LENGTH = 240
WIDTH = 30
WINDOWS = (np.arange(LENGTH)[:, None] + np.arange(WIDTH)) % LENGTH
A, B = np.triu_indices(LENGTH, 1)
DISJOINT = np.minimum(B - A, LENGTH - B + A) >= WIDTH
A, B = A[DISJOINT], B[DISJOINT]
PANEL = ('G68', 'G63', 'G61', 'G59', 'G49', 'G40', 'G33', 'G28')
TOL = 1e-11
LEVELS = (0.25, 0.5, 1.0)


def three(x):
    """Three successive observations ending no later than cutoff."""
    return x[:-2] & x[1:-1] & x[2:]


def distances(xyz):
    """All disjoint center pairs, per frame. Indices refer to starts."""
    if xyz.shape != (12, LENGTH, 3) or not np.isfinite(xyz).all():
        raise ValueError("Positions at times 49 through 60 required")
    q = np.roll(np.asarray(xyz, dtype=float), -(WIDTH // 2 - 1), axis=1)
    nxt = np.roll(q, -1, axis=1)
    edge = np.linalg.norm(nxt - q, axis=-1)
    if np.min(edge) <= 0:
        raise ValueError("Adjacent vertices must be distinct")
    center = (q + nxt) / 2
    perimeter = edge.sum(axis=1)
    pos = np.cumsum(edge, axis=1) - edge / 2
    path = pos[:, B] - pos[:, A]
    geo = np.minimum(path, perimeter[:, None] - path)
    chord = np.linalg.norm(center[:, A] - center[:, B], axis=-1)
    if np.max(chord - geo) > TOL:
        raise ValueError("A chord cannot exceed the shorter path")
    return geo, chord, perimeter


def values(log, centered):
    """Loss percent and trailing log J slope in all 240 windows."""
    if log.shape != (23, LENGTH) or not np.all(np.isfinite(log)):
        raise ValueError("Tracked log J at times 38 through 60 required")
    z = np.asarray(log, dtype=float)
    if centered:
        z = z - z.mean(axis=1, keepdims=True)
    local = z[:, WINDOWS].mean(axis=-1)
    slopes = np.lib.stride_tricks.sliding_window_view(local, 11, axis=0)
    slope = slopes[1:] @ np.arange(-5, 6) / 110.
    loss = -100. * np.expm1(local[10:] - local[8:11].mean(axis=0))
    return loss[1:], slope, loss[:-1]


def gaps(safe):
    """A sustained, disjoint witness fits in both intervening arcs."""
    cumul = np.concatenate([np.zeros((len(safe), 1), int),
                            np.tile(safe, (1, 2)).cumsum(axis=1)], axis=1)

    def fits(lo, hi):
        return (hi >= lo) & (cumul[:, hi + 1] > cumul[:, lo])

    return fits(A + WIDTH, B - WIDTH) & fits(B + WIDTH, A + LENGTH - WIDTH)


def compare_lags(active, eligible):
    """Remove the timing correspondence, preserving each site's activity."""
    x, y = active[:, A], active[:, B]
    left, right = x & eligible, y & eligible
    zero = (left & y).sum(axis=1)
    mass = eligible.sum(axis=1)
    if np.any(mass <= 0):
        raise ValueError("No eligible pairs at one or more times")
    sync = 100 * zero.sum() / mass.sum()
    # Sum all pairwise products except those on the temporal diagonal.
    hits = (np.dot(left.sum(0), y.sum(0)) + np.dot(right.sum(0), x.sum(0)))
    null = 100 * (hits / 2 - zero.sum()) / (mass.sum() * (len(x) - 1))
    lagged, matched = [], []
    for lag in (1, 2, 3):
        mass_lag = mass[lag:].sum() + mass[:-lag].sum()
        hits = sum((a[lag:] & b[:-lag]).sum() + (a[:-lag] & b[lag:]).sum()
                   for a, b in ((left, y), (right, x)))
        lagged.append(50 * hits / mass_lag)
        matched.append(100 * (zero[lag:].sum() + zero[:-lag].sum()) / mass_lag)
    return dict(zero_pct=sync, shift_pct=null, excess_pp=sync-null,
                nearby_zero_pct=np.mean(matched), nearby_lag_pct=np.mean(lagged),
                nearby_excess_pp=np.mean(matched)-np.mean(lagged))


def first_pair(mask, loss, geometry):
    starts = np.flatnonzero(mask.any(axis=1))
    if not len(starts):
        return dict(onset='', confirmed='', i='', j='', chord='', path='',
                    perimeter='', fraction='', ratio='', min_loss_pct='')
    t = starts[0]
    v = loss[t:t+3].min(axis=0)
    pair = np.where(mask[t], np.minimum(v[A], v[B]), -np.inf).argmax()
    g, d, size = geometry
    path, chord = g[t, pair], d[t, pair]
    return dict(onset=t+49, confirmed=t+51, i=A[pair], j=B[pair],
                chord=chord, path=path, perimeter=size[t], fraction=path/size[t],
                ratio=path/chord if chord > 0 else '',
                min_loss_pct=min(v[A[pair]], v[B[pair]]))


def summary(log, xyz):
    geom = distances(xyz)
    frac = geom[0] / geom[2][:, None]
    # Compare distances only within the distant candidate set at each instant.
    metric = []
    for i in range(12):
        keep = frac[i] >= .25 - TOL
        path, chord = geom[0][i, keep], geom[1][i, keep]
        perimeter = geom[2][i]
        ideal = perimeter * np.sin(np.pi * path / perimeter) / np.pi
        metric.append((np.corrcoef(path, chord)[0, 1],
                       np.median(abs(chord / ideal - 1.) * 100.)))
    corr, mismatch = np.median(metric, axis=0)
    rows = []
    for centered in (False, True):
        loss, slope, prior = values(log, centered)
        for level in LEVELS:
            hit = (loss > level + TOL) & (slope < -1e-14)
            active = three(hit)
            safe = three(loss <= level + TOL)
            separate = gaps(safe)
            first = active & (active.cumsum(axis=0) == 1)
            # A threshold upcrossing is an observed change from <=level at t-1.
            # Excludes sites whose first complete interval is already low at 48.
            new = first & (prior[:-2] <= level + TOL)
            falling = three(hit & (loss > prior + TOL))
            together = active[:, A] & active[:, B]
            for threshold in (.25, 1/3):
                eligible = three(frac >= threshold - TOL)
                pair = together & eligible
                both = first[:, A] & first[:, B] & eligible
                strict = pair & separate
                new_pair = new[:, A] & new[:, B] & eligible
                continuous = falling[:, A] & falling[:, B] & eligible
                witness = first_pair(strict, loss, geom)
                rows.append(dict(centered=int(centered), loss_pct=level,
                    path_min=threshold, any_weak=int(active.any()),
                    concurrent=int(pair.any()), simultaneous_start=int(both.any()),
                    separated=int(strict.any()), separate_start=int((both & separate).any()),
                    new_both=int(new_pair.any()), new_separate=int((new_pair & separate).any()),
                    new_later=int(new_pair[1:].any()), new_separate_later=int((new_pair & separate)[1:].any()),
                    continuous=int(continuous.any()), continuous_separate=int((continuous & separate).any()),
                    circle_error_pct=mismatch, chord_path_corr=corr,
                    **first_pair(pair, loss, geom),
                    **{'separate_'+key: witness[key] for key in ('onset','i','j','chord','path')},
                    **compare_lags(active, eligible)))
    return rows


def load_tracks(path):
    with np.load(path, allow_pickle=False) as z:
        np.testing.assert_array_equal(z['time'], np.arange(38, 61))
        np.testing.assert_array_equal(z['xyz_time'], np.arange(49, 61))
        items = {s: z[s] for s in ('code','family','group','log','xyz')}
    for i, code in enumerate(items['code']):
        yield str(code), str(items['family'][i]), str(items['group'][i]), items['log'][i], items['xyz'][i]


def write_csv(dest, rows):
    def val(x):
        return round(float(x), 9) if isinstance(x, (float, np.floating)) else x
    with dest.open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows({k: val(v) for k,v in row.items()} for row in rows)


def aggregate(rows):
    grouped = {}
    for z in rows:
        key = (z['group'], z['centered'], z['loss_pct'], z['path_min'])
        grouped.setdefault(key, []).append(z)
    for (name, center, level, fraction), data in grouped.items():
        rec = dict(group=name, centered=center, loss_pct=level, path_min=fraction,
                   cases=len(data))
        for k in ('any_weak', 'concurrent', 'simultaneous_start', 'separated', 'separate_start',
                  'new_both', 'new_separate', 'new_later', 'new_separate_later',
                  'continuous', 'continuous_separate'):
            rec[k] = sum(r[k] for r in data)
        for k in ('chord','path','fraction','ratio','circle_error_pct','chord_path_corr'):
            v = [r[k] for r in data if r[k] != '']
            rec[k+'_median'] = np.median(v) if v else ''
        for k in ('zero_pct','shift_pct','excess_pp','nearby_excess_pp'):
            families = {}
            for r in data:
                families.setdefault(r['family'], []).append(r[k])
            rec[k] = np.mean([r[k] for r in data])
            rec[k+'_family'] = np.mean([np.mean(z) for z in families.values()])
        yield rec


def main():
    rows = []
    for code, family, name, log, xyz in load_tracks(HERE / 'history.npz'):
        for r in summary(log, xyz):
            rows.append(dict(code=code, family=family, group=name, **r))
    if '--history-only' not in sys.argv:
        sys.path[:0] = [str(HERE), str(HERE.parent)]
        from prepare import read_early
        for code in PANEL:
            data = read_early(HERE.parent / 'raw' / (code + '_early.npz'), 'new')
            for r in summary(data['log'], data['xyz']):
                rows.append(dict(code=code, family=code, group='new', **r))
    totals = list(aggregate(rows))
    write_csv(HERE/'pairs.csv', rows)
    write_csv(HERE/'totals.csv', totals)
    for r in totals:
        if r['loss_pct']==.5 and r['path_min']==.25:
            print(r['group'], 'centered', r['centered'], 'cases', r['cases'],
                  'simultaneous', r['concurrent'], 'separate', r['separated'],
                  'new + separate', r['new_separate'], 'excess pp', round(r['excess_pp'], 4))


if __name__ == '__main__':
    main()
