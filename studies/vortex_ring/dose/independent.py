"""Cross-check from the sampled curve and transverse Jacobian, without cached labels.

The only shared numerical routine is geometric label tracking. Each nonnegative
loss is formed per label via (abs(d)+d)/2. Each time integral uses endpoint
weights and accurate summation. The plateau is assessed on the full vector.
Run after unpacking measurements in data/. The --partial option skips branches
that have not yet been produced and is for monitoring only.
"""
import argparse
import csv
import json
from math import fsum, isclose, sqrt
from pathlib import Path

import numpy as np
import tracking

ROOT = Path(__file__).resolve().parent / "data"
FIELDS = "block arm start stop loss peak spread shift".split()
HALF = np.array([.032, .234, .115, .266, .034, .145, .900, .900, .900]) * .18


def dose(metadata, control, arm):
    assert metadata['state48'] == control['state48']
    assert metadata['sites'][:2] == control['sites'][:2]
    sites = {'U': '', 'D': 'W', 'W': 'W', 'H': 'WH', 'S': 'WN'}[arm]
    events = metadata['events']
    assert len(events) == 9 * len(sites)
    for site in sites:
        pulses = sorted((e for e in events if e['site'] == site), key=lambda e: e['t'])
        assert [e['t'] for e in pulses] == list(range(48, 57))
        expected = HALF * (2 if arm == 'W' else 1)
        for event, target in zip(pulses, expected):
            np.testing.assert_allclose(event['center'], control['centers']['WNH'.index(site)],
                                       rtol=0, atol=1e-10)
            assert isclose(event['target'], target, rel_tol=1e-12)
            assert isclose(event['added'], target, rel_tol=5e-7)
            assert event['margin'] > 4
    assert abs(fsum(e['added'] for e in events)-metadata['added']) < 1e-11
    expected = 0 if arm == 'U' else .63468 if arm == 'D' else 1.26936
    assert abs(metadata['added']-expected) < 1e-6


def curves(code, long):
    files = [(code, 0, 80)] + ([('late_'+code, 81, 100)] if long else [])
    frames, jac = [], []
    for stem, first, last in files:
        with np.load(ROOT / (stem + '.npz'), allow_pickle=False) as f:
            np.testing.assert_array_equal(f['t'], np.arange(first, last + 1))
            assert np.all(f['J'] > 0) and np.all(f['gap'] > 0)
            # Only frames from the first reference time onward are used.
            skip = 46 if first == 0 else 0
            frames.append(f['xyz'][skip:])
            jac.append(f['J'][skip:])
    coords = np.concatenate(frames)
    q = tracking.track(coords, 2)
    z = tracking.sample(np.log(np.concatenate(jac)), q)
    assert z.shape == ((55 if long else 35), 240) and np.isfinite(z).all()
    return dict(enumerate(z, start=46))


def rms(v):
    return sqrt(np.dot(v, v) / 240)


def plateau(z, ctrl):
    r = {t: z[t] - ctrl[t] for t in z}
    peak = max(rms(r[t]) for t in range(48,81))
    if peak == 0 or 100 not in z:
        return peak, '', ''
    first = sum(r[t] for t in range(81,89)) / 8
    second = sum(r[t] for t in range(89,97)) / 8
    spread = max(rms(r[t]-first) for t in range(81,97)) / peak
    shift = rms(second-first) / peak
    return peak, spread, shift


def loss(z, ref, lo, hi):
    def term(t):
        delta = ref - z[t]
        return fsum(abs(delta) + delta) / 480
    return fsum(term(t) * (.5 if t in (lo,hi) else 1.) for t in range(lo,hi+1))


def verify(block, partial):
    long = block.startswith('B12')
    intervals = [(60,80)] + ([(80,100),(60,100),(97,100)] if long else [])
    rows, scores = [], {}
    for arm in 'UDSWH':
        code = block + arm
        paths = [ROOT/(code+'.npz'), ROOT/(code+'.json')]
        if long:
            paths.append(ROOT/('late_'+code+'.npz'))
        if partial and not all(p.exists() for p in paths):
            if arm == 'U':
                return []
            continue
        meta = json.loads(paths[1].read_text())
        assert meta['code'] == code
        z = curves(code,long)
        if arm == 'U':
            control, u = meta, z
            ref = (z[46]+z[47]+z[48])/3
        dose(meta,control,arm)
        for t in (46,47,48):
            np.testing.assert_allclose(z[t],u[t],rtol=0,atol=1e-12)
        p, spread, shift = plateau(z,u)
        assert arm == 'U' or p > 0
        scores[arm] = {}
        for lo,hi in intervals:
            acc = loss(z,ref,lo,hi)
            scores[arm][lo,hi] = acc
            rows.append([block,arm,lo,hi,acc,p,spread,shift])
        if long:
            v = scores[arm]
            assert abs(v[60,80]+v[80,100]-v[60,100]) < 1e-12
    if len(scores) == 5:
        for interval in intervals:
            v = {k:a[interval] for k,a in scores.items()}
            changes = [v[i]-v[j] for i,j in ('DW','SD','SH')]
            assert abs(sum(changes[:2])-(v['S']-v['W'])) < 1e-12
            print(block,interval,'D-W, S-D, S-H',*[f'{x:+.8f}' for x in changes])
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial', action='store_true')
    args = parser.parse_args()
    rows = [row for grid in (10,11,12) for angle in (63,59)
            for row in verify(f'B{grid}{angle}',args.partial)]
    if not args.partial:
        assert len(rows) == 60
    with (ROOT/'independent.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(FIELDS)
        w.writerows(rows)
    print('Verified interval rows',len(rows))
