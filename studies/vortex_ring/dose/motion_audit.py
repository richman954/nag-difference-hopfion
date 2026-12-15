"""Whole-ring movement in the five-condition GP study.

Run python -B motion_audit.py, or add --partial for complete pairs so far.
The original motion.match gate is evaluated only through time 60. Everything
after it in the CSV is diagnostic. A motion_ok of 1 says that six absolute
motion tolerances were met. It does not guarantee equal induced waveforms.
For each pair a,b in the same background, subtract that background's U
from both velocity histories. Report the two RMS sizes, their smaller/larger
ratio, RMS pointwise difference and uncentered cosine. Use U arclength
weights and a common time weighting for those descriptive contrasts.
Intervals are 49–60 (pre) and 61–80 (post) at integer times. Empty ratios
or cosines denote zero denominators. Neither interval is used to select
pairs. Coordinates compare the solver's ordered geometric ring positions.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

import motion

DATA = Path(__file__).resolve().parent / 'data'
PAIRS = ('SH','SD','HD','DW','SW','HW','DU','HU','WU','SU')
BLOCKS = tuple(f'B{grid}{tilt}' for grid in (10, 11, 12) for tilt in (63, 59))


def cutoff(record):
    """Produce the original measurement inputs with no post-60 values."""
    return dict(h=float(record['h']), vel=record['vel'][:59],
                **{key: record[key][:61] for key in ('t', 'xyz', 'J', 'gap')})


def responses(xyz):
    """Backward differences use the two preceding observations at each window start."""
    xyz = np.asarray(xyz)
    if xyz.shape != (81, 240, 3):
        raise ValueError('Need ordered ring positions from 0 through 80')
    result = {}
    for name, last, count in (('pre', 60, 12), ('post', 80, 20)):
        # 61 positions give velocities at 60 times ending with 'last'.
        hist = motion.history(xyz[last-60:last+1])
        result[name] = {k: hist[k][-count:] for k in ('weight', 'normal', 'deform', 'drift')}
    return result


def contrast(a, b, u, weights):
    """Use a single inner product for sizes and for the spacing of two responses."""
    x, y = a - u, b - u

    def dot(r, s):
        return float((weights * np.sum(r*s, axis=-1)).sum() / len(r))

    ra, rb = dot(x, x)**.5, dot(y, y)**.5
    denom = max(ra, rb)
    cosine = np.clip(dot(x, y)/(ra*rb), -1., 1.) if ra*rb else ''
    return dict(a=ra, b=rb, ratio=min(ra, rb)/denom if denom else '',
                diff=dot(x-y, x-y)**.5, cosine=cosine)


def audit(block, records):
    """Keep every pair with both members and its undisturbed reference."""
    if 'U' not in records:
        return []
    early = {code: cutoff(r) for code, r in records.items()}
    h = early['U']['h']
    if h != 5/int(block[1:3]) or any(v['h'] != h for v in early.values()):
        raise ValueError('Mixed or mislabeled grid')
    if any(not np.array_equal(v['t'], np.arange(81)) for v in records.values()):
        raise ValueError('Invalid or incomplete time axis')
    histories = {k: responses(v['xyz']) for k, v in records.items()}
    rows = []
    for a, b in PAIRS:
        if a not in records or b not in records:
            continue
        gate = motion.match(early[a], early[b])
        limiting = max(motion.LIMITS, key=lambda k: gate[k]/motion.LIMITS[k])
        row = dict(block=block, angle=-int(block[3:5]), h=h, pair=a+b,
                   code=block+a, against=block+b, **gate, limiting=limiting)
        for window in ('pre', 'post'):
            one, two, ref = (histories[k][window] for k in (a, b, 'U'))
            for key in ('normal', 'deform', 'drift'):
                weight = 1. if key == 'drift' else ref['weight']
                vals = contrast(one[key], two[key], ref[key], weight)
                row.update({f'{window}_{key}_{name}': v for name, v in vals.items()})
        rows.append(row)
    return rows


def panel(folder=DATA, partial=False):
    rows = []
    for block in BLOCKS:
        records = {}
        for arm in 'UDSHW':
            path = folder/(block+arm+'.npz')
            if partial and not path.is_file():
                continue
            with np.load(path, allow_pickle=False) as z:
                records[arm] = {key: z[key] for key in ('xyz','t','J','gap','h','vel')}
        rows.extend(audit(block, records))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial', action='store_true')
    parser.add_argument('--data', type=Path, default=DATA)
    args = parser.parse_args()
    rows = panel(args.data, args.partial)
    if not rows:
        raise SystemExit('No complete pairs with an undisturbed reference')
    with (args.data/'motion.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for pair in PAIRS:
        rr = [r for r in rows if r['pair']==pair]
        if rr:
            print(pair, 'pairs', len(rr), 'motion_ok', sum(r['motion_ok'] for r in rr),
                  'full_motion', sum(r['full_motion'] for r in rr),
                  'max ratio to motion limits', round(max(r['motion_ratio'] for r in rr), 4))


if __name__ == '__main__':
    main()
