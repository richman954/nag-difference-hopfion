"""Optional reconstruction of early-only tracks. Analysis uses NumPy only.

For an earlier workspace use --archive WORKSPACE. The full solve directory
is never scanned. The source snapshot readers and tracking module are
from the same generation as the supplied alignment study.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = np.arange(38, 61)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(code, group, family, x, j, source_digest):
    from tracking import track, sample
    if x.shape != (23, 240, 3) or j.shape != (23, 240):
        raise ValueError('Expected exactly 38 through 60')
    if not np.isfinite(j).all() or np.any(j <= 0):
        raise ValueError('Invalid J')
    q = track(x, 10)
    np.testing.assert_array_equal(q[:11], track(x[:11], 10))
    log = sample(np.log(j), q)
    xyz = sample(x, q)[11:]
    xyz32 = xyz.astype('<f4')
    np.testing.assert_allclose(xyz, xyz32, rtol=0, atol=3e-6)
    return dict(code=code, group=group, family=family, log=log,
                xyz=xyz32, source_sha256=source_digest)


def archive(root):
    import earlygrid
    bundle = root / 'alignment/kit/raw/challenge.npz'
    with np.load(bundle, allow_pickle=False) as z:
        plan = json.loads(str(z['settings']))
        hashes = z['early_field_sha256']
        previous = z['logJ']
        np.testing.assert_array_equal(z['time'], T)
    families = {}
    for i, meta in enumerate(plan):
        code = meta['code']
        k = tuple(float(meta[u]) for u in ('A', 'X', 'Y', 'Z', 'XZ'))
        family = 'F%02d' % families.setdefault(k, len(families) + 1)
        folder = root / ('propagation' if code.startswith('P') else 'recovery') / 'raw' / code
        actual = [sha256(folder / f'{10*t:05d}.bin') for t in T]
        np.testing.assert_array_equal(actual, hashes[i])
        frames = [earlygrid.frame(folder, t, .5) for t in T]
        x, j, _ = map(np.stack, zip(*frames))
        source = hashlib.sha256(''.join(actual).encode('ascii')).hexdigest()
        row = collect(code, 'archive', family, x, j, source)
        np.testing.assert_allclose(row['log'], previous[i], rtol=0, atol=1e-12)
        yield row
    assert len(plan) == 29 and len(families) == 8
    for code in ['N66U', 'N64U', 'N605U', 'N54U']:
        yield read_early(bundle.parent / f'{code}_early.npz', 'alignment')


def read_early(path, group):
    name = path.name.removesuffix('_early.npz')
    with np.load(path, allow_pickle=False) as f:
        t, x, j = (f[k] for k in ('t', 'xyz', 'J'))
        if t[-1] != 60 or len(t) != len(j) or len(t) != len(x):
            raise ValueError('Expected early-only data ending at 60')
        ind = np.flatnonzero(t >= 38)
        np.testing.assert_array_equal(t[ind], T)
        return collect(name, group, name, x[ind], j[ind], sha256(path))


def write_archive(dest, rows):
    rows = list(rows)
    if not rows or len({r['code'] for r in rows}) != len(rows):
        raise ValueError('Missing tracks or duplicate cases')
    np.savez_compressed(dest, **{name: np.stack([r[name] for r in rows]) for name in rows[0]},
                        time=T, xyz_time=T[11:])
    print(dest.name, len(rows), 'verified tracks', dest.stat().st_size, 'bytes')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path)
    p.add_argument('--readers', type=Path, help='Directory with tracking.py and earlygrid.py')
    args = p.parse_args()
    if not args.archive:
        p.error('Supply --archive')
    if args.readers:
        sys.path.insert(0, str(args.readers.resolve()))
    else:
        sys.path.insert(0, str(args.archive.resolve() / "alignment/kit"))
    write_archive(HERE / "history.npz", archive(args.archive.resolve()))
