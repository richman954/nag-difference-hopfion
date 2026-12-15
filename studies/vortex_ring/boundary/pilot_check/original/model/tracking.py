"""Follow a vortex arc by normal displacement on periodic cubic splines.

Indices are labelled at the supplied reference row. In either direction a
point chooses a locally closest position on the next ring. The rule uses
only adjacent geometry and is independent of any measured field strength.
This is a convention for transporting geometric labels. It does not identify
fluid particles or assign identity through a reconnection.
"""
import operator
import numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline


def _spline(row):
    return CubicSpline(np.arange(len(row)+1), np.concatenate((row, row[:1])),
                       bc_type="periodic")


def _wrap(u, n):
    x = np.remainder(u, n)
    # Negative numbers very close to zero can round to n after modulo.
    return np.where(x >= n, 0., x)


def _dot(x, y):
    return np.einsum('...i,...i->...', x, y)


def _step(previous, row):
    n = len(row)
    c = _spline(row)
    nearest, k = cKDTree(row).query(previous)
    u = k.astype(float)
    # Newton iteration on half of squared distance, initialized at the closest knot.
    for _ in range(10):
        d = c(u) - previous
        t = c(u, 1)
        second = _dot(t, t) + _dot(d, c(u, 2))
        if np.any(second <= 0):
            raise ValueError("No locally convex projection at a tracked point")
        step = _dot(d, t) / second
        u = _wrap(u - step, n)
        if np.max(np.abs(step)) < 1.e-11:
            break
    p = c(u)
    t = c(u, 1)
    scale = np.linalg.norm(t, axis=-1)
    d = p - previous
    if (np.min(scale) < 1.e-12 or
            np.any(_dot(t, t) + _dot(d, c(u, 2)) <= 0) or
            np.max(np.abs(_dot(d, t)) / scale) > 1.e-9 or
            np.any(np.linalg.norm(d, axis=1) > nearest + 1.e-9)):
        raise ValueError("Normal projection did not converge to a local distance minimum")
    # Reject collapse of labels or a jump between branches on a folded curve.
    gaps = (np.roll(u, -1) - u + .5*n) % n - .5*n
    if not ((np.all(gaps > 1.e-9) or np.all(gaps < -1.e-9))
            and abs(abs(gaps.sum()) - n) < 1.e-7):
        raise ValueError("Projected labels no longer wrap once in cyclic order")
    return u, p


def track(xyz, start):
    """Return (times, knots) wrapped indices for each knot labelled at start.

    xyz has shape (times, knots, 3), without the duplicated endpoint. The
    start argument is a zero-based row index. Computation before start never
    uses a row after start. Computation after start is purely forward.
    """
    x = np.asarray(xyz, dtype=float)
    start = operator.index(start)
    if x.ndim != 3 or x.shape[-1] != 3 or x.shape[1] < 4 or not np.isfinite(x).all():
        raise ValueError("Expected finite (times, knots, 3) geometry")
    nt, n = x.shape[:2]
    if not 0 <= start < nt:
        raise ValueError("Reference index outside observation window")
    if np.any(np.linalg.norm(x - np.roll(x, 1, axis=1), axis=-1) < 1.e-12):
        raise ValueError("Remove duplicate or collapsed knots")
    q = np.empty((nt, n))
    q[start] = np.arange(n)
    for step in (-1, 1):
        previous = x[start]
        for t in range(start+step, nt if step == 1 else -1, step):
            q[t], previous = _step(previous, x[t])
    return q


def sample(values, q):
    """Evaluate scalar or vector data at fractional ring indices, one row at a time.

    values has shape (times, knots, ...). q has shape (times, samples).
    Cubic splines in the spatial index preserve integer reference data.
    For strictly positive values consider sample(log(values), q) before
    taking differences. No interpolation in time is performed.
    """
    v = np.asarray(values)
    u = np.asarray(q, dtype=float)
    if (v.ndim < 2 or u.ndim != 2 or v.shape[0] != u.shape[0] or
            not np.isfinite(u).all() or v.shape[1] < 4):
        raise ValueError("Expected per-time ring values and fractional indices")
    return np.stack([_spline(row)(_wrap(index, v.shape[1])) for row, index in zip(v, u)])
