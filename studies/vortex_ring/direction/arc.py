"""Nearest-arc geometry and directional gradient scales for one GP checkpoint.

The 30-point window is reselected independently in each observation. Its
points are geometrical samples and cannot establish material identity. All
logarithms in row are means of per-point natural logarithms.
"""
import numpy as np
from scipy.spatial import cKDTree

from features import _core
from observe import dot, eg, energy, norm, stencil


def scales(D):
    """Singular scales, area factor and imbalance of a stack of 2 × 3 Jacobians."""
    D = np.asarray(D, dtype=float)
    if D.ndim != 3 or D.shape[1:] != (2, 3) or not np.isfinite(D).all():
        raise ValueError("Expected a finite series of 2 by 3 Jacobians")
    s1, s2 = np.linalg.svd(D, compute_uv=False).T
    J = norm(np.cross(D[:, 0], D[:, 1]))
    if (s2 <= 0).any() or (s1 < s2).any() or (J <= 0).any():
        raise ValueError("Degenerate field Jacobian")
    A = s1 / s2
    np.testing.assert_allclose(s1*s2, J, atol=1e-13, rtol=1e-10)
    np.testing.assert_allclose(A, J / s2**2, atol=1e-12, rtol=1e-10)
    return J, s1, s2, A


def summarize(x, line, v, J, s2, A):
    """Use the same angle convention, window, and dynamics as features.measure."""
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
                      logJ=np.log(J), logsv=np.log(s2))
    row = {k: float(z[ids].mean()) for k, z in quantities.items()}
    row.update(point_gap=float(gap.min()), start=start,
               logA=row['logJ'] - 2*row['logsv'])
    np.testing.assert_allclose(row['logA'], np.log(A[ids]).mean(),
                               atol=1e-12, rtol=1e-10)
    if not np.isfinite(list(row.values())).all():
        raise ValueError('Non-finite arc measurement')
    return row, gap


def measure(path, h):
    """Return the nearest-arc row and arrays for all 240 ring locations.

    Independent evaluation of the two gradient rows on the original
    interpolation stencil verifies the projected J and smaller scale.
    """
    _, field = energy.load(path, h)
    q, j, sv, v, seed = _core(field, h)
    x = q[:240]
    _, lo, w = stencil(field, seed[:240], h)
    vals, grad = eg.interp(w.reshape(-1, 4, 4, 4), (x-eg.origin)/h - lo, h)
    if not np.isfinite(vals).all() or np.max(np.abs(vals)) > 1e-6:
        raise ValueError("Projected positions missed the vortex core")
    J, s1, s2, A = scales(np.stack((grad.real, grad.imag), axis=1))
    np.testing.assert_allclose(J, j[:240], rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(s2, sv[:240], rtol=1e-10, atol=1e-12)
    # Keep legacy values for bitwise comparison with the training archive.
    row, gap = summarize(x, q[240:], v, j[:240], sv[:240], A)
    return row, dict(xyz=x, J=J, s1=s1, s2=s2, A=A, gap=gap)
