"""Pointwise transverse gradient measurements for a complex field on a zero line.

All vectors are expressed in the same orthonormal spatial coordinates. Each row
of D holds the gradient of one field component (real, imaginary). All validity
flags concern floating-point degeneracy only. Grid resolution and interpolation
errors must be assessed independently.
"""
import numpy as np

_GUARD = 32 * np.finfo(np.float64).eps


def _real(x, name):
    if np.iscomplexobj(x):
        raise ValueError(f"{name} must be real")
    x = np.asarray(x, dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError(f"{name} must be finite")
    return x


def _ratio(a, b, use):
    return np.divide(a, b, where=use, out=np.full_like(a, np.nan))


def _direction(out, D, basis, direction, suffix):
    # Project onto the transverse plane via its two orthonormal basis vectors.
    # Rescale before normalization so the test is independent of input units.
    scale = np.max(np.abs(direction), axis=1, keepdims=True)
    unit = _ratio(direction, scale, scale > 0)
    unit = unit / np.linalg.norm(unit, axis=1, keepdims=True)
    coeff = np.einsum("nij,nj->ni", basis, unit)
    size = np.linalg.norm(coeff, axis=1)
    valid = out["valid_core"] & (size > _GUARD)
    e = np.einsum("ni,nij->nj", _ratio(coeff, size[:, None], valid[:, None]), basis)
    # ||D e||² is e^T G e. Computing the squared norm keeps it nonnegative.
    q = np.sum(np.einsum("nij,nj->ni", D, e) ** 2, axis=1)
    align = np.sum(out["weak"] * e, axis=1) ** 2
    out["fraction" + suffix] = np.where(out["valid_core"], np.minimum(size, 1.), np.nan)
    out["valid_e" + suffix] = valid
    out["e" + suffix] = e
    out["q" + suffix] = q
    out["align" + suffix] = np.minimum(align, 1.)


def metrics(D, separation, relative_velocity):
    """Return arrays for n Jacobians (n,2,3) and two direction arrays (n,3).

    The primary e is the normalized transverse projection of separation.
    The _v fields use relative_velocity. fraction is the projected length
    divided by the initial length. A zero input direction has undefined
    fraction. The sign of weak is arbitrary, so use align or dyadic products
    when comparing axes. tangent follows grad Re(psi) cross grad Im(psi).

    Undefined quantities are NaN. A rank-deficient core has no resolved
    transverse plane. Isotropy precludes naming a weak axis but permits q.
    A vanishing projected direction precludes e, q and align for that direction.
    """
    D = _real(D, "D")
    if D.ndim != 3 or D.shape[1:] != (2, 3):
        raise ValueError("D must have shape (n,2,3)")
    x = _real(separation, "separation")
    v = _real(relative_velocity, "relative_velocity")
    if x.shape != (len(D), 3) or v.shape != x.shape:
        raise ValueError("Directions must both have shape (n,3) matching D")

    u, s, basis = np.linalg.svd(D, full_matrices=False)
    s1, s2 = s.T
    G = D.transpose(0, 2, 1) @ D
    trace = np.trace(G, axis1=1, axis2=2)
    # The ratio form equals (s1² - s2²) / trace and is scale invariant.
    r = _ratio(s2, s1, s1 > 0)
    gap = (1 - r) * (1 + r) / (1 + r * r)
    core = r > _GUARD
    axis = core & (gap > _GUARD)
    tangent = np.cross(basis[:, 0], basis[:, 1]) * np.sign(np.linalg.det(u))[:, None]
    out = dict(G=G, s1=s1, s2=s2, J=s1*s2, A=_ratio(s1, s2, core), trace=trace,
               tangent=np.where(core[:, None], tangent, np.nan),
               weak=np.where(axis[:, None], basis[:, 1], np.nan),
               gap_rel=gap, valid_core=core, valid_axis=axis)
    _direction(out, D, basis, x, "")
    _direction(out, D, basis, v, "_v")
    return out
