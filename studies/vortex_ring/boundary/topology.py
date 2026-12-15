"""Reconstruct one vortex trace from field samples every 0.2 time units.

Connectivity is read independently of any field-signal detector. Snapshots are
triggered by adjacent resolved component counts alone. The external interval
audit decides transfer, persistence and wall clearance. Reappearance does not
identify a material loop. The centroid is the exact arclength mean of a
polygon. The closest-point proxy uses vertices of the ring and open line.
Only the ring closes in the exported curves.
"""
from pathlib import Path
from threading import RLock

import numpy as np
import topcheck as tc

TICKS = tuple(range(1040, 3001, 2))
_domain_lock = RLock()


def state(row):
    """1 means a separate loop, 0 only the open line, -1 unresolved."""
    if (int(row["agree"]) and not int(row["bad"]) and not int(row["ambiguous"])
            and int(row["wopen"]) == int(row["nopen"]) == 1
            and int(row["nloops"]) == int(row["cycles"]) in (0, 1)):
        return int(row["nloops"])
    return -1


def snapshots(states):
    """Use the first loss as reference, with no imputation across gaps.

    For each direct return, keep a ten-unit follow-up only when the same
    separate interval survives to it. Fixed-time snapshots are independent
    of the switch history. Relative outputs stay blank without a pre-frame.
    """
    out = {}
    losses = returns = 0
    for i, (a, b) in enumerate(zip(states, states[1:]), 1):
        if (a, b) == (1, 0):
            losses += 1
            out["pre" if losses == 1 else f"pre{losses}"] = i - 1
        if (a, b) == (0, 1):
            returns += 1
            out["returning" if returns == 1 else f"returning{returns}"] = i
            if i + 50 < len(states) and all(z == 1 for z in states[i:i+51]):
                out["plus10" if returns == 1 else f"plus10_{returns}"] = i + 50
    for label, t in [("t220", 2200), ("final", 3000)]:
        j = (t - TICKS[0]) // 2
        if j < len(states) and states[j] == 1:
            out[label] = j
    return out


def shape_rms(a, b):
    """RMS mismatch after rotation, cyclic shifts and traversal reversal.

    Both inputs are already centered and scaled to unit RMS radius.
    Rotation is proper, so spatial reflections are not fitted.
    """
    best = np.inf
    for y in (b, b[::-1]):
        for j in range(len(y)):
            x = np.roll(y, j, axis=0)
            u, _, vh = np.linalg.svd(x.T @ a)
            rot = u @ np.diag([1., 1., np.linalg.det(u @ vh)]) @ vh
            best = min(best, np.linalg.norm(x @ rot - a) / len(y)**.5)
    return best


def geometry(ring, line):
    """Convert ordered lab-frame vertices into length, axis and shape."""
    x, d = tc.clean(np.asarray(ring, dtype=float), True)
    line = np.asarray(line, dtype=float)
    if len(x) < 4 or d[-1] < 1.e-10 or len(line) < 2:
        raise ValueError("Degenerate loop or open line")
    center = np.average((x[1:] + x[:-1])/2, weights=np.diff(d), axis=0)
    area = np.cross(x[:-1] - center, x[1:] - center).sum(0)/2
    norm = np.linalg.norm(area)
    axis = area/norm if norm > d[-1]**2 * 1.e-12 else None
    dist = np.linalg.norm(x[:-1, None] - line[None], axis=2)
    i, j = np.unravel_index(dist.argmin(), dist.shape)
    at = (x[i] + line[j])/2
    eq = np.array([np.interp(np.arange(256)/256*d[-1], d, u) for u in x.T]).T
    eq -= eq.mean(0)
    rg = np.mean(np.sum(eq**2, axis=1))**.5
    if rg < 1.e-10:
        raise ValueError("No resolvable shape")
    return dict(length=d[-1], rg=rg, area=norm, center=center, axis=axis,
                at=at, eq=eq/rg, gap=dist[i, j], ring=ring, line=line)


def _vertices(path, h, row):
    n, stride = tc._index(h)
    samples = tc._read(path, n)
    table = tc._lookup(n)
    table[samples["id"]] = np.arange(len(samples))
    try:
        q, faces = tc._faces(samples, n, stride, table, True)
        lines, loops, bad = tc._trace(samples, h, n, stride, q, faces)
    finally:
        table[samples["id"]] = -1
    if bad or len(loops) != 1 or len(lines) != 1:
        raise ValueError(f"Unresolved curves in {path}")
    g = geometry(loops[0], lines[0])
    margin = np.min([loops[0] - tc.ORIGIN, tc.ORIGIN + tc.BOX - loops[0]])
    expected = [row["gap"], row["length"], row["wall"], row["open_length"]]
    actual = [g["gap"], g["length"], margin, tc.clean(lines[0], False)[1][-1]]
    if not np.allclose(expected, actual, atol=1.e-8, rtol=0):
        raise ValueError(f"Curve and trace mismatch in {path}")
    return g


def shape_row(name, label, row, g, ref):
    """Use the first pre-loss frame as a common reference when available."""
    result = dict(case=name, snapshot=label, t=row["t"], length=g["length"],
                  fraction_before="", rms_radius=g["rg"], projected_vector_area=g["area"],
                  vertex_gap=row["gap"], wall_margin=row["wall"], center_displacement="",
                  nearest_midpoint_displacement="", acute_axis_deg="", aligned_relative_rms="")
    if ref is not None:
        result.update(fraction_before=g["length"]/ref["length"],
                      center_displacement=np.linalg.norm(g["center"] - ref["center"]),
                      nearest_midpoint_displacement=np.linalg.norm(g["at"] - ref["at"]),
                      aligned_relative_rms=shape_rms(ref["eq"], g["eq"]))
        if g["axis"] is not None and ref["axis"] is not None:
            result["acute_axis_deg"] = np.degrees(np.arccos(np.clip(
                abs(g["axis"] @ ref["axis"]), 0., 1.)))
    for field in ("center", "axis", "at"):
        values = g[field] if g[field] is not None else ("", "", "")
        result.update({field + "_" + c: v for c, v in zip("xyz", values)})
    return result


def _collect(d, name, h):
    files = [d / f"{k:05d}.bin" for k in TICKS]
    trace = [tc.measure(p, h) for p in files]
    states = [state(r) for r in trace]
    targets = snapshots(states)
    full = {0, len(files)-1, *targets.values()}
    for i, (a, b) in enumerate(zip(states, states[1:]), 1):
        if a != b or b == -1:
            full.update([i-1, i])
    for i in sorted(full):
        if tc.measure(files[i], h, full=True) != trace[i]:
            raise ValueError(f"Face optimization disagreement at {files[i]}")
    shapes, curves = [], []
    ref = None
    for label, i in sorted(targets.items(), key=lambda p: p[1]):
        g = _vertices(files[i], h, trace[i])
        if label == "pre":
            ref = g
        shapes.append(shape_row(name, label, trace[i], g, ref))
        for kind in ("ring", "line"):
            for j, (x, y, z) in enumerate(g[kind]):
                curves.append(dict(case=name, snapshot=label, component=kind,
                                   i=j, x=x, y=y, z=z))
    return trace, shapes, curves


def extract(d, name, h, lo, hi):
    """Read only a complete 104–300 trace and restore the reader's domain."""
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    if lo.shape != (3,) or hi.shape != (3,) or not np.all(hi > lo):
        raise ValueError("Expected increasing three-dimensional box limits")
    with _domain_lock:
        old = tc.ORIGIN, tc.BOX
        try:
            tc.ORIGIN, tc.BOX = lo, hi - lo
            tc._index(h)
            return _collect(Path(d), name, h)
        finally:
            tc.ORIGIN, tc.BOX = old
