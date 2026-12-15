"""Independent check of whole-ring deterioration in the four-arm experiment.

Reconstruct each label from the measured geometry. Reference log J is the
label's mean at 46, 47 and 48. At each later time clip each label's
shortfall at zero *before* averaging labels. Integrals use trapezoids at
integer times, including both ends. Positive "net" denotes worse than U.

For each interval the CSV reports arm and control deficit, net excess,
additional harm and avoided harm (the latter two nonnegative and split
before averaging in space and time). Arc weighting uses each trajectory's
current polygon edge lengths. A second comparison uses U's lengths for
both, so the change in weights itself cannot drive that comparison.
The last four-unit mean divides its integral by four. This is a finite
follow-up, not a claim of equilibrium.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
import tracking

HERE = Path(__file__).resolve().parent
BLOCKS = tuple(f"B{m}{a}" for m in (10, 11, 12) for a in (63, 59))
ARMS = "UWSA"
WINDOWS = ((60, 80), (48, 60), (48, 68), (48, 80), (68, 80), (76, 80))
N = 240
START = 46
TIMES = np.arange(START, 81)


def close(a, b, atol=2e-12):
    np.testing.assert_allclose(a, b, rtol=1e-11, atol=atol, equal_nan=False)


def recover(x, j):
    q = tracking.track(x, 48-START)
    return tracking.sample(np.log(j), q), tracking.sample(x, q)


def deficit(logj, positions):
    edges = np.linalg.norm(np.roll(positions, -1, axis=1)-positions, axis=2)
    if not (np.isfinite(edges).all() and np.all(edges > 0)):
        raise ValueError("No collapsed or missing edges allowed")
    weights = (edges + np.roll(edges, 1, axis=1)) / (2*edges.sum(axis=1)[:, None])
    close(weights.sum(axis=1), 1.)
    ref = logj[:3].mean(axis=0)
    d = np.maximum(ref-logj, 0.)
    if not np.isfinite(d).all():
        raise ValueError("Invalid deficit")
    return d, weights


def read_case(path):
    with np.load(path, allow_pickle=False) as v:
        np.testing.assert_array_equal(v["t"], np.arange(81))
        x = v["xyz"][START:].astype(float)
        j = v["J"][START:].astype(float)
        save = v["tracked"][START:]
    if x.shape != (len(TIMES), N, 3) or j.shape != (len(TIMES), N):
        raise ValueError(f"Unexpected measurements in {path}")
    if not (np.isfinite(j).all() and (j > 0).all()):
        raise ValueError(f"Invalid J in {path}")
    logj, positions = recover(x, j)
    close(logj, save)
    # Relocate the seam in every snapshot without changing any physical point.
    shift = 47
    other, other_x = recover(np.roll(x, shift, axis=1), np.roll(j, shift, axis=1))
    err = np.max(abs(np.roll(other, -shift, axis=1)-logj))
    close(err, 0., atol=1e-10)
    close(np.roll(other_x, -shift, axis=1), positions, atol=1e-10)
    return deficit(logj, positions), np.max(abs(logj-save)), err, (x[:3], j[:3])


def cumulative(d):
    y = d.mean(axis=1)
    out = np.r_[0., np.cumsum(np.diff(TIMES) * (y[1:]+y[:-1]) / 2)]
    if not np.all(np.diff(out) >= 0):
        raise ValueError("The cumulative positive shortfall cannot decrease")
    return out


def compare(arm, baseline):
    d, w = arm
    u, v = baseline
    dc, uc = cumulative(d), cumulative(u)
    row = {}
    for lo, hi in WINDOWS:
        a, b = lo-START, hi-START
        # Recompute by a separate spatial and temporal quadrature. Unit dt.
        quad = np.ones((hi-lo+1, 1))
        quad[[0, -1]] = .5
        def area(values, weights):
            region = slice(a, b+1)
            return float(np.sum(quad * values[region] * weights[region]))
        equal = np.full_like(d, 1./N)
        total = area(d, equal)
        control = area(u, equal)
        close(total, dc[b]-dc[a])
        close(control, uc[b]-uc[a])
        harm = area(np.maximum(d-u, 0.), equal)
        benefit = area(np.maximum(u-d, 0.), equal)
        close(total-control, harm-benefit)
        for key, value in dict(deficit=total, control=control, net=total-control,
                               harm=harm, benefit=benefit,
                               arc_net=area(d, w)-area(u, v),
                               common_arc_net=area(d-u, v)).items():
            row[f"{key}_{lo}_{hi}"] = value
    row["mean_net_76_80"] = row["net_76_80"]/4
    row["net_at_80"] = np.mean(d[-1]-u[-1])
    row["arc_net_at_80"] = d[-1]@w[-1] - u[-1]@v[-1]
    close(row["net_48_80"], row["net_48_60"] + row["net_60_80"])
    close(row["net_48_80"], row["net_48_68"] + row["net_68_80"])
    return row


def rows(folder, partial=False):
    for block in BLOCKS:
        path = folder / (block+"U.npz")
        if partial and not path.exists():
            continue
        ref = read_case(path)
        for arm in ARMS:
            code = block + arm
            path = folder / (code+".npz")
            if partial and not path.exists():
                continue
            measured, saved_error, seam_error, prefix = ref if arm=="U" else read_case(path)
            for a, b in zip(prefix, ref[3]):
                np.testing.assert_array_equal(a, b)
            yield dict(code=code, saved_error=saved_error, seam_error=seam_error,
                       **compare(measured, ref[0]))


def self_test():
    phi = np.arange(N)*2*np.pi/N
    x = np.stack((np.cos(phi), np.sin(phi), np.zeros(N)), axis=-1)
    pos = np.tile(x, (len(TIMES), 1, 1))
    j = np.ones((len(TIMES), N))
    j[TIMES >= 49] = np.exp(-.2)
    u = deficit(*recover(pos, j))
    moved = j.copy()
    moved[TIMES >= 49, :N//2] = np.exp(-.4)
    moved[TIMES >= 49, N//2:] = np.exp(.1)
    arm = deficit(*recover(pos, moved))
    r = compare(arm, u)
    # Equal total shortfall can hide exact local compensation.
    close(r["deficit_60_80"], 4.)
    close(r["control_48_80"], (.5+31)*.2)
    close(r["harm_60_80"], 2.)
    close(r["benefit_60_80"], 2.)
    close(r["net_60_80"], 0.)
    close(r["arc_net_60_80"], 0.)
    # A final unit loss at one label contributes a half step at the endpoint.
    z = j.copy()
    z[-1, 0] *= np.exp(-1)
    r = compare(deficit(*recover(pos, z)), u)
    close(r["net_at_80"], 1/N)
    close(r["net_76_80"], .5/N)
    close(r["mean_net_76_80"], .125/N)
    print("Passed positive clipping, opposing changes and endpoint quadrature.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--partial", action="store_true", help="Only audit available branches with U")
    p.add_argument("--data", "--source", type=Path, default=HERE/"data")
    args = p.parse_args()
    self_test()
    if args.self_test:
        return
    report = list(rows(args.data, args.partial))
    if not report:
        raise ValueError("No complete case and control available")
    dest = args.data / ("audit_partial.csv" if args.partial else "audit.csv")
    with dest.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=report[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(report)
    print(f"Checked {len(report)} branches, wrote {dest.name}")


if __name__ == "__main__":
    main()
