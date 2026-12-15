"""Frozen first-reconnection screens. Input rows are deterministic simulations."""
import csv
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
FORECAST_ANGLES = (-68, -63, -61, -59, -49, -40, -33, -28)
LABEL = {"first_gap": 1., "no_gap": 0., "unresolved": np.nan}
SIZES = {"angle": 1, "velocity": 5, "weakest": 6, "burden": 7, "distributed": 8}
MODELS = ["threshold", *SIZES]
PENALTIES = (1., .1, 10.)
FEATURES = ["angle", "approach1", "transverse1", "approach2", "transverse2", "min_logJ"]
PROFILES = [f"loss{i:03}" for i in range(240)]
PAIR_DISTANCE = np.abs(np.subtract.outer(np.arange(240), np.arange(240)))
DISTANT = (np.minimum(PAIR_DISTANCE, 240-PAIR_DISTANCE) >= 60).astype(float)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def distribution(profile):
    """Average weakness and the fraction of deficit-weighted pairs far apart."""
    loss = np.asarray(profile, dtype=float)
    if loss.shape != (240,) or not np.isfinite(loss).all() or loss.min() < 0:
        raise ValueError("Need 240 nonnegative site deficits")
    mass = loss.sum()
    p = loss / mass if mass else loss
    return loss.mean(), float(p @ DISTANT @ p)


def features(rows):
    values = [[*(float(r[k]) for k in FEATURES),
               *distribution([r[k] for k in PROFILES])] for r in rows]
    X = np.asarray(values)
    if not np.isfinite(X).all():
        raise ValueError("Nonfinite predictor")
    return X


def weights(angle):
    """Equal total contribution of each initial field."""
    _, groups, counts = np.unique(angle, return_inverse=True, return_counts=True)
    return 1 / counts[groups]


def expit(z):
    return np.exp(-np.logaddexp(0., -z))


def logistic(x, y, w, penalty):
    """Minimize weighted summed log loss plus (penalty / 2) times slope norm squared."""
    center = np.average(x, axis=0, weights=w)
    scale = np.sqrt(np.average((x-center)**2, axis=0, weights=w))
    scale[scale < 1e-12] = 1.
    X = np.column_stack((np.ones(len(x)), (x-center)/scale))
    coef = np.zeros(X.shape[1])
    strength = np.r_[0., np.repeat(penalty, x.shape[1])]
    for _ in range(80):
        p = expit(X @ coef)
        gradient = X.T @ (w * (p-y)) + strength * coef
        if np.max(np.abs(gradient)) < 1e-11:
            break
        curvature = X.T @ ((w*p*(1-p))[:, None] * X) + np.diag(strength)
        coef -= np.linalg.solve(curvature, gradient)
    else:
        raise ArithmeticError("Logistic fit failed to converge")
    return dict(center=center.tolist(), scale=scale.tolist(), coef=coef.tolist())


def fit(x, y, penalty=1.):
    if set(y) != {0., 1.}:
        raise ValueError("Need two resolved outcome classes in training")
    angle = x[:, 0]
    w = weights(angle)
    a = np.unique(angle)
    cuts = np.r_[-181., (a[1:]+a[:-1])/2, 181.]
    loss = w @ ((angle[:, None] > cuts) != y[:, None])
    thresholds = cuts[np.isclose(loss, loss.min(), rtol=0, atol=1e-12)]
    return dict(threshold=thresholds.tolist(),
                **{name: logistic(x[:, :k], y, w, penalty) for name, k in SIZES.items()})


def apply(model, x):
    scores = [(x[:, :1] > np.asarray(model["threshold"])).mean(axis=1)]
    for name, k in SIZES.items():
        m = model[name]
        standardized = (x[:, :k] - m["center"]) / m["scale"]
        scores.append(expit(m["coef"][0] + standardized @ m["coef"][1:]))
    return np.column_stack(scores)


def crossfit(x, y, penalty=1.):
    """Leave each angle out, including all its pulse siblings and unresolved rows."""
    angles = x[:, 0]
    result = np.empty((len(x), len(MODELS)))
    for a in np.unique(angles):
        test = angles == a
        train = ~test & np.isfinite(y)
        result[test] = apply(fit(x[train], y[train], penalty), x[test])
    return result


def labels(rows, endpoints):
    return np.array([LABEL[endpoints[r["code"]]] for r in rows])


def fit_archive(rows, endpoints):
    """Fit on historical outcomes before evaluating any new angle."""
    if any(float(r["angle"]) in FORECAST_ANGLES for r in rows):
        raise ValueError("Reserved angle in training")
    x = features(rows)
    y = labels(rows, endpoints)
    models = {}
    for control_only in [False, True]:
        control = np.array([r["arm"] == "unforced" for r in rows])
        use = np.isfinite(y) & (control if control_only else True)
        for penalty in PENALTIES:
            name = f"{'controls' if control_only else 'all'}_{penalty:g}"
            models[name] = fit(x[use], y[use], penalty)
    return models


def forecast(model, rows):
    if len(rows) != len(FORECAST_ANGLES) or set(float(r["angle"]) for r in rows) != set(FORECAST_ANGLES):
        raise ValueError("Expected one observation per reserved angle")
    if not all(r["arm"] == "unforced" for r in rows):
        raise ValueError("Driven branch in holdout")
    return apply(model, features(rows))


def bounds(scores, y, angle, baseline):
    """All unresolved-case paired differences at fixed forecasts, no refitting."""
    full = scores[:, MODELS.index("distributed")]
    other = scores[:, MODELS.index(baseline)]
    def change(t):
        return (full-t)**2 - (other-t)**2
    a, b = [change(np.where(np.isfinite(y), y, k)) for k in (0., 1.)]
    return [np.average(z, weights=weights(angle)) for z in (np.minimum(a,b), np.maximum(a,b))]


def summary(name, scores, y, x):
    angle = x[:, 0]
    ok = np.isfinite(y)
    w = weights(angle[ok])
    if len(w) == 0:
        raise ValueError("No resolved observations")
    losses = (scores[ok]-y[ok, None])**2
    avg = np.average(losses, axis=0, weights=w)
    out = dict(panel=name, angles=len(np.unique(angle)), resolved=int(ok.sum()),
               reconnection=int(y[ok].sum()), rebound=int((1-y[ok]).sum()),
               unresolved=int((~ok).sum()), **dict(zip(MODELS, avg)))
    for base in ["velocity", "weakest", "burden"]:
        diff = losses[:, -1] - losses[:, MODELS.index(base)]
        group_diff = [diff[angle[ok] == a].mean() for a in np.unique(angle[ok])]
        drop = [(sum(group_diff)-z)/(len(group_diff)-1) for z in group_diff] if len(group_diff)>1 else [np.nan]
        lower, upper = bounds(scores, y, angle, base)
        out.update({f"delta_{base}": np.average(diff, weights=w),
                    f"wins_{base}": sum(t<0 for t in group_diff),
                    f"omit_min_{base}": min(drop), f"omit_max_{base}": max(drop),
                    f"bound_min_{base}": lower, f"bound_max_{base}": upper})
    return out


def training():
    rows = read(ROOT/"archive.csv")
    endpoints = {r["code"]:r["verdict"] for r in read(ROOT/"archive_labels.csv")}
    return rows, endpoints


def freeze():
    rows, endpoints = training()
    obj = fit_archive(rows, endpoints)
    return json.dumps(obj, indent=1, sort_keys=True) + "\n"
