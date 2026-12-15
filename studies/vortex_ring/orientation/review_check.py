"""Retrospective checks from saved measurements, independent of study modules.

    python review_check.py ../direction results

Reads raw/{training,features,forecasts}.csv, results/outcomes.csv and raw/*_trace.csv.
Requires Python 3.10+ and NumPy. No PDE integration, prediction tuning or label edits.
"""
import argparse
import csv
import json
from collections import Counter
from itertools import groupby
from pathlib import Path
from statistics import mean
import numpy as np


def read(file):
    with file.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save(file, rows):
    with file.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def predictors(root, test):
    """Refit the joined-time models by augmented least squares."""
    train = [r for r in read(root/"raw/training.csv") if r["transfer"] == "0"]
    counts = Counter(r["family"] for r in train)
    assert len(train) == 78 and len(counts) == 40 and len(test) == 28
    assert all(r["family"] not in counts for r in test)
    w = np.array([1/(len(counts)*counts[r["family"]]) for r in train])
    y = np.array([float(r["joined"]) for r in train])
    names = "gap point_gap axial lateral curvature radius speed closing projection logJ logA".split()
    x = np.array([[float(r[k]) for k in names] for r in train+test])
    n = len(train)
    z = x - w@x[:n]
    sd = np.sqrt(w@(z[:n]**2))
    z /= sd

    # Residualize the standardized A on standardized J-model inputs. The columns
    # have zero weighted mean. Projecting in these units absorbs the intercept.
    design = np.sqrt(w[:, None])*z[:n]
    gamma = np.linalg.lstsq(design[:, :-1], design[:, -1], rcond=None)[0]
    short = z[:, -1]-z[:, :-1]@gamma
    rho = float(np.sqrt(w@short[:n]**2))
    T = np.eye(z.shape[1])
    T[:, -1] = np.r_[-gamma, 1]/rho
    u = z@T
    assert np.allclose(u[:, -1], short/rho, rtol=0, atol=1e-11)

    def fit(data, penalty_root=None):
        # Minimize weighted squared error plus ||P beta||^2 / 4, free intercept.
        k = data.shape[1]
        P = np.eye(k) if penalty_root is None else penalty_root
        a = np.column_stack((np.ones(len(data)), data))
        design = np.vstack((np.sqrt(w[:, None])*a[:n], np.column_stack((np.zeros(k), .5*P))))
        coef = np.linalg.lstsq(design, np.r_[np.sqrt(w)*y, np.zeros(k)], rcond=None)[0]
        return a[n:]@coef

    cap = np.clip(u, -4, 4)
    scale = np.diag(np.r_[np.ones(z.shape[1]-1), rho])
    predictions = {
        "J": fit(np.clip(z[:, :-1], -4, 4)),
        "JA": fit(np.clip(z, -4, 4)),
        "JA_residual": fit(cap),
        "same_cap_raw_scale": fit(cap@scale),
        "remove_residual_cap": fit(np.column_stack((cap[:, :-1], u[:, -1]))),
        "direct_unclipped": fit(z),
        "direct_penalty_in_residual": fit(u, T),
        "residual_unclipped": fit(u),
        "residual_penalty_in_direct": fit(z, np.linalg.inv(T)),
    }
    diffs = {
        "direct_penalty": float(max(abs(predictions["direct_unclipped"]-predictions["direct_penalty_in_residual"]))),
        "residual_penalty": float(max(abs(predictions["residual_unclipped"]-predictions["residual_penalty_in_direct"]))),
        "scale_as_penalty": float(max(abs(predictions["same_cap_raw_scale"]-fit(cap, np.linalg.inv(scale))))),
    }
    assert max(diffs.values()) < 1e-8
    fit_info = dict(sd_logA=float(sd[-1]), sd_residual=rho*float(sd[-1]), ratio=1/rho,
                    variance_explained=1-rho**2, equivalent_penalty_multiplier=1/rho**2,
                    maximum_unbounded_prediction_discrepancies=diffs)
    # Bound predictions the same way for every model. Input clipping is separate.
    bounded = {k: np.clip(p, 0, 76) for k, p in predictions.items()}
    saved = {r["case"]: r for r in read(root/"raw/forecasts.csv") if r["target"] == "joined"}
    error = max(abs(v[i]-float(saved[t["case"]][k])) for i, t in enumerate(test)
                for k, v in bounded.items() if k in ("J", "JA", "JA_residual"))
    assert error < 5.1e-11, error
    fit_info["max_difference_from_saved_forecasts"] = float(error)
    return bounded, fit_info


def state(r):
    if (r["agree"], r["bad"], r["ambiguous"], r["nopen"], r["wopen"]) != ("1","0","0","1","1"):
        return "unknown"
    if r["cycles"] != r["nloops"]:
        return "unknown"
    return {"1":"separate", "0":"joined"}.get(r["nloops"], "unknown")


def check_times(root, test):
    """Check the common-cadence cohorts and matched time windows in this study."""
    source = read(root/"results/outcomes.csv")
    obs = {(r["case"], int(r["stop"])): r for r in source if r["step"] == "0.2"}
    lags, times, excluded = [], {}, {180: [], 240: []}
    for t in test:
        case = t["case"]
        raw = read(root/"raw"/(case+"_trace.csv"))
        ticks = {round(float(r["t"])*10): r for r in raw}
        for stop in (180, 240):
            track = [ticks[j] for j in range(1040, 10*stop+1, 2)]
            saved = obs[case, stop]
            blocks = [(k,list(g)) for k, g in groupby(track, state)]
            states = [k for k,_ in blocks]
            assert saved["wall"] == "0"
            assert min(float(r["wall"]) for r in track if state(r) == "separate") > 3
            assert ("unknown" in states) == (float(saved["unknown"]) > 0)
            if "unknown" in states:
                excluded[stop].append(case)
                continue
            assert states in (["separate"], ["separate","joined"], ["separate","joined","separate"])
            assert (saved["join"] == "1") == (len(states) > 1)
            flags = [int(state(r) == "joined") for r in track]
            joined = (sum(flags)*2-flags[0]-flags[-1])/10
            assert joined == float(saved["joined"])
            if stop == 180:
                times[case] = joined
            if len(states) == 1:
                continue
            first = float(blocks[1][1][0]["t"])
            assert first == float(saved["first"])
            for (_, prev), (after, now) in zip(blocks,blocks[1:]):
                loop, line = (prev[-1],now[0]) if after == "joined" else (now[0],prev[-1])
                assert len(now) >= 6 and float(loop["gap"]) <= 2
                assert float(line["open_length"])-float(loop["open_length"]) >= .5*float(loop["length"])
            if stop == 180:
                assert len(states) == 2 and abs(joined-(180.1-first)) < 1e-9
                continue
            assert len(states) == 3 and saved["recurrence"] == "0"
            back = blocks[2][1]
            pos = next(i for i in range(100,len(back))
                       if any(all(float(r["gap"]) >= 2 for r in back[j-5:j+1]) for j in range(5,i+1)))
            second, sustained = float(back[0]["t"]), float(back[pos]["t"])
            assert (second,sustained) == (float(saved["first_return"]),float(saved["recovery_t"]))
            lags.append(dict(case=case, family=t["family"], mesh=t["mesh"], first=first,
                             first_return=second, sustained=sustained,
                             lag_return=round(second-first,1), lag_sustained=round(sustained-first,1),
                             from_join=round(stop-first,1), from_return=round(stop-second,1),
                             from_sustained=round(stop-sustained,1)))
    return times, lags, excluded


def scores(test, times, estimates):
    frequency = Counter(t["family"] for t in test if t["case"] in times)
    rows = []
    for grid in "cf":
        for complete in (False,True):
            ids = [i for i,t in enumerate(test) if t["case"] in times and t["mesh"]==grid
                   and (not complete or frequency[t["family"]]==4)]
            families = sorted({test[i]["family"] for i in ids})
            def mae(p):
                return mean(mean(abs(float(p[i])-times[test[i]["case"]]) for i in ids
                                 if test[i]["family"] == fam) for fam in families)
            loss = {k:mae(v) for k,v in estimates.items()}
            gain = 100*(1-loss["JA_residual"]/loss["J"])
            rows.append(dict(mesh=grid, cohort="complete" if complete else "declared",
                             n=len(ids), groups=" ".join(families), residual_gain_pct=gain, **loss))
    return rows


def main(root, out):
    out.mkdir(exist_ok=True,parents=True)
    test = read(root/"raw/features.csv")
    p, report = predictors(root,test)
    times,lags,excluded = check_times(root,test)
    stats = scores(test,times,p)
    report["excluded"] = excluded
    for g in "cf":
        v = [r for r in lags if r["mesh"]==g]
        summary = {k:[min(x[k] for x in v),max(x[k] for x in v)] for k in
                   ("lag_return","lag_sustained","from_join","from_return","from_sustained")}
        report[g] = dict(scorable_joiners=len(v), families=sorted({r["family"] for r in v}),
                         returned_by_100=sum(x["lag_return"]<=100 for x in v),
                         sustained_by_100=sum(x["lag_sustained"]<=100 for x in v), **summary)
    save(out/"audit_joined_mae.csv",stats)
    save(out/"audit_equal_lag.csv",lags)
    (out/"audit_checks.json").write_text(json.dumps(report, indent=2)+"\n",encoding="utf-8")
    print("Checked 84 frozen joined-time forecasts and",len(lags),"scorable return histories.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.source, args.out)
