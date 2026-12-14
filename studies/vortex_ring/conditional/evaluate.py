"""Rebuild numerical tables from exported synthetic data. No external services."""
import sys
import json
from pathlib import Path
import numpy as np
import screen as s


def read_models():
    locked = json.loads((s.ROOT/"coefficients.json").read_text(encoding="utf-8"))
    fitted = json.loads(s.freeze())
    if set(fitted) != set(locked):
        raise ValueError("Mismatched fit list")
    for panel, models in fitted.items():
        np.testing.assert_array_equal(models["threshold"], locked[panel]["threshold"])
        for model in s.SIZES:
            for name, values in models[model].items():
                np.testing.assert_allclose(values, locked[panel][model][name], atol=1e-11, rtol=1e-10)
    return locked


def generate():
    """Construct all predictions before reading any withheld endpoint."""
    old, endpoints = s.training()
    new = s.read(s.ROOT/"holdout.csv")
    known = set(endpoints)
    if known != {v["code"] for v in old} or known.intersection(v["code"] for v in new):
        raise ValueError("Invalid development and holdout split")
    rows = []
    models = read_models()
    for name, model in models.items():
        training, penalty = name.split("_")
        cases = [v for v in old if training == "all" or v["arm"] == "unforced"]
        X = s.features(cases)
        y = s.labels(cases, endpoints)
        for phase, sample, estimate in [
            ("archive", cases, s.crossfit(X, y, float(penalty))),
            ("holdout", new, s.forecast(model, new))
        ]:
            for r, vector, p in zip(sample, s.features(sample), estimate):
                rows.append(dict(panel=phase+"_"+name, code=r["code"], degrees=r["angle"],
                                 mean_loss=vector[-2], far_fraction=vector[-1],
                                 **dict(zip(s.MODELS,p))))
    return rows


def run(output, do_score):
    output.mkdir(parents=True, exist_ok=True)
    predictions = generate()
    s.save(output/"predictions.csv",predictions)
    if not do_score:
        return
    endpoints = {r["code"]:r["verdict"] for name in ("archive","holdout")
                 for r in s.read(s.ROOT/(name+"_labels.csv"))}
    summary = []
    for name in sorted(set(v["panel"] for v in predictions)):
        rows = [v for v in predictions if v["panel"] == name]
        scores = np.array([[v[k] for k in s.MODELS] for v in rows])
        angle = np.array([float(v["degrees"]) for v in rows])
        y = s.labels(rows,endpoints)
        panel = s.summary(name,scores,y,angle[:,None])
        summary.append(panel)
        print(name, "resolved", panel["resolved"], "of", len(y),
              *(f"{k}={panel[k]:.5f}" for k in s.MODELS))
    s.save(output/"scores.csv",summary)
    audit = []
    observed = {r["code"]:r for r in predictions if r["panel"]=="archive_all_1"}
    for row in s.read(s.ROOT/"matched.csv"):
        yes, no = observed[row["reconnect"]], observed[row["rebound"]]
        if yes["degrees"] != no["degrees"] or row["prefix_ok"] != "1" or row["full_motion"] != "1":
            raise ValueError("Ineligible opposite pair")
        if endpoints[yes["code"]] != "first_gap" or endpoints[no["code"]] != "no_gap":
            raise ValueError("Matched ordering reversed")
        changes = {k+"_diff": yes[k]-no[k] for k in [*s.MODELS,"mean_loss","far_fraction"]}
        audit.append(dict(**row, **changes))
    n = len(set(r["angle"] for r in audit))
    print(len(audit), "opposite pairs from",n,"angle family or families")
    print("Within-family replication", "insufficient" if n<2 else "available for inspection")
    s.save(output/"opposite.csv", audit)


if __name__ == "__main__":
    args = sys.argv[1:]
    if len(args)>2 or (args and args[0] not in ("--predict","--score")):
        raise SystemExit("python -B evaluate.py [--predict|--score] [output_directory]")
    run(Path(args[1]) if len(args)==2 else s.ROOT, not args or args[0]!="--predict")
