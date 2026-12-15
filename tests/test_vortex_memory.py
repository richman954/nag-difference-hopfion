"""CI checks use only the standard library and the public numerical records."""
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]/"studies"/"vortex_ring"
HERE = ROOT/"memory"
DATA = HERE/"records"


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def test_replay_inventory():
    for name in ("split", "dose", "forecast", "memory"):
        folder = ROOT/name
        for line in (folder/"SHA256SUMS").read_text().splitlines():
            digest, path = line.split("  ", 1)
            assert sha256((folder/path).read_bytes()).hexdigest() == digest, path
        assert not list(folder.rglob("*.pdf"))


def test_forced_separation_and_factorial_inputs():
    locked = rows(DATA/"locked.csv")
    assert len(locked) == 8
    scenarios = {(float(x["angle"]), float(x["offset"]), float(x["chirp"])) for x in locked}
    assert scenarios == set(product([-63.5, -60.5], [-.35, .35], [-.055, .055]))
    for x in locked:
        start, projected = int(x["initial"]), int(x["projected"])
        assert (start-projected) % 240 == 120
        assert int(x["shared"]) == 0


def test_actual_recovery_and_cancellation():
    curves = rows(DATA/"curves.csv")
    for row in rows(DATA/"locked.csv"):
        arc = [r for r in curves if r["case"] == row["case"]]
        assert [int(r["time"]) for r in arc] == list(range(49))
        z = [float(r["weak_arc_logJ"]) for r in arc]
        dip = min(z[1:39])
        assert z[0] - dip >= .02
        assert min(z[46:49]) >= dip + .8*(z[0]-dip)
        steps = [b-a for a,b in zip(z,z[1:])]
        assert abs(sum(steps)-float(row["signed"])) < 1e-12
        assert abs(sum(map(abs,steps))-float(row["total_variation"])) < 1e-12
    assert all(int(r["temporary_recovery"]) == 0 for r in rows(DATA/"legacy.csv"))


def test_forecasts_and_posthoc_control():
    scores = rows(DATA/"scores.csv")
    primary = rows(DATA/"locked.csv")
    for method,expected in [("initial",0),("drawdown",0),("net",0),
                            ("variation",0),("near",6),("combined",6)]:
        selected = [r for r in scores if r["rule"] == method]
        assert len(selected) == len(primary)
        assert sum(int(r["hit"]) for r in selected) == expected
        for a,b in zip(selected,primary):
            assert a["case"] == b["case"] and a["predicted"] == b[method]
            d = abs(int(a["predicted"])-int(a["observed"]))
            assert int(a["hit"]) == int(min(d,240-d) <= 15)
    baselines = rows(DATA/"posthoc.csv")
    assert sum(int(r["hit"]) for r in baselines if r["rule"] == "fixed 225") == 6


def test_outcome_timing_and_followup():
    for case in rows(DATA/"results.csv"):
        key = case["case"]
        short = rows(DATA/(key+"140_trace.csv"))
        assert len(short) == 340
        assert all(x["agree"] == "1" and x["nloops"] == x["cycles"] == "1"
                   for x in short if float(x["t"]) <= 100)
        if case["verdict140"] == "unresolved":
            long = rows(DATA/(key+"180_trace.csv"))
            assert len(long) == 540 and long[:340] == short
            assert case["verdict180"]
        else:
            assert not case["verdict180"]
        if case["verdict140"] == "first_gap":
            assert float(case["first_join"]) > 100


def test_prior_censoring_survives_export():
    shifted = rows(ROOT/"forecast"/"offset"/"tables"/"Offset_results.csv")
    preempted = [r for r in shifted if r["field"] == "X3"]
    assert len(preempted) == 2
    for row in preempted:
        assert float(row["first_join"]) < 97 and row["observed_97_100"] == ""
        assert row["motion_hit"] == row["angle_hit"] == ""
    residuals = rows(ROOT/"dose"/"tables"/"residual.csv")
    assert all(r["status"] == "unresolved" and not r["mean_excess_97_100"] for r in residuals)
