"""Second decision procedure from topology measurements alone, using the stdlib.

The input CSV contains both graph readers' measurements of the same numerical
field. This independently checks the decision logic, not the underlying fields.
The additional sensitivity rule requires at least two units of joined topology
or an intact rebound at each of the three last integer observations.
"""
import argparse
import csv
from math import fsum, isfinite
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parent
# Use fifths of a unit to keep contact and persistence comparisons exact.
CLOCK = (*range(61*5, 75*5, 5), *range(75*5, 140*5+1))
COUNTS = "nloops cycles nopen wopen bad ambiguous agree edges".split()


def checked(row, tick):
    if float(row["t"]) != tick/5:
        raise ValueError("Missing, duplicated or unordered sample")
    v = {k: int(row[k]) for k in COUNTS}
    if min(v.values()) < 0 or bool(v["cycles"]) != bool(v["edges"]):
        raise ValueError("Graph counts are inconsistent")
    clean = (v["bad"] == v["ambiguous"] == 0 and
             v["nloops"] == v["cycles"] and v["nopen"] == v["wopen"])
    if v["agree"] != int(clean):
        raise ValueError("Graph agreement flag contradicts counts")
    loops = v["cycles"] if clean and v["nopen"] == 1 else None
    line = float(row["open_length"])
    if not isfinite(line) or line < 0 or (loops is not None and line == 0):
        raise ValueError("Invalid open length")
    if loops == 1:
        gap, wall, ring = (float(row[k]) for k in ("gap", "wall", "length"))
        if not all(map(isfinite, (gap, wall, ring))) or gap < 0 or ring <= 0:
            raise ValueError("Invalid pre-contact geometry")
        return loops, line, gap, wall, ring
    return loops, line, None, None, None


def classify(rows):
    """Assess the uninterrupted initial two-component interval and its exit."""
    states = [checked(row, t) for row, t in zip(rows, CLOCK, strict=True)]
    split = next((i for i, v in enumerate(states) if v[0] != 1), len(CLOCK))
    result = dict(verdict="unresolved", strict_verdict="unresolved",
                  intact_prefix=split, first_join_sample="", duration="",
                  prior_gap="", prior_wall="", transferred_fraction="",
                  min_time="", mean_rebound="", end_min_rebound="")
    if split == len(CLOCK):
        j = min(range(split), key=lambda i: states[i][2])
        trough = states[j][2]
        tail = [v[2] for t, v in zip(CLOCK, states) if t >= 130*5]
        last = [v[2] for t, v in zip(CLOCK, states) if t in (138*5, 139*5, 140*5)]
        result.update(min_time=CLOCK[j]/5, mean_rebound=fsum(tail)/len(tail)-trough,
                      end_min_rebound=min(last)-trough)
        if (CLOCK[j] < 130*5 and min(v[3] for v in states) > 3
                and result["mean_rebound"] >= 1):
            result["verdict"] = "no_gap"
            if result["end_min_rebound"] >= 1:
                result["strict_verdict"] = "no_gap"
    elif split and states[split][0] == 0:
        before = states[split-1]
        end = split
        while end+1 < len(states) and states[end+1][0] == 0:
            end += 1
        elapsed = CLOCK[end]-CLOCK[split]
        gain = (states[split][1]-before[1])/before[4]
        result.update(first_join_sample=CLOCK[split]/5, duration=elapsed/5,
                      prior_gap=before[2], prior_wall=before[3], transferred_fraction=gain)
        if before[2] <= 2 and before[3] > 3 and gain >= .5 and elapsed >= 5:
            result["verdict"] = "first_gap"
            if elapsed >= 10:
                result["strict_verdict"] = "first_gap"
    return result


class Controls(unittest.TestCase):
    def trace(self, join=None, duration=10):
        out = []
        for t in CLOCK:
            intact = int(join is None or t < join or t > join+duration)
            out.append(dict(t=t/5, nloops=intact, cycles=intact, nopen=1, wopen=1,
                            bad=0, ambiguous=0, agree=1, edges=50*intact,
                            open_length=80 if intact else 110,
                            gap=1+abs(t-500)*.02, wall=6, length=50))
        return out

    def test_trajectory(self):
        a = self.trace()
        self.assertEqual(classify(a)["strict_verdict"], "no_gap")
        a[-1]["gap"] = 1.1
        self.assertEqual(classify(a)["verdict"], "no_gap")
        self.assertEqual(classify(a)["strict_verdict"], "unresolved")
        a[-1]["wall"] = 3
        self.assertEqual(classify(a)["verdict"], "unresolved")

    def test_persistence(self):
        for span in (4, 5, 9, 10):
            q = classify(self.trace(500, span))
            self.assertEqual(q["verdict"] == "first_gap", span >= 5)
            self.assertEqual(q["strict_verdict"] == "first_gap", span >= 10)
        self.assertEqual(classify(self.trace(699))["verdict"], "unresolved")

    def test_require_contact(self):
        for key, bad in (("gap", 2.01), ("wall", 3), ("open_length", 86)):
            rows = self.trace(500)
            rows[CLOCK.index(499)][key] = bad
            self.assertEqual(classify(rows)["verdict"], "unresolved")

    def test_disagreement(self):
        rows = self.trace(500)
        rows[1].update(agree=0, cycles=0, edges=0)
        self.assertEqual(classify(rows)["verdict"], "unresolved")
        rows[1]["agree"] = 1
        with self.assertRaises(ValueError):
            classify(rows)

    def test_invalid_trace(self):
        for change in ("reverse", "truncate", "duplicate", "count", "nonfinite"):
            a = self.trace()
            if change == "reverse": a.reverse()
            if change == "truncate": a.pop()
            if change == "duplicate": a[4] = a[3]
            if change == "count": a[1]["edges"] = 0
            if change == "nonfinite": a[2]["gap"] = "nan"
            with self.assertRaises(ValueError):
                classify(a)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--test", action="store_true")
    p.add_argument("--dest", type=Path, default=ROOT/"tables"/"confirmation.csv")
    args = p.parse_args()
    if args.test:
        unittest.main(argv=["confirm.py"])
    out = []
    for i in range(1, 9):
        for arm in "UP":
            code = f"R{i}{arm}"
            path = ROOT/"raw"/(code+"_trace.csv")
            if args.partial and not path.is_file():
                continue
            with path.open(newline="") as f:
                out.append(dict(code=code, **classify(csv.DictReader(f))))
    if not out:
        print("No available traces")
        return
    args.dest.parent.mkdir(exist_ok=True, parents=True)
    with args.dest.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"Checked {len(out)} topology traces, "
          f"{sum(r['strict_verdict'] != r['verdict'] for r in out)} changed under stricter rules")


if __name__ == "__main__":
    main()
