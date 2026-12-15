"""Replay a synthetic vortex experiment from measured, signed log-J differences.

The early measurements, final detector records and spatial split are independent
inputs.  The experiment never imports or supplies magnetic route probabilities.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import gzip
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import fmean

DATA = Path(__file__).resolve().parents[1] / "data/synthetic/vortex_persistence"
ASSIGNED = ("AB", "CD", "EF", "GH", "IJ", "KL")
SITES = 240
CODES = {letter + suffix for letter in "ABCDEFGHIJKLM" for suffix in ("", "f")}


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if None in row or None in row.values():
                raise ValueError(f"Malformed record in {path.name}")
            yield row


def series(path, times):
    """Require complete ordered samples. Never clip, interpolate or fill gaps."""
    groups = defaultdict(list)
    for row in rows(path):
        groups[row["code"]].append(row)
    if groups.keys() != CODES:
        raise ValueError(f"Unexpected case set in {path.name}")
    for code, group in groups.items():
        if [int(r["t"]) for r in group] != list(times):
            raise ValueError(f"Wrong observation window for {code} in {path.name}")
    return groups


def number(x):
    value = float(x)
    if not math.isfinite(value):
        raise ValueError("Expected a finite measurement")
    return value


def persistence(samples):
    """Score one chronological 48–60 series, centered on site zero at the pulse."""
    if [int(r["t"]) for r in samples] != list(range(48, 61)):
        raise ValueError("Expected the 13 observations from 48 through 60")
    columns = {"code", "t"} | {f"s{i}" for i in range(SITES)}
    if any(r.keys() != columns for r in samples):
        raise ValueError("Expected exactly 240 signed differences per frame")
    profiles = [[number(r[f"s{i}"]) for i in range(SITES)] for r in samples]
    absolute = [[abs(x) for x in frame] for frame in profiles]
    total = [math.fsum(frame) for frame in absolute]
    local = [math.fsum(frame[-4:] + frame[:5]) for frame in absolute]
    if local[0] == 0 or min(total[-5:]) == 0:
        raise ValueError("Undefined normalization or spatial participation")

    def effective(i):
        return total[i] ** 2 / math.fsum(x*x for x in absolute[i])

    remaining = math.fsum(total[-5:])
    return {
        "local": fmean(local[-5:]) / local[0],
        "ring": fmean(total[-5:]) / total[0],
        "outside": (remaining - math.fsum(local[-5:])) / (5 * total[0]),
        "induced": local[0] / 9,
        "effective_start": effective(0),
        "effective_late": fmean(effective(i) for i in range(-5, 0)),
        "net_to_absolute": abs(math.fsum(x for row in profiles[-5:] for x in row)) / remaining,
        "far_half_share": math.fsum(x for row in absolute[-5:] for x in row[60:181]) / remaining,
    }


def _rms(values):
    return math.sqrt(fmean(x*x for x in values))


def matched(left, right, a, b):
    """Test comparable histories and probe doses without accessing an outcome."""
    if left[0]["code"].endswith("f") != right[0]["code"].endswith("f"):
        raise ValueError("Compare runs on the same spatial grid")

    def differences(field, window):
        return [number(left[i][field]) - number(right[i][field]) for i in window]

    for component in ("closing", "transverse"):
        delta = differences(component, range(1, 60))
        if max(_rms(delta), _rms(delta[-9:])) > .01 or abs(fmean(delta[-9:])) > .003:
            return False
    gap = differences("gap", range(61))
    if max(_rms(gap), abs(gap[-1])) > .065:
        return False
    slopes = [math.fsum((t-55)*number(h[t]["log_j"]) for t in range(50, 61)) / 110
              for h in (left, right)]
    if max(slopes) >= 0 or abs(slopes[0] - slopes[1]) > min(.0004, .15*max(map(abs, slopes))):
        return False
    if abs(fmean(differences("log_j", range(50, 61)))) > .015:
        return False
    for extent in ("raw", "smooth"):
        if max(map(abs, differences(extent, range(10, 61)))) > .05 + 1e-10:
            return False
    dose = abs(a["induced"] - b["induced"]) / max(a["induced"], b["induced"])
    return dose <= .02 and max(a["local"], b["local"]) <= .02


def classify(tail):
    """Read the final 11 checks and independently recorded gap and wall gates."""
    if [int(r["t"]) for r in tail] != list(range(130, 141)):
        raise ValueError("Expected all eleven final checks")
    for field in ("pre_gap", "integer_gap", "wall", "near"):
        if len({int(r[field]) for r in tail}) != 1:
            raise ValueError(f"Inconsistent detector gate: {field}")
    gates = tail[0]
    if int(gates["pre_gap"]) <= 0 or int(gates["wall"]) or int(gates["near"]):
        return "uncertain"
    if any(r["agree"] != "1" or r["loops"] != r["cycles"] for r in tail):
        return "uncertain"
    if all(r["status"] == "tube" and r["loops"] == "1"
           and 0 <= number(r["max_distance"]) <= math.sqrt(3) for r in tail):
        return "return"
    if gates["integer_gap"] == "1" and all(
        r["status"] == "empty" and r["loops"] == "0"
        and min(int(r["open"]), int(r["wopen"])) >= 1 for r in tail
    ):
        return "absent"
    return "uncertain"


def split_metrics(samples):
    """Compare signed nine-site vectors at 58–60, before taking any spatial mean."""
    expected = {(t, offset) for t in range(58, 61) for offset in range(-4, 5)}
    if len(samples) != 27 or {(int(r["t"]), int(r["offset"])) for r in samples} != expected:
        raise ValueError("Incomplete or duplicate split measurements")
    full, near, far = ([number(r[k]) for r in samples] for k in ("full", "near", "far"))
    scale, n, f = (math.hypot(*v) for v in (full, near, far))
    if min(scale, n, f) == 0:
        raise ValueError("Undefined relative error or alignment")

    def error(response):
        return math.dist(full, response) / scale

    return {
        "near_size": n / scale, "far_size": f / scale,
        "alignment_near_far": math.fsum(x*y for x, y in zip(near, far)) / (n*f),
        "error_near": error(near), "error_far": error(far),
        "error_sum": error([x+y for x, y in zip(near, far)]),
    }


def early_comparisons(root):
    """Calculate scores and within-grid matches before opening any follow-up file."""
    signals = series(root / "signed.csv.gz", range(48, 61))
    histories = series(root / "history.csv", range(61))
    scores = {k: persistence(v) for k, v in signals.items()}
    contrasts = {}
    for suffix in ("", "f"):
        for pair in [*map("".join, combinations("ABCDEFGHIJKL", 2)), "GM"]:
            a, b = (letter + suffix for letter in pair)
            contrasts[a, b] = {
                "matched": matched(histories[a], histories[b], scores[a], scores[b]),
                "delta_pp": 100 * (scores[b]["ring"] - scores[a]["ring"]),
            }
    return scores, contrasts


def _phase_only(tail):
    """Exploratory presence count. The density criterion is intentionally omitted."""
    if tail[0]["integer_gap"] != "1" or int(tail[0]["near"]):
        return None
    if any(r["agree"] != "1" or r["loops"] != r["cycles"]
           or min(int(r["open"]), int(r["wopen"])) < 1 for r in tail):
        return None
    counts = {int(r["loops"]) for r in tail}
    return counts.pop() if len(counts) == 1 else None


def replay(root=DATA):
    scores, contrasts = early_comparisons(root)
    tails = series(root / "endpoints.csv", range(130, 141))
    labels = {k: classify(v) for k, v in tails.items()}
    phase = {k: _phase_only(v) for k, v in tails.items()}
    phase_pairs = {}
    assigned, extension, grid_checks = {}, {}, {}
    for suffix, mesh in (("", "original"), ("f", "finer")):
        comparable = []
        for (a, b), item in contrasts.items():
            if a.endswith("f") != bool(suffix):
                continue
            opposed = {labels[a], labels[b]} == {"absent", "return"}
            pair = a[0] + b[0]
            if pair != "GM" and item["matched"]:
                comparable.append(opposed)
                if {phase[a], phase[b]} == {0, 1}:
                    zero, one = (a, b) if phase[a] == 0 else (b, a)
                    phase_pairs[f"{a}-{b}"] = 100 * (scores[zero]["ring"] - scores[one]["ring"])
            if pair in ASSIGNED or pair == "GM":
                output = assigned if pair in ASSIGNED else extension
                output[f"{a}-{b}"] = dict(
                    **item, outcomes=[labels[a], labels[b]],
                    eligible=pair in ASSIGNED and item["matched"] and opposed,
                )
        grid_checks[mesh] = {"matched_among_66": len(comparable),
                             "matched_opposite": sum(comparable)}

    reversals = [f"{a}-{b}" for a, b in ASSIGNED
                 if contrasts[a, b]["delta_pp"] * contrasts[a+"f", b+"f"]["delta_pp"] < 0]
    main = [v for k, v in scores.items() if k[0] != "M"]
    split = defaultdict(list)
    for r in rows(root / "split_sites.csv"):
        if int(r["t"]) >= 58:
            split[r["case"], r["region"], r["outer"]].append(r)
    expected = {(case, region, outer) for case in ("C", "Cf", "G", "Gf")
                for region in ("local", "opposite")
                for outer in (("3", "4", "5") if case == "C" else ("4",))}
    if split.keys() != expected:
        raise ValueError("Unexpected set of field splits")
    return {
        "evidence": "synthetic vortex diagnostics", "cutoff": 60,
        "ranges": {k: [min(v[k] for v in main), max(v[k] for v in main)] for k in main[0]},
        "assigned": assigned, "rank_reversals": reversals,
        "phase_only_zero_minus_one_pp": phase_pairs,
        "retrospective": grid_checks, "known_reference_extension": extension,
        "split_by_case_region_outer": {"/".join(k): split_metrics(v) for k, v in split.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    print(json.dumps(replay(parser.parse_args().data), indent=2, allow_nan=False))
