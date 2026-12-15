"""Check line/loop transfer against each archived change in component counts.

Run "python transfer.py TRACE_DIR OUT_DIR" where TRACE_DIR contains
<case>_trace.csv files. The fixed default window is 112 through 180 in
dimensionless time, sampled every 0.2. No model scores or case outcomes enter.

A disappearance has one closed loop and one open line before the transition,
then one open line only. A return is the reverse graph change. The same
local tests are applied to the separated side of either flat sample pair:
gap <= 2, wall clearance > 3, and (open length on joined side minus open
length on separated side) / separated ring length >= 1/2. Applying those
criteria to a return is an exploratory symmetry check. It does not label
an old loop's identity. Persistence is tabulated independently.

"Gap" is the distance between the nearest sampled polyline vertices, not an
exact curve-to-curve minimum. Lengths are those of the interpolated zero
polylines. A relative transfer close to 1 supports local length accounting.
It does not guarantee conservation of length, circulation, topology, vortex
identity, shape, or field recovery. Both graph procedures use the same
sparse data. Unresolved events between samples or within a cell may be missed.

Output uses two CSVs, transfer_edges.csv and transfer_paths.csv. Blank means
inapplicable. In particular, no remaining closed loop is never a loop of
length zero. Times on adjacent rows bound a sampled change. Span is the
last sample minus the first in the new state, not the duration between
successive onsets. Right-censored spans are observed lower bounds, assuming
no hidden changes. Trajectories can have repeated transitions and shared
parents. Descriptive counts are not independent draws.
"""
import argparse
import csv
from decimal import Decimal
from math import isfinite
from pathlib import Path

INPUT = "_trace.csv"
COUNTS = "nloops cycles nopen wopen bad ambiguous agree edges".split()
GEOM = ("gap", "wall", "length")
EDGE_FIELDS = """
case event episode direction t_before t_after loops_before loops_after
open_before open_after ring_before ring_after winding_edges_separate
total_before total_after signed_change_total relative_change_total
gap_separate wall_separate transferred_length transfer_fraction
gap_pass wall_pass transfer_pass local_pass span_after censored_after
persistence_1 persistence_2 return_over_prejoin return_over_first_prejoin
""".split()


def parse_sample(raw, time):
    """Reject missing or nonbinary topology rather than inventing reversals."""
    if Decimal(raw["t"]) != time:
        raise ValueError(f"Missing or duplicate sample at {time}")
    c = {k: int(raw[k]) for k in COUNTS}
    if min(c.values()) < 0 or bool(c["edges"]) != bool(c["cycles"]):
        raise ValueError(f"Invalid graph counts at {time}")
    if (c["bad"] or c["ambiguous"] or c["nopen"] != 1 or c["wopen"] != 1
            or c["nloops"] != c["cycles"] or c["agree"] != 1
            or c["nloops"] not in (0, 1)):
        raise ValueError(f"Unresolved or nonbinary graph at {time}")
    sample = dict(t=time, loops=c["nloops"], edges=c["edges"])
    for key in ("open_length",) + GEOM:
        if key in GEOM and not sample["loops"]:
            if raw[key].strip():
                raise ValueError(f"Unexpected ring geometry at {time}")
            sample[key] = None
            continue
        number = float(raw[key])
        if (not isfinite(number) or number < 0
                or (key.endswith("length") and number == 0)):
            raise ValueError(f"Invalid {key} at {time}")
        sample[key] = number
    sample["total"] = sample["open_length"] + (sample["length"] or 0.0)
    return sample


def read_samples(path, start, stop, step):
    """Select and verify every scheduled observation in the analysis window."""
    if not all(t.is_finite() for t in (start, stop, step)):
        raise ValueError("Nonfinite time grid")
    if not (step > 0 and stop > start and (stop-start) % step == 0):
        raise ValueError("Invalid time grid")
    samples = []
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if start <= Decimal(row["t"]) <= stop:
                samples.append(parse_sample(row, start + len(samples)*step))
    if len(samples) != 1 + (stop-start)/step:
        raise ValueError("Incomplete time grid")
    if samples[0]["loops"] != 1:
        raise ValueError("Window begins without a separate loop. First loss is left censored")
    return samples


def qualifies(span, censored, target):
    return 1 if span >= target else (None if censored else 0)


def edge(name, number, before, after, span, censored, first, latest):
    loss = bool(before["loops"])
    separate, joined = (before, after) if loss else (after, before)
    transferred = joined["open_length"] - separate["open_length"]
    fraction = transferred/separate["length"]
    checks = (separate["gap"] <= 2, separate["wall"] > 3, fraction >= .5)
    delta = after["total"] - before["total"]
    return dict(
        case=name, event=number, episode=(number+1)//2,
        direction="loss" if loss else "return",
        t_before=before["t"], t_after=after["t"],
        loops_before=before["loops"], loops_after=after["loops"],
        open_before=before["open_length"], open_after=after["open_length"],
        ring_before=before["length"], ring_after=after["length"],
        winding_edges_separate=separate["edges"],
        total_before=before["total"], total_after=after["total"],
        signed_change_total=delta, relative_change_total=delta/before["total"],
        gap_separate=separate["gap"], wall_separate=separate["wall"],
        transferred_length=transferred, transfer_fraction=fraction,
        gap_pass=int(checks[0]), wall_pass=int(checks[1]),
        transfer_pass=int(checks[2]), local_pass=int(all(checks)),
        span_after=span, censored_after=int(censored),
        persistence_1=qualifies(span, censored, 1),
        persistence_2=qualifies(span, censored, 2),
        return_over_prejoin=None if loss else after["length"]/latest["length"],
        return_over_first_prejoin=None if loss else after["length"]/first["length"])


def audit(name, samples):
    starts = [i for i in range(1, len(samples))
              if samples[i-1]["loops"] != samples[i]["loops"]]
    first = latest = None
    events = []
    for j, i in enumerate(starts):
        before, after = samples[i-1], samples[i]
        if before["loops"]:
            latest = before
            if first is None:
                first = before
        censored = j + 1 == len(starts)
        end = samples[-1] if censored else samples[starts[j+1]-1]
        events.append(edge(name, j+1, before, after, end["t"]-after["t"],
                           censored, first, latest))
    origin, final = samples[0], samples[-1]
    returns = [v for v in events if v["direction"] == "return"]
    path = dict(
        case=name, start=origin["t"], stop=final["t"], n_samples=len(samples),
        n_losses=len(events)-len(returns), n_returns=len(returns),
        local_failures=sum(1-v["local_pass"] for v in events),
        first_loss=events[0]["t_after"] if events else None,
        first_return=returns[0]["t_after"] if returns else None,
        first_return_over_prejoin=returns[0]["return_over_prejoin"] if returns else None,
        loops_end=final["loops"], gap_end=final["gap"],
        ring_start=origin["length"], ring_end=final["length"],
        first_prejoin_ring=first["length"] if first else None,
        ring_end_over_first_prejoin=final["length"]/first["length"]
            if first and final["loops"] else None,
        ring_end_over_start=final["length"]/origin["length"] if final["loops"] else None,
        open_start=origin["open_length"], open_end=final["open_length"],
        open_end_over_start=final["open_length"]/origin["open_length"],
        total_end_over_start=final["total"]/origin["total"])
    return events, path


def save(path, forms, fields):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(forms)


def run(raw, out, start=Decimal("112"), stop=Decimal("180"), step=Decimal("0.2")):
    """Strict mode. A single ambiguous trajectory stops the whole audit."""
    events, paths = [], []
    for path in sorted(raw.glob("*" + INPUT)):
        try:
            samples = read_samples(path, start, stop, step)
            edges, summary = audit(path.name[:-len(INPUT)], samples)
        except (ArithmeticError, KeyError, ValueError) as error:
            raise ValueError(f"{path.name}: {error}") from error
        events.extend(edges)
        paths.append(summary)
    if not paths:
        raise ValueError(f"No *{INPUT} files in {raw}")
    out.mkdir(parents=True, exist_ok=True)
    save(out/"transfer_edges.csv", events, EDGE_FIELDS)
    save(out/"transfer_paths.csv", paths, list(paths[0]))
    print(f"Checked {len(paths)} paths, {len(events)} changes, "
          f"{sum(r['local_failures'] for r in paths)} local failures.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("trace_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--start", type=Decimal, default=Decimal("112"))
    parser.add_argument("--stop", type=Decimal, default=Decimal("180"))
    parser.add_argument("--step", type=Decimal, default=Decimal("0.2"))
    opts = parser.parse_args()
    run(opts.trace_dir, opts.output_dir, opts.start, opts.stop, opts.step)
