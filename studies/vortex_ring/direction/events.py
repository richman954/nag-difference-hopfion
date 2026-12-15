"""Score sampled connectivity without any pre-cutoff predictors or model output.

All times are dimensionless. The window begins at 104. Select step=2 for
0.2 spacing on either mesh, step=1 for native 0.1 sensitivity. An event
time is the first sample of a confirmed block. Confirmation requires the
direct ring/line edge and one unit of observed span on the new side.

Joined occupation assigns half of each time step to each adjacent sample.
It includes short and unconfirmed line-only blocks. The first duration is
conditional on a verified first join and uses the same midpoint convention.
When still joined, duration is restricted at the horizon and first_censored
is one. Infinite time behavior cannot be inferred from these labels.

Conditional recurrence means another confirmed join after a confirmed
return. Conditional recovery means at least one confirmed return that spans
20 time units and has a gap >=2 for at least one unit during that block.
A later relapse can coexist with recovery. Zeros mean the criterion was
not observed by the horizon. Missing labels are empty strings, including
conditional outcomes for non-joiners. Unresolved or invalid edges never
connect across a gap. A confirmed positive later block can independently
establish an "any" endpoint. Unknown samples remain outside joined time.
"""
from itertools import groupby
from math import isfinite


def _samples(rows, stop, step):
    if step not in (1, 2) or int(stop) != stop or stop <= 104:
        raise ValueError("Use a whole horizon after 104 and a step of 1 or 2 tenths")
    expected = 1040
    for row in rows:
        t = float(row["t"])
        if not isfinite(t):
            raise ValueError("Invalid time")
        if t < 104 or t > stop:
            continue
        tick = round(10*t)
        if abs(t - tick/10) > 1e-8:
            raise ValueError("Off-grid timestamp")
        if tick % step:
            continue
        if tick != expected:
            raise ValueError("Missing, duplicated or unordered sample")
        yield row
        expected += step
    if expected != 10*stop + step:
        raise ValueError("Incomplete observation window")


def state(row):
    """Distinguish component count, multiple open lines, and reader failure."""
    n, m = int(row["nloops"]), int(row["nopen"])
    if (int(row["agree"]) != 1 or int(row["bad"]) or int(row["ambiguous"])
            or n != int(row["cycles"]) or m != int(row["wopen"])):
        return "unknown"
    if m > 1 and n == 0:
        return "open_multi"
    if m != 1 or n not in (0, 1):
        return "unknown"
    length = float(row["open_length"])
    if not isfinite(length) or length <= 0:
        raise ValueError("Invalid open length")
    if n == 0:
        return "joined"
    gap, wall, ring = (float(row[k]) for k in ("gap", "wall", "length"))
    if not all(map(isfinite, (gap, wall, ring))) or gap < 0 or ring <= 0:
        raise ValueError("Invalid separate-frame geometry")
    return "separate"


def _edge(before, after):
    if before is None or {state(before), state(after)} != {"separate", "joined"}:
        return "", 0
    ring, line = (before, after) if state(before) == "separate" else (after, before)
    ratio = (float(line["open_length"])-float(ring["open_length"]))/float(ring["length"])
    ok = ratio >= .5 and float(ring["gap"]) <= 2 and float(ring["wall"]) > 3
    return ratio, int(ok)


def _clear_time(block, step):
    run = 0
    for row in block:
        run = run + 1 if float(row["gap"]) >= 2 else 0
        if (run-1)*step >= 10:
            return float(row["t"])
    return ""


def _blocks(name, frame, stop, step):
    previous = None
    for seq, (kind, g) in enumerate(groupby(frame, state)):
        block = list(g)
        a, b = (round(float(r["t"])*10) for r in (block[0], block[-1]))
        ratio, ok = _edge(previous, block[0])
        span = (b-a)/10
        end = b == 10*stop
        weight = (2*(b-a) + step*((seq > 0) + (not end)))/20
        verified = int(ok and span >= 1)
        clear = _clear_time(block, step) if kind == "separate" and verified else ""
        recovery_time = max(a/10+20, clear) if span >= 20 and clear != "" else ""
        yield dict(case=name, stop=stop, step=step/10, sequence=seq, state=kind,
                   start=a/10, last=b/10, span=span, mid_duration=weight,
                   censored=int(end), transfer=ratio, local_pass=ok, confirmed=verified,
                   min_wall=min((float(r["wall"]) for r in block), default="")
                   if kind == "separate" else "", clear_t=clear, recovery_t=recovery_time)
        previous = block[-1]


def evaluate(name, rows, stop=180, step=2):
    """Return (summary, intervals), using only the requested sampled window.

    The wall flag screens any separate loop vertex margin <=3, or any
    multiple-open-line frame as a competing event. The latter alone does
    not identify a boundary contact. first_return requires a direct exit
    from the verified first episode. recovery counts any qualifying block.
    """
    frame = list(_samples(rows, stop, step))
    runs = list(_blocks(name, frame, stop, step))
    totals = {s: round(sum(r["mid_duration"] for r in runs if r["state"] == s), 6)
              for s in ("joined", "separate", "unknown", "open_multi")}
    if abs(sum(totals.values()) - (stop-104)) > 1e-7:
        raise ArithmeticError("Inconsistent occupation times")
    min_wall = min((r["min_wall"] for r in runs if r["state"] == "separate"), default="")
    wall = int((min_wall != "" and min_wall <= 3) or totals["open_multi"] > 0)
    start_ok = runs[0]["state"] == "separate"
    onset = runs[1] if start_ok and len(runs) > 1 else None
    join = 0 if start_ok and onset is None else ""
    if onset and onset["state"] == "joined" and onset["confirmed"]:
        join = 1
    result = dict(case=name, stop=stop, step=step/10, join=join, first="", first_return="",
                  duration="", first_span="", first_censored="", recurrence="", recovery="",
                  recovery_t="", recurrence_t="", wall=wall, min_wall=min_wall,
                  state_at_start=runs[0]["state"], end_state=runs[-1]["state"],
                  n_joins=sum(r["confirmed"] for r in runs if r["state"] == "joined"),
                  n_returns=sum(r["confirmed"] for r in runs if r["state"] == "separate"),
                  disagreement=sum(int(r["agree"]) != 1 for r in frame),
                  **totals)
    if join != 1:
        return result, runs
    result.update(first=onset["start"], first_span=onset["span"],
                  first_censored=onset["censored"])
    if onset["censored"]:
        result["duration"] = onset["mid_duration"]
    elif runs[2]["confirmed"] and runs[2]["state"] == "separate":
        result.update(duration=onset["mid_duration"], first_return=runs[2]["start"])

    # Never impute a failed transition. Short blocks with valid edge
    # geometry do not qualify as new events under the one-unit rule.
    unresolved = any(not r["local_pass"] for r in runs[2:])
    result["recurrence"] = result["recovery"] = "" if unresolved else 0
    returned = False
    for r in runs[2:]:
        if not r["local_pass"]:
            returned = False
        if not r["confirmed"]:
            continue
        if r["state"] == "separate":
            returned = True
            if r["recovery_t"] != "" and result["recovery"] != 1:
                result.update(recovery=1, recovery_t=round(r["recovery_t"], 6))
        elif r["state"] == "joined":
            if returned and result["recurrence"] != 1:
                result.update(recurrence=1, recurrence_t=r["start"])
            returned = False
    return result, runs
