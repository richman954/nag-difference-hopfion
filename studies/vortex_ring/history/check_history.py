"""Recompute descriptive contrasts from archived synthetic measurements."""

import argparse
import csv
from collections import Counter
from itertools import combinations
from math import isclose
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
METHODS = ("neighbor", "positive", "negative", "steepest", "weakest", "projected")


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def table(name, size):
    with (HERE / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == size, f"{name} row count")
    require(all(None not in row and None not in row.values() for row in rows), name)
    return rows


def relative_spread(values):
    """Full range divided by mean, for positive energy additions."""
    require(min(values) > 0, "nonpositive dose")
    return (max(values) - min(values)) / mean(values)


def check_response():
    cuts = table("Recovery_results", 12)
    require(len({(r["domain"], r["drive"], r["h"]) for r in cuts}) == 12, "cut design")
    for r in cuts:
        require(float(r["pre56_pct"]) <= 2 and float(r["intact_max_pct"]) <= 2, r["case"])
        require(float(r["cut58_pct"]) > 2 >= float(r["cut60_pct"]), r["case"])
    shell = [r for r in cuts if r["dense_weaken_shell_signed_at_peak_pct"]]
    require(len(shell) == 2 and all(float(r["dense_weaken_shell_signed_at_peak_pct"]) > 2
                                  and float(r["dense_strengthen_shell_signed_at_peak_pct"]) < -2
                                  for r in shell), "shell controls")
    remote = table("Remote_results", 596)
    zero = [r for r in remote if r["study"] == "zero_work"]
    require(len(zero) == 54 and max(abs(float(r["work"])) for r in zero) < 4e-17, "work")
    opposite = Counter(r["case"] for r in zero
                       if float(r["logJ_mean"]) * float(r["log_sigma_min_mean"]) < 0)
    require(opposite == {"M10": 6, "M11": 5, "M12": 6}, "opposing geometric responses")
    scores = {r["model"]: r for r in table("holdout_scores", 16) if r["sub"] == "20"}
    require(scores["moving"]["sign_hits"] == "30", "current test")
    err = [float(scores[k]["relative_error"]) for k in ("moving", "best_common_in_sample")]
    require(err[0] < .00302 and .456 < err[1] < .457, "archived model scores")
    return f"Transient threshold crossings {len(cuts)}/12. Zero-work sign differences {sum(opposite.values())}/54."


def check_phase():
    rows = table("Phase_rates", 360)
    for r in rows:
        for tag in ("original", "shifted"):
            total = float(r["near_" + tag]) + float(r["far_" + tag])
            require(abs(total - float(r["forecast_log_rate"])) < 1e-15, r["case"])
        shift = float(r["phase_offset"]) * float(r["uniform_far"])
        require(abs(float(r["far_original"]) + shift - float(r["far_shifted"])) < 1e-15,
                "phase offset")
    changed = sum(float(r["far_original"]) * float(r["far_shifted"]) < 0 for r in rows)
    require(changed == 139, "assigned far signs")
    probes = [r for r in table("forecast_scores", 24)
              if r["grid"] == "pooled" and r["amp"] == "0.08" and r["metric"] in ("J", "sigma")]
    require(len(probes) == 2 and all(r["hits"] == r["count"] == "45" for r in probes), "probes")
    return f"Far-term sign changes {changed}/360. Both partitions reconstruct every total."


def check_flux():
    rows = table("Flux_measurements", 153)
    readings = {(r["code"], r["radius"]): r for r in rows}
    require(len(readings) == 153, "duplicate surface measurement")
    for r in rows:
        net = float(r["surface_outward"]) - float(r["surface_inward"])
        require(isclose(net, float(r["surface_net"]), abs_tol=1e-12), "net flux")
    matched = {}
    for pair in table("Flux_pairs", 129):
        radius = pair["radius"]
        a, b = (readings[pair[key], radius] for key in ("first", "second"))
        for col in ("inward", "surface_inward", "surface_outward"):
            delta = float(b[col]) - float(a[col])
            require(abs(delta - float(pair["delta_" + col])) < 1e-12, col)
        if pair["matched_split"] == "1":
            require(a["outcome"] == "no_gap" and b["outcome"] == "first_gap", "split")
            matched[pair["first"], int(radius)] = float(pair["delta_surface_inward"])
    require(len(matched) == 6 and all(matched["s14", r] * matched["s14f", r] < 0
                                     for r in (3, 4)), "mesh reversal")
    return matched


def brier(rows, column):
    """Return probability loss for resolved rows, weighted equally by trajectory."""
    resolved = [r for r in rows if r["outcome"] in ("return", "absent")]
    require(all(0 <= float(r[column]) <= 1 for r in rows), column)
    return mean((float(r[column]) - (r["outcome"] == "return")) ** 2 for r in resolved)


def check_prediction():
    rows = table("snapshot_predictions", 29)
    require(Counter(r["outcome"] for r in rows) ==
            {"return": 12, "absent": 6, "uncertain": 11}, "return labels")
    keys = ("base", "directions3", "center", "weak", "opposite", "whole", "per_area")
    scores = [round(brier(rows, k), 5) for k in keys]
    require(scores == [.24533, .27937, .18994, .15630, .21130, .20036, .13229], "Brier scores")
    return "Loop return Brier loss " + ", ".join(f"{k} {s:.5f}" for k, s in zip(keys, scores))


def check_local():
    records = table("Local_results", 36)
    directions = []
    counts = []
    for mesh in ("c", "f"):
        runs = {r["code"][1:]: r for r in records if r["code"].startswith(mesh)
                and r["anchor"] == "48" and r["energy_matched"] == "1"}
        require(len(runs) == 5 and relative_spread([float(r["added_energy"])
                                                  for r in runs.values()]) < 1e-6, "local doses")
        require(all(r["restored"] == "1" for r in runs.values()), "early restoration")
        require(Counter(r["event"] for r in runs.values()) ==
                {"first_gap": 2, "unresolved": 3}, "later labels")
        require(sum(float(r["later_gain_pct"]) < 0 for r in runs.values()) == 4, "late gain")
        contrasts = {}
        concordant = 0
        for a, b in combinations(sorted(runs), 2):
            contrasts[a, b] = float(runs[a]["weak_in"]) - float(runs[b]["weak_in"])
            gain = float(runs[a]["gain_pct"]) - float(runs[b]["gain_pct"])
            concordant += contrasts[a, b] * gain > 0
        directions.append(contrasts)
        counts.append(concordant)
    stable = sum(d * directions[1][key] > 0 for key, d in directions[0].items())
    require(counts == [5, 7] and stable == 3, "local ranks")
    pulses = [r for r in table("Local_pulses", 6) if r["eligible"] == "1"]
    require(len(pulses) == 2 and all(r["location"] == "low" and float(r["inflow_pct"]) > 0
                                   and float(r["gain_pp"]) < 0 for r in pulses), "sign pairs")
    return f"Concordant local pairs {counts[0]}/10 and {counts[1]}/10. Inflow signs retained {stable}/10."


def check_timing():
    runs = {r["code"]: r for r in table("Arrival_results", 22)}
    for code, r in runs.items():
        require(r["holds_to_92"] == "1" and r["recovery_step"] ==
                runs[code[0] + "base"]["recovery_step"], "sustained return")
    changes = []
    for pair in table("Arrival_pairs", 16):
        a, b = runs[pair["early"]], runs[pair["late"]]
        require(relative_spread([float(a["added"]), float(b["added"])]) < 1e-6, "timing dose")
        saved = 100 * (1 - float(a["deficit_60_71"]) / float(b["deficit_60_71"]))
        require(abs(saved - float(pair["loss_reduction_pct"])) < 1e-10, "loss reduction")
        if pair["source"] == "l":
            require(pair["passes"] == "1" and not a["shared_arrival"] and not b["shared_arrival"],
                    "low pulse common-wall test")
            require(float(a["arrival"]) == 52 and float(b["arrival"]) == 56.2, "arrival")
            changes.append(saved)
    require(len(changes) == 2, "timing pairs")
    return "Low-pulse deficit reduction " + ", ".join(f"{x:.3f}%" for x in changes)


def check_alignment():
    rows = table("Alignment_results", 16)
    require(Counter(r["verdict"] for r in rows) == {"first_gap": 8, "no_gap": 8}, "topology")
    wins = 0
    for angle in ("-66", "-64", "-60.5", "-54"):
        arms = {r["target"]: r for r in rows if r["angle"] == angle}
        require(set(arms) == set("UONA") and len({r["verdict"] for r in arms.values()}) == 1,
                "topology within angle")
        require(relative_spread([float(arms[k]["added"]) for k in "ONA"]) < 1.3e-7, "dose")
        for k in "ONA":
            r = arms[k]
            require(r["moving_most"] == r["common_most"] == "1" and float(r["moving_signed"]) < 0,
                    "transient delivery")
        wins += float(arms["N"]["N_deficit"]) < float(arms["A"]["N_deficit"])
    require(wins == 1, "neighbor contrast")
    dense = table("dense_topology", 4)
    require(all(r["verdict"] == "first_gap" and float(r["t_first"]) == 133.4
                for r in dense), "denser observation")
    early = {r["code"]: r for r in table("Alignment_earlier", 8)}
    for prefix in ("N66", "N54"):
        n, u = early[prefix + "N"], early[prefix + "U"]
        require(float(n["own"]) > float(u["own"]) and float(n["own_one"]) < float(u["own_one"]),
                "threshold sensitivity")
        require(float(n["saved43"]) < 0 < float(n["saved48"]), "time-window sensitivity")
    return f"Neighbor targeting beat the away arm in {wins}/4 angles. No topology switches."


def check_drift():
    doses = {r["code"]: float(r["added"]) for r in table("Alignment_results", 16)}
    energy = {(r["code"], r["t"]): float(r["energy"]) for r in table("energy_drift", 144)}
    require(len(energy) == 144, "energy series")
    drift = max(abs(value - energy[code, "60"]) for (code, _), value in energy.items())
    discrepancy = max(abs((value - energy[code[:-1] + "U", t]) / doses[code] - 1)
                      for (code, t), value in energy.items() if doses[code] > 0)
    require(drift > max(doses.values()) and discrepancy < .0116, "energy check")
    return f"Peak absolute drift {drift:.6f}. Peak paired discrepancy {100 * discrepancy:.3f}%."


def location_hits(rows):
    """Count event-conditional hits for 30-site windows on a cyclic 240-site trace."""
    hits = Counter()
    for r in rows:
        if not r["observed_start"]:
            require(all(not r[k + "_hit"] for k in METHODS), "missing event mislabelled")
            continue
        for k in METHODS:
            d = abs(int(r[k]) - int(r["observed_start"]))
            overlap = max(0, 30 - min(d, 240 - d))
            require(overlap == int(r[k + "_overlap"]) and
                    (overlap >= 15) == bool(int(r[k + "_hit"])), "arc overlap")
            hits[k] += overlap >= 15
    return hits


def check_locations():
    rows = table("Alignment_forecasts", 33)
    older = [r for r in rows if r["group"] == "archive"]
    controls = [r for r in rows if r["group"] == "present"]
    require(len(older) == 29 and sum(bool(r["observed_start"]) for r in older) == 20,
            "archive denominator")
    require(location_hits(controls)["neighbor"] == 4, "control hits")
    hits = location_hits(older)
    require([hits[k] for k in METHODS] == [3, 4, 3, 5, 10, 9], "archive hits")
    return hits


def history_svg(flux, hits):
    """Two descriptive panels, with each mark labelled in data units."""
    dark, muted, teal, indigo = "#112f47", "#415c70", "#006e65", "#534b92"
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="444" '
        'viewBox="0 0 1000 444" role="img" aria-labelledby="title desc">',
        '<title id="title">Two limits of a local warning signal</title>',
        '<desc id="desc">S15 minus S14 mean inward flux changes sign between meshes '
        'at radii 3 and 4. The neighboring window overlaps the next weak location in three '
        'of twenty events. The weakest eligible window overlaps in ten.</desc>',
        '<rect width="1000" height="444" fill="#f5f8fa"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def label(x, y, text, size=14, color=dark, bold=False, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
                   f'font-weight="{700 if bold else 400}" text-anchor="{anchor}">{text}</text>')

    def bar(x, y, width, height, fill):
        svg.append(f'<rect x="{x:.2f}" y="{y}" width="{width:.2f}" height="{height}" '
                   f'rx="2" fill="{fill}"/>')

    label(30, 38, "Two limits of a local warning signal", 24, dark, True)
    label(30, 65, "Dimensionless vortex simulations   /   Separate experiments   /   Observations through t = 60",
          15, muted)
    bar(22, 86, 469, 316, "#ffffff")
    bar(509, 86, 469, 316, "#ffffff")
    label(40, 116, "The flux contrast depends on the mesh", 18, dark, True)
    label(40, 142, "Inward flux at S15 minus S14, in units of 10⁻⁵", 14, muted)
    for x, text, color in ((40, "h = 0.5", teal), (175, "h = 5/11", indigo)):
        bar(x, 160, 18, 11, color)
        label(x + 25, 171, text)
    bar(296, 183, 1, 181, "#8c9eab")
    for i, radius in enumerate((2, 3, 4)):
        y = 205 + 62 * i
        label(40, y + 11, f"Radius {radius}", 14)
        for dy, tag, color in ((-14, "s14", teal), (7, "s14f", indigo)):
            value = flux[tag, radius] * 1e5
            dx = value * 12
            bar(296 + min(0, dx), y + dy, abs(dx), 14, color)
            label(round(296 + dx + (6 if dx > 0 else -6)), y + dy + 12, f"{value:+.2f}",
                  13, color, True, "start" if dx > 0 else "end")
    label(296, 384, "0", 13, muted, anchor="middle")
    label(528, 116, "Where did the next weak arc appear?", 18, dark, True)
    label(528, 142, "Hits out of 20 events in the earlier 29 trajectories", 14, muted)
    names = ("Chosen neighbor", "Fixed positive side", "Fixed negative side",
             "Steepest decline", "Lowest declining J", "Projected loss")
    for i, (key, name) in enumerate(zip(METHODS, names)):
        y = 167 + 36 * i
        label(528, y + 14, name)
        bar(685, y, 210, 17, "#e4ecf0")
        bar(685, y, 10.5 * hits[key], 17, teal if i < 3 else indigo)
        label(956, y + 14, f"{hits[key]}/20", 14, dark, True, "end")
    label(528, 387, "A hit requires at least 15 of 30 labels in common.", 14, muted)
    label(30, 429, "The two meshes repeat one pair. Nine trajectories had no location to score. "
          "The last three rules were exploratory.", 14, muted)
    svg.extend(["</g>", "</svg>"])
    return "\n".join(svg) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate history.svg")
    args = parser.parse_args()
    print(check_response())
    print(check_phase())
    flux = check_flux()
    print("Surface inflow differences S15 minus S14", flux)
    print(check_prediction())
    print(check_local())
    print(check_timing())
    print(check_alignment())
    print(check_drift())
    hits = check_locations()
    print("Hits in 20 earlier events", dict(hits))
    chart = history_svg(flux, hits)
    ElementTree.fromstring(chart)
    path = HERE / "history.svg"
    if args.write:
        path.write_text(chart, encoding="utf-8")
    require(path.read_text(encoding="utf-8") == chart, "history.svg differs from the measurements")
    print("Archived summary and figure checks passed.")


if __name__ == "__main__":
    main()
