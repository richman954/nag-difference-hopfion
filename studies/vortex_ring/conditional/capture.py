"""Optional extraction of the compact CSVs from earlier synthetic studies.

The default numerical replay uses the CSVs and needs only NumPy. This extraction
also needs the prior study directories and the tracking and topology modules.
"""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from screen import ROOT, FORECAST_ANGLES, PROFILES, read, save, freeze, FEATURES

# Sibling code from the synthetic distribution study.
sys.path.insert(0, str(ROOT.parent))
import tracking
import motion
import topcheck


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot(code, angle, arm, path):
    """Use only tracked J through 60 and core velocities through 59."""
    with np.load(path) as z:
        fields = {k:z[k] for k in ("h", "xyz", "J", "gap", "vel", "t")}
    if (float(fields["h"]) != .5 or not np.array_equal(fields["t"], np.arange(61))
            or fields["vel"].shape != (59, 2)):
        raise ValueError("Unexpected measurement times or spatial mesh")
    track = tracking.track(fields["xyz"][46:], 2)
    logs = tracking.sample(np.log(fields["J"][46:]), track)
    ref, current = logs[:3].mean(0), logs[-3:].mean(0)
    windows = (np.arange(240)[:,None]+np.arange(30))%240
    weak = current[windows].mean(1).min()
    deficits = (-100*np.expm1(current-ref)).clip(0)
    velocity = fields["vel"]
    row = dict(code=code, arm=arm, **dict(zip(FEATURES, [angle, *velocity[:47].mean(0),
                                                          *velocity[50:59].mean(0), weak])),
               **dict(zip(PROFILES, (f"{d:.10g}" for d in deficits))))
    return row, fields


def verdict(code, path):
    r = topcheck.replay(path, code)
    return dict(code=code, trace_sha256=digest(path),
                **{k:r[k] for k in ["verdict","n_single","n_missing","t_before",
                   "t_first","before_gap","before_wall","length_ratio","rebound"]})


def archive(root):
    """Capture the seven historical families. Never open new outcomes here."""
    grazing = root/"transport/kit/grazing"
    local = root/"localflux/kit/raw"
    site = root/"alignment/kit/raw"
    panel = []
    for r in read(grazing/"scouts.csv"):
        if float(r["h"]) != .5:
            continue
        c = r["code"]
        panel.append((c,float(r["angle"]),r["side"] or "unforced",grazing/(c+".npz"),grazing/(c+"_trace.csv")))
    for c in ["cneg","cearly","creverse","cshift"]:
        panel.append((c,-61.25,"ramp",local/(c+"_early.npz"),local/(c+"_trace.csv")))
    for b,a in [("N66",-66),("N64",-64),("N605",-60.5),("N54",-54)]:
        for arm in ("UONA" if b=="N64" else "ONA"):
            c = b + arm
            panel.append((c,a,"unforced" if arm=="U" else "pulse",site/(c+"_early.npz"),site/(c+"_trace.csv")))
    rows, outcomes, groups, fields = [], [], {}, {}
    for c, angle, arm, path, trace in panel:
        row, v = snapshot(c,angle,arm,path)
        rows.append(row)
        fields[c] = v
        groups.setdefault(angle, []).append(c)
        outcomes.append(verdict(c,trace))
    assert len(rows)==32 and len(groups)==7
    # Exact duplicate controls are excluded, including the S14 and S15 repeats.
    for old, duplicate in [("s2",site/"N66U_early.npz"),("s11",site/"N605U_early.npz"),
                           ("s3",site/"N54U_early.npz"),("s14",local/"cmild_early.npz"),
                           ("s15",local/"cpos_early.npz")]:
        with np.load(duplicate) as v:
            for k in ("xyz","J","gap","vel"):
                np.testing.assert_array_equal(fields[old][k],v[k])
    # Matched pairs must come from the same prefix, not just similar angles.
    for group in groups.values():
        for c in group[1:]:
            for k,end in (("xyz",49),("J",49),("vel",47),("gap",49)):
                np.testing.assert_array_equal(fields[group[0]][k][:end],fields[c][k][:end])
    y = {r["code"]:r["verdict"] for r in outcomes}
    matched = []
    for angle,group in groups.items():
        for i in group:
            for j in group:
                if y[i]!="no_gap" or y[j]!="first_gap":
                    continue
                m = motion.match(fields[i], fields[j])
                energy = lambda c: json.loads((local/(c+"_energy.json")).read_text())["added_energy"]
                assert i=="s14" and j in ("s15","cshift")
                matched.append(dict(rebound=i, reconnect=j, angle=angle,
                    added_rebound=energy("cmild"), added_reconnect=energy("cpos" if j=="s15" else j),
                    **{k:m[k] for k in ["prefix_ok","full_motion","motion_ratio","late_rms","gap60","relative"]}))
    save(ROOT/"matched.csv", matched)
    save(ROOT/"archive.csv",rows)
    save(ROOT/"archive_labels.csv",outcomes)
    (ROOT/"coefficients.json").write_text(freeze(),encoding="utf-8")


def holdout(source):
    """Open only the eight new pre-cutoff arrays."""
    rows = []
    for angle in FORECAST_ANGLES:
        c = "G"+str(-angle)
        r,_ = snapshot(c,angle,"unforced",source/(c+"_early.npz"))
        rows.append(r)
    save(ROOT/"holdout.csv",rows)


def endpoints(source):
    """Load only after saving predictions."""
    if not (ROOT/"predictions.csv").exists():
        raise ValueError("Generate predictions before accessing outcomes")
    rows = []
    for angle in FORECAST_ANGLES:
        c = "G"+str(-angle)
        rows.append(verdict(c,source/(c+"_trace.csv")))
    save(ROOT/"holdout_labels.csv",rows)


if __name__=="__main__":
    {"archive":archive, "holdout":holdout, "endpoints":endpoints}[sys.argv[1]](Path(sys.argv[2]))
