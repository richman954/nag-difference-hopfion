"""Check the published numerical record without requiring the field solver."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from unittest import TestCase

STUDY = Path(__file__).resolve().parents[1] / "studies" / "vortex_ring"


def rows(path):
    with (STUDY / path).open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


class VortexRecord(TestCase):
    def test_earlier_series(self):
        subprocess.run([sys.executable, "check_history.py"], cwd=STUDY / "history",
                       capture_output=True, text=True, check=True)

    def test_all_locations_and_distance(self):
        records = rows("output/risk_map.csv")
        forecasts = [r for r in rows("output/locations.csv") if r["threshold"] == "0.5"]
        self.assertEqual(len(forecasts), 8)
        self.assertEqual(len(records), 8 * 240)
        for pred in forecasts:
            ring = [r for r in records if r["code"] == pred["code"]]
            self.assertEqual({int(r["start"]) for r in ring}, set(range(240)))
            eligible = [r for r in ring if r["eligible"] == "1"]
            self.assertEqual(min(eligible, key=lambda r: float(r["logJ"]))["start"],
                             pred["weakest"])
            self.assertEqual(pred["neighbor"], pred["observed"])
        self.assertEqual({r["code"] for r in forecasts if r["weakest_hit"] == "0"},
                         {"G33", "G49"})
        pairs = [r for r in rows("distance/pairs.csv") if r["group"] == "new"
                 and r["centered"] == "0" and float(r["loss_pct"]) == .5
                 and float(r["path_min"]) == .25]
        self.assertEqual(len(pairs), 8)
        for r in pairs:
            self.assertLessEqual(float(r["chord"]), float(r["path"]))
            self.assertGreaterEqual(float(r["fraction"]), .25)
            self.assertEqual(r["new_separate"], "0")
        self.assertEqual([r["code"] for r in pairs if r["separated"] == "1"], ["G49"])

    def test_probability_scores_exclude_unresolved(self):
        labels = rows("conditional/holdout_labels.csv")
        self.assertEqual(len(labels), 8)
        for r in labels:
            trace = "raw/" + r["code"] + "_trace.csv"
            self.assertEqual(len(rows(trace)), 260)
            content = (STUDY / trace).read_bytes().replace(b"\r\n", b"\n")
            self.assertEqual(hashlib.sha256(content).hexdigest(), r["trace_sha256"])
        known = {r["code"]: int(r["verdict"] == "first_gap")
                 for r in labels if r["verdict"] != "unresolved"}
        self.assertEqual((len(known), sum(known.values())), (5, 3))
        panel = "holdout_all_1"
        forecasts = [r for r in rows("conditional/predictions.csv") if r["panel"] == panel]
        self.assertEqual(len(forecasts), 8)
        saved = next(r for r in rows("conditional/scores.csv") if r["panel"] == panel)
        for key in ("threshold", "angle", "velocity", "weakest", "burden", "distributed"):
            losses = [(float(r[key])-known[r["code"]])**2 for r in forecasts if r["code"] in known]
            self.assertEqual(len(losses), 5)
            self.assertAlmostEqual(sum(losses) / 5, float(saved[key]), places=12)

    def test_drive_energy_and_persistence(self):
        records = rows("output/delivery.csv")
        response = {r["code"]: r for r in rows("output/response.csv")}
        for base in ("G59", "G63"):
            ctrl = response[base + "U"]
            states = set()
            for arm in "UTA":
                code = base + arm
                info = json.loads((STUDY / "raw" / (code + "_info.json")).read_text())
                states.add(info["state48"])
                self.assertEqual(response[code]["verdict"], ctrl["verdict"])
                if arm == "U":
                    continue
                self.assertEqual(len(info["events"]), 9)
                self.assertAlmostEqual(sum(v["added"] for v in info["events"]), 3.526, places=7)
                self.assertTrue(all(v["zero_guard"] > 4 for v in info["events"]))
                hits = [r for r in records if r["code"] == code and r["site"] == "N"
                        and r["radius"] == "3"]
                self.assertEqual({r["mode"] for r in hits}, {"moving", "common", "dense"})
                for r in hits:
                    self.assertEqual(float(r["duration"]) >= 2, arm == "T")
                    self.assertLess(float(r["signed"]), 0)
            self.assertEqual(len(states), 1)
            drive = response[base + "T"]
            self.assertLess(float(drive["deficit60"]), float(ctrl["deficit60"]))
            self.assertGreater(float(drive["deficit68"]), float(ctrl["deficit68"]))
