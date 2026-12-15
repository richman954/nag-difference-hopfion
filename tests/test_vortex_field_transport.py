"""Archive and outcome checks for the synthetic vortex studies. No solver required."""

import csv
import hashlib
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean


ROOT = Path(__file__).resolve().parents[1] / "studies" / "vortex_ring"
MEMORY = ROOT / "field_memory"
TRANSPORT = ROOT / "transport"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class VortexFieldTests(unittest.TestCase):
    def test_manifests_and_original_locks(self):
        for study in (MEMORY, TRANSPORT):
            for manifest in [study / "SHA256SUMS", *study.glob("*.sha256")]:
                for line in manifest.read_text(encoding="utf-8").splitlines():
                    expected, path = line.split(maxsplit=1)
                    source = study / path
                    self.assertTrue(source.resolve().is_relative_to(study.resolve()))
                    self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(), expected, source)

    def test_field_memory_parent_weighting(self):
        folder = MEMORY / "scores"
        cases = {r["case"]: r for r in rows(folder / "cases.csv") if r["fine"] == "0"}
        self.assertEqual(len(cases), 40)
        self.assertEqual(Counter(r["outcome"] for r in cases.values()), {"first_gap": 9, "no_gap": 31})
        metrics = {r["method"]: float(r["Brier"]) for r in rows(folder / "metrics.csv")}
        predictions = rows(folder / "predictions.csv")
        for model in "ABCD":
            grouped = defaultdict(list)
            for r in predictions:
                if r["method"] == model and r["case"] in cases:
                    case = cases[r["case"]]
                    error = float(r["probability"]) - int(case["outcome"] == "first_gap")
                    grouped[case["parent"]].append(error**2)
            self.assertEqual(len(grouped), 32)
            self.assertEqual(sum(map(len, grouped.values())), 40)
            self.assertAlmostEqual(mean(map(mean, grouped.values())), metrics[model], places=8)

    def test_transport_groups_and_frozen_challenge(self):
        combined = rows(TRANSPORT / "results/combined.csv")
        primary = [r for r in combined if r["panel"] == "grouped"]
        challenge = [r for r in combined if r["panel"] == "new_angles"]
        self.assertEqual((len(combined), len(primary), len(challenge)), (56, 48, 8))
        self.assertEqual(set(r["cutoff"] for r in combined), {"48"})
        self.assertEqual(Counter(r["outcome"] for r in primary), {"join": 18, "intact_rebound": 30})
        families = Counter(r["background"] for r in primary)
        self.assertEqual(len(families), 24)
        self.assertEqual(set(families.values()), {2})
        pairs = [r for r in rows(TRANSPORT / "results/pairs.csv") if r["matched"] == "1"]
        self.assertEqual(len(pairs), 23)
        self.assertTrue(all(r["positive"] == r["negative"] for r in pairs))
        frozen = {r["case"]: r for r in rows(TRANSPORT / "raw/external_forecasts.csv")}
        self.assertEqual(set(frozen), {r["case"] for r in challenge})
        self.assertEqual(len(frozen), 8)
        self.assertTrue(set(r["degrees"] for r in primary).isdisjoint(r["degrees"] for r in challenge))
        for r in combined:
            self.assertAlmostEqual(float(r["work"]), 6, places=5)
            self.assertAlmostEqual(float(r["rel35_out"]) - float(r["rel35_in"]), float(r["rel35_net"]))
        for result in rows(TRANSPORT / "results/new_angles.csv"):
            name = result["model"]
            scores = [float(frozen[r["case"]][name]) for r in challenge]
            actual = [int(r["outcome"] == "join") for r in challenge]
            self.assertEqual(sum((p >= 0.5) == a for p, a in zip(scores, actual)), int(result["hits"]))
            self.assertAlmostEqual(mean((p - a)**2 for p, a in zip(scores, actual)), float(result["Brier"]))

    def test_delayed_event_and_final_connectivity_are_distinct(self):
        timing = {r["case"]: r for r in rows(TRANSPORT / "results/timing.csv")}
        currents = {(r["case"], r["t"]): r for r in rows(TRANSPORT / "raw/timecourse.csv")}
        for case in ("G41p", "G41pr"):
            self.assertEqual(timing[case]["verdict"], "first_gap")
            self.assertEqual(timing[case]["loops_at_180"], "1")
            self.assertEqual(timing[case + "80b"]["verdict"], "no_gap")
            for t in ("80", "112", "128"):
                branch = timing[case + t + "b"]
                self.assertAlmostEqual(float(branch["added"]), 35, places=5)
                self.assertEqual(float(currents[case, t]["rel25_dense"]) < 0, t != "128")
                if t != "80":
                    self.assertEqual(branch["verdict"], "first_gap")
                    self.assertLess(float(branch["join_observation"]), float(timing[case]["join_observation"]))
        self.assertEqual(timing["G41p48a"]["verdict"], "unresolved")
