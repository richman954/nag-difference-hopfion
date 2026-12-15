"""Check saved synthetic boundary experiments without the numerical stack."""
import csv
import unittest
from collections import Counter
from hashlib import sha256
from math import sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "studies" / "vortex_ring" / "boundary"


def rows(name, folder="results"):
    with (ROOT / folder / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def state(r):
    if (r["agree"], r["bad"], r["ambiguous"]) != ("1", "0", "0"):
        return "unknown_time"
    if r["nopen"] != r["wopen"] or r["nloops"] != r["cycles"]:
        return "unknown_time"
    if int(r["nopen"]) > 1 and r["nloops"] == "0":
        return "multiple_open_time"
    return {("1", "0"): "joined_time", ("1", "1"): "separate_time"}.get(
        (r["nopen"], r["nloops"]), "unknown_time")


class BoundaryEvidence(unittest.TestCase):
    def test_checksums(self):
        for lock in [ROOT / "SHA256SUMS", *ROOT.glob("*.sha256")]:
            for line in lock.read_text(encoding="utf-8").splitlines():
                digest, name = line.split("  ", 1)
                path = (ROOT / name).resolve()
                self.assertTrue(path.is_relative_to(ROOT.resolve()))
                self.assertEqual(sha256(path.read_bytes()).hexdigest(), digest, name)

    def test_sampled_time_budgets_and_provenance(self):
        endpoints = rows("endpoints")
        self.assertEqual(Counter(r["study"] for r in endpoints),
                         dict(boundary=22, matched=12, exit_face=6, p2=9))
        fresh = {p.name.removesuffix("_trace.csv") for p in (ROOT / "raw").glob("*_trace.csv")}
        archive = {r["case"] for r in endpoints if r["study"] == "p2" and r["grid"] != "bridge"}
        self.assertEqual((len(fresh), len(archive)), (43, 6))
        self.assertCountEqual([r["case"] for r in endpoints], fresh | archive)
        for e in endpoints:
            case = e["case"]
            start, stop = int(e["start"]), int(e["stop"])
            record = rows(case + "_trace", "reference" if case in archive else "raw")
            samples = [r for r in record if start <= float(r["t"]) <= stop]
            self.assertEqual([float(r["t"]) for r in samples],
                             [t / 5 for t in range(5 * start, 5 * stop + 1)], case)
            # Each interval contributes one tenth to each adjacent sample.
            counts = Counter(state(r) for r in samples)
            ends = Counter(state(r) for r in (samples[0], samples[-1]))
            for key in ("joined_time", "separate_time", "multiple_open_time", "unknown_time"):
                self.assertAlmostEqual(float(e[key]), (2 * counts[key] - ends[key]) / 10, msg=case)

    def test_starting_domain_and_missing_edges(self):
        paths = {r["case"]: r for r in rows("endpoints")}
        expanded = [r for r in rows("boundary") if int(r["extra"]) > 0]
        self.assertEqual(len(expanded), 12)
        for r in expanded:
            self.assertEqual(r["matched104"], "0")
            self.assertEqual(r["survives40"], "1")
        disputed = paths["V6a0f_X60"]
        self.assertEqual((disputed["first_join"], disputed["independent_return"]), ("", "208.8"))
        early = paths["V6a0c_B90"]
        self.assertEqual((early["state_at_start"], early["first_join"]), ("joined", ""))
        self.assertEqual((early["supplemental_join"], early["independent_return"]), ("98.2", "200.6"))
        self.assertEqual((early["first_complete_duration"], early["joined_time"]), ("102.4", "96.5"))

    def test_forward_wall_from_shared_checkpoint(self):
        branches = rows("matched")
        delays = []
        for source in ("V2a0c", "V2a0f", "V6a0c", "V6a0f"):
            group = [r for r in branches if r["source"] == source]
            self.assertCountEqual([r["fill"] for r in group], ["same", "mirror", "flat"])
            self.assertEqual(len({r["shared"] for r in group}), 1)
            control = next(r for r in group if r["fill"] == "same")
            for r in group:
                self.assertEqual((r["join"], r["at_end"]), (control["join"], "separate"))
                if r["case"] == "V6a0c_mirror":
                    self.assertEqual((r["first_return"], r["bracket_open"], r["bracket_close"]),
                                     ("", "210.2", "210.6"))
                elif r != control:
                    delta = float(r["first_return"]) - float(control["first_return"])
                    self.assertAlmostEqual(delta, float(r["delta_joined"]))
                    delays.append(delta)
        self.assertEqual(len(delays), 7)
        self.assertAlmostEqual(min(delays), 1.4)
        self.assertAlmostEqual(max(delays), 3.6)
        self.assertLess(max(delays), 2 * 20 * sqrt(2))  # Fixed-endpoint round trip.

    def test_upper_wall_after_return(self):
        for grid, onset in (("c", "297.8"), ("f", "298.2")):
            group = [r for r in rows("exit_face") if r["grid"] == grid]
            self.assertCountEqual([r["fill"] for r in group], ["same", "mirror", "flat"])
            self.assertEqual(len({r["hash220"] for r in group}), 1)
            for r in group:
                self.assertEqual((r["joined"], r["other"]), ("0", "0"))
                self.assertAlmostEqual(float(r["face"]) - float(r["maximum_z"]), float(r["clearance"]))
                if r["fill"] == "same":
                    self.assertEqual((r["face"], r["first_open"], r["final"]), ("25", onset, "open_multi"))
                else:
                    self.assertEqual((r["face"], r["first_open"], r["final"]), ("35", "", "separate"))
                    self.assertEqual(float(r["separate"]), 80)
                    self.assertGreater(float(r["initial_energy_difference"]), 0)

    def test_time_step_and_spatial_refinement(self):
        data = rows("p2")
        for h, dt, expected in [(5/7, .2, [33.2, 42.6, 39.8]),
                                (5/7, .1, [33.8, 43.2, 40.0]),
                                (.625, .1, [19.2, 30.8, 25.0])]:
            group = {r["arm"]: r for r in data if (float(r["h"]), float(r["dt"])) == (h, dt)}
            self.assertEqual([float(group[k]["joined"]) for k in ("free", "near", "far")], expected)
            self.assertEqual(int(group["far"]["n_join"]), 2 if h == .625 else 1)
