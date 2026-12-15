"""Synthetic connectivity controls. No solver or archived fields required."""
import unittest

from events import evaluate


def trace(*changes, stop=180, step=2):
    """Build one separate start and toggle topology at each requested tick."""
    rows = []
    for tick in range(1040, stop*10+1, step):
        ring = int(sum(tick >= a for a in changes) % 2 == 0)
        rows.append(dict(t=tick/10, nloops=ring, cycles=ring, nopen=1, wopen=1,
                         bad=0, ambiguous=0, agree=1, gap=2 if ring else "",
                         wall=5 if ring else "", length=10 if ring else "",
                         open_length=80 if ring else 85))
    return rows


class ConnectivityTests(unittest.TestCase):
    def test_unchanged_is_not_recovered(self):
        s, blocks = evaluate("free", trace())
        self.assertEqual((s["join"], s["joined"], s["separate"], len(blocks)), (0, 0, 76, 1))
        for key in ("duration", "first", "first_return", "recurrence", "recovery"):
            self.assertEqual(s[key], "")

    def test_cli_csv_and_native_vs_common(self):
        fine = [{k: str(x) for k, x in row.items()} for row in trace(1110, 1220, step=1)]
        for step in (1, 2):
            s, b = evaluate("pair", fine, step=step)
            self.assertEqual((s["join"], s["duration"], s["recovery"], s["recovery_t"]),
                             (1, 11, 1, 142))
            self.assertEqual((b[1]["transfer"], b[2]["transfer"]), (.5, .5))
            self.assertEqual((s["first"], s["first_return"], s["recurrence"]), (111, 122, 0))

    def test_rejoined_and_recovered(self):
        s, b = evaluate("twice", trace(1100, 1150, 1400, 1700))
        self.assertEqual((s["joined"], s["duration"], s["first_span"]), (35, 5, 4.8))
        self.assertEqual((s["recurrence_t"], s["recovery_t"]), (140, 135))
        self.assertEqual((s["n_joins"], s["n_returns"]), (2, 2))
        self.assertEqual([r["censored"] for r in b], [0, 0, 0, 0, 1])

    def test_short_line_counts_time_but_no_recurrence(self):
        s, b = evaluate("flash", trace(1100, 1112, 1140, 1144))
        self.assertEqual((s["recurrence"], s["recovery"], s["n_joins"]), (0, 1, 1))
        self.assertAlmostEqual(s["joined"], 1.6)
        self.assertEqual(b[3]["confirmed"], 0)

    def test_initial_flash_is_unverified(self):
        s, _ = evaluate("flash", trace(1100, 1110))
        self.assertEqual((s["join"], s["joined"], s["first"]), ("", 1, ""))
        self.assertEqual(evaluate("one", trace(1100, 1112))[0]["join"], 1)

    def test_fixed_horizon_censoring(self):
        rows = trace(1230, 2020, stop=240)
        s, b = evaluate("early", rows)
        self.assertEqual((s["first_censored"], s["recovery"], s["first_return"]), (1, 0, ""))
        self.assertEqual((s["duration"], b[1]["span"]), (57.1, 57))
        s, _ = evaluate("long", rows, stop=240)
        self.assertEqual((s["duration"], s["first_censored"], s["recovery"]), (79, 0, 1))

    def test_gap_needs_full_unit_and_recovery_needs_20(self):
        self.assertEqual(evaluate("late", trace(1100, 1602))[0]["recovery"], 0)
        rows = trace(1100, 1600)
        for row in rows:
            if 160 <= row["t"] < 179.2:
                row["gap"] = 1.9
        self.assertEqual(evaluate("short", rows)[0]["recovery"], 0)
        rows[-6]["gap"] = 2
        s, b = evaluate("exact", rows)
        self.assertEqual((b[2]["clear_t"], s["recovery_t"], s["recovery"]), (180, 180, 1))

    def test_support_and_interior_clearance(self):
        for field, val in [("gap", 2.01), ("wall", 3), ("open_length", 80.1)]:
            rows = trace(1100)
            rows[29][field] = val
            s, _ = evaluate("bad support", rows)
            self.assertEqual(s["join"], "")
            self.assertEqual(s["wall"], int(field == "wall"))
        rows = trace(1100, 1160)
        rows[-1]["wall"] = 2
        self.assertEqual(evaluate("late approach", rows)[0]["wall"], 1)

    def test_no_bridge_over_disagreement(self):
        rows = trace(1100, 1200)
        rows[80]["agree"] = 0
        s, _ = evaluate("gap", rows)
        self.assertEqual((s["disagreement"], s["unknown"], s["join"]), (1, .2, 1))
        for key in ("duration", "first_return", "recovery", "recurrence"):
            self.assertEqual(s[key], "")
        self.assertAlmostEqual(s["joined"] + s["unknown"] + s["separate"], 76)
        rows[5]["bad"] = 1
        self.assertEqual(evaluate("broken prefix", rows)[0]["join"], "")

    def test_open_lines_are_competing(self):
        rows = trace(1100)
        for row in rows[30:]:
            row.update(nopen=2, wopen=2)
        s, _ = evaluate("open", rows)
        self.assertEqual((s["join"], s["joined"], s["open_multi"], s["wall"]), ("", 0, 70.1, 1))

    def test_grid_integrity(self):
        rows = trace()
        for invalid in (rows[:-1], rows[1:], rows[:70]+rows[69:], list(reversed(rows))):
            with self.assertRaises(ValueError):
                evaluate("broken", invalid)
        with self.assertRaises(ValueError):
            evaluate("bad cadence", rows, step=1)
        rows[1]["wall"] = float("nan")
        with self.assertRaises(ValueError):
            evaluate("missing geometry", rows)


if __name__ == "__main__":
    unittest.main()
