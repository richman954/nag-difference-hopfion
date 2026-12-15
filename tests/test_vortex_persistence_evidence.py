"""Check synthetic clock and persistence evidence with the standard library."""
import csv
import unittest
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / 'studies' / 'vortex_ring'
CLOCK = ROOT / 'clock_state'
STUDY = ROOT / 'persistence'


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


class PersistenceEvidence(unittest.TestCase):
    def test_checksums(self):
        for root in (CLOCK, STUDY):
            for lock in [root/'SHA256SUMS', *root.glob('*.sha256'), *root.glob('raw/*.lock')]:
                for line in lock.read_text(encoding='utf-8').splitlines():
                    digest, name = line.split('  ', 1)
                    source = (root / name).resolve()
                    self.assertTrue(source.is_relative_to(root.resolve()))
                    self.assertEqual(sha256(source.read_bytes()).hexdigest(), digest, name)

    def test_clock_relabel_and_archive(self):
        trials = rows(CLOCK / 'results/relabel.csv')
        for arm in ('free', 'pulse'):
            a, b = [r for r in trials if r['arm'] == arm]
            self.assertEqual({a['clock'], b['clock']}, {'96', '112'})
            for key in ('initial', 'final', 'verified_join_lag', 'elapsed', 'match_rows'):
                self.assertEqual(a[key], b[key])
            self.assertEqual(a['match_rows'], '340')
        traces = list(CLOCK.glob('raw/*_trace.csv'))
        self.assertEqual(len(traces), 99)
        for trace in traces:
            self.assertEqual(trace.read_bytes(), (STUDY/'archive'/trace.name).read_bytes(), trace.name)

    def test_qualification_on_both_grids(self):
        limits = dict(gap=.15, point_gap=.18, axial=.25, lateral=.25, curvature=.006,
                      radius=.12, speed=.010, closing=.010, logJ=.02, logsv=.012)
        gates = rows(STUDY / 'raw/qualified.csv')
        families = {g['family'] for g in gates}
        self.assertEqual(len(families), 6)
        self.assertCountEqual([(g['family'], g['mesh']) for g in gates],
                              [(family, mesh) for family in families for mesh in 'cf'])
        cases = {g[key] for g in gates for key in ('A', 'B')}
        self.assertEqual(len(cases), 24)
        self.assertCountEqual([r['case'] for r in rows(STUDY/'results/at180.csv')], cases)
        for gate in gates:
            a, b = [rows(STUDY / 'raw' / (gate[k] + '_obs.csv'))[-1] for k in ('A', 'B')]
            for x in (a, b):
                self.assertEqual((x['family'], x['mesh'], x['t']), (gate['family'], gate['mesh'], '104'))
            for key, limit in limits.items():
                difference = float(b[key]) - float(a[key])
                self.assertAlmostEqual(difference, float(gate[key]))
                self.assertLessEqual(abs(difference), limit)

    def test_interval_accounting(self):
        paths = rows(STUDY / 'results/paths.csv')
        runs = defaultdict(list)
        for r in rows(STUDY / 'results/runs.csv'):
            runs[r['case']].append(r)
        self.assertEqual(len(runs), 123)
        self.assertCountEqual([p['case'] for p in paths], runs.keys())
        for p in paths:
            edges = runs[p['case']]
            previous, step = float(p['start']), float(p['step'])
            totals = Counter()
            for i, r in enumerate(edges):
                last = i == len(edges) - 1
                self.assertAlmostEqual(float(r['start']), previous)
                self.assertEqual(int(r['censored']), last)
                duration = float(r['last']) - previous + step / 2 * ((i > 0) + (not last))
                self.assertAlmostEqual(duration, float(r['mid_duration']))
                totals[r['state']] += duration
                previous = float(r['last']) + step
            self.assertAlmostEqual(previous - step, float(p['stop']))
            for state, key in [('ring', 'separate'), ('line', 'joined'), ('unknown', 'unknown')]:
                self.assertAlmostEqual(totals[state], float(p[key]), msg=p['case'])
        old = [p for p in paths if p['panel'].startswith('old')]
        for key, expected in dict(verified=77, n_joins=80, returns=29, rejoined=3).items():
            self.assertEqual(sum(int(p[key]) for p in old), expected)

    def test_horizon_and_late_returns(self):
        short = {p['case']: p for p in rows(STUDY / 'results/at180.csv')}
        full = {p['case']: p for p in rows(STUDY / 'results/paths.csv') if p['panel'].startswith('new')}
        self.assertEqual(full.keys(), short.keys())
        for case, early in short.items():
            late = full[case]
            self.assertEqual(early['first'], late['first'])
            self.assertEqual(early['returns'], '0')
            self.assertEqual(late['end_state'], 'ring')
            if early['verified'] == '1':
                self.assertEqual(early['first_censored'], '1')
                self.assertEqual((late['returns'], late['clear']), ('1', '1'))
                self.assertTrue(180 < float(late['first_return']) <= 220)
        self.assertEqual(Counter((p['family'], p['mesh']) for p in full.values() if p['first']),
                         {(f, m): 2 for f in ('V2', 'V6') for m in 'cf'})
