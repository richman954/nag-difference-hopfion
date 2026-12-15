"""Independent standard-library checks for the synthetic directional forecasts."""
import csv
import unittest
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import mean

STUDY = Path(__file__).resolve().parents[1] / 'studies' / 'vortex_ring' / 'direction'


def rows(name):
    with (STUDY / (name + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


class DirectionEvidence(unittest.TestCase):
    def test_manifests(self):
        for manifest in [STUDY / 'SHA256SUMS', *STUDY.glob('*.sha256')]:
            entries = manifest.read_text(encoding='utf-8').splitlines()
            self.assertTrue(entries)
            for line in entries:
                digest, relative = line.split('  ', 1)
                path = (STUDY / relative).resolve()
                self.assertTrue(path.is_relative_to(STUDY.resolve()))
                self.assertEqual(sha256(path.read_bytes()).hexdigest(), digest, relative)

    def test_two_grid_matching_and_cutoff(self):
        limits = dict(gap=.15, point_gap=.18, axial=.25, lateral=.25, curvature=.006,
                      radius=.12, speed=.010, closing=.010, logJ=.020, logsv=.012)
        gates = rows('raw/gates')
        families = {g['family'] for g in gates}
        self.assertEqual(families, {'N1', 'N2', 'N3', 'N4', 'N6', 'N7', 'N8'})
        self.assertCountEqual([(g['family'], g['mesh']) for g in gates],
                              [(f, m) for f in families for m in 'cf'])
        features = {r['case']: r for r in rows('raw/features')}
        self.assertCountEqual(features.keys(), [g[k] for g in gates for k in ('plus', 'minus')])
        self.assertTrue(families.isdisjoint(r['family'] for r in rows('raw/training')))
        for gate in gates:
            pair = []
            for case in (gate['plus'], gate['minus']):
                obs = rows('raw/' + case + '_obs')
                self.assertEqual([int(r['t']) for r in obs], [88, 92, 96, 100, 104])
                x = features[case]
                self.assertEqual(x['at104'], obs[-1]['source'])
                self.assertEqual(x['at88'], obs[0]['source'])
                self.assertAlmostEqual(float(x['work']), .4 / 4**int(gate['level']), delta=.0002)
                a = [float(r['logJ']) - 2 * float(r['logsv']) for r in obs]
                self.assertAlmostEqual(float(x['logA']), a[-1])
                self.assertAlmostEqual(float(x['netA']), a[-1] - a[0])
                self.assertAlmostEqual(float(x['tvA']), sum(abs(u-v) for u, v in zip(a, a[1:])))
                pair.append(obs[-1])
            self.assertEqual(features[gate['plus']]['at88'], features[gate['minus']]['at88'])
            for field, limit in limits.items():
                difference = float(pair[1][field]) - float(pair[0][field])
                self.assertAlmostEqual(difference, float(gate[field]))
                self.assertLessEqual(abs(difference), limit)

    def test_occupation_censoring_and_exclusions(self):
        invalid = {(r['case'], r['t']) for r in rows('results/unresolved_frames')}
        self.assertEqual(len(invalid), 7)
        traces = {r['case']: rows('raw/' + r['case'] + '_trace') for r in rows('raw/features')}
        self.assertEqual(sum(map(len, traces.values())), 28588)
        counts = Counter()
        for r in rows('results/outcomes'):
            case, stop, step = r['case'], int(r['stop']), float(r['step'])
            frames = [q for q in traces[case] if float(q['t']) <= stop
                      and round(float(q['t'])*10) % round(step*10) == 0]
            self.assertEqual(len(frames), round((stop - 104)/step) + 1)
            self.assertGreater(float(r['min_wall']), 3)
            self.assertEqual(r['wall'], '0')
            totals = Counter()
            for i, q in enumerate(frames):
                unknown = q['agree'] != '1' or int(q['nloops']) > 1
                self.assertEqual(unknown, (case, q['t']) in invalid)
                key = 'unknown' if unknown else ('joined' if q['nloops'] == '0' else 'separate')
                totals[key] += step / 2 if i in (0, len(frames)-1) else step
            for key in ('joined', 'separate', 'unknown'):
                self.assertAlmostEqual(float(r[key]), totals[key])
            if totals['unknown']:
                continue
            counts[r['mesh'], step, stop] += int(r['join'])
            if r['join'] == '1':
                self.assertEqual(r['recurrence'], '0')
                self.assertEqual(int(r['recovery']), int(stop == 240))
                self.assertEqual(int(r['first_censored']), int(stop == 180))
                end = stop + step/2 if stop == 180 else float(r['first_return'])
                self.assertAlmostEqual(float(r['joined']), end - float(r['first']))
                self.assertAlmostEqual(float(r['duration']), float(r['joined']))
        for mesh, step, early, late in [('c', .2, 12, 12), ('f', .2, 9, 8), ('f', .1, 9, 8)]:
            self.assertEqual((counts[mesh, step, 180], counts[mesh, step, 240]), (early, late))

    def test_background_weighted_errors(self):
        preds = {(r['case'], r['target']): r for r in rows('raw/forecasts')}
        eligible = [r for r in rows('results/outcomes') if r['stop'] == '180'
                    and r['step'] == '0.2' and not float(r['unknown']) and r['wall'] == '0']
        for name in ('scores', 'complete_pairs'):
            scores = {(r['mesh'], r['target']): r for r in rows('results/' + name)}
            for target in ('join', 'first', 'joined', 'duration', 'recurrence', 'recovery'):
                cases = [r for r in eligible if r[target] != '']
                if name == 'complete_pairs':
                    sizes = Counter(r['family'] for r in cases)
                    cases = [r for r in cases if sizes[r['family']] == 4]
                power = 2 if target in ('join', 'recurrence', 'recovery') else 1
                for mesh in 'cf':
                    score = scores[mesh, target]
                    group = [r for r in cases if r['mesh'] == mesh]
                    self.assertEqual(int(score['n']), len(group))
                    for model in ('J', 'JA'):
                        losses = defaultdict(list)
                        for r in group:
                            error = float(preds[r['case'], target][model]) - float(r[target])
                            losses[r['family']].append(abs(error)**power)
                        self.assertEqual(int(score['families']), len(losses))
                        self.assertAlmostEqual(float(score[model]), mean(map(mean, losses.values())))
                    delta = float(score['JA']) - float(score['J'])
                    self.assertAlmostEqual(float(score['A_delta']), delta)
                    if target == 'joined':
                        self.assertEqual(delta > 0, name == 'complete_pairs')

    def test_hidden_sites(self):
        sites = rows('results/directional_sites')
        self.assertEqual(len(sites), 28 * 240)
        hidden = {'c': set(), 'f': set()}
        near = Counter()
        for r in sites:
            j, s, a = (float(r[k]) for k in ('dlogJ', 'dlogs2', 'dlogA'))
            self.assertAlmostEqual(a, j - 2*s)
            dip = float(r['drop']) >= .005
            restored = dip and j >= -.005 and j + float(r['drop']) > 0
            weak = restored and s <= -.005 and a > 0
            self.assertEqual(int(r['hidden']), int(weak))
            if weak:
                hidden[r['case'][-1]].add((r['case'][:-1], r['initial_label']))
            if r['near'] == '1':
                near.update(dict(total=1, dip=dip, restored=restored, hidden=weak))
        self.assertEqual(near, dict(total=840, dip=814, restored=9, hidden=0))
        c, f = hidden['c'], hidden['f']
        self.assertEqual((len(c), len(f), len(c & f), len(c | f)), (142, 171, 46, 267))
