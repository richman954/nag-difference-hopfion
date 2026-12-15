"""Public synthetic control experiment. These checks require only the standard library."""
import csv
from collections import Counter
from hashlib import sha256
from pathlib import Path
from statistics import mean
import unittest

ROOT = Path(__file__).resolve().parents[1] / 'studies' / 'vortex_ring' / 'control'


def read(path):
    with (ROOT / path).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


class ControlEvidence(unittest.TestCase):
    def test_checksums(self):
        for lock in [ROOT/'SHA256SUMS', *ROOT.glob('*.sha256'), *(ROOT/'raw').glob('*.lock')]:
            for line in lock.read_text().splitlines():
                h, path = line.split('  ')
                source = (ROOT / path).resolve()
                self.assertTrue(source.is_relative_to(ROOT.parent.resolve()))
                self.assertEqual(h, sha256(source.read_bytes()).hexdigest(), path)

    def test_frozen_cases(self):
        r = read('raw/screen.csv')
        self.assertEqual(len(r), 34)
        selected = [v['case'] for v in r if v['selected'] == '1']
        self.assertEqual(len(selected), 6)
        dev = read('raw/dev_design.csv')
        test = read('raw/test_design.csv')
        self.assertEqual(set(selected[:2]), {v['case'] for v in dev})
        self.assertEqual(set(selected[2:]), {v['case'] for v in test})
        self.assertEqual(Counter(v['case'] for v in test), {n: 9 for n in selected[2:]})
        for v in dev + test + read('raw/fine_design.csv'):
            self.assertGreaterEqual(float(v['clearance']), 1.)
            power = read('raw/' + v['key'] + '_power.csv')[0]
            self.assertEqual(power['source'], v['source'])
            self.assertLess(abs(float(power['work']) - 35.), 0.0002)
            self.assertGreaterEqual(float(v['variation_gradnet'])+1e-12, abs(float(v['signed_gradnet'])))

    def test_endpoints(self):
        test = read('raw/test_actual.csv')
        self.assertEqual(Counter(q['effect'] for q in test), {'help':19,'neutral':6,'harm':9,'unresolved':2})
        self.assertTrue(all(q['effect'] == 'help' for q in test if q['t']=='80'))
        late = [q for q in test if q['t']=='112']
        self.assertEqual(len(late), 8)
        self.assertTrue(all(-3.4 <= float(q['shift']) <= -2 for q in late))
        self.assertEqual(sum(q['verdict']=='no_gap' for q in test), 10)
        self.assertEqual(sum(q['final_loops']=='1' for q in test), 36)
        for row in read('results/refinement.csv'):
            if row['fine'] != 'unresolved':
                self.assertEqual(row['coarse'], row['fine'])

    def test_probabilities(self):
        frozen = {v['key']:v for v in read('raw/test_forecasts.csv')}
        truth = [v for v in read('raw/test_actual.csv') if v['effect']!='unresolved']
        for row in read('results/test_scores.csv'):
            model = row['model']
            errors = {}
            for case in truth:
                prediction = frozen[case['key']]
                q = {k:float(prediction[model] == k) if model=='pilot' else
                     float(prediction[model+'_'+k]) for k in ['help','neutral','harm']}
                self.assertAlmostEqual(sum(q.values()), 1.)
                errors.setdefault(case['case'], []).append(sum((p-(k==case['effect']))**2 for k,p in q.items()))
            self.assertEqual(len(errors), 4)
            self.assertAlmostEqual(mean(mean(v) for v in errors.values()), float(row['loss']))
        self.assertEqual(sum(frozen[t['key']]['both']=='harm' for t in truth if t['effect']=='harm'), 0)
