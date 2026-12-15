"""Synthetic regression cases for the wall experiment. No archived fields needed."""
import math
import unittest
from unittest.mock import patch

import numpy as np

import audit
import signals
import topology


def trace(symbols):
    """One sample per 0.2, with S separate, J joined, M multiple and ? disputed."""
    rows = []
    for i, symbol in enumerate(symbols):
        loops = int(symbol == 'S')
        lines = 2 if symbol == 'M' else 1
        rows.append(dict(t=(1040 + 2*i)/10, nloops=loops, cycles=loops,
                         agree=int(symbol != '?'), bad=0, ambiguous=0,
                         nopen=lines, wopen=lines, length=10 if loops else 0,
                         open_length=20 if loops else 28, wall=4, gap=2))
    return rows


class EventTests(unittest.TestCase):
    def test_midpoint_occupation_and_confirmation(self):
        z = trace('S'*5 + 'J'*10 + 'S'*16)
        r, events = audit.summary('trial', z, 110)
        self.assertEqual([e['mid'] for e in events], [.9, 2.0, 3.1])
        self.assertEqual((r['join'], r['first_return'], r['clear']), (105, 107, 108))
        self.assertEqual((r['joined'], r['separate'], r['cycles']), (2, 4, 1))
        self.assertEqual(r['survives40'], '')  # Right-censored.
        self.assertTrue(events[-1]['censored'])

    def test_disputed_frame_brackets_return_without_certifying_it(self):
        z = trace('S'*5 + 'J'*10 + '?' + 'S'*15)
        r, _ = audit.summary('trial', z, 110)
        self.assertEqual((r['bracket_open'], r['bracket_close']), (106.8, 107.2))
        self.assertEqual((r['first_return'], r['first_separate']), ('', 107.2))
        self.assertEqual((r['read_disagree'], r['other'], r['joined']), (1, .2, 2))
        self.assertEqual(r['bracket_support'], 1)
        self.assertNotIn('returning', topology.snapshots([topology.state(x) for x in z]))

    def test_absent_sample_fails_instead_of_shortening_history(self):
        z = trace('S'*31)
        del z[20]
        with self.assertRaises(AssertionError):
            audit.intervals('trial', z, 110)

    def test_open_lines_are_not_a_second_join(self):
        z = trace('S'*5 + 'J'*10 + 'S'*10 + 'M'*6)
        r, _ = audit.summary('trial', z, 110)
        self.assertEqual((r['cycles'], r['first_multi'], r['open_multi']), (1, 109, 1.1))
        self.assertEqual((r['joined'], r['at_end'], r['survives40']), (2, 'open_multi', 0))

    def test_brief_occupation_is_retained(self):
        r, _ = audit.summary('trial', trace('S'*5 + 'J'*5 + 'S'*21), 110)
        self.assertEqual((r['joined'], r['join'], r['cycles']), (1, '', 0))

    def test_two_episodes_and_single_follow_up(self):
        z = trace('S'*5 + 'J'*10 + 'S'*10 + 'J'*10 + 'S'*66)
        r, _ = audit.summary('trial', z, 124)
        self.assertEqual((r['cycles'], r['joined'], r['first_return']), (2, 4, 107))
        images = topology.snapshots([topology.state(x) for x in z])
        self.assertNotIn('plus10', images)
        self.assertEqual(images['plus10_2'], 85)

    def test_edge_thresholds_and_reader_flags(self):
        s, j = trace('SJ')
        self.assertEqual(audit.edge(s, dict(j, open_length=25)), (.5, 1))
        self.assertEqual(audit.edge(j, dict(s, wall=3))[1], 0)
        self.assertEqual(audit.edge(j, dict(s, gap=2.01))[1], 0)
        self.assertEqual(audit.edge(s, dict(j, open_length=24.99))[1], 0)
        for changes in [dict(ambiguous=1), dict(bad=1), dict(cycles=0), dict(wopen=0)]:
            self.assertEqual(audit.classify(dict(s, **changes)), 'other')

    def test_all_matching_limits_must_pass(self):
        base = dict.fromkeys(audit.CAL, 0)
        self.assertEqual(audit.match(base, audit.CAL)['passed'], 1)
        r = audit.match(base, dict(base, speed=-.0101))
        self.assertEqual((r['passed'], r['limiting']), (0, 'speed'))
        self.assertEqual(audit.match(base, {'invalid': 1})['passed'], 0)


class GeometryTests(unittest.TestCase):
    def test_normalized_loop_registration_and_measures(self):
        ring = np.array([[0,0,0], [2,0,0], [2,2,0], [0,2,0]])
        line = np.array([[0,0,2], [0,0,5]])
        g = topology.geometry(ring, line)
        self.assertEqual((g['length'], g['area'], g['gap']), (8, 4, 2))
        np.testing.assert_allclose(g['center'], [1,1,0])
        new = 3*np.roll(ring[::-1, [2,0,1]], 1, axis=0) + 9
        h = topology.geometry(new, line)
        self.assertLess(topology.shape_rms(g['eq'], h['eq']), 1e-12)
        k = topology.geometry(ring*[2,1,1], line)
        self.assertGreater(topology.shape_rms(g['eq'], k['eq']), .1)

    def test_one_bounce_prediction_holds_endpoints_fixed(self):
        site = dict(at_x=10, at_y=1, at_z=2)
        info = dict(pre=site, returning=site)
        def clock(x):
            return audit.reflection('trial', x, dict(first_return=190, lag=80), info)
        self.assertAlmostEqual(clock(50)['image_lag'] - clock(40)['image_lag'], 20*math.sqrt(2))
        self.assertEqual(audit.reflection('trial', 50, {'first_return': ''}, {}), {})


class SignalTests(unittest.TestCase):
    def test_six_consecutive_samples_required(self):
        mask = np.array([True]*5 + [False] + [True]*6)
        t = np.arange(len(mask))*.2
        self.assertIsNone(signals.hit(t[:-1], mask[:-1]))
        self.assertEqual(signals.hit(t, mask), 6)

    def test_density_onset_and_signed_flux_are_independent(self):
        # 104 through 240. Six samples end exactly at the first join.
        t = np.arange(1040, 2401, 2)/10
        base, test = {}, {}
        for x in [35,30,25,20]:
            z = np.zeros((len(t), 8))
            z[:,0], z[:,1], z[:,4], z[:,7] = t, x, 1., 1.
            base[x] = z.copy()
            z[:6,4] -= .0015
            z[5:12,6] = -2.
            z[5,7] = .5  # Exclude this inward reading from clean samples.
            z[12:15,6] = 4.
            z[15:,6] = -100.  # After return, excluded.
            test[x] = z
        with patch.object(signals, 'load', side_effect=[test, base]):
            changes, flows = signals.signal('test','base','restart',105,107)
        self.assertEqual((len(changes), len(flows)), (12, 4))
        first = changes[1]
        self.assertEqual((first['start'], first['confirmed']), (104, 105))
        self.assertEqual((first['before_join'], first['before_return'], first['clear']), (0, 1, 0))
        self.assertLess(first['signed_difference'], 0)
        self.assertEqual(changes[2]['start'], '')
        r = flows[0]
        self.assertEqual((r['n_samples'], r['clear_samples'], r['inward_samples']), (10, 9, 6))
        self.assertEqual(r['first_clean_inward'], 105.2)
        self.assertEqual(r['net_clean_flux'], 0)
        self.assertAlmostEqual(r['mean_clean_inward'], 12/9)
        self.assertAlmostEqual(r['mean_clean_outward'], 12/9)


if __name__ == '__main__':
    unittest.main()
