"""Synthetic observation controls for tracked.py, without a PDE solve."""
from io import BytesIO
import unittest
import numpy as np

from tracked import analyze, TIMES, THRESHOLDS


def observations(count=30, shift=True):
    angle = np.arange(240)*2*np.pi/240
    xyz = np.stack([np.cos(angle), np.sin(angle), np.zeros_like(angle)], axis=-1)
    xyz = np.repeat(xyz[None], 5, axis=0)
    gap = np.full((5, 240), 5.)
    ids = (np.arange(30)+230) % 240
    gap[:, ids] = 1.
    if shift:
        gap[-1, 77:107] = .5
    J = np.ones_like(gap)
    s2 = np.full_like(gap, .8)
    J[2, ids[:count]] *= np.exp(-.01)
    J[-1, ids[:count]] *= np.exp(-.003)
    s2[-1, ids[:count]] *= np.exp(-.006)
    s1 = J/s2
    return dict(t=TIMES, xyz=xyz, gap=gap, J=J, s1=s1, s2=s2, A=s1/s2)


def run(data):
    f = BytesIO()
    np.savez(f, **data)
    f.seek(0)
    return analyze('synthetic', f)


class TestTracked(unittest.TestCase):
    def test_shift_and_thresholds(self):
        rows = run(observations())
        self.assertEqual(tuple(r['threshold'] for r in rows), THRESHOLDS)
        self.assertEqual([r['tracked_hidden'] for r in rows], [1, 0, 0, 0])
        r = rows[0]
        self.assertEqual(r['start88'], 230)
        self.assertEqual(r['start104'], 77)
        self.assertEqual(r['overlap104'], 0)
        self.assertEqual(r['moving_hidden'], 0)
        self.assertEqual(r['n_hidden'], 30)
        self.assertEqual(r['order_check'], 1)
        self.assertEqual(r['n_all_hidden'], 30)
        self.assertEqual(r['full_hidden'], 0)
        self.assertEqual(r['A_higher_lower'], 1)
        self.assertEqual(r['A_higher_vs_full_baseline'], 1)
        self.assertAlmostEqual(r['tracked_drop'], .01)
        self.assertAlmostEqual(r['tracked_dlogA'], .009)
        self.assertAlmostEqual(r['min_spacing'], 1.)

    def test_index_orientation_and_seam(self):
        d = observations(shift=False)
        for k in set(d) - {'t'}:
            for i in range(1, 5):
                x = d[k][i]
                d[k][i] = np.roll(x[::-1] if i%2 else x, 37*i, axis=0)
        r = run(d)[0]
        self.assertEqual(r['n_hidden'], 30)
        self.assertEqual(r['overlap104'], 30)
        self.assertEqual(r['moving_hidden'], 1)
        self.assertAlmostEqual(r['min_arc_span'], 29.)
        self.assertAlmostEqual(r['arc_span104'], 29.)

    def test_local_counts_are_not_arc_flags(self):
        r = run(observations(10))[0]
        self.assertEqual(r['n_hidden'], 10)
        self.assertEqual(r['tracked_hidden'], 0)
        self.assertEqual(r['tracked_dip'], 0)
        self.assertAlmostEqual(r['tracked_dlogs2'], -.002)

    def test_no_spurious_signal(self):
        for r in run(observations(0)):
            self.assertEqual(r['n_hidden'], 0)
            self.assertEqual(r['tracked_dip'], 0)
            self.assertEqual(r['moving_weak'], 0)
            self.assertEqual(r['n_all_s2_lower'], 0)
            self.assertEqual(r['A_higher_lower'], '')

    def test_whole_ring_finds_distant_labels(self):
        d = observations(0)
        d['J'][1, 70:92] *= np.exp(-.018)
        d['s2'][-1, 70:92] *= np.exp(-.012)
        d['s1'] = d['J']/d['s2']
        d['A'] = d['s1']/d['s2']
        r = run(d)[0]
        self.assertEqual(r['n_hidden'], 0)
        self.assertEqual(r['n_all_hidden'], 22)
        self.assertEqual(r['n_all_restored'], 22)
        self.assertEqual(r['n_all_dip'], 22)
        self.assertAlmostEqual(r['mean_A104_all'], d['A'][-1].mean())
        self.assertAlmostEqual(r['mean_A104_lower'], np.exp(.024)/.8**2)

    def test_lower_s2_alone_need_not_raise_A(self):
        d = observations(0)
        d['J'][-1, :80] *= np.exp(-.08)
        d['s2'][-1, :80] *= np.exp(-.01)
        d['s1'] = d['J']/d['s2']
        d['A'] = d['s1']/d['s2']
        r = run(d)[0]
        self.assertEqual(r['n_all_s2_lower'], 80)
        self.assertEqual(r['A_higher_lower'], 0)
        self.assertEqual(r['n_all_weak'], 0)
        self.assertEqual(r['A_higher_vs_full_baseline'], 0)

    def test_no_rebound_when_last_frame_is_lowest(self):
        d = observations()
        d['J'][2] = d['J'][-1]
        d['s1'] = d['J']/d['s2']
        d['A'] = d['s1']/d['s2']
        r = run(d)[2]
        self.assertEqual(r['tracked_dip'], 1)
        self.assertEqual(r['tracked_restored'], 0)

    def test_collapsed_labels_do_not_count_as_negatives(self):
        d = observations(shift=False)
        d['xyz'][2, 1] = d['xyz'][2, 0]
        r = run(d)[0]
        self.assertTrue(r['tracking_error'])
        self.assertEqual(r['tracked_hidden'], '')
        self.assertEqual(r['n_hidden'], '')
        self.assertEqual(r['n_all_hidden'], '')
        self.assertEqual(r['order_check'], 0)
        self.assertEqual(r['moving_hidden'], 1)

    def test_invalid_time_or_scales(self):
        d = observations()
        d['t'] = [88, 92, 96, 100, 105]
        with self.assertRaises(ValueError):
            run(d)
        d = observations()
        d['A'] *= .9
        with self.assertRaises(ValueError):
            run(d)


if __name__ == '__main__':
    unittest.main()
