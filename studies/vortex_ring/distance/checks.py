"""Manufactured geometry, cutoff, shared forcing and lag controls."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import coincident as c


def circle(radius=8):
    a = np.arange(240) * (2 * np.pi / 240)
    xyz = radius * np.column_stack([np.cos(a), np.sin(a), np.zeros(240)])
    return np.broadcast_to(xyz, (12, 240, 3)).copy()


def primary(log, xyz, centered=0):
    return next(r for r in c.summary(log, xyz)
                if r['centered'] == centered and r['loss_pct'] == .5
                and r['path_min'] == .25)


class Tests(unittest.TestCase):
    def test_center_distances(self):
        radius = 8
        geo, chord, length = c.distances(circle(radius))
        d = np.pi / 240
        steps = np.minimum(c.B-c.A, 240-c.B+c.A)
        np.testing.assert_allclose(geo[0], steps * 2*radius*np.sin(d))
        np.testing.assert_allclose(chord[0], 2*radius*np.cos(d)*np.sin(d*steps))
        np.testing.assert_allclose(length, 240*2*radius*np.sin(d))
        self.assertTrue(np.all(chord <= geo + 1e-12))

    def test_angular_fold(self):
        p = circle()
        p[:, :, 1] *= 0.05
        geo, chord, _ = c.distances(p)
        k = np.flatnonzero((c.A == 45) & (c.B == 165))[0]
        self.assertTrue(chord[0,k] < .9 and geo[0,k] > 16)

    def test_uniform_loss(self):
        log = np.zeros((23, 240))
        log[11:] -= np.linspace(.009, .04, 12)[:, None]
        r = primary(log, circle())
        self.assertEqual((r['onset'], r['confirmed']), (49, 51))
        self.assertEqual((r['new_both'], r['separated']), (1, 0))
        self.assertAlmostEqual(r['excess_pp'], 0.)
        self.assertAlmostEqual(r['nearby_excess_pp'], 0.)
        self.assertEqual(primary(log, circle(), 1)['concurrent'], 0)

    def test_distinct_dips(self):
        log = np.zeros((23, 240))
        starts = (232, 101)
        for j in starts:
            log[-3:, c.WINDOWS[j]] -= np.array([.02, .03, .04])[:, None]
        r = primary(log, circle())
        self.assertEqual((r['onset'], r['confirmed']), (58, 60))
        self.assertEqual((r['new_separate_later'], r['continuous_separate']), (1, 1))
        self.assertEqual({r['i'], r['j']}, set(starts))
        for s in [np.arange(239,-1,-1), (np.arange(240)+17)%240]:
            y = primary(log[:,s], circle()[:,s] + np.array([1., 3., -4.]))
            for k in ['path', 'chord', 'excess_pp', 'new_separate_later']:
                self.assertAlmostEqual(r[k], y[k])
        log[-3] = 0.
        self.assertEqual(primary(log, circle())['concurrent'], 0)
        with self.assertRaises(ValueError):
            primary(np.vstack([log, log[:1]]), circle())

    def test_detect_distinct_starts(self):
        log = np.zeros((23, 240))
        log[-5:, :30] = -.03
        log[-4:, 120:150] = -.03
        v = primary(log, circle())
        self.assertEqual((v['separated'], v['new_separate']), (1, 0))
        # The first site already crosses before the second. No reentry counts.
        self.assertEqual(v['simultaneous_start'], 0)

    def test_lagged_scores(self):
        rng = np.random.default_rng(29)
        x = rng.random((10, 240)) > .75
        eligible = rng.random((10, len(c.A))) > .4
        v = c.compare_lags(x, eligible)
        explicit = []
        nonzero = []
        for offset in range(1, 10):
            y = np.roll(x, -offset, axis=0)
            p = (x[:, c.A] & y[:, c.B] & eligible).sum()
            q = (x[:, c.B] & y[:, c.A] & eligible).sum()
            explicit.append(50 * (p + q)/eligible.sum())
            if offset <= 3:
                count = mass = 0
                for t in range(10):
                    for k in [t-offset, t+offset]:
                        if k < 0 or k >= 10:
                            continue
                        for a,b in [(c.A,c.B), (c.B,c.A)]:
                            count += (x[t, a] & x[k, b] & eligible[t]).sum()
                            mass += eligible[t].sum()
                nonzero.append(100*count/mass)
        self.assertAlmostEqual(np.mean(explicit), v['shift_pct'])
        self.assertAlmostEqual(np.mean(nonzero), v['nearby_lag_pct'])


if __name__ == '__main__':
    unittest.main()
