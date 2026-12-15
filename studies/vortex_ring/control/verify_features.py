"""Unit tests for the one-frame estimator and optional original-field replay.

Run with the transport study on PYTHONPATH. When TRANSPORT_RUN is set,
check against the earlier G41p full solver checkpoints as well.
"""
import csv
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import observe
from features import _derivatives, measure


class LocalFieldTests(unittest.TestCase):
    def test_constant_amplitude(self):
        # Exact spatially uniform GP solution with a nontrivial phase speed.
        f = np.zeros((2, 12, 12, 12))
        f[0] = 0.5
        f[1] = -0.2
        z = 0.5-0.2j
        omega = (1-abs(z)**2)/2
        q = observe.eg.origin + np.array([[4.7, 6.1, 5.3]])
        v, a = _derivatives(f, q, q, 1.)
        np.testing.assert_allclose(v, 1j*omega*z, atol=2e-14)
        np.testing.assert_allclose(a, -omega**2*z, atol=2e-14)

    def test_tangent_derivative_and_phase(self):
        # Independent centered difference of the full nonlinear generator.
        # Interior stencils do not touch the rolled periodic boundary.
        h = 5/7
        size = (14, 14, 14)
        rng = np.random.default_rng(41441)
        psi = 0.8 + 0.18*(rng.normal(size=size) + 1j*rng.normal(size=size))

        def gp(a):
            lap = sum(np.roll(a, 1, k)+np.roll(a, -1, k)-2*a for k in range(3))
            return 0.5j*(lap/h**2+(1-np.abs(a)**2)*a)

        eps = 1.e-6
        v = gp(psi)
        a = (gp(psi+eps*v)-gp(psi-eps*v))/(2*eps)
        xyz = np.array([[6, 7, 8], [5, 5, 7], [8, 4, 6]])
        ijk = tuple(xyz[:, ::-1].T)
        points = observe.eg.origin + h*xyz
        for phase in (1., np.exp(1j*1.423)):
            rotated = psi*phase
            d, dd = _derivatives(np.stack([rotated.real, rotated.imag]), points, points, h)
            np.testing.assert_allclose(d, phase*v[ijk], rtol=2e-11, atol=1e-11)
            np.testing.assert_allclose(dd, phase*a[ijk], rtol=2e-9, atol=2e-9)

    def test_support(self):
        q = observe.eg.origin + np.array([[1.2, 6.1, 5.3]])
        with self.assertRaisesRegex(ValueError, 'interior support'):
            _derivatives(np.zeros((2, 12, 12, 12)), q, q, 1.)

    def test_ring_and_line(self):
        # Manufactured field with known ring radius and line displacement.
        # The near case has a usable inner tube but invalid outer tube.
        h = 5/7
        z, y, x = np.ogrid[0:113, 0:113, 0:113]
        x, y, z = x*h-31.2, y*h-40.32, z*h-40.47
        ring = 8.-np.hypot(y, z)+1j*x
        for dist in (6., 2.2):
            line = x-dist-1j*(.8*y+.6*z-9.5)
            psi = (ring/np.sqrt(2+abs(ring)**2))*(line/np.sqrt(2+abs(line)**2))
            field = np.stack([psi.real, psi.imag]).astype('f')
            with patch.object(observe.energy, 'load', return_value=(None, field)):
                row, q = measure(None, h)
            self.assertGreater(len(q), 240)
            self.assertAlmostEqual(row['radius'], 8., delta=.02)
            self.assertAlmostEqual(row['point_gap'], np.hypot(dist, 1.5), delta=.02)
            self.assertAlmostEqual(row['axial'], dist, delta=.02)
            self.assertEqual(row['valid15'], 1)
            self.assertEqual(row['valid25'], int(dist > 4))
            if row['valid25']:
                self.assertAlmostEqual(row['gradnet'], row['gradout']-row['gradin'])
            else:
                self.assertTrue(np.isnan(row['gradnet']) and np.isnan(row['rel25_in']))

    @unittest.skipUnless(os.environ.get('TRANSPORT_RUN'), 'Needs optional original solver volumes')
    def test_prior_frames(self):
        root = Path(os.environ['TRANSPORT_RUN'])
        with (Path(observe.__file__).parent/'raw'/'timecourse.csv').open() as f:
            targets = {(r['case'], int(r['t'])): r for r in csv.DictReader(f)}
        for t in (80, 112):
            tag = 'G41p' if t == 80 else 'G41plong'
            row, q = measure(root/tag/f'at{t}.bin', 5/7)
            self.assertTrue(q.shape[0] > 240 and q.shape[1] == 3)
            ref = targets['G41p', t]
            keys = {'gap': 'arc_gap', 'closing': 'arc_closing',
                    'point_gap': 'point_gap', 'logJ': 'arc_logJ'}
            keys.update({k: k for k in row if k.startswith('rel')})
            for k, j in keys.items():
                self.assertAlmostEqual(row[k], float(ref[j]), places=10)
            self.assertAlmostEqual(row['gradnet'], row['gradout']-row['gradin'], places=12)
            self.assertGreaterEqual(row['accel'], abs(row['accel_proj']))


if __name__ == '__main__':
    unittest.main()
