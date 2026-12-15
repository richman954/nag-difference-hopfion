"""Small controls for geometric measurements, requiring no saved field."""
import unittest
import numpy as np

from arc import scales, summarize


class ScaleTests(unittest.TestCase):
    def test_product_can_rise_while_smaller_scale_falls(self):
        D = np.array([[[1, 0, 0], [0, 1, 0]], [[3, 0, 0], [0, .5, 0]]])
        J, s1, s2, A = scales(D)
        np.testing.assert_allclose(J, [1, 1.5])
        np.testing.assert_allclose(s1, [1, 3])
        np.testing.assert_allclose(s2, [1, .5])
        np.testing.assert_allclose(A, [1, 6])

    def test_phase_and_space_rotations(self):
        D = np.random.default_rng(4143).normal(size=(31, 2, 3))
        phase = np.array([[.6, -.8], [.8, .6]])
        rotation = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
        np.testing.assert_allclose(scales(phase@D@rotation), scales(D),
                                   atol=1e-12, rtol=1e-12)

    def test_amplitude_scaling(self):
        D = np.array([[[1, 2, 0], [2, 0, 1]]])
        j, _, _, a = scales(D)
        j2, _, _, a2 = scales(2.5*D)
        np.testing.assert_allclose(j2, 6.25*j)
        np.testing.assert_allclose(a2, a)

    def test_invalid_measurements(self):
        for d in (np.zeros((1, 2, 3)), np.zeros((2, 3)),
                  np.full((1, 2, 3), np.nan), np.ones((1, 2, 3))):
            with self.assertRaises(ValueError):
                scales(d)

    def test_window_across_zero(self):
        t = (np.arange(240)+.5)*2*np.pi/240
        x = np.stack([np.zeros_like(t), np.cos(t), np.sin(t)], 1)
        line = np.array([[2., 2., 0.]])
        v = np.zeros((241, 3))
        # Constant area and nonuniform smaller scale across a wrapping arc.
        J = np.ones(240)
        s2 = np.linspace(.5, .95, 240)
        A = J/s2**2
        row, gap = summarize(x, line, v, J, s2, A)
        ids = np.arange(225, 255) % 240
        self.assertEqual(row['start'], 225)
        self.assertAlmostEqual(row['gap'], gap[ids].mean())
        self.assertAlmostEqual(row['projection'], row['gap'])
        self.assertAlmostEqual(row['logA'], np.log(A[ids]).mean())
        self.assertNotAlmostEqual(row['logA'], np.log(A[ids].mean()))
        self.assertAlmostEqual(row['radius'], 1.)
        self.assertAlmostEqual(row['curvature'], 1.)


if __name__ == '__main__':
    unittest.main()
