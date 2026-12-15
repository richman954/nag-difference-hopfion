"""Small manufactured checks of the movement screen and follow-up diagnostics."""
import unittest

import numpy as np

from motion_audit import audit, contrast


def ring(speed=0.):
    t = np.arange(81)
    theta = 2*np.pi*np.arange(240)/240
    curve = np.column_stack((8*np.cos(theta), 8*np.sin(theta), np.zeros(240)))
    x = np.tile(curve, (len(t), 1, 1))
    x[:, :, 2] += speed*np.maximum(0, t-48)[:, None]
    return dict(h=.5, xyz=x, J=np.tile((1-.001*t)[:, None], (1,240)),
                vel=np.zeros((59,2)), gap=5-.01*t, t=t)


class Matching(unittest.TestCase):
    def test_equal_size_opposite(self):
        r = audit('B1063', dict(U=ring(), W=ring(.001), S=ring(-.001)))[0]
        self.assertEqual((r['pair'],r['motion_ok'],r['full_motion']), ('SW',1,1))
        self.assertAlmostEqual(r['pre_normal_ratio'], 1.)
        self.assertAlmostEqual(r['pre_normal_cosine'], -1.)
        self.assertAlmostEqual(r['pre_normal_diff'], 2*r['pre_normal_a'])
        self.assertAlmostEqual(r['post_normal_diff'], .002)
        self.assertAlmostEqual(r['post_deform_diff'], 0.)

    def test_cutoff(self):
        records = dict(U=ring(), W=ring(.001), S=ring(.0005))
        a = audit('B1063',records)[0]
        records['S']['xyz'][61:, :, 2] += .1
        b = audit('B1063',records)[0]
        for k in a:
            if not k.startswith('post_'):
                self.assertEqual(a[k],b[k])
        self.assertLess(a['post_normal_diff'], b['post_normal_diff'])

    def test_distinct_screens(self):
        one, two = ring(), ring()
        two['J'][55:] *= 1.10
        r = audit('B1063', dict(U=one, S=two))[0]
        self.assertEqual((r['motion_ok'], r['full_motion']), (1,0))
        self.assertEqual(r['pre_normal_ratio'], '')
        self.assertEqual(r['pre_normal_cosine'], '')
        self.assertFalse(audit('B1063', dict(W=one, A=two)))

    def test_grid(self):
        with self.assertRaises(ValueError):
            audit('B1159', dict(U=ring(), A=ring()))

    def test_zero_control(self):
        a = np.ones((6,3))
        c = contrast(a, 0*a, 0*a, 1.)
        self.assertAlmostEqual(c['a'], 3**.5)
        self.assertEqual((c['ratio'],c['cosine']), (0.,''))


if __name__ == '__main__':
    unittest.main()
