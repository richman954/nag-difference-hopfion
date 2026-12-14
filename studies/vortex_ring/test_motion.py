"""Unit checks for the motion audit. No external trajectories required."""
import unittest
import numpy as np
import motion

def circle():
    a = 2*np.pi*np.arange(240)/240
    r = np.column_stack((np.cos(a), np.sin(a), np.zeros_like(a)))
    t = np.arange(61)
    return dict(xyz=np.tile(r,(61,1,1))*8, h=.5, t=t, gap=6-.01*t,
                J=np.broadcast_to(1-.001*t[:,None],(61,240)), vel=np.zeros((59,2)))

class MotionTests(unittest.TestCase):
    def test_translation(self):
        a,b = circle(),circle()
        b['xyz'][:,:,2] += .002*np.maximum(0,b['t']-48)[:,None]
        m = motion.match(a,b)
        self.assertEqual((m['full_motion'],m['motion_tenth']),(1,0))
        self.assertAlmostEqual(m['center_max'], .024)
        self.assertAlmostEqual(m['normal_max_rms'], .003)
        self.assertAlmostEqual(m['deform_max_rms'], 0.)
        self.assertAlmostEqual(m['center_mean9'], .002)
        self.assertEqual(m, motion.match(b,a))
        b['xyz'] *= np.array([1.,1.,2.])
        m=motion.match(a,b)
        self.assertEqual((m['full_history'],m['full_motion']),(1,0))
        self.assertAlmostEqual(m['motion_ratio'], .004/.003)

    def test_shape(self):
        a,b=circle(),circle()
        b['xyz'][-1] *= 1.001
        m=motion.match(a,b)
        self.assertAlmostEqual(m['center_max'],0.)
        self.assertAlmostEqual(m['deform_max_rms'],.012)
        self.assertFalse(m['full_motion'])

    def test_measurement_prefix(self):
        a,b=circle(),circle()
        b['xyz'][:50,:,1] += .0005
        m=motion.match(a,b)
        self.assertEqual((m['motion_ok'],m['prefix_ok'],m['full_motion']),(1,0,0))
        self.assertTrue(motion.match(a,a)['motion_tenth'])

    def test_backward_only(self):
        a,b=circle(),circle()
        b['xyz'][-1] += .1
        for key in ('center','drift','normal','deform'):
            np.testing.assert_array_equal(motion.history(a['xyz'])[key][:-1],
                                          motion.history(b['xyz'])[key][:-1])
        b['t'][-1] = 61
        with self.assertRaises(ValueError): motion.match(a,b)

    def test_grids(self):
        a,b=circle(),circle()
        b['h'] = 5/11
        with self.assertRaises(ValueError): motion.match(a,b)
if __name__=='__main__':
    unittest.main()
