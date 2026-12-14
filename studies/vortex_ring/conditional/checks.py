"""Numerical controls for the spatial predictor analysis."""
import itertools
import unittest
import numpy as np
import screen as s
import evaluate


class DistributionTests(unittest.TestCase):
    def test_far_probability(self):
        d = np.zeros(240)
        self.assertEqual(s.distribution(d), (0.,0.))
        d[[0,60]]=1.
        self.assertEqual(s.distribution(d)[1], .5)
        for a in [d[::-1], 4*d, np.roll(d, 200)]:
            self.assertAlmostEqual(s.distribution(a)[1], .5)
        d[60]=0.
        d[239]=1.
        self.assertEqual(s.distribution(d)[1], 0.)
        self.assertAlmostEqual(s.distribution(np.ones(240))[1], 121/240)

    def test_group_weights(self):
        np.testing.assert_allclose(s.weights([1,1,2]), [.5,.5,1.])

    def test_crossfit_excludes_whole_family(self):
        rows, endpoints = s.training()
        X,y = s.features(rows),s.labels(rows,endpoints)
        i = X[:,0] == -61.25
        changed = y.copy()
        changed[i] = 1 - y[i]
        np.testing.assert_allclose(s.crossfit(X,y)[i], s.crossfit(X,changed)[i], atol=1e-12)

    def test_weighted_training_duplicate(self):
        rows, endpoints = s.training()
        X,y = s.features(rows),s.labels(rows,endpoints)
        good = np.isfinite(y)
        X,y = X[good],y[good]
        repeated = np.r_[np.arange(len(X)),np.flatnonzero(X[:,0]==-61.25)]
        one, two = s.fit(X,y), s.fit(X[repeated], y[repeated])
        np.testing.assert_allclose(s.apply(one,X),s.apply(two,X),atol=1e-12)

    def test_bound_matches_all_completions(self):
        rng = np.random.default_rng(91)
        cases = np.array([0.,np.nan,1.,np.nan])
        scores = rng.random((4,len(s.MODELS)))
        angles = np.array([1,1,2,3])
        options=[]
        for y0,y1 in itertools.product((0,1),repeat=2):
            y=np.array([0,y0,1,y1])
            diff=(scores[:,-1]-y)**2-(scores[:,s.MODELS.index("weakest")]-y)**2
            options.append(np.average(diff,weights=s.weights(angles)))
        np.testing.assert_allclose(s.bounds(scores,cases,angles,"weakest"),[min(options),max(options)])

    def test_locked_models_and_families(self):
        rows, endpoints = s.training()
        self.assertEqual(len(rows),32)
        self.assertEqual(len({v["code"] for v in rows}),32)
        self.assertEqual(len({float(v["angle"]) for v in rows}),7)
        self.assertEqual(len(evaluate.read_models()),6)
        invalid = [dict(rows[0],angle=-68), *rows[1:]]
        with self.assertRaises(ValueError):
            s.fit_archive(invalid,endpoints)

    def test_out_of_scope_and_corrupt_inputs(self):
        with self.assertRaises(ValueError):
            s.distribution(np.full(240,-1.))
        with self.assertRaises(ValueError):
            s.fit(np.ones((3,8)),np.ones(3))
        with self.assertRaises(ValueError):
            s.forecast({}, [dict(angle=a,arm='pulse') for a in s.FORECAST_ANGLES])


if __name__=="__main__":
    unittest.main()
