"""Extra checks for cutoff discipline, placement, scaling and eligibility."""
from summarize import *
import unittest
from forecast import fit
class GuardTests(unittest.TestCase):
    def test_border(self):
        base={'time':'150','outcome':'first_gap'}
        for dt,expected in [(-2,'harm'),(-1.8,'neutral'),(1.8,'neutral'),(2,'help')]:
            self.assertEqual(classify_effect(base,dict(base,time=150+dt))[0],expected)
        self.assertEqual(classify_effect(base,dict(outcome='no_gap')),('help',''))
        self.assertEqual(classify_effect(base,dict(outcome='unresolved')),('unresolved',''))
    def test_earliest_time(self):
        d=read(R/'dev_design.csv')
        for n in set(z['case'] for z in d):
            q=read(R/(n+'_observations.csv'))
            early=features(q[:3])[0]
            self.assertEqual(early['policy'],'shared')
            for k in G+A:
                self.assertAlmostEqual(early['signed_'+k],float(q[2][k])-float(q[0][k]))
                variation=sum(abs(float(q[i][k])-float(q[i-1][k])) for i in [1,2])
                self.assertAlmostEqual(early['variation_'+k],variation)
    def test_no_test_scaling(self):
        import copy
        train=read(R/'dev_design.csv')
        target=read(R/'test_design.csv')
        self.assertEqual(len(set(z['case'] for z in train)),2)
        y=truth_dev()
        pred=predict(target,train,y)
        # Dummy metadata and even the true outcomes added as extra columns cannot enter a fit.
        altered=copy.deepcopy(target)
        for q in altered:
            q.update(time=123,join=999,theta=22,effect='harm',truth=0)
        self.assertEqual(pred,predict(altered,train,y))
        for i in [0,len(target)-1]:
            single=predict([target[i]],train,y)
            for k in FAMILY:
                self.assertEqual(single[0][k],pred[i][k])
                for lab in LABELS:
                    self.assertAlmostEqual(single[0][k+'_'+lab],pred[i][k+'_'+lab],places=8)
        with self.assertRaises(AssertionError):predict(train,train,y)
    def test_site_response(self):
        rows=read(R/'test_design.csv')
        for case in {r['case'] for r in rows}:
            arm=[s for s in rows if s['case']==case]
            self.assertEqual(len(arm),9)
            for t in TIMES[1:]:
                fixed,moving=[s for s in arm if int(s['t'])==t]
                self.assertTrue(all(fixed[k]==moving[k] for k in G+A+['source']))
                self.assertEqual(fixed['policy'],'fixed')
                self.assertEqual(moving['policy'],'moving')
                self.assertGreater(sum(abs(float(fixed[k])) for k in ['dx','transverse']),0.)
    def test_identical_continuation(self):
        row=read(R/'zero_work.csv')[0]
        measurements=read(R/(row['parent']+'_observations.csv'))
        self.assertEqual(row['digest'],next(x['source'] for x in measurements if x['t']==row['t']))
        self.assertEqual(int(row['frames']),420)
        self.assertEqual(int(row['equal']),1)
if __name__=='__main__':unittest.main()
