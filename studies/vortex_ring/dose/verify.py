"""Unit tests and integration cross-checks. Run after analysis.py and independent.py."""
from pathlib import Path
import unittest,os,csv
import numpy as np
from scores import plateau,densest,cost
from analysis import longest,ARMS,BLOCKS,names,data
def get(name):
    with open(data/(name+'.csv')) as f:return list(csv.DictReader(f))

class Synthetic(unittest.TestCase):
    def test_stable_nonzero(self):
        x=np.ones((101,240))*.003
        x[:48]=0
        s=plateau(x)
        self.assertTrue(s['base_persists'] and s['level']>.99)
    def test_rotation_constant_norm(self):
        x=np.vstack([np.roll(np.arange(240)<30,i*10) for i in range(101)]).astype(float)
        self.assertAlmostEqual(np.ptp(x.std(1)),0)
        self.assertFalse(plateau(x)['loose'])
    def test_confirmation_and_persistence(self):
        x=np.ones((101,240));x[97:]*=1.5
        s=plateau(x)
        self.assertTrue(s['base'] and not s['base_persists'])
        x[89:97]=1.08
        s=plateau(x)
        self.assertTrue(s['spread']<.1 and not s['base'])
    def test_oscillation(self):
        x=np.ones((101,240));x[1::2]*=-1
        self.assertFalse(plateau(x)['base'])
    def test_zero_and_short_record(self):
        x=np.zeros((101,240))
        self.assertTrue(plateau(x)['base'])
        x[88]=1
        self.assertFalse(plateau(x)['base'])
        with self.assertRaises(ValueError):plateau(x[:96])
    def test_cyclic_concentration(self):
        self.assertEqual(densest(np.zeros(240))['share'],'')
        self.assertAlmostEqual(densest(np.ones(240))['share'],.125)
        y=np.zeros(240);y[-15:]=y[:15]=1
        self.assertEqual(densest(y),dict(start=225,share=1.,mass=.125))
    def test_local_before_spatial(self):
        z=np.zeros((81,240));z[60,::2]=1;z[60,1::2]=-1
        self.assertEqual(z[60].mean(),0.)
        self.assertEqual(cost(z)[60].mean(),.5)
    def test_duration(self):
        self.assertAlmostEqual(longest(np.r_[np.ones(10),0,np.ones(10)]),1.8)
        self.assertEqual(longest(np.ones(11)),2.)
        self.assertEqual(longest(np.zeros(30)),0.)

class Study(unittest.TestCase):
    def test_complete_and_independent(self):
        counts=[6,30,36,60,1190,60,120,12,8,16,24]
        for k,n in zip(names,counts):self.assertEqual(len(get(k)),n,k)
        key=lambda x:(x['block'],x['arm'],x['start'],x['stop'])
        other={key(x):x for x in get('independent')}
        self.assertEqual(len(other),60)
        settle={(z['block'],z['arm']):z for z in get('settling')}
        for z in get('windows'):
            ref=other[key(z)]
            for c in ('peak','loss'):self.assertAlmostEqual(float(z[c]),float(ref[c]),11)
            self.assertAlmostEqual(float(z['loss']),.5*(float(z['signed'])+float(z['absolute'])),12)
            if ref['spread']:
                for c in ('spread','shift'):
                    self.assertAlmostEqual(float(settle[key(z)[:2]][c]),float(ref[c]),10)
    def test_conservation_and_motion_prefix(self):
        for r in get('actual'):
            if r['arm']=='U':continue
            self.assertLess(float(r['paired_pct']),1.)
            self.assertGreater(float(r['min_clearance']),4)
        for r in get('motion'):self.assertEqual(r['prefix_ok'],'1')
    def test_decomposition(self):
        for v in get('balance'):
            delta=lambda a,b:float(v[a])-float(v[b])
            self.assertAlmostEqual(delta('S','W'),delta('S','D')+delta('D','W'),13)
            self.assertAlmostEqual(delta('saved_half_only','neighbor_cost'),float(v['saved_split']),13)
        for v in get('pairs'):
            self.assertAlmostEqual(sum(float(v['part_'+c]) for c in ['W','N','H','rest']),float(v['diff']),12)
            self.assertAlmostEqual(float(v['additional'])-float(v['avoided']),float(v['diff']),12)
    def test_censoring(self):
        for v in get('residual'):
            self.assertEqual(v['status']=='unresolved',v['mean_excess_97_100']=='')
if __name__=='__main__':unittest.main()
