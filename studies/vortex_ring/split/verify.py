"""Independent consistency checks. No check presupposes an intervention wins."""
from assess import *
import unittest
class Records(unittest.TestCase):
 def setUp(self):
    self.trials={v['code']:v for v in read(P/'data/results.csv')}
    self.delta={(v['block'],v['reference']):v for v in read(P/'data/split_minus.csv')}
 def test_all_arms(self):
    self.assertEqual(set(self.trials),{b+a for b in PANEL for a in ARMS})
    self.assertEqual(len(self.delta),18)
    for b in PANEL:
        work=np.array([float(self.trials[b+a]['added'])for a in ARMS])
        np.testing.assert_allclose(work,[0,1.26936,1.26936,1.26936],rtol=1e-7)
        tags=[json.loads((P/'data'/(b+a+'.json')).read_text())for a in ARMS]
        self.assertEqual(len(set(v['state48'] for v in tags)),1)
        self.assertEqual(len(set(v['state80'] for v in tags)),4)
        self.assertEqual(len(set(tuple(v['sites']) for v in tags)),1)
        for v in tags[1:]:
            doses=[sum(z['added'] for z in v['events'] if z['t']==t)for t in range(48,57)]
            np.testing.assert_allclose(doses,.36*np.array([.032,.234,.115,.266,.034,.145,.900,.900,.900]),rtol=1e-6)
 def test_independent_integration(self):
    rr=read(P/'data/audit.csv')
    self.assertEqual(len(rr),24)
    for row in rr:
        v=self.trials[row['code']]
        for i,j in WINDOWS:
            key=f'{i}_{j}'
            self.assertAlmostEqual(float(row['deficit_'+key]),float(v['whole_'+key]),places=12)
            self.assertAlmostEqual(float(row['net_'+key]),float(v['whole_net_'+key]),places=12)
            self.assertAlmostEqual(float(row['net_'+key]),float(row['harm_'+key])-float(row['benefit_'+key]),places=12)
 def test_site_balance(self):
    rr=read(P/'data/sensitivity.csv')
    self.assertEqual(len(rr),18)
    for r in rr:
        z=self.delta[(r['block'],r['reference'])]
        self.assertAlmostEqual(float(z['whole_60_80']),float(r['delta']),places=12)
        self.assertAlmostEqual(sum(float(r[k+'_contrib'])for k in ('W','N','other')),float(r['delta']),places=12)
        self.assertAlmostEqual(float(z['whole_60_80']),float(z['whole_48_80'])-float(z['whole_48_60']),places=12)
 def test_scope(self):
    self.assertEqual(len(read(P/'data/motion.csv')),36)
    self.assertEqual(len(read(P/'data/delivery.csv')),144)
    self.assertEqual(len(read(P/'data/currents.csv')),24*61*3*2)
    for r in read(P/'data/motion.csv'):
        self.assertEqual(int(r['motion_ok']),int(float(r['motion_ratio'])<=1.))
    for r in read(P/'data/delivery.csv'):
        self.assertLessEqual(abs(float(r['extra'])),float(r['extra_unsigned'])+1e-12)
        self.assertEqual(int(r['sustained']),int(float(r['duration'])>=2))
 def test_continuation(self):
    ext=read(P/'data/followup.csv')
    self.assertEqual({r['code'] for r in ext},{b+a for b in PANEL[-2:] for a in ARMS})
    for r in ext:
        self.assertGreater(float(r['min_gap_81_100']),0)
        self.assertGreater(float(r['min_J_81_100']),0)
        self.assertAlmostEqual(float(r['whole_60_80']),float(self.trials[r['code']]['whole_60_80']),places=12)
        self.assertAlmostEqual(float(r['whole_60_100']),float(r['whole_60_80'])+float(r['whole_80_100']),places=12)
 def test_episode(self):
    t=np.arange(21)/5
    self.assertEqual(longest(t,np.zeros(21,bool)),('','',0.))
    self.assertEqual(longest(t,t<=2),(0.,2.,2.))
    self.assertEqual(longest(t,(t<1)|(t>=2.2)),(2.2,4.,1.8))
if __name__=='__main__':unittest.main()
