"""Analysis regression tests, requiring no field files."""
import unittest
from collections import Counter
from score import *
from match import CAL,pair
class Study(unittest.TestCase):
    def test_endpoints(self):
        a=dict(outcome='first_gap',time=120)
        b=dict(outcome='no_gap',time='')
        self.assertEqual(effect(a,b),'help')
        self.assertEqual(effect(b,a),'harm')
        self.assertEqual(effect(a,dict(a,time=118)),'harm')
        self.assertEqual(effect(a,dict(a,time=122)),'help')
        self.assertEqual(effect(a,dict(a,time=118.2)),'neutral')
        self.assertEqual(effect(b,dict(a,outcome='unresolved')),'unresolved')
        self.assertEqual(effect(b,b),'neutral')
    def test_receiver(self):
        self.assertEqual(first([0,.01,.008,.01,.01],.01),3)
        self.assertEqual(first([0,.012,0,.017],.01),'')
        self.assertEqual(first([0,.012,.012],.02),'')
    def test_gate(self):
        a=dict.fromkeys(CAL,0.)
        self.assertEqual(pair(a,CAL)['core'],1)
        z=pair(a,dict(CAL,speed=.01001))
        self.assertTrue(z['geo'] and not z['velocity'])
        self.assertFalse(pair(a,dict(CAL,logJ=.021))['core'])
    def test_reversals(self):
        v=[dict.fromkeys(G+A,float(j))|dict(t=4*i) for i,j in enumerate([0,2,0,-1,0])]
        x=readings(v,16)
        self.assertEqual(x['signed_logJ'],0)
        self.assertEqual(x['variation_logJ'],2)
        self.assertEqual(x['long_excess_logJ'],6)
        self.assertRaises(AssertionError,readings,v[1:],16)
    def test_costs(self):
        def synth(e,w):
            return dict.fromkeys(BLOCKS,w)|dict(pilot=w,family='X',effect=e)
        m=metrics([synth('harm',.19),synth('neutral',.20),synth('unresolved',.13)],'both','demo')
        self.assertEqual((m['cost'],m['upper'],m['missed'],m['false']),(5,9,1,1))
    def test_split(self):
        d,y,w=training()
        self.assertEqual(len(set(r['case'] for r in d)),6)
        self.assertAlmostEqual(w.sum(),1)
        self.assertTrue(set(z['case'] for z in read(R/'main_design.csv')).isdisjoint(r['case'] for r in d))
        forbidden={'shift','effect','case','arrival','first_contact','join','family','verdict','natural','key'}
        for name,x in BLOCKS.items():self.assertTrue(set(x).isdisjoint(forbidden))
    def test_clock_labels(self):
        u,v=read(R/'clock_scores.csv')
        self.assertEqual(u['source'],v['source'])
        for k in ['B','field','signed','variation','both']:self.assertEqual(u[k],v[k])
        self.assertLess(float(u['clock']),.2)
        self.assertGreater(float(v['clock']),.2)
    def test_no_duplicates(self):
        a=read(R/'main_design.csv')
        self.assertEqual(sum(z['panel']=='balanced' for z in a),48)
        self.assertEqual(set(Counter(r['source'] for r in a).values()),{2})
        self.assertEqual(len({r['key'] for r in a}),56)
if __name__=='__main__':unittest.main()
