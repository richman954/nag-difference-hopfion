import unittest
from classify import *
from forecast import vector,allx
from match import CAL,pair
from sensitivity import timing
from copy import deepcopy
def trace(seq,dt=.2):
    return [dict(t=round(i*dt,3),nloops=int(k=='r'),nopen=1,wopen=1,agree=1,cycles=int(k=='r'),
                 bad=0,ambiguous=0,open_length=80 if k=='r' else 137,length=57 if k=='r' else '',gap=1 if k=='r' else '',wall=6 if k=='r' else '')
            for i,k in enumerate(seq)]
class Checks(unittest.TestCase):
    def test_recurrence(self):
        q=trace('r'*5+'j'*6+'r'*7+'j'*7+'r'*6)
        a,b=classify('q',q,0,6)
        self.assertEqual((a['returns'],a['n_joins'],a['clear'],a['strictreturn']),(2,2,0,0))
        self.assertEqual(a['joined'],2.6)
        self.assertEqual((b[1]['span'],b[1]['mid_duration'],b[1]['duration_upper']),(1.,1.2,1.4))
        self.assertEqual(a['long2'],0)
    def test_sustained_clearance(self):
        q=trace('r'*5+'j'*6+'r'*10)
        for v in q[-5:]:v['gap']=2.1
        self.assertEqual(classify('q',q,0,4)[0]['clear'],0)
        q[-6]['gap']=2
        self.assertEqual(classify('q',q,0,4)[0]['clear'],1)
    def test_censor(self):
        a,b=classify('q',trace('r'*10+'j'*11),0,4)
        self.assertEqual(a['verified'],1)
        self.assertEqual(a['long10'],'')
        self.assertEqual(a['long2'],1)
        self.assertEqual(a['back10'],'')
        self.assertEqual(b[-1]['duration_upper'],'')
        self.assertEqual(timing([a],'q')[0]['upper'],1.)
    def test_single_frame(self):
        a,b=classify('q',trace('r'*5+'j'+'r'*15),0,4)
        self.assertEqual(a['verified'],'')
        self.assertEqual(a['joined'],.2)
    def test_unknown(self):
        q=trace('r'*6+'j'*15);q[6]['agree']=0
        a,b=classify('q',q,0,4)
        self.assertEqual(a['verified'],'')
        self.assertEqual(a['unknown'],.2)
    def test_contact_support(self):
        for k,y in [('gap',3),('wall',2),('length',120)]:
            q=trace('r'*6+'j'*15);q[5][k]=y
            self.assertEqual(classify('q',q,0,4)[0]['verified'],'')
    def test_incomplete(self):
        q=trace('r'*20);self.assertRaises(AssertionError,classify,'q',q,0,4)
    def test_threshold(self):
        x=dict.fromkeys(CAL,0)
        self.assertTrue(pair(x,CAL)['core'])
        self.assertFalse(pair(x,dict(CAL,speed=.010001))['core'])
    def test_changes(self):
        obs=[dict.fromkeys(allx,k)|dict(t=88+i*4) for i,k in enumerate([0.,1.,0.,-1.,0.,500.])]
        a=vector(obs)
        self.assertEqual(a['tv_logJ'],4)
        self.assertEqual(a['net_logJ'],0)
        self.assertEqual(a,vector(obs[:-1]))
    def test_reverse_transfer(self):
        q=trace('r'*5+'j'*6+'r'*10);q[11]['open_length']=132
        a,b=classify('q',q,0,4)
        self.assertEqual(a['returns'],0)
        self.assertEqual(b[-1]['confirmed'],0)
if __name__=='__main__':unittest.main()
