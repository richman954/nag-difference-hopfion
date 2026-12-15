import unittest
import numpy as np
class Occupation(unittest.TestCase):
    def test_extrema(self):
        for a in [-1.,0.,2.,2.5,3.,5.]:
            for b in [-1.,0.,2.,2.5,3.,5.]:
                t=np.linspace(2.,3.,201)
                delta=abs(a-t)-abs(b-t)
                self.assertAlmostEqual(min(delta),min(delta[0],delta[-1]))
                self.assertAlmostEqual(max(delta),max(delta[0],delta[-1]))
    def test_right_censor(self):
        from events import evaluate
        def row(i):
            loop=int(i<5)
            return dict(t=104+i/5,nloops=loop,cycles=loop,nopen=1,wopen=1,bad=0,ambiguous=0,agree=1,open_length=30-loop*10,gap=1.,wall=7.,length=10.)
        z,_=evaluate('onset',[row(i) for i in range(381)],180,2)
        self.assertEqual((z['join'],z['first_censored']),(1,1))
        self.assertAlmostEqual(z['duration'],180.1-z['first'])
        self.assertAlmostEqual(z['duration'],z['joined'])
