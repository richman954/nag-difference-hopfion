import unittest
from score import *
def case(n,fam,y,m=1.):
    d=dict(case=n,mesh='c',family=fam,join=y,first='',duration='',recovery='',joined=0,recurrence='',transfer=0)
    for j,x in enumerate(motion+['logA','logJ','netA','netJ','tvA','tvJ']):d[x]=j*m
    return d
class Protocol(unittest.TestCase):
    def test_cutoff(self):
        s=[dict(t=t,logJ=0,logsv=-.3,**dict.fromkeys(motion,1.)) for t in range(88,109,4)]
        for z in (s,s[:-2],s[::-1],s[1:]):
            with self.assertRaises(AssertionError):vector(z)
        self.assertEqual(vector(s[:-1])['logA'],.6)
    def test_sign(self):
        s=[dict(t=t,logJ=-1.,logsv=-a/2-.5,**dict.fromkeys(motion,1.)) for t,a in zip(range(88,105,4),[.1,.2,.4,.2,.1])]
        v=vector(s);self.assertAlmostEqual(v['tvA'],.6);self.assertAlmostEqual(v['netA'],0.)
    def test_tolerance(self):
        a=dict.fromkeys(CAL,0)
        self.assertEqual(match(a,CAL)['worst'],1)
        for k in CAL:self.assertGreater(match(a,dict(a,**{k:-CAL[k]*1.0001}))['worst'],1)
    def test_family(self):
        q=[case('a','one',1),case('b','one',1),case('c','two',0)]
        with self.assertRaises(AssertionError):fit(q,[case('other','one',0)],'join')
        self.assertEqual(fit(q,[case('d','three',0)],'join')[0]['constant'],.5)
    def test_outcome_blind(self):
        q=[case('a','one',1,2),case('c','two',0)]
        x=[case('d','three',0)]
        p=fit(q,x,'join')
        x[0].update(join=1,first=122,joined=4.3,recurrence=1)
        self.assertEqual(fit(q,x,'join'),p)
    def test_join_only(self):
        q=[case('a','one',1,2),case('c','two',0)]
        q[0]['first']=151
        z=fit(q,[case('d','three',0)],'first')[0]
        self.assertEqual(z['training'],1);self.assertEqual(z['JA'],151)
    def test_loss_family(self):
        refs=[dict(case=n,wall=0,unknown=0,join=0) for n in 'abc']
        p=[dict(case=n,target='join',family='x' if n!='c' else 'y',**dict.fromkeys(models,int(n=='c'))) for n in 'abc']
        self.assertEqual(losses(refs,p,'c')[0][0]['J'],.5)
        refs[-1]['wall']=1
        self.assertEqual(losses(refs,p,'c')[0][0]['J'],0.)
    def test_ridge_duplicate(self):
        q=[case('a','one',1,2),case('c','two',0)]
        z=fit(q,[case('d','three',0)],'join')[0]
        self.assertNotEqual(z['J_copy'],z['J'])
if __name__=='__main__':unittest.main()
