"""Replay the location and topology checks from stored measurements."""
from score import *
from forecast import features
import unittest, tempfile

class Controls(unittest.TestCase):
    def test_seam(self):
        self.assertEqual(distance(237,2),5)
        self.assertEqual(distance(120,0),120)
        self.assertEqual(sum(distance(174,j)<=15 for j in range(240)),31)
        self.assertEqual((idx[225]<15).sum(),15)
    def test_no_target(self):
        self.assertIsNone(endpoint(np.zeros((101,240)),'local97'))
        self.assertIsNone(endpoint(np.zeros((100,240)),'absolute'))
    def test_crossing(self):
        x=np.zeros((101,240));x[97:,idx[231]]=-2;x[97:,idx[112]]=2
        v,p,total=endpoint(x,'local97')
        self.assertEqual(v.argmax(),231)
        self.assertEqual(total,180)
        self.assertEqual(endpoint(x,'absolute')[0].argmax(),231)
    def test_unequal_references(self):
        x=np.zeros((101,240));x[:49,idx[120]]=2.;x[97:,idx[5]]=-.5
        self.assertEqual(endpoint(x,'local97')[0].argmax(),120)
        self.assertEqual(endpoint(x,'uniform')[0].argmax(),5)
        self.assertEqual(endpoint(x,'absolute')[0].argmax(),5)
    def test_reject_future(self):
        with self.assertRaises(ValueError):features(np.zeros((50,240,3)),np.ones((50,240)),np.ones((50,240)))

def check_labels(b):
    with np.load(data/(b+'_early.npz')) as d:
        arrays=[d[k] for k in ['xyz','J','sep']]
    base,_,_,scores=features(*arrays)
    for sign,offset in [(1,57),(-1,91)]:
        order=(offset+sign*np.arange(240))%240
        other,_,_,changed=features(*(a[:,order] for a in arrays))
        positions=(order-(29 if sign<0 else 0))%240
        for k,winner in other.items():
            assert positions[winner]==base[k],(b,k,sign,winner,base[k])
        for k,v in scores.items():
            np.testing.assert_allclose(v[positions],changed[k],atol=1e-11,rtol=1e-11)
def check_snapshots(c):
    ref={round(float(r['t'])*10):r for r in read(data/(c+'_trace.csv'))}
    assert tuple(ref)==topcheck.TICKS
    with np.load(data/(c+'_support.npz')) as f, tempfile.TemporaryDirectory() as tmp:
        for tag in f.files:
            tick=int(tag[1:]);path=Path(tmp)/f'{tick:05d}.bin'
            f[tag].tofile(path)
            z=topcheck.measure(path,h,full=True)
            for k,v in z.items():
                u=ref[tick][k]
                if v=='':assert u==''
                else:np.testing.assert_allclose(float(u),v,atol=1.e-9,rtol=0)
        return len(f.files)
def audit():
    q={x['code']:x for x in read(results/'confirmation.csv')}
    cases={r['code']:r for r in read(results/'branches.csv')}
    forecasts=read(results/'forecasts.csv')
    n=0
    assert len({r['state48'] for r in forecasts})==len(blocks)
    for row in forecasts:
        b=row['block']
        check_labels(b)
        with np.load(data/(b+'_early.npz')) as z:
            actual,_=prediction(b,z)
            assert all(str(v)==row[k] for k,v in actual.items())
        for arm in 'UP':
            c=b+arm;r=cases[c];n+=check_snapshots(c)
            assert q[c]['verdict']==r['verdict']
            z,_,_,_=history(c)
            if r['observed']!='':
                # Independently sum by the signed / absolute identity.
                d=z[46:49].mean(0)-z[97:101]
                p=(.5*(np.abs(d)+d)*np.array([.5,1.,1.,.5])[:,None]).sum(0)
                m=np.array([np.roll(p,-i)[:30].sum() for i in range(240)])
                assert np.argmax(m)==int(r['observed'])
                assert abs(float(r['total_loss'])-p.mean())<1e-12
                assert abs(float(r['peak_share'])-m.max()/p.sum())<1e-11
                assert int(r['forecast_hit'])==int(len(set(idx[int(row['combined'])])&set(idx[int(r['observed'])]))>=15)
    assert len(cases)==len(q)==16
    assert len(read(results/'pairs.csv'))==8
    print('Checked',n,'decision frames with full face search and',len(q),'verdict pairs.')
    print('All cyclic, reversal, input, loss, and independent topology checks passed.')
if __name__=='__main__':
    if '--checks' in sys.argv:audit()
    else:unittest.main()
