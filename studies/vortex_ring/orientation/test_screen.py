import unittest
from pathlib import Path
import prep as p
import numpy as np
from analyze import screen_points
from tensors import metrics
from measure import nearest
from prepare import current
def read(n):return p.read(Path('results')/(n+'.csv'))
class Screen(unittest.TestCase):
    def test_segment_reference(self):
        a,b=nearest(np.array([[1.,1.,0],[4.,1.,0]]),np.array([[0.,0.,0],[2.,0.,0]]),np.array([[1.,0.,0],[3.,0.,0]]))
        np.testing.assert_allclose(a,[[0,-1,0],[-2,-1,0]])
        np.testing.assert_allclose(b,[[2,0,0],[3,0,0]])
    def test_resolution_screen(self):
        def state(y,shift=0):
            d=np.array([[[2.,0,0],[0,y,0]]]);dr=np.array([[0.,1.,0]])
            return dict(**metrics(d,dr,dr),mesh='f',x=np.array([[shift,0,0]]),dr=dr)
        base=state(1)
        self.assertTrue(screen_points([base,state(1.02)])['eligible'][0])
        self.assertFalse(screen_points([base,state(1.02,.4)])['eligible'][0])
        self.assertFalse(screen_points([base,state(1.9)])['eligible'][0])
    def test_core_current(self):
        r=np.random.default_rng(87)
        a=r.normal(size=(5,6,7))+1j*r.normal(size=(5,6,7))
        b=(2*a.real+.5j*a.imag)*np.exp(.48j)
        self.assertLess(max(current(a,b,.625,np.ones_like(a.real))),1e-13)
    def test_cluster_accounting(self):
        self.assertEqual(len(read('original_contrasts')),14)
        self.assertEqual(len(read('original_arcs')),42)
        self.assertEqual(len(read('field_sources')),160)
        self.assertEqual(len(read('preparations')),16)
        self.assertEqual(len(read('timeline')),144)
        self.assertEqual(len(read('restoration')),720)
    def test_no_ambiguous_certification(self):
        q=read('quality')
        self.assertEqual([sum(int(a[k]) for a in q) for k in ('separate','ambiguous','other')],[2204,35,1])
        self.assertTrue(all(a['passes']=='0' for a in q if int(a['ambiguous'])+int(a['other'])))
        self.assertLess(float(read('loop_check')[2]['diameter_in_cells']),1)
    def test_intervention(self):
        for a in read('preparations'):
            self.assertAlmostEqual(float(a['work']),0 if a['arm']=='free' else 8.3,places=6)
            self.assertLess(abs(float(a['dlogJ'])),1e-6)
            self.assertAlmostEqual(np.exp(float(a['dlogA'])),1.25 if a['arm']=='magnitude' else 1,places=6)
        for a in read('decomposition'):
            self.assertAlmostEqual(float(a['delta_q']),float(a['spectrum_term'])+float(a['alignment_term']),places=11)
    def test_no_late_inputs(self):
        self.assertEqual(set(r['t'] for r in read('timeline')),{'pre','88','92','96','100','104'})
        self.assertEqual({r['t'] for r in read('diagnostics')},{'90','100','104'})
        self.assertTrue(all(r['restored']=='0' for r in read('restoration') if r['arm'] in ('parallel','transverse') and r['center']=='1'))
    def test_report_markers(self):
        body=Path('results/Orientation_screen.html').read_text()
        self.assertTrue('data:image/png;base64,' in body)
        self.assertFalse(any(k in body for k in ['TIMETABLE','GRAPHTABLE','GAINTABLE','FIGDATA']))
