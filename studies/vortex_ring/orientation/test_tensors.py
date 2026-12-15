"""Algebra and numerical-degeneracy controls, independent of field integration."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from tensors import metrics


def outer(x):
    return x[:, :, None] * x[:, None, :]


class TensorControls(unittest.TestCase):
    def setUp(self):
        rng = self.rng = np.random.default_rng(7127903)
        self.D = rng.normal(size=(100, 2, 3))
        self.x, self.v = rng.normal(size=(2, 100, 3))
        self.o = metrics(self.D, self.x, self.v)

    def test_identical_spectrum_rotated_axis(self):
        D = np.array([[[2,0,0],[0,.5,0]], [[.5,0,0],[0,2,0]]])
        o = metrics(D, [[1,0,0]]*2, [[0,3,4]]*2)
        for name, expected in dict(J=1, A=4, trace=4.25, gap_rel=15/17,
                                   fraction=1, q=[4,.25], align=[0,1],
                                   fraction_v=.6, q_v=[.25,4], align_v=[1,0]).items():
            assert_allclose(o[name], expected)
        self.assertAlmostEqual(o["q"][0] / o["q"][1], 16)

    def test_product_area_energy_and_rayleigh(self):
        o = self.o
        cross = np.cross(self.D[:, 0], self.D[:, 1])
        assert_allclose(o["J"], np.linalg.norm(cross, axis=1))
        assert_allclose(o["J"], o["s1"] * o["s2"])
        assert_allclose(o["A"], o["s1"] / o["s2"])
        assert_allclose(o["trace"], o["J"] * (o["A"] + 1/o["A"]))
        assert_allclose(o["gap_rel"], (o["s1"]**2-o["s2"]**2) / o["trace"])
        assert_allclose(o["tangent"], cross/o["J"][:, None], atol=1e-14)
        assert_allclose(o["G"] @ o["weak"][:, :, None],
                        (o["s2"]**2)[:, None, None] * o["weak"][:, :, None], atol=1e-14)
        for suffix, inp in [("", self.x), ("_v", self.v)]:
            e = o["e"+suffix]
            assert_allclose(e, np.cross(o["tangent"], np.cross(inp, o["tangent"])) /
                            (np.linalg.norm(inp, axis=1)*o["fraction"+suffix])[:, None],
                            atol=2e-14)
            assert_allclose(o["q"+suffix], np.einsum("ni,nij,nj->n",e,o["G"],e))
            a = o["align"+suffix]
            assert_allclose(o["q"+suffix], o["s1"]**2*(1-a)+o["s2"]**2*a, atol=3e-14)

    def test_constant_phase_and_smooth_phase_at_exact_zero(self):
        grad = self.D[:, 0] + 1j*self.D[:, 1]
        dchi = self.rng.normal(size=self.x.shape)
        for chi in (np.full((len(grad),1),1.34), self.rng.normal(size=(len(grad),1))):
            psi = np.zeros_like(chi, dtype=complex)
            gp = np.exp(1j*chi) * (grad + 1j*psi*dchi)
            rotated = metrics(np.stack([gp.real,gp.imag],axis=1),self.x,self.v)
            for key in ("G","trace","J","A","tangent","e","q","align","q_v","align_v"):
                assert_allclose(self.o[key],rotated[key],atol=2e-14)
            assert_allclose(outer(self.o["weak"]),outer(rotated["weak"]),atol=2e-14)

    def test_spatial_rotation_covariance(self):
        R, _ = np.linalg.qr(self.rng.normal(size=(3,3)))
        if np.linalg.det(R) < 0:
            R[:,0] *= -1
        z = metrics(self.D @ R.T, self.x @ R.T, self.v @ R.T)
        o = self.o
        assert_allclose(z["G"], R @ o["G"] @ R.T, atol=2e-14)
        assert_allclose(outer(z["weak"]),outer(o["weak"] @ R.T),atol=2e-14)
        for key in ("e","e_v","tangent"):
            assert_allclose(z[key],o[key] @ R.T,atol=2e-14)
        for key in ("q","align","fraction","q_v","align_v","fraction_v","J","A","trace"):
            assert_allclose(z[key],o[key],atol=2e-14)

    def test_sign_and_unit_invariance(self):
        o = self.o
        z = metrics(self.D,-self.x*100.,-self.v/1000.)
        for suffix in ("","_v"):
            for key in ("q","align","fraction"):
                assert_allclose(o[key+suffix],z[key+suffix],atol=2e-14)
            assert_allclose(o["align"+suffix],
                            np.sum(-o["weak"] * o["e"+suffix],axis=1)**2,atol=2e-14)

    def test_isotropy_machine_guard_and_rank_loss(self):
        D = np.array([[[1.,0,0],[0,t,0]] for t in (1.,1.-2e-16,.999999,0.,1e-18,0.)])
        D[-1]=0.
        z = metrics(D,[[1,1,1]]*6,[[0,1,0]]*6)
        assert_array_equal(z["valid_core"],[1,1,1,0,0,0])
        assert_array_equal(z["valid_axis"],[0,0,1,0,0,0])
        assert_allclose(z["q"][:2],1)
        self.assertTrue(np.isnan(z["weak"][:2]).all())
        self.assertTrue(np.isnan(z["gap_rel"][-1]))
        for key in ("align","align_v"):
            self.assertTrue(np.isnan(z[key][:2]).all())
        for key in ("A","q","tangent","align_v","fraction","weak"):
            self.assertTrue(np.isnan(z[key][3:]).all())

    def test_tangent_only_and_null_directions(self):
        z = metrics(self.D,self.o["tangent"],np.zeros_like(self.v))
        self.assertTrue(z["valid_axis"].all())
        for suffix in ("","_v"):
            self.assertFalse(z["valid_e"+suffix].any())
            for key in ("e","q","align"):
                self.assertTrue(np.isnan(z[key+suffix]).all())
        assert_allclose(z["fraction"],0,atol=2e-14)
        self.assertTrue(np.isnan(z["fraction_v"]).all())

    def test_invalid_input(self):
        for D,x,v in ((self.D[:1],self.x,self.v),(self.D[:,0],self.x,self.v),
                      (self.D,self.x*1j,self.v),(self.D,self.x,np.full_like(self.v,np.nan))):
            with self.assertRaises(ValueError):
                metrics(D,x,v)


if __name__ == "__main__":
    unittest.main()
