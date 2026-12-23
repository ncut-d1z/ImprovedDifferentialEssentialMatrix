import unittest
from unittest.mock import patch
import numpy as np
from propagation import (jacobians, moments, gain, estimate, paired, basis,
                         log_at, FOCAL_PX)
from fusion import gains
from experiments.ratios import clouds, observe
from experiments.angles import flow


def fd_check(q, u, step_px=1e-4):
    p, s, _ = paired(q[None],u[None])
    assert s[0]=="ok"
    J, valid = jacobians(q[None],u[None],p)
    assert valid[0]
    n = 2*len(q)
    perturb = np.zeros((n,len(q),3))
    perturb[:,:,:2] = np.eye(n).reshape(n,len(q),2)*step_px/FOCAL_PX
    z = np.stack((u+perturb,u-perturb),axis=0).reshape(2*n,len(q),3)
    pert, status, _ = paired(np.broadcast_to(q,z.shape),z)
    assert (status=="ok").all()
    # Freeze the chart for both sets of perturbed directions.
    v = p[:,0].repeat(len(z),axis=0)
    F = basis(v)
    y = np.hstack([log_at(v,pert[:,i],F) for i in range(2)])
    fd = ((y[:n]-y[n:])/(2*step_px)).T
    return np.linalg.norm(J[0]-fd)/np.linalg.norm(fd)


class PropagationTests(unittest.TestCase):
    def test_jacobian(self):
        q, z, noise = clouds(3, size=1)
        for a in (15, 65, 90, 135, 160):
            for sigma in (0., .2, 1.):
                u=flow(q,z,a,"matched")+sigma*noise
                self.assertLess(fd_check(q[0],u[0]), 1e-5)

    def test_scale_and_psd(self):
        q,z,n=clouds(5, size=1)
        u=observe(q,z,n,5)
        with patch("fusion.load_model",side_effect=AssertionError):
            s,h,d=estimate(q[0],u[0])
            self.assertEqual(s,"ok")
            _,h2,d2=estimate(q[0],u[0],4*np.eye(100))
        np.testing.assert_allclose(h,h2)
        for k in "ABC":
            np.testing.assert_allclose(d2[k],4*d[k])
        np.testing.assert_allclose(d['K'],gains(d['A'],d['B'],d['C']))
        for R in (-1., np.diag([1.]*99+[-1.]), np.eye(3), np.triu(np.ones((100,100)))):
            with self.assertRaises(ValueError):
                estimate(q[0],u[0],R)

    def test_cross_and_gain(self):
        rng=np.random.default_rng(42)
        J=rng.normal(size=(4,8))
        X=rng.normal(size=(8,5))
        P=moments(J,X@X.T)
        np.testing.assert_allclose(P,(J@X)@(J@X).T)
        K=gain(P,False)
        D=np.hstack([-np.eye(2),np.eye(2)])
        np.testing.assert_allclose(K@(D@P@D.T),P[:2,:2]-P[:2,2:])
        np.testing.assert_array_equal(gain(np.ones((4,4))),0.)
        H=np.vstack([np.eye(2),3*np.eye(2)])
        np.testing.assert_allclose(gain(H@H.T,False),-.5*np.eye(2))

    def test_collinear_fallback(self):
        q,z,_=clouds(0,size=1)
        for a in (0,180):
            u=flow(q,z,a,"matched")
            s,h,d=estimate(q[0],u[0])
            self.assertEqual(s,"fallback_v0")
            np.testing.assert_allclose(h,[1,0,0],atol=1e-10)
            np.testing.assert_array_equal(d["K"],0.)
