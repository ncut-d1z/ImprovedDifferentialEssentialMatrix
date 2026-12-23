import unittest
import numpy as np
from fusion import (basis, unit, dot, norm, log_at, exp_at, gains, fit, describe,
                    load_model, predict, estimate, paired, SHAPE, ROOT)
from study import random_batch, rng_for, observe, AXES, fixed
from experiments.model import solve
from experiments.batch import matrix


class FusionTests(unittest.TestCase):
    def test_log_exp(self):
        rng = rng_for(45)
        x,y = (unit(rng.normal(size=(100,3))) for _ in range(2))
        x[:2] = [[0,0,1],[0,0,-1]]
        b = basis(x)
        np.testing.assert_allclose(exp_at(x,log_at(x,y,b),b),y,atol=2e-12)

    def test_signed_optimum(self):
        # If e_star=3 e0, subtract half of the discrepancy in the unregularized limit.
        a = np.eye(2)
        np.testing.assert_allclose(gains(a,9*a,3*a),-.5*a/1.01,atol=1e-10)
        np.testing.assert_array_equal(gains(a,a,a),np.zeros((2,2)))

    def test_noise_free(self):
        rng = rng_for(46)
        d,w = (unit(rng.normal(size=(80,3))) for _ in range(2))
        q,u = observe(rng,d,w,5,0.)
        h,s,_ = paired(q,u)
        self.assertTrue(np.all(s=="ok"))
        np.testing.assert_allclose(predict(h,q,u,load_model())[:,-1],d,atol=2e-9)

    def test_reference_and_public_api(self):
        truth,q,u = random_batch(rng_for(47),"mixture")
        h,s,_ = paired(q,u)
        t = load_model()
        ok = s=="ok"
        pred = predict(h[ok],q[ok],u[ok],t)
        np.testing.assert_allclose(norm(pred),1,atol=1e-12)
        for i in range(32):
            ref = solve(q[i],u[i],"perspective")
            tag,result = estimate(q[i],u[i],t)
            self.assertEqual(tag,ref.status)
            if tag=="ok":
                np.testing.assert_allclose(h[i],[ref.v0,ref.star],atol=1e-8)
                np.testing.assert_allclose(result,pred[ok[:i].sum(),-1],atol=1e-8)
            else:
                self.assertIsNone(result)

    def test_rotation_elimination(self):
        rng = rng_for(48)
        d = np.tile(AXES["X"],(10,1))
        q,u = observe(rng,d,d,5,1.)
        w = rng.normal(size=(10,3))
        r = np.cross(w[:,None],q)
        change = r-q*r[:,:,2:]
        from fusion import geometry
        np.testing.assert_allclose(geometry(q,u,d)[0],geometry(q,u+change,d)[0],atol=2e-12)
        a = matrix(q,u)
        b = matrix(q,u+change)
        for x,y in zip(a,b):
            Q,_ = np.linalg.qr(x[:,3:])
            p = np.eye(len(x))-Q@Q.T
            np.testing.assert_allclose(p@x[:,:3],p@y[:,:3],atol=2e-13)

    def test_degenerate(self):
        q = np.tile([0.,0.,1.],(50,1))
        self.assertEqual(estimate(q,np.zeros_like(q)),("rank_deficient",None))
        with self.assertRaises(ValueError):
            estimate(q[:5],q[:5])
