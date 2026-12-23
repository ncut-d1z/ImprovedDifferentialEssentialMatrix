"""Correlated translation updates in the tangent plane of the Ma estimate.

Public inference functions use the observed image and flow only. Calibration uses
known directions from independent synthetic scenes. All internal angles are radians.
"""
from pathlib import Path
import sys
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "DifferentialEssentialMatrix"))
from experiments.batch import paired, dot, norm
from experiments.model import FOCAL_PX

BINS = ([3., 5., 7., 10., 14., 18.], [.4, .8], [.4, .75, .9], [8., 20., 40.], [.7])
SHAPE = tuple(len(b)+1 for b in BINS)
RIDGE = .01
MIN_COUNT = 100
METHODS = ("v0", "star", "half", "independent", "scalar", "fused")


def unit(x):
    return x / np.maximum(norm(x)[..., None], 1e-15)


def basis(v):
    ref = np.tile([0.,0.,1.], (len(v),1))
    ref[np.abs(v[:,2]) > 1-1e-12] = [1.,0.,0.]
    e = unit(np.cross(ref, v))
    return np.stack((e, np.cross(v, e)), 1)


def log_at(v, h, frame):
    xy = np.einsum("bij,bj->bi", frame, h)
    t = norm(xy)
    a = np.arctan2(t, dot(v,h))
    return xy * (a / np.maximum(t, 1e-15))[:, None]


def exp_at(v, t, frame):
    a = norm(t)
    y = np.einsum("bij,bi->bj", frame, t)
    return unit(v*np.cos(a)[:, None]+y*np.sinc(a/np.pi)[:, None])


def geometry(q, u, v):
    """Residual RMS in pixels. Every rotational flow lies in this polynomial span."""
    x,y = q[:,:,0],q[:,:,1]
    D = np.stack((x*x,x*y,x,y*y,y,np.ones_like(x)),axis=2)
    Q,R = np.linalg.qr(D, mode="reduced")
    residual = u - Q @ (Q.transpose(0,2,1) @ u)
    # Given v, fit the symmetric block. Undo the single xy,x,y columns.
    rhs = dot(np.cross(q,u),v[:,None])
    s = (np.linalg.pinv(R, rcond=1e-10) @ (-Q.transpose(0,2,1)@rhs[...,None]))[...,0]
    s[:,[1,2,4]] *= .5
    S = s[:,[[0,1,2],[1,3,4],[2,4,5]]]
    w = 2*(S@v[...,None])[...,0] - .5*np.trace(S,axis1=1,axis2=2)[:,None]*v
    align = abs(dot(unit(w),v))
    return FOCAL_PX*np.sqrt(np.mean(dot(residual,residual),axis=1)),align


def describe(pairs, q, u):
    v = pairs[:,0]
    frame = basis(v)
    delta = log_at(v, pairs[:,1], frame)
    rms = np.sqrt(np.mean(dot(u,u),axis=1))
    coherence = norm(u.mean(1))/np.maximum(rms,1e-15)
    energy,align = geometry(q,u,v)
    f = (energy, abs(v[:,2]), coherence, np.rad2deg(norm(delta)),align)
    group = np.ravel_multi_index(tuple(np.digitize(x,b) for x,b in zip(f,BINS)),SHAPE)
    return frame, delta, group


def gains(a, b, c):
    """Solve the regularized second-moment equations including the cross term."""
    d = a+b-c-c.T
    scale = np.trace(d)
    if scale < 1e-14:
        return np.zeros((2,2))
    raw = np.linalg.solve(d + np.eye(2)*RIDGE*scale/2, (a-c).T).T
    left, s, right = np.linalg.svd(raw)
    return (left*np.minimum(s,1.))@right


def fit(cells, e0, es):
    table = []
    for j in range(int(np.prod(SHAPE))):
        use = cells == j
        n = int(use.sum())
        a,b = e0[use],es[use]
        m = np.concatenate((a,b),1)
        moment = m.T @ m / max(n,1)
        A,B,C = moment[:2,:2],moment[2:,2:],moment[:2,2:]
        denom = np.trace(A+B-C-C.T)
        scalar = np.clip(np.trace(A-C)/max(denom,1e-14),-1,1)
        ks = np.stack((gains(A,B,np.zeros_like(C)),np.eye(2)*scalar,gains(A,B,C)))
        if n < MIN_COUNT:
            ks[:] = 0.
        table.append(dict(n=n,moment=moment.tolist(),gains=ks.tolist()))
    return dict(bins=BINS, minimum=MIN_COUNT, ridge=RIDGE, cells=table)


def load_model(path=ROOT/"results"/"model.json"):
    data = json.loads(Path(path).read_text())
    if data["bins"] != list(BINS) or len(data["cells"]) != np.prod(SHAPE):
        raise ValueError("Incompatible calibration grid")
    return np.array([c["gains"] for c in data["cells"]])


def predict(pairs, q, u, table):
    """Apply three gains to the identical pair. No labels or oracle parameters."""
    v = pairs[:,0]
    frame, delta, idx = describe(pairs, q, u)
    pred = [v,pairs[:,1],exp_at(v,.5*delta,frame)]
    for k in range(3):
        t = np.einsum("bij,bj->bi",table[idx,k],delta)
        pred.append(exp_at(v,t,frame))
    return np.stack(pred,1)


def estimate(q, u, table=None):
    """One calibrated perspective field, (n,3), q_z=1 and u_z=0, rates per frame.

    Returns the Ma status and fused unit translation direction or None. No
    fallback is fabricated for an ambiguous direction. N >= 9 in this batch path.
    """
    q,u = np.asarray(q,float),np.asarray(u,float)
    if (q.ndim != 2 or q.shape[1]!=3 or q.shape!=u.shape or len(q)<9
            or not np.isfinite(q).all() or not np.isfinite(u).all()
            or np.any(q[:,2]!=1) or np.any(u[:,2]!=0)):
        raise ValueError("Expected finite perspective coordinates and flow")
    pair,status,_ = paired(q[None],u[None])
    if status[0] != "ok":
        return str(status[0]),None
    result = predict(pair,q[None],u[None],load_model() if table is None else table)
    return "ok",result[0,-1]
