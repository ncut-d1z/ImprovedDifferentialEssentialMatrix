"""First-order fusion from perspective flow covariance, with no simulation table.

Coordinates q and u are normalized. Jacobians differentiate with respect to the
2N pixel rates ordered (du1, dv1, ..., duN, dvN) in a fixed tangent frame.
Low-level batched functions require successful, sign-resolved Ma estimates.
"""
import numpy as np
from fusion import basis, dot, norm, log_at, exp_at, paired, FOCAL_PX, RIDGE
from experiments.batch import matrix


def transpose(x):
    return x.swapaxes(-1,-2)


def jacobians(q, u, pairs, focal_px=FOCAL_PX):
    """Return (batch, 4, 2*N) and a mask for differentiable branches.

    The point locations and chart are held fixed. Includes the residual term in
    the SVD differential even when the smallest singular value is nonzero.
    """
    if not np.isfinite(focal_px) or focal_px <= 0:
        raise ValueError("A positive focal length in pixels is required")
    x, h = pairs[:,0], pairs[:,1]
    frame = basis(x)
    H = matrix(q,u)
    _, s, Vt = np.linalg.svd(H,full_matrices=False)
    e = Vt[:,-1].copy()
    e *= np.copysign(1., dot(e[:,:3],x))[:,None]
    c = norm(e[:,:3])
    gaps = s[:,:-1]**2 - s[:, -1:]**2
    valid = (c > 1e-10) & (gaps[:,-1] > 1e-13*s[:,0]**2)
    c = np.maximum(c,1e-14)
    a = e/c[:,None]
    # dH is nonzero in three columns of a single row.
    D = np.zeros((len(q),q.shape[1],2,3))
    D[:,:,0,1], D[:,:,0,2] = 1., -q[:,:,1]
    D[:,:,1,0], D[:,:,1,2] = -1., q[:,:,0]
    D = D.reshape(len(q),-1,3)
    rhs = H.repeat(2,axis=1)*dot(D,e[:,None,:3])[...,None]
    rhs[:,:,:3] += D*dot(H,e[:,None]).repeat(2,axis=1)[...,None]
    V = Vt[:,:-1]
    inverse = (transpose(V)/np.maximum(gaps[:,None],1e-30))@V
    de = -rhs@inverse
    da = (de - a[:,None]*dot(de[:,:,:3],x[:,None])[...,None])/c[:,None,None]
    dx = da[:,:,:3]
    indices = [[3,4,5],[4,6,7],[5,7,8]]
    S, dS = a[:,indices], da[:,:,indices]
    L, U = np.linalg.eigh(S)  # ascending raw spectrum
    # Orient both extreme eigenvectors to the nearest branch of Eq. (66).
    U *= np.copysign(1., x[:,None]@U)
    lo, mid, hi = L.T
    low, high = np.minimum(lo,0), np.maximum(hi,0)
    top, bot = (2*high+mid-low)/3, (2*low+mid-high)/3
    scale = top-bot
    margin = 1e-9 * np.maximum(scale,1e-12)
    valid &= ((scale>1e-12) & (top>margin) & (-bot>margin) &
              (mid-lo>margin) & (hi-mid>margin) &
              (abs(hi)>margin) & (abs(lo)>margin) &
              (np.min(abs(x[:,None]@U[:,:,[0,2]]),axis=(1,2))>1e-9))
    # Never evaluate a division at a singularity. Masked rows get zero gain.
    scale = np.maximum(scale,1e-14)
    top, bot = np.maximum(top,1e-16), np.minimum(bot,-1e-16)
    M = transpose(U)[:,None] @ dS @ U[:,None]
    dl, dm, dh = np.diagonal(M,axis1=-2,axis2=-1).transpose(2,0,1)
    dl = dl*(lo[:,None]<0)
    dh = dh*(hi[:,None]>0)
    dt, db = (2*dh+dm-dl)/3, (2*dl+dm-dh)/3
    rel_scale = (dt-db)/scale[:,None]

    def term(i, coeff2, derivative):
        direction = U[:,:,i]
        du = np.zeros_like(dx)
        for j in range(3):
            if j != i:
                gap = L[:,i]-L[:,j]
                f = M[:,:,j,i]/np.where(abs(gap)>1e-16,gap,1.)[:,None]
                du += f[...,None]*U[:,None,:,j]
        coeff = np.sqrt(coeff2/scale)
        dc = .5*coeff[:,None]*(derivative/coeff2[:,None]-rel_scale)
        return coeff[:,None]*direction, coeff[:,None,None]*du+dc[...,None]*direction[:,None]
    p, dp = term(2,-bot,-db)
    m, dm = term(0,top,dt)
    valid &= norm(p+m-h)<1e-7
    # Differential of Log_x(h) with x held at this field's nominal v0.
    z = (frame@h[...,None])[...,0]
    sn, cs = norm(z), dot(x,h)
    theta = np.arctan2(sn,cs)
    safe = np.maximum(sn,1e-6)
    f = np.where(sn<1e-5,1+sn**2/6,theta/safe)
    fp = np.where(sn<1e-5,-1/3,(theta*cs-sn)/safe**3)
    log_diff = f[:,None,None]*frame + fp[:,None,None]*z[:,:,None]*x[:,None]
    J = np.concatenate((frame@transpose(dx), log_diff@transpose(dp+dm)),axis=1)/focal_px
    valid &= np.isfinite(J).all(axis=(1,2))
    J[~valid] = 0.
    return J, valid


def moments(J, covariance_px=1.):
    """Full 4x4 local covariance. Input is a scalar variance or a dense PSD R."""
    R = np.asarray(covariance_px,float)
    if not np.isfinite(R).all():
        raise ValueError("Nonfinite covariance")
    if R.ndim == 0:
        if R < 0:
            raise ValueError("Negative variance")
        return (J@transpose(J))*R
    if R.shape != (J.shape[-1],)*2:
        raise ValueError("Expected 2N by 2N pixel-rate covariance")
    tol = 1e-12*max(np.max(abs(R)),1e-30)
    if np.max(abs(R-R.T)) > tol or np.linalg.eigvalsh(R)[0] < -tol:
        raise ValueError("Covariance must be symmetric positive semidefinite")
    return J@((R+R.T)/2)@transpose(J)


def gain(P, guarded=True):
    """Apply the table method's ridge and singular-value cap, or exact pinv."""
    A, B, C = P[...,:2,:2], P[...,2:,2:], P[...,:2,2:]
    G = A+B-C-transpose(C)
    G = .5*(G+transpose(G))
    if not guarded:
        return (A-C)@np.linalg.pinv(G,hermitian=True)
    trace = np.trace(G,axis1=-2,axis2=-1)
    ridged = G+(RIDGE/2)*trace[...,None,None]*np.eye(2)
    raw = (A-C)@np.linalg.pinv(ridged,hermitian=True)
    left, s, right = np.linalg.svd(raw)
    return (left*np.minimum(s,1.)[...,None,:])@right


def update(q, u, pairs, covariance_px=1., focal_px=FOCAL_PX):
    """Apply one update on successful pairs. Singular cases keep v0."""
    J, valid = jacobians(q,u,pairs,focal_px)
    P = moments(J,covariance_px)
    K = gain(P)
    x = pairs[:,0]
    frame = basis(x)
    delta = log_at(x,pairs[:,1],frame)
    y = exp_at(x,(K@delta[...,None])[...,0],frame)
    y[~valid] = x[~valid]
    return y, valid, K, P


def estimate(q, u, covariance_px=1., focal_px=FOCAL_PX):
    """Single-field inference. No scene depth, ground truth or learned weights.

    Return status, direction, diagnostics. A failed Ma pair has no direction.
    The input variance is in (pixels/frame)^2. A scalar assumes iid noise.
    """
    q, u = np.asarray(q,float), np.asarray(u,float)
    if (q.ndim != 2 or q.shape[1]!=3 or q.shape!=u.shape or len(q)<9
            or not np.isfinite(q).all() or not np.isfinite(u).all()
            or np.any(q[:,2]!=1) or np.any(u[:,2]!=0)):
        raise ValueError("Expected finite perspective coordinates and flow")
    pair, status, _ = paired(q[None],u[None])
    if status[0] != "ok":
        return str(status[0]), None, None
    h, valid, K, P = update(q[None],u[None],pair,covariance_px,focal_px)
    return ("ok" if valid[0] else "fallback_v0"), h[0], dict(
        A=P[0,:2,:2], B=P[0,2:,2:], C=P[0,:2,2:], K=K[0])
