"""Covariance checks and paired comparisons. Run after submodule checkout."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import numpy as np
from fusion import (ROOT, FOCAL_PX, paired, basis, log_at, exp_at, load_model, predict)
from propagation import jacobians, moments, update, gain
from experiments import ratios as ref
from experiments.angles import ANGLES, flow, clouds
from experiments.metrics import angle
from experiments.run import save_table
from experiments.plot import read
from test_propagation import fd_check


@lru_cache(maxsize=1)
def table():
    return load_model()


def compare(q, u, truth):
    pairs, status, _ = paired(q,u)
    ok = status=="ok"
    q, u, pairs = q[ok], u[ok], pairs[ok]
    x = pairs[:,0]
    table_est = predict(pairs,q,u,table())[:,-1]
    y, valid, K, P = update(q,u,pairs)
    # Independence control. Discard both off-diagonal blocks of the same P.
    Pi = P.copy()
    Pi[:,:2,2:] = Pi[:,2:,:2] = 0.
    F = basis(x)
    delta = log_at(x,pairs[:,1],F)
    independent = exp_at(x,(gain(Pi)@delta[...,None])[...,0],F)
    h = np.stack((x,pairs[:,1],table_est,y,independent),1)
    target = truth if truth.ndim == 1 else truth[ok,None,:]
    return h, angle(h,target), int((~valid).sum())


def case(job):
    mode, arg = job
    sweep = mode=="ratio"
    fields = ("v0","star","table","analytic","independent")
    d = ref.TRANS if sweep else ref.ROT
    estimates, errors, skipped, n = [], [], 0, 0
    for b in range(ref.BLOCKS):
        if sweep:
            q, z, noise = ref.clouds(b)
            u = ref.observe(q,z,noise,arg)
        else:
            q,z,noise = clouds(20261223,b)
            u = flow(q,z,arg,"matched")+noise
        h, err, bad = compare(q,u,d)
        estimates.append(h)
        errors.append(err)
        skipped += bad
        n += len(q)
    h, err = np.concatenate(estimates), np.concatenate(errors)
    row = {mode:arg,"attempted":n,"ok":len(h),"fallback":skipped}
    for i, method in enumerate(fields):
        row["bias_"+method] = angle(h[:,i].mean(0),d)
        row["mean_error_"+method] = err[:,i].mean()
        row["rms_"+method] = np.sqrt((err[:,i]**2).mean())
    for i, method in [(0,"v0"),(2,"table"),(4,"independent")]:
        diff = err[:,i]-err[:,3]
        radius = 1.96*diff.std(ddof=1)/np.sqrt(len(diff))
        row["gain_vs_"+method] = diff.mean()
        row["lo_vs_"+method] = diff.mean()-radius
        row["hi_vs_"+method] = diff.mean()+radius
    return row


def isotropic(r):
    # Fresh axes. A single direction bias is undefined across moving truths.
    from study import observe, directions
    rng=np.random.default_rng(np.random.SeedSequence([70291,int(10*r)]))
    rows, skipped = [], 0
    for _ in range(40):
        truth=directions(rng,500,False)
        axis=directions(rng,500,False)
        q,u=observe(rng,truth,axis,r,1.)
        _, err, bad=compare(q,u,truth)
        rows.append(err)
        skipped+=bad
    err=np.concatenate(rows)
    row=dict(ratio=r,attempted=20000,ok=len(err),fallback=skipped)
    for i,k in enumerate(("v0","star","table","analytic","independent")):
        row["mean_error_"+k]=err[:,i].mean()
        row["rms_"+k]=np.sqrt((err[:,i]**2).mean())
    diff=err[:,0]-err[:,3]
    radius=1.96*diff.std(ddof=1)/np.sqrt(len(diff))
    row.update(gain_vs_v0=diff.mean(),lo_vs_v0=diff.mean()-radius,hi_vs_v0=diff.mean()+radius)
    return row


def validation(job):
    # Fixed clean scene. Independent draws of noise, not used to fit gains.
    ratio, correlated = job
    q,z,_=ref.clouds(123,seed=52281,size=1)
    u=ref.observe(q,z,0,ratio)
    p,s,_=paired(q,u)
    assert s[0]=="ok"
    J, mask=jacobians(q,u,p)
    assert mask[0]
    x=p[:,0]
    F=basis(x)
    n=2*q.shape[1]
    R=np.eye(n)
    if correlated:
        # Distinct x/y variances, within-feature and between-feature coupling.
        R=.9*np.kron(np.eye(n//2),[[1.,.35],[.35,1.8]])+.1*np.ones((n,n))
    root=np.linalg.cholesky(R)
    rng=np.random.default_rng(81425)
    samples=rng.normal(size=(20000,n))@root.T
    results=[]
    for sigma in (.001,.01,.1,1.):
        pred=moments(J,sigma**2*R)[0]
        errors=[]
        for chunk in np.split(samples,40):
            noisy=u.repeat(len(chunk),axis=0)
            noisy[:,:,:2]+=chunk.reshape(len(chunk),-1,2)*(sigma/FOCAL_PX)
            h,status,_=paired(q.repeat(len(chunk),axis=0),noisy)
            h=h[status=="ok"]
            e=np.hstack([log_at(x.repeat(len(h),0),h[:,i],F.repeat(len(h),0))
                         for i in range(2)])
            errors.append(e)
        E=np.concatenate(errors)
        cov=np.cov(E,rowvar=False)
        row=dict(ratio=ratio,correlated=int(correlated),sigma_px=sigma,
                 attempted=len(samples),ok=len(E))
        for key, sl in dict(joint=np.s_[:,:], A=np.s_[:2,:2], B=np.s_[2:,2:],
                            C=np.s_[:2,2:]).items():
            row["rel_"+key]=np.linalg.norm((pred-cov)[sl])/np.linalg.norm(cov[sl])
        for i in range(4):
            row[f"mean_{i}"]=E[:,i].mean()
            for j in range(i,4):
                row[f"pred_{i}{j}"]=pred[i,j]
                row[f"emp_{i}{j}"]=cov[i,j]
        results.append(row)
    return results


def check_baselines(rows, mode):
    path=ROOT/"DifferentialEssentialMatrix"/"results"
    if mode=="ratio":
        data=read(path/"ratios","pooled")
    else:
        data=[r for r in read(path/"angles","summary")
              if r["profile"]=="matched" and float(r["sigma_px"])==1]
        rows=rows[1:]  # zero-angle extension
    for actual, refrow in zip(rows,data,strict=True):
        assert actual[mode]==float(refrow[mode if mode=="ratio" else "angle_deg"])
        assert actual["ok"]==int(refrow["ok"])
        for f in ("mean_error_v0","mean_error_star","bias_v0","bias_star"):
            np.testing.assert_allclose(actual[f],float(refrow[f]),atol=1e-8,rtol=1e-8)


def run(out,workers):
    out.mkdir(exist_ok=True,parents=True)
    q,z,n=ref.clouds(3,size=1)
    checks=[]
    for a in (15,65,90,135,160):
        for sigma in (0.,.2,1.):
            u=flow(q,z,a,"matched")+sigma*n
            checks.append(dict(angle=a,sigma_px=sigma,step_px=1e-4,
                               rel_J=fd_check(q[0],u[0])))
    save_table(out/"derivatives.csv",checks)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        save_table(out/"isotropic.csv",list(pool.map(isotropic,[1.,2.5,5.])))
        cov = pool.map(validation,[(1,False),(5,False),(5,True)])
        save_table(out/"validation.csv",[r for group in cov for r in group])
        print("validation done",flush=True)
        for mode, grid in (("ratio",ref.RATIOS),("angle",(0,)+ANGLES)):
            rows=list(pool.map(case,[(mode,a) for a in grid]))
            check_baselines(rows,mode)
            save_table(out/(mode+".csv"),rows)
            print(mode, sum(r["ok"] for r in rows), "valid pairs",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"results"/"propagation")
    p.add_argument("--workers",type=int,default=4)
    run(**vars(p.parse_args()))
