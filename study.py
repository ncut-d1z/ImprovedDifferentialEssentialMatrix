"""Calibration and evaluation on disjoint random draws. See README for the designs."""
import argparse
from collections import Counter
from pathlib import Path
import json
import numpy as np
from fusion import (ROOT, unit, dot, norm, log_at, describe, fit, paired, predict,
                    load_model, METHODS, FOCAL_PX)
from experiments.angles import ANGLES
from experiments.run import LEVELS, save_table
from experiments.metrics import angle
from experiments.model import HALF, NEAR, FAR, CENTER, RATE, N_POINTS, AXES

SEED = 49711
N_CAL = 600000
BATCH = 1000


def rng_for(stage):
    return np.random.default_rng(np.random.SeedSequence([SEED, stage]))


def directions(rng, n, lateral):
    a = rng.normal(size=(n,3))
    if lateral:
        a[rng.random(n)<.5, 2] = 0.
    return unit(a)


def observe(rng, d, w, ratio, sigma):
    n = len(d)
    q = np.ones((n,N_POINTS,3))
    q[:,:,:2] = rng.uniform(-HALF,HALF,size=(n,N_POINTS,2))
    z = rng.uniform(NEAR,FAR,size=(n,N_POINTS,1))
    v = d*(RATE*CENTER*np.broadcast_to(ratio,(n,)))[:,None]
    t = np.cross(RATE*w[:,None],q)+v[:,None]/z
    u = t-q*t[:,:,2:]
    u[:,:,:2] += rng.normal(size=(n,N_POINTS,2))*(np.broadcast_to(sigma,(n,))/FOCAL_PX)[:,None,None]
    return q,u


def random_batch(rng, mode):
    d = directions(rng,BATCH,mode in ("mixture","calibration"))
    w = directions(rng,BATCH,mode in ("mixture","calibration"))
    r = (rng.choice([1.,5.],size=BATCH) if mode=="mixture"
         else np.exp(rng.uniform(np.log(.8),np.log(6.),size=BATCH)) if mode=="calibration"
         else np.full(BATCH,float(mode)))
    sigma = rng.choice(LEVELS[1:],size=BATCH)
    return d,*observe(rng,d,w,r,sigma)


def calibrate(out):
    rng = rng_for(1)
    groups,e0,es = [],[],[]
    status = Counter()
    for _ in range(N_CAL//BATCH):
        truth,q,u = random_batch(rng,"calibration")
        pairs,s,_ = paired(q,u)
        status.update(s.tolist())
        ok = s == "ok"
        basis,delta,idx = describe(pairs[ok],q[ok],u[ok])
        a = -log_at(pairs[ok,0],truth[ok],basis)
        e0.append(a)
        es.append(a+delta)
        groups.append(idx)
    model = fit(*[np.concatenate(x) for x in (groups,e0,es)])
    model.update(seed=SEED, calibration_counts=dict(status))
    (out/"model.json").write_text(json.dumps(model,indent=2)+"\n")
    print("calibration",status,flush=True)


def evaluate(truth,q,u,table):
    pairs,s,_ = paired(q,u)
    ok = s == "ok"
    h = predict(pairs[ok],q[ok],u[ok],table)
    err = angle(h,truth[ok,None])
    frame,delta,idx = describe(pairs[ok],q[ok],u[ok])
    e0 = -log_at(pairs[ok,0],truth[ok],frame)
    return err,e0,e0+delta,Counter(s.tolist())


def combine(results):
    return (*[np.concatenate([x[i] for x in results]) for i in range(3)],
            sum((x[3] for x in results), Counter()))


def summary(data,case,deg="",px=""):
    err,e0,es,status = data
    gap = err[:,0]-err[:,-1]
    se = gap.std(ddof=1)/np.sqrt(len(gap))
    row = dict(case=case,deg=deg,sigma_px=px,attempted=sum(status.values()),ok=len(err),
               failed=json.dumps({k:v for k,v in status.items() if k!="ok"},sort_keys=True))
    for j,key in enumerate(METHODS):
        row[key] = err[:,j].mean()
        row["rms_"+key] = np.sqrt(np.mean(err[:,j]**2))
    row.update(reduction=gap.mean(),lo=gap.mean()-1.96*se,hi=gap.mean()+1.96*se,
               win=np.mean(gap>1e-10),same=np.mean(abs(gap)<=1e-10),
               corr_angle=np.corrcoef(err[:,:2].T)[0,1],
               corr_1=np.corrcoef(e0[:,0],es[:,0])[0,1],
               corr_2=np.corrcoef(e0[:,1],es[:,1])[0,1])
    for j,name in enumerate(("half","independent","scalar"),start=2):
        change = err[:,j]-err[:,-1]
        delta = 1.96*change.std(ddof=1)/np.sqrt(len(change))
        row["vs_"+name] = change.mean()
        row["lo_"+name],row["hi_"+name] = change.mean()-delta,change.mean()+delta
    return row


def fixed(rng,table,d,w,r,sigma,n):
    t = np.tile(d,(n,1))
    q,u = observe(rng,t,np.tile(w,(n,1)),r,sigma)
    return evaluate(t,q,u,table)


def run(out):
    out.mkdir(exist_ok=True,parents=True)
    calibrate(out)
    table = load_model(out/"model.json")
    totals,grid = [],[]
    rng = rng_for(2)
    for mode in ("mixture","1","5","2.5","1.65","3.75","0.8","6"):
        trials = [evaluate(*random_batch(rng,mode),table) for _ in range(40)]
        totals.append(summary(combine(trials),mode))
        print(mode,totals[-1]["reduction"],flush=True)
    rng = rng_for(3)
    for sign in (1,-1):
        r = [fixed(rng,table,AXES["Y"],sign*AXES["X"],1,.9,BATCH) for _ in range(10)]
        totals.append(summary(combine(r),"YX+" if sign==1 else "YX-"))
    rng = rng_for(4)
    for name,degs in (("figure8",[0]),("sweep",ANGLES)):
        scenes = []
        for a in degs:
            w = np.array([np.cos(np.deg2rad(a)),np.sin(np.deg2rad(a)),0.])
            for sigma in LEVELS[1:]:
                # Every cell has its own new trials. No reuse of calibration draws.
                z = fixed(rng,table,AXES["X"],w,5.,sigma,1000 if a==0 else 400)
                grid.append(summary(z,name,a,sigma))
                scenes.append(z)
        totals.append(summary(combine(scenes),name))
    save_table(out/"tests.csv",totals)
    save_table(out/"grid.csv",grid)
    by_angle = []
    for a in (0,*ANGLES):
        rows = [r for r in grid if r["deg"]==a]
        assert len(rows) == 20 and min(r["ok"] for r in rows)>0
        by_angle.append(dict(deg=a,**{k:np.average([r[k] for r in rows],weights=[r["ok"] for r in rows])
                                     for k in (*METHODS,"reduction")}))
    save_table(out/"angle.csv",by_angle)
    info = dict(seed=SEED,grid_cells=len(grid),sweep_cells_improved=int(sum(
        r["reduction"]>0 for r in grid if r["case"]=="sweep")),
        attempts=sum(r["attempted"] for r in totals),valid=sum(r["ok"] for r in totals))
    (out/"run.json").write_text(json.dumps(info,indent=2)+"\n")
    print(info)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=ROOT/"results")
    run(p.parse_args().out)
