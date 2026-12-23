"""Audit serialized model, re-evaluate the angular grid and record component errors."""
import json
from collections import Counter
import csv
import numpy as np
from fusion import ROOT, METHODS, gains, load_model, describe, log_at, paired, predict, MIN_COUNT
from study import AXES, observe, ANGLES, LEVELS, rng_for, save_table, angle


def audit():
    out = ROOT/"results"
    model = json.loads((out/"model.json").read_text())
    table = load_model()
    assert sum(c["n"] for c in model["cells"]) == model["calibration_counts"]["ok"]
    active = 0
    for cell, ks in zip(model["cells"], table):
        m = np.array(cell["moment"])
        assert np.linalg.eigvalsh(m).min() >= -1e-10
        if cell["n"]<MIN_COUNT:
            assert not ks.any()
        else:
            active+=1
            np.testing.assert_allclose(ks[-1],gains(m[:2,:2],m[2:,2:],m[:2,2:]),atol=1e-10)
    with (out/"grid.csv").open() as f:
        grid=list(csv.DictReader(f))
    assert len(grid)==740
    rng=rng_for(4)
    exports=[]
    for row in grid:
        a,sigma,n=int(row["deg"]),float(row["sigma_px"]),int(row["attempted"])
        w = np.tile([np.cos(np.deg2rad(a)),np.sin(np.deg2rad(a)),0.],(n,1))
        d = np.tile(AXES["X"],(n,1))
        q,u = observe(rng,d,w,5,sigma)
        pairs,s,_=paired(q,u)
        assert np.all(s=="ok")
        h=predict(pairs,q,u,table)
        err=angle(h,d[:,None])
        avg=h.mean(axis=0)
        bias=angle(avg,AXES["X"])
        sens=angle(h,avg).std(axis=0,ddof=1)
        frame,delta,idx=describe(pairs,q,u)
        e0=-log_at(pairs[:,0],d,frame)
        es=e0+delta
        gain=table[idx,2].mean(0)
        cross=np.cov(np.hstack((e0,es)).T)[:2,2:]*(180/np.pi)**2
        item=dict(angle_deg=a,sigma_px=sigma,n=n)
        for j,k in enumerate(METHODS):
            np.testing.assert_allclose(err[:,j].mean(),float(row[k]),rtol=1e-7,atol=1e-7)
            item["bias_"+k], item["sens_"+k]=bias[j],sens[j]
        for j in range(2):
            for k in range(2):
                item[f"cov{j+1}{k+1}_deg2"]=cross[j,k]
                item[f"avg_K{j+1}{k+1}"]=gain[j,k]
        item["rho1"],item["rho2"]=float(row["corr_1"]),float(row["corr_2"])
        item["mean_v0"],item["mean_fused"]=err[:,0].mean(),err[:,-1].mean()
        exports.append(item)
    save_table(out/"diagnostics.csv",exports)
    print("verified",len(grid),"cells and",len(table),"gains, active",active)
    small = [e for e in exports if e["angle_deg"] and e["sigma_px"]>0]
    for k in ("bias","sens","mean"):
        print(k,sum(e[k+"_fused"]<e[k+"_v0"] for e in small))
    print("loss cells",[(e["angle_deg"],e["sigma_px"]) for e in small if e["mean_fused"]>=e["mean_v0"]])
    for e in exports:
        if e["sigma_px"]==1 and e["angle_deg"] in (0,5,45,90,135,180):
            print(e["angle_deg"],*[round(float(e[k]),5) for k in
                "mean_v0 mean_fused rho1 rho2 cov11_deg2 cov12_deg2 cov21_deg2 cov22_deg2 avg_K11 avg_K12 avg_K21 avg_K22".split()])


if __name__=="__main__":
    audit()
