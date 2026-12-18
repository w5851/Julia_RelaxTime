"""Validate every requested grid position, including explicit failures, before rendering."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
base=ROOT/"data/outputs/results/relaxtime/meson_density/bqs1218"
xs=[0,1,2,2.5,3,4]
channels=["pi_plus","pi_minus","K_plus","K_minus"]


def read_path(i):
    node="w" if (i if i<=101 else i-101)%2 else "n"
    folder=base/node/"survey"
    t,b=(np.full(181,18+2*i),np.arange(0,901,5)) if i<=101 else (
        np.arange(20,221),xs[i-102]*np.arange(20,221))
    expected=pd.MultiIndex.from_arrays([t,b], names=["T","B"])
    fail=folder/f"fail{i}.txt"
    missing=[]
    if fail.exists():
        for line in fail.read_text().splitlines():
            a,c,_=line.strip('(').split(',',2)
            missing.append((float(a),float(c)))
    assert len(missing)==len(set(missing)) and all(k in expected for k in missing)
    table=folder/f"path{i}.csv"
    if not table.exists():
        assert len(missing)==len(expected)
        return expected.to_frame(index=False).assign(status="background_failed")
    raw=pd.read_csv(table)
    assert not raw.duplicated(["T","B","ch"]).any()
    assert set(raw.ch)==set(channels)
    g=raw.groupby(["T","B"])
    assert (g.size()==4).all() and g.ngroups+len(missing)==len(expected)
    assert set(expected)-set(g.groups)==set(missing)
    d=g[["Q","S","residual"]].first()
    for col in ["density","nroots","pole","warnings","threshold","shift"]:
        d=d.join(raw.pivot(index=["T","B"],columns="ch",values=col).add_prefix(col+"_"))
    ok=g.passed.all() & g.density.min().gt(0) & g.density.count().eq(4)
    d["status"]="valid"
    d.loc[~ok,"status"]="invalid_density"
    for pos,items in raw[~raw.passed].groupby(["T","B"]):
        d.loc[pos,"status"]=" | ".join(sorted(set(items.reason)))
    d["Rp"]=(d.density_K_plus/d.density_pi_plus).where(ok)
    d["Rm"]=(d.density_K_minus/d.density_pi_minus).where(ok)
    d=d.reindex(expected)
    d["status"]=d.status.fillna("background_failed")
    return d.reset_index()


def check_rays():
    fine=pd.read_csv(base/"rays.csv")
    checks=[]
    for machine in "wn":
        raw=pd.concat([pd.read_csv(base/machine/f"dense/path{i}.csv") for i in range(1,5)])
        assert raw.passed.all() and len(raw)==400
        d=raw.pivot(index="T",columns="ch",values="density")
        d["Rp"]=d.K_plus/d.pi_plus
        d["Rm"]=d.K_minus/d.pi_minus
        checks.append(d)
    u,v=checks
    ref=fine[fine.x==2.5].set_index("T")
    report={}
    for key in ["Rp","Rm"]:
        report[key]={}
        for a,b in [(140,153),(186,196)]:
            idx=u.loc[a:b].index
            ii=idx.intersection(ref.index)
            report[key][str(a)]={
                "lower_window_max_relative_change":float(abs(u.loc[idx,key]/v.loc[idx,key]-1).max()),
                "resolution_and_window_max_relative_change":float(abs(u.loc[ii,key]/ref.loc[ii,key]-1).max()),
                "max_T":float(u.loc[idx,key].idxmax()), "min_T":float(u.loc[idx,key].idxmin())}
    (base/"check.json").write_text(json.dumps(report,indent=2))
    print(report)


def check_probe():
    """Compare independently seeded higher-order quadrature with stored rays."""
    p=pd.concat(pd.read_csv(base/f"w/mottprobe/path{i}.csv") for i in range(1,14))
    assert len(p)==684 and p.passed.all()
    assert (p.density-p.bound-p.scattering-p.pair).abs().max()<1e-14
    rays=pd.read_csv(base/"rays.csv")
    d=p.pivot(index=["T","B"],columns="ch",values="density").reset_index().merge(
        rays,on=["T","B"],validate="one_to_one")
    assert len(d)==171
    for sign,key in zip(("plus","minus"),("Rp","Rm")):
        d[key+"_check"]=d["K_"+sign]/d["pi_"+sign]
        diff=(d[key+"_check"]/d[key]-1).abs()
        assert diff.notna().all() and diff.max()<4e-5
    table=[]
    for x,a,b in [(0,206,210),(1,203,208),(1,205,207),(2,194,200),(2.5,181,185),
                  (2.5,189,194),(3,183,188),(4,161,168),(4,170,174)]:
        u,v=[d[(d.x==x)&(d["T"]==t)].iloc[0] for t in (a,b)]
        columns=["K_plus","pi_plus","Rp_check","K_minus","pi_minus","Rm_check"]
        table.append(dict(x=x,T1=a,T2=b,**{k:100*(v[k]/u[k]-1) for k in columns}))
    pd.DataFrame(table).to_csv(base/"mott_changes_pct.csv",index=False)
    for i,t in [(4,150),(9,180),(10,200)]:
        for ch in ["pi_plus","K_plus","K_minus"]:
            a,b=[pd.read_csv(base/f"w/{k}/phase_{j}_{ch}.csv").delta/np.pi
                 for k,j in [("p2",i),("mottprobe",t)]]
            assert len(a)==1501 and len(b)==1801
            assert abs(a-b.iloc[:len(a)]).max()<1.2e-4


def main():
    for n in "wn":
        assert (base/n/"survey.log").read_text().strip().endswith("DONE")
    for name,ids in [("plane",range(1,102)),("rays",range(102,108))]:
        d=pd.concat([read_path(i) for i in ids],ignore_index=True)
        assert not d.duplicated(["T","B"]).any()
        d["x"]=d.B/d["T"]
        d.to_csv(base/(name+".csv"),index=False)
        print(name,d.status.value_counts(),d.residual.max())
        clean=d[d.status=="valid"]
        z=clean[clean.B==0]
        print("zero",len(z),abs(z.Rp/z.Rm-1).max())
        print(clean[["Rp","Rm"]].describe())
    plane,rays=[pd.read_csv(base/(k+".csv")) for k in ["plane","rays"]]
    match=plane.merge(rays,on=["T","B"])
    for c in ["Rp","Rm"]:
        e=abs(match[c+"_x"]/match[c+"_y"]-1)
        print(c,e.count(),e.max(),match.loc[e.idxmax(),["T","B"]])
    print(rays.groupby("x").Rp.agg(["count","min","max"]))
    check_rays()
    check_probe()
    paths=[p for p in base.glob("*/*.tgz") if p.name in ("pilot.tgz","final.tgz","dense.tgz","mottprobe.tgz")]+[base/(k+".csv") for k in ("plane","rays","mott_changes_pct")]+[base/"w/hrg.csv"]
    paths+=list(Path(__file__).parent.glob("bqs_*.*"))
    hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (base/"hashes.json").write_text(json.dumps(hashes,indent=2))


if __name__=="__main__":
    main()
