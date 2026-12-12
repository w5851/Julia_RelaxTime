"""Compare complete, matched transport points. No third-party dependencies.

python benchmark/relaxtime/compare_transport_panel.py WORK --out NEW_DIR
Nonzero exit means the final implementation has not passed the full gate.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median

OBS = ("tau_u","tau_d","tau_s","tau_ubar","tau_dbar","tau_sbar",
       "eta_over_s","zeta_over_s","sigma_over_T")
STOCK_COMMIT = "2abec0197a06441f16b1c7da1f2c9abcf1993af1"
PHASES = {"stock":("stock",), "phase1":("phase1","phase1_remaining"),
          "phase2":("phase2","phase2_remaining"), "phase3":("candidate_c",),
          "phase4":("final",)}

def read(file):
    return json.loads(file.read_text(encoding="utf-8-sig"))

def load(base, names, *, steady=False):
    rows = {}
    for name in names:
        path = base/name
        if not (path/"run.json").exists():
            continue
        meta = read(path/"run.json")
        if list(path.glob("*_failed.json")):
            raise ValueError(f"failed invocations in selected run {path}")
        declared={k:(T,mu,xi,branch) for k,T,mu,xi,branch,_ in meta["points"]}
        for f in path.glob("*_steady.json"):
            p = read(f)
            key = p["id"]
            if f.name != key+"_steady.json":
                raise ValueError(f"ambiguous point {f}")
            if (meta["threads"],meta["blas"]) != (1,1):
                raise ValueError(f"nonserial run {f}")
            if steady and p["compile_seconds"] != 0:
                continue  # require a new measurement; never subtract JIT time
            if key in rows:
                raise ValueError(f"duplicate steady timing {f}")
            if declared.get(key)!=tuple(p[k] for k in ("T_MeV","muB_MeV","xi","branch")):
                raise ValueError(f"point differs from run manifest {f}")
            if not (math.isfinite(p["total_seconds"]) and p["total_seconds"]>0 and
                    p["allocated_bytes"]>=0 and len(p["masses"])==3 and
                    all(math.isfinite(v) and v>0 for v in p["masses"])):
                raise ValueError(f"invalid timing or equilibrium masses {f}")
            if not (0 <= p["residual"] <= 1e-9 and p["bulk_branch_locked"]):
                raise ValueError(f"bad equilibrium or derivatives {f}")
            if "derivative_residual" in p and not 0 <= p["derivative_residual"] <= 1e-9:
                raise ValueError(f"bad base residual for implicit derivatives {f}")
            if set(p["observables"])!=set(OBS) or not all(
                math.isfinite(v) and v>0 for v in p["observables"].values()):
                raise ValueError(f"invalid endpoints {f}")
            if len(p["rates"])!=17 or not all(math.isfinite(v) and v>=0 for v in p["rates"].values()):
                raise ValueError(f"invalid channel rates {f}")
            if [r["channel"] for r in p["channels"]] != list(p["rates"]):
                raise ValueError(f"channel order differs {f}")
            cfg=read(path/(p["profile"]+".json"))
            if steady and (not m_identity(meta) or "derivative_residual" not in p):
                raise ValueError(f"missing final timing or derivative provenance {f}")
            if steady and any(r["rate"]!=p["rates"][r["channel"]] or not (
                0 <= r["estimated_error"] <= cfg["sampling"]["atol"]+cfg["sampling"]["rtol"]*r["rate"]
            ) for r in p["channels"]):
                raise ValueError(f"channel failed its own integration budget {f}")
            signature=tuple(p[k] for k in ("T_MeV","muB_MeV","xi","branch")) + (
                cfg["a_coupling"],cfg["a_polarization"],cfg["b0_direction"],
                cfg["sampling"].get("relative_velocity","cm"))
            rows[key]=p,meta,signature
    return rows

def m_identity(meta):
    return all(meta.get(k) for k in ("hostname","julia","cpu","head","source_hash","benchmark_sha256"))

def run_identity(base, names):
    out={}
    for name in dict.fromkeys(names):
        d=base/name
        if not (d/"run.json").exists():
            continue
        m=read(d/"run.json")
        hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(d.glob("*_steady.json"))}
        profiles={read(p)["profile"] for p in d.glob("*_steady.json")}
        out[name]={k:m[k] for k in ("label","head","hostname","cpu","julia","threads","blas",
                   "source_hash","benchmark_sha256") if k in m}
        out[name].update(run_json_sha256=hashlib.sha256((d/"run.json").read_bytes()).hexdigest(),
            profile_sha256={s:read(d/(s+".json"))["source_sha256"] for s in sorted(profiles)},
            steady_json_sha256=hashes)
    return out

def dump_table(path, rows):
    if rows:
        with path.open("w",encoding="utf-8",newline="") as out:
            w=csv.DictWriter(out,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--final", default="final", help="release candidate run directory")
    parser.add_argument("--control", nargs="+", default=["paired_stock1"],
                        help="stock run directories; each point needs exactly one JIT-free row")
    args=parser.parse_args()
    data={k:load(args.base,(args.final,) if k=="phase4" else n,steady=k=="phase4") for k,n in PHASES.items()}
    paired=load(args.base,args.control,steady=True)
    if len({m["source_hash"] for _,m,_ in paired.values()})>1:
        raise ValueError("paired controls have different source trees")
    event=load(args.base,("reference_v2",))
    lab=load(args.base,("oracle",))
    fine=load(args.base,("oracle_dense1",))
    panel=read(args.base/"stock"/"run.json")["points"]
    coords={k:(T,mu,xi,branch) for k,T,mu,xi,branch,_ in panel}
    ids=list(coords)
    if len(panel)!=len(ids) or len(ids)!=12: raise ValueError("expected twelve distinct acceptance points")
    summary={}; timings=[]; errors=[]; references=[]; channel_comparisons=[]
    for name,points in data.items():
        worst={}; speeds=[]; ranked={}; complete=True
        controls=paired if name=="phase4" else data["stock"]
        for key in ids:
            if key not in points or key not in controls:
                complete=False; continue
            p,m,sig=points[key]; b,bm,bs=controls[key]
            if sig[:4]!=coords[key] or (m.get("hostname"),m["cpu"],m["julia"],sig)!=(bm.get("hostname"),bm["cpu"],bm["julia"],bs):
                raise ValueError(f"unpaired timing: {name} {key}")
            # The measured candidate originally shared the stock base commit
            # in a dirty checkout. Its HEAD can legitimately advance later.
            if name=="phase4" and (bm["head"]!=STOCK_COMMIT or m["label"]!="final" or bm["label"]!="stock"):
                raise ValueError(f"wrong release/control pair: {key}")
            if name=="phase4":
                expected=("ward_moller_sphere_invariant_v1","ward_moller_sphere_v1") if key.startswith("ward_") else (
                    "invariant_mass_v1","thermal_weighted_v1")
                if (p["profile"],b["profile"])!=expected or m["source_hash"]==bm["source_hash"]:
                    raise ValueError(f"wrong candidate algorithm or stock version: {key}")
            for ref in (lab,fine,event):
                if key in ref and (ref[key][2]!=sig or any(abs(x-y)>1e-6 for x,y in zip(p["masses"],ref[key][0]["masses"]))):
                    raise ValueError(f"physics or branch mismatch: {name} {key}")
            speed=b["total_seconds"]/p["total_seconds"]; speeds.append(speed)
            rate=sum(r["seconds"] for r in p["channels"]); stage=p.get("stages") or {}
            timings.append(dict(phase=name,point=key,cpu=m["cpu"],control_s=b["total_seconds"],
                control_bytes=b["allocated_bytes"],speedup=speed,seconds=p["total_seconds"],
                gap_s=p["gap_seconds"],rates_s=stage.get("rates",{}).get("seconds",rate),
                A_s=stage.get("a_couplings",{}).get("seconds"),bulk_s=stage.get("bulk",{}).get("seconds"),
                nonchannel_s=p["total_seconds"]-p["gap_seconds"]-rate,allocated_bytes=p["allocated_bytes"],
                gap_bytes=p["gap_bytes"],transport_bytes=p["transport_bytes"],
                A_bytes=stage.get("a_couplings",{}).get("bytes"),
                rates_bytes=stage.get("rates",{}).get("bytes"),bulk_bytes=stage.get("bulk",{}).get("bytes"),
                post_s=stage.get("post",{}).get("seconds"),post_bytes=stage.get("post",{}).get("bytes"),
                residual=p["residual"],derivative_residual=p.get("derivative_residual"),
                control_gap_s=b["gap_seconds"],control_channels_s=sum(r["seconds"] for r in b["channels"]),
                gc_s=p["gc_seconds"],compile_s=p["compile_seconds"],control_compile_s=b["compile_seconds"]))
            for row in p["channels"]:
                k=row["channel"]; ranked[k]=ranked.get(k,0)+row["seconds"]
            ranked["equilibrium"]=ranked.get("equilibrium",0)+p["gap_seconds"]
            if key not in fine or key not in lab or key not in event:
                complete=False; continue
            if name=="phase4":
                rr=fine[key][0]["rates"]
                coarse_rates=lab[key][0]["rates"]
                if list(p["rates"])!=list(rr) or list(rr)!=list(coarse_rates):
                    raise ValueError(f"reference channels do not match the candidate: {key}")
                for ch,value in p["rates"].items():
                    # A forbidden channel can have exactly zero rate. Never
                    # silently remove it from the comparison.
                    den=rr[ch]
                    if den==0 and (value!=0 or coarse_rates[ch]!=0):
                        raise ValueError(f"nonzero rate with zero reference: {key} {ch}")
                    channel_comparisons.append(dict(point=key,channel=ch,rate=value,lab_dense=den,
                        relative_error=abs(value/den-1) if den else 0.,
                        relative_refinement=abs(coarse_rates[ch]/den-1) if den else 0.))
            for obs in OBS:
                v=fine[key][0]["observables"][obs]
                convergence=abs(lab[key][0]["observables"][obs]/v-1)
                diff=abs(p["observables"][obs]/v-1)
                if convergence>=0.0005: complete=False
                err=dict(phase=name,point=key,observable=obs,value=p["observables"][obs],
                    reference=v,relative_error=diff)
                errors.append(err)
                group="tau" if obs.startswith("tau_") else obs
                if group not in worst or diff>worst[group]["relative_error"]: worst[group]=err
                if name=="phase4":
                    references.append(dict(point=key,observable=obs,lab=lab[key][0]["observables"][obs],
                        lab_dense=v,relative_refinement=convergence,p128=event[key][0]["observables"][obs],
                        p128_relative_error=abs(event[key][0]["observables"][obs]/v-1)))
        summary[name]=dict(points=len(speeds),qualified_reference=complete,
            minimum_speedup=min(speeds,default=None),median_speedup=median(speeds) if speeds else None,
            maximum_speedup=max(speeds,default=None),
            worst=worst,top_costs_s=sorted(ranked.items(),key=lambda x:-x[1])[:3])
    final=summary["phase4"]
    if {"high_mass","low_mass"} <= data["phase4"].keys():
        high,low=(data["phase4"][k][0] for k in ("high_mass","low_mass"))
        if high["masses"][0]-low["masses"][0]<=1e-3:
            raise ValueError("coexistence points collapsed to the same branch")
    passed=(final["qualified_reference"] and final["points"]==12 and final["minimum_speedup"]>=10
            and len(final["worst"])==4 and all(v["relative_error"]<0.001 for v in final["worst"].values()))
    args.out.mkdir(parents=True,exist_ok=False)
    dump_table(args.out/"timing.csv",timings); dump_table(args.out/"errors.csv",errors)
    dump_table(args.out/"reference.csv",references)
    dump_table(args.out/"channel_comparison.csv",channel_comparisons)
    runs=[n for stage,names in PHASES.items() if stage!="phase4" for n in names]
    runs.extend([*args.control,args.final,"reference_v2","oracle","oracle_dense1"])
    (args.out/"run_identity.json").write_text(json.dumps(dict(
        candidate=args.final,controls=args.control,runs=run_identity(args.base,runs)),
        indent=2)+"\n",encoding="utf-8")
    (args.out/"summary.json").write_text(json.dumps(dict(passed=passed,phases=summary,
        candidate=args.final,controls=args.control,require_zero_compile=True),indent=2)+"\n",encoding="utf-8")
    print(f"passed={passed}; {args.out}"); return 0 if passed else 1

if __name__=="__main__":
    raise SystemExit(main())
