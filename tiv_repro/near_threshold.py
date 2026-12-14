"""Reaggregate the frozen near-threshold node and task observations."""
import csv
import json
import math
import statistics as st
from collections import Counter
import numpy as np


CUTS = ("1.000","1.005")


METHODS = ("E0","E1","E2","E3","E4")


LABELS = ("both_pass","both_reject","conservative","optimistic","U")


BINS = (.950,.980,1.,1.005,1.02,1.05,1.1)


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def store(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8",newline="\n")


def csvout(path,data):
    with path.open("w",encoding="utf8",newline="") as stream:
        w=csv.DictWriter(stream,list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def classify(lo,hi,cut):
    return "PASS" if lo>=cut else "REJECT" if hi<cut else "U"


def tri(aa):
    return "REJECT" if "REJECT" in aa else "PASS" if all(x=="PASS" for x in aa) else "U"


def relation(p,n):
    return {("PASS","PASS"):"both_pass",("REJECT","REJECT"):"both_reject",
            ("REJECT","PASS"):"conservative",("PASS","REJECT"):"optimistic"}.get((p,n),"U")


def aggregate(d,out):
    out.mkdir(parents=True,exist_ok=True)
    sources=read(d/"sources.csv")
    registered=[r["source"] for r in sources if r["cohort"]=="confirmation"]
    overlaps=[(x["source"],y["source"]) for x in sources for y in sources
             if x["cohort"]=="confirmation" and y["cohort"]=="development"
             and x["prefix_sha256"]==y["prefix_sha256"]]
    assert len(registered)==len(set(registered))==36 and overlaps==[("C17","D04")]
    csvout(out/"source-isolation.csv",[dict(confirmation=a,development=b,prefix_sha256=next(
                 x["prefix_sha256"] for x in sources if x["source"]==a)) for a,b in overlaps])
    runs=read(d/"launcher.csv")
    starts=Counter(r["cohort"] for r in runs if r["solver_attempted"]=="True")
    clean=json.loads((d/"clean-native-repeat.json").read_text())
    assert len(clean)==2 and all(r["bitwise"] for r in clean.values())
    assert sum(starts.values())+len(clean)==166 and starts["07-native-confirmation"]==150
    nodes=read(d/"nodes.csv")
    tasks=read(d/"tasks.csv")
    dev=read(d/"development.csv")
    assert len(dev)==18 and len({n["source"] for n in dev})==6
    assert {n["source"] for n in dev}.isdisjoint(registered)
    grouped=[[n for n in dev if int(n["node"])==k] for k in (1,2,3)]
    signed=[[min(float(n["error_lo_m"]) for n in g),max(float(n["error_hi_m"]) for n in g)] for g in grouped]
    radii=[max(map(abs,a)) for a in signed]
    R=max(radii)
    e4=math.nextafter(.05+2*(math.hypot(4.75,1.85)/2+math.hypot(4.50,1.80)/2)*math.sin(.05/20),math.inf)
    calibration={"E1":[[-R,R]]*3,"E2":[[-s,s] for s in radii],"E3":signed,"E4":[[-e4,e4]]*3}
    fixed_cal=json.loads((d/"calibration.json").read_text())
    assert all(calibration[x]==fixed_cal[x] for x in ("E1","E2","E3"))
    assert abs(calibration["E4"][0][1]-fixed_cal["E4"][0][1])<1e-15
    # Frozen E4 endpoint carries interval-directed rounding.
    calibration["E4"]=fixed_cal["E4"]
    store(out/"recomputed-calibration.json",calibration)
    saved={(r["level"],r["source"],r["node"],float(r["threshold_m"]),r["method"]):
        (r["predicted"],r["native"],r["classification"]) for r in read(d/"explicit-decisions.csv")}
    categories=[]
    curve=[]
    for src in registered:
        xyz=sorted([r for r in nodes if r["source"]==src and r["arm"]=="FIXED"],key=lambda r:int(r["node"]))
        assert len(xyz)==3
        t=next(x for x in tasks if x["source"]==src and x["arm"]=="FIXED")
        pm,nm=[min(float(v[key]) for v in xyz) for key in ("predicted_m","native_m")]
        assert pm==float(t["predicted_min_m"]) and nm==float(t["native_min_m"])
        actual=next(f"S{i+1}" for i,(a,b) in enumerate(zip(BINS,BINS[1:])) if a<=nm<b or i==5 and nm==b)
        assert actual==t["actual_bin"]
        curve.append(dict(source=src,P=pm,N=nm,actual_bin=actual,target_bin=t["target_bin"],
            error_mm=1000*(pm-nm),prediction_node=t["limiting_prediction_node"],native_node=t["limiting_native_node"]))
        for cut in CUTS:
            threshold=float(cut)
            for m in METHODS:
                pp,nn,cv,mm=[],[],[],[]
                for j,row in enumerate(xyz):
                    n=int(row["node"])
                    p_l,p_h=[float(row["predicted_"+bound+"_m"]) for bound in ("lo","hi")]
                    n_l,n_h=[float(row["native_"+bound+"_m"]) for bound in ("lo","hi")]
                    err=float(row["predicted_m"])-float(row["native_m"])
                    assert err==float(row["error_m"])
                    pos=float(row["rel_center_error_upper_m"])
                    yaw=float(row["yaw_error_upper_rad"])
                    mem=pos<=.05 and yaw<=.005
                    assert mem and row["E4_pose_member"]=="IN"
                    if m!="E0":
                        e_l,e_u=calibration[m][j]
                        p_l=math.nextafter(p_l-e_u,-math.inf)
                        p_h=math.nextafter(p_h-e_l,math.inf)
                        cv.append(e_l<=float(row["error_lo_m"]) and float(row["error_hi_m"])<=e_u)
                    else:
                        cv.append(False)
                    mm.append(mem)
                    p=classify(p_l,p_h,threshold)
                    if m!="E0" and p=="REJECT" and not p_h<math.nextafter(threshold,-math.inf):
                        p="U"
                    y=classify(n_l,n_h,threshold)
                    cat=relation(p,y)
                    assert saved["node",src,str(n),threshold,m]==(p,y,cat)
                    pp.append(p)
                    nn.append(y)
                    categories.append(dict(source=src,node=str(n),threshold_m=cut,method=m,classification=cat,
                                           error_covered=cv[-1],pose_member=mem))
                p,y=tri(pp),tri(nn)
                cat=relation(p,y)
                assert saved["task",src,"",threshold,m]==(p,y,cat)
                categories.append(dict(source=src,node="task",threshold_m=cut,method=m,classification=cat,
                                       error_covered=all(cv),pose_member=all(mm)))
    assert len(categories)==len(saved)
    lookup={(x["source"],x["threshold_m"],x["method"]):x["classification"] for x in categories if x["node"]=="task"}
    by_task={(x["source"],x["arm"]):x for x in tasks}
    descriptions=[]
    transitions=[]
    per=[]
    error=[]
    block={}
    for scope,ids in (("registered",registered),("source-disjoint",[x for x in registered if x!="C17"])):
        combos=[x for x in curve if x["source"] in ids]
        pairs=[src for src in ids if all((src,a) in by_task for a in "ABC")]
        assert len(pairs)==22
        assert all(by_task[src,a]["native_"+cut]=="PASS" for src in pairs for a in "ABC" for cut in CUTS)
        delta=lambda a,b:st.median(float(by_task[src,a]["native_min_m"])-float(by_task[src,b]["native_min_m"]) for src in pairs)*1e3
        mobility=dict(A=sum((src,"A") in by_task for src in ids),B=len(pairs),C=len(pairs),
                      B_minus_A_median_mm=delta("B","A"),B_minus_C_median_mm=delta("B","C"),pairs=len(pairs))
        native_min=[x["N"] for x in combos]
        node_err={k:{r["source"]:float(r["error_m"])*1000 for r in nodes if r["source"] in ids and r["arm"]=="FIXED" and r["node"]==str(k)} for k in (1,2,3)}
        stats=[]
        for k,collection in [*node_err.items(),("minimum",{r["source"]:r["error_mm"] for r in combos})]:
            x=list(collection.values())
            y=list(map(abs,x))
            stats.append(dict(scope=scope,horizon=k,n=len(x),bias=st.mean(x),mae=st.mean(y),median=st.median(y),
                         rmse=math.sqrt(st.mean([z*z for z in x])),p90=float(np.quantile(y,.9)),p95=float(np.quantile(y,.95)),
                         max=max(y),positive=sum(z>0 for z in x),zero=sum(z==0 for z in x),negative=sum(z<0 for z in x)))
        error.extend(stats)
        block[scope]=dict(sources=len(ids),bins=[sum(r["actual_bin"]==f"S{i}" for r in combos) for i in range(1,7)],
           target_hits=sum(r["target_bin"]==r["actual_bin"] for r in combos),
           nearest=[min(abs(x-float(c)) for x in native_min) for c in CUTS],
           sides=[sum(x<float(c) for x in native_min) for c in CUTS],
           native_min=min(native_min),matching_tightest=sum(r["prediction_node"]==r["native_node"] for r in combos),
           monotone_abs_all=sum(abs(node_err[1][src])<=abs(node_err[2][src])<=abs(node_err[3][src]) for src in ids),
           witness=mobility,errors=stats)
        for cut in CUTS:
            for m in METHODS:
                for level in ("task","node"):
                    sel=[r for r in categories if r["source"] in ids and r["method"]==m and r["threshold_m"]==cut
                         and (r["node"]=="task")== (level=="task")]
                    score=Counter(r["classification"] for r in sel)
                    n=len(sel)
                    valid=n-score["U"]
                    wrong=score["conservative"]+score["optimistic"]
                    descriptions.append(dict(scope=scope,level=level,threshold_m=cut,method=m,n=n,
                        **{label:score[label] for label in LABELS},correct=score["both_pass"]+score["both_reject"],
                        determined=valid,coverage=valid/n,wrong_all=wrong/n,wrong_cond=wrong/valid if valid else None,
                        error_covered=sum(r["error_covered"] for r in sel),pose_member=sum(r["pose_member"] for r in sel)))
            for src in ids:
                pre,post=[lookup[src,cut,x] for x in ("E0","E3")]
                per.append(dict(scope=scope,source=src,threshold_m=cut,E0=pre,E3=post))
            c=Counter((r["E0"],r["E3"]) for r in per if r["scope"]==scope and r["threshold_m"]==cut)
            transitions.extend(dict(scope=scope,threshold_m=cut,E0=a,E3=b,n=n) for (a,b),n in sorted(c.items()))
    for name,data in (("independent-statistics",descriptions),("classification-transitions",transitions),
                      ("task-transitions",per),("clearance-pairs",curve),("horizon-errors",error),("node-and-task",categories)):
        csvout(out/(name+".csv"),data)
    csvout(out/"scatter-nodes.csv",[dict(source=r["source"],node=r["node"],signed_error_mm=1000*float(r["error_m"]))
            for r in nodes if r["arm"]=="FIXED"])
    store(out/"summary.json",dict(cohorts=block,starts=dict(starts),actual_starts=166,overlaps=overlaps))
    print(dict(bin_counts={k:v["bins"] for k,v in block.items()}, task_comparisons=len(per), labels=len(categories)))
