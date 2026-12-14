"""Reaggregate the paper results from public column projections."""
import csv
import gzip
from collections import Counter, defaultdict
from math import fsum
from pathlib import Path
from statistics import mean, median
import json
import random
from . import near_threshold

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(DATA / name, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def aggregate(output):
    a=read("br1-primary.csv")
    assert (len(a),len({(r["cohort"],r["record_id"]) for r in a}),len({r["input_id"] for r in a}))==(986,493,938)
    synthetic={d:{r["record_id"] for r in a if r["cohort"]=="synthetic" and float(r["threshold_m"])==d
                         and r["new_paired_loss"]=="True"} for d in (1.,1.005)}
    assert [len(synthetic[1.]),len(synthetic[1.005]),len(synthetic[1.]&synthetic[1.005])]==[32,32,31]
    assert len({r["record_id"] for r in a if r["cohort"]=="synthetic"})==60
    conditions={(r["design_id"],r["condition_id"]):r for r in read("geometry-conditions.csv")}
    assert len(conditions)==360 and len({k[0] for k in conditions})==60
    nodes=defaultdict(list)
    for r in read("geometry-nodes.csv"):
        if r["status"]=="BOUNDED":
            nodes[r["design_id"],r["condition_id"]].append(float(r["scalar_upper_m"]))
    assert len(nodes)==282 and all(len(v)==3 for v in nodes.values())
    point_loss={k for k,v in nodes.items() if min(v)<float(conditions[k]["threshold_m"])-float(conditions[k]["tolerance_m"])}
    outcome=Counter(conditions[k]["proxy"] for k in point_loss)
    assert outcome=={"certified-empty":138,"witness":9,"unresolved":7},outcome
    cross=read("b2-outcomes.csv")
    assert len(cross)==96 and len({r["state"] for r in cross})==48
    by_cut={}
    for d in (1.,1.005):
        view=[r for r in cross if float(r["threshold_m"])==d]
        pairs={r["state"] for r in view if r["affirmative_pair_BR1"]==r["affirmative_pair_M2"]=="True"}
        dual={r["state"] for r in view if all(r[m+"_"+g]=="E" for m in ("BR1","M2") for g in ("proxy","rectangle"))}
        assert (len(view),len(pairs),len(dual))==(48,22,5)
        by_cut[str(d)]={"pairs":sorted(pairs),"dual":sorted(dual)}
    assert by_cut["1.0"]==by_cut["1.005"]
    transfers=read("b2-transfers.csv")
    assert len(transfers)==172 and all(r["target_rectangle"]=="W" and r["target_support"]=="supported" for r in transfers)
    six=[r for r in transfers if r["paired_pose_bound_sufficient"]=="False"]
    assert len(six)==6
    lower=[1000*float(r["target_minimum_lower_m"]) for r in six]
    assert [round(min(lower),2),round(max(lower),2)]==[9.38,34.33]
    calls=read("c3-call-projection.csv.gz")
    assert len(calls)==36720 and all(r["status"]=="COMPLETED" for r in calls)
    refs={(r["batch"],r["repeat"],r["input"]):r["output_hash"] for r in calls if r["method"]=="M0"}
    assert all(r["output_hash"]==refs[r["batch"],r["repeat"],r["input"]] for r in calls)
    count={}
    for m in ("M0","M1"):
        q=[r for r in calls if r["method"]==m]
        count[m]=dict(hard=sum(int(r["hard"]) for r in q),relax=sum(int(r["relax"]) for r in q),
                      unique=len({r["input"] for r in q}),unique_triggers=len({r["input"] for r in q if r["initial_pass"]=="False"}))
    assert (count["M0"]["hard"],count["M1"]["hard"],count["M0"]["relax"],count["M1"]["relax"])==(360,60,330,330)
    assert count["M0"]["unique"]==2040 and count["M0"]["unique_triggers"]==12
    c=defaultdict(lambda:[0.,0.])
    for r in read("c3-group-projection.csv"):
        if r["method"] in ("M0","M1"):
            c[r["seed_cluster"]][int(r["method"][1])]+=float(r["wall_s"])
    groups=list(c.values())
    assert len(groups)==5
    b=fsum(x[0] for x in groups)
    t=fsum(x[1] for x in groups)
    rng=random.Random(2026120604)
    d=[]
    for _ in range(20000):
        chosen=[groups[int(rng.random()*len(groups))] for i in groups]
        d.append(1-fsum(x[1] for x in chosen)/fsum(x[0] for x in chosen))
    d.sort()
    assert [round(100*x,2) for x in (1-t/b,d[499],d[19499])]==[2.38,-.53,5.40]
    p=read("closed-loop.csv")
    assert len(p)==24
    means={k:mean(float(r[k]) for r in p) for k in ("overlap_s_B_minus_A","below_1m_s_B_minus_A","minimum_obb_m_B_minus_A")}
    cens=[sum(r["censored_"+k]=="True" for r in p) for k in "AB"]
    overlaps=[sum(float(r["overlap_s_"+k])>0 for r in p) for k in "AB"]
    assert cens==overlaps==[18,18] and [round(v,4) for v in means.values()]==[.2024,.0472,-.0698]
    a=read("b-c-source.csv")
    y={(r["source"],r["arm"]):r for r in a}
    cases=sorted({r["source"] for r in a if r["arm"]=="B"})
    metrics=("minimum_m","request_kneq_s","peak_jerk_mps3")
    med={k:median(float(y[s,"B"][k])-float(y[s,"C"][k]) for s in cases) for k in metrics}
    assert len(cases)==8 and [round(med[k]*scale,2) for k,scale in zip(metrics,(1000,1,1))]==[-103.64,-31.13,-48.26]
    near_threshold.aggregate(DATA/"near-threshold",output/"near-threshold")
    final=dict(primary=[986,493,938],point_loss=dict(outcome),cross_model=by_cut,
               transfers={"accepted":172,"sufficient":166,"direct_only":six},
               optimization=count, recorded_endpoints_s=[b,t], saving=1-t/b, descriptive_interval=[d[499],d[19499]],
               closed_loop={"pair_count":len(p),"censored":cens,"overlap":overlaps,"paired_mean":means},
               replay_pair_medians=med,near_threshold_summary="near-threshold/summary.json",new_simulation_runs=0,new_optimizer_calls=0)
    (output/"recomputed.json").write_text(json.dumps(final,indent=2)+"\n",encoding="utf-8",newline="\n")
    print("Reaggregated 986 BR1 records, 360 conditions, 48 cross-model states, 172 transfers,",
          "36,720 prior calls, 24 closed-loop pairs, eight replays and the near-threshold snapshot.")
