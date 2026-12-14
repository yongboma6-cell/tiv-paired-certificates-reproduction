"""Portable extraction of the saved-proof verification path. This module has no search entry."""
from collections import defaultdict
from decimal import Decimal
from math import inf, nextafter
from .br1_numeric import point, params, rk4, bounds, iv, mp, residuals, partitions
import hashlib
import json
import math


STATE = ("x_s_m", "x_l_m", "x_heading_rad", "x_vx_mps", "x_vy_mps", "x_r_radps", "x_delta_rad", "x_Fx_N")


PARAMS = ("Ts_s", "mass_kg", "Iz_kgm2", "lf_m", "lr_m", "Cf_Nprad", "Cr_Nprad",
          "delta_max_rad", "Fx_min_N", "Fx_max_N", "nu_delta_max_radps", "nu_Fx_max_Nps",
          "d_req_m", "lambda_ellipse", "ego_length_m", "ego_width_m", "obstacle_length_m",
          "obstacle_width_m", "geometry_tolerance_m")


OBS = tuple(f"obs_k{k}_{axis}" for k in range(1, 4) for axis in ("x_m", "y_m", "yaw_rad"))


BOX = ("q1_lb", "q1_ub", "q2_lb", "q2_ub")

FIELDS = STATE + PARAMS + OBS + BOX


ORIGINAL_MODEL = 'Model-BR1'
ORIGINAL_FINGERPRINT = '508c961b32f10e32546684f99d3611b72d0f725a82167f708cc5d619d489ea92'


def check_identity(obj):
    assert obj['model_id'] == ORIGINAL_MODEL
    assert obj['model_fingerprint'] == ORIGINAL_FINGERPRINT


def outward64(value, direction):
    return nextafter(float(value.a if direction < 0 else value.b), -inf if direction < 0 else inf)


def verify_cover(snapshot, nodes):
    """Replay every leaf via the archived independent RK4/ellipse evaluator."""
    assert nodes
    for node in nodes:
        assert type(node["id"]) is int and node["id"]>0
        assert type(node["parent"]) is int and node["parent"]>=0
        box=node["box"]
        assert len(box)==4 and all(math.isfinite(float(v)) for v in box)
        assert box[0]<=box[1] and box[2]<=box[3]
        assert len(node["upper_m"])==3 and all(math.isfinite(float(v)) for v in node["upper_m"])
    by_id = {node["id"]: node for node in nodes}
    assert len(by_id) == len(nodes)
    children = defaultdict(list)
    for node in nodes:
        children[node["parent"]].append(node)
    assert len(children[0]) == 1 and all(k == 0 or k in by_id for k in children)
    root = children[0][0]
    assert list(map(float, root["box"])) == [float(snapshot[key]) for key in BOX]
    as_binary_decimal = lambda value: str(Decimal.from_float(float(value)))
    exact = {key: as_binary_decimal(snapshot[key]) for key in STATE + PARAMS + OBS + BOX}
    reports, frontier, seen = [], [root], set()
    old_iv, old_mp = iv.dps, mp.mp.dps
    iv.dps = 80
    mp.mp.dps = 100
    try:
        threshold = -mp.mpf(exact["geometry_tolerance_m"])
        while frontier:
            node = frontier.pop()
            assert node["id"] not in seen
            seen.add(node["id"])
            kids = children.get(node["id"], [])
            if node["status"] == "split":
                assert partitions(node, kids)
                frontier.extend(kids)
                continue
            assert node["status"] == "rejected" and not kids
            assert min(node["upper_m"]) < float(threshold)
            r = residuals(exact, list(map(as_binary_decimal, node["box"])))
            upper = [bounds(value)[1] for value in r]
            index = min(range(3), key=upper.__getitem__)
            assert upper[index] < threshold
            reports.append(dict(node=node["id"], box=node["box"], rejecting_node=index+1,
                                independent_upper_m=[outward64(value, 1) for value in r],
                                independent_rejection_gap_m=float(threshold-upper[index])))
        assert len(seen) == len(nodes) and reports
    finally:
        iv.dps, mp.mp.dps = old_iv, old_mp
    return dict(verified=True, nodes=len(seen), rejected_leaves=len(reports),
                minimum_rejection_gap_m=min(r["independent_rejection_gap_m"] for r in reports),
                max_leaf_upper_m=max(min(r["independent_upper_m"]) for r in reports), leaves=reports)


def exact(value):
    return str(Decimal.from_float(float(value)))


def canonical(row):
    return {k: float(row[k]).hex() for k in FIELDS}


def digest(row):
    return hashlib.sha256(json.dumps(canonical(row),sort_keys=True).encode()).hexdigest()


def verify_obb(packet):
    check_identity(packet)
    iv.dps, mp.mp.dps = 90, 120
    row = {k: float.fromhex(v) for k,v in packet['input_hex'].items()}
    assert all(math.isfinite(v) for v in row.values())
    threshold = point(exact(float.fromhex(packet['threshold_hex'])))
    tolerance = point(exact(float.fromhex(packet['tolerance_hex'])))
    assert threshold.a > 0 and tolerance.a >= 0
    assert float.fromhex(packet['threshold_hex']) == row['d_req_m']
    assert float.fromhex(packet['tolerance_hex']) == row['geometry_tolerance_m']
    p = params({k:exact(v) for k,v in row.items()})
    assert all(p[k].a>0 for k in ('dt','m','iz','lf','lr','cf','cr','dmax','nud','nuf','el','ew','ol','ow','lam'))
    assert p['fxmin'].b < p['fxmax'].a
    x = [point(exact(row[k])) for k in STATE]
    initial = list(x)
    qf = [float.fromhex(v) for v in packet['q_hex']]
    assert len(qf)==2 and all(math.isfinite(v) for v in qf)
    q = [point(exact(v)) for v in qf]
    margins=[]
    for i in (0,1):
        assert -1<=row[BOX[2*i]]<=row[BOX[2*i+1]]<=1
        assert row[BOX[2*i]]<=qf[i]<=row[BOX[2*i+1]]
        margins += [outward64(q[i]-point(exact(row[BOX[2*i]])),-1),
                    outward64(point(exact(row[BOX[2*i+1]]))-q[i],-1)]
    u = [q[0]*p['nud'],q[1]*p['nuf']]
    limits=[(-p['dmax'],p['dmax']),(p['fxmin'],p['fxmax'])]
    assert all(abs(u[i]).b<=p[key].a for i,key in enumerate(('nud','nuf')))
    actuator=[]
    lowers=[]
    state_bounds=[]
    direction_norm_bounds=[]
    stages=[]
    for k,axis in enumerate(packet['axes_hex'],1):
        assert len(axis)==2
        af=[float.fromhex(v) for v in axis]
        assert all(math.isfinite(v) for v in af) and any(v!=0 for v in af)
        a,b=[point(exact(v)) for v in af]
        norm=iv.sqrt(a*a+b*b)
        assert norm.a>0
        for i,(lo,hi) in enumerate(limits):
            state=initial[6+i]+k*p['dt']*u[i]
            # Exact expression comparisons allow equality; no negative tolerance.
            assert state.a>=lo.b and state.b<=hi.a
            actuator.extend([outward64(state-lo,-1),outward64(hi-state,-1)])
        x=rk4(x,u,p,stage_log=stages)
        state_bounds.append([[outward64(v,-1),outward64(v,1)] for v in x])
        direction_norm_bounds.append([outward64(norm,-1),outward64(norm,1)])
        ox,oy,yaw=[point(exact(row[key])) for key in OBS[(k-1)*3:k*3]]
        def support(theta,length,width):
            c,s=iv.cos(theta),iv.sin(theta)
            return (length*abs(a*c+b*s)+width*abs(-a*s+b*c))/2
        gap=(a*(ox-x[0])+b*(oy-x[1])-support(x[2],p['el'],p['ew'])
             -support(yaw,p['ol'],p['ow']))/norm
        assert gap.a>=threshold.b-tolerance.a
        lowers.append(outward64(gap,-1))
    assert len(lowers)==3
    return dict(verified=True,distance_lower_m=lowers,
                model_id=packet['model_id'],model_fingerprint=packet['model_fingerprint'],
                minimum_stage_speed_lower_mps=min(outward64(z[3],-1) for z in stages),
                forward_stage_applicability=all(z[3].a>=0 for z in stages),
                strict_node_margin_lower_m=[outward64(point(exact(v))-threshold,-1) for v in lowers],
                accepted_margin_lower_m=[outward64(point(exact(v))-threshold+tolerance,-1) for v in lowers],
                actuator_margin_lower=actuator,box_margin_lower=margins,
                predicted_state_bounds=state_bounds,direction_norm_bounds=direction_norm_bounds)


def verify_proxy(row,result):
    assert all(math.isfinite(float(row[k])) for k in FIELDS)
    assert float(row['geometry_tolerance_m'])>=0 and float(row['d_req_m'])>0
    assert all(float(row[k])>0 for k in ('Ts_s','mass_kg','Iz_kgm2','lf_m','lr_m','Cf_Nprad','Cr_Nprad','delta_max_rad','nu_delta_max_radps','nu_Fx_max_Nps','lambda_ellipse','ego_length_m','ego_width_m','obstacle_length_m','obstacle_width_m'))
    assert float(row['Fx_min_N']) < float(row['Fx_max_N'])
    assert all(-1 <= float(row[BOX[2*i]]) <= float(row[BOX[2*i+1]]) <= 1 for i in (0,1))
    if result['classification']=='certified-empty':
        return verify_cover(row,result['nodes'])
    assert result['classification']=='witness'
    assert len(result['q'])==2 and all(math.isfinite(float(v)) for v in result['q'])
    iv.dps,mp.mp.dps=90,120
    q=result['q']
    assert all(float(row[BOX[2*i]])<=q[i]<=float(row[BOX[2*i+1]]) for i in (0,1))
    r={k:exact(row[k]) for k in FIELDS}
    rs=residuals(r,[exact(q[i//2]) for i in range(4)])
    assert all(bounds(z)[0]>=-mp.mpf(r['geometry_tolerance_m']) for z in rs)
    return dict(verified=True,lower_m=[outward64(z,-1) for z in rs])


def verify_pair(artifact):
    assert set(artifact['input_hex']) == set(FIELDS)
    row={k:float.fromhex(v) for k,v in artifact['input_hex'].items()}
    result=artifact['proxy']
    assert result['classification'] in ('certified-empty','witness','unresolved','invalid')
    proxy=verify_proxy(row,result) if result['classification'] in ('certified-empty','witness') else None
    obb=None
    if artifact['obb']:
        packet=artifact['obb']
        assert packet['input_hex']==artifact['input_hex']
        assert float.fromhex(packet['threshold_hex'])==row['d_req_m']
        assert float.fromhex(packet['tolerance_hex'])==row['geometry_tolerance_m']
        obb=verify_obb(packet)
    return proxy,obb
