"""Original independent BR1 interval propagation and geometry routines."""
import math
import mpmath as mp
from mpmath import iv


def bounds(x):
    return mp.make_mpf(x._mpi_[0]), mp.make_mpf(x._mpi_[1])


def point(s):
    return iv.mpf(s)


def interval(lo, hi):
    return iv.mpf([lo, hi])


def max_const(x, c):
    bound = point(c)
    return iv.mpf([max(x.a, bound.a), max(x.b, bound.b)])


def clip(x, lo, hi):
    lower, upper = point(lo), point(hi)
    return iv.mpf([min(upper.a, max(lower.a, x.a)),
                   min(upper.b, max(lower.b, x.b))])


def square(x):
    return x ** 2


def shape(yaw, a2, b2):
    c, s = iv.cos(yaw), iv.sin(yaw)
    return a2*square(c)+b2*square(s), (a2-b2)*s*c, a2*square(s)+b2*square(c)


def params(row):
    names = {
        "dt":"Ts_s", "m":"mass_kg", "iz":"Iz_kgm2", "lf":"lf_m", "lr":"lr_m",
        "cf":"Cf_Nprad", "cr":"Cr_Nprad", "dmax":"delta_max_rad", "fxmin":"Fx_min_N",
        "fxmax":"Fx_max_N", "nud":"nu_delta_max_radps", "nuf":"nu_Fx_max_Nps",
        "dreq":"d_req_m", "lam":"lambda_ellipse", "el":"ego_length_m", "ew":"ego_width_m",
        "ol":"obstacle_length_m", "ow":"obstacle_width_m", "tau":"geometry_tolerance_m",
    }
    return {k: point(row[v]) for k, v in names.items()}


def dynamics(x, u, p):
    vx = x[3]
    vreg = max_const(vx, "2")
    vy, r, delta, fx = x[4], x[5], x[6], x[7]
    af = iv.atan2(vy+p["lf"]*r, vreg)-delta
    ar = iv.atan2(vy-p["lr"]*r, vreg)
    fyf, fyr = -p["cf"]*af, -p["cr"]*ar
    return [
        vx*iv.cos(x[2])-vy*iv.sin(x[2]), vx*iv.sin(x[2])+vy*iv.cos(x[2]), r,
        r*vy+(fx-fyf*iv.sin(delta))/p["m"], -r*vx+(fyf*iv.cos(delta)+fyr)/p["m"],
        (p["lf"]*fyf*iv.cos(delta)-p["lr"]*fyr)/p["iz"], u[0], u[1],
    ]


def vadd(a, b):
    return [x+y for x, y in zip(a, b)]


def vscale(a, s):
    return [x*s for x in a]


def rk4_dynamic(x, u, p, stage_log=None):
    dt = p["dt"]
    k1 = dynamics(x, u, p)
    z2 = vadd(x, vscale(k1, dt/2)); k2 = dynamics(z2, u, p)
    z3 = vadd(x, vscale(k2, dt/2)); k3 = dynamics(z3, u, p)
    z4 = vadd(x, vscale(k3, dt)); k4 = dynamics(z4, u, p)
    xn = vadd(x, vscale([a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4)], dt/6))
    dmax = bounds(p["dmax"])[1]
    xn[6] = clip(xn[6], -dmax, dmax)
    xn[7] = clip(xn[7], bounds(p["fxmin"])[0], bounds(p["fxmax"])[1])
    if stage_log is not None: stage_log.extend([x,z2,z3,z4,xn])
    return xn


def rk4(x,u,p,stage_log=None):
    from .br1_events import step
    return step(x,u,p,rk4_dynamic,stage_log)


def ellipse_residual(ego, obs, p):
    two = point("2")
    ae0, ae1 = iv.sqrt(two)*p["el"]/2, iv.sqrt(two)*p["ew"]/2
    ao0, ao1 = iv.sqrt(two)*p["ol"]/2, iv.sqrt(two)*p["ow"]/2
    e11,e12,e22 = shape(ego[2],ae0*ae0,ae1*ae1)
    o11,o12,o22 = shape(obs[2],ao0*ao0,ao1*ao1)
    w1, w2 = 1+1/p["lam"], 1+p["lam"]
    m11,m12,m22 = w1*e11+w2*o11, w1*e12+w2*o12, w1*e22+w2*o22
    ex,ey = ego[0]-obs[0],ego[1]-obs[1]
    det = m11*m22-square(m12)
    if det.a > 0:
        q=(m22*square(ex)-2*m12*ex*ey+m11*square(ey))/det
    else:
        # Keep weights, squared axes and divisions in the interval context.
        w1, w2 = 1+1/p["lam"], 1+p["lam"]
        axes_e = [square(ae0), square(ae1)]
        axes_o = [square(ao0), square(ao1)]
        def extreme(values, op):
            return iv.mpf([op(v.a for v in values), op(v.b for v in values)])
        lmin = w1*extreme(axes_e,min)+w2*extreme(axes_o,min)
        lmax = w1*extreme(axes_e,max)+w2*extreme(axes_o,max)
        assert lmin.a > 0 and lmax.a > 0
        norm_squared = square(ex)+square(ey)
        q = iv.mpf([(norm_squared/lmax).a,(norm_squared/lmin).b])
    q=iv.mpf([max(point(0),q.a),max(point(0),q.b)])
    ae2=[square(ae0),square(ae1)]; ao2=[square(ao0),square(ao1)]
    astar=iv.sqrt(w1*min(ae2,key=lambda x:bounds(x)[1])+w2*min(ao2,key=lambda x:bounds(x)[1]))
    return astar*(iv.sqrt(q)-1)-p["dreq"]


def residuals(row, box):
    p=params(row)
    state_names=("x_s_m","x_l_m","x_heading_rad","x_vx_mps","x_vy_mps","x_r_radps","x_delta_rad","x_Fx_N")
    x=[point(row[k]) for k in state_names]
    q1,q2=interval(box[0],box[1]),interval(box[2],box[3])
    u=[q1*p["nud"],q2*p["nuf"]]
    out=[]
    for k in range(1,4):
        x=rk4(x,u,p)
        obs=[point(row[f"obs_k{k}_x_m"]),point(row[f"obs_k{k}_y_m"]),point(row[f"obs_k{k}_yaw_rad"])]
        out.append(ellipse_residual(x[:3],obs,p))
    return out


def partitions(parent, children):
    if len(children)!=2:
        return False
    p=parent["box"]; a,b=children[0]["box"],children[1]["box"]
    # A split must be strictly inside the parent along exactly one axis.
    if any(len(box)!=4 or not all(math.isfinite(float(v)) for v in box)
           or box[0]>box[1] or box[2]>box[3] for box in (p,a,b)):
        return False
    q1=(a[0]==p[0] and a[1]==b[0] and b[1]==p[1] and a[2:]==p[2:] and b[2:]==p[2:])
    q2=(a[2]==p[2] and a[3]==b[2] and b[3]==p[3] and a[:2]==p[:2] and b[:2]==p[:2])
    return (q1 and p[0]<a[1]<p[1]) or (q2 and p[2]<a[3]<p[3])
