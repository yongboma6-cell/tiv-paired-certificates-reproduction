"""Independent event integral: exact rational minimum and stable first stopping root."""
from fractions import Fraction
from mpmath import iv

class ModelDomainError(AssertionError):
    pass

def rational(z):
    s,n,e,_=z._mpi_[0]
    if n<0:raise ModelDomainError('Nonfinite interval endpoint')
    return Fraction((-1)**int(s)*int(n))*Fraction(2)**int(e)

def atom(q):return iv.mpf(q.numerator)/iv.mpf(q.denominator)

def solve(v,force_accel,rate_accel,duration):
    a,b,t=force_accel,rate_accel,duration
    if v<0 or t<=0:raise ModelDomainError('Invalid forward event problem')
    end=v+a*t+b*t*t/2
    critical=[Fraction(0),t]
    if b>0 and 0<-a/b<t:critical.append(-a/b)
    tm=min(critical,key=lambda h:v+a*h+b*h*h/2)
    minimum=v+a*tm+b*tm*tm/2
    speed=end-min(0,minimum)
    if minimum>=0:
        return atom(v*t+a*t*t/2+b*t*t*t/6),atom(speed)
    if v==0:
        root=atom(-2*a/b) if a>0 and b<0 else iv.mpf(0)
    elif b==0:root=atom(-v/a)
    else:root=2*atom(v)/(-atom(a)+iv.sqrt(atom(a*a-2*b*v)))
    distance=atom(v)*root+atom(a)*root**2/2+atom(b)*root**3/6
    if b>0 and tm<t:distance+=atom(b*(t-tm)**3/6)
    return distance,atom(speed)

def singleton_zero(z):return z.a==0==z.b

def step(x,u,p,dynamic,stage_log=None):
    if any(e[3]<0 for z in list(x)+list(u)+list(p.values()) for e in z._mpi_):raise ModelDomainError('Nonfinite interval')
    if p['dt'].a<=0 or p['m'].a<=0:raise ModelDomainError('Invalid physical interval')
    if x[3].a<0:raise ModelDomainError('Reverse or uncertain sign of initial forward velocity')
    is_static=all(singleton_zero(x[j]) for j in (3,4,5)) and x[7].b<=0 and (x[7]+p['dt']*u[1]).b<=0
    is_straight=all(singleton_zero(x[j]) for j in (4,5,6)) and singleton_zero(u[0])
    if not(is_static or is_straight):
        stages=[];out=dynamic(x,u,p,stage_log=stages)
        if any(z[3].a<2 for z in stages):raise ModelDomainError('Dynamic RK4 stages not contained in vx>=2m/s;low lateral mode unverified')
        if stage_log is not None:stage_log.extend(stages)
        return out
    out=list(x)
    if not is_static:
        if p['dt'].a!=p['dt'].b:raise ModelDomainError('Non-singleton integration period')
        av=x[7]/p['m'];bv=u[1]/p['m'];T=rational(p['dt'])
        slo,vlo=solve(rational(x[3].a),rational(av.a),rational(bv.a),T)
        shi,vhi=solve(rational(x[3].b),rational(av.b),rational(bv.b),T)
        displacement=iv.mpf([slo.a,shi.b]);out[3]=iv.mpf([vlo.a,vhi.b])
        out[0]=x[0]+displacement*iv.cos(x[2]);out[1]=x[1]+displacement*iv.sin(x[2])
    def clamp(z,lo,hi):return iv.mpf([min(hi.b,max(lo.a,z.a)),min(hi.b,max(lo.a,z.b))])
    out[6]=clamp(x[6]+p['dt']*u[0],-p['dmax'],p['dmax'])
    out[7]=clamp(x[7]+p['dt']*u[1],p['fxmin'],p['fxmax'])
    if stage_log is not None:stage_log.extend([x,out])
    return out
