"""Uniform bounds along all chords of the polytope (including interior archive rates)."""
from choice import *
from itertools import combinations
from heapq import heappush,heappop
import independent as verify

def coef(V,P):
    # Conditional on p, expand expected return in t where s=(3+t)/8.
    v=lambda a,b:sum(w*V[z+(a,b)] for z,w in P[1])
    g,h,k=v(0,0),v(1,0)+v(0,1),v(1,1)
    return ((25*g+15*h+9*k)/64,(-10*g+2*h+6*k)/64,(g-h+k)/64)

def along(a,b,c,d):
    # Cubic Bernstein control ordinates of J((1-x)P+xQ), t endpoints a and b.
    def val(y,t):return y[0]+t*(y[1]+y[2]*t)
    def der(y,t):return y[1]+2*y[2]*t
    x=val(c,a)
    y=val(d,b)
    return x,(2*x+val(d,a)+(b-a)*der(c,a))/3,(2*y+val(c,b)-(b-a)*der(d,b))/3,y

def split(u,x=Q(1,2)):
    a,b=[u[0]],[u[-1]]
    for _ in range(3):
        u=[(1-x)*i+x*j for i,j in zip(u,u[1:])]
        a.append(u[0]);b.append(u[-1])
    return tuple(a),tuple(reversed(b))

def source(p):
    return {code(z):v for z,v in p[1]}

def endpoints(ps):
    return [p for p in ps if p[0] in (0,1)]

def cert_bound(ps,sol):
    """Verified lower and upper on the minimum return and uniform upper on regret."""
    V=sol['vector']
    R=sol['regret']
    cs=[coef(V,P) for P in ps]
    vals=[dot(tape(P),V) for P in ps]
    best=min(vals)
    bank=[]
    threshold=Q('1.492')
    margin=lambda t: 1-threshold*min(t,1-t)-R
    assert min(v-margin(P[0]) for v,P in zip(vals,ps))>=0
    if all(b==c==0 for a,b,c in cs):
        # The comparator is convex, J affine. Check actual oracle values at vertices.
        return best,best
    def certify(a,b,u):
        # B <= 1-1.492*min(t,1-t) always, with a kink at t=1/2.
        if a<Q(1,2)<b:
            m=Q(1,2)
            s,t=split(u,(m-a)/(b-a))
            certify(a,m,s);certify(m,b,t)
            return
        diff=tuple(v-margin(a+(b-a)*i/3) for i,v in enumerate(u))
        assert diff[0]>=0 and diff[3]>=0,(a,b,diff)
        if min(diff)<0:
            s,t=split(u)
            certify(a,(a+b)/2,s);certify((a+b)/2,b,t)
    def add(u):
        nonlocal best
        best=min(best,u[0],u[-1])
        if min(u)<best:heappush(bank,(min(u),u))
    for i,j in combinations(sorted(range(len(ps)),key=lambda i:ps[i][0]),2):
        a,b=ps[i][0],ps[j][0]
        if a==b:continue
        u=along(a,b,cs[i],cs[j])
        certify(a,b,u)
        add(u)
    while bank and best-bank[0][0]>Q(1,10**12):
        lo,u=heappop(bank)
        l,r=split(u)
        add(l);add(r)
    return min(best,bank[0][0]) if bank else best,best

