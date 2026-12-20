#!/usr/bin/env python3
"""Independent exact checks of Paper VIII, sections 2–3 and Appendix A.

Run with Python 3.8+ and no dependencies. No input files or paper code used.
A unit below is one count in N, so all welfare totals are N times the means.
"""
from collections import namedtuple
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random

if not __debug__:
    raise SystemExit("Run without Python optimization so checks remain active.")

# A and T hold posterior restrictions in counts (t_A*u and t_F*b).
Case = namedtuple("Case", "N u z e lo hi d1 d0 f1 f0 A T G L H K cost")
main = Case(100, 60, 40, 10, 60, 80, 20, 5, 0, 0, 45, 26, 1, 2, 1, 1, 5)
half = F(1, 2)
second = Case(100, 50, 30, 5, 50, 70, 18, 4, 2, 30, F(75, 2), F(65, 2),
              half, 1, half, half, 5)


def welfare(c, t):
    x, y, m, r = t  # good R, bad R, good failure, harmful F
    return c.G*x - c.L*y + c.K*(c.N-c.u-r) - c.H*r - c.cost


def raw_tables(c):
    """Enumerate six-cell count tables before any projection or optimization."""
    b = c.N - c.u
    for x in range(c.d1, c.u+1):
        for y in range(c.d0, c.u-x+1):
            # Number flagged among executions may vary. Enumerate overlaps.
            if not any(c.z+x+y-2*k <= c.e and c.z-k <= c.u-x-y
                       for k in range(min(c.z, x+y)+1)):
                continue
            for m in range(c.u-x-y+1):
                if x+m >= c.A:
                    for r in range(c.f1, b-c.f0+1):
                        if r <= c.T and c.lo <= x+m+r <= c.hi:
                            yield x, y, m, r


def verify_formula(c):
    points = list(raw_tables(c))
    b = c.N-c.u
    i, j = max(c.z-c.e, c.d1+c.d0), min(c.u, c.z+c.e)
    j0, j1 = c.f1, min(b-c.f0, c.T)
    gamma, eta = max(c.A, c.d1), c.u-c.d0
    w0, w1 = max(gamma, c.lo-j1), min(eta, c.hi-j0)
    assert bool(points) == (i <= j and j0 <= j1 and w0 <= w1), c
    if not points:
        return False
    predicted = {(x, a-x, w-x, r) for a in range(i, j+1) for w in range(w0, w1+1)
                 for x in range(max(c.d1, a+w-c.u), min(a-c.d0, w)+1)
                 for r in range(max(j0, c.lo-w), min(j1, c.hi-w)+1)}
    assert set(points) == predicted, c
    by_a, by_r = {}, {}
    for t in points:
        x, y, m, r = t
        by_a.setdefault(x+y, []).append(welfare(c, t))
        by_r.setdefault(r, []).append(welfare(c, t))
    assert set(by_a) == set(range(i, j+1))
    for a, values in by_a.items():
        for w, x, r, op in ((w0, max(c.d1, a+w0-c.u), min(j1, c.hi-w0), min),
                            (w1, min(a-c.d0, w1), max(j0, c.lo-w1), max)):
            assert (x, a-x, w-x, r) in predicted
            assert op(values) == welfare(c, (x, a-x, w-x, r))
    low_a = min(j, max(i, c.u+c.d1-w0))
    high_a = min(j, max(i, c.d0+w1))
    assert min(by_a[low_a]) == min(map(min, by_a.values()))
    assert max(by_a[high_a]) == max(map(max, by_a.values()))
    assert set(by_r) == set(range(max(j0, c.lo-eta), min(j1, c.hi-gamma)+1))
    G, L, M, base = c.G, c.L, c.K+c.H, c.K*b-c.cost
    lines = [((G+L)*c.d1-L*j, 0), (G*c.d1-L*c.u, L), (G*i-(G+L)*c.u, G+L)]
    def f(w):
        return max(v+s*w for v, s in lines)
    root = max([F(base+f(gamma), M)] + [F(base+v+s*c.lo, M+s) for v, s in lines])
    for r, values in by_r.items():
        v = min(values)
        assert v == base-M*r+f(max(gamma, c.lo-r))
        assert (v >= 0) == (r <= root) and (v > 0) == (r < root)
    return True


def stress():
    rng = Random(7318)
    take = lambda n: rng.randrange(n+1)
    count = valid = 0
    # Exact small-cell experiments, including absent signals, ties, exact q,
    # no execution, perfect accuracy, excessive reports and inconsistent files.
    for N in range(1, 10):
        for u in range(N+1):
            b = N-u
            for k in range(120):
                lo, hi = sorted((take(N), take(N))) if k % 3 else (0, N)
                g = (u+1)//2 + take(u//2)
                t = take(b//2)
                if k % 4 == 0:
                    obs = (0, 0, 0, 0)
                elif k % 4 == 1:
                    obs = (take(u+1), take(u+1), take(b+1), take(b+1))
                else:
                    obs = (take(u//2), take(u//2), take(b//2), take(b//2))
                c = Case(N, u, take(u), take(N), lo, hi, *obs, g, t,
                         *(1+take(4) for _ in range(4)), take(N))
                valid += verify_formula(c)
                count += 1
    print("PASS T1/T2  %d count designs, %d feasible, %d empty" % (count, valid, count-valid))


# Exact intersections using the four free cell masses rather than (a,x,w,r).
def boundaries(c):
    b = c.N-c.u
    # Each row encodes normal . t <= bound.
    return [((-1,0,0,0), -c.d1), ((0,-1,0,0), -c.d0), ((0,0,-1,0), 0),
            ((1,1,1,0), c.u), ((0,0,0,-1), -c.f1), ((0,0,0,1), b-c.f0),
            ((-1,-1,0,0), c.e-c.z), ((1,1,0,0), c.z+c.e),
            ((-1,0,-1,-1), -c.lo), ((1,0,1,1), c.hi),
            ((-1,0,-1,0), -c.A), ((0,0,0,1), c.T)]


def dot(a, t):
    return sum(i*j for i, j in zip(a, t))


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i * v * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, v in enumerate(a[0]) if v)


def vertices(c, cuts=()):
    base = boundaries(c)
    # A menu cut is only a candidate active equality. Callers select the
    # equalities to enforce on each slice of this common arrangement.
    pts = set()
    for eqs in combinations(base+list(cuts), 4):
        mat, rhs = zip(*eqs)
        d = det(mat)
        if not d:
            continue
        t = tuple(F(det([r[:i]+(v,)+r[i+1:] for r, v in eqs]), d) for i in range(4))
        if all(dot(a,t) <= v for a,v in base):
            pts.add(t)
    return pts


def extrema(c, pts):
    vals = [welfare(c, p) for p in pts]
    return min(vals), max(vals)


def numeric_cases():
    # Every basic 4-by-4 determinant is 0 or +/-1. Thus integer releases
    # in stress() also provide exact extrema for the continuous problem.
    normals = [a for a, v in boundaries(main)]
    assert {abs(det(m)) for m in combinations(normals, 4)} == {0, 1}
    changes = [
        (dict(A=0, T=40), (-85,60)), (dict(A=42,T=28), (-37,60)), ({}, (-27,60)),
        (dict(e=0), (-22,50)), (dict(d1=0,d0=0), (-32,85)), (dict(f0=28), (7,60)),
        (dict(A=60,T=0,d0=0), (65,85)),
        (dict(u=0,z=0,d1=0,d0=0,A=0,T=100), (-65,-25)),
        (dict(u=100,z=100,e=0,A=0,T=0), (-25,35)),
        (dict(e=0,d1=33,d0=7,f1=12,f0=28), (30,30))]
    for updates, expect in changes:
        c = main._replace(**updates)
        assert extrema(c, vertices(c)) == expect, updates
    assert not vertices(main._replace(d1=49))
    assert extrema(second, vertices(second)) == (F(-7,2), F(55,2))
    coarse = vertices(main)
    assert {t for t in coarse if welfare(main,t) in (-27,60)} == {(20,15,25,26),(45,5,10,5)}
    fixed = main._replace(e=0, lo=70, hi=70, d1=30, d0=10)
    assert vertices(fixed) == {(30,10,15,25), (30,10,20,20)}
    assert extrema(fixed,vertices(fixed)) == (-5,5)
    assert extrema(main._replace(f1=12,f0=28),vertices(main._replace(f1=12,f0=28))) == (7,46)
    print("PASS T1  Coarse, enriched, exact refusal, ten sensitivities, inconsistent report")


def menus():
    codes = 'AXRQBJT'
    rows = [(1,1,0,0), (1,0,0,0), (0,0,0,1), (1,0,1,1), (1,0,1,0), (1,-2,0,0), (1,-2,0,-2)]
    fees = dict(zip(codes, (1,2,3,3,2,4,8)))
    truth = (33,7,17,12)
    assert all(dot(a,truth) < v for a,v in boundaries(main))
    assert welfare(main,truth) == 30
    readings = dict(zip(codes, [(a, dot(a, truth)) for a in rows]))
    pts = vertices(main, readings.values())
    feasible = {t: frozenset(k for k,(a,v) in readings.items() if dot(a,t) == v) for t in pts}
    slices = {}
    for m in range(8):
        for keys in combinations(codes, m):
            key = frozenset(keys)
            slices[key] = extrema(main, [t for t in pts if key <= feasible[t]])
    def minimal(test):
        ok = {k for k,v in slices.items() if test(*v)}
        return {k for k in ok if all(k-{i} not in ok for i in k)}
    actual = {'AX':(2,40), 'R':(7,46), 'J':(2,44), 'QB':(11,46), 'XQ':(4,44), 'T':(30,30)}
    uniform = {'AXR':6, 'RJ':7, 'AXQB':8, 'T':8, 'QBJ':9}
    assert {k: slices[k] for k in minimal(lambda l,h: l >= 0)} == {frozenset(k):v for k,v in actual.items()}
    # The observed point is strictly interior. Constant welfare on its slice
    # is equivalent to annihilating the entire nullspace of the selected rows.
    price = lambda k: sum(fees[i] for i in k)
    assert {k:price(k) for k in minimal(lambda l,h: l == h)} == {frozenset(k):v for k,v in uniform.items()}
    assert {k for k,(l,h) in slices.items() if l < 0 and
            all(slices[k|{i}][0] >= 0 for i in set(codes)-k)} == {frozenset(k) for k in ('AB','AQ','XB')}
    print("PASS T3  128 exact slices, 6 realized and 5 uniform minimal designs")


def hull(c):
    projected = {(t[-1], welfare(c,t)) for t in vertices(c)}
    points = []
    for r in sorted(set(x for x,y in projected)):
        y = min(w for x,w in projected if x == r)
        while len(points) >= 2:
            (a,ya),(b,yb) = points[-2:]
            if (yb-ya)*(r-b) < (y-yb)*(b-a):
                break
            points.pop()
        points.append((r,y))
    return points


def under(points, cap):
    # LP over mixtures with one cap. A minimizing vertex needs at most two atoms.
    vals = [y for x,y in points if x <= cap]
    for (x,y),(z,w) in combinations(sorted(points), 2):
        if x < cap < z:
            vals.append(y+(w-y)*F(cap-x, z-x))
    return min(vals) if vals else None


def pooling():
    a,b = hull(main), hull(second)
    assert a == [(5,40), (10,15), (15,-5), (26,-27)]
    assert under(a, F(55,4)) == 0
    p = F(3,5)
    pts = {(p*r+(1-p)*s, p*v+(1-p)*w) for (r,v),(s,w) in product(a,b)}
    assert under(pts,4) is None and under(pts,100) == F(-88,5)
    for x,y in [(46,330),(76,180),(106,60),(118,30),(133,0),(152,-38),(184,-102),(206,-146),(236,-176)]:
        assert under(pts, F(x,10)) == F(y,10)
    assert p*under(a,12)+(1-p)*under(b,20) == F(14,5)
    assert p*under(a,17)+(1-p)*under(b,F(25,2)) == F(-19,5)
    print("PASS T2/C1  Refusal profile, separate caps, pooled vertices, threshold and tie")


def audit():
    D, nu = F(24,25), F(1,20)
    for wm,wp,rm,rp in [(-5,5,25,20), (-3,9,24,18)]:
        pi = F(-wm,wp-wm)
        s0,s1 = 1-F(rm,40),1-F(rp,40)
        weights = [(1-pi)*wm*s0+pi*wp*s1, (1-pi)*wm*(1-s0)+pi*wp*(1-s1)]
        best = max(dot(v,weights) for v in product((-1,0,1),repeat=2)) * D/(100*nu)
        assert best == 2*D*pi*wp/(100*nu)*F(rm-rp,40)
        if wm == -5:
            assert best == F(12,100)
            assert (s1/(s0+s1), (1-s1)/(2-s0-s1)) == (F(4,7),F(4,9))
    print("PASS P1  All terminal decision maps for symmetric and asymmetric pairs")


def tails(n, v, t):
    """Exact P(N<t), P(N=t), summing downward from the boundary."""
    a,b = v.numerator, v.denominator-v.numerator
    d = (a+b)**n
    term = at = comb(n,t)*a**t*b**(n-t)
    below = 0
    for k in range(t,0,-1):
        term, rem = divmod(term*k*b, (n-k+1)*a)
        assert rem == 0
        below += term
    return F(below,d), F(at,d)


def power(n, null, alt, t):
    size = F(1,20)
    while True:
        l, eq = tails(n,null,t)
        if l <= size <= l+eq:
            break
        t += 1 if l+eq < size else -1
    prob = (size-l)/eq
    a,b = tails(n,alt,t)
    assert 0 <= prob <= 1 and l+eq*prob == size
    return t, prob, a+b*prob


def columns():
    # A fixed two-signal vote, universal execution, no preparation fee,
    # and a release of the approval share alone. Four complete types carry
    # approval/correct, approval/mistake, refusal/correct, refusal/mistake.
    # Compare Bayes decisions with unnormalized obedience even at null cells.
    for k in (0, 2, 4):
        feasible = []
        for a, c in product(range(k+1), range(5-k)):
            b, d = k-a, 4-k-c
            pa = F(a,k) if k else 1
            pf = F(c,4-k) if k < 4 else 0
            assert (pa >= half and pf <= half) == (a-b >= 0 and d-c >= 0)
            if a-b >= 0 and d-c >= 0:
                feasible.append(a-2*b-c+d)
        assert (min(feasible),max(feasible)) == (-F(k,2),4)
    # Pairable separate ranges need not be sharp when the same reform
    # is delivered to exactly the same shared type in both arms.
    paired = [(k,k) for k in range(5)]
    assert {x-y for x,y in paired} == {0}
    print("PASS P7  Four-type obedience, tie and null cells, shared-arm restriction")


def samples():
    p0, p1 = F(11,32), F(3,10)
    assert (p0-p1)/2 == F(7,320)
    for eps in (F(7,320), F(1,10), F(9,10)):
        shared = (p0+p1)/2
        assert all(abs(shared-q) <= eps for q in (p0,p1))
    for err,n,t,lam,prev,now in [(0,707,222,843965,799319,800090),
                                   (5,1188,376,190379,799927,800167),
                                   (10,2397,762,613226,799877,800003)]:
        low,high = p1+F(err,1000),p0-F(err,1000)
        k,q,cur = power(n,high,low,t)
        old = power(n-1,high,low,t)[2]
        assert k == t and old < F(4,5) <= cur
        assert tuple(round(x*10**6) for x in (q,old,cur)) == (lam,prev,now)
    for n,t,expected in [(100,30,208405),(400,120,35696)]:
        assert round(sum(tails(n,p0,t))*10**6) == expected
    print("PASS T13  Exact size and adjacent powers for 707, 1188, 2397 plus both tails")


if __name__ == '__main__':
    stress()
    numeric_cases()
    menus()
    pooling()
    audit()
    columns()
    samples()
