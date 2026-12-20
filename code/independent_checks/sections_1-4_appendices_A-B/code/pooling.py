"""Paper VIII, Appendix A.3: the pooled refusal audit example (Corollary 1).

Stratum 1 (weight .60): coarse release of Section 3.3 with V_2 payoffs.
Stratum 2 (weight .40): V_1.5 payoffs (G=H=K=.5, L=1), same margins and fee,
(u,z,e)=(.50,.30,.05), [l,h]=[.50,.70], (d1,d0,f1,f0)=(.18,.04,.02,.30).
The program builds each conditional lower bound phi_g from Theorem 2, solves the pooled
problem min .6 phi_1(r1)+.4 phi_2(r2) s.t. .6 r1+.4 r2<=U exactly (the objective is
piecewise linear, so the optimum is at a breakpoint of the one-dimensional reduction)
and compares with the greedy rule of the corollary and with every printed number.
Run: python3 -I -B pooling.py
"""
from fractions import Fraction as Fr

F = Fr
fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


def mk(G, H, K, L, u, z, e, l, h, d1, d0, f1, f0, c=F('.05'), tA=F('.75'), tF=F('.65')):
    return dict(G=G, H=H, K=K, L=L, u=u, b=1 - u, z=z, e=e, l=l, h=h, d1=d1, d0=d0, f1=f1, f0=f0, c=c, tA=tA, tF=tF)


def theory(R):
    u, b = R['u'], R['b']
    i = max(R['z'] - R['e'], R['d1'] + R['d0']); j = min(u, R['z'] + R['e'])
    jm = R['f1']; jp = min(b - R['f0'], R['tF'] * b)
    wm = max(R['tA'] * u, R['d1'], R['l'] - jp); wp = min(u - R['d0'], R['h'] - jm)
    G, L, H, K = R['G'], R['L'], R['H'], R['K']
    C0 = K * b - R['c']; M = H + K
    Wf = lambda a, x, r: (G + L) * x - L * a + C0 - M * r
    clip = lambda v: min(j, max(i, v))
    aL = clip(u + R['d1'] - wm); xL = max(R['d1'], aL + wm - u); rL = min(jp, R['h'] - wm)
    aU = clip(R['d0'] + wp); xU = min(aU - R['d0'], wp); rU = max(jm, R['l'] - wp)
    gam = max(R['tA'] * u, R['d1']); eta = u - R['d0']
    Rset = (max(jm, R['l'] - eta), min(jp, R['h'] - gam))
    lines = [((G + L) * R['d1'] - L * j, 0), (G * R['d1'] - L * u, L), (G * i - (G + L) * u, G + L)]
    f = lambda w: max(bs + ms * w for bs, ms in lines)
    phi = lambda r: C0 - M * r + f(max(gam, R['l'] - r))
    return (Wf(aL, xL, rL), Wf(aU, xU, rU)), Rset, phi


S1 = mk(F(1), F(1), F(1), F(2), F('.6'), F('.4'), F('.1'), F('.6'), F('.8'), F('.2'), F('.05'), F(0), F(0))
S2 = mk(F('.5'), F('.5'), F('.5'), F(1), F('.5'), F('.3'), F('.05'), F('.5'), F('.7'), F('.18'), F('.04'), F('.02'), F('.3'))
(lo1, hi1), R1, phi1 = theory(S1)
(lo2, hi2), R2, phi2 = theory(S2)
check("stratum 2 interval", (lo2, hi2), (F('-.035'), F('.275')))
check("combined interval", (F('.6') * lo1 + F('.4') * lo2, F('.6') * hi1 + F('.4') * hi2), (F('-.176'), F('.47')))
check("separate caps certify", F('.6') * phi1(F('.12')) + F('.4') * phi2(min(F('.2'), R2[1])), F('.028'))
check("pooled U", F('.6') * F('.12') + F('.4') * F('.2'), F('.152'))
check("stratum ranges", (R1, R2), ((F('.05'), F('.26')), (F('.04'), F('.2'))))

# exact breakpoints of phi_g: r = l - gamma and r = l - w* for every crossing w* of two of
# the three lines of f; keep the candidates inside R where the slope really changes.
def breaks(R, phi, Rset):
    G, L, u = R['G'], R['L'], R['u']
    i = max(R['z'] - R['e'], R['d1'] + R['d0']); j = min(u, R['z'] + R['e'])
    lines = [((G + L) * R['d1'] - L * j, 0), (G * R['d1'] - L * u, L), (G * i - (G + L) * u, G + L)]
    gam = max(R['tA'] * u, R['d1'])
    cand = {Rset[0], Rset[1], R['l'] - gam}
    for p in range(3):
        for q in range(p + 1, 3):
            (bp, mp), (bq, mq) = lines[p], lines[q]
            if mp != mq:
                cand.add(R['l'] - (bq - bp) / (mp - mq))
    cand = sorted(x for x in cand if Rset[0] <= x <= Rset[1])
    eps = Fr(1, 10 ** 9)
    out = [Rset[0]]
    for x in cand[1:-1]:
        left = (phi(x) - phi(x - eps)) / eps; right = (phi(x + eps) - phi(x)) / eps
        if left != right:
            out.append(x)
    out.append(Rset[1])
    sl = [(phi(out[k + 1]) - phi(out[k])) / (out[k + 1] - out[k]) for k in range(len(out) - 1)]
    return out, sl
b1, s1 = breaks(S1, phi1, R1)
b2, s2 = breaks(S2, phi2, R2)
print("     phi1 breakpoints", [str(x) for x in b1], "slopes", [str(x) for x in s1])
print("     phi2 breakpoints", [str(x) for x in b2], "slopes", [str(x) for x in s2])


def pooled_min(U):
    """exact: minimise over r1 in R1 with r2 = min(R2 max, (U-.6 r1)/.4) (phi decreasing,
    so the cap binds unless r2 hits its max).  Objective piecewise linear in r1: check
    all candidate breakpoints."""
    cands = set(b1)
    for x in b2:
        cands.add((U - F('.4') * x) / F('.6'))
    best = None; arg = None
    for r1 in cands:
        if not (R1[0] <= r1 <= R1[1]):
            continue
        r2 = (U - F('.6') * r1) / F('.4')
        if r2 < R2[0]:
            continue
        r2 = min(r2, R2[1])
        v = F('.6') * phi1(r1) + F('.4') * phi2(r2)
        if best is None or v < best:
            best, arg = v, (r1, r2)
    return best, arg


for U, want in zip(['.046', '.076', '.106', '.118', '.184', '.206', '.236'],
                   ['.330', '.180', '.060', '.030', '-.102', '-.146', '-.176']):
    check(f"pooled least welfare at U={U}", pooled_min(F(U))[0], F(want))
v, arg = pooled_min(F('.152'))
check("pooled minimum at .152", v, F('-.038'))
check("attained at (r1,r2)=(.17,.125)", F('.6') * phi1(F('.17')) + F('.4') * phi2(F('.125')), F('-.038'))
# slope -2 throughout [.118,.206]
pts = [F('.118') + Fr(k, 1000) for k in range(0, 89)]
sl = {(pooled_min(pts[k + 1])[0] - pooled_min(pts[k])[0]) / Fr(1, 1000) for k in range(len(pts) - 1)}
check("slope on [.118,.206]", sl, {F(-2)})
# greatest safe pooled cap
lo, hi = F('.046'), F('.236')
for _ in range(80):
    mid = (lo + hi) / 2
    if pooled_min(mid)[0] >= 0:
        lo = mid
    else:
        hi = mid
# exact: on the segment containing the root the value is linear
safe = F('.118') + F('.030') / 2
check("greatest safe pooled cap", (pooled_min(safe)[0], round(float(lo), 6)), (F(0), 0.133))


# greedy rule of the corollary
def greedy(U):
    segs = []
    for w, bp, phi in [(F('.6'), b1, phi1), (F('.4'), b2, phi2)]:
        for k in range(len(bp) - 1):
            l = bp[k + 1] - bp[k]
            m = -(phi(bp[k + 1]) - phi(bp[k])) / l
            segs.append((m, w, l, k))
    base = F('.6') * phi1(R1[0]) + F('.4') * phi2(R2[0])
    cap = U - F('.6') * R1[0] - F('.4') * R2[0]
    val = base
    for m, w, l, k in sorted(segs, key=lambda s: (-s[0], s[3])):
        use = min(cap, w * l)
        val -= m * use
        cap -= use
        if cap <= 0:
            break
    return val
for U in [F('.046') + Fr(k, 1000) for k in range(0, 191)]:
    assert greedy(U) == pooled_min(U)[0], U
print("ok   greedy allocation equals the exact pooled minimum for every cap on a 1/1000 grid")
print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
