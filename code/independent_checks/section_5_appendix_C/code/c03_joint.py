"""Theorem 'When both offices are needed' (th:joint), the r=.8 box, the proof tables, the small-margin
accounting with Theorem option, and Figure 3's statement. Exact arithmetic."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('joint')
h = F(1, 2)
a = F('0.252376112')


def office(name, r, f=F(0), **extra):
    procs = []
    if name in ('A', 'AH'):
        procs.append(('P', {}))
    if name in ('H', 'AH'):
        procs.append(('Q', {'proc': 'public', 'r': r, 'f': f}))
    return Model(tuple(procs), **extra)


def V(name, r, f=F(0), pi=h, h_=2):
    return vmax(office(name, r, f).plans(h_, F(1)), pi)


l, u = F(42, 53), F(13, 16)
P = lambda r: F('0.4624901416') - F('0.2628886504') * r
T = lambda r: F('0.3509891184') - F('0.1660378656') * r
J = lambda r: F('0.3862348112') - F('0.1660378656') * r

t0 = time.time()
ck.eq('V_A (no r)', V('A', F(4, 5)), a)
print('time per solve', time.time() - t0)

# the r=.8 box
r8 = F(4, 5)
ck.eq('H at .8', V('H', r8), F('0.25217922128'))
ck.eq('AH at .8', V('AH', r8), F('0.25340451872'))
ck.eq('joint gain at .8', V('AH', r8) - max(a, V('H', r8)), F('0.00102840672'))
ck.eq('fee limit per reviewed pilot', 2 * (V('AH', r8) - a), F('0.00205681344'))

# formulas on a grid of (r,f) in [l,u] x [0,.17]
grid_r = [l, u, F(4, 5)] + [l + (u - l) * F(i, 7) for i in range(1, 7)]
grid_f = [F(0), F(1, 1000), F(2, 1000), F(3, 1000), F(1, 100), F(5, 100), F(17, 100)]
bad = 0
for r in grid_r:
    for f in grid_f:
        va = V('A', r, f)
        vh = V('H', r, f)
        vj = V('AH', r, f)
        wa = a
        wh = max(P(r) - f, T(r) - f / 2, F('0.1804'))
        wj = max(a, J(r) - f / 2)
        if (va, vh, vj) != (wa, wh, wj):
            bad += 1
            print('mismatch', r, f, float(va), float(vh), float(vj), float(wh), float(wj))
ck.true(f'V_A, V_H, V_AH formulas on {len(grid_r) * len(grid_f)} grid points (incl. both endpoints)', bad == 0)
c0 = F(27887229, 34591222)
ck.eq('J(c0) = a', J(c0), a)
# region of strict gains: both gains = V_AH - V_A and V_AH - max(V_A,V_H)
ok = True
for r in grid_r:
    for f in grid_f:
        vh = max(P(r) - f, T(r) - f / 2, F('0.1804'))
        vj = max(a, J(r) - f / 2)
        both = (vj - a > 0) and (vj - max(a, vh) > 0)
        claim = (l <= r < c0) and (f < 2 * (J(r) - a))
        zero = (vj - a == 0) and (vj - max(a, vh) == 0)
        if both != claim or (not both and not zero):
            ok = False
            print('region mismatch', r, f)
ck.true('strict region and zero elsewhere (on the grid, from the exact formulas)', ok)
ck.true('P(r)<J(r) and T(r)<a at both endpoints', P(l) < J(l) and P(u) < J(u) and T(l) < a and T(u) < a)
# H ties: is H ever above A in the rectangle? (V_H > a would contradict "both gains zero elsewhere"?)
# note: P(l) > a, so H beats A near l at f=0 (consistent with Theorem global, b0 > l); Delta_best stays >= 0 because P-a <= 2(J-a)
ck.true('P(r)-a <= 2(J(r)-a) at both endpoints (no negative Delta_best)', P(l) - a <= 2 * (J(l) - a) and P(u) - a <= 2 * (J(u) - a))
print('P(l)-a =', fmt(P(l) - a, 9), ' P(u)-a =', fmt(P(u) - a, 9))

# public votes on [l,u]
def votes(proc, r):
    out = {}
    for th in (0, 1):
        cells = {}
        for s, c, m in SIG[th]:
            cells.setdefault(s, {})[c] = F(m, 100)
        row = {}
        for y in (1, 0):
            vs = []
            for s in ('S', 'I', 'L'):
                g, b = cells[s][1], cells[s][0]
                l1 = r if y == 1 else 1 - r
                l0 = r if y == 0 else 1 - r
                vs.append(vote(g * l1 / (g * l1 + b * l0), F(0)))
            row[y] = ''.join(vs)
        out[th] = row
    return out
for r in (l, (l + u) / 2, u):
    vt = votes('public', r)
    ck.eq(f'public votes at r={r}', (vt[0][1], vt[0][0], vt[1][1], vt[1][0]), ('AAA', 'MNN', 'AAN', 'ANN'))
ck.true('vote change just below l and just above u', votes('public', l - F(1, 10**6))[0][1] != 'AAA' and votes('public', u + F(1, 10**6))[1][0] != 'ANN')

# table after L at r=.8 (one date, k=.96)
M8 = office('AH', r8)
post = {'Positive': F(62, 100), 'Negative': F(38, 100)}
want = {'Positive': ('0.230400', '0.211184', '0.171184', '0.3008913856', '0.25698149824'),
        'Negative': ('0.230400', '0.211184', '0.171184', '0.1960183744', '0.30591765184')}
for nm, pp in post.items():
    k1 = D
    got = (k1 * abs(2 * pp - 1),
           vmax(M8.plans(1, k1, 1, 1, None, only=('Da',)), pp),
           vmax(M8.plans(1, k1, 1, 1, None, only=('L',)), pp),
           vmax(M8.plans(1, k1, 1, 1, None, only=('P',)), pp),
           vmax(M8.plans(1, k1, 1, 1, None, only=('Q',)), pp))
    for lab, g, w in zip(('stop', 'audit', 'repeat L', 'plain', 'public'), got, want[nm]):
        ck.eq(f'after L {nm}: {lab}', g, F(w))
# public value on a positive reading at l,u ; negative reading line
for r, w in ((l, '0.257675056'), (u, '0.2558327932')):
    Mx = office('H', r)
    ck.eq(f'public after positive L at r={r}', vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(62, 100)), F(w), tol=F(1, 10**10))
for r in (l, u, r8):
    Mx = office('H', r)
    ck.eq(f'public after negative L at r={r}', vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(38, 100)), F('0.5715782368') - F('0.3320757312') * r)
    ck.true(f'plain after positive L beats public at r={r}', vmax(office('AH', r).plans(1, D, 1, 1, None, only=('P',)), F(62, 100)) > vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(62, 100)))
# J(r): average of plain(+) and public(-), minus .05
for r in (l, u, r8):
    Mx = office('AH', r)
    jr = h * vmax(Mx.plans(1, D, 1, 1, None, only=('P',)), F(62, 100)) + h * vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(38, 100)) - F(5, 100)
    ck.eq(f'J({r}) from its definition', jr, J(r))
    tr = h * D * abs(2 * F(62, 100) - 1) + h * vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(38, 100)) - F(5, 100)
    ck.eq(f'T({r}) from its definition', tr, T(r))
    pr = vmax(office('H', r).plans(2, F(1), only=('Q',)), h)
    ck.eq(f'P({r}) = immediate public pilot', pr, P(r))

# accounting for the small margin (Theorem option at r=.8, f=0, policy: L then pilot on both readings)
Mx = office('AH', r8)
Xp = vmax(Mx.plans(1, D, 1, 1, None, only=('P',)), F(62, 100))
Xn = vmax(Mx.plans(1, D, 1, 1, None, only=('P',)), F(38, 100))
Yp = vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(62, 100))
Yn = vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(38, 100))
EX, EY = h * (Xp + Xn), h * (Yp + Yn)
ck.eq('mean plain pilot value', EX, F('0.24845488'))
ck.eq('mean public pilot value', EY, F('0.28144957504'))
C = min(h * (max(Xp - Yp, 0) + max(Xn - Yn, 0)), h * (max(Yp - Xp, 0) + max(Yn - Xn, 0)))
ck.eq('advantage of switching C_mu', C, F('0.02195494368'))
Mmu = F(-5, 100) + max(EX, EY)
Mstar = max(a, V('H', r8))
ck.eq('M* - M_mu', Mstar - Mmu, F('0.02092653696'))
ck.eq('net gain', C - (Mstar - Mmu), F('0.00102840672'))

# excluding other plans: audit-first values
for nm, r in (('l', l), ('u', u)):
    vah = vmax(office('AH', r).plans(2, F(1), only=('Da',)), h)
    vh = vmax(office('H', r).plans(2, F(1), only=('Da',)), h)
    print(f'audit first at {nm}: AH {fmt(vah, 9)}  H {fmt(vh, 9)}')
    ck.true(f'audit-first AH <= .233877 at {nm}', vah <= F('0.233877'))
    ck.true(f'audit-first H <= .205425 at {nm}', vh <= F('0.205425'))
# public pilot values after the audit (one date)
want = {(F(4, 7), l): '0.192840203', (F(4, 7), u): '0.190675249', (F(4, 9), l): '0.232989726', (F(4, 9), u): '0.224474007'}
for (pp, r), w in want.items():
    v = vmax(office('H', r).plans(1, D, 1, 1, None, only=('Q',)), pp)
    ck.eq(f'public after audit post={pp} r={r}', v, F(w), tol=F(5, 10**10))
for pp in (F(4, 7), F(4, 9)):
    nonpilot = max(D * abs(2 * pp - 1), vmax(office('A', l).plans(1, D, 0, 1, None, only=('L',)), pp), vmax(office('A', l).plans(1, D, 0, 1, None, only=('Da',)), pp))
    ck.eq(f'best nonpilot after audit post={pp}', nonpilot, F('0.171184'))
# public-first plan table claims: H's gross advantage over stopping after positive L at most .027276, negative at least .07136
for r in (l, u):
    Mx = office('H', r)
    gp = vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(62, 100)) - D * F(24, 100)
    gn = vmax(Mx.plans(1, D, 1, 1, None, only=('Q',)), F(38, 100)) - D * F(24, 100)
    print(f'r={r}: public gross advantage after +L {fmt(gp, 6)}, after -L {fmt(gn, 6)}')
    ck.true(f'positive-reading advantage <= .027276 at r={r}', gp <= F('0.027276'))
    ck.true(f'negative-reading advantage >= .07136 at r={r}', gn >= F('0.07136'))
# AH stopping on the negative reading
ck.eq('AH: L, plain on +, stop on -', h * Xp + h * D * F(24, 100) - F(5, 100), F('0.2156456928'))

# finer fee grid (35 values of f in [0,.17]) at three accuracies: each office value is convex piecewise
# affine in f, so we test every value of a fine grid against the formulas
ok = True
for r in (l, F(4, 5), u):
    for i in range(35):
        f = F(17, 100) * F(i, 34) if i % 2 else F(i, 6800)
        wh = max(P(r) - f, T(r) - f / 2, F('0.1804'))
        wj = max(a, J(r) - f / 2)
        if (V('H', r, f), V('AH', r, f)) != (wh, wj):
            ok = False
            print('fine grid mismatch', r, f)
ck.true('V_H and V_AH formulas on a fine fee grid at r = l, .8, u', ok)

# Figure 3: fees above .005 always leave the plain pilot optimal on [l,u]
ck.true('max of 2[J(r)-a] on [l,u] is below .005', 2 * (J(l) - a) < F(5, 1000))
print('2[J(l)-a] =', fmt(2 * (J(l) - a), 9))
ck.finish()
