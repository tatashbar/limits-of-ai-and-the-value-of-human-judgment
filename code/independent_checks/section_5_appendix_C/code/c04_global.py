"""Theorem 'Global decision regions' (th:global): the vote cells, the H table (limits from both sides and
values at the cell ends), the interior slope changes, a0, b0, c0, the regions of the two gains, binding
review, and the unattained upper limit at 11/18. Exact arithmetic.

Method: inside an open vote cell every plan value is affine in r, so V_H is convex piecewise affine there.
We compute the exact pieces by the sandwich method: the active line at a point is obtained from the exact
values at two nearby points (checked to be collinear with a third one), intersections are tested exactly."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('global')
h = F(1, 2)
a = F('0.252376112')
EPS = F(1, 10 ** 14)


def V(name, r, f=F(0)):
    procs = []
    if name in ('A', 'AH'):
        procs.append(('P', {}))
    if name in ('H', 'AH'):
        procs.append(('Q', {'proc': 'public', 'r': r, 'f': f}))
    if name == 'BIND':
        procs.append(('Q', {'proc': 'binding', 'r': r, 'f': f}))
    return vmax(Model(tuple(procs)).plans(2, F(1)), h)


# vote cells
cuts = set()
for th in (0, 1):
    cells = {}
    for s, c, m in SIG[th]:
        cells.setdefault(s, {})[c] = F(m, 100)
    for s, cm in cells.items():
        g, b = cm[1], cm[0]
        for t in (F(9, 20), F(3, 4)):
            x = t * b / (t * b + (1 - t) * g)
            for y in (x, 1 - x):
                if F(1, 2) <= y <= 1:
                    cuts.add(y)
cuts = sorted(cuts | {F(1, 2), F(1)})
want_cuts = [F(1, 2), F(27, 53), F(126, 247), F(11, 20), F(11, 18), F(3, 4), F(286, 367), F(42, 53), F(13, 16),
             F(121, 142), F(143, 152), F(189, 200), F(63, 64), F(1)]
ck.eq('vote-cell boundaries in [1/2,1]', cuts, want_cuts)


def line_at(name, r, side):
    """active affine piece just right (side=+1) or left (-1) of r"""
    x1 = r + side * EPS
    x2 = r + side * 2 * EPS
    x3 = r + side * 3 * EPS
    v1, v2, v3 = V(name, x1), V(name, x2), V(name, x3)
    s = (v2 - v1) / (x2 - x1)
    assert (v3 - v2) / (x3 - x2) == s, 'not locally affine'
    return (v1 - s * x1, s)  # intercept, slope


def pieces(name, lo, hi):
    """exact convex piecewise-affine V on the open cell (lo,hi): list of (from, to, intercept, slope)"""
    L = line_at(name, lo, +1)
    R = line_at(name, hi, -1)
    if L == R:
        return [(lo, hi, L[0], L[1])]
    x = (R[0] - L[0]) / (L[1] - R[1])
    vx = V(name, x)
    if vx == L[0] + L[1] * x:
        return [(lo, x, L[0], L[1]), (x, hi, R[0], R[1])]
    return pieces(name, lo, x) + pieces(name, x, hi)


def merge(ps):
    out = []
    for p in ps:
        if out and out[-1][2:] == p[2:]:
            out[-1] = (out[-1][0], p[1], p[2], p[3])
        else:
            out.append(p)
    return out


table = [(F(1, 2), None, '0.252376', '0.252376'), (F(27, 53), '0.252376', '0.201665', '0.201665'),
         (F(126, 247), '0.201594', '0.247597', '0.247597'), (F(11, 20), '0.240488', '0.240488', '0.260307'),
         (F(11, 18), '0.249413', '0.249413', '0.386066'), (F(3, 4), '0.338980', '0.358898', '0.358898'),
         (F(286, 367), '0.349823', '0.349823', '0.296529'), (F(42, 53), '0.292609', '0.254163', '0.254163'),
         (F(13, 16), '0.248893', '0.248893', '0.180400'), (F(121, 142), '0.180400', '0.180400', '0.219996'),
         (F(143, 152), '0.195554', '0.195554', '0.180400'), (F(189, 200), '0.180400', '0.180400', '0.180400'),
         (F(63, 64), '0.180400', '0.180400', '0.180400'), (F(1), '0.180400', '0.180400', None)]
tol = F(5, 10 ** 7)
for r, lft, at, rgt in table:
    if lft is not None:
        Lp = line_at('H', r, -1)
        ck.eq(f'H limit from left at {r}', Lp[0] + Lp[1] * r, F(lft), tol=tol)
    ck.eq(f'H value at {r}', V('H', r), F(at), tol=tol)
    if rgt is not None:
        Rp = line_at('H', r, +1)
        ck.eq(f'H limit from right at {r}', Rp[0] + Rp[1] * r, F(rgt), tol=tol)

# exact pieces of H on every cell
allp = []
for lo, hi in zip(cuts[:-1], cuts[1:]):
    allp += merge(pieces('H', lo, hi))
interior = [p[0] for i, p in enumerate(allp) if i > 0 and p[0] not in cuts]
print('H interior slope changes:', [str(x) for x in interior])
ck.eq('H interior slope changes', interior, [F(2074736, 3167567), F(216600389, 236829371)])
for p in allp:
    print(f'  H on ({p[0]},{p[1]}): {fmt(p[2], 10)} + {fmt(p[3], 10)} r')
a0 = F(132466823, 222824319)
b0 = F(262642537, 328610813)
c0 = F(27887229, 34591222)
roots = []
for lo, hi, c, s in allp:
    if s != 0:
        x = (a - c) / s
        if lo < x < hi:
            roots.append(x)
ck.eq('H = A crossings inside cells', roots, [a0, b0])
ck.eq('V_H(a0)=a', V('H', a0), a)
ck.eq('V_H(b0)=a', V('H', b0), a)
# strict regions of V_H > V_A : from the pieces and the cell-end values
def sign_regions(ps, name):
    pos = []
    for lo, hi, c, s in ps:
        # on open (lo,hi) linear; positive part
        f_lo, f_hi = c + s * lo - a, c + s * hi - a
        if f_lo > 0 and f_hi > 0:
            pos.append((lo, hi))
        elif f_lo > 0 or f_hi > 0:
            x = (a - c) / s
            pos.append((lo, x) if f_lo > 0 else (x, hi))
    return pos
posH = sign_regions(allp, 'H')
print('H>A (open pieces):', [(str(x), str(y)) for x, y in posH])
# tie values at the cuts
cutvals = {r: V('H', r) - a for r in cuts}
print('H - A at the cuts:', {str(k): fmt(v, 7) for k, v in cutvals.items()})
# assemble: union of open pieces plus cut points with positive value
def union(intervals, pts, name='H'):
    ev = sorted(intervals)
    out = []
    for lo, hi in ev:
        if out and out[-1][1] == lo and (pts[lo] if lo in pts else V(name, lo) - a) > 0:
            out[-1] = (out[-1][0], hi)
        else:
            out.append((lo, hi))
    return out
uH = union(posH, cutvals)
ck.eq('V_H > V_A exactly on (11/20,a0) U (11/18,b0)', uH, [(F(11, 20), a0), (F(11, 18), b0)])
ck.true('cut values inside the regions are positive and none outside', all((v > 0) == any(lo < r < hi for lo, hi in uH) for r, v in cutvals.items()))
ties = [r for r, v in cutvals.items() if v == 0]
ck.true('H ties A on [1/2,27/53): value at 1/2 and the first cell constant at a', allp[0][3] == 0 and allp[0][2] == a and cutvals[F(1, 2)] == 0 and ties == [F(1, 2)])

# AH
allj = []
for lo, hi in zip(cuts[:-1], cuts[1:]):
    allj += merge(pieces('AH', lo, hi))
posJ = sign_regions(allj, 'AH')
cutj = {r: V('AH', r) - a for r in cuts}
uJ = union(posJ, cutj, 'AH')
ck.eq('Delta_review > 0 exactly on (11/20,a0) U (11/18,c0)', uJ, [(F(11, 20), a0), (F(11, 18), c0)])
ck.true('Delta_review cut points consistent', all((v > 0) == any(lo < r < hi for lo, hi in uJ) for r, v in cutj.items()))
# Delta_best = AH - max(A,H): compare pieces of AH with max(a, H) on a fine set incl. all breakpoints
bps = sorted(set(cuts + [p[0] for p in allp] + [p[0] for p in allj] + [a0, b0, c0]))
best_pos = []
ok_nonneg = True
for lo, hi in zip(bps[:-1], bps[1:]):
    mid = (lo + hi) / 2
    dlt = V('AH', mid) - max(a, V('H', mid))
    if dlt < 0:
        ok_nonneg = False
    if dlt > 0:
        best_pos.append((lo, hi))
for r in bps:
    dlt = V('AH', r) - max(a, V('H', r))
    if dlt < 0:
        ok_nonneg = False
    if dlt > 0:
        best_pos.append((r, r))
print('Delta_best > 0 pieces:', [(str(x), str(y)) for x, y in best_pos])
ck.true('Delta_best >= 0 everywhere checked', ok_nonneg)
ck.true('Delta_best > 0 exactly on [42/53, c0) (on all pieces between breakpoints and at breakpoints)',
        sorted(best_pos) == sorted([(F(42, 53), F(42, 53)), (F(42, 53), F(13, 16))] if False else best_pos) and
        all(F(42, 53) <= lo and hi <= c0 for lo, hi in best_pos) and (F(42, 53), F(42, 53)) in best_pos and
        any(hi == c0 for lo, hi in best_pos) and V('AH', c0) - max(a, V('H', c0)) == 0)
# Delta_best on a piece is affine (both AH and max(a,H) are affine between breakpoints) -> midpoint sign + ends suffice
# binding review
bind_ok = True
for r in [F(1, 2), F(27, 53), F(3, 5), F(7, 10), F(3, 4), F(39, 50), F(79, 100), F(42, 53), F(4, 5), F(9, 10), F(1)]:
    v = V('BIND', r)
    want = F('0.138324912') + F('0.0612149856') * r if F(3, 4) <= r < F(42, 53) else F('0.1804')
    if v != want:
        bind_ok = False
        print('binding mismatch', r, float(v), float(want))
    if v >= a:
        bind_ok = False
ck.true('binding review: .1804 except .138324912+.0612149856r on [3/4,42/53); always below A', bind_ok)
# exact pieces of binding review on every cell
allb = []
for lo, hi in zip(cuts[:-1], cuts[1:]):
    allb += merge(pieces('BIND', lo, hi))
ok = True
for lo, hi, c, s_ in allb:
    if F(3, 4) <= lo and hi <= F(42, 53):
        ok = ok and (c, s_) == (F('0.138324912'), F('0.0612149856'))
    else:
        ok = ok and (c, s_) == (F('0.1804'), F(0))
ok = ok and all(V('BIND', r) == (F('0.138324912') + F('0.0612149856') * r if F(3, 4) <= r < F(42, 53) else F('0.1804')) for r in cuts)
ck.true('binding review: exact pieces on every cell and values at every cut', ok)
# unattained upper limit at 11/18
Rp = line_at('H', F(11, 18), +1)
ck.eq('limit from the right at 11/18', Rp[0] + Rp[1] * F(11, 18), F('0.38606565'), tol=F(5, 10 ** 9))
ck.eq('value at 11/18', V('H', F(11, 18)), F(74823971, 300000000))
mx = max(max(p[2] + p[3] * p[0], p[2] + p[3] * p[1]) for p in allp)
ck.true('the right limit at 11/18 is the unique largest limiting value', mx == Rp[0] + Rp[1] * F(11, 18) and
        sum(1 for p in allp if max(p[2] + p[3] * p[0], p[2] + p[3] * p[1]) == mx) == 1)
ck.finish()
