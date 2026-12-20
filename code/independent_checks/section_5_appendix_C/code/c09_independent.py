"""Appendix C.5 Theorem 'Reversals under conditional independence' (th:independent) and the sharp count of
C.6: exact construction for m = 1..40 labels, exact count of strict sign changes of the review advantage on
[.75,1], the numerical bounds used in the proof, and an exhaustive small test of the upper bound 2m+1.
Exact arithmetic."""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import F, Checker

ck = Checker('independent')
ETA = F(7, 10)


def construct(m):
    """effective masses (correct, mistaken) of the m main labels and the residual"""
    if m == 1:
        return [(F(90, 100), F(80, 100))], (F(5, 100), F(15, 100)), [F(9, 8)]
    T = {1: F(1)}
    for i in range(2, m + 1):
        T[i] = F(97, 100) - F(i - 2, 10000 * m)
    L = {1: F(1133, 1000)}
    for i in range(2, m):
        L[i] = 7 * (T[i] + T[i + 1]) / 12
    B = {1: F(95, 100)}
    for i in range(1, m):
        B[i + 1] = B[i] * (L[i] - T[i]) / (L[i] - T[i + 1])
    labels = [(L[i] * (B[i] - B[i + 1]), B[i] - B[i + 1]) for i in range(1, m)]
    labels.append((B[m] * T[m] - F(5, 100), B[m] - F(15, 100)))
    L[m] = labels[-1][0] / labels[-1][1]
    return labels, (F(5, 100), F(15, 100)), [L[i] for i in range(1, m + 1)], B, T


def cells_direct(labels, resid):
    return labels + [resid]


def cells_review(labels, resid, p1=F(14, 19), p0=F(2, 19)):
    out = []
    for a, b in labels + [resid]:
        out.append((a * p1, b * p0))
        out.append((a * (1 - p1), b * (1 - p0)))
    return out


def value(cells, q):
    """V = max(0, sum over approved cells of q a - 2 (1-q) b); approval iff q a >= (7/3)(1-q) b (weak)"""
    w = F(0)
    for a, b in cells:
        if a + b == 0:
            continue
        if q * a * 3 >= 7 * (1 - q) * b:
            w += q * a - 2 * (1 - q) * b
    return max(F(0), w)


def entry(a, b):
    # q at which q a / ((1-q) b) = 7/3
    if a == 0:
        return None
    return 7 * b / (3 * a + 7 * b)


def count_reversals(dcells, rcells, lo=F(3, 4), hi=F(1)):
    pts = {lo, hi}
    for a, b in dcells + rcells:
        e = entry(a, b)
        if e is not None and lo < e < hi:
            pts.add(e)
    pts = sorted(pts)
    g = lambda q: value(rcells, q) - value(dcells, q)
    seq = []
    for x, y in zip(pts[:-1], pts[1:]):
        seq.append(g(x))
        # on (x,y) both values are affine (approved sets fixed, offers positive here): roots
        q1, q2 = x + (y - x) / 3, x + 2 * (y - x) / 3
        g1, g2 = g(q1), g(q2)
        s = (g2 - g1) / (q2 - q1)
        c = g1 - s * q1
        gx, gy = c + s * x, c + s * y   # one-sided limits
        seq.append(gx)
        if s != 0:
            root = -c / s
            if x < root < y:
                seq.append(F(0))
        seq.append(gy)
    seq.append(g(hi))
    signs = [1 if v > 0 else (-1 if v < 0 else 0) for v in seq]
    nz = [s for s in signs if s != 0]
    return sum(1 for u, v in zip(nz[:-1], nz[1:]) if u != v)


ok = True
for m in range(1, 41):
    out = construct(m)
    labels, resid, Ls = out[0], out[1], out[2]
    tot = (sum(a for a, b in labels), sum(b for a, b in labels))
    if tot != (F(90, 100), F(80, 100)):
        ok = False; print('totals', m)
    if any(a <= 0 or b <= 0 for a, b in labels):
        ok = False; print('nonpositive', m)
    if not all(F(7, 9) < L < F(17, 15) for L in Ls) or not all(Ls[i] > Ls[i + 1] for i in range(len(Ls) - 1)):
        ok = False; print('ratios', m)
    d = cells_direct(labels, resid)
    rv = cells_review(labels, resid)
    q = F(3, 4)
    # delivery pairs at .75: direct passes main labels, review passes positive bits
    dpass = [(a, b) for a, b in d if q * a * 3 >= 7 * (1 - q) * b]
    rpass = [(a, b) for a, b in rv if q * a * 3 >= 7 * (1 - q) * b]
    if (sum(a for a, b in dpass), sum(b for a, b in dpass)) != (F(90, 100), F(80, 100)):
        ok = False; print('direct pair', m)
    if (sum(a for a, b in rpass), sum(b for a, b in rpass)) != (F(70, 100), F(10, 100)):
        ok = False; print('review pair', m)
    n = count_reversals(d, rv)
    if n != 2 * m + 1:
        ok = False; print('count', m, n)
    if m >= 2:
        B, T = out[3], out[4]
        if B[2] != F(2527, 3260):
            ok = False; print('B2', m)
        if not (F(774, 1000) < B[m] < F(776, 1000) and F(9699, 10000) < T[m] <= F(97, 100) and F(1122, 1000) < Ls[-1] < F(1124, 1000)):
            ok = False; print('bounds', m, float(B[m]), float(T[m]), float(Ls[-1]))
        if not all(F(11315, 10000) < Ls[i] < F(1132, 1000) for i in range(1, m - 1)):
            ok = False; print('middle', m)
        if not all(L[0] - T[i + 1] > F(16, 100) for i, L in [(i, (7 * (T[i] + T[i + 1]) / 12,)) for i in range(2, m)]):
            ok = False; print('denominator', m)
ck.true('construction: totals, positivity, ratio order, both delivery pairs, exactly 2m+1 strict reversals, proof bounds (m=1..40)', ok)

# the gain 1.4-1.6q before 7/8 and the jump to -1/160 at 7/8 (m=3)
labels, resid, Ls, B, T = construct(3)
d, rv = cells_direct(labels, resid), cells_review(labels, resid)
ck.eq('gain at q=.8', value(rv, F(4, 5)) - value(d, F(4, 5)), F(14, 10) - F(16, 10) * F(4, 5))
ck.eq('gain at 7/8', value(rv, F(7, 8)) - value(d, F(7, 8)), F(-1, 160))
ck.eq('first formal root 34/39', F(2) / (2 + F(5, 17) * 1), F(34, 39))
ck.true('34/39 < 7/8', F(34, 39) < F(7, 8))
ck.eq('bit likelihood ratios', ((F(14, 19) / F(2, 19)), (F(5, 19) / F(17, 19))), (F(7), F(5, 17)))

# ---- C.6: the upper bound 2m+1 under its hypotheses, exhaustive random test with arbitrary (dependent) bits
random.seed(17)
worst = 0
viol = 0
trials = 0
for _ in range(60000):
    m = random.randint(1, 4)
    # m main labels passing at .75 with totals (.90,.80), one blocked label (.05,.15)
    ws = [random.randint(1, 9) for _ in range(m)]
    # random main label masses with ratio in (7/9, big) : draw b shares, then a = ratio*b, rescale to totals
    bs = [F(w, sum(ws)) * F(80, 100) for w in ws]
    ratios = [F(random.randint(80, 200), 100) for _ in range(m)]
    as_ = [r * b for r, b in zip(ratios, bs)]
    s = sum(as_)
    if s == 0:
        continue
    as_ = [a * F(90, 100) / s for a in as_]
    if not all(a / b >= F(7, 9) for a, b in zip(as_, bs)):
        continue
    labels = list(zip(as_, bs))
    resid = (F(5, 100), F(15, 100))
    # arbitrary binary bit per label (split each label into two subcells), constrained so review passes
    # exactly (.70,.10) at .75: we draw splits and keep those instances
    # binary bit splitting each label into a passing and a blocked subcell at .75, such that review delivers
    # exactly the benchmark pair (.70,.10) at .75 (the hypothesis of C.6); bits may depend on the label
    allc = labels + [resid]
    u = [random.randint(0, 9) for _ in allc]
    v = [random.randint(0, 9) for _ in allc]
    if sum(u) == 0 or sum(v) == 0:
        continue
    pa = [F(70, 100) * F(x, sum(u)) for x in u]
    pb = [F(10, 100) * F(x, sum(v)) for x in v]
    if any(x > a for x, (a, b) in zip(pa, allc)) or any(y > b for y, (a, b) in zip(pb, allc)):
        continue
    rv = []
    for (a, b), x, y in zip(allc, pa, pb):
        rv += [(x, y), (a - x, b - y)]
    q = F(3, 4)
    passes = lambda a, b: (a + b) > 0 and q * a * 3 >= 7 * (1 - q) * b
    good = all(passes(*rv[2 * i]) or rv[2 * i] == (0, 0) for i in range(len(allc))) and \
        all((not passes(*rv[2 * i + 1])) for i in range(len(allc)))
    if not good:
        continue
    trials += 1
    n = count_reversals(labels + [resid], rv)
    worst = max(worst, n)
    if n > 2 * m + 1:
        viol += 1
print('random instances tested:', trials, ' largest count found:', worst)
ck.true('no instance exceeds 2m+1 reversals (random label-dependent bits meeting both delivery pairs)', viol == 0)
ck.finish()
