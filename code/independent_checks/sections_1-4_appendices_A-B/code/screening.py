"""Paper VIII, Section 4: fixed-rate control, the three reversals, the q=71/80 example and
Theorem 4 (many reversals) for n=1..10, all in exact rational arithmetic.
Run: python3 -I -B screening.py
"""
from fractions import Fraction as Fr

F = Fr
fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


eta = F('.7')
qs = lambda a, b: eta * b / ((1 - eta) * a + eta * b)

# fixed-rate control
G, L, q = 1, 2, F('.75')
for nm, tp, tm, cd, up, wf in [("direct", F('.9'), F('.8'), F('.675'), F('.875'), F('.275')),
                                 ("reviewed", F('.7'), F('.1'), F('.525'), F('.55'), F('.475'))]:
    check(f"control {nm}", (q * tp, q * tp + (1 - q) * tm, q * G * tp - (1 - q) * L * tm), (cd, up, wf))
check("review sacrifices/avoids/gain",
      (q * (F('.9') - F('.7')), (1 - q) * (F('.8') - F('.1')), F('.475') - F('.275')),
      (F('.15'), F('.175'), F('.2')))
for qq in [Fr(k, 64) for k in range(65)]:
    assert qq * (F('.7') - F('.9')) - (1 - qq) * 2 * (F('.1') - F('.8')) == F('1.4') - F('1.6') * qq
check("fixed-rate zero", F('1.4') / F('1.6'), Fr(7, 8))

# three reversals
cells = {'S': (14, 2), 'I1': (3, 10), 'I2': (1, 4), 'C': (1, 3)}
check("column sums", (sum(a for a, b in cells.values()), sum(b for a, b in cells.values())), (19, 19))
check("approval thresholds", tuple(qs(*cells[k]) for k in ('S', 'I1', 'I2', 'C')),
      (Fr(1, 4), Fr(70, 79), Fr(28, 31), Fr(7, 8)))
check("pooled threshold", qs(18, 16), Fr(56, 83))
d = Fr(19, 20)


def value(q, labels):
    """labels: list of (a,b) count cells visible to the official; approves when q>=q_s."""
    tot = Fr(0); tp = tm = Fr(0)
    for a, b in labels:
        if q >= qs(a, b):
            tot += (q * a - 2 * (1 - q) * b) / 19 * d
            tp += Fr(a, 19) * d; tm += Fr(b, 19) * d
    return tot, tp, tm


direct = [(18, 16), (1, 3)]
public = [(14, 2), (3, 10), (1, 4), (1, 3)]
check("direct rates at .75", value(F('.75'), direct)[1:], (F('.9'), F('.8')))
check("public rates at .75", value(F('.75'), public)[1:], (F('.7'), F('.1')))


def diff_formula(q):
    if q < Fr(1, 4): return Fr(0)
    if q < Fr(56, 83): return F('.9') * q - F('.2')
    if q < Fr(70, 79): return F('1.4') - F('1.6') * q
    if q < Fr(28, 31): return F('.4') - F('.45') * q
    return Fr(0)


pts = sorted(set([Fr(k, 2000) for k in range(2001)] + [Fr(1, 4), Fr(56, 83), Fr(70, 79), Fr(28, 31), Fr(7, 8), Fr(8, 9)]))
ok = all(max(Fr(0), value(p, public)[0]) - max(Fr(0), value(p, direct)[0]) == diff_formula(p) for p in pts)
check("piecewise V_public - V_direct on a grid of 2000 points and all breakpoints", ok, True)
check("sign changes", (diff_formula(Fr(7, 8) + Fr(1, 10 ** 6)) < 0, diff_formula(Fr(70, 79)) > 0,
                       diff_formula(Fr(8, 9) + Fr(1, 10 ** 6)) < 0, Fr(70, 79) < Fr(8, 9) < Fr(28, 31)),
      (True, True, True, True))
check("approved cells socially positive", eta > Fr(2, 3), True)
q = Fr(71, 80)
check("q=71/80 invisible review", value(q, direct)[0], F('.629375'))
check("q=71/80 public", value(q, public)[0], F('.63'))
check("q=71/80 binding (Strong only)", value(q, [(14, 2)])[0], F('.59875'))


# Theorem 4
def construct(n):
    w8 = [Fr(1, 8 ** i) for i in range(n)]
    b = [F('.7') * x / sum(w8) for x in w8]
    w2 = [Fr(1, 2 ** i) for i in range(n)]
    r1 = F('.2') / sum(bi * wi for bi, wi in zip(b, w2))
    r = [r1 * wi for wi in w2]
    a = [bi * ri for bi, ri in zip(b, r)]
    return a, b, r


def V(q, labels):
    """labels: list of lists of effective-mass cells (a,b) (already times d); approval iff
    posterior >= .7, i.e. q a >= (7/3)(1-q) b.  Returns welfare with abstention."""
    tot = Fr(0)
    for cellset in labels:
        for a, b in cellset:
            if q * a * 3 >= 7 * (1 - q) * b:
                tot += q * a - 2 * (1 - q) * b
    return max(Fr(0), tot)


def sign(x):
    return (x > 0) - (x < 0)


for n in range(1, 11):
    a, b, r = construct(n)
    assert sum(a) == F('.2') and sum(b) == F('.7')
    assert r[0] <= Fr(16, 49) < Fr(1, 3)
    priv = [[(a[i] + b[i], b[i] + b[i] / 7)] for i in range(n)] + [[(F('.05'), F('.15'))]]
    pub = [[(a[i], b[i]), (b[i], b[i] / 7)] for i in range(n)] + [[(F('.05'), F('.15'))]]
    colsum = (sum(a) + sum(b) + F('.05'), sum(b) + sum(b) / 7 + F('.15'))
    assert colsum == (F('.95'), F('.95'))
    # rates at .75
    def rates(labels, q):
        tp = tm = Fr(0)
        for cs in labels:
            for x, y in cs:
                if q * x * 3 >= 7 * (1 - q) * y:
                    tp += x; tm += y
        return tp, tm
    assert rates(priv, F('.75')) == (F('.9'), F('.8')) and rates(pub, F('.75')) == (F('.7'), F('.1'))
    R = [sum(a[i:]) / sum(b[i:]) for i in range(n)]
    u = [2 / (2 + R[i]) for i in range(n)]
    s = [7 / (7 + 3 * r[i]) for i in range(n)]
    chain = [u[0]] + [x for i in range(n) for x in (s[i], u[i + 1] if i + 1 < n else None) if x is not None]
    assert u[0] == Fr(7, 8)
    assert all(chain[k] < chain[k + 1] for k in range(len(chain) - 1)), n
    # count strict sign changes of V_pub - V_priv on [.75,1] using breakpoints and midpoints
    bps = sorted(set([F('.75'), F(1)] + u + s + [Fr(7, 8)]))
    probe = []
    for k in range(len(bps) - 1):
        lo, hi = bps[k], bps[k + 1]
        probe += [lo, (2 * lo + hi) / 3, (lo + 2 * hi) / 3]
    probe.append(F(1))
    sg = [sign(V(p, pub) - V(p, priv)) for p in probe]
    nz = [x for x in sg if x != 0]
    changes = sum(1 for k in range(len(nz) - 1) if nz[k] != nz[k + 1])
    check(f"Theorem 4, n={n}: strict reversals on [.75,1]", changes, 2 * n - 1)

print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
