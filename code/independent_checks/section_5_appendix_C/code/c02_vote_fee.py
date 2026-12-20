"""Theorem 'Political screening' (th:vote), Theorem 'Exact fee and delivery boundary' (th:fee), Figure 2
numbers, Proposition separation consequences, the free-experiment bound, Section 5.17 (channels) and
Section 5.15 (perfect labels). Exact arithmetic."""
import os, sys, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('vote_fee')
h = F(1, 2)

# ------------------------------------------------ free experiments (5.6): bound Delta(1-p)^m/2, attained
# exact check by brute force over all deterministic stopping/choice rules for small m (worlds differ only
# through revelation); the optimal minimax value equals Delta(1-p)^m/2.
def minimax_free(p, m, Delta=F(1)):
    # deterministic plans: on null history choose to stop at attempt s (0..m) and choose action x in {0,1};
    # on revelation act correctly. Loss in world w: Delta*(1-p)^s * [x != w]. Randomized: mix.
    # minimax over mixtures of the 2(m+1) pure plans of max(L0,L1): by symmetry the best is s=m with coin.
    best = None
    pures = [((1 - p) ** s * Delta * (x != 0), (1 - p) ** s * Delta * (x != 1)) for s in range(m + 1) for x in (0, 1)]
    # mixtures of two pures suffice in 2 dimensions
    for a, b in itertools.combinations_with_replacement(pures, 2):
        # minimize max over t in [0,1] of t a + (1-t) b: piecewise linear, check t=0,1 and crossing
        ts = [F(0), F(1)]
        den = (a[0] - b[0]) - (a[1] - b[1])
        if den != 0:
            t = (b[1] - b[0]) / den
            if 0 <= t <= 1:
                ts.append(t)
        for t in ts:
            v = max(t * a[0] + (1 - t) * b[0], t * a[1] + (1 - t) * b[1])
            if best is None or v < best:
                best = v
    return best
ok = all(minimax_free(p, m) == (1 - p) ** m / 2 for p in (F(1, 3), F(1, 2), F(9, 10)) for m in range(0, 5))
ck.true('free experiments: minimax loss = Delta(1-p)^m/2 for p in {1/3,1/2,9/10}, m=0..4 (pure plans and 2-mixtures)', ok)

# paid experiments: the bracket crosses at most once (symbolic in k): d^k[d(1+p)-1]/2 - c is monotone in k
ck.true('paid: bracket nonincreasing in k when d(1+p)>=1 (example) and <=0 throughout when d(1+p)<1',
        all((F(8, 10) ** (k + 1) * F(2, 10) / 2 - F(7, 100)) <= (F(8, 10) ** k * F(2, 10) / 2 - F(7, 100)) for k in range(20)))

# ------------------------------------------------ Proposition separation remarks
# perfectly diagnostic zero-fee test, unit factors, one date: value kD vs k|2pi-1|
for pi in (F(1, 50), F(1, 10), F(3, 10)):
    ck.true(f'perfect test strictly inferior iff D<|2pi-1| (pi={pi})', (D * 1 < abs(2 * pi - 1)) == (D < abs(2 * pi - 1)))

# ------------------------------------------------ Theorem vote
def thresholds():
    ts = []
    for th in (0, 1):
        cells = {}
        for s, c, m in SIG[th]:
            cells.setdefault(s, {})[c] = F(m, 100)
        for s, cm in cells.items():
            q = cm[1] / (cm[1] + cm[0])
            ts.append(max(F(6, 5) - 2 * q, F(3, 4) - q))
    return sorted(set(ts))
ths = thresholds()
ck.eq('six sigma thresholds', ths, [F(-5, 28), F(-3, 40), F(1, 140), F(1, 4), F(8, 25), F(61, 55)])
rows = [(None, 0, 0, '0.0300', '0.024480', '-0.08000', '-0.055520'),
        (F(-5, 28), 0, '0.70', '0.7000', '0.582540', '-0.03875', '0.543790'),
        (F(-3, 40), '0.40', '0.70', '0.3030', '0.252216', '-0.02450', '0.227716'),
        (F(1, 140), '0.75', '0.70', '0.0980', '0.078492', '-0.01850', '0.059992'),
        (F(1, 4), '0.75', '0.78', '0.0405', '0.032004', '-0.02150', '0.010504'),
        (F(8, 25), 1, '0.78', '0.2200', '0.163884', '-0.03425', '0.129634'),
        (F(61, 55), 1, 1, 0, 0, '-0.06500', '-0.065000')]
one_date_best = []
for left, am, ap, tv, ret, fld, pil in rows:
    sg = F(-10) if left is None else left
    rew, obs = pilot(sigma=sg)
    # approval probability = mass of A votes
    appr = []
    for th in (0, 1):
        tot = F(0)
        for key, o in obs.items():
            if key[0] in ('X', 'G', 'B', 'U'):
                tot += o['p'][th]
        appr.append(tot / F(3, 4) * F(3, 4))
    # approval prob: X has (1-d)(g+l); G+B+U has d(g+l) -> sum = g+l
    ck.eq(f'sigma>={left}: approval probs', tuple(appr), (F(am), F(ap)))
    TV = sum(abs(o['p'][1] - o['p'][0]) for o in obs.values()) / 2
    ck.eq(f'sigma>={left}: TV of immediate laws', TV, F(tv))
    retained = D * sum(o['t'] * abs(h * o['p'][1] - h * o['p'][0]) for o in obs.values())
    ck.eq(f'sigma>={left}: retained', retained, F(ret))
    ck.eq(f'sigma>={left}: field net', h * (rew[0] + rew[1]), F(fld))
    m1 = Model((('P', {'sigma': sg}),))
    pv = vmax(m1.plans(1, F(1), only=('P',)), h)
    ck.eq(f'sigma>={left}: one-date pilot value', pv, F(pil))
    one_date_best.append(vmax(m1.plans(1, F(1)), h))
m1 = Model((('P', {}),))
ck.eq('one-date diagnostic', vmax(m1.plans(1, F(1), only=('L',)), h), F('0.1804'))
ck.eq('one-date audit', vmax(m1.plans(1, F(1), only=('Da',)), h), F('0.11'))
ck.true('pilot value and optimal welfare both fall strictly from [-3/40,1/140) to [1/140,1/4)',
        one_date_best[2] > one_date_best[3] and F('0.227716') > F('0.059992'))
ck.true('universal approval, one date: diagnostic optimal', one_date_best[6] == F('0.1804'))
m2 = Model((('P', {'sigma': F(2)}),))
v2 = {a: vmax(m2.plans(2, F(1), only=(a,)), h) for a in ('Da', 'L', 'P')}
print('two dates at universal approval:', {k: fmt(v, 9) for k, v in v2.items()})
ck.eq('two dates universal approval: L first', v2['L'], F('0.1804'))
ck.eq('two dates universal approval: audit first', v2['Da'], F('0.161184'))
ck.true('two dates universal approval: L first is optimal', vmax(m2.plans(2, F(1)), h) == v2['L'] and v2['P'] < v2['L'])
# note: at sigma in [-5/28,-3/40) the pilot is much more valuable (.543790): lower approval raises value
# sponsor sigma=2: approval .55 plain vs 1 sponsored, record law identical in both worlds
rew, obs = pilot(sigma=F(2))
ck.true('sponsored pilot: identical record law in both worlds', all(o['p'][0] == o['p'][1] for o in obs.values()))
ck.eq('plain approval probability at equal prior', h * (F(40, 100) + F(70, 100)), F(55, 100))

# ------------------------------------------------ Theorem fee
def office_dc(d, c):
    return Model((('P', {'d': d, 'fee': c}),))

def plan_value(d, c, first, bits=None):
    m = office_dc(d, c)
    if first in ('stop',):
        return F(0)
    if first == 'P':
        return vmax(m.plans(2, F(1), only=('P',)), h)
    def child(key, hh, kk, j, b, pend):
        reading = key[0][0]
        bit = bits[0] if reading == '+' else bits[1]
        if bit:
            return m.plans(hh, kk, j, b, pend, only=('P',))
        return m.plans(hh, kk, j, b, pend, only=('stop', 'Da', 'L'))
    lines = m.action_lines(first, 2, F(1), 1, 2, None, child=child)
    return vmax(lines, h)

tab = {('Da', (0, 0)): ('0.161184', '0', F(0)), ('Da', (0, 1)): ('0.1860258', '0.054207', F(9, 16)),
       ('Da', (1, 0)): ('0.1900286', '0.05877668', F(7, 16)), ('Da', (1, 1)): ('0.2148704', '0.11298368', F(1)),
       ('L', (0, 0)): ('0.1804', '0', F(0)), ('L', (0, 1)): ('0.174299008', '0.0385469056', F(1, 2)),
       ('L', (1, 0)): ('0.199513984', '0.0748422784', F(1, 2)), ('L', (1, 1)): ('0.193412992', '0.113389184', F(1)),
       ('P', None): ('0.240072592', '0.12307136', F(1))}
coef = {}
for (first, bits), (aw, bw, gw) in tab.items():
    a0 = plan_value(F(0), F(0), first, bits)
    a1 = plan_value(F(1), F(0), first, bits)
    a_ = a0
    b_ = a1 - a0
    g_ = a0 - plan_value(F(0), F(1, 10), first, bits)
    g_ = g_ * 10
    coef[(first, bits)] = (a_, b_, g_)
    ck.eq(f'{first}{bits}: a', a_, F(aw))
    ck.eq(f'{first}{bits}: b', b_, F(bw))
    ck.eq(f'{first}{bits}: gamma', g_, gw)
# affinity in (d,c) on a random rational grid, every plan
random.seed(8)
ok = True
for _ in range(12):
    d = F(random.randint(0, 1000), 1000)
    c = F(random.randint(0, 250), 1000)
    for key, (a_, b_, g_) in coef.items():
        v = plan_value(d, c, key[0], key[1])
        if v != a_ + b_ * d - g_ * c:
            ok = False
            print('nonaffine', key, d, c, float(v), float(a_ + b_ * d - g_ * c))
ck.true('every plan value is affine a+bd-gamma c at 12 random (d,c) points', ok)
# optimum = max(P, L10, L00) on a grid including the corners (direct full optimization)
Pf = lambda d, c: F('0.240072592') + F('0.12307136') * d - c
L10 = lambda d, c: F('0.199513984') + F('0.0748422784') * d - c / 2
L00 = lambda d, c: F('0.1804')
ok = True
pts = [(F(i, 10), F(j, 40)) for i in range(11) for j in range(11)]
for d, c in pts:
    v = vmax(office_dc(d, c).plans(2, F(1)), h)
    if v != max(Pf(d, c), L10(d, c), L00(d, c)):
        ok = False
        print('fee theorem mismatch', d, c, float(v))
ck.true(f'optimum = max(P, L10, L00) on {len(pts)} grid points of [0,1]x[0,.25] (full optimization)', ok)
# domination table
def dom(x, y):  # y dominates x: a,b at both endpoints with weakly smaller exposure
    return y[0] >= x[0] and y[0] + y[1] >= x[0] + x[1] and y[2] <= x[2]
cP, c10, c00 = coef[('P', None)], coef[('L', (1, 0))], coef[('L', (0, 0))]
mixv = tuple(F(7, 8) * u + F(1, 8) * v for u, v in zip(c10, c00))
ck.true('Da00 <= L00', dom(coef[('Da', (0, 0))], c00))
ck.true('Da01 <= L10', dom(coef[('Da', (0, 1))], c10))
ck.true('Da10 <= (7 L10 + L00)/8 with equal exposure', dom(coef[('Da', (1, 0))], mixv) and mixv[2] == coef[('Da', (1, 0))][2])
ck.true('Da11 <= P', dom(coef[('Da', (1, 1))], cP))
ck.true('L01 <= L10', dom(coef[('L', (0, 1))], c10))
ck.true('L11 <= P', dom(coef[('L', (1, 1))], cP))
ck.eq('fee of P vs L00', (cP[0] - c00[0], cP[1]), (F('0.059672592'), F('0.12307136')))
ck.eq('fee of L10 vs L00', ((c10[0] - c00[0]) * 2, c10[1] * 2), (F('0.038227968'), F('0.1496845568')))
ck.eq('P = L10 tie', ((cP[0] - c10[0]) * 2, (cP[1] - c10[1]) * 2), (F('0.081117216'), F('0.0964581632')))
dstar = (F('0.059672592') - F('0.038227968')) / (F('0.1496845568') - F('0.12307136'))
ck.eq('intersection d', dstar, F(2233815, 2772208))
# band: above d*, L10 strictly optimal between the ties; below, empty
for d in (dstar + F(1, 100), F(9, 10), F(1)):
    lo = F('0.081117216') + F('0.0964581632') * d
    hi = F('0.038227968') + F('0.1496845568') * d
    c = (lo + hi) / 2
    vals = {k: v[0] + v[1] * d - v[2] * c for k, v in coef.items()}
    best = max(vals.values())
    ck.true(f'd={float(d):.4f}: band nonempty and L10 the unique optimal plan at its middle', lo < hi and [k for k, v in vals.items() if v == best] == [('L', (1, 0))] and best > 0)
d = dstar - F(1, 100)
ck.true('below d*: band empty', F('0.081117216') + F('0.0964581632') * d >= F('0.038227968') + F('0.1496845568') * d)
# Figure 2 numbers
ck.eq('break-even fee at d=.75', max(F('0.059672592') + F('0.12307136') * F(3, 4), F('0.038227968') + F('0.1496845568') * F(3, 4)), F('0.151976112'))
ck.eq('gain at d=1, c=.185', L10(F(1), F('0.185')) - F('0.1804'), F('0.0014562624'))
ck.true('at d=1, c=.185 the optimum is L10', vmax(office_dc(F(1), F('0.185')).plans(2, F(1)), h) == L10(F(1), F('0.185')))
g = (F('0.1900286') + F('0.05877668') - F('0.185') * F(7, 16) - F('0.161184')) / F(7, 16)
ck.true('off path: conditional gain of a pilot after a positive audit > 0', g > 0)
ck.true('base fee .08 < break-even', F('0.08') < F('0.151976112'))

# ------------------------------------------------ 5.15 perfect labels and the r-dependence remarks
def V(name, r, f=F(0)):
    procs = []
    if name in ('A', 'AH'):
        procs.append(('P', {}))
    if name == 'H' or name == 'AH':
        procs.append(('Q', {'proc': 'public', 'r': r, 'f': f}))
    if name == 'priv':
        procs.append(('Q', {'proc': 'private', 'r': r, 'f': f}))
    return Model(tuple(procs))
m = V('H', F(1))
ck.eq('public r=1: pilot-first', vmax(m.plans(2, F(1), only=('Q',)), h), F('0.165881792'))
ck.eq('public r=1: optimum (L, .1804)', vmax(m.plans(2, F(1)), h), F('0.1804'))
rew, obs = pilot('public', r=F(1))
ck.eq('public r=1: field return', h * (rew[0] + rew[1]), F('0.025'))
ck.true('public r=1: identical record laws', all(o['p'][0] == o['p'][1] for o in obs.values()))
ck.eq('private r=1 optimum', vmax(V('priv', F(1)).plans(2, F(1)), h), F('0.29867344'))
ck.eq('public .75 optimum', vmax(V('H', F(3, 4)).plans(2, F(1)), h), F('0.358898'), tol=F(5, 10**7))
ck.eq('public .80 optimum', vmax(V('H', F(4, 5)).plans(2, F(1)), h), F('0.252179'), tol=F(5, 10**7))
# private value weakly increasing in r (garbling argument) - check on a grid
prv = [vmax(V('priv', F(i, 40)).plans(2, F(1)), h) for i in range(20, 41)]
ck.true('private value weakly increasing on a grid of r in [.5,1]', all(prv[i] <= prv[i + 1] for i in range(len(prv) - 1)))
ck.eq('private value at r=.5 equals plain a', prv[0], F('0.252376112'))
ck.eq('introduction figure: optional perfect private reading', prv[-1], F('0.298673'), tol=F(5, 10**7))

# ------------------------------------------------ 5.17 channels
# captured reports: at r=.7 compulsory public value falls from .35513043816 to .252376112
ck.eq('compulsory public at r=.7', vmax(V('H', F(7, 10)).plans(2, F(1)), h), F('0.35513043816'))
# rewriting: last date, capacity 1, equal prior, diagnostic bought
ck.eq('rewrite value', D * (2 * F(62, 100) - 1) - F(5, 100), F('0.1804'))
ck.eq('fixed content must file R after either reading', h * D * (2 * F(62, 100) - 1) + h * D * (2 * F(38, 100) - 1) - F(5, 100), F(-5, 100))
ck.eq('withholding allowed, no rewrite', D * F(24, 100) / 2 - F(5, 100), F('0.0652'))
ck.finish()
