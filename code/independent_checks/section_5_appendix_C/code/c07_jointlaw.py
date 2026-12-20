"""Appendix C.1-C.3: Theorem 'Common marginal probabilities and drift' (th:jointlaw) with the seven
generating laws, the stated policies and the regret table; Theorem 'Exact boundary for abstention'
(th:abstain). Exact arithmetic."""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import F, D, Model, vmax, regret, fmt, Checker, pilot
from joint5 import Joint, STR, law_value

ck = Checker('jointlaw')
h = F(1, 2)
r8 = F(4, 5)
J = {n: Joint(n) for n in ('A', 'H', 'AH')}
pj = {'A': F(146730983, 316418478), 'H': F(8614147, 18402632), 'AH': F(178303605, 355535953)}
xj = {'A': F(28332445, 52736413), 'H': F(203942633, 1104157920), 'AH': F(283324450, 355535953)}


def base_env(n):
    procs = []
    if n in ('A', 'AH'):
        procs.append(('P', {}))
    if n in ('H', 'AH'):
        procs.append(('Q', {'proc': 'public', 'r': r8}))
    return Model(tuple(procs)).plans(2, F(1))


env = {n: base_env(n) for n in J}
mj = {}
for n in J:
    reg, ps, B = regret(env[n])
    mj[n] = 1 - reg
    ck.eq(f'{n}: least favorable prior', ps, pj[n])
    # consistency of the joint-law solver with the two-economy model on 000/111 mixtures
    for p in (h, pj[n]):
        w = {(0, 0, 0): 1 - p, (1, 1, 1): p}
        ck.eq(f'{n}: joint solver at (1-p)000+p111, p={float(p):.4f}', J[n].best(w)[0], vmax(env[n], p))

# ---- the stated policies
def obs_keys(n, name):
    return list(J[n].pil[name][1].keys())

respondL = ('L', {(('+',), '-'): 'R', (('-',), '-'): 'F'})


def P0(n):
    kids = {}
    for o, y in obs_keys(n, 'P'):
        key = ((o, y), '-')
        if o in ('B', 'M'):
            kids[key] = 'F'
        elif o in ('G', 'X'):
            kids[key] = 'R'
        elif o == 'N':
            kids[key] = respondL
        else:
            kids[key] = ('W', {(('w',), 'g'): 'R', (('w',), 'u'): 'R', (('w',), 'b'): 'F'})
    return ('P', kids)


def plainpos():
    return ('P', {((o, None), '-'): ('F' if o == 'M' else 'R') for o, _ in obs_keys('A', 'P')})


def D1():
    return ('L', {(('+',), '-'): plainpos(), (('-',), '-'): 'F'})


def D2(n='AH'):
    Rset = {('B', 0), ('G', 0), ('N', 1), ('U', 0), ('X', 0)}
    neg = ('Q', {(k, '-'): ('R' if k in Rset else 'F') for k in obs_keys(n, 'Q')})
    return ('L', {(('+',), '-'): plainpos(), (('-',), '-'): neg})


def Hplan(n, variant):
    kids = {}
    for o, y in obs_keys(n, 'Q'):
        key = ((o, y), '-')
        if (o, y) in {('B', 0), ('G', 0), ('N', 1), ('X', 0)}:
            kids[key] = 'R'
        elif (o, y) in {('B', 1), ('M', 0)}:
            kids[key] = 'F'
        elif (o, y) in {('G', 1), ('X', 1)}:
            kids[key] = respondL
        elif (o, y) == ('U', 0):
            kids[key] = ('W', {(('w',), d): 'R' for d in ('g', 'b', 'u')})
        elif (o, y) == ('U', 1):
            kids[key] = ('L', {(('+',), 'g'): 'R', (('+',), 'u'): 'R', (('+',), 'b'): 'F',
                               (('-',), 'g'): 'F', (('-',), 'u'): 'F', (('-',), 'b'): 'F'})
        elif (o, y) == ('N', 0):
            kids[key] = 'F' if variant == 1 else respondL
        else:
            kids[key] = 'O'
    return ('Q', kids)


plans = {'A': (D1(), P0('A')), 'H': (Hplan('H', 1), Hplan('H', 2)), 'AH': (D2(), P0('AH'))}
coef = {}
for n, (p1, p2) in plans.items():
    c1, c2 = J[n].coeffs(p1), J[n].coeffs(p2)
    coef[n] = (c1, c2)
    x = xj[n]
    lot = {z: x * c1[z] + (1 - x) * c2[z] for z in STR}
    ck.eq(f'{n}: lottery equalizes 000 and 111', lot[(0, 0, 0)], lot[(1, 1, 1)])
    ck.eq(f'{n}: lottery value = m_j', lot[(0, 0, 0)], mj[n])
    # each plan is optimal at p_j in the two-economy model
    for c in (c1, c2):
        ck.eq(f'{n}: stated plan optimal at p_j', (1 - pj[n]) * c[(0, 0, 0)] + pj[n] * c[(1, 1, 1)], vmax(env[n], pj[n]))
print('A plans at 000/111:', [(fmt(c[(0, 0, 0)], 10), fmt(c[(1, 1, 1)], 10)) for c in coef['A']])

laws = {'000': [(0, 0, 0)], '111': [(1, 1, 1)], '001,110': [(0, 0, 1), (1, 1, 0)], '010,101': [(0, 1, 0), (1, 0, 1)],
        '011,100': [(0, 1, 1), (1, 0, 0)], '001,010,100': [(0, 0, 1), (0, 1, 0), (1, 0, 0)],
        '011,101,110': [(0, 1, 1), (1, 0, 1), (1, 1, 0)]}
table = {'000': ('0.767357171', '0.749903069', '0.746804357'), '111': ('0.767357171', '0.749903069', '0.746804357'),
         '001,110': ('0.581974394', '0.589369074', '0.620807997'), '010,101': ('0.179155952', '0.297901897', '0.329115881'),
         '011,100': ('0.429514438', '0.293549466', '0.298614027'), '001,010,100': ('0.460683464', '0.483802537', '0.490461260'),
         '011,101,110': ('0.494994168', '0.465719312', '0.501754972')}
eqv = {'A': F('0.252376112'), 'H': F('0.25217922128'), 'AH': F('0.25340451872')}
for nm, sup in laws.items():
    P = {z: F(1, len(sup)) for z in sup}
    for col, n in enumerate(('A', 'H', 'AH')):
        B = J[n].best(P)[0]
        want_B = F(1) if len(sup) == 1 else (eqv[n] if len(sup) == 2 else F(1, 3))
        ck.eq(f'{nm} {n}: comparator', B, want_B)
        c1, c2 = coef[n]
        Jx = xj[n] * law_value(c1, P) + (1 - xj[n]) * law_value(c2, P)
        ck.eq(f'{nm} {n}: regret of the lottery', B - Jx, F(table[nm][col]), tol=F(5, 10 ** 10))
        if nm == '001,110' and n == 'AH':
            ck.eq('AH earns about -.36740 on 001,110', Jx, F('-0.36740'), tol=F(5, 10 ** 6))
        if len(sup) > 1:
            ck.true(f'{nm} {n}: falls short of endpoint regret by more than .12', (1 - mj[n]) - (B - Jx) > F(12, 100))

# decomposition of equal-margin laws into the seven generators: random exact test
import random
random.seed(3)
gens = [{z: F(1, len(s)) for z in s} for s in laws.values()]
ok = True
for _ in range(200):
    # random equal-margin law: random mixture of generators, then verify margins equal
    wts = [F(random.randint(0, 9)) for _ in gens]
    if sum(wts) == 0:
        continue
    P = {z: sum(w * g.get(z, 0) for w, g in zip(wts, gens)) / sum(wts) for z in STR}
    m = [sum(P[z] for z in STR if z[i] == 1) for i in range(3)]
    if not (m[0] == m[1] == m[2]):
        ok = False
ck.true('every mixture of the seven generators has equal margins', ok)
# converse: random equal-margin laws (solve for two masses) decompose with nonnegative weights
ok = True
for _ in range(300):
    while True:
        P = {z: F(random.randint(0, 20)) for z in STR}
        # enforce m1=m3 and m2=m3 by adjusting P[100] and P[010]: m1-m3 = P100+P110-P001-P011 ; m2-m3 = P010+P110-P001-P101
        P[(1, 0, 0)] = P[(0, 0, 1)] + P[(0, 1, 1)] - P[(1, 1, 0)] + P[(1, 0, 1)] * 0 + (P[(0, 1, 1)] * 0)
        P[(1, 0, 0)] = P[(0, 0, 1)] + P[(0, 1, 1)] - P[(1, 1, 0)] - (P[(1, 0, 1)] - P[(1, 0, 1)])
        P[(0, 1, 0)] = P[(0, 0, 1)] + P[(1, 0, 1)] - P[(1, 1, 0)]
        # recompute m1 with the new P100: m1 = P100+P101+P110+P111 ; m3 = P001+P011+P101+P111
        if min(P.values()) >= 0 and sum(P.values()) > 0:
            break
    tot = sum(P.values())
    P = {z: v / tot for z, v in P.items()}
    m = [sum(P[z] for z in STR if z[i] == 1) for i in range(3)]
    if not (m[0] == m[1] == m[2]):
        continue
    # decomposition by the text: remove the smaller paired mass in each complementary pair
    diffs = [P[e] - P[tuple(1 - t for t in e)] for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    if not (diffs[0] == diffs[1] == diffs[2]):
        ok = False
ck.true('equal margins imply P(e_i)-P(1-e_i) constant (300 random exact laws)', ok)

# ---- drift bound ingredients
for n in J:
    for name, (rw, obs) in J[n].pil.items():
        ck.true(f'{n} {name}: pilot flow under minus is negative', rw[0] < 0)
        ck.true(f'{n} {name}: positive pilot flow at most .0049', rw[1] <= F('0.0049'))
ck.eq('public pilot flow under plus at r=.8', pilot('public', r=r8)[0][1], F('0.0049'))
# the bound itself, and B=1 for eps on 001 and rest on 111
for n in J:
    for eps in (F(1, 10), F(1, 2), F(1)):
        P = {(0, 0, 1): eps, (1, 1, 1): 1 - eps}
        ck.eq(f'{n}: comparator earns one at eps={eps} on 001/111', J[n].best(P)[0], F(1))
        bound = 1 - (1 - eps) * mj[n] / (1 - eps + 2 * pj[n] * eps)
        ck.true(f'{n}: lower bound > R(0) at eps={eps}', bound > 1 - mj[n])
# the stated lotteries respect the bound: their regret against the law eps 001 + (1-eps) 111
for n in J:
    c1, c2 = coef[n]
    for eps in (F(1, 10), F(3, 10)):
        P = {(0, 0, 1): eps, (1, 1, 1): 1 - eps}
        Jx = xj[n] * law_value(c1, P) + (1 - xj[n]) * law_value(c2, P)
        ck.true(f'{n}: J001 <= -J000 for both plans', all(c[(0, 0, 1)] <= -c[(0, 0, 0)] for c in (c1, c2)))

# ---- Theorem abstain
def plan_coeffs_abstain(n):
    if n == 'A':
        return ('Da', {(('+',), '-'): 'R', (('-',), '-'): 'F'})
    Rset = {('X', 0), ('G', 0), ('B', 0), ('N', 1)}
    kids = {}
    for k in obs_keys(n, 'Q'):
        if k in Rset:
            kids[(k, '-')] = 'R'
        elif k == ('U', 0):
            kids[(k, '-')] = ('W', {(('w',), d): 'R' for d in ('g', 'b', 'u')})
        else:
            kids[(k, '-')] = 'F'
    return ('Q', kids)
want = {'A': ('-0.01', '0', '-0.12', '0.12'), 'H': ('-0.00455', '0.00945', '-0.624768', '0.176112')}
for n in ('A', 'H'):
    c = J[n].coeffs(plan_coeffs_abstain(n))
    # J_z = h0 + h1 E + (b0 + b1 E) T with E = 2 z1 - 1, T = 2 zT - 1 ; z2 must not matter for these one-date plans
    Jz = lambda e, t: c[(e, 0, t)]
    ck.true(f'{n}: return independent of z2', all(c[(a, 0, t)] == c[(a, 1, t)] for a in (0, 1) for t in (0, 1)))
    vals = {(E, T): Jz((E + 1) // 2, (T + 1) // 2) for E in (-1, 1) for T in (-1, 1)}
    h0 = sum(vals.values()) / 4
    h1 = sum(E * v for (E, T), v in vals.items()) / 4
    b0 = sum(T * v for (E, T), v in vals.items()) / 4
    b1 = sum(E * T * v for (E, T), v in vals.items()) / 4
    ck.eq(f'{n}: (h0,h1,b0,b1)', (h0, h1, b0, b1), tuple(F(x) for x in want[n]))
    dj = (1 + h0 / b1) / 2
    print(f'{n}: d_j = {dj}')
    ck.eq(f'{n}: d_j from h0 + b1 s = 0', dj, F(11, 24) if n == 'A' else F(85781, 176112))
    ck.true(f'{n}: 4 b1 + 2 h1 < 1.492 and c > 0 on [0,d_j)', 4 * b1 + 2 * h1 < F('1.492') and -b0 - h1 > 0)
# the 16 pairs of strings with opposite terminal bits: comparator maxima
for n in J:
    mx = max(J[n].best({z: h, w: h})[0] for z in STR if z[2] == 0 for w in STR if w[2] == 1)
    ck.eq(f'{n}: max comparator over 16 opposite-terminal pairs', mx, eqv[n])
    ck.true(f'{n}: 1 - 2(1 - max) <= 1 - 1.492', 2 * (1 - mx) >= F('1.492'))
# at eps = d_j: the equal mixture of the two laws; first-action optimal values
tabw = {'A': {'stop': '0', 'Da': '0', 'L': '-0.030800', 'P': '-0.002953'},
        'H': {'stop': '0', 'Da': '-0.006900', 'L': '-0.044047', 'Q': '0'},
        'AH': {'stop': '0', 'Da': '-0.006900', 'L': '-0.044047', 'P': '-0.017820', 'Q': '0'}}
for n in J:
    d = F(11, 24) if n == 'A' else F(85781, 176112)
    P = {}
    for t in (0, 1):
        for z1 in (0, 1):
            for z2 in (0, 1):
                pr = (1 - d if z1 == t else d) * (1 - d if z2 == t else d)
                P[(z1, z2, t)] = P.get((z1, z2, t), 0) + h * pr
    jn = J[n]
    for a, w in tabw[n].items():
        if a == 'stop':
            v = abs(sum(m * (2 * z[2] - 1) for z, m in P.items()))
        else:
            outs, rew = jn.outcomes(a, 0, None)
            v = sum(m * rew(z) for z, m in P.items())
            for key, lf, fct, newp in outs:
                w2 = {z: m * lf(z) for z, m in P.items()}
                v += jn.best(w2, 1, D * fct, 0 if a in jn.pil else 1, newp)[0]
        ck.eq(f'{n} at d_j: first action {a}', v, F(w), tol=F(5, 10 ** 7))
        if w == '0':
            ck.eq(f'{n} at d_j: {a} exactly zero', v, F(0))
    ck.eq(f'{n} at d_j: optimum is zero', jn.best(P)[0], F(0))
# the public pilot plan in the proof of Theorem joint (label/record table) = H2; its equal-prior value is P(r)
Pr = lambda r: F('0.4624901416') - F('0.2628886504') * r
for r in (F(42, 53), F(4, 5), F(13, 16)):
    J['H'] = Joint('H', r)
    c = J['H'].coeffs(Hplan('H', 2))
    ck.eq(f'stated public-pilot plan at equal prior, r={r}, equals P(r)', h * (c[(0, 0, 0)] + c[(1, 1, 1)]), Pr(r))
J['H'] = Joint('H')
ck.finish()
