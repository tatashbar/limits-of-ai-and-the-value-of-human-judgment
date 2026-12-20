"""Section 11.4-11.8 and Appendix F.6/F.7 (Theorems 31 and 32, sec:bit, sec:overlap,
sec:instructions, the settlement table, sec:private, sec:draw, sec:onebit, sec:privateproof):
recompute every printed number from the informed envelope V(t) of the joint office with charter
choice at f=.20, rebuilt with procure.py.  Exact arithmetic except that scipy's linprog is used
only to FIND the supports of the finite games; every game value is then solved and certified
exactly with fractions.  Ends with RESULT: PASS or RESULT: FAIL.
"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import procure as P

fails, count = [], 0


def check(name, computed, printed):
    global count
    count += 1
    if isinstance(printed, F):
        ok = computed == printed
    else:
        digits = len(printed.split('.')[1]) if '.' in printed else 0
        ok = abs(computed - F(printed)) <= F(1, 2 * 10 ** digits)
    print(f"{'ok  ' if ok else 'FAIL'} {name}: printed {printed}, computed {float(computed):.12f}")
    if not ok:
        fails.append(name)


FEE = F(1, 5)
M = P.Model('AH', 'choice', FEE)
env = P.envelope(M)
lines = [L[1] for _, L in env]          # (v0, v1): payoff in cause 0 and cause 1
trees = [L[3] for _, L in env]
lefts = [l for l, _ in env]
print("number of pieces:", len(env))


def lv(v, t):
    return t * v[0] + (1 - t) * v[1]


def V(t):
    return max(lv(v, t) for v in lines)


# sanity: V from lines equals the recursion at many points
for t in [F(i, 37) for i in range(38)]:
    if V(t) != M.solve(t)[0]:
        fails.append(f"envelope mismatch at {t}")
count += 1
print("envelope agrees with the recursion at 38 points")

print("== Appendix F.6: the ten left endpoints ==")
printed_lefts = ['0', '.119891', '.272238', '.291214', '.415718', '.485269', '.742516', '.749537', '.882933', '.925948']
check("ten pieces", F(len(lefts)), F(10))
for l, pr in zip(lefts, printed_lefts):
    check(f"left endpoint", l, pr)
check("outside interval [0,..] starts with immediate F", F(int(trees[0] == ('stop', 'F_fixed'))), F(1))
check("outside interval [..,1] starts with immediate R", F(int(trees[-1] == ('stop', 'R_fixed'))), F(1))
check("interior intervals start with a screen", F(int(all(tr[0] == 'S' for tr in trees[1:-1]))), F(1))
knots = lefts[1:]
Vmin = min(V(t) for t in lefts + [F(1)])
Rstar = 1 - Vmin
check("R_* = 1 - min V", Rstar, '.323741189')
check("unsplit loss to 11 places", Rstar, '.32374118925')
check("V(1/2)", V(F(1, 2)), '.683816667')
check("min V at t_A=.415717966", F(int(V(lefts[4]) == Vmin)), F(1))
check("t_A", lefts[4], '.415717966')


def G(l, u):
    if l == u:
        return F(0)
    Vl, Vu = V(l), V(u)
    pts = [l, u] + [k for k in knots if l < k < u]
    return max(Vl + (Vu - Vl) * (t - l) / (u - l) - V(t) for t in pts)


def balance(delta, steps=44):
    lo_f = lambda x: G(F(0), min(F(1), x + delta))
    hi_f = lambda x: G(max(F(0), x - delta), F(1))
    a, b = F(0), F(1)
    for _ in range(steps):
        m = (a + b) / 2
        if lo_f(m) <= hi_f(m):
            a = m
        else:
            b = m
    lower = max(lo_f(a), hi_f(b))
    upper = min(hi_f(a), lo_f(b))
    return a, b, lower, upper


print("== Theorem 31 (one fixed question) ==")
a, b, low, up = balance(F(0), 60)
check("cutoff lower end > .419229993", F(int(a > F('0.419229993'))), F(1))
check("cutoff upper end < .419229995", F(int(b < F('0.419229995'))), F(1))
check("residual regret (9 places)", low, '.147285610')
check("residual bracket width < 1e-11", F(int(up - low < F(1, 10 ** 11))), F(1))
check("residual lies in [.14728561033,.14728561035]", F(int(F('0.14728561033') <= low and up <= F('0.14728561035'))), F(1))
fee_bit = Rstar - low
check("break-even price", fee_bit, '.176455579')
tau = F('0.41923')
extra = max(G(F(0), tau), G(tau, F(1))) - low
check("implementable cutoff .41923 loses < 1e-7", F(int(0 <= extra < F(1, 10 ** 7))), F(1))
check("successful share (3+tau)/8", (3 + tau) / 8, '.42740375')
check("V at the cutoff (informed endpoint payoff)", V(tau), '.676562230')
# adverse mean priors = argmax knots
def argmax_knot(l, u):
    Vl, Vu = V(l), V(u)
    pts = [k for k in knots if l < k < u]
    return max(pts, key=lambda t: Vl + (Vu - Vl) * (t - l) / (u - l) - V(t))
check("adverse mean prior, low", argmax_knot(F(0), tau), '.119891033')
check("adverse mean prior, high", argmax_knot(tau, F(1)), '.742516265')

print("== Section 11.5 overlap table ==")
for delta, cut, res, fee in [('0', '.419230', '.147286', '.176456'), ('.05', '.423712', '.159115', '.164626'),
                             ('.10', '.430582', '.169063', '.154678'), ('.25', '.476903', '.195584', '.128157')]:
    a, b, low, up = balance(F(delta))
    check(f"Delta={delta} cutoff", a, cut)
    check(f"Delta={delta} residual", low, res)
    check(f"Delta={delta} largest fee", Rstar - low, fee)
d5 = F(1, 2)
res5 = max(G(F(0), min(F(1), F(1, 2) + d5)), G(max(F(0), F(1, 2) - d5), F(1)))
check("Delta=.50 at cutoff .5: residual = R_*", res5, '.323741')
check("Delta=.50: no split helps (every split leaves full interval)", F(int(all(
    max(G(F(0), min(F(1), x + d5)), G(max(F(0), x - d5), F(1))) == Rstar for x in [F(i, 20) for i in range(21)]))), F(1))
r05 = balance(F(1, 20))[2]; r10 = balance(F(1, 10))[2]
check("fixed contract at .16: buy at .05 (fee < R*-res)", F(int(F(16, 100) < Rstar - r05)), F(1))
check("fixed contract at .16: too expensive at .10", F(int(F(16, 100) > Rstar - r10)), F(1))

print("== Section 11.6 instructions after the answer ==")
def chord_mix(l, u):
    """regret-optimal lottery on [l,u]: mix the two lines active at the argmax knot to match the chord slope"""
    k = argmax_knot(l, u)
    i = lefts.index(k)
    vL, vR = lines[i - 1], lines[i]
    slope = (V(u) - V(l)) / (u - l)
    sL, sR = vL[0] - vL[1], vR[0] - vR[1]
    alpha = (sR - slope) / (sR - sL)   # weight on left line
    mix = tuple(alpha * vL[c] + (1 - alpha) * vR[c] for c in (0, 1))
    return alpha, i - 1, i, mix

aL, iL, jL, mixL = chord_mix(F(0), tau)
aH, iH, jH, mixH = chord_mix(tau, F(1))
print(f"     low lottery: lines {iL+1},{jL+1}; weight on line {iL+1} = {float(aL):.6f}; first actions {trees[iL][0]}, {trees[jL][0]}")
print(f"     high lottery: lines {iH+1},{jH+1}; weight on line {iH+1} = {float(aH):.6f}; first actions {trees[iH][0]}, {trees[jH][0]}")
check("low: probability of fixed F", aL if trees[iL] == ('stop', 'F_fixed') else 1 - aL, '.218757')
floor_low = min(lv(mixL, F(0)), lv(mixL, tau))
floor_high = min(lv(mixH, tau), lv(mixH, F(1)))
check("low: floor", floor_low, '.529277')
check("high: floor", floor_high, '.529277')
check("low: regret", max(V(F(0)) - lv(mixL, F(0)), V(tau) - lv(mixL, tau)), '.147286')
check("high: regret", max(V(tau) - lv(mixH, tau), V(F(1)) - lv(mixH, F(1))), '.147286')
check("full file, choice: floor", Vmin, '.676259')
# high: on first 0 file R* with probability .183773 and R otherwise
t6, t7 = trees[iH], trees[jH]
def first0(tr):
    return tr[1].get(0) if tr[0] == 'S' else None
print("     high lottery, action after a first 0:", first0(t6), "|", first0(t7))
pR = aH if first0(t6) == ('stop', 'R_guard') else (1 - aH if first0(t7) == ('stop', 'R_guard') else None)
check("high: probability of R* after a first 0", pR if pR is not None else F(-1), '.183773')

# offices restricted to a reported interval
envA = P.envelope(P.Model('A', 'choice', FEE))
envH = P.envelope(P.Model('H', 'choice', FEE))
linesA = [L[1] for _, L in envA]
linesH = [L[1] for _, L in envH]
VA = lambda t: max(lv(v, t) for v in linesA)
VH = lambda t: max(lv(v, t) for v in linesH)
def best_common_regret(l, u, Vbench, lineset):
    """min over lotteries of lineset of max over [l,u] of Vbench - payoff = max_s chord_bench(s) - max(lineset)(s),
    evaluated on all crossings"""
    cand = {l, u}
    for a_, b_ in itertools.combinations(lineset, 2):
        den = (a_[0] - a_[1]) - (b_[0] - b_[1])
        if den:
            tc = (b_[1] - a_[1]) / den
            if l < tc < u:
                cand.add(tc)
    Vl, Vu = Vbench(l), Vbench(u)
    return max(Vl + (Vu - Vl) * (s - l) / (u - l) - max(lv(v, s) for v in lineset) for s in cand)
check("low: H common regret", best_common_regret(F(0), tau, V, linesH), '.206119')
check("low: H own regret", best_common_regret(F(0), tau, VH, linesH), '.193596')
check("high: H common regret", best_common_regret(tau, F(1), V, linesH), '.168939')
check("high: H own regret", best_common_regret(tau, F(1), VH, linesH), '.162631')
check("low: best lottery without joint office", best_common_regret(F(0), tau, V, linesA + linesH), '.181831')
for pt in (F(0), tau, F(1)):
    check(f"A and AH informed values agree at {float(pt):.5f}", F(int(VA(pt) == V(pt))), F(1))
check("high: A attains the joint regret", best_common_regret(tau, F(1), V, linesA), '.147286')

print("== Section 11.7 settlement table ==")
def lottery_accounts(trs_weights, t):
    out = None
    for tr, wgt in trs_weights:
        e0 = P.evaluate(M, tr, 0); e1 = P.evaluate(M, tr, 1)
        acc = {k: wgt * (t * e0[k] + (1 - t) * e1[k]) for k in e0}
        out = acc if out is None else {k: out[k] + acc[k] for k in out}
    return out
mm = P.Model('AH', 'fixed', FEE)
envF = P.envelope(mm)
# AH fixed minimax lottery
kn = [l for l, _ in envF] + [F(1)]
vals = [mm.solve(x)[0] for x in kn]
ix = vals.index(min(vals))
Lf, Rf = envF[ix - 1][1], envF[ix][1]
af = (Rf[1][1] - Rf[1][0]) / ((Lf[1][0] - Lf[1][1]) - (Rf[1][0] - Rf[1][1]))
kc = lefts.index(Vmin and lefts[4])
ac = (lines[4][1] - lines[4][0]) / ((lines[3][0] - lines[3][1]) - (lines[4][0] - lines[4][1]))
rows = [
    ('Fixed', mm, [(Lf[3], af), (Rf[3], 1 - af)], F(0), ('2.751', '-6.558', '1.681', '.1713', '.8399')),
    ('Fixed', mm, [(Lf[3], af), (Rf[3], 1 - af)], F(1), ('1.874', '-23.909', '20.786', '.7352', '.4786')),
    ('Choice', M, [(trees[3], ac), (trees[4], 1 - ac)], F(0), ('2.425', '-7.078', '2.905', '.1925', '.8312')),
    ('Choice', M, [(trees[3], ac), (trees[4], 1 - ac)], F(1), ('1.621', '-20.536', '17.970', '.6313', '.5521')),
    ('Low', M, [(trees[iL], aL), (trees[jL], 1 - aL)], F(0), ('2.823', '-5.750', '.957', '.1445', '.8566')),
    ('Low', M, [(trees[iL], aL), (trees[jL], 1 - aL)], tau, ('2.261', '-9.992', '6.000', '.2871', '.7709')),
    ('High', M, [(trees[iH], aH), (trees[jH], 1 - aH)], tau, ('1.859', '-16.303', '13.115', '.4941', '.6396')),
    ('High', M, [(trees[iH], aH), (trees[jH], 1 - aH)], F(1), ('1.831', '-23.581', '20.771', '.7253', '.4859')),
]
for name, model, tw, t, pr in rows:
    out = None
    for tr, wgt in tw:
        e0 = P.evaluate(model, tr, 0); e1 = P.evaluate(model, tr, 1)
        acc = {k: wgt * (t * e0[k] + (1 - t) * e1[k]) for k in e0}
        out = acc if out is None else {k: out[k] + acc[k] for k in out}
    for key, p_ in zip(('elig', 'oth', 'tre', 'adopt'), pr[:4]):
        check(f"{name} t={float(t):.5f} {key}", out[key], p_)
    check(f"{name} t={float(t):.5f} miss", 1 - out['paid'], pr[4])
    check(f"{name} t={float(t):.5f} net = 2 elig + other + treasury", out['net'], 2 * out['elig'] + out['oth'] + out['tre'])

print("== Approval reward paragraph ==")
q = P.renewal.quarter_lines('R', 0)
check("R approved mass incl. failures (.30+.10+.20)", F(3, 10) + F(1, 10) + F(1, 5), '.60')
check("guard R in cause 1", P.renewal.account('R', 1, F(3, 4), 0, 1)['net'], '.317179')

print("== Theorem 32: private choice of one question ==")
n = len(lines)
pairs = [(i, j) for i in range(n) for j in range(i, n)]
cols = {F(0), F(1)}
for i, j in itertools.combinations(range(n), 2):
    a_, b_ = lines[i], lines[j]
    den = (a_[0] - a_[1]) - (b_[0] - b_[1])
    if den:
        tc = (b_[1] - a_[1]) / den
        if 0 <= tc <= 1:
            cols.add(tc)
cols = sorted(cols)
check("55 rows", F(len(pairs)), F(55))
check("47 columns", F(len(cols)), F(47))


def loss_matrix(k):
    return [[V(t) - max(lv(lines[i], t), lv(lines[j], t)) + (k if i != j else 0) for t in cols] for (i, j) in pairs]


def exact_lp_max(Bt):
    """maximize sum x s.t. Bt x <= 1, x >= 0 (Bt: m x n, positive entries); exact tableau simplex,
    Bland's rule.  Returns x (length n), dual y (length m), optimum."""
    m, n = len(Bt), len(Bt[0])
    T = [list(Bt[i]) + [F(1) if j == i else F(0) for j in range(m)] + [F(1)] for i in range(m)]
    obj = [F(-1)] * n + [F(0)] * m + [F(0)]
    basis = [n + i for i in range(m)]
    while True:
        enter = next((j for j in range(n + m) if obj[j] < 0), None)
        if enter is None:
            break
        best = None
        for i in range(m):
            if T[i][enter] > 0:
                ratio = T[i][-1] / T[i][enter]
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        r = best[1]
        piv = T[r][enter]
        T[r] = [x / piv for x in T[r]]
        for i in range(m):
            if i != r and T[i][enter] != 0:
                fct = T[i][enter]
                T[i] = [a - fct * b for a, b in zip(T[i], T[r])]
        fct = obj[enter]
        obj = [a - fct * b for a, b in zip(obj, T[r])]
        basis[r] = enter
    x = [F(0)] * n
    for i, bv in enumerate(basis):
        if bv < n:
            x[bv] = T[i][-1]
    y = [obj[n + i] for i in range(m)]
    return x, y, obj[-1]


def solve_game(k):
    """ministry (rows, minimizer) against adverse law (columns, maximizer), exact."""
    Lm = loss_matrix(k)
    nr, nc = len(Lm), len(Lm[0])
    shift = 1 - min(min(row) for row in Lm)          # makes all entries >= 1
    B = [[x + shift for x in row] for row in Lm]
    Bt = [[B[r][c] for r in range(nr)] for c in range(nc)]   # constraints per column
    x, y, opt = exact_lp_max(Bt)
    v = 1 / opt
    w = [xi * v for xi in x]
    z = [yi * v for yi in y]
    up = max(sum(w[r] * Lm[r][c] for r in range(nr)) for c in range(nc))
    lowb = min(sum(Lm[r][c] * z[c] for c in range(nc)) for r in range(nr))
    ok = min(w) >= 0 and min(z) >= 0 and sum(w) == 1 and sum(z) == 1 and up == lowb == v - shift
    p = sum(w[r] for r in range(nr) if pairs[r][0] != pairs[r][1])
    return up, lowb, ok, w, z, p


for k, val_pr, p_pr in ((F(0), '.093044708', '1'), (FEE, '.273291062', '.524511533')):
    up, lowb, ok, w, z, p = solve_game(k)
    check(f"k={k}: exact certificate (upper = lower)", F(int(ok)), F(1))
    check(f"k={k}: game value", up, val_pr)
    check(f"k={k}: purchase probability", p, p_pr)
    if k == FEE:
        check("reduction vs R_*", Rstar - up, '.05045')
        w20, z20, up20 = w, z, up

print("== Break-even for any purchase (Appendix F.7) ==")
for k in (Rstar - F(1, 1000), Rstar, Rstar + F(1, 1000)):
    up, lowb, ok, w, z, p = solve_game(k)
    exp_val = min(Rstar, up)
    check(f"k={float(k):.6f}: value < R_* iff k < R_*", F(int((up < Rstar) == (k < Rstar))), F(1))
# question t>1/2 only, purchase coin p: loss at midpoint V(1/2)-1+p<=0 for p<=1/4
check("V(1/2) - 1 + 1/4 <= 0", F(int(V(F(1, 2)) - 1 + F(1, 4) <= 0)), F(1))

print("== Section 11.8 draw table ==")
table = [('0', '1', '.093044708'), ('.112019590', '.993536720', '.093768721'), ('.119647537', '.945407247', '.099527294'),
         ('.127758677', '.943263931', '.099801122'), ('.160995294', '.910448956', '.105084178'),
         ('.162619023', '.796409856', '.123629105'), ('.164555954', '.604790472', '.155161216'),
         ('.164706236', '.537997018', '.166162514'), ('.165084290', '.524511533', '.168388756'),
         ('.236749074', '.495185451', '.175331679'), ('.257248031', '.316183333', '.221379621'),
         ('.323741189', '0', '.323741189')]
bounds = [F(x[0]) for x in table] + [F(2, 5)]
exact_pb = []
for idx, (k0, p_pr, b_pr) in enumerate(table):
    kmid = (bounds[idx] + bounds[idx + 1]) / 2 if idx < len(table) - 1 else F(7, 20)
    up, lowb, ok, w, z, p = solve_game(kmid)
    exact_pb.append((p, up - p * kmid))
    check(f"range from {k0}: certificate", F(int(ok)), F(1))
    check(f"range from {k0}: purchase rate", p, p_pr)
    check(f"range from {k0}: intercept b", up - p * kmid, b_pr)
# exact boundaries from the exact lines of adjacent ranges, and the game value there
for idx in range(1, len(table)):
    (p0, b0), (p1, b1) = exact_pb[idx - 1], exact_pb[idx]
    kb = (b1 - b0) / (p0 - p1)
    check(f"boundary between rows {idx} and {idx+1}", kb, table[idx][0])
    up = solve_game(kb)[0]
    check(f"game value at that boundary equals both lines", F(int(up == b0 + p0 * kb == b1 + p1 * kb)), F(1))

print("== Five instructions at k=.20 ==")
instr = [((0, 7), '.335415827', '.309938345'), ((0, 8), '.030752245', '.328582270'), ((0, 9), '.158343461', '.500000000'),
         ((3, 3), '.036043993', None), ((4, 4), '.439444474', None)]
wtest = [F(0)] * len(pairs)
for (i, j), pr, cut in instr:
    wtest[pairs.index((i, j))] = F(pr)
    if cut:
        a_, b_ = lines[i], lines[j]
        tc = (b_[1] - a_[1]) / ((a_[0] - a_[1]) - (b_[0] - b_[1]))
        check(f"cutoff of plans {i+1} and {j+1}", tc, cut)
Lm = loss_matrix(FEE)
worst = max(sum(wtest[r] * Lm[r][c] for r in range(len(pairs))) for c in range(len(cols)))
check("printed instruction mixture is optimal at .20 (worst loss = value, to 9 places)", worst, '.273291062')
check("printed mixture purchase probability", sum(F(x[1]) for x in instr[:3]), '.524511533')
check("exact optimal mixture equals the printed one (to 9 places)", F(int(all(
    abs(w20[pairs.index(pq)] - F(pr)) < F(1, 10 ** 9) for pq, pr, _ in instr))), F(1))
adv = ['.486192770', '.066212190', '.032230834', '.061516835', '.353847371']
cutsorted = sorted({F(x[2]) for x in instr if x[2]})
adv_cols = [F(0)] + [min(cols, key=lambda c: abs(c - x)) for x in cutsorted] + [F(1)]
ztest = [F(0)] * len(cols)
for c, pr in zip(adv_cols, adv):
    ztest[cols.index(c)] = F(pr)
best_row = min(sum(Lm[r][c] * ztest[c] for c in range(len(cols))) for r in range(len(pairs)))
check("printed adverse distribution: every row loses at least the value (9 places)", best_row, '.273291062')

print()
print(f"{count} comparisons, {len(fails)} failures")
for f_ in fails:
    print("  failed:", f_)
print("RESULT: PASS" if not fails else "RESULT: FAIL")
