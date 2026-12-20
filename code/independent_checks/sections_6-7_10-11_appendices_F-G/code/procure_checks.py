"""Section 11.1-11.3 and 11.9 (sec:market, sec:fieldprice, sec:restore) and Appendix F.5
(proof of Theorem 30): recompute every printed number with the procurement model in procure.py.
Exact arithmetic.  Prints each comparison and ends with RESULT: PASS or RESULT: FAIL.
"""
import sys, os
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


def minimax(model, fee=None):
    """maximin floor over lotteries = min_t V(t); returns floor, t*, mixture (alpha, treeL, treeR),
    and the envelope"""
    env = P.envelope(model, fee)
    knots = [l for l, _ in env] + [F(1)]
    best = None
    for idx, t in enumerate(knots):
        v = model.solve(t, fee)[0]
        if best is None or v < best[0]:
            best = (v, t, idx)
    v, t, idx = best
    # active lines left and right of t
    if idx == 0:
        L = R = env[0][1]
    elif idx == len(env):
        L = R = env[-1][1]
    else:
        L, R = env[idx - 1][1], env[idx][1]
    a, b = L[1], R[1]
    if a == b:
        alpha = F(1)
    else:
        # alpha*a + (1-alpha)*b equal in both causes
        alpha = (b[1] - b[0]) / ((a[0] - a[1]) - (b[0] - b[1]))
    return v, t, alpha, L, R, env


def mixture_eval(model, alpha, L, R, fee=None):
    out = {}
    for b in (0, 1):
        eL = P.evaluate(model, L[3], b, fee)
        eR = P.evaluate(model, R[3], b, fee)
        out[b] = {k: alpha * eL[k] + (1 - alpha) * eR[k] for k in eL}
    return out


FEE = F(1, 5)
print("== Section 11.2 table: floors, regrets and missed claims at f=.20 ==")
table = [('fixed', 'A', '.465023', '.534977', '.5837', '.7696'),
         ('fixed', 'H', '.623600', '.376400', '.4783', '.8394'),
         ('fixed', 'AH', '.624517', '.375483', '.4786', '.8399'),
         ('choice', 'A', '.676259', '.323741', '.5521', '.8312'),
         ('choice', 'H', '.630268', '.369732', '.4922', '.8421'),
         ('choice', 'AH', '.676259', '.323741', '.5521', '.8312')]
store = {}
for menu, off, fl, rg, m0, m1 in table:
    model = P.Model(off, menu, FEE)
    v, t, alpha, L, R, env = minimax(model)
    store[(menu, off)] = (model, v, t, alpha, L, R, env)
    check(f"{menu} {off} floor", v, fl)
    check(f"{menu} {off} regret", 1 - v, rg)
    ev = mixture_eval(model, alpha, L, R)
    check(f"{menu} {off} equalized lottery net cause 0 = floor", ev[0]['net'], F(v))
    check(f"{menu} {off} equalized lottery net cause 1 = floor", ev[1]['net'], F(v))
    check(f"{menu} {off} miss if 0", 1 - ev[0]['paid'], m0)
    check(f"{menu} {off} miss if 1", 1 - ev[1]['paid'], m1)
    print(f"     t*={float(t):.9f} alpha={alpha} ({float(alpha):.6f}) first actions {L[3][0]} / {R[3][0]}")

print("== Informed benchmark: endpoints earn one ==")
for menu in ('fixed', 'choice'):
    m = P.Model('AH', menu, FEE)
    check(f"{menu} V(0)", m.solve(F(0))[0], F(1))
    check(f"{menu} V(1)", m.solve(F(1))[0], F(1))

print("== One filing (fixed, AH): Q0+ first, screen after refusal with probability .190027 ==")
model, v, t, alpha, L, R, env = store[('fixed', 'AH')]
check("AH fixed opens with Q0+ (both lines)", F(int(L[3][0] == 'Q0+' and R[3][0] == 'Q0+')), F(1))
# the two trees should differ only after a refusal
diff = [r for r in L[3][1] if L[3][1][r] != R[3][1][r]]
print("     records where the two AH fixed lines differ:", diff)
for r in diff:
    print("       left:", L[3][1][r][0] if L[3][1][r][0] != 'stop' else L[3][1][r],
          " right:", R[3][1][r][0] if R[3][1][r][0] != 'stop' else R[3][1][r])
scr_prob = alpha if L[3][1].get(('decl',), ('stop',))[0] == 'S' else 1 - alpha
check("probability of a screen after refusal", scr_prob, '.190027')

print("== A repeatable policy: missed claims at equal cause weights, .659281 -> .691686 ==")
for menu, pr in (('fixed', '.659281'), ('choice', '.691686')):
    model, v, t, alpha, L, R, env = store[(menu, 'AH')]
    ev = mixture_eval(model, alpha, L, R)
    check(f"AH {menu} minimax rule miss at equal weights", 1 - (ev[0]['paid'] + ev[1]['paid']) / 2, pr)

print("== No initial research: guarantee .455524 with weight 205277/1013172 on fixed F ==")
m0 = P.Model('AH', 'choice', FEE, budget=0, dates=3)
lines = m0.charters
Rg = dict(lines)['R_guard']
Ff = dict(lines)['F_fixed']
wF = (Rg[0] - Rg[1]) / (2 + Rg[0] - Rg[1])
check("weight on fixed F", wF, F(205277, 1013172))
g = -wF + (1 - wF) * Rg[0]
check("guarantee", g, '.455524')
# indifference prior of the two plans and no other charter or O higher there
tind = (Ff[1] - Rg[1]) / ((Rg[0] - Rg[1]) - (Ff[0] - Ff[1]))
best_other = max([P.line_value(J, tind) for lab, J in lines] + [F(0)])
check("at the indifference prior no charter beats the mixture", best_other, g)
check("fast traced R returns", F(int(Rg == (F(8398, 10175), F(3148, 9925)))), F(1))

print("== Theorem 30 proof table and thresholds ==")
mA_fixed = P.Model('A', 'fixed', 0)
v, tA, alpha, L, R, env = minimax(mA_fixed, F(0))
check("fixed: t_A", tA, '.267488577')
check("fixed: v_A", v, '.465022847')
lines_fixed = {tuple(L[1]), tuple(R[1])}
check("fixed: immediate F line present", F(int((F(-1), F(1)) in lines_fixed)), F(1))
check("fixed: screen line present", F(int((F(30187, 50000), F(12949, 31250)) in lines_fixed)), F(1))
mA_choice = P.Model('A', 'choice', 0)
v2, tA2, alpha2, L2, R2, env2 = minimax(mA_choice, F(0))
check("choice: t_A", tA2, '.415717966')
check("choice: v_A", v2, '.676258811')
lc = {tuple(L2[1]), tuple(R2[1])}
check("choice: first screen rule line", F(int((F(1588374671, 2543750000), F(1769479813, 2481250000)) in lc)), F(1))
check("choice: second screen rule line", F(int((F(84029009, 115625000), F(800429, 1250000)) in lc)), F(1))
print("     A fixed lines", L[1], R[1], "| A choice lines", L2[1], R2[1])


def dinkelbach(menu, tA_, vA_):
    m = P.Model('AH', menu, 0)
    f = F(0)
    steps = []
    while True:
        val, vec, nvec, tree = m.solve(tA_, f)
        excess = val - vA_
        steps.append((f, excess, tree[0]))
        if excess <= 0:
            return f, steps
        n = P.line_value(nvec, tA_)
        pre = val + f * n
        f = (pre - vA_) / n


fstar_fixed, steps_fixed = dinkelbach('fixed', tA, v)
check("f* fixed", fstar_fixed, F(10740564421501, 15921917187500))
check("f* fixed decimal", fstar_fixed, '.674577')
for (fp, ex, act), (pf, pe, pa) in zip(steps_fixed, [('0', '.382434', 'Q0+'), ('.382434', '.135973', 'S'), ('.674577', '0', None)]):
    check(f"fixed step: price tested", fp, pf)
    check(f"fixed step: excess", ex, pe)
    print(f"     first service at this step: {act}")
fstar_choice, steps_choice = dinkelbach('choice', tA2, v2)
check("f* choice", fstar_choice, F(62366371594431987, 368417327406250000))
check("f* choice decimal", fstar_choice, '.169282')
for (fp, ex, act), (pf, pe) in zip(steps_choice, [('0', '.169282'), ('.169282', '0')]):
    check("choice step: price tested", fp, pf)
    check("choice step: excess", ex, pe)
    print(f"     first service at this step: {act}")
# floors as a function of the fee around the thresholds
for menu, fs, vA_ in (('fixed', fstar_fixed, v), ('choice', fstar_choice, v2)):
    for f in (fs - F(1, 1000), fs, fs + F(1, 1000)):
        vAH = minimax(P.Model('AH', menu, f))[0]
        rel = '>' if vAH > vA_ else ('=' if vAH == vA_ else '<')
        exp = '>' if f < fs else '='
        check(f"{menu}: AH floor {rel} A floor at f={float(f):.6f} (expected {exp})", F(int(rel == exp)), F(1))

print("== .17 <= f <= .20 claims ==")
for f in (F(17, 100), F(9, 50), F(19, 100), F(1, 5)):
    mAH = P.Model('AH', 'fixed', f)
    vAH, tt, al, LL, RR, _ = minimax(mAH)
    # best lottery of standalone offices: min_t max(V_A(t), V_H(t)); evaluate on merged knots
    mA_, mH_ = P.Model('A', 'fixed', f), P.Model('H', 'fixed', f)
    eA, eH = P.envelope(mA_), P.envelope(mH_)
    lines = [L_[1] for _, L_ in eA] + [L_[1] for _, L_ in eH]
    import itertools
    cand = {F(0), F(1)}
    for a, b in itertools.combinations(lines, 2):
        den = (a[0] - a[1]) - (b[0] - b[1])
        if den:
            tc = (b[1] - a[1]) / den
            if 0 <= tc <= 1:
                cand.add(tc)
    lot = min(max(P.line_value(x, t_) for x in lines) for t_ in cand)
    check(f"f={f}: AH fixed floor > best standalone lottery", F(int(vAH > lot)), F(1))
    check(f"f={f}: AH fixed opens with a targeted inquiry", F(int(LL[3][0].startswith('Q') and RR[3][0].startswith('Q'))), F(1))
    vc = minimax(P.Model('AH', 'choice', f))[0]
    va = minimax(P.Model('A', 'choice', f))[0]
    check(f"f={f}: choice A attains joint guarantee", F(int(vc == va)), F(1))
    if f == F(1, 5):
        check("best standalone lottery at .20", lot, '.623600')
        check("AH fixed mixture value .824517475-f", vAH + f, '.824517475')

print("== Isolating the right to restore (f=.20) ==")
for off, pr in (('A', '.465023'), ('H', '.623600'), ('AH', '.624517')):
    m = P.Model(off, ['fixed', 'slow', 'fast'], FEE)
    check(f"fixed+slow+fast, no tracing: {off}", minimax(m)[0], pr)
m = P.Model('AH', ['fixed', 'slow', 'fast'], FEE)
res = minimax(m)
check("still Q0+ first", F(int(res[3][3][0] == 'Q0+' and res[4][3][0] == 'Q0+')), F(1))
vA_ = minimax(P.Model('A', ['fixed', 'slow', 'fast'], 0), F(0))
fs, _ = dinkelbach(['fixed', 'slow', 'fast'], vA_[1], vA_[0])
check("premium threshold without tracing", fs, '.674577')
check("fixed + fast traced only: floor", minimax(P.Model('AH', ['fixed', 'guard'], FEE))[0], '.676259')
vA_ = minimax(P.Model('A', ['fixed', 'guard'], 0), F(0))
fs, _ = dinkelbach(['fixed', 'guard'], vA_[1], vA_[0])
check("fixed + fast traced only: threshold", fs, '.169282')

print("== Executable rule at f=.20 (choice): first 1 -> F with probability .493365 ==")
model, v, t, alpha, L, R, env = store[('choice', 'AH')]
print("     AH choice first actions:", L[3][0], R[3][0], " alpha", float(alpha))
l1 = L[3][1].get(1), R[3][1].get(1)
pF = None
if l1[0] and l1[1]:
    if l1[0] == ('stop', 'F_fixed') and l1[1] != l1[0]:
        pF = alpha
    elif l1[1] == ('stop', 'F_fixed') and l1[0] != l1[1]:
        pF = 1 - alpha
if pF is None:
    # the minimax lottery of the A office may be the one meant
    model, v, t, alpha, L, R, env = store[('choice', 'A')]
    l1 = L[3][1].get(1), R[3][1].get(1)
    pF = alpha if l1[0] == ('stop', 'F_fixed') else 1 - alpha
check("probability of immediate F on a first 1", pF, '.493365')

print("== Separate the options (f=.20): welfare floor of the regret solution against the charter's own informed benchmark ==")


def own_regret_floor(menu):
    m = P.Model('AH', menu, FEE)
    env = P.envelope(m)
    Vc1, Vc0 = m.solve(F(0))[0], m.solve(F(1))[0]   # informed values in cause 1 and cause 0
    knots = [l for l, _ in env] + [F(1)]
    best = None
    for i, t in enumerate(knots):
        gap = t * Vc0 + (1 - t) * Vc1 - m.solve(t)[0]
        if best is None or gap > best[0]:
            best = (gap, i)
    gap, i = best
    L = env[i - 1][1] if i > 0 else env[0][1]
    R = env[i][1] if i < len(env) else env[-1][1]
    a, b = L[1], R[1]
    alpha = F(1) if a == b else ((Vc0 - b[0]) - (Vc1 - b[1])) / ((a[0] - b[0]) - (a[1] - b[1]))
    p = (alpha * a[0] + (1 - alpha) * b[0], alpha * a[1] + (1 - alpha) * b[1])
    return min(p), gap


for menu, pr in ((['fast'], '.010431'), (['guard'], '.591916'), (['slow'], '.225007'),
                 (['slow_guard'], '.543296'), ('choice', '.676259')):
    check(f"compulsory {menu}: floor of own-benchmark regret solution", own_regret_floor(menu)[0], pr)
    print(f"     (the maximin floor of the same menu is {float(minimax(P.Model('AH', menu, FEE))[0]):.6f})")

print("== Section 11.9 restore table and cheaper inquiry ==")
for off, menu, f, pr in (('H', 'fixed', 0, '.823600'), ('AH', 'fixed', 0, '.828428'),
                         ('H', 'fixed', FEE, '.623600'), ('AH', 'fixed', FEE, '.628428'),
                         ('A', 'choice', FEE, '.683817'), ('AH', 'choice', FEE, '.683817'),
                         ('H', 'choice', 0, '.839117'), ('AH', 'choice', 0, '.839117')):
    check(f"t=1/2 {off} {menu} f={f}", P.Model(off, menu, f).solve(F(1, 2))[0], pr)
best_single_fixed0 = max(P.Model(o, 'fixed', 0).solve(F(1, 2))[0] for o in ('A', 'H'))
check("best single, fixed, f=0", best_single_fixed0, '.823600')
best_single_choice = max(P.Model(o, 'choice', FEE).solve(F(1, 2))[0] for o in ('A', 'H'))
check("best single, choice, f=.20", best_single_choice, '.683817')
check("AH guarantee, choice, f=0", minimax(P.Model('AH', 'choice', 0))[0], '.835417')
check("H guarantee, choice, f=0", minimax(P.Model('H', 'choice', 0))[0], '.829357')

print()
print(f"{count} comparisons, {len(fails)} failures")
for f_ in fails:
    print("  failed:", f_)
print("RESULT: PASS" if not fails else "RESULT: FAIL")
