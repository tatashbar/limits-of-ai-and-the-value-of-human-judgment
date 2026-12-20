"""Renewal model of Section 10 and Appendix F (sections F.2-F.4, F.6, F.7), rebuilt from the text.

Exact arithmetic (fractions).  Units: one dynamic unit = .05 original units; flows per quarter,
normalized by (1-beta).  Cause b=0 favours the registry R, b=1 the assisted channel F.
Checks every printed number of Section 10 and of Appendix F, sections F.3 (accounting), F.6
(expiry prices), F.7 (standing), and Theorems 28-29 / Proposition 10 as far as they are numeric.
"""
from fractions import Fraction as Fr

F = Fr
fails = []
count = 0


def check(name, computed, printed, tol=None):
    """printed given as a string; agreement means computed rounds to printed at its precision."""
    global count
    count += 1
    if isinstance(printed, Fr):
        ok = computed == printed
        shown = str(printed)
    else:
        s = printed
        neg = s.startswith('-')
        digits = len(s.split('.')[1]) if '.' in s else 0
        p = Fr(s)
        half = Fr(1, 2 * 10 ** digits) if tol is None else Fr(tol)
        ok = abs(computed - p) <= half
        shown = s
    print(f"{'ok  ' if ok else 'FAIL'} {name}: printed {shown}, computed {float(computed):.12f}")
    if not ok:
        fails.append(name)


# ---- benchmark primitives ----
BETA = F(9, 10)
ELL = F(4, 5)        # linkage probability
E_SHARE = F(1, 100)
Z = F(1, 10)
KAPPA = F(1, 10)
A_HIT = F(1, 2)
C_CHECK = F(1, 5)
R_HARM = {0: F(1, 5), 1: F(1, 4)}
Q_DIRECT = {0: F(1, 20), 1: F(3, 20)}


def quarter_lines(j, b):
    """Expected per-quarter change relative to O, original units, for filing j in cause b.
    Returns dict: eligible, other, treasury (before petition/audit/change costs), paid share,
    adoption, Pr(P=3), Pr(P<3), M (other group's loss), G (eligible gross gain)."""
    # ledger of Section 2.4: eligible P-2, other N-2, treasury 4-P-N on adopted paths
    if j == 'R':
        rb = R_HARM[b]
        paths = [  # (prob, P, N)  adopted paths; failure .20 keeps O (zero change)
            (F(3, 10), 3, 0),          # good execution
            (F(1, 10), 0, 1),          # bad (mistaken) execution
            (rb, 1, 1),                # harmful fallback
            (F(2, 5) - rb, 3, 0),      # full fallback
        ]
        prep = F(1, 20)
    else:
        qb = Q_DIRECT[b]
        paths = [(qb, 3, 0)]           # refusal leaves O
        prep = F(1, 10)
    elig = sum(p * (P - 2) for p, P, N in paths)
    oth = sum(p * (N - 2) for p, P, N in paths)
    tre = sum(p * (4 - P - N) for p, P, N in paths) - prep
    adopt = sum(p for p, P, N in paths)
    p3 = sum(p for p, P, N in paths if P == 3)
    paid = sum(p * P for p, P, N in paths) / 3
    M = 2 * adopt - sum(p * N for p, P, N in paths)
    G = sum(p * P for p, P, N in paths) - 2 * adopt
    return dict(elig=elig, oth=oth, tre=tre, net=2 * elig + oth + tre, adopt=adopt, p3=p3,
                plow=1 - p3, paid=paid, M=M, G=G)


def hazard(j, b, g, d, ell=ELL):
    q = quarter_lines(j, b)
    DL = BETA ** (1 + d)
    if g == 0:
        return F(0), F(0)
    petition = DL * g * q['M'] >= Z
    p = ell * q['plow'] if petition else F(0)
    return p, g * p


def account(j, b, g, d, r, ell=ELL, a=A_HIT, c=C_CHECK, kappa=KAPPA):
    """Normalized discounted account (dynamic units) for initial filing j in cause b with
    review gain g, delay d, tracing rate r.  Returns dict with eligible, other, treasury, net,
    paid, changes, X, Y, h, p."""
    w = 1 - BETA
    D = BETA ** (1 + d)
    p, h = hazard(j, b, g, d, ell)
    X = D * h / (1 - D + D * h) if h else F(0)
    Y = D * r * a / (1 - D + D * r * a) if r * a else F(0)
    U = quarter_lines(j, b)
    star = 'R' if b == 0 else 'F'
    Us = quarter_lines(star, b)
    occ_a, occ_c = 1 - X, X * Y
    elig = 20 * (occ_a * U['elig'] + occ_c * Us['elig'])
    oth = 20 * (occ_a * U['oth'] + occ_c * Us['oth']) - 20 * E_SHARE * Z * w * p / (1 - D + D * h)
    audit = w * X * r * c / (1 - D + D * r * a) if r else F(0)
    tre = 20 * (occ_a * U['tre'] + occ_c * Us['tre']) - audit - w * kappa * X * (1 + Y)
    net = 2 * elig + oth + tre
    paid = occ_a * U['paid'] + occ_c * Us['paid']
    changes = w * X * (1 + Y)
    adopt = occ_a * U['adopt'] + occ_c * Us['adopt']
    return dict(elig=elig, oth=oth, tre=tre, net=net, paid=paid, changes=changes, X=X, Y=Y,
                h=h, p=p, adopt=adopt)


def avg(d1, d2, key):
    return (d1[key] + d2[key]) / 2


print("== Section 10.3 petition table ==")
for (j, b, adopt, p3, M, plow, first) in [
        ('R', 0, '.80', '.50', '1.30', '.50', F(10, 117)),
        ('R', 1, '.80', '.45', '1.25', '.55', F(4, 45)),
        ('F', 1, '.15', '.15', '.30', '.85', F(10, 27)),
        ('F', 0, '.05', '.05', '.10', '.95', None)]:
    q = quarter_lines(j, b)
    check(f"{j},{b} adoption", q['adopt'], adopt)
    check(f"{j},{b} Pr(P=3)", q['p3'], p3)
    check(f"{j},{b} M", q['M'], M)
    check(f"{j},{b} Pr(P<3)", q['plow'], plow)
    gfirst = Z / (BETA * q['M'])
    if first is None:
        check(f"{j},{b} first gain infeasible (>1)", F(int(gfirst > 1)), F(1))
    else:
        check(f"{j},{b} first gain", gfirst, first)
# coverage sentence: .30+.40-r_b and .10+r_b
check("R cause1 P=3 share .30+.40-r_1", F(3, 10) + F(2, 5) - R_HARM[1], '.45')

print("== Theorem 28 example (Loss of evidence) ==")
check("approval failure, linked, petition, cut", F(1, 5) * ELL * F(3, 4), '.12')

print("== Theorem 29: tracing price ==")
ctrace = A_HIT * BETA * (1 / (1 - BETA) - KAPPA)
check("c_trace at a=.5", ctrace, '4.455')


def trace_value(rbar, c, a=A_HIT, d=0):
    """value iteration check of the fixed point in the proof of Theorem 29"""
    D = BETA ** (1 + d)
    w = 1 - BETA
    ct = a * D * (1 / w - KAPPA)
    v = rbar * (ct - c) / (1 - D + D * rbar * a) if ct > c else F(0)
    # verify fixed point of the operator max over x in {0, rbar} (affine in x)
    best = max(-x * c + D * ((1 - x * a) * v + x * a * (1 / w - KAPPA)) for x in (F(0), rbar))
    return v, best


for rbar in (F(1), F(1, 2)):
    for c in (F(1, 5), F(4), F(891, 200), F(5)):
        v, best = trace_value(rbar, c)
        count_ok = v == best
        check(f"trace fixed point rbar={rbar} c={c}", F(int(count_ok)), F(1))

print("== Section 10.5 renewal table (initial R, causes weighted 1/2) ==")
rows = [("Fixed", 0, 0, ('1.000', '-25.500', '23.500', '.0000', '.5500', '0')),
        ("Slow", F(1, 5), 0, ('.581', '-14.538', '13.378', '.0026', '.3135', '.0430')),
        ("Fast", F(3, 4), 0, ('.270', '-6.664', '6.123', '-.0004', '.1437', '.0739')),
        ("Slow with tracing", F(1, 5), 1, ('1.466', '-20.076', '17.478', '.3355', '.4377', '.0782')),
        ("Fast with tracing", F(3, 4), 1, ('1.785', '-16.262', '13.263', '.5713', '.3588', '.1343'))]
for name, g, r, printed in rows:
    a0 = account('R', 0, g, 0, r)
    a1 = account('R', 1, g, 0, r)
    for key, pr in zip(('elig', 'oth', 'tre', 'net', 'paid', 'changes'), printed):
        check(f"{name} {key}", avg(a0, a1, key), pr)

print("== Fast traced registry in Appendix F.4 ==")
a0 = account('R', 0, F(3, 4), 0, 1)
a1 = account('R', 1, F(3, 4), 0, 1)
check("fast traced R cause 0", a0['net'], F(8398, 10175))
check("fast traced R cause 1", a1['net'], F(3148, 9925))

print("== Section 10.6 extension of authority ==")
check("break-even 2aD/(1-beta) at a=.5 (value 9)", 2 * A_HIT * BETA / (1 - BETA), '9')

print("== Section 10.7 reporting speed ==")
q = quarter_lines('F', 1)
check("benefit d=0 .9(.38)(.30)", BETA * F(38, 100) * q['M'], '.1026')
check("benefit d=1", BETA ** 2 * F(38, 100) * q['M'], '.09234')
p, h = hazard('F', 1, F(38, 100), 0)
check("hazard at g=.38 d=0", h, '.2584')
p1, h1 = hazard('F', 1, F(38, 100), 1)
check("no petition at d=1 (hazard 0)", h1, F(0))
check("welfare F cause1 g=.38 d=1 (no petition) equals 1", account('F', 1, F(38, 100), 1, 1)['net'], F(1))
check("welfare F cause1 g=.38 d=0 tracing", account('F', 1, F(38, 100), 0, 1)['net'], '.83062')
for d in (0, 1):
    check(f"hazard R cause1 g=.75 d={d}", hazard('R', 1, F(3, 4), d)[1], '.33')
check("R cause1 g=.75 d=1 tracing", account('R', 1, F(3, 4), 1, 1)['net'], '-.04901')
check("R cause1 g=.75 d=0 tracing", account('R', 1, F(3, 4), 0, 1)['net'], '.31718')

print("== Outage table (R, cause 1, g=.75, tracing) ==")
for rho, fresh, perm in [(F(0), '.374899', '.331573'), (F(1, 2), '.348048', '.220609'),
                         (F(1), '.317179', '.109645')]:
    qq = F(1, 25) + F(4, 25) * rho
    check(f"masses nonnegative rho={rho}", F(int(min(F(1, 5) - qq, F(3, 5) + qq) >= 0)), F(1))
    jf = account('R', 1, F(3, 4), 0, 1, ell=1 - qq)['net']
    jp = (1 - qq) * account('R', 1, F(3, 4), 0, 1, ell=F(1))['net'] + qq * account('R', 1, F(3, 4), 0, 1, ell=F(0))['net']
    check(f"fresh rho={rho}", jf, fresh)
    check(f"permanent rho={rho}", jp, perm)

print("== Proposition 10 and expiry table (initial R, cause 1, fast review with tracing, d=0) ==")
D = BETA
w = 1 - BETA
base = account('R', 1, F(3, 4), 0, 1)
star = account('F', 1, F(3, 4), 0, 1)
Us = quarter_lines('F', 1)
for K, net, paid, ch in [(1, '.043367', '.194952', '.344037'), (4, '.176057', '.210073', '.243231'),
                         (12, '.275252', '.221377', '.167872')]:
    fac = base['X'] * base['Y'] * D ** K / (1 - star['X'] * base['Y'] * D ** K)
    check(f"K={K} net", base['net'] + fac * (star['net'] - 20 * Us['net']), net)
    check(f"K={K} paid", base['paid'] + fac * (star['paid'] - Us['paid']), paid)
    check(f"K={K} changes", base['changes'] + fac * (star['changes'] - 0), ch)
check("permanent net", base['net'], '.317179')
check("permanent paid", base['paid'], '.226154')
check("permanent changes", base['changes'], '.136020')

# Independent check of the expiry formula by solving the block-level linear system directly
def expiry_direct(K, key):
    """Markov chain on block states: A0 (initial R reviewed), S0 (suspended, before 1st cert),
    P_i (protected block i of K), A* (matching F reviewed), S* (suspended after expiry).
    Values per block start, normalized: flow per block = (1-D) * quarterly line (since d=0, L=1)."""
    import itertools
    hA, h_s = base['h'], star['h']
    ra = A_HIT
    U0 = quarter_lines('R', 1)
    def flow(state):
        if key == 'net':
            if state == 'A0':
                return 20 * U0['net'] - 20 * E_SHARE * Z * base['p']
            if state == 'Astar':
                return 20 * Us['net'] - 20 * E_SHARE * Z * star['p']
            if state.startswith('P'):
                return 20 * Us['net']
            return -C_CHECK  # suspended: one attempt per block, r=1
        if key == 'paid':
            return U0['paid'] if state == 'A0' else (Us['paid'] if state == 'Astar' or state.startswith('P') else 0)
        return F(0)
    def change_cost(frm, to):
        moved = (frm in ('A0', 'Astar') and to in ('S0', 'Sstar')) or (frm in ('S0', 'Sstar') and to.startswith('P'))
        if key == 'net':
            return -KAPPA if moved else F(0)
        if key == 'changes':
            return F(1) if moved else F(0)
        return F(0)
    states = ['A0', 'S0'] + [f'P{i}' for i in range(1, K + 1)] + ['Astar', 'Sstar']
    trans = {
        'A0': [('A0', 1 - hA), ('S0', hA)],
        'S0': [('S0', 1 - ra), ('P1', ra)],
        'Astar': [('Astar', 1 - h_s), ('Sstar', h_s)],
        'Sstar': [('Sstar', 1 - ra), ('P1', ra)],
    }
    for i in range(1, K + 1):
        trans[f'P{i}'] = [(f'P{i+1}' if i < K else 'Astar', F(1))]
    # unnormalized PV at block start: V(s) = flow(s) + D * sum P(s->t)(cost(s,t)/(1)... ) ; change cost at
    # the start of the next block: discounted by D.  Normalization multiplies by w.
    # quarterly flow lasts one quarter (d=0): PV of flow = flow (paid at quarter start); petition
    # and audit costs in the same quarter.
    n = len(states)
    idx = {s: i for i, s in enumerate(states)}
    import sympy  # exact linear solve
    Mx = sympy.zeros(n, n)
    rhs = sympy.zeros(n, 1)
    for s in states:
        i = idx[s]
        Mx[i, i] += 1
        tot = sympy.Rational(flow(s).numerator, flow(s).denominator)
        for t, pr in trans[s]:
            Mx[i, idx[t]] -= sympy.Rational((D * pr).numerator, (D * pr).denominator)
            cc = D * pr * change_cost(s, t)
            tot += sympy.Rational(cc.numerator, cc.denominator)
        rhs[i] = tot
    sol = Mx.LUsolve(rhs)
    val = sol[idx['A0']] * sympy.Rational(1, 10)
    return F(int(sympy.fraction(val)[0]), int(sympy.fraction(val)[1]))

for K, net, paid, ch in [(1, '.043367', '.194952', '.344037'), (4, '.176057', '.210073', '.243231'),
                         (12, '.275252', '.221377', '.167872')]:
    check(f"K={K} net, direct block chain", expiry_direct(K, 'net'), net)
    check(f"K={K} paid, direct block chain", expiry_direct(K, 'paid'), paid)
    check(f"K={K} changes, direct block chain", expiry_direct(K, 'changes'), ch)

print("== Proposition 10 long-run shares (formula check by renewal-reward simulation-free algebra) ==")
# cycle durations K, Geom(h*) mean 1/h*, Geom(u) mean 1/u -> share off register (1/u)/(K+1/h*+1/u)
for K in (1, 4):
    hs, u = star['h'], A_HIT
    share = (1 / u) / (K + 1 / hs + 1 / u)
    check(f"long-run off-register share K={K} is in (0,1)", F(int(0 < share < 1)), F(1))

print("== Appendix F.6 expiry prices ==")
# A_b: reviewed matching filing, tracing disabled, including charge for suspension
A0 = account('R', 0, F(3, 4), 0, 0)
A1 = account('F', 1, F(3, 4), 0, 0)
check("A_0", A0['net'], F(193, 740))
check("A_1", A1['net'], F(1881, 11180))
for b, Ab, Xs, printed in [(0, A0['net'], A0['X'], ('1.461284', '2.272581', '3.515540')),
                           (1, A1['net'], A1['X'], ('1.086400', '1.999290', '3.397898'))]:
    for K, pr in zip((1, 4, 12), printed):
        Bb = (1 - D ** K * (1 - Ab)) / w - KAPPA
        check(f"price cause {b} K={K}", A_HIT * D * Bb, pr)
    check(f"price cause {b} permanent", A_HIT * D * (1 / w - KAPPA), '4.455')
# interpretation: at c=1.2, K=1 only cause 0 merits tracing; at .2 both do
p0 = A_HIT * D * ((1 - D * (1 - A0['net'])) / w - KAPPA)
p1 = A_HIT * D * ((1 - D * (1 - A1['net'])) / w - KAPPA)
check("c=1.2: cause0 traces, cause1 not", F(int(p0 > F(6, 5) > p1)), F(1))
# fixed point of the expiry recursion
for b, Ab, Xs in [(0, A0['net'], A0['X']), (1, A1['net'], A1['X'])]:
    for K in (1, 4, 12):
        Bb = (1 - D ** K * (1 - Ab)) / w - KAPPA
        lam = D ** K * Xs
        for c in (F(1, 5), F(6, 5), F(3)):
            for rbar in (F(1), F(1, 3)):
                v = rbar * max(A_HIT * D * Bb - c, 0) / (1 - D + D * rbar * A_HIT * (1 - lam))
                best = max(-x * c + D * ((1 - x * A_HIT) * v + x * A_HIT * (Bb + lam * v)) for x in (F(0), rbar))
                if best != v:
                    fails.append(f"expiry fixed point b={b} K={K} c={c}")
                count += 1
print("expiry fixed points checked")

print("== Appendix F.7 standing table ==")
for j, b, M, G, slow, fast in [('R', 0, '1.30', '.10', F(59, 126), F(67, 378)),
                               ('R', 1, '1.25', '0', F(4, 9), F(16, 135)),
                               ('F', 1, '.30', '.15', None, F(161, 243)),
                               ('F', 0, '.10', '.05', None, None)]:
    q = quarter_lines(j, b)
    check(f"{j},{b} M", q['M'], M)
    check(f"{j},{b} G", q['G'], G)
    for g, pr in ((F(1, 5), slow), (F(3, 4), fast)):
        lam = (Z / (BETA * g) + q['G']) / (q['M'] + q['G'])
        if pr is None:
            check(f"{j},{b} g={g} infeasible", F(int(lam > 1)), F(1))
        else:
            check(f"{j},{b} g={g} critical weight", lam, pr)

print()
print(f"{count} comparisons, {len(fails)} failures")
for f_ in fails:
    print("  failed:", f_)
print("RESULT: PASS" if not fails else "RESULT: FAIL")
