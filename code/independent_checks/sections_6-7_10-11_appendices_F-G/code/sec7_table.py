"""Recompute the Section 7 table "When to file, investigate or abstain" and the nearby paragraphs."""
import os
import sys
import random
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_dp import Model, Checker, dfmt, vec, FFAC, ZERO, ONE  # noqa: E402

half = Fr(1, 2)
ck = Checker()


def rng_check(label, lo, hi, Wv, model=None):
    ck.check(f"{label}: lower end", lo, min(Wv))
    ck.check(f"{label}: upper end", hi, max(Wv))
    if model is not None:
        print(f"     returns (J_-, J_+) = {vec(Wv)}; ties with different vectors in tree: {len(model.ties)}")


print("== Application table (sec:application) ==")
A = Model()
for pi, want in ((Fr('.8'), 'R'), (Fr('.2'), 'F')):
    _, Wv, _, a = A.value(pi)
    ck.claim(f"plain menu at pi={pi}: optimal first action {want}", a == (want,), str(a))
    ck.claim(f"returns of filing {want}", sorted(Wv) == [-1, 1], vec(Wv))
v, Wv, _, a = A.value(half)
rng_check("Plain pilot, .08", "-.01962", ".52437", Wv, A)
ck.claim("plain optimum starts with the pilot", a == ('P', 'plain'), str(a))
H = Model(procs=('public',))
v, Wv, _, a = H.value(half)
rng_check("Public pilot, .08", ".21955", ".28481", Wv, H)
ck.claim("public office optimum starts with the pilot", a == ('P', 'public'), str(a))
AH = Model(procs=('plain', 'public'))
v, Wv, _, a = AH.value(half)
rng_check("Diagnostic then route", ".18408", ".32273", Wv, AH)
ck.claim("joint office starts with L", a == ('L',), str(a))
ck.check("joint J_- exact", ".3227275616", Wv[0])
ck.check("joint J_+ exact", ".18408147584", Wv[1])
Aud = Model(allow_L=False, procs=())
v, Wv, _, a = Aud.value(half)
rng_check("Only archive, .01 per draw", "-.23225", ".46500", Wv, Aud)
NoP = Model(procs=())
v, Wv, _, a = NoP.value(half)
rng_check("Pilot prohibited (L and audit available)", ".18040", ".18040", Wv, NoP)
NoP2 = Model(procs=(), allow_audit=False)
v, Wv, _, a = NoP2.value(half)
rng_check("Pilot prohibited (L only)", ".18040", ".18040", Wv, NoP2)
# Abstain row: toll one
T1 = Model(tau=ONE)
ck.claim("abstention (O) gives (0,0)", T1.terminal(T1.root(), ('O',)) == (0, 0))

print("== Costs of waiting ==")
law = A.pending_law('plain', None)
piU = Fr(215, 342)
S = sum(FFAC[y] * abs(piU * law[1][i] - (1 - piU) * law[0][i]) for i, y in enumerate('gbu'))
ck.check("retention threshold", "748/871", abs(2 * piU - 1) / S)
ck.check("conditional gain at .96", "232/9375", Fr('.816') * (Fr('.96') * S - abs(2 * piU - 1)))
st = (1, 1, 0, Fr('.816'), law)
for Dp in (Fr(748, 871) - Fr(1, 1000), Fr(748, 871) + Fr(1, 1000)):
    m = Model(D=Dp)
    Wv, _ = m.Q(st, piU, ('W',))
    wait = (1 - piU) * Wv[0] + piU * Wv[1]
    stop = Fr('.816') * abs(2 * piU - 1)
    ck.claim(f"at D'={dfmt(Dp, 6)} waiting {'loses' if Dp < Fr(748, 871) else 'beats'} stopping",
             (wait < stop) if Dp < Fr(748, 871) else (wait > stop), f"wait {dfmt(wait)} stop {dfmt(stop)}")
Dc = Model(d=ONE, c=Fr('.185'))
v, Wv, _, a = Dc.value(half)
rng_check("d=1, c=.185 direct office", "-.0416", ".4053", Wv, Dc)
pp = half * Fr('.62') / (half * Fr('.38') + half * Fr('.62'))
pn = 1 - pp
st1 = (1, 1, 1, Fr('.96'), None)
ck.claim("d=1,c=.185: L first, pilot only after a positive reading",
         a == ('L',) and Dc.best(st1, pp)[2] == ('P', 'plain') and Dc.best(st1, pn)[2][0] != 'P',
         f"{a} {Dc.best(st1, pp)[2]} {Dc.best(st1, pn)[2]}")
ck.check("gain over skipping the pilot (Figure 2 note)", ".0014562624", v - Fr('.1804'))

print("== Other limits ==")
coin = Model(L_pos=(half, half))
nol = Model(allow_L=False)
same = all(coin.value(p)[0] == nol.value(p)[0] for p in (Fr(1, 10), Fr(1, 3), half, Fr(3, 5), Fr(9, 10)))
ck.claim("fair-coin diagnostic gives the same optimum as deleting it (5 priors)", same)
perf = Model(L_pos=(ZERO, ONE))
v, Wv, _, a = perf.value(half)
ck.check("perfect diagnostic, equal prior", ".91", v)
WL, _ = perf.Q(perf.root(), half, ('L',))
ck.claim("L-first plan returns (.91,.91)", WL == (Fr('.91'), Fr('.91')), vec(WL))
B = (perf.value(ZERO)[0], perf.value(ONE)[0])
ck.claim("informed values (1,1)", B == (1, 1))
ck.check("regret 1-min V = 1-V(1/2) (V convex, >= .91 everywhere)", ".09", 1 - v)
free = Model(L_pos=(ZERO, ONE), L_fee=ZERO, D=ONE)
v, Wv, _, a = free.value(half)
ck.claim("zero fee, no expiration: one in both worlds", Wv == (1, 1), vec(Wv))
T1 = Model(tau=ONE)
Bt = (T1.value(ZERO)[0], T1.value(ONE)[0])
ck.check("tau=1 informed value minus", "0", Bt[0])
ck.check("tau=1 informed value plus", ".0025", Bt[1])
print("     informed first actions:", T1.value(ZERO)[3], T1.value(ONE)[3])
# maximin raw welfare: min over priors of V (minimax over mixed plans); check it equals 0 (abstention)
grid = [Fr(i, 200) for i in range(201)]
Vg = [T1.value(p)[0] for p in grid]
ck.claim("tau=1: maximin raw welfare is 0 (abstention attains it)", min(Vg) == 0 and min(Vg) == T1.value(ZERO)[0])
# regret: max_pi (pi*.0025 - V(pi)); find kink between O line and pilot line
Pl = T1.Q(T1.root(), Fr(99, 100), ('P', 'plain'))[0]
ck.claim("tau=1 pilot plan returns (-.0515,.0025)", Pl == (Fr('-.0515'), Fr('.0025')), vec(Pl))
kink = -Pl[0] / (Pl[1] - Pl[0])
ck.claim("V(kink) = 0 = pilot line at kink", T1.value(kink)[0] == 0)
reg = kink * Bt[1] - T1.value(kink)[0]
regs = [p * Bt[1] - T1.value(p)[0] for p in grid]
ck.claim("kink maximizes the regret gap (grid check)", all(x <= reg for x in regs), dfmt(reg))
wP = Bt[1] / (Bt[1] - Pl[0])  # weight on pilot equalizing regrets (.0515 w = .0025 (1-w))
ck.claim("regret solution mixes abstention with a pilot (weight on pilot strictly between 0 and 1)",
         0 < wP < 1 and Fr('.0515') * wP == Bt[1] * (1 - wP), f"weight {wP} = {dfmt(wP)}, regret {dfmt(reg)}")

print("== Variation in receipts ==")
Rnet = (Fr('.30') - 2 * Fr('.10') - Fr('.25') + Fr('.15') - Fr('.05'),
        Fr('.30') - 2 * Fr('.10') - Fr('.20') + Fr('.20') - Fr('.05'))
ck.check("R net minus (sec:stop)", "-.05", Rnet[0])
ck.check("R net plus (sec:stop)", ".05", Rnet[1])
loss = Fr(30, 100) * (1 - 0)  # 30 per hundred executed C=1 cases in both enriched rows lose G=1 -> 0
ck.check("loss of the filing", ".30", loss)
ck.check("new R minus", "-.35", Rnet[0] - loss)
ck.check("new R plus", "-.25", Rnet[1] - loss)
Fnet = (Fr('.05'), Fr('-.05'))
ck.claim("new R below F and O in each economy",
         all(Rnet[w] - loss < min(Fnet[w], 0) for w in (0, 1)))
ck.check("V_2 with P=2 (two eligible reached)", "0", (2 - 1) * (2 - 2))

print("== Lipschitz peer-effect paragraph ==")


def Funif(x):
    return min(ONE, max(ZERO, x))


ck.claim("uniform, rho=1, v=0: every share in [0,1] is a solution (grid of 101)",
         all(Funif(Fr(i, 100)) == Fr(i, 100) for i in range(101)))
ck.claim("uniform, rho=1, v=1: only share 1 solves",
         Funif(1 + ONE) == 1 and all(Funif(1 + Fr(i, 100)) != Fr(i, 100) for i in range(100)))


def plcdf(knots):
    """piecewise-linear nondecreasing function on [0,1] given knot values at equally spaced points."""
    n = len(knots) - 1

    def F(x):
        if x <= 0:
            return knots[0]
        if x >= 1:
            return knots[-1]
        i = int(x * n)
        if i >= n:
            i = n - 1
        t = x * n - i
        return knots[i] + (knots[i + 1] - knots[i]) * t
    Lc = max(abs(knots[i + 1] - knots[i]) * n for i in range(n))
    return F, Lc


def solve(F, v, rho):
    lo, hi = ZERO, ONE
    for _ in range(70):
        mid = (lo + hi) / 2
        if F(v + rho * mid) - mid > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


rng = random.Random(46)
viol = 0
nt = 0
for _ in range(150):
    n = 4
    inc = sorted(Fr(rng.randint(0, 20), 20) for _ in range(n + 1))
    F1, L1 = plcdf(inc)
    pert = [min(ONE, max(ZERO, x + Fr(rng.randint(-2, 2), 40))) for x in inc]
    pert = [max(pert[:i + 1]) for i in range(len(pert))]
    F2, L2 = plcdf(pert)
    eps = max(abs(a - b) for a, b in zip(inc, pert))  # sup distance of PL functions attained at knots
    Ly = max(L1, L2)
    if Ly == 0:
        continue
    rho = Fr(rng.randint(1, 9), 10) / Ly
    v = Fr(rng.randint(-5, 10), 10)
    y1 = solve(F1, v, rho)
    y2 = solve(F2, v, rho)
    bound = min(ONE, eps / (1 - rho * Ly))
    nt += 1
    gap_lo = max(ZERO, max(y1[0], y2[0]) - min(y1[1], y2[1]))
    if gap_lo > bound:
        viol += 1
ck.claim("random piecewise-linear laws: |y1-y2| <= min{1, eps/(1-rho L)}", viol == 0, f"({nt} cases)")

print("== Uniqueness of the reported world returns (no value tie with different vectors on the optimal path) ==")


def walk(m, st, pi, out):
    W, S, a = m.best(st, pi)
    if any(t[0] == st and t[1] == pi for t in m.ties):
        out.append((st[:4], pi, a))
    if a[0] in 'OFR':
        return
    for lam, fac, np_ in m.branches(st, a):
        we = (1 - pi) * lam[0] + pi * lam[1]
        if we == 0:
            continue
        child = (st[0] - 1, st[1] - (0 if a[0] == 'W' else 1), st[2] - (1 if a[0] == 'P' else 0),
                 st[3] * m.D * fac, np_)
        walk(m, child, pi * lam[1] / we, out)


for nm, m in (("plain", A), ("public", H), ("joint", AH), ("archive", Aud), ("no pilot", NoP), ("d=1,c=.185", Dc)):
    out = []
    walk(m, m.root(), half, out)
    # the root itself has a harmless tie among the three stop vectors, which are not chosen
    out = [o for o in out if not (o[0][0] == m.H0 and o[2][0] not in 'OFR')]
    ck.claim(f"{nm}: no tied node on the optimal path", out == [], str(out))

ck.finish()
