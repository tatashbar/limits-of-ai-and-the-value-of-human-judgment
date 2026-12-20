"""Recompute the printed numbers of Section 6 (06_training.tex) with the exact pilot DP."""
import os
import sys
import random
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_dp import Model, Checker, dfmt, vec, CELLS, SIGNALS, vote, TFAC, ZERO, ONE  # noqa: E402

half = Fr(1, 2)
ck = Checker()
PROCS5 = ('plain', 'private', 'public', 'binding', 'sponsor')


def mean(v):
    return (v[0] + v[1]) / 2


# =====================================================================================
print("== sec:ai ==")
ck.check("offline estimate .30-2(.10)-.05", ".05", Fr('.30') - 2 * Fr('.10') - Fr('.05'))
A = Model()
ck.claim("R at k=1 returns (-1,1)", A.terminal(A.root(), ('R',)) == (-1, 1))
ck.check("regret of filing R (informed B=(1,1))", "2", max(1 - (-1), 1 - 1))
ck.check("regret of retaining O", "1", max(1 - 0, 1 - 0))
Aud = Model(allow_L=False, procs=())
v, Wv, _, a = Aud.value(half)
ck.check("audits only, equal prior", ".116375", v)
print("     audits-only returns", vec(Wv), "first action", a)
# policy description: positive first audit -> R ; negative -> second audit, follow sign
root = Aud.root()
p_pos = half * Fr(20, 40) / (half * Fr(15, 40) + half * Fr(20, 40))
p_neg = half * Fr(20, 40) / (half * Fr(25, 40) + half * Fr(20, 40))
st1 = (1, 1, 1, Fr('0.96'), None)
_, _, a_pos = Aud.best(st1, p_pos)
_, _, a_neg = Aud.best(st1, p_neg)
ck.claim("after favorable audit: file R", a_pos == ('R',), str(a_pos))
ck.claim("after unfavorable audit: second audit", a_neg == ('A',), str(a_neg))
st2 = (0, 0, 1, Fr('0.96') ** 2, None)
p2pos = p_neg * Fr(1, 2) / (p_neg * Fr(1, 2) + (1 - p_neg) * Fr(3, 8))
p2neg = p_neg * Fr(1, 2) / (p_neg * Fr(1, 2) + (1 - p_neg) * Fr(5, 8))
_, _, a2p = Aud.best(st2, p2pos)
_, _, a2n = Aud.best(st2, p2neg)
ck.claim("second audit: follow sign", a2p == ('R',) and a2n == ('F',), f"{a2p} {a2n} (posteriors {p2pos}, {p2neg})")
ck.check("adaptive, all three sources, plain", ".252376112", A.value(half)[0])

# shared errors
s = Fr('0.62')


def majority(xi):
    # with prob xi one shared draw (accuracy s), else majority of three independent readings
    p3 = 3 * s ** 2 * (1 - s) + s ** 3
    return xi * s + (1 - xi) * p3


ck.check("3s^2-2s^3 equals P(majority correct, independent)", str(3 * s ** 2 - 2 * s ** 3),
         3 * s ** 2 * (1 - s) + s ** 3)


def diag_one_date(xi):
    acc = majority(xi)
    m = Model(H0=1, L_pos=(1 - acc, acc))
    return m.first(half, ('L',))[0]


for xi in (ZERO, Fr(1, 3), ONE, Fr(127601, 226176)):
    ck.check(f"diagnostic worth at xi={xi}", str(Fr('.1804') + Fr('.10856448') * (1 - xi)), diag_one_date(xi),
             exact=True)
pil1 = Model(H0=1).first(half, ('P', 'plain'))[0]
ck.check("one-date plain pilot", ".227716", pil1)
xi_star = 1 - (pil1 - Fr('.1804')) / Fr('.10856448')
ck.check("threshold xi", "127601/226176", xi_star)
m1 = Model(H0=1, L_pos=(1 - majority(xi_star), majority(xi_star)))
best_alt = max(m1.first(half, a)[0] for a in (('O',), ('A',), ('P', 'plain')))
ck.claim("one-date alternatives: pilot is the best non-diagnostic action", best_alt == pil1, dfmt(best_alt))
# smaller menu (original units, no expiration)
sm = (Fr('-.05') * Fr(3, 8) - Fr('.002'), Fr('.05') * Fr(1, 2) - Fr('.002'))
ck.check("smaller menu minus", "-.02075", sm[0])
ck.check("smaller menu plus", ".023", sm[1])
ck.check("smaller menu mean", ".001125", mean(sm))

# =====================================================================================
print("== Theorem th:reward (first divergence): random exact tests ==")


def lam_star(pairs):
    Ws = max(p[0] for p in pairs)
    Ss = max(p[1] for p in pairs if p[0] == Ws)
    cands = [(Ws - W) / (Ws - W + S - Ss) for W, S in pairs if S > Ss]
    return (min(cands) if cands else ONE), Ws, Ss


def maximizers(pairs, lam):
    vals = [(1 - lam) * W + lam * S for W, S in pairs]
    m = max(vals)
    return [i for i, v_ in enumerate(vals) if v_ == m]


rng = random.Random(20261219)
bad = 0
ntest = 0
for trial in range(4000):
    n = rng.randint(1, 7)
    den = rng.choice([1, 2, 3, 5, 10])
    pairs = [(Fr(rng.randint(-6, 6), den), Fr(rng.randint(-6, 6), den)) for _ in range(n)]
    if rng.random() < .3:  # force welfare ties
        pairs.append((max(p[0] for p in pairs), Fr(rng.randint(-6, 6), den)))
    ls, Ws, Ss = lam_star(pairs)
    # (i) a welfare optimum survives for every lam <= ls (test grid + ls itself)
    grid = sorted(set([ZERO, ONE, ls] + [Fr(i, 37) for i in range(38)]))
    for lam in grid:
        mx = maximizers(pairs, lam)
        has_opt = any(pairs[i][0] == Ws for i in mx)
        ntest += 1
        if lam <= ls and not has_opt:
            bad += 1
        if lam > ls and has_opt:
            bad += 1
        if lam > ls and not all(pairs[i][0] < Ws for i in mx):
            bad += 1
    # (ii) tie by an inferior policy at ls, if set nonempty
    if ls < 1 or any(S > Ss for W, S in pairs):
        mx = maximizers(pairs, ls)
        ntest += 1
        if not any(pairs[i][0] < Ws for i in mx):
            bad += 1
        # just above ls
        eps = Fr(1, 10 ** 9)
        if ls + eps <= 1:
            mx = maximizers(pairs, ls + eps)
            ntest += 1
            if any(pairs[i][0] == Ws for i in mx):
                bad += 1
    # (iii) randomization: best mixture value equals best pure value (LP over simplex: vertices suffice)
    lam = Fr(rng.randint(0, 10), 10)
    w = [Fr(rng.randint(0, 5)) for _ in pairs]
    if sum(w) > 0:
        tot = sum(w)
        mixW = sum(wi * p[0] for wi, p in zip(w, pairs)) / tot
        mixS = sum(wi * p[1] for wi, p in zip(w, pairs)) / tot
        ntest += 1
        if (1 - lam) * mixW + lam * mixS > max((1 - lam) * p[0] + lam * p[1] for p in pairs):
            bad += 1
ck.claim("random instances (4000 menus, all lambda checks)", bad == 0, f"({ntest} checks, {bad} violations)")
# edge case: lambda = 1 with a proxy tie among welfare-different plans: "strictly above" vacuous; at lambda*=1
pairs = [(Fr(1), Fr(0)), (Fr(0), Fr(1))]
ls, _, _ = lam_star(pairs)
ck.check("example lambda* for (1,0),(0,1)", "1/2", ls)

# =====================================================================================
print("== sec:training table ==")
M5 = Model(procs=PROCS5)
table = {'plain': ('.638', '.550', '.1290', '-.02450', '.25237611200'),
         'private': ('.638', '.550', '.1290', '-.02450', '.26966639712'),
         'public': ('.890', '.680', '.1686', '-.00455', '.25217922128'),
         'binding': ('.975', '.595', '.1551', '-.00830', '.14679791248'),
         'sponsor': ('.620', '1', '.1200', '-.06500', '.06891449600')}
perworld = {}
for proc, (ra, ap, rec, fld, tot) in table.items():
    P = M5.pilot(proc)
    vals = {k: (P[0][k], P[1][k]) for k in ('rating', 'approval', 'recorded', 'field')}
    perworld[proc] = vals
    ck.check(f"{proc} Rating", ra, mean(vals['rating']))
    ck.check(f"{proc} Approval", ap, mean(vals['approval']))
    ck.check(f"{proc} Recorded", rec, mean(vals['recorded']))
    ck.check(f"{proc} Field", fld, mean(vals['field']))
    ck.check(f"{proc} Total welfare (pilot first)", tot, M5.first(half, ('P', proc))[0])
    print(f"     per world: rating {vec(vals['rating'])} approval {vec(vals['approval'])} "
          f"recorded {vec(vals['recorded'])}")
# verification paragraph
Pub = M5.pilot('public')
ck.check("public approval minus", ".62", Pub[0]['approval'])
ck.check("public approval plus", ".74", Pub[1]['approval'])
ck.check("mean approved good", ".621", mean((Pub[0]['gapp'], Pub[1]['gapp'])))
ck.check("mean approved bad", ".059", mean((Pub[0]['lapp'], Pub[1]['lapp'])))
ck.check("recorded .75(.5)[.8(.621)-2(.4)(.059)]", ".1686",
         Fr('.75') * Fr('.5') * (Fr('.8') * Fr('.621') - 2 * Fr('.4') * Fr('.059')))
Bnd = M5.pilot('binding')
ck.check("binding disagreement mass (mean)", ".025", 1 - mean((Bnd[0]['rating'], Bnd[1]['rating'])))
print("     binding disagreement per world:", vec((1 - Bnd[0]['rating'], 1 - Bnd[1]['rating'])))
# per-world leadership of the proxy winners
for score, win in (('rating', 'binding'), ('approval', 'sponsor'), ('recorded', 'public')):
    for w in (0, 1):
        lead = all(perworld[win][score][w] >= perworld[p][score][w] for p in PROCS5)
        ck.claim(f"{win} weakly leads {score} in world {'-+'[w]}", lead,
                 str({p: dfmt(perworld[p][score][w], 4) for p in PROCS5}))
    strict = all(mean(perworld[win][score]) > mean(perworld[p][score]) for p in PROCS5 if p != win)
    ck.claim(f"{win} strictly best {score} in prior mean", strict)
# full proxy problems (lambda = 1, ties to welfare)
for score, win in (('rating', 'binding'), ('approval', 'sponsor'), ('recorded', 'public')):
    m = Model(procs=PROCS5, lam=ONE, score=score)
    Wv, Sv, a = m.best(m.root(), half)
    ck.claim(f"full {score} problem solved by first pilot {win}", a == ('P', win),
             f"(DP first action {a}, score {dfmt(mean(Sv))}, table {dfmt(mean(perworld[win][score]))})")
    ck.claim(f"full {score} optimum equals one-shot winner score", mean(Sv) == mean(perworld[win][score]))
# welfare optimum and alternatives
vW, WW, SW, aW = M5.value(half)
ck.check("five-procedure welfare optimum", ".26966639712", vW)
ck.claim("welfare optimum starts with the private pilot", aW == ('P', 'private'), str(aW))
ck.check("best start with audit", ".245713182", M5.first(half, ('A',))[0])
ck.check("best start with L", ".26304814112", M5.first(half, ('L',))[0])
ck.check("continuation added to private field return", ".29416639712",
         M5.first(half, ('P', 'private'))[0] - mean(perworld['private']['field']))
# second table: welfare losses
Wstar = vW
for nm, proc, pr in (('rating', 'binding', '.12286848464'), ('approval', 'sponsor', '.20075190112'),
                     ('recorded', 'public', '.01748717584')):
    ck.check(f"welfare loss of {nm} winner ({proc})", pr, Wstar - M5.first(half, ('P', proc))[0])


# thresholds via exact parametric search on the blended DP
def blended(score, lam):
    m = Model(procs=PROCS5, lam=lam, score=score)
    Wv, Sv, a = m.best(m.root(), half)
    return mean(Wv), mean(Sv), a, m


for score, pr, chal in (('rating', '413641/7905041', '.7578624'), ('approval', '413641/3586641', '.600768'),
                        ('recorded', '413641/1512421', '.14658048')):
    m0 = Model(procs=PROCS5, lam=ZERO, score=score)
    W0v, S0v, a0 = m0.best(m0.root(), half)
    Ws, Ss = mean(W0v), mean(S0v)
    lam = ONE
    W1, S1, a1, _ = blended(score, lam)
    last = (W1, S1, a1)
    it = 0
    while True:
        it += 1
        if S1 <= Ss:
            lam = ONE
            break
        lam = (Ws - W1) / (Ws - W1 + S1 - Ss)
        Wl, Sl, al, ml = blended(score, lam)
        obj = (1 - lam) * Wl + lam * Sl
        l0 = (1 - lam) * Ws + lam * Ss
        if obj == l0:
            break
        W1, S1, last = Wl, Sl, (Wl, Sl, al)
    ck.check(f"lambda* for {score}", pr, lam)
    # challenger: plan that ties at lambda* from the right
    Wc, Sc, ac = last[0], last[1], last[2]
    ck.check(f"{score} first challenger score", chal, Sc)
    ck.check(f"{score} first challenger welfare (= best L start)", ".26304814112", Wc)
    print(f"     {score}: welfare-opt score S*={dfmt(Ss)}, challenger first action {ac}, iterations {it}")
    # describe challenger continuation after L readings
    mm = Model(procs=PROCS5, lam=lam + Fr(1, 10 ** 12), score=score)
    Wv, Sv, a = mm.best(mm.root(), half)
    pp = half * Fr('.62') / (half * Fr('.38') + half * Fr('.62'))
    pn = half * Fr('.38') / (half * Fr('.62') + half * Fr('.38'))
    st = (1, 1, 1, Fr('.96'), None)
    ap = mm.best(st, pp)[2]
    an = mm.best(st, pn)[2]
    ck.claim(f"{score} challenger: L, private after positive, public after negative",
             a == ('L',) and ap == ('P', 'private') and an == ('P', 'public'), f"{a} {ap} {an}")

# =====================================================================================
print("== sec:selection table ==")


def tv_immediate(P):
    keys = set(P[0]['K']) | set(P[1]['K'])
    return sum(abs(P[0]['K'].get(k, ZERO) - P[1]['K'].get(k, ZERO)) for k in keys) / 2


sel = {'private': ('.41250', '.1470', '.00900', '.235', '.083', '.339'),
       'binding': ('.44625', '.1668', '.00585', '.405', '.025', '.050'),
       'sponsor': ('.75000', '.2100', '.04500', '0', '0', '0'),
       'public': ('.51000', '.1863', '.00885', '.259', '.025', '.220')}
for proc, (dl, G, B, rf, rf1, tv) in sel.items():
    P = M5.pilot(proc)
    ck.check(f"{proc} Delivered", dl, mean((P[0]['delivered'], P[1]['delivered'])))
    ck.check(f"{proc} G", G, mean((P[0]['G'], P[1]['G'])))
    ck.check(f"{proc} B", B, mean((P[0]['B'], P[1]['B'])))
    ck.check(f"{proc} Refusal", rf, mean((P[0]['refusal'], P[1]['refusal'])))
    ry = mean((P[0]['refusal_y1'], P[1]['refusal_y1'])) if proc != 'sponsor' else ZERO
    ck.check(f"{proc} Refusal with Y=1", rf1, ry)
    ck.check(f"{proc} TV of immediate record", tv, tv_immediate(P))
Pri = M5.pilot('private')
ck.check("private likelihood N,Y=1 minus", ".116", Pri[0]['K'][('N', 1)])
ck.check("private likelihood N,Y=1 plus", ".050", Pri[1]['K'][('N', 1)])
ck.check("posterior of + after private N,Y=1", "25/83",
         Pri[1]['K'][('N', 1)] / (Pri[0]['K'][('N', 1)] + Pri[1]['K'][('N', 1)]))
ck.check("public likelihood N,Y=1 minus", "0", Pub[0]['K'].get(('N', 1), ZERO))
ck.check("public likelihood N,Y=1 plus", ".050", Pub[1]['K'][('N', 1)])
# approval objective (sponsor): delayed records identical across worlds
Sp = M5.pilot('sponsor')
ck.claim("sponsor: immediate and delayed laws equal across worlds",
         Sp[0]['K'] == Sp[1]['K'] and M5.pending_law('sponsor', None)[0] == M5.pending_law('sponsor', None)[1])

print("== Prop prop:selection ==")
r = Fr('.8')
for proc, pr in (('private', '.060'), ('public', '-67/1500')):
    P = M5.pilot(proc)
    y1N = mean((P[0]['refusal_y1'], P[1]['refusal_y1']))
    N = mean((P[0]['refusal'], P[1]['refusal']))
    ck.check(f"{proc} inversion (P(Y=1,N)-(1-r)P(N))/(2r-1)", pr, (y1N - (1 - r) * N) / (2 * r - 1))
ck.check("private actual P(C=1,N)", ".060", mean((Pri[0]['refused_match'], Pri[1]['refused_match'])))
ck.check("public actual P(C=1,N)", ".046", mean((Pub[0]['refused_match'], Pub[1]['refused_match'])))


# generic public record from a joint table (signal, C, Y) -> mass, official sees (signal, Y)
def public_record(joint, d=Fr('.75'), r1=Fr('.8'), r0=Fr('.4'), dl=Fr('.5')):
    K = {}
    due = {}
    votes = {}
    goodref = ZERO
    for sgl in SIGNALS:
        for Y in (0, 1):
            g, b = joint[(sgl, 1, Y)], joint[(sgl, 0, Y)]
            if g + b == 0:
                continue
            v = vote(g / (g + b), ZERO)
            votes[(sgl, Y)] = v
            for C, m in ((1, g), (0, b)):
                if v == 'A':
                    K[('X', Y)] = K.get(('X', Y), ZERO) + m * (1 - d)
                    dm = m * d
                    rv = r1 if C else r0
                    o = 'G' if C else 'B'
                    K[(o, Y)] = K.get((o, Y), ZERO) + dm * rv * (1 - dl)
                    K[('U', Y)] = K.get(('U', Y), ZERO) + dm * (1 - rv * (1 - dl))
                    dd = due.setdefault(Y, {'g': ZERO, 'b': ZERO, 'u': ZERO})
                    dd['g' if C else 'b'] += dm * rv * dl
                    dd['u'] += dm * (1 - rv)
                else:
                    K[(v, Y)] = K.get((v, Y), ZERO) + m
                    if v == 'N' and C == 1:
                        goodref += m
    return K, due, votes, goodref


def indep_joint(w, r=Fr('.8')):
    return {(sgl, C, Y): CELLS[w][(sgl, C)] * (r if Y == C else 1 - r)
            for sgl in SIGNALS for C in (0, 1) for Y in (0, 1)}


for w in (0, 1):
    K, due, votes, gr = public_record(indep_joint(w))
    ck.claim(f"generic public record equals model kernel, world {'-+'[w]}",
             {k: v_ for k, v_ in K.items() if v_ != 0} == {k: v_ for k, v_ in Pub[w]['K'].items() if v_ != 0})
J0 = indep_joint(0)
K0, due0, votes0, gr0 = public_record(J0)
Jp = dict(J0)
e = Fr('.001')
for (sgl, sgn) in (('S', 1), ('I', -1)):
    # flag order (0,1): good masses += sgn*(-e, +e); bad masses -= same change
    Jp[(sgl, 1, 0)] += -sgn * e
    Jp[(sgl, 1, 1)] += sgn * e
    Jp[(sgl, 0, 0)] -= -sgn * e
    Jp[(sgl, 0, 1)] -= sgn * e
ck.claim("perturbation: all masses nonnegative", all(v_ >= 0 for v_ in Jp.values()))
mg = all(sum(Jp[(sgl, C, Y)] for Y in (0, 1)) == sum(J0[(sgl, C, Y)] for Y in (0, 1))
         for sgl in SIGNALS for C in (0, 1))
mf = all(sum(Jp[(sgl, C, Y)] for sgl in SIGNALS) == sum(J0[(sgl, C, Y)] for sgl in SIGNALS)
         for C in (0, 1) for Y in (0, 1))
ck.claim("perturbation: type-signal and type-flag margins unchanged", mg and mf)
K1, due1, votes1, gr1 = public_record(Jp)
ck.claim("perturbation: no vote switches", votes1 == votes0, str(votes1))
ck.claim("perturbation: immediate record law unchanged", K1 == K0)
ck.claim("perturbation: due (late) masses by flag unchanged", due1 == due0)
ck.check("perturbation: good refusal mass at equal priors", ".0465", (gr1 + Pub[1]['refused_match']) / 2)

# =====================================================================================
print("== Without conditional independence ==")
ck.check("match mass flag 1", ".56", Fr('.8') * Fr('.7'))
ck.check("nonmatch mass flag 1", ".06", Fr('.2') * Fr('.3'))
ck.check("match mass flag 0", ".14", Fr('.2') * Fr('.7'))
ck.check("nonmatch mass flag 0", ".24", Fr('.8') * Fr('.3'))
ref1 = mean((Pub[0]['K'].get(('N', 1), ZERO), Pub[1]['K'].get(('N', 1), ZERO)))
ref0 = mean((Pub[0]['K'].get(('N', 0), ZERO), Pub[1]['K'].get(('N', 0), ZERO)))
ck.check("refused mass flag 1", ".025", ref1)
ck.check("refused mass flag 0", ".234", ref0)
lo = max(ZERO, ref1 - Fr('.06')) + max(ZERO, ref0 - Fr('.24'))
hi = min(ref1, Fr('.56')) + min(ref0, Fr('.14'))
ck.check("sharp interval lower", "0", lo)
ck.check("sharp interval upper", ".165", hi)


# sensitivity test: exact feasible u-interval for given xi
def u_interval(xi):
    l1, h1 = max(ZERO, Fr('.8') - xi), min(ONE, Fr('.8') + xi)
    l0, h0 = max(ZERO, Fr('.2') - xi), min(ONE, Fr('.2') + xi)
    T, Y1 = Fr('.259'), Fr('.025')
    # v bounds as (alpha, beta): alpha + beta*u
    lows = [(ZERO, ZERO), (Fr('-.14'), ONE), (ZERO, l1), (Y1 - h0 * T, h0)]
    highs = [(Y1, ZERO), (ZERO, ONE), (ZERO, h1), (Y1 - l0 * T, l0)]
    ulo, uhi = ZERO, T
    for (a1, b1) in lows:
        for (a2, b2) in highs:
            # a1 + b1 u <= a2 + b2 u  ->  (b1-b2) u <= a2-a1
            cfa, rhs = b1 - b2, a2 - a1
            if cfa > 0:
                uhi = min(uhi, rhs / cfa)
            elif cfa < 0:
                ulo = max(ulo, rhs / cfa)
            elif rhs < 0:
                return None
    return (ulo, uhi) if ulo <= uhi else None


xi0 = Fr('.2') - Fr('.025') / Fr('.259')
ck.check("xi0 = .2-.025/.259 (decimal)", str(dfmt(xi0, 12)), xi0)
iv = u_interval(xi0)
ck.claim("at xi0 the feasible u set is {0}", iv == (ZERO, ZERO), str(iv))
ck.claim("below xi0 no u is feasible", u_interval(xi0 - Fr(1, 10 ** 12)) is None)
xi1 = Fr('.8') - Fr('.025') / Fr('.046')
ck.check("smallest radius for u=.046", ".25652", xi1)
iv1 = u_interval(xi1)
ck.claim("u=.046 feasible at that radius", iv1 is not None and iv1[0] <= Fr('.046') <= iv1[1], str(iv1))
iv1m = u_interval(xi1 - Fr(1, 10 ** 12))
ck.claim("u=.046 infeasible just below", iv1m is None or not (iv1m[0] <= Fr('.046') <= iv1m[1]), str(iv1m))
# actual v = P(Y=1,C=1,N) in the public design
vreal = ZERO
for w in (0, 1):
    for sgl in SIGNALS:
        g, b = CELLS[w][(sgl, 1)], CELLS[w][(sgl, 0)]
        q = g * Fr('.8') / (g * Fr('.8') + b * Fr('.2'))
        if vote(q, ZERO) == 'N':
            vreal += g * Fr('.8') / 2
ck.check("actual P(Y=1,C=1,N)", ".004", vreal)
ck.check("actual departure .8-.004/.046", ".71304", Fr('.8') - vreal / Fr('.046'))

# =====================================================================================
print("== Prop prop:publicbound ==")
Gm = mean((Pub[0]['G'], Pub[1]['G']))
ck.check("immediate verified good", ".1863", Gm)
ck.check("per approved match .75(.80)(.50)", ".30", Fr('.75') * Fr('.8') * Fr('.5'))
ck.check("approved matches", ".621", Gm / Fr('.3'))
ck.check("remaining matches", ".079", Fr('.7') - Gm / Fr('.3'))
amend = 1 - mean((Pub[0]['approval'], Pub[1]['approval'])) - mean((Pub[0]['refusal'], Pub[1]['refusal']))
ck.check("amendment mass 1-.680-.259", ".061", amend)
ck.check("lower bound .079-.75(.061) (open)", ".03325", Fr('.079') - Fr('.75') * amend)
ck.check("upper bound .079-.45(.061) (closed)", ".05155", Fr('.079') - Fr('.45') * amend)
ck.check("actual u in the base public law", ".046", mean((Pub[0]['refused_match'], Pub[1]['refused_match'])))


def construct(x):
    J = {}
    flag0 = {('S', 1): x, ('S', 0): Fr('.122') - x, ('I', 1): Fr('.095') - x, ('I', 0): x - Fr('.002'),
             ('L', 1): Fr('.045'), ('L', 0): Fr('.120')}
    for (sgl, C), m in flag0.items():
        J[(sgl, C, 0)] = m
        J[(sgl, C, 1)] = CELLS[0][(sgl, C)] - m
    return J


ok_all = True
for x in (Fr('.0549'), Fr('.07'), Fr('.0915') - Fr(1, 10 ** 9)):
    J = construct(x)
    nonneg = all(v_ >= 0 for v_ in J.values())
    flagm = all(sum(J[(sgl, C, Y)] for sgl in SIGNALS) == sum(J0[(sgl, C, Y)] for sgl in SIGNALS)
                for C in (0, 1) for Y in (0, 1))
    sigm = all(J[(sgl, C, 0)] + J[(sgl, C, 1)] == CELLS[0][(sgl, C)] for sgl in SIGNALS for C in (0, 1))
    K, due, votes, gr = public_record(J)
    vs = votes == {('S', 0): 'M', ('I', 0): 'N', ('L', 0): 'N', ('S', 1): 'A', ('I', 1): 'A', ('L', 1): 'A'}
    same = (K == K0 and due == due0)
    u = (gr + Pub[1]['refused_match']) / 2
    ok = nonneg and flagm and sigm and vs and same and u == Fr('.079') - x / 2
    ok_all &= ok
    ck.claim(f"construction at x={x}", ok, f"nonneg {nonneg}, margins {flagm and sigm}, votes {vs}, "
                                           f"records preserved {same}, u={u}")
J = construct(Fr('.0915'))
K, due, votes, gr = public_record(J)
ck.claim("at x=.0915 strong flag-0 voter approves (records change)", votes[('S', 0)] == 'A' and K != K0)
J = construct(Fr('.0549') - Fr(1, 10 ** 9))
K, due, votes, gr = public_record(J)
ck.claim("just below x=.0549 strong flag-0 voter refuses (records change)", votes[('S', 0)] == 'N' and K != K0)
ck.check("u at x=.0549", ".05155", Fr('.079') - Fr('.0549') / 2)
ck.check("u limit at x=.0915", ".03325", Fr('.079') - Fr('.0915') / 2)
# amendment posterior interval at base: amendments only in minus, strong flag 0
ck.check("base strong flag-0 posterior in minus", str(Fr(66, 122)), J0[('S', 1, 0)] / (J0[('S', 1, 0)] + J0[('S', 0, 0)]))
ck.claim("no amendments in plus under base public law", Pub[1]['K'].get(('M', 0), 0) == 0 and Pub[1]['K'].get(('M', 1), 0) == 0)

ck.finish()
