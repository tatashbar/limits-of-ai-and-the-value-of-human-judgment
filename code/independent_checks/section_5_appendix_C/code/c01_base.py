"""Section 5.2-5.7 and 5.8: primitives, the base two-date problem at equal priors, the record table,
the envelope certificate and the exact regret (Theorem dual applied)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('base')
h = F(1, 2)

# ---- 5.2 terminal vote (registry docket), in original units
# enriched rows of Section 3.2: counts per hundred (C=1: R, Failed, F ; C=0: R, Failed, F)
rows = {0: (30, 15, 25, 10, 5, 15), 1: (30, 20, 20, 10, 0, 20)}
for th, (r1, f1, F1, r0, f0, F0) in rows.items():
    # signal 'approval recommended' pools executions and approval failures; other = refusals
    q_app = F(r1 + f1, r1 + f1 + r0 + f0)
    q_ref = F(F1, F1 + F0)
    print('world', th, 'posteriors', q_app, q_ref)
ck.eq('posteriors on approval signal', (F(45, 60), F(50, 60)), (F(3, 4), F(5, 6)))
ck.eq('posteriors on refusal signal', (F(25, 40), F(20, 40)), (F(5, 8), F(1, 2)))
# political gain 2q-1.40 : approve iff q >= .70 ; signal followed strictly: 3/4,5/6 > .7 ; 5/8,1/2 < .7
ck.true('official follows signal strictly', all(2 * q - F(14, 10) > 0 for q in (F(3, 4), F(5, 6))) and all(2 * q - F(14, 10) < 0 for q in (F(5, 8), F(1, 2))))
# welfare: G=1 for R executed C=1, -L=-2 for R executed C=0, 0 failed, refusal: -H=-1 C=1, K=1 C=0 ; fee .05
Wv = []
for th, (r1, f1, F1, r0, f0, F0) in rows.items():
    Wv.append(F(r1 - 2 * r0 - F1 + F0, 100) - F(5, 100))
ck.eq('registry docket net values', tuple(Wv), (F(-5, 100), F(5, 100)))
# printed expression (.30-2(.10)-.25+.15-.05, .30-2(.10)-.20+.20-.05)
ck.eq('printed expression', (F(30 - 20 - 25 + 15 - 5, 100), F(30 - 20 - 20 + 20 - 5, 100)), (F(-5, 100), F(5, 100)))

# ---- assisted docket: check positive only under C=0 with prob 1/2 in -, 1/6 in +
for th, (pos, q1) in {0: (F(1, 2), F(70, 100)), 1: (F(1, 6), F(70, 100))}.items():
    pass
# posterior of correctness of F (= C=0) given negative check: C=0 prob .30
negpost = [F(30, 100) * F(1, 2) / (1 - F(30, 100) * F(1, 2)), F(30, 100) * F(5, 6) / (1 - F(30, 100) * F(1, 6))]
ck.eq('assisted: posterior on negative check', tuple(negpost), (F(15, 85), F(25, 95)))
appr = (F(30, 100) * F(1, 2), F(30, 100) * F(1, 6))
ck.eq('assisted: approval probability', appr, (F(15, 100), F(5, 100)))
# values: approval executes F, correct (C=0) gives K=1 ; refusal leaves O ; prep .10
vals = tuple(a * 1 - F(10, 100) for a in appr)
ck.eq('assisted docket net values', vals, (F(5, 100), F(-5, 100)))

# ---- 5.3 pilot sample
ck.eq('vote rule thresholds at sigma=0 (approve, amend, refuse at .75,.45)',
      (vote(F(3, 4), F(0)), vote(F(3, 4) - F(1, 10**9), F(0)), vote(F(9, 20), F(0)), vote(F(9, 20) - F(1, 10**9), F(0))), ('A', 'M', 'M', 'N'))
rew, obs = pilot()
ck.eq('r_P', rew, (F(-515, 10000), F(25, 10000)))
tab = {'M': (F(35, 100), F(8, 100)), 'N': (F(25, 100), F(22, 100)), 'X': (F(10, 100), F(175, 1000)),
       'G': (F(99, 1000), F(195, 1000)), 'B': (F(105, 10000), F(75, 10000)), 'U': (F(1905, 10000), F(3225, 10000))}
for o, want in tab.items():
    ck.eq(f'K({o})', tuple(obs[(o, None)]['p']), want)
due = dict((dk, (p, f)) for dk, p, f in obs[('U', None)]['due'])
ck.eq("due g'", due['g'], ((F(66, 127), F(26, 43)), F(20, 17)))
ck.eq("due b'", due['b'], ((F(7, 127), F(1, 43)), F(10, 17)))
ck.eq("due u'", due['u'], ((F(54, 127), F(16, 43)), F(1)))

# ---- 5.6 free experiments: bound Delta (1-p)^m /2 attained - checked symbolically in c02.
# ---- 5.6 paid experiments table
p, dd, c = F(1, 2), F(8, 10), F(7, 100)
def Vk(k):
    return sum((1 - p) ** (j - 1) * (p * dd ** j - c) for j in range(1, k + 1)) + F(1, 2) * ((1 - p) * dd) ** k
ck.eq('paid table welfare', tuple(Vk(k) for k in range(4)), (F(5, 10), F(53, 100), F(535, 1000), F(5335, 10000)))
ck.eq('paid table accuracy', tuple(1 - (1 - p) ** k / 2 for k in range(4)), (F(5, 10), F(75, 100), F(875, 1000), F(9375, 10000)))
for k in range(6):
    diff = Vk(k + 1) - Vk(k)
    form = (1 - p) ** k * (dd ** k * (dd * (1 + p) - 1) / 2 - c)
    ck.eq(f'V(k+1)-V(k) formula k={k}', diff, form)
ck.eq('bracket .10(.8)^k-.07 at k=1,2', ((dd ** 1 * (dd * (1 + p) - 1) / 2 - c), (dd ** 2 * (dd * (1 + p) - 1) / 2 - c)), (F(10, 100) * dd - c, F(10, 100) * dd ** 2 - c))

# ---- 5.9 first actions at pi=1/2 (two dates)
A = Model((('P', {}),))
vals = {}
for a in ('Da', 'L', 'P'):
    vals[a] = vmax(A.plans(2, F(1), only=(a,)), h)
ck.eq('first action Audit', vals['Da'], F('0.219608160'))
ck.eq('first action Diagnostic', vals['L'], F('0.2156456928'))
ck.eq('first action Pilot', vals['P'], F('0.252376112'))
envA = A.plans(2, F(1))
ck.eq('optimum at 1/2 = a', vmax(envA, h), F('0.252376112'))

# record table after the pilot: posterior, k', stop, audit, diagnostic
rew, obs = A.pil['P']
recs = {'M': (F(8, 43), F('.864'), '0.54251', '0.51081', '0.47081', 'F'),
        'N': (F(22, 47), F('.768'), '0.04902', '0.08804', '0.12695', 'L'),
        'X': (F(7, 11), F('.624'), '0.17018', '0.15337', '0.11337', 'R'),
        'G': (F(65, 98), F('.960'), '0.31347', '0.29093', '0.25093', 'R'),
        'B': (F(5, 12), F('.480'), '0.08000', '0.06680', '0.06059', 'F'),
        'U': (F(215, 342), F('.816'), '0.20996', '0.22471', '0.20001', 'W')}
for o, (pw, kw, s, au, di, best) in recs.items():
    lam = obs[(o, None)]['p']
    po = h * lam[1] / (h * lam[0] + h * lam[1])
    kk = D * obs[(o, None)]['t']
    pend = obs[(o, None)]['due']
    ck.eq(f'{o}: posterior', po, pw)
    ck.eq(f'{o}: k\'', kk, kw)
    st = kk * abs(2 * po - 1)
    au_v = vmax(A.plans(1, kk, 0, 1, pend, only=('Da',)), po)
    di_v = vmax(A.plans(1, kk, 0, 1, pend, only=('L',)), po)
    ck.eq(f'{o}: stop', st, F(s), tol=F(5, 10 ** 6))
    ck.eq(f'{o}: audit', au_v, F(au), tol=F(5, 10 ** 6))
    ck.eq(f'{o}: diagnostic', di_v, F(di), tol=F(5, 10 ** 6))
    bestv = vmax(A.plans(1, kk, 0, 1, pend), po)
    if o == 'U':
        wv = vmax(A.plans(1, kk, 0, 1, pend, only=('W',)), po)
        ck.eq('U: wait value', wv, F('0.23471'), tol=F(5, 10 ** 6))
        ck.true('U: waiting is best', wv == bestv and wv > max(st, au_v, di_v))
    else:
        cand = {'F' if po < h else 'R': st, 'Da': au_v, 'L': di_v}
        b = max(cand, key=cand.get)
        ck.true(f'{o}: best choice {best}', b == best and cand[b] == bestv)

# due posteriors at U and the waiting threshold D' = 748/871
piU = F(215, 342)
dpost = []
for dk, pp, fct in obs[('U', None)]['due']:
    dpost.append(piU * pp[1] / (piU * pp[1] + (1 - piU) * pp[0]))
ck.eq('due posteriors at U (b,g,u order sorted)', sorted(dpost), sorted([F(65, 98), F(5, 12), F(40, 67)]))
kU = D * F(85, 100)
S = sum(fct * abs(piU * pp[1] - (1 - piU) * pp[0]) for dk, pp, fct in obs[('U', None)]['due'])
Dth = abs(2 * piU - 1) / S
ck.eq("waiting threshold D'", Dth, F(748, 871))
gain = kU * D * S - kU * abs(2 * piU - 1)
ck.eq('conditional gain of waiting at .96', gain, F(232, 9375))
wU = h * obs[('U', None)]['p'][0] + h * obs[('U', None)]['p'][1]
ck.eq('contribution of waiting', wU * gain, F('0.00634752'))
piN = F(22, 47)
wN = h * (F(25, 100) + F(22, 100))
kN = D * F(8, 10)
dgain = vmax(A.plans(1, kN, 0, 1, None, only=('L',)), piN) - kN * abs(2 * piN - 1)
ck.eq('contribution of the diagnostic after N', wN * dgain, F('0.018312592'))
A1 = Model((('P', {}),))
one = vmax(A1.plans(1, F(1), only=('P',)), h)
ck.eq('single-date pilot value', one, F('0.227716'))
ck.eq('sum', one + wU * gain + wN * dgain, F('0.252376112'))

# ---- 5.10 envelope certificate
bp = breakpoints(envA)
print('envelope breakpoints:', [str(x) for x in bp])
print('envelope lines:')
for v, dsc in envA:
    print('  ', dsc, fmt(v[0], 10), fmt(v[1], 10))
want = [(F(0), 'F', F(1), F(-1)),
        (F(126973697, 369458752), 'L', F('.5936841696'), F('-.224047824')),
        (F(475, 1157), 'L', F('.4536009696'), F('-.02291784')),
        (F(133, 288), 'L', F('.4499237856'), F('-.0186324')),
        (F(146730983, 316418478), 'P', F('-.01961536'), F('.524367584')),
        (F(183491, 352426), 'P', F('-.024019144'), F('.528422024')),
        (F(7, 12), 'P', F('-.033695944'), F('.535334024')),
        (F(6991775, 11399013), 'P', F('-.257432744'), F('.67636564')),
        (F(236509, 367574), 'P', F('-.26310896'), F('.6795112')),
        (F(4605569, 6608624), 'R', F(-1), F(1))]
ck.eq('number of envelope lines', len(envA), len(want))
lefts = [F(0)] + bp
for i, (le, st, jm, jp) in enumerate(want):
    if i < len(envA):
        ck.eq(f'row {i} left endpoint', lefts[i], le)
        ck.eq(f'row {i} start', envA[i][1], st if st != 'P' else 'P')
        ck.eq(f'row {i} J', envA[i][0], (jm, jp))

reg, pstar, B = regret(envA)
ck.eq('B', B, (F(1), F(1)))
ck.eq('pi_*', pstar, F(146730983, 316418478))
ck.eq('exact regret', reg, F(2529229044252793, 3296025812500000))
act = lottery(envA, pstar)
vL, vR = act[0], act[-1]
mL, mR = vL[1] - vL[0], vR[1] - vR[0]
t = B[1] - B[0]
x = (mR - t) / (mR - mL)
print('active at pi*:', act)
ck.eq('weight on the left (L-start) plan', x, F(28332445, 52736413))
mix = (x * vL[0] + (1 - x) * vR[0], x * vL[1] + (1 - x) * vR[1])
ck.true('mixture equal in both worlds', mix[0] == mix[1])
ck.eq('mixture value', mix[0], F('0.232642829'), tol=F(5, 10 ** 10))
ck.eq('1-V(pi*)', 1 - vmax(envA, pstar), reg)
ck.finish()
