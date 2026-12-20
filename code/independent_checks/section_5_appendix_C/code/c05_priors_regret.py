"""Theorem 'Prior regions for one historical record' (th:priors), the regret table of Section 5.18 and its
lottery, and the remark on the archive observation before the horizon. Exact arithmetic."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('priors')
r8 = F(4, 5)


def office(name, r=r8):
    procs = []
    if name in ('A', 'AH'):
        procs.append(('P', {}))
    if name in ('H', 'AH'):
        procs.append(('Q', {'proc': 'public', 'r': r}))
    return Model(tuple(procs))


env = {n: office(n).plans(2, F(1)) for n in ('A', 'H', 'AH')}
for n, want in (('A', 10), ('H', 11), ('AH', 12)):
    ck.eq(f'number of envelope lines of {n}', len(env[n]), want)
nodes = set([F(0), F(1)])
for n in env:
    nodes |= set(breakpoints(env[n]))
ck.eq('distinct priors from all endpoints', len(nodes), 23)
# crossing of the two standalone envelopes (interior, besides envelope breakpoints)
def Vn(n, p):
    return vmax(env[n], p)
allb = sorted(nodes)
cross = []
for lo, hi in zip(allb[:-1], allb[1:]):
    # both envelopes affine on (lo,hi)
    la = argmax(env['A'], (lo + hi) / 2)[0]
    lh = argmax(env['H'], (lo + hi) / 2)[0]
    sa, sh = la[1] - la[0], lh[1] - lh[0]
    if sa != sh:
        x = (lh[0] - la[0]) / (sa - sh)
        if lo < x < hi:
            cross.append(x)
ck.eq('interior crossings of the standalone envelopes', cross, [F(747386750, 1496004067)])
nodes = sorted(nodes | set(cross))
ck.eq('number of nodes', len(nodes), 24)
# gains, piecewise affine between nodes
gA = lambda p: Vn('AH', p) - Vn('A', p)
gB = lambda p: Vn('AH', p) - max(Vn('A', p), Vn('H', p))
p0 = F(6318720, 23277553)
p1 = F(219876545, 509262597)
p2 = F(178303605, 355535953)
def region(g):
    pos = []
    for lo, hi in zip(nodes[:-1], nodes[1:]):
        glo, ghi = g(lo), g(hi)
        if glo > 0 and ghi > 0:
            pos.append((lo, hi))
        elif glo > 0 or ghi > 0:
            pos.append((lo, hi, 'partial', glo, ghi))
    return pos
ck.true('gains nonnegative at all nodes', all(gA(p) >= 0 and gB(p) >= 0 for p in nodes))
ck.true('gain over A: zero at p0 and p2 (both nodes), positive strictly between, zero outside',
        p0 in nodes and p2 in nodes and gA(p0) == 0 and gA(p2) == 0 and
        all((gA(p) > 0) == (p0 < p < p2) for p in nodes) and
        all((gA((lo + hi) / 2) > 0) == (p0 <= lo and hi <= p2) for lo, hi in zip(nodes[:-1], nodes[1:])))
ck.true('gain over the better standalone: positive exactly on (p1,p2)',
        p1 in nodes and gB(p1) == 0 and gB(p2) == 0 and
        all((gB(p) > 0) == (p1 < p < p2) for p in nodes) and
        all((gB((lo + hi) / 2) > 0) == (p1 <= lo and hi <= p2) for lo, hi in zip(nodes[:-1], nodes[1:])))
mx = max(nodes, key=gB)
ck.eq('argmax of the gain', mx, F(8614147, 18402632))
ck.eq('max gain', gB(mx), F(444615608777463, 57508225000000000))
# active joint plans on (p1,p2): start with L
mid = (p1 + p2) / 2
m = office('AH')
for p in (p1 + (p2 - p1) / 10, mid, p2 - (p2 - p1) / 10):
    v = Vn('AH', p)
    ck.true(f'L first optimal at pi={float(p):.4f}', vmax(m.plans(2, F(1), only=('L',)), p) == v)
    # after positive L: plain pilot; after negative: public
    pp = p * F(62, 100) / (p * F(62, 100) + (1 - p) * F(38, 100))
    pn = p * F(38, 100) / (p * F(38, 100) + (1 - p) * F(62, 100))
    ck.true(f'  after +L plain pilot is optimal', vmax(m.plans(1, D, 1, 1, None, only=('P',)), pp) == vmax(m.plans(1, D, 1, 1, None), pp)
            and vmax(m.plans(1, D, 1, 1, None, only=('P',)), pp) > vmax(m.plans(1, D, 1, 1, None, only=('Q', 'Da', 'L', 'stop')), pp))
    ck.true(f'  after -L public pilot is optimal', vmax(m.plans(1, D, 1, 1, None, only=('Q',)), pn) == vmax(m.plans(1, D, 1, 1, None), pn)
            and vmax(m.plans(1, D, 1, 1, None, only=('Q',)), pn) > vmax(m.plans(1, D, 1, 1, None, only=('P', 'Da', 'L', 'stop')), pn))
# the history positive L then plain B: posterior crosses 1/2 at 133/288
x = F(133, 288)
ck.eq('posterior after +L and plain B at 133/288', x * F(62, 100) * F(75, 10000) / (x * F(62, 100) * F(75, 10000) + (1 - x) * F(38, 100) * F(105, 10000)), F(1, 2))
ck.true('133/288 lies in (p1,p2)', p1 < x < p2)

# regret table
rows = {'A': ('0.252376112', '0.463724', '0.767357171'), 'H': ('0.252179221', '0.468093', '0.749903069'),
        'AH': ('0.253404519', '0.501507', '0.746804357')}
res = {}
for n, (ev, lf, mr) in rows.items():
    reg, ps, B = regret(env[n])
    res[n] = (reg, ps, B)
    ck.eq(f'{n}: equal-prior value', Vn(n, F(1, 2)), F(ev), tol=F(5, 10 ** 10))
    ck.eq(f'{n}: least favorable prior', ps, F(lf), tol=F(5, 10 ** 7))
    ck.eq(f'{n}: minimum regret', reg, F(mr), tol=F(5, 10 ** 10))
    ck.eq(f'{n}: B', B, (F(1), F(1)))
ck.eq('H least favorable prior = argmax of joint advantage', res['H'][1], F(8614147, 18402632))
ck.eq('AH least favorable prior = p2', res['AH'][1], p2)
act = lottery(env['AH'], p2)
print('AH active at p2:', [(fmt(v[0], 11), fmt(v[1], 11)) for v in act])
ck.eq('AH active returns', [act[0], act[-1]], sorted([(F('0.3227275616'), F('0.18408147584')), (F('-0.01961536'), F('0.524367584'))], key=lambda v: v[1] - v[0]))
vL, vR = act[0], act[-1]
mL, mR = vL[1] - vL[0], vR[1] - vR[0]
xw = (mR - 0) / (mR - mL)
ck.eq('AH weight on the diagnostic-first plan', xw, F(283324450, 355535953))
ck.eq('intersection of the two returns', (vR[0] - vL[0]) / (mL - mR), p2)
ck.eq('AH exact regret', res['AH'][0], F(1659473742108281, 2222099706250000))
mix = (xw * vL[0] + (1 - xw) * vR[0], xw * vL[1] + (1 - xw) * vR[1])
ck.true('AH lottery equalizes the two regrets', mix[0] == mix[1])
# AH plans: diagnostic-first plan is L first; pilot-first is plain P
ck.true('AH: the left plan is optimal with L first at p2-', vmax(office('AH').plans(2, F(1), only=('L',)), p2) == Vn('AH', p2))
ck.true('AH: the right plan is plain pilot first (A\'s P-start line)', vR in [v for v, _ in env['A']])
# H pilot-first public rule by world
hq = office('H').plans(2, F(1), only=('Q',))
best = argmax(hq, F(1, 2))[0]
ck.eq('H pilot-first public rule by world', best, (F('0.2195484'), F('0.28481004256')))
# archive observation before the horizon
ck.true('4/9 inside (p1,p2), 4/7 outside', p1 < F(4, 9) < p2 and not (p1 < F(4, 7) < p2))
ck.finish()
