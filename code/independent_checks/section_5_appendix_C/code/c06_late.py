"""Proposition 'Timing of local evidence' (prop:late): value of a label released only on a pilot refusal,
at once or one date later. Exact arithmetic."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('late')
h = F(1, 2)
a = F('0.252376112')
EPS = F(1, 10 ** 14)


def V(proc, r):
    return vmax(Model((('P', {'proc': proc, 'r': r}),)).plans(2, F(1)), h)


lines = {'ref_now': (a, (F('0.203280352'), F('0.079878928')), (F('0.15726352'), F('0.13056'))),
         'ref_late': (a, (F('0.195605552'), F('0.083017728')), (F('0.15987472'), F('0.1253376')))}
# refusal masses
rew, obs = pilot('ref_now', r=F(4, 5))
ck.eq('refusal mass with Y=1 at r=.8', tuple(obs[('N', 1)]['p']), (F('0.14') - F('0.03') * F(4, 5), F('0.21') - F('0.20') * F(4, 5)))
grid = [F(1, 2) + F(i, 100) for i in range(0, 51)]
for proc, (l0, l1, l2) in lines.items():
    ok = True
    for r in grid:
        v = V(proc, r)
        w = max(l0, l1[0] + l1[1] * r, l2[0] + l2[1] * r)
        if v != w:
            ok = False
            print('mismatch', proc, r, float(v), float(w))
    ck.true(f'{proc}: optimal value = max of the three lines at 51 grid points of [.5,1]', ok)
    # exact pieces from the solver near the switch points
th1 = (a - F('0.203280352')) / F('0.079878928')
ck.eq('immediate: first improvement threshold', th1, F(3068485, 4992433))
th2 = (a - F('0.195605552')) / F('0.083017728')
ck.eq('late: first improvement threshold', th2, F(385, 563))
s1 = (F('0.203280352') - F('0.15726352')) / (F('0.13056') - F('0.079878928'))
s2 = (F('0.195605552') - F('0.15987472')) / (F('0.1253376') - F('0.083017728'))
ck.eq('immediate: second switch', s1, F(2876052, 3167567))
ck.eq('late: second switch', s2, F(2233177, 2644992))
# check the solver at thresholds and on both sides (exact)
for proc, t in (('ref_now', th1), ('ref_now', s1), ('ref_late', th2), ('ref_late', s2)):
    l0, l1, l2 = lines[proc]
    for r in (t - F(1, 10 ** 6), t, t + F(1, 10 ** 6)):
        ck.eq(f'{proc} at {float(r):.7f}', V(proc, r), max(l0, l1[0] + l1[1] * r, l2[0] + l2[1] * r))
ck.eq('immediate at .8', V('ref_now', F(4, 5)), F('0.2671834944'))
ck.eq('late at .8', V('ref_late', F(4, 5)), F('0.2620197344'))
# pilot first remains optimal throughout (checked on the grid)
ok = True
for proc in lines:
    for r in grid[::5]:
        m = Model((('P', {'proc': proc, 'r': r}),))
        if vmax(m.plans(2, F(1), only=('P',)), h) != vmax(m.plans(2, F(1)), h):
            ok = False
ck.true('pilot first optimal on the grid for both timings', ok)
# same field return
ck.eq('same pilot field return', pilot('ref_late', r=F(4, 5))[0], pilot()[0])
ck.finish()
