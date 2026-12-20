"""Appendix E, Theorem th:gain2 and Figure 7: exact upper envelopes in nu, gamma, rho."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv_model import *
F = Fr
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


def mk(param, off):
    if param == 'nu':
        return lambda v: Model(office=off, prior=((1 - v) / 2, (1 - v) / 2, v))
    if param == 'gamma':
        return lambda v: Model(office=off, gamma=v)
    return lambda v: Model(office=off, rho=v)


printed = {'nu': [F(368063, 3827273), F(603061, 6121547), F(750177, 5341327), F(3, 19), F(29, 159), F(880631, 1626121),
                  F(181, 311), F(2455269, 3200759), F(13917, 14905)],
           'gamma': [F(2, 17), F(13, 23), F(141047, 156672), F(223991, 239616)],
           'rho': [F(625275, 2859142), F(899675, 2441738), F(20, 29)]}
counts = {'nu': (10, 5, 10, 23), 'gamma': (3, 2, 5, 10), 'rho': (1, 2, 4, 7)}
maxima = {'nu': (F(2329, 6887), F(320266011, 2152187500)), 'gamma': (F(13, 112), F(1987291, 10937500)), 'rho': (F(49, 64), F(421609, 2500000))}
region = {'nu': ('below', F(2455269, 3200759)), 'gamma': ('below', F(223991, 239616)), 'rho': ('above', F(625275, 2859142))}
openings = {'nu': [(F(0), F(750177, 5341327), ('Q', 0, True)), (F(750177, 5341327), F(13917, 14905), ('U', None, True)), (F(13917, 14905), F(1), ('G',))],
            'gamma': [(F(0), F(1), ('U', None, True))],
            'rho': [(F(0), F(899675, 2441738), ('S', 0)), (F(899675, 2441738), F(1), ('U', None, True))]}
import re
FIGFILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'figures', 'discovery.tex')
FIG = {}
for name, line in zip(('nu', 'gamma', 'rho'), [l for l in open(FIGFILE) if l.startswith(r'\draw[teal,very thick')]):
    FIG[name] = [(float(a), float(b)) for a, b in re.findall(r'\(([0-9.]+),([0-9.]+)\)', line)]
roots = [('G',), ('S', 0), ('U', None, True), ('U', None, False), ('Q', 0, True), ('Q', 0, False), ('Q', 1, True), ('Q', 1, False)]
for param in ('nu', 'gamma', 'rho'):
    K, val = {}, {}
    for off in ('A', 'H', 'AH'):
        K[off], _ = envelope(mk(param, off), 0, 1)
    chk(param + ': joint kinks equal the printed left endpoints', K['AH'] == printed[param])
    chk(param + ': active line counts (A,H,AH) = %s' % (counts[param][:3],), tuple(len(K[o]) + 1 for o in ('A', 'H', 'AH')) == counts[param][:3])
    V = lambda off, x: solve(mk(param, off)(x))
    nodes = sorted(set([F(0), F(1)] + K['A'] + K['H'] + K['AH']))
    extra = []
    for l, r in zip(nodes, nodes[1:]):
        dl, dr = V('A', l) - V('H', l), V('A', r) - V('H', r)
        if dl * dr < 0:
            extra.append(l + (r - l) * dl / (dl - dr))
    nodes = sorted(set(nodes + extra))
    chk(param + ': %d merged nodes' % counts[param][3], len(nodes) == counts[param][3])
    gains = [(x, V('AH', x) - max(V('A', x), V('H', x))) for x in nodes]
    side, thr = region[param]
    good = all(gv >= 0 for _, gv in gains)
    for x, gv in gains:
        strict = (x < thr) if side == 'below' else (x > thr)
        good = good and ((gv > 0) == strict)
    chk(param + ': strict gain exactly %s %s (gain is affine between nodes)' % (side, thr), good)
    mx = max(gains, key=lambda t: t[1])
    chk(param + ': maximum gain %s at %s' % (mx[1], mx[0]), mx == maxima[param])
    good = True
    for a, b, act in openings[param]:
        for x in (a + (b - a) / 3, a + 2 * (b - a) / 3):
            v = V('AH', x)
            good = good and solve(mk(param, 'AH')(x), root=act) == v
        for x in (a, b):
            good = good and solve(mk(param, 'AH')(x), root=act) == V('AH', x)
    chk(param + ': optimal openings and ties at the switch points', good)
    # Figure 7 polyline (figures/discovery.tex of the code folder, read only)
    pts = FIG[param]
    good = len(pts) == len(nodes)
    for (xf, yf), (x, gv) in zip(pts, gains):
        good = good and abs(xf - float(x)) < 1e-9 and abs(yf - float(gv)) < 1e-9
    chk(param + ': Figure 7 polyline nodes and gains (%d points)' % len(pts), good)
# switches described after the theorem (gamma) and in Section 9.7 (rho)
def plan_at(param, x):
    tr = []
    solve(mk(param, 'AH')(x), trace=tr)
    return {p: a for p, a, _ in tr}
g_int = [(F(1, 20), ('file 0', 'file 0', True)), (F(1, 3), ('file O', 'file 0', True)), (F(3, 4), ('file O', 'file O', True)),
         (F(91, 100), ('file O', None, True)), (F(95, 100), (None, None, False))]
good = True
for x, (nc0, ref0, scr) in g_int:
    pl = plan_at('gamma', x)
    good = good and pl[()] == ('U', None, True)
    good = good and ((pl.get((('U', 'nc'),)) == ('S', 0)) == scr)
    if nc0:
        good = good and pl.get((('U', 'nc'), ('S', 0))) == nc0
    if ref0:
        good = good and pl.get((('U', 'ref'), ('S', 0))) == ref0
    else:
        good = good and pl.get((('U', 'ref'),)) != ('S', 0)
chk('gamma: zero label after noncontact stops at 2/17, after refusal at 13/23; screen dropped after refusal, then after noncontact', good)
pl = plan_at('rho', F(3, 10))
chk('rho in (.2187,.3685): screen first, call only after label 0',
    pl[()] == ('S', 0) and pl[(('S', 0),)][0] in ('Q', 'U') and pl[(('S', 1),)] == 'file 1' and pl[(('S', 2),)] == 'file 2')
pa, pb = plan_at('rho', F(65, 100)), plan_at('rho', F(9, 10))
chk('rho: zero label after noncontact leads to R below 20/29 and to O above',
    pa[(('U', 'nc'), ('S', 0))] == 'file 0' and pb[(('U', 'nc'), ('S', 0))] == 'file O')
print('RESULT: PASS' if ok else 'RESULT: FAIL')
