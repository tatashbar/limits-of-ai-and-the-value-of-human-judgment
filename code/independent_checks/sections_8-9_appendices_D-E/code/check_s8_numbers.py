"""Section 8 and Appendix D: numbers that need the two-date evidence model but no robust game
(reversal table, balanced table, pilot flows, incidence table, sign and lottery numbers,
archive example). Own model (pilot_model.py), exact arithmetic."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_game import *
from profile_polytope import vertices, PROFILES
F = Fr
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


r6 = lambda v: round(float(v), 6)
# eq. (archiveindex)
t = F(1, 3)
r = F(25, 100) - F(5, 100) * t
chk('archive index identities', 1 - r / F(40, 100) == (3 + t) / 8 and F(80, 100) * (1 - r / F(40, 100)) - F(35, 100) == F(5, 100) * (2 * t - 1))
chk('r = .225 gives s = 7/16 and t = 1/2', 1 - F(225, 1000) / F(40, 100) == F(7, 16) and (F(25, 100) - F(225, 1000)) / F(5, 100) == F(1, 2))
# base model reproduces the values used in Section 8
laws, w = two_economies(F(1, 2))
vals = [solve(Game(laws, w, office=o)) for o in ('A', 'H', 'AH')]
chk('equal-prior values .252376112, .25217922128, .25340451872', vals == [F(252376112, 10 ** 9), F(25217922128, 10 ** 11), F(25340451872, 10 ** 11)])
chk('.071976112 and .00102840672 and .00122529744', vals[0] - F(1804, 10000) == F(71976112, 10 ** 9)
    and vals[2] - vals[0] == F(102840672, 10 ** 11) and vals[2] - vals[1] == F(122529744, 10 ** 11))
chk('diagnostic with sign rule .1804', solve(Game(laws, w, office='A', allow_pilot=False, allow_audit=False, dates=1)) == F(1804, 10000))
# pilot flows
chk('plain flows (-.0515, .0025), public flows (-.014, .0049)',
    [pilot_kernel(th, 'plain')[0] for th in (0, 1)] == [F(-515, 10000), F(25, 10000)]
    and [pilot_kernel(th, 'public')[0] for th in (0, 1)] == [F(-14, 1000), F(49, 10000)])
chk('mixture mean flows -.0245, -.00455; negative after either reading (also after two positive readings)',
    (F(-515, 10000) + F(25, 10000)) / 2 == F(-245, 10000) and (F(-14, 1000) + F(49, 10000)) / 2 == F(-455, 100000)
    and all(q * hi + (1 - q) * lo < 0 for q in (F(62, 100), F(38, 100), F(3844, 5288)) for lo, hi in ((F(-515, 10000), F(25, 10000)), (F(-14, 1000), F(49, 10000)))))
# reversal table
exp = {0: ['0.000000', '0.122800', '0.105888', '0.068048', '0.087416'], 1: ['0.000000', '0.107096', '0.147096', '0.169423', '0.127534']}
for idx in (0, 1):
    p = {z: (F(7, 32) if z[idx] == z[2] else F(1, 32)) for z in PROFILES}
    g = Game([Law(p, F(1, 2))], [1], office='AH')
    got = ['%.6f' % float(solve(g, root=rt)) for rt in (('stop',), ('L',), ('Da',), ('P', 'plain'), ('P', 'public'))]
    marg = [sum(v for z, v in p.items() if z[i] == 1) for i in range(3)]
    chk('reversal table row %d and margins one half' % idx, got == exp[idx] and marg == [F(1, 2)] * 3)
chk('.59 and .1228', F(5, 10) + F(75, 100) * (F(62, 100) - F(5, 10)) == F(59, 100) and D * F(18, 100) - F(5, 100) == F(1228, 10000))
pol = {}
solve(Game([Law({z: (F(7, 32) if z[1] == z[2] else F(1, 32)) for z in PROFILES}, F(1, 2))], [1], office='AH'), policy_out=pol)
want = {'B': 'F', 'M': 'F', 'N': 'F', 'G': 'R', 'X': 'R'}
chk('second law: plain pilot; F after B,M,N; R after G,X; wait after U; F on b\', R on g\',u\'',
    pol[()] == ('P', 'plain') and all(pol[((('P', 'plain', o, None), None),)] == ('file', f) for o, f in want.items())
    and pol[((('P', 'plain', 'U', None), None),)] == ('W',)
    and [pol[((('P', 'plain', 'U', None), None), (('W',), y))] for y in 'gbu'] == [('file', 'R'), ('file', 'F'), ('file', 'R')])
# balanced table (Appendix D)
res = {}
for z0 in [(i, p, 0) for i in (0, 1) for p in (0, 1)]:
    for z1 in [(i, p, 1) for i in (0, 1) for p in (0, 1)]:
        pat = (z0[0] != z1[0], z0[1] != z1[1])
        for off in ('A', 'H', 'AH'):
            v = solve(Game([Law({z0: F(1, 2), z1: F(1, 2)}, F(1, 2))], [1], office=off, allow_audit=False))
            res.setdefault((pat, off), []).append((v, z0, z1))
exp = {(False, False): [F(25, 10000), F(49, 10000), F(49, 10000)], (True, False): [F(1804, 10000)] * 3,
       (False, True): [F(23406352, 10 ** 8), F(171562, 10 ** 6), F(23406352, 10 ** 8)], (True, True): vals}
chk('balanced table (16 pairs, maximum per pattern)', all([max(res[(pat, o)])[0] for o in ('A', 'H', 'AH')] == e for pat, e in exp.items()))
chk('pairs (000,111) and (110,001) attain all three maxima',
    all(v == vals[i] for i, o in enumerate(('A', 'H', 'AH')) for v, z0, z1 in res[((True, True), o)] if (z0, z1) in (((0, 0, 0), (1, 1, 1)), ((1, 1, 0), (0, 0, 1)))))
chk('1.492 <= 2(1 - M_AH)', F(1492, 1000) <= 2 * (1 - vals[2]))
chk('archive is useless when the law is known (balanced pairs with audits allowed)',
    solve(Game([Law({(0, 0, 0): F(1, 2), (1, 1, 1): F(1, 2)}, F(1, 2))], [1], office='AH')) == vals[2])
# incidence table (Section 8.8) with the free joint lottery at eta = 0
cols = [Law({(0, 0, 0): 1}, 0), Law({(1, 1, 1): 1}, 1)]
val, low, wts, rows, lab, pols, y = game(cols, [F(1)] * 2, ['AH'])
chk('free joint regret at the original pair .746804357', round(val, 9) == .746804357)
exp = {'000': (1.7103, -9.1159, 5.9485, .2532, .2639, .2036, .0602, .7361),
       '111': (1.3921, -14.5635, 12.0325, .2532, .4390, .3145, .1245, .5610),
       'mixed': (.9306, -11.0601, 8.8316, -.3674, .3358, .2383, .0975, .6642)}
laws3 = {'000': Law({(0, 0, 0): 1}, 0), '111': Law({(1, 1, 1): 1}, 1), 'mixed': Law({(0, 0, 1): F(1, 2), (1, 1, 0): F(1, 2)}, F(1, 2))}
for name, law in laws3.items():
    tot = {}
    for wi, pol in zip(wts, pols):
        if wi < 1e-12:
            continue
        acc = incidence(Game([law], [1], office='AH'), pol)
        for k_, v in acc.items():
            tot[k_] = tot.get(k_, 0) + wi * float(v)
    got = (tot['elig'], tot['other'], tot['treas'], tot['net'], tot['adopt'], tot['cover'], tot['adopt'] - tot['cover'], 1 - tot['adopt'])
    chk('incidence row %s' % name, tuple(round(x, 4) for x in got) == exp[name])
    if name == 'mixed':
        chk('mixed district fees about 1.2980', round(tot['elig'] - tot['net'], 4) == 1.2980)
# sign contract and lotteries
Mf = max(vals)
chk('contract cutoff .493399838 = .746804357 - M(0)', round(.746804357 - float(Mf), 9) == .493399838)
chk('mixsign bracket bound (.508 - 2M)/.508 > 0', (F(508, 1000) - 2 * Mf) / F(508, 1000) > 0)
chk('mixsign example (1-.3)(.746804357)+.3(.5) = .672763050', round(.7 * .746804357 + .3 * .5, 9) == .672763050)
V0 = vertices(F(0))
mval = lambda p: sum(p[j] * PROFILES[j][2] for j in range(8))
pts = list(V0)
for a, b in itertools.combinations(V0, 2):
    ma, mb = mval(a), mval(b)
    if (ma - F(1, 2)) * (mb - F(1, 2)) < 0:
        lam = (F(1, 2) - mb) / (ma - mb); pts.append(tuple(lam * x + (1 - lam) * yy for x, yy in zip(a, b)))
pts = sorted(set(pts))
chk('seven vertices and four chord intersections with m = 1/2', len(V0) == 7 and len(pts) == 11)
val3, low3, w3, rows3, lab3, pols3, y3 = game(cols, [F(1)] * 2, ['A', 'H', 'AH'])
worst = 0
for p in pts:
    m = mval(p); law = Law({PROFILES[j]: p[j] for j in range(8) if p[j]}, m)
    B = max(solve(Game([law], [1], office=o)) for o in ('A', 'H', 'AH'))
    Jv = sum(F(float(wi)).limit_denominator(10 ** 12) * evaluate(Game([law], [1], office=l), pol) for wi, l, pol in zip(w3, lab3, pols3) if wi > 1e-12)
    worst = max(worst, float(B - (F(7, 10) * Jv + F(3, 10) * (abs(2 * m - 1) - F(1, 2)))))
chk('private purchase lottery rho=.30, k=.50: worst regret .672763050 on the eleven points', round(worst, 9) == .672763050)
# archive example of Appendix D.3
s_m, s_p, s_b = F(3, 8), F(1, 2), F(7, 16)
pair = D ** 2 * (F(1, 2) * s_m ** 2 * (-1) + F(1, 2) * s_p ** 2 * 1)
bal = D ** 2 * s_b ** 2 * (F(1, 2) * (-1) + F(1, 2) * 1)
chk('two-success rule: pair minus balanced = .96^2 (7/128); equal expected costs',
    pair - bal == D ** 2 * F(7, 128) and (s_m + s_p) / 2 == s_b)
# Theorem th:slab constants
flows = [pilot_kernel(th, pr)[0] for th in (0, 1) for pr in ('plain', 'public')]
chk('pilot flows within [-.08,.005]; returns within [-1.2,1.005]; span <= 3; 3/4 * delta/2 = 3 delta/8',
    min(flows) >= F(-8, 100) and max(flows) <= F(5, 1000) and -1 - F(8, 100) - F(10, 100) >= F(-12, 10)
    and F(1005, 1000) + F(12, 10) <= 3 and 3 * 2 * F(1, 8) * F(1, 2) == F(3, 8))
# procurement lines (arithmetic)
lines = {0: [(.746804357, .796893950), (.747428616, .320054777), (.749903069, 0)],
         .05: [(.777992950, .462358747), (.778186539, .311214593), (.779922626, 0)]}
bp = {0: (.001309162, .007731339), .05: (.001280824, .005578423)}
good = True
for eta, L in lines.items():
    for i in range(2):
        f = (L[i + 1][0] - L[i][0]) / (L[i][1] - L[i + 1][1])
        good = good and abs(f - bp[eta][i]) < 5e-9  # inputs are rounded to 1e-9
chk('procurement breakpoints (from the rounded printed lines, tolerance 5e-9)', good)
chk('lottery regret at f=.004 is .748709 < .749903', round(.747428616 + .320054777 * .004, 6) == .748709)
chk('break-even fees .003098712 and .001929676', round(.749903069 - .746804357, 9) == .003098712 and round(.779922626 - .777992950, 9) == .001929676)
print('RESULT: PASS' if ok else 'RESULT: FAIL')
