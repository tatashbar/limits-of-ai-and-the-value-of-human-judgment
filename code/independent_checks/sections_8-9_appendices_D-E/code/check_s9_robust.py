"""Section 9.10 table and Appendix E Theorem th:rob2 (robust investigation games).
Plan returns are exact; the matrix games are solved by a double oracle with a floating LP and
an exact best-response recursion; equality of upper and lower bounds is tested to 1e-9."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv_game import *
F = Fr
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


E = [(F(1), 0, 0), (0, F(1), 0), (0, 0, F(1))]
Binf = [F(1), F(1), F(95, 100)]
chk('informed value .95 for cause 2 (G then R2)', D - F(1, 100) == F(95, 100))
# entire archive range, gamma = 1/4
cols = [dict(prior=e, gamma=F(1, 4)) for e in E]
exp = {'A': (.828000, .670923, .670923, .279077), 'H': (.626000, .543374, .543374, .406626), 'AH': (.394062, .387100, .387100, .562900)}
for off, ex in exp.items():
    val, lb, w, rows, lab, y = solve_game(cols, Binf, [off])
    floor = min(sum(wi * float(r[j]) for wi, r in zip(w, rows)) for j in range(3))
    v, pol = optimal_policy(Model(office=off))
    pr = max(float(Binf[j] - evaluate_policy(Model(office=off, **cols[j]), pol)) for j in range(3))
    chk('entire range %s: prior-rule loss, regret (common = own), floor' % off,
        abs(val - lb) < 1e-9 and [round(pr, 6), round(val, 6), round(val, 6), round(floor, 6)] == list(ex))
# verified t = 1/3
L = [(F(1, 3), F(2, 3), F(0)), (F(1, 3), F(0), F(2, 3))]
cols = [dict(prior=l, gamma=F(1, 4)) for l in L]
inf = {o: [solve(Model(office=o, **c)) for c in cols] for o in ('A', 'H', 'AH')}
Bc = [max(inf[o][j] for o in inf) for j in range(2)]
exp = {'A': (.510068, .496131, .145415, .315662), 'H': (.410993, .375421, .356910, .436372), 'AH': (.235785, .231269, .231269, .580524)}
for off, ex in exp.items():
    val, lb, w, rows, lab, y = solve_game(cols, Bc, [off])
    floor = min(sum(wi * float(r[j]) for wi, r in zip(w, rows)) for j in range(2))
    valo, lbo, *_ = solve_game(cols, inf[off], [off])
    v, pol = optimal_policy(Model(office=off))
    pr = max(float(Bc[j] - evaluate_policy(Model(office=off, **cols[j]), pol)) for j in range(2))
    chk('verified t=1/3 %s: prior-rule loss, common, own, floor' % off,
        abs(val - lb) < 1e-9 and [round(pr, 6), round(val, 6), round(valo, 6), round(floor, 6)] == list(ex))
# Theorem th:rob2
cstar = F(1092561961, 1204112404); hstar = F(158582307419, 291847166900); ustar = F(64048340193, 145923583450)
Ec = {2: (0, 0, F(1)), 1: (0, F(1), 0), 0: (F(1), 0, 0)}
yes = lambda i: [('Q', True, m, i) for m in 'vp']; no = lambda i: [('Q', False, m, i) for m in 'vp']
p1 = {(): ('Q', 1, True)}
for r in yes(1) + [('Q', 'ref')]:
    p1[(r,)] = 'file 1'
for r in no(1) + [('Q', 'nc')]:
    p1[(r,)] = ('G',); p1[(r, ('G',))] = 'file 2'
p2 = {(): ('U', None, True)}
for c in range(3):
    for mk_ in 'vp':
        p2[(('U', c, mk_),)] = 'file %d' % c
p2[(('U', 'nc'),)] = 'file O'; p2[(('U', 'ref'),)] = 'file O'
p3 = dict(p2); p3[(('U', 'nc'),)] = ('G',); p3[(('U', 'nc'), ('G',))] = 'file 2'
W = [[evaluate_policy(Model(office='H', prior=Ec[c], gamma=F(1, 4)), p) for c in (2, 1, 0)] for p in (p1, p2, p3)]
Wp = [[F(76802, 100000), F(834336, 10 ** 6), F(-98302, 100000)], [F(324, 1000), F(4776, 10000), F(5544, 10000)], [F(7798, 10000), F(19812, 100000), F(36808, 100000)]]
chk('field plan matrix W', W == Wp)
w = [F(413255500), F(7157589817), F(1184569690)]; w = [x / F(8755415007) for x in w]
infc = [F(95, 100), F(1), F(1)]
chk('row weights equalize the three losses at h*', all(infc[j] - sum(w[i] * W[i][j] for i in range(3)) == hstar for j in range(3)))
y = [F(1033635819), F(1287554645), F(597281205)]; y = [v / F(2918471669) for v in y]
chk('each row earns u* against y; sum y.inf - u* = h*', all(sum(y[j] * W[i][j] for j in range(3)) == ustar for i in range(3)) and sum(y[j] * infc[j] for j in range(3)) - ustar == hstar)
import sympy as sp
Mdet = sp.Matrix([[1, 1, 1], [W[1][j] - W[0][j] for j in range(3)], [W[2][j] - W[0][j] for j in range(3)]]).det()
chk('determinant 8755415007/6250000000', Mdet == sp.Rational(8755415007, 6250000000))
Y = dict(zip((2, 1, 0), y)); prior = (Y[0], Y[1], Y[2])
chk('A and H best responses to y at gamma=1/4 earn at most u*', all(solve(Model(office=o, prior=prior, gamma=F(1, 4))) <= ustar for o in ('A', 'H')))
p2m = dict(p2); p2m[(('U', 'nc'),)] = ('S', 0)
p2m[(('U', 'nc'), ('S', 0))] = 'file O'; p2m[(('U', 'nc'), ('S', 1))] = 'file 1'; p2m[(('U', 'nc'), ('S', 2))] = 'file 2'
Lf = lambda c: ((1 - c) * F(279444839984661) + c * F(192055178151957)) / F(456011198281250)
chk('L(c) of the modified plan and L(c*) = u*', all(evaluate_policy(Model(office='AH', prior=prior, gamma_by_cause=(0, c, c)), p2m) == Lf(c) for c in (F(0), F(1, 4), F(1, 2), F(1))) and Lf(cstar) == ustar)
chk('against y with stale (c*,c*,0) the joint optimum is exactly u*', solve(Model(office='AH', prior=prior, gamma_by_cause=(0, cstar, cstar))) == ustar)
for c in (cstar, cstar - F(1, 100), F(1)):
    cols = [dict(prior=e, gamma=g) for g in (F(0), c) for e in E]
    v1, l1, *_ = solve_game(cols, Binf * 2, ['AH']); v2, l2, *_ = solve_game(cols, Binf * 2, ['A', 'H'])
    v3, l3, *_ = solve_game(cols, Binf * 2, ['A', 'H', 'AH'])
    if c >= cstar:
        chk('c=%.6f: joint = standalone lottery = all-three lottery = h*' % float(c), max(abs(v1 - float(hstar)), abs(v2 - float(hstar)), abs(v3 - float(hstar))) < 1e-9)
    else:
        chk('c=%.6f: joint strictly below standalone lottery = h*' % float(c), v1 < float(hstar) - 1e-6 and abs(v2 - float(hstar)) < 1e-9 and abs(v3 - v1) < 1e-9)
cols = [dict(prior=e, gamma=g) for g in (F(0), F(1, 4)) for e in E]
v, lb, *_ = solve_game(cols, Binf * 2, ['AH'])
chk('joint value on gamma in [0,1/4] = .397135560 (rounded up)', abs(v - .397135560) < 6e-10 and v <= .397135560)
cols0 = [dict(prior=e, gamma=F(0)) for e in E]
v, lb, *_ = solve_game(cols0, Binf, ['A', 'H'])
chk('standalone lottery at gamma = 0 exceeds .428794511', lb > .428794511)
v, pol = optimal_policy(Model(office='AH'))
wr = max(float(Binf[j] - evaluate_policy(Model(office='AH', prior=E[j], gamma=g), pol)) for j in range(3) for g in (F(0), F(1)))
chk('equal-prior joint policy, gamma in [0,1]: worst common regret .7324736', abs(wr - .7324736) < 1e-12)
chk('field-only lottery .5433745', round(float(hstar), 7) == .5433745)
print('RESULT: PASS' if ok else 'RESULT: FAIL')
