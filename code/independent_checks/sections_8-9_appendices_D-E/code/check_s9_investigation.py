"""Section 9 and Appendix E (Sections E.1, E.3, E.4, E.6, E.7): own recursion, exact arithmetic.
Checks every printed number of these parts except Theorem th:gain2 (check_s9_regions.py) and the
robust games (check_s9_robust.py)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv_model import *
F = Fr
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


def r6(v):
    return round(float(v), 6)


# --- response cells (Section 9.4 table)
chk('ordinary cells 3/16, 13/64, 9/20, 51/320', cells(F(1, 4)) == (F(3, 16), F(13, 64), F(9, 20), F(51, 320)))
chk('intensive cells 1/5, 3/5, 1/5, 0', cells(F(3, 4)) == (F(1, 5), F(3, 5), F(1, 5), F(0)))
chk('51/320 = (1/4)(.85)(3/4)', F(1, 4) * F(85, 100) * F(3, 4) == F(51, 320))
# file law
g = F(1, 4)
chk('two zero labels for b=1: .2575 vs .325^2', g + (1 - g) * F(1, 100) == F(2575, 10000) and (g + (1 - g) * F(1, 10)) ** 2 == F(325, 1000) ** 2)
chk('label correct 41/60, reach .656, verified .13325, open verified .4',
    g / 3 + (1 - g) * F(8, 10) == F(41, 60) and F(41, 60) * F(96, 100) == F(656, 1000)
    and F(656, 1000) * F(13, 64) == F(13325, 100000) and (F(8, 10) + F(7, 10) + F(5, 10)) * F(6, 10) / 3 == F(4, 10))
# --- budget table
table = {0: (0, 0, 0), 1: (0, 0, 0), 2: (.332, 0, .332), 3: (.332, .172740, .332), 4: (.332, .276, .332), 5: (.332, .276, .332),
         6: (.332, .452, .452), 7: (.332, .452, .463010), 8: (.332, .452, .463010), 9: (.332, .452, .510946)}
for B in range(10, 15):
    table[B] = (.332, .452, .600202)
table.update({15: (.362, .452, .600202), 16: (.404672, .452, .600202), 17: (.404672, .452, .600202),
              18: (.423630, .562868, .600202)})
for B in range(19, 26):
    table[B] = (.510202, .562868, .600202)
first = {2: ('S', 0), 3: ('S', 0), 4: ('S', 0), 5: ('S', 0), 6: ('U', None, True), 7: ('S', 0), 8: ('S', 0), 9: ('Q', 0, True)}
roots = [('stop',), ('G',), ('S', 0), ('U', None, False), ('U', None, True), ('Q', 0, False), ('Q', 0, True), ('Q', 1, False), ('Q', 1, True)]
bad = []
for B, exp in table.items():
    vals = [solve(Model(office=o, budget=B)) for o in ('A', 'H', 'AH')]
    if tuple(r6(v) for v in vals) != tuple(round(e, 6) for e in exp):
        bad.append(B)
    if B >= 2:
        fr = [r for r in roots if solve(Model(office='AH', budget=B), root=r) == vals[2]]
        want = first.get(B, ('U', None, True))
        if fr != [want]:
            bad.append(('first', B, fr))
chk('budget table (Section 9.5) values and unique joint first actions, budgets 0..25 %s' % bad, not bad)
chk('strict joint gain exactly for B >= 7', all((solve(Model(office='AH', budget=B)) > max(solve(Model(office='A', budget=B)), solve(Model(office='H', budget=B)))) == (B >= 7) for B in range(0, 23)))
# --- Appendix E first-action table
exp = {'A': [0, .307920, .332, None, None, None, None, None, None],
       'H': [0, .421520, .252, .276, .452, .172740, .225200, .172740, .225200],
       'AH': [0, .421520, .542461, .444662, .600202, .455163, .510946, .438015, .499129]}
good = True
for off, row in exp.items():
    for r, e in zip(roots, row):
        v = solve(Model(office=off), root=r)
        if (v is None) != (e is None) or (v is not None and r6(v) != round(e, 6)):
            good = False; print('   mismatch', off, r, v, e)
chk('Appendix E table of first choices at ten points', good)
# --- Section 9.6 numbers
chk('noncontact posterior (.2,.3,.5), refusal posterior (.4,.35,.25)',
    [F(2, 10), F(3, 10), F(5, 10)] == [1 - x for x in (F(8, 10), F(7, 10), F(5, 10))]
    and [x * F(2, 10) / F(4, 10) for x in (F(8, 10), F(7, 10), F(5, 10))] == [F(4, 10), F(35, 100), F(25, 100)])
chk('17/43 and 68/107', F(2, 10) * F(85, 100) / (F(2, 10) * F(85, 100) + F(8, 10) * F(325, 1000)) == F(17, 43)
    and F(4, 10) * F(85, 100) / (F(4, 10) * F(85, 100) + F(6, 10) * F(325, 1000)) == F(68, 107))
chk('.39 and .40 and eq. (gain2) = .6002016', F(6, 10) * F(8, 10) - F(75, 1000) * F(12, 10) == F(39, 100)
    and 2 * (F(4, 10) * F(85, 100) + F(6, 10) * F(6, 10)) - 1 == F(4, 10)
    and F(452, 1000) + F(1, 3) * (D ** 3 * F(39, 100) - F(3, 100)) + F(2, 15) * (D ** 3 * F(4, 10) - F(3, 100)) == F(6002016, 10 ** 7))
chk('.452 = .96(8/15)-.06', D * F(8, 15) - F(6, 100) == F(452, 1000))
chk('two dates / two-date handoff remove the gain', all(solve(Model(office='AH', **kw)) == F(452, 1000) for kw in (dict(T=2), dict(handoff_dates=2))))
st = {}
v = solve(Model(office='AH', compulsory=True), stats=st)
fee = sum(val[1] for val in st.values())
chk('compulsory: .5424608, mean fee .0916 (disagreement .16), starts with screen',
    v == F(5424608, 10 ** 7) and fee == F(916, 10000) and solve(Model(office='AH', compulsory=True), root=('S', 0)) == v)
st = {}; solve(Model(office='AH'), stats=st)
chk('voluntary mean research fee .074', sum(val[1] for val in st.values()) == F(74, 1000))
st = {}; v7 = solve(Model(office='AH', budget=7), stats=st)
disagree = F(41, 60) * F(96, 100) * F(51, 320) + F(19, 60) * F(25, 100) * (F(13, 64) + F(9, 20))
chk('seven points: disagreement .1562557291..., mean bill 6.1562557291... points',
    abs(float(disagree) - .1562557291) < 1e-10 and sum(val[1] for val in st.values()) == F(6, 100) + disagree / 100)
chk('nine points with exempt handoff after a null reaches .6002016', solve(Model(office='AH', budget=9, exempt_null_reserve=True)) == F(6002016, 10 ** 7))
tr = []; solve(Model(office='AH', budget=10), trace=tr)
pol = {p: a for p, a, _ in tr}
chk('ten-point joint plan as in the table of Section 9.6',
    pol[()] == ('U', None, True) and pol[(('U', 'nc'),)] == ('S', 0) and pol[(('U', 'ref'),)] == ('S', 0)
    and pol[(('U', 'nc'), ('S', 0))] == 'file O' and pol[(('U', 'ref'), ('S', 0))] == 'file 0'
    and all(pol[(('U', c, m),)] == 'file %d' % c for c in range(3) for m in 'vp'))
# --- Section 9.8: contradiction table and Proposition prop:correction
P = (F(6, 10), F(0), F(4, 10))
rows = {0: (.2, 0, 0), 3: (.446460, 0, 0), 4: (.716098, .800781, .04), 6: (.807810, .95, .04)}
good = True
for off, shift in (('H', 0), ('AH', 0), ('A', 9)):
    for B in range(0, 20):
        st = {}
        v = solve(Model(prior=P, gamma=1, office=off, budget=B), stats=st)
        c2 = sum(val[0] for (s, a, t), val in st.items() if s[0] == 2 and a == 2) / F(4, 10)
        a0 = sum(val[0] for (s, a, t), val in st.items() if s[0] == 0 and a not in (0, 'O')) / F(6, 10)
        key = max(k for k in rows if k + (shift if k > 0 else 0) <= B)
        e = rows[key]
        if off == 'A' and key > 0:
            want = (round(e[0] - .09, 6), round(e[1], 6), round(e[2], 6))
        else:
            want = tuple(round(x, 6) for x in e)
        if (r6(v), r6(c2), r6(a0)) != want:
            good = False; print('   ', off, B, r6(v), r6(c2), r6(a0), want)
chk('contradiction table (H, AH; A with thresholds 12, 13, 15)', good)
chk('linkable file: .94 (A, AH), .86 (H)', [solve(Model(prior=P, gamma=0, linkable=True, office=o)) for o in ('A', 'H', 'AH')] == [F(94, 100), F(86, 100), F(94, 100)])
chk('.44646 one-date rule, .80078125, .95, .98, .78',
    D * (F(6, 10) * D - F(4, 10) * F(25, 100) * (1 - F(13, 64))) - F(3, 100) == F(44646, 100000)
    and F(75, 100) + F(25, 100) * F(13, 64) == F(80078125, 10 ** 8) and F(75, 100) + F(25, 100) * F(8, 10) == F(95, 100)
    and F(6, 10) + F(4, 10) * F(95, 100) == F(98, 100))
def can_correct(off, B):
    """One date: does some single service make R2 available on a record impossible under cause 0?"""
    m = Model(prior=P, gamma=1, office=off, budget=B, T=1)
    acts = [('G',), ('S', 0), ('U', None, False), ('U', None, True)] + [('Q', i, e) for i in (0, 1) for e in (False, True)]
    for a in acts:
        fee = m.fee[a[0]] + (2 if a[0] in 'QU' and a[2] else 0)
        if fee > B:
            continue
        kern = {('G',): None} if a[0] == 'G' else (m.screen(0) if a[0] == 'S' else m.contact(a[0], a[1], a[2]))
        for rec, lik in kern.items():
            if lik is None:
                continue
            l0 = sum(li for (b, _, _), li in zip(m.states, lik) if b == 0)
            l2 = sum(li for (b, _, _), li in zip(m.states, lik) if b == 2)
            prepared = (a[0] == 'U' and rec[1] == 2) or (a[0] == 'S' and rec[1] == 2)
            if prepared and l2 > 0 and l0 == 0:
                return True
    return False
chk('one date: a clean correction of cause 2 is possible exactly from 4 points (H, AH) and 13 (A)',
    all(can_correct(o, B) == (B >= thr) for o, thr in (('H', 4), ('AH', 4), ('A', 13)) for B in range(0, 16)))
# --- Section 9.9 household table
exp = {'A': [.6, .6, .15, 0, .096, .6072, .4307, .5693, .1765, .3928, 1.5520, -19.7120, 16.9400, .3320],
       'H': [.48, .4, 0, .4667, 0, .2931, .2155, .7845, .0777, .7069, 1.2032, -9.7280, 7.7736, .4520],
       'AH': [.792, .76, .054, .1433, .0319, .4554, .3328, .6672, .1226, .5446, 1.7506, -15.0582, 12.1573, .6002]}
good = True
for off in ('A', 'H', 'AH'):
    st = {}
    v = solve(Model(office=off), stats=st)
    pr = [sum(val[0] for (s, a, t), val in st.items() if s[0] == b) for b in range(3)]
    Pq = lambda c: sum(val[0] for key, val in st.items() if c(*key))
    out = [Pq(lambda s, a, t: s[0] != 0 and a == s[0]) / (pr[1] + pr[2]), Pq(lambda s, a, t: s[0] == 2 and a == 2) / pr[2],
           Pq(lambda s, a, t: s[0] == 0 and a in (1, 2)) / pr[0], Pq(lambda s, a, t: a == 'O'),
           sum(val[0] * 2 * D ** t for (s, a, t), val in st.items() if s[0] == 0 and a in (1, 2))]
    adopt = pay = elig = oth = treas = F(0)
    for (s, a, t), (mass, fe) in st.items():
        k = D ** t; b = s[0]
        r_ = k if a in (0, 2) else 0; f_ = k if a == 1 else 0
        hh = (F(2, 10) if a == b else F(25, 100)) * r_
        dd = (F(15, 100) if b == 1 else F(5, 100)) * f_
        ad = F(8, 10) * r_ + dd; Pp = 3 * (F(7, 10) * r_ - hh + dd) + hh; Nn = F(1, 10) * r_ + hh
        adopt += mass * ad; pay += mass * Pp / 3
        elig += mass * 20 * (Pp - 2 * ad); oth += mass * 20 * (Nn - 2 * ad); treas += mass * (20 * (4 * ad - Pp - Nn) - (r_ + 2 * f_)) - fe
    out += [adopt, pay, 1 - pay, adopt - pay, 1 - adopt, elig, oth, treas, 2 * elig + oth + treas]
    got = [round(float(x), 4) for x in out]
    if got != [round(x, 4) for x in exp[off]] or 2 * elig + oth + treas != v:
        good = False; print('   ', off, got)
chk('household table of Section 9.9 (all 14 rows, three offices)', good)
# --- Theorem th:verify2
target = F(11112236609, 24000000000)
good = True
for i in range(0, 60):
    q = F(1, 4) + F(i, 60) * F(1, 12)
    vH = solve(Model(office='H', q_int=q)); vAH = solve(Model(office='AH', q_int=q)); vA = solve(Model(office='A', q_int=q))
    fH = max(F(276, 1000), F(64, 100) * (F(6, 10) + (F(1, 4) - F(15, 100) * q) * (2 * q - 1)) - F(6, 100))
    good = good and vA == F(332, 1000) and vH == fH and vAH == target
for q in (F(1, 3), F(2, 5), F(1, 2), F(3, 4), F(1)):
    good = good and [solve(Model(office=o, q_int=q)) for o in ('A', 'H', 'AH')] == [F(332, 1000), F(452, 1000), F(6002016, 10 ** 7)]
chk('th:verify2 values at 60 points below 1/3 and at 1/3,2/5,1/2,3/4,1', good)
qs = [F(1, 4), F(1, 4) + F(1, 36), F(1, 4) + F(2, 36)]
coef = [(1, 0, 0), (F(-5, 4), 3, F(-3, 4)), (1, -3, 3)]
bern_AH = [solve(MixModel([Model(office='AH', q_int=q) for q in qs], c)) for c in coef]
nonU = [('stop',), ('G',), ('S', 0), ('U', None, False), ('Q', 0, False), ('Q', 0, True), ('Q', 1, False), ('Q', 1, True)]
bern_H = [max(v for r in nonU if (v := solve(MixModel([Model(office='H', q_int=q) for q in qs], c), root=r)) is not None) for c in coef]
bern_HU = [solve(MixModel([Model(office='H', q_int=q) for q in qs], c), root=('U', None, True)) for c in coef]
chk('th:verify2 Bernstein maxima: AH all equal the fraction; H non-U+ all .276; H U+ (.256, .269333.., 211/750)',
    bern_AH == [target] * 3 and bern_H == [F(276, 1000)] * 3 and bern_HU == [F(256, 1000), F(101, 375), F(211, 750)])
# --- Section E.7: two controls
chk('pooled nulls: .332, .452, .583096704', [solve(Model(office=o, pool_nulls=True)) for o in ('A', 'H', 'AH')] == [F(332, 1000), F(452, 1000), F(583096704, 10 ** 9)])
chk('153/322 and the difference .017104896', F(36, 100) * F(85, 100) / (F(36, 100) * F(85, 100) + F(104, 100) * F(325, 1000)) == F(153, 322)
    and D ** 3 * (F(16, 100) * F(85, 100) - F(24, 100) * F(325, 1000)) / 3 == F(17104896, 10 ** 9)
    and F(6002016, 10 ** 7) - F(583096704, 10 ** 9) == F(17104896, 10 ** 9))
good = True
for x in [F(i, 2016) for i in (0, 100, 157, 158, 1000, 1657, 1658, 2016)]:
    vA = solve(Model(office='A', x_redraw=x))
    good = good and vA == max(F(332, 1000), F(31944, 100000) + F(16128, 100000) * x)
    good = good and solve(Model(office='H', x_redraw=x)) == F(452, 1000) and solve(Model(office='AH', x_redraw=x)) == F(6002016, 10 ** 7)
    good = good and ((vA > F(452, 1000)) == (x > F(1657, 2016)))
chk('redrawn stale key: V_A = max{.332, .31944+.16128x}, switch 157/2016, A beats H iff x > 1657/2016', good)
st = {}; solve(Model(office='A', x_redraw=F(1)), stats=st)
chk('A second-screen plan has expected fee .03', sum(v[1] for v in st.values()) == F(3, 100))
# --- Section E.6: two-cause control (own enumeration)
def control(d, f, required=False):
    # tests A (acc .8) and H (acc .7); joint law (both right .5+d, only A .3-d, only H .2-d, both wrong d)
    best = F(0) if not required else None
    cand = []
    if not required:
        cand += [F(0), F(8, 10) - 2 * F(2, 10) - F(2, 100), F(7, 10) - 2 * F(3, 10) - F(2, 100)]
        cand += [max(F(4, 10), F(5, 10) - d) - F(4, 100) - f]
    else:
        cand += [max(F(4, 10), F(5, 10) - d) - F(4, 100) - f]
    return max(cand)
good = True
for d in [F(i, 100) for i in range(0, 21)]:
    for f in (F(0), F(1, 100), F(5, 100)):
        good = good and control(d, f) == max(F(38, 100), F(46, 100) - d - f)
        good = good and control(d, f, True) == max(F(36, 100), F(46, 100) - d) - f
chk('control values V_optional, V_required', good)
chk('control: independence d=.06 gives .40; flip 1/6 gives accuracy .7 and double error 1/6; plan count 291 and 162',
    F(2, 10) * F(3, 10) == F(6, 100) and F(46, 100) - F(6, 100) == F(4, 10)
    and F(8, 10) * F(5, 6) + F(2, 10) * F(1, 6) == F(7, 10) and F(2, 10) * F(5, 6) == F(1, 6)
    and 3 + 2 * (3 + 3 ** 2) ** 2 == 291 and 2 * 9 ** 2 == 162)
print('RESULT: PASS' if ok else 'RESULT: FAIL')
