"""Paper VIII, Appendix B: recomputes every printed number with the independent solver
dynamic.py (exact rational arithmetic), after first reproducing the Section 5 anchors
(.252376112, the three first-action values, the exact regret, the H and AH values).
Run: python3 -I -B appendix_b.py   (from the code folder)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from dynamic import Solver, F, prune

fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


def r6(x):
    s = f"{float(x):.6f}"
    return s.replace('0.', '.', 1) if s.startswith('0.') else s.replace('-0.', '-.', 1)


def rn(x, n):
    s = f"{float(x):.{n}f}"
    return s.replace('0.', '.', 1) if s.startswith('0.') else s.replace('-0.', '-.', 1)


half = F(1, 2)
PLAIN = (('plain', None),); PUBLIC = (('public', None),); BOTH = (('plain', None), ('public', None))

# ---------- anchors from Section 5 ----------
A = Solver()
fa = A.first_actions(half)
check("anchor: first actions at 1/2", (fa['audit'], fa['diag'], fa[('plain', F(0))]),
      (F('.21960816'), F('.2156456928'), F('.252376112')))
B_, p_, reg = A.regret()
check("anchor: regret of A", (B_, p_, reg), ((F(1), F(1)), Fr(146730983, 316418478), Fr(2529229044252793, 3296025812500000)))
check("anchor: H and AH at r=.8", (Solver(procs=PUBLIC).V(half), Solver(procs=BOTH).V(half)),
      (F('.25217922128'), F('.25340451872')))

# ---------- B.3 sensitivity to cost, delivery and delay (office A) ----------
def first_label(S, pi=half):
    fa = S.first_actions(pi)
    best = max(fa.values())
    names = [k for k, v in fa.items() if v == best]
    lab = {'audit': 'D', 'diag': 'L', 'stop': 'stop'}
    return '/'.join(sorted(lab.get(n, 'P') for n in names))

NOCONF = dict(t=dict(M=F(1), N=F(1), X=F(1), G=F(1), B=F(1), U=F(1)), fy=dict(g=F(1), b=F(1), u=F(1)))
rows3 = [("Base", {}, 'P', '.252376', '.767357'),
         ("Pilot unavailable", dict(j=0), 'L', '.180400', '.819600'),
         ("No refusal audit", dict(use_audit=False), 'P', '.252376', '.767357'),
         ("No local diagnostic", dict(use_diag=False), 'P', '.243234', '.776752'),
         ("One evidence date", dict(h=1), 'P', '.227716', '.791596'),
         ("One voucher, two dates", dict(bv=1), 'P', '.234064', '.784062'),
         ("Three dates and vouchers", dict(h=3, bv=3), 'P', '.253583', '.753598'),
         ("Delivery d=0", dict(d=F(0)), 'L', '.180400', '.819600'),
         ("Delivery d=.25", dict(d=F('.25')), 'P', '.190840', '.814317'),
         ("Delivery d=.50", dict(d=F('.5')), 'P', '.221608', '.790112'),
         ("Delivery d=1", dict(d=F(1)), 'P', '.283144', '.745870'),
         ("Pilot fee 0", dict(cP=F(0)), 'P', '.332376', '.695557'),
         ("Pilot fee .10", dict(cP=F('.10')), 'P', '.232376', '.781917'),
         ("Pilot fee .20", dict(cP=F('.20')), 'L', '.180400', '.819600'),
         ("Late share 0", dict(delta=F(0)), 'P', '.254885', '.762069'),
         ("Late share .25", dict(delta=F('.25')), 'P', '.253312', '.765648'),
         ("Late share .75", dict(delta=F('.75')), 'P', '.251440', '.769017'),
         ("Late share 1", dict(delta=F(1)), 'P', '.250504', '.770650'),
         ("No payment reports ever", dict(r1=F(0), r0=F(0)), 'P', '.237173', '.776897'),
         ("No confidence effects", NOCONF, 'P', '.292539', '.736371'),
         ("Retention D=.80", dict(D=F('.8')), 'P', '.193207', '.824008')]
for name, kw, first, v, rg in rows3:
    S = Solver(**kw)
    Bv, pv, rgv = S.regret()
    check(f"B.3 {name}", (first_label(S), r6(S.V(half)), r6(rgv), Bv), (first, v, rg, (F(1), F(1))))

# failed conjecture about speed: one date, pi=.6, r1=0
v0 = Solver(h=1, r1=F(0), delta=F(0)).V(F('.6'))
v1 = Solver(h=1, r1=F(0), delta=F(1)).V(F('.6'))
check("speed: delta=0 and delta=1 values", (rn(v0, 7), rn(v1, 6)), ('.2844424', '.284644'))
check("speed: exact change", v1 - v0, F('.96') * (F('.85') - F('.5')) * F('.75') * F('.4') * (F('.6') * F('.05') - F('.4') * F('.07')))
check("speed: change equals .0002016", v1 - v0, F('.0002016'))

# ---------- B.4 what changes the recommendation (A, H, AH at r=.8) ----------
def lab_ah(S):
    fa = S.first_actions(half)
    best = max(fa.values())
    names = [k for k, v in fa.items() if v == best]
    m = {'audit': 'Audit', 'diag': 'Diagnostic', 'stop': 'Abstain'}
    out = []
    for n in names:
        if n in m: out.append(m[n])
        else: out.append('Plain' if n[0] == 'plain' else 'Public')
    return '/'.join(sorted(out))

rows4 = [("Base, r=.8", {}, ('.252376', '.252179', '.253405'), 'Diagnostic'),
         ("One evidence date", dict(h=1), ('.227716', '.180400', '.227716'), 'Plain'),
         ("One voucher", dict(bv=1), ('.234064', '.180400', '.234064'), 'Plain'),
         ("No audit access", dict(use_audit=False), ('.252376', '.252179', '.253405'), 'Diagnostic'),
         ("Archive only", dict(use_diag=False, j=0), ('.116375', '.116375', '.116375'), 'Audit'),
         ("Uninformative L", dict(diag=(F('.05'), F('.5'), F('.5'))), ('.243234', '.214508', '.243234'), 'Plain'),
         ("Perfect L", dict(diag=(F('.05'), F(0), F(1))), ('.910000', '.910000', '.910000'), 'Diagnostic'),
         ("No pilot access", dict(j=0), ('.180400', '.180400', '.180400'), 'Diagnostic'),
         ("All approvals execute", dict(d=F(1)), ('.283144', '.292758', '.292758'), 'Public'),
         ("All reports immediate", dict(delta=F(0)), ('.254885', '.253951', '.261827'), 'Diagnostic'),
         ("All verified reports late", dict(delta=F(1)), ('.250504', '.251020', '.251020'), 'Public'),
         ("No payment reports", dict(r1=F(0), r0=F(0)), ('.237173', '.237873', '.244983'), 'Diagnostic'),
         ("No confidence effects", NOCONF, ('.292539', '.305153', '.312672'), 'Diagnostic'),
         ("Retention .80", dict(D=F('.8')), ('.193207', '.180407', '.193207'), 'Plain'),
         ("Fixed filing toll .50", dict(tau=F('.5')), ('.000000', '.049493', '.049493'), 'Public'),
         ("Fixed filing toll 1", dict(tau=F(1)), ('.000000', '.000000', '.000000'), 'Abstain')]
for name, kw, vals, first in rows4:
    Sa, Sh, Sj = Solver(procs=PLAIN, **kw), Solver(procs=PUBLIC, **kw), Solver(procs=BOTH, **kw)
    got = (r6(Sa.V(half)), r6(Sh.V(half)), r6(Sj.V(half)))
    check(f"B.4 {name}", (got, lab_ah(Sj)), (vals, first))

# shared errors: majority of three readings with probability xi of a common draw
s = F('.62')
for xi, want in [(F(0), '.325478'), (F('.5'), '.288829'), (F(1), '.253405')]:
    acc = s + (1 - xi) * s * (1 - s) * (2 * s - 1)
    assert acc == xi * s + (1 - xi) * (s ** 3 + 3 * s ** 2 * (1 - s))
    kw = dict(diag=(F('.05'), 1 - acc, acc))
    va, vh, vj = (Solver(procs=p, **kw).V(half) for p in (PLAIN, PUBLIC, BOTH))
    check(f"shared errors xi={xi}: AH value", r6(vj), want)
    print(f"     xi={xi}: A={float(va):.6f} H={float(vh):.6f} AH={float(vj):.6f} strict gain over both: {vj > max(va, vh)}")
    if xi == 1:
        check("shared errors xi=1 strict gain", vj > max(va, vh), True)
    else:
        check(f"shared errors xi={xi} no strict gain", vj > max(va, vh), False)

# automatic implementation: sigma=2 and d=1
check("automatic implementation net field value", F('.20') * (F('.70') - 2 * F('.30')) - F('.08'), F('-.06'))
S = Solver(sigma=F(2), d=F(1))
check("automatic implementation optimum and first action", (r6(S.V(half)), first_label(S)), ('.180400', 'L'))

# ---------- B.1 / B.2 commitments ----------
zs = (F(0), F(3, 35), F(1, 2), F(29, 35))
C = Solver(commit=True, zs=zs)
# cell boundaries from the six posteriors
post = []
for th in ('-', '+'):
    for sg in 'SIL':
        m1, m0 = C.P['signals'][th][(sg, 1)], C.P['signals'][th][(sg, 0)]
        q = F(m1, m1 + m0)
        zq = (max(F(6, 5) - 2 * q, F(3, 4) - q) - F(-1, 5)) / F(1, 4)
        if 0 < zq <= 1:
            post.append(zq)
check("commitment cells", sorted(set(post)), [F(3, 35), F(1, 2), F(29, 35)])
from dynamic import pilot_law
def votes(z):
    out = []
    for th in ('-', '+'):
        st = ''
        for sg in 'SIL':
            m1, m0 = C.P['signals'][th][(sg, 1)], C.P['signals'][th][(sg, 0)]
            from dynamic import vote
            st += vote(F(m1, m1 + m0), F(-1, 5) + z / 4)
        out.append(st)
    return ' / '.join(out).replace('A', 'A')
check("votes by cell", [votes(z) for z in zs], ['MMN / MMN', 'MMN / AMN', 'AMN / AMN', 'AAN / AMN'])
pic = Fr(5008225, 11160987)
want = {'audit': ('.47191286', '.47297771'), 'diag': ('.44886608', '.44488905'),
        ('plain', zs[0]): ('.06386778', '.06383375'), ('plain', zs[1]): ('.51534492', '.51064091'),
        ('plain', zs[2]): ('.11116606', '.05446852'), ('plain', zs[3]): ('.01743490', '-.05237864'),
        'stop': ('.00000000', '.10254801')}
fa1, fa2 = C.first_actions(half), C.first_actions(pic)
for k, (w1, w2) in want.items():
    check(f"B.2 table first action {k}", (rn(fa1[k], 8), rn(fa2[k], 8)), (w1, w2))
Bc, pc, rc = C.regret()
check("B.2 least favourable prior and regret", (Bc, pc, rc), ((F(1), F(1)), pic, Fr(3186009419861, 6510575750000)))
# restricted menu {0,1}
C01 = Solver(commit=True, zs=(F(0), F(1)))
B01, p01, r01 = C01.regret()
check("menu {0,1}: value at 1/2 and regret", (rn(C01.V(half), 4), rn(r01, 4)), ('.1804', '.8196'))
# second cell value at one half is affine in z
v = lambda z: Solver(commit=True, zs=(z,)).first_actions(half)[('plain', z)]
check("second cell at 1/2: .569108192-.627238192 z",
      (v(F(3, 35)), v(F('.2')), v(F('.4'))),
      tuple(F('.569108192') - F('.627238192') * z for z in (F(3, 35), F('.2'), F('.4'))))
vp = lambda z: Solver(commit=True, zs=(z,)).first_actions(pic)[('plain', z)]
sl = (vp(F('.4')) - vp(F('.2'))) / F('.2')
check("second cell slope at pi_c", rn(sl, 8), '-.71876215')
# full compulsion F_c with the 3/35 voting map
Cf = Solver(commit=True, zs=(F(3, 35),))
field, recs = Cf.law('plain', F(3, 35))
k1 = F('.96')
Fc = (field[0] + sum(Km * (-k1 * t) for (_, Km, Kp, t, due) in recs),
      field[1] + sum(Kp * (k1 * t) for (_, Km, Kp, t, due) in recs))
check("F_c", Fc, (F(-23, 25), Fr(40187, 50000)))
check("waiting raises expected capacity to 4812/5375",
      F('.85') * F('.96') * (F(26, 43) * F(20, 17) + F(1, 43) * F(10, 17) + F(16, 43)), Fr(4812, 5375))
# the two plans active at pi_c and the mixing weight
env = C.values(*C.root())
act = [v for v in env if v[0] + pic * (v[1] - v[0]) == C.V(pic)]
check("two active plans at pi_c (10 decimals)", sorted((rn(v[0], 10), rn(v[1], 10)) for v in act),
      sorted([('.6160000000', '.3812039543'), ('.4694736457', '.5612161911')]))
vF = max(act, key=lambda v: v[0]); vD = min(act, key=lambda v: v[0])
wgt = (vD[1] - vD[0] - 0) / ((vD[1] - vD[0]) - (vF[1] - vF[0]))   # weight on F-plan making slope 0
check("weight on the F plan", wgt, Fr(33447803, 119050528))
check("excess regret coefficient", ((1 - Fr(3186009419861, 6510575750000)) + F(23, 25)) / (1 - F(3, 35)),
      Fr(9314296020139, 5952526400000))
check("excess regret coefficient < 1.565", Fr(9314296020139, 5952526400000) < F('1.565'), True)

# ---------- B.2 planner ----------
Mf = lambda x, y: max(x - 2 * y, y - x, 0)
reg_m = (Mf(30, 10) + Mf(15, 5) + Mf(25, 15) - 5) / F(5)
reg_p = (Mf(30, 10) + Mf(20, 0) + Mf(20, 20) - 5) / F(5)
ass_m = (Mf(0, 15) + Mf(70, 15) - 10) / F(5)
ass_p = (Mf(0, 5) + Mf(70, 25) - 10) / F(5)
check("planner table", (reg_m, ass_m, reg_p, ass_p), (2, 9, 5, 3))
check("sources of loss", ((max(reg_m, ass_m) + max(reg_p, ass_p)) / 2 - 1, 1 - F('.252376112')), (6, F('.747623888')))
print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
