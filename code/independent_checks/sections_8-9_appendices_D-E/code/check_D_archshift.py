"""Appendix D, Theorem 'Switch from retesting to immediate filing' (th:archshift) and the table
of Section 8.8 (regret column and the switching points). Exact/symbolic arithmetic."""
import sympy as sp
from fractions import Fraction as Fr
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


e, p = sp.symbols('e p')
R = sp.Rational
h = R(23, 100) - R(24, 100) * e
U = (5 - e) * (576 * e + 1849) / 20000
V = (e + 4) * (2375 - 576 * e) / 20000
pK = U / (U + V); pR = (123 - 24 * e) / 224
G = 27648 * e**3 - 39120 * e**2 - 545278 * e + 234755
a = (3 + e) / 8; b = (4 - e) / 8
S = lambda y, s: R(96, 100) * (2 * s - 1) * y - R(1, 100)
K = lambda y, s: R(96, 100) * s * y + R(96, 100)**2 * (1 - s) * (2 * s - 1) * y - R(1, 100) * (2 - s)
# law T=0 has t=e (success a), law T=1 has t=1-e (success b)
chk('S earns (h, h-.24)', sp.simplify(S(-1, a) - h) == 0 and sp.simplify(S(1, b) - (h - R(24, 100))) == 0)
chk('K - S = (-U, V)', sp.simplify(K(-1, a) - S(-1, a) + U) == 0 and sp.simplify(K(1, b) - S(1, b) - V) == 0)
chk('4480000 (pR - pK)(U+V) = G', sp.cancel(4480000 * (pR - pK) * (U + V) - G) == 0)
# prior value of S: law T=1 has weight p
gS = (1 - p) * h + p * (h - R(24, 100))
chk('S value g = h - .24 p', sp.simplify(gS - (h - R(24, 100) * p)) == 0)
# root of G
root = sp.nsolve(G, e, 0.42)
chk('unique root of G in [0,11/24] = .421572022696', abs(root - sp.Float('0.421572022696')) < 1e-12 and
    len([r for r in sp.Poly(G, e).real_roots() if 0 <= r <= R(11, 24)]) == 1)
dm = p * (1 - b) - (1 - p) * (1 - a)
dpm = p * b * (1 - b) - (1 - p) * a * (1 - a)
chk('d- at pK times (U+V)', sp.simplify(dm.subs(p, pK) * (U + V) + (e - 5) * (e + 4) * (576 * e - 263) / 80000) == 0)
chk('d+- at pK times (U+V)', sp.simplify(dpm.subs(p, pK) * (U + V) - (e - 5) * (e + 4) * (192 * e - 271) / 1280000) == 0)
chk('d- at pR', sp.simplify(dm.subs(p, pR) - (8 * e - 13) / 1792) == 0)
chk('d+- at pR', sp.simplify(dpm.subs(p, pR) - (48 * e**3 - 70 * e**2 - 946 * e + 453) / 14336) == 0)
# differences between g and immediate R, F, O at pK, times 2000000(U+V)
g = h - R(24, 100) * p
immR = R(96, 100) * 0 + (2 * p - 1)  # immediate R: no test, capacity 1
immF = 1 - 2 * p
for name, imm, expr in (('R', immR, G), ('F', immF, G + 192000 * e - 51000), ('O', 0, G + 96000 * e - 25500)):
    d = sp.simplify((g - imm).subs(p, pK) * 2000000 * (U + V) - expr)
    chk('g - immediate ' + name + ' at pK', d == 0)
for name, imm, expr in (('R', immR, 0), ('F', immF, (11 - 24 * e) / 56), ('O', 0, (11 - 24 * e) / 112)):
    chk('g - immediate ' + name + ' at pR', sp.simplify((g - imm).subs(p, pR) - expr) == 0)
# signs on the branches
import numpy as np
es = np.linspace(0, float(root), 400)
f = sp.lambdify(e, [(e - 5) * (e + 4) * (576 * e - 263), (e - 5) * (e + 4) * (192 * e - 271), G + 192000 * e - 51000, G + 96000 * e - 25500, G])
vals = np.array([f(x) for x in es])
chk('sign conditions on [0, root]', (vals[:, 0] > 0).all() and (vals[:, 1] > 0).all() and (vals[:, 2] > 0).all() and (vals[:, 3] > 0).all() and (vals[:, 4] >= -1e-6).all())
es2 = np.linspace(float(root), 11 / 24, 400)
f2 = sp.lambdify(e, [(8 * e - 13), (48 * e**3 - 70 * e**2 - 946 * e + 453), G])
v2 = np.array([f2(x) for x in es2])
chk('sign conditions on [root, 11/24]', (v2[:, 0] < 0).all() and (v2[:, 1] > 0).all() and (v2[:, 2] <= 1e-6).all())
# mixtures equalize
for lam, branch in ((R(0), 'K'), (R(1, 10), 'K'), (R(4, 10), 'K'), (R(45, 100), 'R')):
    ev = lam
    if branch == 'K':
        mu = R(24, 100) / (U + V)
        Jm = [(1 - mu) * S(-1, a) + mu * K(-1, a), (1 - mu) * S(1, b) + mu * K(1, b)]
    else:
        mu = R(3, 28)
        Jm = [(1 - mu) * S(-1, a) + mu * (-1), (1 - mu) * S(1, b) + mu * 1]
    Jm = [sp.nsimplify(x.subs(e, ev)) for x in Jm]
    pv = pK.subs(e, ev) if pK.subs(e, ev) <= pR.subs(e, ev) else pR.subs(e, ev)
    gv = (h - R(24, 100) * pv).subs(e, ev)
    chk('lambda=%s: mixture equalizes at g; regret 1-g = %.9f' % (lam, float(1 - gv)), sp.simplify(Jm[0] - gv) == 0 and sp.simplify(Jm[1] - gv) == 0)
table = {R(0): 0.888367565, R(1, 10): 0.912987459, R(4, 10): 0.986814673, R(45, 100): 0.998214286}
for lam, v in table.items():
    gg = (h - R(24, 100) * sp.Min(pK, pR)).subs(e, lam)
    chk('table regret at lambda=%s' % lam, abs(float(1 - gg) - v) < 5e-10)
chk('g = 0 at e = 11/24 (pR = 1/2)', sp.simplify((h - R(24, 100) * pR).subs(e, R(11, 24))) == 0 and pR.subs(e, R(11, 24)) == R(1, 2))
# floors of the table of Section 8.8 and the uniformity claims
t = sp.symbols('t')
floors = {R(0): -0.011447288, R(1, 10): -0.012753344, R(4, 10): -0.031269528, R(45, 100): -0.030625000}
for lam, fv in floors.items():
    ev = lam
    if lam < R(45, 100):
        mu = (R(24, 100) / (U + V)).subs(e, ev)
        Jy = lambda y, s: (1 - mu) * S(y, s) + mu * K(y, s)
    else:
        mu = R(3, 28)
        Jy = lambda y, s: (1 - mu) * S(y, s) + mu * y
    st = (3 + t) / 8
    J1, Jm1 = sp.expand(Jy(1, st)), sp.expand(Jy(-1, st))
    cands = []
    # m at its two extreme values for each t; J affine in m
    for sgn in (-1, 1):
        mexpr = t + sgn * lam
        for piece in ((0, 1),):
            pass
    import numpy as np
    fJ1, fJm1 = sp.lambdify(t, J1), sp.lambdify(t, Jm1)
    best = 1e9
    for tv in np.linspace(0, 1, 200001):
        for mv in (max(0.0, tv - float(lam)), min(1.0, tv + float(lam))):
            best = min(best, mv * fJ1(tv) + (1 - mv) * fJm1(tv))
    chk('floor at lambda=%s: %.9f vs printed %.9f' % (lam, best, fv), abs(best - fv) < 2e-9)
    # uniformity: J1 nondecreasing, J-1 nonincreasing, .30-Lipschitz, sum >= -.04
    d1, dm1 = sp.diff(J1, t), sp.diff(Jm1, t)
    ts = np.linspace(0, 1, 2001)
    f1, fm1 = sp.lambdify(t, d1), sp.lambdify(t, dm1)
    v1 = np.array([f1(x) for x in ts]); vm = np.array([fm1(x) for x in ts])
    sm = np.array([fJ1(x) + fJm1(x) for x in ts])
    chk('lambda=%s: J1 nondecreasing, J-1 nonincreasing, both .30-Lipschitz, sum >= -.04' % lam,
        (v1 >= -1e-12).all() and (vm <= 1e-12).all() and (abs(v1) <= .30 + 1e-12).all() and (abs(vm) <= .30 + 1e-12).all() and (sm >= -.04 - 1e-12).all())
print('RESULT: PASS' if ok else 'RESULT: FAIL')
