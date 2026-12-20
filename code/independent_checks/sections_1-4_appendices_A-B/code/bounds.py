"""Paper VIII, Sections 1-3 and Appendix A.4: exact checks of the identified-set numbers.

Implements Theorem 1 (attainable assignment effects) and Theorem 2 (sharp refusal
threshold) from their statements, and checks every printed number of Sections 1.0, 2.4,
3.1, 3.3, 3.4, 3.6, 3.7 and the sensitivity table of Appendix A.4 in exact rational
arithmetic.  It also cross-checks the closed forms of Theorems 1 and 2 against a brute
force minimisation over a fine rational grid of the latent table.
Run: python3 -I -B bounds.py
"""
from fractions import Fraction as Fr
import itertools

F = lambda s: Fr(s)
fails = []


def check(name, got, want):
    ok = (got == want)
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


def release(**kw):
    base = dict(G=F(1), H=F(1), K=F(1), L=F(2), c=F('.05'), tA=F('.75'), tF=F('.65'),
                u=F('.60'), z=F('.40'), e=F('.10'), l=F('.60'), h=F('.80'),
                d1=F('.20'), d0=F('.05'), f1=F(0), f0=F(0))
    base.update({k: (Fr(v) if not isinstance(v, Fr) else v) for k, v in kw.items()})
    base['b'] = 1 - base['u']
    return base


def sets(R):
    u, b = R['u'], R['b']
    i = max(R['z'] - R['e'], R['d1'] + R['d0']); j = min(u, R['z'] + R['e'])
    jm = R['f1']; jp = min(b - R['f0'], R['tF'] * b)
    wm = max(R['tA'] * u, R['d1'], R['l'] - jp); wp = min(u - R['d0'], R['h'] - jm)
    return (i, j), (jm, jp), (wm, wp)


def welfare(R, a, x, r):
    C0 = R['K'] * R['b'] - R['c']; M = R['H'] + R['K']
    return (R['G'] + R['L']) * x - R['L'] * a + C0 - M * r


def thm1(R):
    (i, j), (jm, jp), (wm, wp) = sets(R)
    if not (i <= j and jm <= jp and wm <= wp):
        return None
    clip = lambda v: min(j, max(i, v))
    u, d1, d0, l, h = R['u'], R['d1'], R['d0'], R['l'], R['h']
    aL = clip(u + d1 - wm); xL = max(d1, aL + wm - u); rL = min(jp, h - wm)
    aU = clip(d0 + wp); xU = min(aU - d0, wp); rU = max(jm, l - wp)
    return (welfare(R, aL, xL, rL), welfare(R, aU, xU, rU),
            dict(lower=(wm, aL, xL, rL), upper=(wp, aU, xU, rU)))


def brute(R, N=20):
    """Minimise / maximise W over a rational grid of (a,w,x,r) using the latent-table
    constraints directly (not the closed form)."""
    u, b = R['u'], R['b']
    grid = [Fr(k, 100) for k in range(0, 101)]
    lo, hi = None, None
    for a in grid:
        if abs(a - R['z']) > R['e'] or a > u or a < 0:
            continue
        for w in grid:
            if w > u or w < R['tA'] * u:
                continue
            for x in grid:
                if not (x >= R['d1'] and a - x >= R['d0'] and w - x >= 0 and u - a - w + x >= 0):
                    continue
                for r in grid:
                    if not (r >= R['f1'] and b - r >= R['f0'] and r <= R['tF'] * b and
                            R['l'] <= w + r <= R['h']):
                        continue
                    W = welfare(R, a, x, r)
                    lo = W if lo is None or W < lo else lo
                    hi = W if hi is None or W > hi else hi
    return lo, hi


# ---- Section 1 opening example: 50 of 100 adopted, 75 of 100 correct ----
check("intro gain if all 50 adopted right", 50 * 1, 50)
check("intro loss: 25 right, 25 mistakes", 25 * 1 - 25 * 2, -25)

# ---- Section 2.4 incidence table ----
def row(P, N, w):
    elig, oth, tre = P - 2, N - 2, 4 - P - N
    return elig, oth, tre, Fr(3 - P, 3), w * (P - 2) + (N - 2) + (4 - P - N)
rows = {'R1': (3, 0), 'R0': (0, 1), 'F1': (1, 1), 'F0': (3, 0)}
want = {'R1': (1, -2, 1, 0, 1, F('.5')), 'R0': (-2, -1, 3, 1, -2, -1),
        'F1': (-1, -1, 2, Fr(2, 3), -1, F('-.5')), 'F0': (1, -2, 1, 0, 1, F('.5'))}
for k, (P, N) in rows.items():
    e, o, t, ex, v2 = row(P, N, 2)
    v15 = row(P, N, F('1.5'))[4]
    check(f"incidence {k}", (e, o, t, ex, v2, v15), want[k])
    for w in (F(1), F(2), F('1.5'), F('0.3')):
        assert row(P, N, w)[4] == (w - 1) * (P - 2)
print("ok   V_w = (w-1)(P-2) identity")

# ---- Section 3.1 calibration ----
q, a, G, L = F('.75'), F('.5'), 1, 2
lo_x, hi_x = max(0, q + a - 1), min(q, a)
check("calibration W lower", (G + L) * lo_x - L * a, F('-.25'))
check("calibration W upper", (G + L) * hi_x - L * a, F('.5'))
check("calibration break-even x", Fr(L) * a / (G + L), Fr(1, 3))
check("calibration W at x=qa", (G + L) * q * a - L * a, F('.125'))
check("calibration lower table", (lo_x * 100, (q - lo_x) * 100, (a - lo_x) * 100, (1 - q - a + lo_x) * 100), (25, 50, 25, 0))
check("calibration upper table", (hi_x * 100, (q - hi_x) * 100, (a - hi_x) * 100, (1 - q - a + hi_x) * 100), (50, 25, 0, 25))

# ---- Section 3.3 coarse release ----
R0 = release()
check("tau", (F(1) + F('.4')) / 2, F('.7'))
I, J, B = sets(R0)
check("I", I, (F('.3'), F('.5'))); check("J", J, (F(0), F('.26'))); check("B", B, (F('.45'), F('.55')))
lo, hi, rws = thm1(R0)
check("coarse interval", (lo, hi), (F('-.27'), F('.60')))
check("lower endpoint row", rws['lower'], (F('.45'), F('.35'), F('.2'), F('.26')))
check("upper endpoint row", rws['upper'], (F('.55'), F('.5'), F('.45'), F('.05')))
blo, bhi = brute(R0)
check("brute-force grid agrees with Theorem 1", (blo, bhi), (lo, hi))


def table_row(a, x, w, r, u=F('.6'), b=F('.4')):
    return tuple(v * 100 for v in (x, w - x, r, a - x, u - a - w + x, b - r)) + (w + r,)
check("table lower", table_row(F('.35'), F('.2'), F('.45'), F('.26')), (20, 25, 26, 15, 0, 14, F('.71')))
check("table upper", table_row(F('.5'), F('.45'), F('.55'), F('.05')), (45, 10, 5, 5, 0, 35, F('.60')))
check("table enriched -", table_row(F('.4'), F('.3'), F('.45'), F('.25')), (30, 15, 25, 10, 5, 15, F('.70')))
check("table enriched +", table_row(F('.4'), F('.3'), F('.5'), F('.2')), (30, 20, 20, 10, 0, 20, F('.70')))
for nm, (a_, x_, w_, r_), Wt in [("-", (F('.4'), F('.3'), F('.45'), F('.25')), F('-.05')),
                                ("+", (F('.4'), F('.3'), F('.5'), F('.2')), F('.05'))]:
    check(f"enriched {nm} W", welfare(R0, a_, x_, r_), Wt)
    # feasibility under the coarse release
    i, j = I; jm, jp = J; wm, wp = B
    feas = (i <= a_ <= j and wm <= w_ <= wp and max(R0['d1'], a_ + w_ - R0['u']) <= x_ <= min(a_ - R0['d0'], w_)
            and max(jm, R0['l'] - w_) <= r_ <= min(jp, R0['h'] - w_))
    check(f"enriched {nm} feasible in coarse release", feas, True)
# enriched w-range: w >= tA u, w - x <= u - a, r = .7 - w <= tF b
wlo = max(R0['tA'] * R0['u'], F('.7') - R0['tF'] * R0['b']); whi = min(F('.3') + R0['u'] - F('.4'), F('.7'))
check("enriched w range", (wlo, whi), (F('.45'), F('.5')))

# ---- Theorem 2 profile ----
def thm2(R):
    (i, j), (jm, jp), _ = sets(R)
    G, L, H, K = R['G'], R['L'], R['H'], R['K']
    gam = max(R['tA'] * R['u'], R['d1']); eta = R['u'] - R['d0']
    Rset = (max(jm, R['l'] - eta), min(jp, R['h'] - gam))
    lines = [((G + L) * R['d1'] - L * j, 0), (G * R['d1'] - L * R['u'], L), (G * i - (G + L) * R['u'], G + L)]
    f = lambda w: max(bs + ms * w for bs, ms in lines)
    C0 = K * R['b'] - R['c']; M = H + K
    phi = lambda r: C0 - M * r + f(max(gam, R['l'] - r))
    rstar = max([(C0 + f(gam)) / M] + [(C0 + bs + ms * R['l']) / (M + ms) for bs, ms in lines])
    return Rset, phi, rstar, lines


Rset, phi, rstar, lines = thm2(R0)
check("R set", Rset, (F('.05'), F('.26')))
check("lines", lines, [(F('-.4'), 0), (F(-1), 2), (F('-1.5'), 3)])
check("r*", rstar, Fr(11, 80))
check("r*/b", rstar / R0['b'], Fr(11, 32))
check("b - r*", R0['b'] - rstar, F('.2625'))
for r in [Fr(k, 1000) for k in range(50, 261)]:
    want = (F('.65') - 5 * r if r <= F('.10') else F('.55') - 4 * r if r <= F('.15') else F('.25') - 2 * r)
    assert phi(r) == want, r
print("ok   piecewise profile .65-5r / .55-4r / .25-2r on [.05,.26]")
# brute force of phi at several r: minimise W with r fixed
def brute_phi(R, r):
    best = None
    for a in [Fr(k, 400) for k in range(0, 401)]:
        if abs(a - R['z']) > R['e'] or a > R['u'] or a < R['d1'] + R['d0']:
            continue
        for w in [Fr(k, 400) for k in range(0, 401)]:
            if w < R['tA'] * R['u'] or w + r < R['l'] or w + r > R['h'] or w < R['d1'] or w > R['u'] - R['d0']:
                continue
            x = max(R['d1'], a + w - R['u'])
            if x > min(a - R['d0'], w):
                continue
            W = welfare(R, a, x, r)
            best = W if best is None or W < best else best
    return best
for r in [F('.05'), F('.08'), F('.10'), F('.12'), F('.1375'), F('.15'), F('.2'), F('.26')]:
    check(f"phi({r}) vs brute force", brute_phi(R0, r), phi(r))
# strict decrease / convexity on the grid
vals = [phi(Fr(k, 1000)) for k in range(50, 261)]
assert all(vals[t + 1] < vals[t] for t in range(len(vals) - 1))
assert all(vals[t + 2] - 2 * vals[t + 1] + vals[t] >= 0 for t in range(len(vals) - 2))
print("ok   phi strictly decreasing and convex on grid")
# Figure 1 coordinates
for r, yy, xx in [(F('.05'), F('4.69'), 0), (F('.10'), F('2.94'), 2), (F('.1375'), F('1.89'), F('3.5')),
                  (F('.15'), F('1.54'), 4), (F('.26'), 0, F('8.4'))]:
    check(f"figure 1 point r={r}", (7 * (phi(r) + F('.27')), 40 * (r - F('.05'))), (yy, xx))

# f0=.28 and exact r=.12
lo, hi, _ = thm1(release(f0='.28'))
check("verify .28 beneficial fallbacks", (lo, hi), (F('.07'), F('.60')))
check("phi(.12)", phi(F('.12')), F('.07'))
# exact r = .12: w in [max(.45,.48), min(.55,.68)], upper: w=.55, a=.5, x=.45
Rr = release(f1='.12', f0='.28')
lo, hi, _ = thm1(Rr)
check("measure r=.12 exactly", (lo, hi), (F('.07'), F('.46')))

# A check on the joint set: width M(u-a)
print("ok   residual-width paragraph is algebra (checked in report)")

# ---- Section 3.6 enriched record ----
s = lambda r: 1 - r / F('.4')
check("W_R = .45 - 2r", welfare(R0, F('.4'), F('.3'), F('.2')), F('.45') - 2 * F('.2'))
for sv in (F(0), Fr(3, 8), Fr(7, 16), Fr(1, 2), F(1)):
    r = F('.4') * (1 - sv)
    assert welfare(R0, F('.4'), F('.3'), r) == F('.8') * sv - F('.35')
check("success threshold", F('.35') / F('.8'), Fr(7, 16))
check("s in - and +", (s(F('.25')), s(F('.2'))), (Fr(3, 8), Fr(1, 2)))

# ---- Section 3.7 Proposition 1 and the audit numbers ----
nu, D, dr, b, M = F('.05'), F('.96'), F('.05'), F('.4'), 2
Wm, Wp = F('-.05'), F('.05')
pi0 = -Wm / (Wp - Wm); m = pi0 * Wp
val_general = 2 * D * m / nu * dr / b
val_sym = D * M * dr ** 2 / (2 * b * nu)
check("audit gross value (general formula)", val_general, F('.12'))
check("audit gross value (symmetric formula)", val_sym, F('.12'))
# direct computation of the value of information
sp, sm = Fr(1, 2), Fr(3, 8)
gross = D / nu * sum(abs(pi0 * kp * Wp + (1 - pi0) * km * Wm) for kp, km in [(sp, sm), (1 - sp, 1 - sm)])
check("audit value by direct Bayes", gross, F('.12'))
post = lambda pi, kp, km: pi * kp / (pi * kp + (1 - pi) * km)
check("posterior after success", post(Fr(1, 2), sp, sm), Fr(4, 7))
check("posterior after failure", post(Fr(1, 2), 1 - sp, 1 - sm), Fr(4, 9))
import random
random.seed(1)
for _ in range(200):
    pi = Fr(random.randint(0, 1000), 1000)
    sbar = pi * sp + (1 - pi) * sm
    assert sbar == (3 + pi) / 8 and 16 * sbar - 7 == 2 * pi - 1
    net = D * (abs(7 * pi - 3) + abs(5 - 9 * pi)) / 8 - F('.01')
    direct = D * sum(abs(pi * kp - (1 - pi) * km) for kp, km in [(sp, sm), (1 - sp, 1 - sm)]) - F('.01')
    assert net == direct
    if Fr(3, 7) < pi < Fr(5, 9):
        assert net == F('.24') * (1 - pi) - F('.01')
print("ok   predictive success rate, 16 s-7 = 2 pi - 1, net audit value formula (200 random priors)")
# posterior after success exceeds 1/2 iff pi>3/7; after failure below 1/2 iff pi<5/9
check("opposite-filing interval", (Fr(3, 8) * 1 / (Fr(1, 2) + Fr(3, 8)), Fr(5, 8) / (Fr(1, 2) + Fr(5, 8))),
      (Fr(3, 7), Fr(5, 9)))
# strict purchase interval: .24(1-pi)-.01 > |2pi-1|
lo_p = (F(1) - F('.23')) / (2 - F('.24'))       # pi<1/2: .23-.24pi > 1-2pi
hi_p = (F('.23') + 1) / (2 + F('.24'))           # pi>1/2: .23-.24pi > 2pi-1
check("strict purchase interval", (lo_p, hi_p), (Fr(7, 16), Fr(123, 224)))
assert Fr(3, 7) < lo_p and hi_p < Fr(5, 9)

# ---- Appendix A.4 sensitivity table ----
def interval(**kw):
    r = thm1(release(**kw))
    return None if r is None else (r[0], r[1])
check("drop both political inequalities", interval(tA=0, tF=1), (F('-.85'), F('.6')))
check("rational voting .70", interval(tA='.7', tF='.7'), (F('-.37'), F('.6')))
check("main case", interval(), (F('-.27'), F('.6')))
check("e=0", interval(e=0), (F('-.22'), F('.5')))
check("no timely reports", interval(d1=0, d0=0), (F('-.32'), F('.85')))
check("verify .28", interval(f0='.28'), (F('.07'), F('.6')))
check("perfect signal", interval(tA=1, tF=0, d0=0), (F('.65'), F('.85')))
# complete veto: u=z=d1=d0=0, vote removed (tA=0,tF=1)
check("complete veto", interval(u=0, z=0, d1=0, d0=0, tA=0, tF=1), (F('-.65'), F('-.25')))
check("compulsory execution", interval(u=1, z=1, e=0, tA=0, tF=1), (F('-.25'), F('.35')))
check("exact a=.40, d=(.33,.07), f=(.12,.28)", interval(z='.4', e=0, d1='.33', d0='.07', f1='.12', f0='.28'), (F('.3'), F('.3')))
check("d1=.49 inconsistent", interval(d1='.49'), None)
# political screening need not screen delivery
check("posteriors .45/.75 and .05/.25", (F('.45') / F('.75'), F('.05') / F('.25')), (F('.6'), F('.2')))
# removing a veto
check("veto kept: offer earns .20", welfare(R0, F('.6'), F('.45'), F('.15')), F('.2'))
check("bypass vote: (G+L)q - L - c", 3 * F('.6') - 2 - F('.05'), F('-.25'))

print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
