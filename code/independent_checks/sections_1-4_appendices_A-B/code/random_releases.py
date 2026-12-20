"""Paper VIII, Theorems 1 and 2 on random releases.

For random rational releases (payoffs, margins, flag, bounds, timely reports) the closed
forms of Theorem 1 (consistency, lower and upper welfare) and Theorem 2 (phi(r) and r*)
are compared with a linear program over the latent table (a,w,x,r) built directly from
the necessity constraints (scipy linprog, tolerance 1e-8).  Inconsistent draws are checked
for agreement on infeasibility.
Run: python3 -I -B random_releases.py
"""
import random
from fractions import Fraction as Fr
from scipy.optimize import linprog

random.seed(20261219)
fails = 0


def closed(R):
    u = R['u']; b = 1 - u
    i = max(R['z'] - R['e'], R['d1'] + R['d0']); j = min(u, R['z'] + R['e'])
    jm = R['f1']; jp = min(b - R['f0'], R['tF'] * b)
    wm = max(R['tA'] * u, R['d1'], R['l'] - jp); wp = min(u - R['d0'], R['h'] - jm)
    if not (i <= j and jm <= jp and wm <= wp):
        return None
    G, L, H, K = R['G'], R['L'], R['H'], R['K']
    C0 = K * b - R['c']; M = H + K
    Wf = lambda a, x, r: (G + L) * x - L * a + C0 - M * r
    clip = lambda v: min(j, max(i, v))
    aL = clip(u + R['d1'] - wm); xL = max(R['d1'], aL + wm - u); rL = min(jp, R['h'] - wm)
    aU = clip(R['d0'] + wp); xU = min(aU - R['d0'], wp); rU = max(jm, R['l'] - wp)
    gam = max(R['tA'] * u, R['d1']); eta = u - R['d0']
    Rset = (max(jm, R['l'] - eta), min(jp, R['h'] - gam))
    lines = [((G + L) * R['d1'] - L * j, 0), (G * R['d1'] - L * u, L), (G * i - (G + L) * u, G + L)]
    f = lambda w: max(bs + ms * w for bs, ms in lines)
    phi = lambda r: C0 - M * r + f(max(gam, R['l'] - r))
    rstar = max([(C0 + f(gam)) / M] + [(C0 + bs + ms * R['l']) / (M + ms) for bs, ms in lines])
    return Wf(aL, xL, rL), Wf(aU, xU, rU), Rset, phi, rstar


def lp(R, sense, rfix=None):
    u = float(R['u']); b = 1 - u
    G, L, H, K = (float(R[k]) for k in 'GLHK')
    c = [-L, G + L, 0, -(H + K)]          # variables a, x, w, r
    if sense == 'max':
        c = [-v for v in c]
    A, B = [], []
    def le(row, rhs): A.append(row); B.append(rhs)
    z, e, d1, d0, f1, f0 = (float(R[k]) for k in ('z', 'e', 'd1', 'd0', 'f1', 'f0'))
    tA, tF, l, h = (float(R[k]) for k in ('tA', 'tF', 'l', 'h'))
    le([1, 0, 0, 0], z + e); le([-1, 0, 0, 0], -(z - e)); le([1, 0, 0, 0], u)
    le([0, -1, 0, 0], -d1); le([-1, 1, 0, 0], -d0); le([0, 1, -1, 0], 0); le([1, -1, 1, 0], u)
    le([0, 0, 0, -1], -f1); le([0, 0, 0, 1], b - f0)
    le([0, 0, -1, 0], -tA * u); le([0, 0, 0, 1], tF * b)
    le([0, 0, -1, -1], -l); le([0, 0, 1, 1], h)
    bounds = [(0, 1), (0, 1), (0, 1), (0, 1) if rfix is None else (rfix, rfix)]
    res = linprog(c, A_ub=A, b_ub=B, bounds=bounds, method='highs')
    if res.status != 0:
        return None
    C0 = float(R['K']) * b - float(R['c'])
    val = res.fun if sense == 'min' else -res.fun
    return val + C0


def q(lo, hi, den=40):
    return Fr(random.randint(int(lo * den), int(hi * den)), den)


n_cons = n_incons = 0
for trial in range(1500):
    u = q(0.1, 0.9)
    R = dict(G=q(0.2, 2), H=q(0.2, 2), K=q(0.2, 2), L=q(0.2, 3), c=q(0, 0.2),
             u=u, z=q(0, 1) * u, e=q(0, 0.2), d1=q(0, 0.3) * u, d0=q(0, 0.2) * u,
             f1=q(0, 0.2) * (1 - u), f0=q(0, 0.4) * (1 - u))
    tau = q(0.3, 0.8)
    R['tA'] = tau + q(0, 1) * (1 - tau); R['tF'] = tau * q(0, 1)
    l = q(0, 0.9); R['l'] = l; R['h'] = l + q(0, 1) * (1 - l)
    C = closed(R)
    lo = lp(R, 'min'); hi = lp(R, 'max')
    if C is None:
        n_incons += 1
        if lo is not None:
            fails += 1; print("FAIL closed form says inconsistent, LP feasible", R)
        continue
    n_cons += 1
    if lo is None or abs(float(C[0]) - lo) > 1e-8 or abs(float(C[1]) - hi) > 1e-8:
        fails += 1; print("FAIL interval", R, C[:2], lo, hi); continue
    Rset, phi, rstar = C[2], C[3], C[4]
    for _ in range(3):
        r = Rset[0] + (Rset[1] - Rset[0]) * Fr(random.randint(0, 100), 100)
        m = lp(R, 'min', float(r))
        if m is None or abs(float(phi(r)) - m) > 1e-8:
            fails += 1; print("FAIL phi", R, r, phi(r), m)
    # r* is the largest root of phi: phi(r*)=0 when r* lies in R
    if Rset[0] <= rstar <= Rset[1] and phi(rstar) != 0:
        fails += 1; print("FAIL r*", R, rstar, phi(rstar))
print(f"consistent releases: {n_cons}, inconsistent releases: {n_incons}, failures: {fails}")
print("RESULT:", "PASS" if fails == 0 and n_cons > 200 else "FAIL")
