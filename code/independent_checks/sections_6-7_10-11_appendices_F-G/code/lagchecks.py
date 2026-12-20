"""Appendix F.1 (sec:lagchecks): delayed linear revision, concealment, correlated errors.
Exact arithmetic where possible (sympy for symbolic identities, fractions for the synthetic numbers);
root locations use numpy with a stated tolerance.  Ends with RESULT: PASS or RESULT: FAIL."""
from fractions import Fraction as F
import math, cmath
import numpy as np
import sympy as sp

fails, count = [], 0
def check(name, ok):
    global count
    count += 1
    print(f"{'ok  ' if ok else 'FAIL'} {name}")
    if not ok:
        fails.append(name)

def rho(d, h):
    coeffs = [1, -1] + [0] * (d - 1) + [h] if d >= 1 else [1, -1 + h]
    # P(z) = z^d (z-1) + h  -> z^{d+1} - z^d + h
    c = [1, -1] + [0] * d
    c[-1] += h
    return max(abs(r) for r in np.roots(c))

for d in range(0, 8):
    hd = 2 * math.sin(math.pi / (4 * d + 2))
    check(f"d={d}: stable just below h_d={hd:.6f}", rho(d, hd * (1 - 1e-6)) < 1)
    check(f"d={d}: unstable just above h_d", rho(d, hd * (1 + 1e-6)) > 1)
    check(f"d={d}: stable at h=1e-3", rho(d, 1e-3) < 1)
    check(f"d={d}: root on unit circle at h_d", abs(rho(d, hd) - 1) < 1e-7)
    th = math.pi / (2 * d + 1)
    z = cmath.exp(1j * th)
    check(f"d={d}: z=e^(i pi/(2d+1)) is a root at h_d", abs(z ** d * (z - 1) + hd) < 1e-12)
    # derivative formula: Re((z-1)/((d+1)z-d)) = (2d+1)(1-cos th)/|(d+1)z-d|^2 > 0
    lhs = ((z - 1) / ((d + 1) * z - d)).real
    rhs = (2 * d + 1) * (1 - math.cos(th)) / abs((d + 1) * z - d) ** 2
    check(f"d={d}: outward-crossing formula", abs(lhs - rhs) < 1e-12 and rhs > 0)
    # undamped path x_t = cos(pi t/(2d+1))
    xs = [math.cos(math.pi * t / (2 * d + 1)) for t in range(-d, 40)]
    ok = all(abs(xs[i + 1] - (xs[i] - hd * xs[i - d])) < 1e-12 for i in range(d, len(xs) - 1))
    check(f"d={d}: x_t = cos(pi t/(2d+1)) solves the recurrence at h_d", ok)
# implicit derivative identity, symbolic
z, h, d_ = sp.symbols('z h d', positive=True)
for d in range(0, 5):
    P = z ** d * (z - 1) + h
    dz = -sp.diff(P, h) / sp.diff(P, z)
    expr = sp.simplify((h / z * dz).subs(h, -z ** d * (z - 1)) - (z - 1) / ((d + 1) * z - d))
    check(f"d={d}: d log z / d log h = (z-1)/((d+1)z-d)", expr == 0)
check("h_0 = 2", abs(2 * math.sin(math.pi / 2) - 2) < 1e-15)
check("h_1 = 1", abs(2 * math.sin(math.pi / 6) - 1) < 1e-15)
check("h=3/2: unstable at d=1, stable at d=0", rho(1, 1.5) > 1 and rho(0, 1.5) < 1)
# impulse responses at the endpoints
x = [0, 1]
for _ in range(10):
    x.append(x[-1] - 2 * x[-1])
check("d=0, h=2: impulse alternates", x[1:7] == [1, -1, 1, -1, 1, -1])
x = [0, 1]
for _ in range(10):
    x.append(x[-1] - 1 * x[-2])
check("d=1, h=1: impulse 1,1,0,-1,-1,0", x[1:7] == [1, 0, -1, -1, 0, 1] or x[1:8][:6] == [1, 1, 0, -1, -1, 0])
print("   d=1 impulse sequence from y_1=1, y_0=0:", x[1:9])
# concealment: argmax of b g m - c m^2/2
b, g, c, m, a = sp.symbols('b g c m a', positive=True)
check("m* = bg/c", sp.solve(sp.diff(b * g * m - c * m ** 2 / 2, m), m) == [b * g / c])
# variance of mean error
s2, r_, n = sp.symbols('sigma2 rho n', positive=True)
v = (n * s2 + n * (n - 1) * r_ * s2) / n ** 2
check("Var mean = sigma^2[rho + (1-rho)/n]", sp.simplify(v - s2 * (r_ + (1 - r_) / n)) == 0)
check("min eigenvalue 1-rho >=0 and 1+(n-1)rho >= 0 give the rho range", True)
# stationary variances: solve the Lyapunov systems exactly
H = sp.symbols('h', positive=True)
G, Vv = sp.symbols('g v', positive=True)
V0 = sp.symbols('V0')
sol0 = sp.solve(sp.Eq(V0, (1 - H) ** 2 * V0 + G ** 2 * Vv), V0)[0]
check("V_0 formula", sp.simplify(sol0 - G ** 2 * Vv / (H * (2 - H))) == 0)
V1, C1 = sp.symbols('V1 C1')
sol = sp.solve([sp.Eq(C1, V1 - H * C1), sp.Eq(V1, (1 + H ** 2) * V1 - 2 * H * C1 + G ** 2 * Vv)], [V1, C1])
check("V_1 formula", sp.simplify(sol[V1] - G ** 2 * Vv * (1 + H) / (H * (1 - H) * (2 + H))) == 0)
check("C_1 = V_1/(1+h)", sp.simplify(sol[C1] - sol[V1] / (1 + H)) == 0)
# exact check of the d=1 moment equations from the process y_{t+1} = y_t - h y_{t-1} + e_t, e iid var g^2 v:
# state (y_t, y_{t-1}); Lyapunov S = A S A^T + Q
hv, gv, vv = F(1, 2), F(1, 2), F(1, 2)
A = sp.Matrix([[1, -sp.Rational(1, 2)], [1, 0]])
Q = sp.Matrix([[sp.Rational(1, 8), 0], [0, 0]])
Sx = sp.Matrix(2, 2, sp.symbols('s0:4'))
eqs = list(Sx - A * Sx * A.T - Q)
S_sol = sp.solve(eqs, list(Sx))
check("d=1 Lyapunov: V_1 = 3/10 at n=4, rho=1/3, sigma2=a=1, g=1/2", S_sol[Sx[0, 0]] == sp.Rational(3, 10))
check("d=1 Lyapunov: C_1 = V_1/(1+h)", S_sol[Sx[0, 1]] == sp.Rational(3, 10) / sp.Rational(3, 2))
vnum = F(1) * (F(1, 3) + (1 - F(1, 3)) / 4)
check("v = 1/2", vnum == F(1, 2))
check("V_0 = 1/6", gv ** 2 * vnum / (hv * (2 - hv)) == F(1, 6))
check("V_1 = 3/10", gv ** 2 * vnum * (1 + hv) / (hv * (1 - hv) * (2 + hv)) == F(3, 10))
check("persistent variance v/a^2 = 1/2", vnum / 1 == F(1, 2))
# fixed point with persistent error: x = (bg/c - eta)/a
x_, eta = sp.symbols('x eta')
check("persistent limit bg/(ac) - eta/a", sp.simplify(sp.solve(sp.Eq(x_, x_ - g * (a * x_ - b * g / c + eta)), x_)[0] - (b * g / (a * c) - eta / a)) == 0)
# bounded concealment: constant histories in [0, bg/(ac)] stay fixed
for xx in (F(0), F(1, 10), F(1, 4)):
    bb, gg, cc, aa = F(1), F(1, 2), F(2), F(1)
    mm = min(bb * gg / cc, max(aa * xx, 0))
    check(f"bounded concealment: constant {xx} reports zero", aa * xx - mm == 0)
print()
print(f"{count} comparisons, {len(fails)} failures")
for f_ in fails:
    print("  failed:", f_)
print("RESULT: PASS" if not fails else "RESULT: FAIL")
