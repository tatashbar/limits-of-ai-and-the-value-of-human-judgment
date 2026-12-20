"""Paper VIII, Appendix A.1: Theorem 13 sample-size table and the two tail probabilities.

Size alpha=.05 at the least favourable null flag rate v0=p*-eps, power .80 at
v1=p1+eps, with p*=11/32 and p1=.30.  For each error cap the program scans every n in
double precision (scipy) to locate the least n, then recomputes t, lambda and the power
at n-1 and n with exact integer binomial numerators.
Run: python3 -I -B sampling.py
"""
from fractions import Fraction as Fr
from math import comb
from scipy.stats import binom

fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


def pmf_exact(n, v):
    p, q = v.numerator, v.denominator
    den = q ** n
    return [Fr(comb(n, k) * p ** k * (q - p) ** (n - k), den) for k in range(n + 1)]


def test_exact(n, v0, alpha):
    pm = pmf_exact(n, v0)
    cdf = Fr(0)
    for t in range(n + 1):
        if cdf + pm[t] >= alpha:      # smallest t with P(N<=t) >= alpha
            lam = (alpha - cdf) / pm[t]
            return t, lam
        cdf += pm[t]
    raise ValueError


def power_exact(n, t, lam, v1):
    pm = pmf_exact(n, v1)
    return sum(pm[:t]) + lam * pm[t]


def power_float(n, v0, v1, alpha):
    t = int(binom.ppf(alpha, n, v0))
    while binom.cdf(t, n, v0) < alpha:
        t += 1
    while t > 0 and binom.cdf(t - 1, n, v0) >= alpha:
        t -= 1
    below = binom.cdf(t - 1, n, v0) if t > 0 else 0.0
    lam = (alpha - below) / binom.pmf(t, n, v0)
    return (binom.cdf(t - 1, n, v1) if t > 0 else 0.0) + lam * binom.pmf(t, n, v1)


pstar, p1 = Fr(11, 32), Fr(3, 10)
alpha, target = Fr(5, 100), Fr(8, 10)
check("separation vanishes at", (pstar - p1) / 2, Fr(7, 320))
table = {Fr(0): (707, 222, '.843965', '.799319', '.800090'),
         Fr(5, 1000): (1188, 376, '.190379', '.799927', '.800167'),
         Fr(10, 1000): (2397, 762, '.613226', '.799877', '.800003')}
for eps, (n_w, t_w, lam_w, pm1_w, pn_w) in table.items():
    v0, v1 = pstar - eps, p1 + eps
    nmin = None
    prev = 0.0
    mono = True
    for n in range(1, 3000):
        pw = power_float(n, float(v0), float(v1), 0.05)
        if pw < prev - 1e-9:
            mono = False
        prev = pw
        if pw >= 0.8 and nmin is None:
            nmin = n
            break
    check(f"eps={eps}: least n (float scan)", nmin, n_w)
    check(f"eps={eps}: power nondecreasing in n up to n (float)", mono, True)
    t, lam = test_exact(n_w, v0, alpha)
    pw_n = power_exact(n_w, t, lam, v1)
    t1, lam1 = test_exact(n_w - 1, v0, alpha)
    pw_n1 = power_exact(n_w - 1, t1, lam1, v1)
    check(f"eps={eps}: exact power(n) >= .8 > exact power(n-1)", (pw_n >= target, pw_n1 < target), (True, True))
    check(f"eps={eps}: t", t, t_w)
    check(f"eps={eps}: lambda rounded", f"{float(lam):.6f}".lstrip('0'), lam_w)
    check(f"eps={eps}: power at n-1 rounded", f"{float(pw_n1):.6f}".lstrip('0'), pm1_w)
    check(f"eps={eps}: power at n rounded", f"{float(pw_n):.6f}".lstrip('0'), pn_w)
    # size exactly alpha
    pm0 = pmf_exact(n_w, v0)
    assert sum(pm0[:t]) + lam * pm0[t] == alpha
eps = Fr(7, 320)
check("at eps=7/320 v1 >= v0", p1 + eps >= pstar - eps, True)
# tail probabilities at the least favourable null with error-free audits
t100 = sum(pmf_exact(100, pstar)[:31])
t400 = sum(pmf_exact(400, pstar)[:121])
check("P(N<=30 | n=100)", f"{float(t100):.6f}", "0.208405")
check("P(N<=120 | n=400)", f"{float(t400):.6f}", "0.035696")
print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
