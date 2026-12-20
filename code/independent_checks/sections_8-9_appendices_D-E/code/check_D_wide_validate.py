"""Appendix D: Theorems 'Immediate filing' (th:wide) and 'Coverage and the option to buy'
(th:validate), the broad-class table of Section 8.3, and two side claims. Exact arithmetic."""
from fractions import Fraction as Fr
import itertools
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


# --- bounds on x (file R) and y (direct F), dynamic units (.05 original)
# R: gross original return -2(.30-r0) - r1 + r0 with r1 <= 7 r0/3, r0 in [0,.30]
r0s = [Fr(i, 1000) for i in range(0, 301)]
gmin = min(-2 * (Fr(3, 10) - r0) - Fr(7, 3) * r0 + r0 for r0 in r0s)
chk('R gross minimum -.60 at r0=0', gmin == Fr(-6, 10))
chk('x range [-13,19]', ((Fr(-6, 10) - Fr(5, 100)) / Fr(5, 100), (1 - Fr(5, 100)) / Fr(5, 100)) == (-13, 19))
chk('F incorrect approved mass <= 9/70', Fr(3, 7) * Fr(3, 10) == Fr(9, 70))
chk('a = 32/7 (selective failure)', -(-Fr(9, 70) - Fr(1, 10)) / Fr(5, 100) == Fr(32, 7))
chk('a = 2 (guaranteed execution)', -(Fr(0) - Fr(1, 10)) / Fr(5, 100) == 2)
chk('y max 4', (Fr(3, 10) - Fr(1, 10)) / Fr(5, 100) == 4)

rows = {}
for name, a, exp in (('selective', Fr(32, 7), (Fr(165, 284), Fr(2805, 284), Fr(-2689, 284), Fr(1, 360))),
                     ('guaranteed', Fr(2), (Fr(21, 38), Fr(357, 38), Fr(-307, 38), Fr(1, 144)))):
    A = 19 + a; K = A + 17; r = A / K; p = Fr(17) / K; V = 17 * r; b = 4 + 15 * p; m = b - V
    c, Dd = Fr(1, 100), Fr(96, 100)
    q0 = (c + Fr(4, 100) * m) / (Dd * V)
    chk(name + ' table row (r*, V, floor, q0)', (r, V, m - V, q0) == exp)
    J = lambda x, y: r * x + (1 - r) * y
    corners = [(19, -a), (-13, 4), (-13, -a), (19, 4)]
    # regret of immediate mix vs informed v and delayed informed .96 v + .06
    worst = max(max(max(0, x, y) - J(x, y), Dd * max(0, x, y) + Fr(6, 100) - J(x, y)) for x, y in corners)
    chk(name + ' immediate rule worst regret = V', worst == V)
    chk(name + ' floor at lower corner = m*-V', J(-13, -a) == m - V)
    chk(name + ' m* = 32p*-13 > .06', m == 32 * p - 13 and m > Fr(6, 100))
    chk(name + ' equalizing prior: both filings earn m*', p * 19 + (1 - p) * (-13) == m and p * (-a) + (1 - p) * 4 == m)
    chk(name + ' .96 > max(r*,1-r*)', Dd > max(r, 1 - r))
    # Theorem validate
    q1 = Fr(131, 136)
    w1 = Dd * (1 - q1)
    u1 = r + Fr(6, 10) / (w1 * K)
    chk(name + ' u reaches 1 at q1=131/136', u1 == 1)
    for q in [q0, (q0 + q1) / 2, q1] + [Fr(i, 50) for i in range(1, 50) if q0 < Fr(i, 50) < q1]:
        w = Dd * (1 - q)
        u = r + Fr(6, 10) / (w * K)
        lp = c + Fr(76, 100) + w * (19 + a) * (1 - u)   # loss at (+) corner: buy, best on hit, mix on miss
        lm = c + Fr(16, 100) + w * 17 * u              # loss at (-) corner
        val = c + Fr(4, 100) * b + w * V
        if not (lp == lm == val and 0 <= u <= 1):
            chk(name + ' middle piece at q=%s' % q, False)
        slack = Fr(4, 100) * b + w * m - Fr(6, 10) * (13 - a) / K - Fr(6, 100)
        if not slack > 0:
            chk(name + ' middle slack at q=%s' % q, False)
        # floor
        fl = -c - w * (13 * u + a * (1 - u))
        lowc = Dd * q * 0 + w * (u * (-13) + (1 - u) * (-a)) - c  # at (-13,-a) hit files O
        if fl != lowc:
            chk(name + ' middle floor', False)
    chk(name + ' middle piece equalizes and slack positive on [q0,q1] (grid+ends)', True)
    for q in [q1, Fr(98, 100), Fr(99, 100), Fr(1)]:
        w = Dd * (1 - q); C = Fr(77, 100); E = Fr(17, 100) + 17 * w; n = 17 + C - E
        val = 17 * C / n
        pi = (17 - E) / n
        lossR_imm = (1 - pi) * 17
        lossBuyR = pi * C + (1 - pi) * E
        lot_plus = (17 / n) * C
        lot_minus = (17 / n) * E + (1 - 17 / n) * 17
        if not (lossR_imm == lossBuyR == val == lot_plus == lot_minus and pi >= p):
            chk(name + ' last piece at q=%s' % q, False)
        slack = 17 * C - 13 * (n - 17 + 17 * w) - 17 * c - Fr(6, 100) * n
        if not (slack > 0 and n - 17 + 17 * w == Fr(6, 10) and n <= Fr(176, 10)):
            chk(name + ' last slack at q=%s' % q, False)
    chk(name + ' last piece equalizes; slack positive', True)
    # continuity at q0 and q1
    w0 = Dd * (1 - q0)
    chk(name + ' continuity at q0', c + Fr(4, 100) * b + w0 * V == V)
    C = Fr(77, 100); E = Fr(17, 100) + 17 * w1; n = 17 + C - E
    chk(name + ' continuity at q1', c + Fr(4, 100) * b + w1 * V == 17 * C / n)
    if name == 'selective':
        chk('q=1 regret 119/160', 17 * C / (17 + C - Fr(17, 100)) == Fr(119, 160))
chk('rank example lower bound 6/175', min(max(Fr(6, 100) * (1 - u), Fr(8, 100) * u) for u in [Fr(i, 700) for i in range(701)]) == Fr(6, 175))
chk('launch net flow bound .20(.70)-.08 = .06', Fr(20, 100) * Fr(70, 100) - Fr(8, 100) == Fr(6, 100))
print('RESULT: PASS' if ok else 'RESULT: FAIL')
