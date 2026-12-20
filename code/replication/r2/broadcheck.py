"""Exact no-transport and optional local-validation certificates, dynamic units.

Run with python3 -B broadcheck.py. No external packages or data files.
The endpoint tests certify whole intervals by the affine argument in check_piece.
"""
from fractions import Fraction as Q
from itertools import combinations, product

D, PRICE, BONUS = Q(".96"), Q(".01"), Q(".06")
LAG = 1 - D
CAP = 1 - 15 * LAG / (17 * D)
C = PRICE + 19 * LAG


def docket_bounds(registry, guaranteed=False, one_sided=False):
    """Enumerate all vertices of the two-dimensional obedience polygon.

    g and b are unconditional correct and incorrect approval masses.
    Each constraint is i*g + j*b <= h. The final two enforce Bayes obedience
    on approval and refusal, respectively, including designated voting ties.
    Delivery masses lie in [0,g] and [0,b] unless guaranteed. For each
    objective sign the corresponding endpoint is affine in (g,b).
    """
    good = Q(".70") if registry else Q(".30")
    bad = 1 - good
    rows = [(-1, 0, Q(0)), (0, -1, Q(0)), (1, 0, good),
            (0, 1, Q(0) if one_sided else bad), (-3, 7, Q(0)),
            (-3, 7, 7 * bad - 3 * good)]
    values = set()
    for (i, j, h), (k, l, m) in combinations(rows, 2):
        det = i*l - j*k
        if not det:
            continue
        g, b = (l*h - j*m)/det, (i*m - k*h)/det
        if any(s*g + t*b > u for s, t, u in rows):
            continue
        fallback = (bad-b) - (good-g) if registry else Q(0)
        deliveries = [(g, b)] if guaranteed else product((0, g), (0, b))
        for correct, incorrect in deliveries:
            gross = fallback + correct - (2 if registry else 1)*incorrect
            values.add(20*gross - (1 if registry else 2))
    return min(values), max(values)


def primitives():
    assert docket_bounds(True) == (-13, 19)
    assert docket_bounds(False) == (-Q(32, 7), 4)
    for guaranteed, one_sided in ((True, False), (False, True), (True, True)):
        assert docket_bounds(False, guaranteed, one_sided) == (-2, 4)
    for h, s in [(Q(".20"), Q(1, 2)), (Q(".225"), Q(7, 16)), (Q(".25"), Q(3, 8))]:
        assert 1 - h/Q(".40") == s
        assert Q(".45") - 2*h == Q(".80")*s - Q(".35")
    # The sharpness pair can keep pilot delivery .75 and flag accuracy .8.
    prior, acc, delivery = Q(".70"), Q(".80"), Q(".75")
    g, b = prior*acc, (1-prior)*(1-acc)
    assert Q(".45") <= prior < Q(".75")   # plain amends
    assert g/(g+b) > Q(".75") and (prior-g)/(1-g-b) < Q(".45")
    assert Q(".20") * delivery * (g - 2*b) == Q(".066") < Q(".08")
    assert Q(".20") * prior - Q(".08") == BONUS
    # Terminal certification alone does not identify positive pilot flow.
    launch = BONUS/(BONUS+Q(".08"))
    assert BONUS*(1-launch) == Q(".08")*launch == Q(6, 175)
    assert CAP == Q(131, 136) and C == Q(".77")


def check_piece(a, branch, q):
    """Check an endpoint on one closed piece, allowing both policies at a tie.

    n is a positive common denominator. Buy probability is w/n. The policy's
    expected payoff times n is H*v + X*x + Y*y - w*PRICE. Here v=max(0,x,y).
    n,w,H,X,Y and the scaled target G are all affine in q on their piece.
    So are all coefficient constraints and upper-bound residuals below.

    For the lower bound, write f/n for the probability of (+). The scaled
    immediate regrets are affine. On every piece R minimizes immediate loss.
    Relative to certificate-then-R on null, changing that fallback to F or O
    multiplies the corresponding immediate loss difference by t >= 0.
    Only certificate-then-R needs a further lower test. Its scaled loss
    f*C+(n-f)*E is affine since n-f is constant on each piece.
    Thus testing both endpoints proves all inequalities on the full interval.
    """
    A, T = 19+a, 36+a
    p, r = 17/T, A/T
    V, m, b = 17*r, 32*p-13, 4+15*p
    t = D*(1-q)
    E = PRICE + 4*LAG + 17*t
    if branch == "immediate":
        n, w, f = Q(1), Q(0), p
        H, X, Y, G = Q(0), r, 1-r, V
        worst = m-V
    elif branch == "purchase":
        n, w, f = Q(1), Q(1), p
        H, X, Y = D*q, t*r + 15*LAG/T, t*(1-r) - 15*LAG/T
        G = PRICE + LAG*b + t*V
        assert t > 0 and r <= X/t <= 1
        worst = -PRICE - t*(13*(X/t) + a*(1-X/t))
    elif branch == "lottery":
        n, w, f = 17+C-E, Q(17), 17-E
        H, X, Y, G = w*D*q, n-w+w*t, Q(0), 17*C
        assert n-f == C and f >= n*p
        worst = (-13*(n-w) - w*(PRICE+13*t))/n
    else:
        raise ValueError(branch)
    assert 0 <= w <= n and 0 < f < n and 0 <= H <= n*D
    assert min(X, Y) >= 0 and X+Y+H == n-w*LAG
    assert 0 <= G <= n*V and 0 <= t <= D

    # Since H<=nD, the scaled regret envelope is convex in (x,y). Its
    # maximum on the rectangle occurs at a corner. The policy payoff is
    # coordinatewise increasing, attaining its minimum at the lower corner.
    for x, y in product((-13, 19), (-a, 4)):
        v = max(0, x, y)
        J = H*v + X*x + Y*y - w*PRICE
        assert n*v-J <= G and n*(D*v+BONUS)-J <= G
        if (x, y) in ((19, -a), (-13, 4)):
            assert n*v-J == G
        if (x, y) == (-13, -a):
            assert J == n*worst and J < 0

    # Physical law fixed prior to any office/plan lottery. Ordinary tests
    # have common observable kernels with no positive net flow on this pair.
    immediate = (17*(n-f), A*f, 19*f+4*(n-f))   # R,F,O
    buy_R = f*C + (n-f)*E
    assert immediate[0] == min(immediate)
    assert min(immediate[0], buy_R) == G
    for cost in immediate:
        assert buy_R + t*(cost-immediate[0]) >= G
    # Compulsory purchase compared with the original, unconstrained oracle.
    if branch != "lottery":
        assert buy_R == n*(PRICE+LAG*b+t*V)
    else:
        assert E <= C and C >= G/n  # (+) alone forces loss C if purchase is required
    return G/n, worst


def check_variant(a, expected):
    T = 36+a
    p, r = 17/T, (19+a)/T
    V, m, b = 17*r, 32*p-13, 4+15*p
    q0 = (PRICE + LAG*m)/(D*V)
    assert (r, p, V, m, m-V, q0) == expected
    assert m == 4-(4+a)*p == b-V and m > BONUS
    assert 0 < q0 < CAP < 1
    assert PRICE + LAG*b + D*(1-q0)*V == V
    assert PRICE + LAG*b + D*(1-CAP)*V == C
    pieces = (("immediate", Q(0), q0), ("purchase", q0, CAP),
              ("lottery", CAP, Q(1)))
    previous = V
    print(f"a={a}  r={r}  prior(+)={p}  V={V}  m={m}  q0={q0}")
    for branch, lo, hi in pieces:
        value_lo, worst_lo = check_piece(a, branch, lo)
        value_hi, worst_hi = check_piece(a, branch, hi)
        assert value_lo == previous and value_hi <= value_lo
        assert (value_hi == value_lo) == (branch == "immediate")
        previous = value_hi
        print(f"  {branch:10} [{lo}, {hi}]  regret {value_lo} to {value_hi}"
              f"  gain {V-value_lo} to {V-value_hi}  welfare floor {worst_lo} to {worst_hi}")
    assert previous == Q(119, 160) and worst_hi == -Q(797, 1760)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    primitives()
    check_variant(Q(32, 7), (Q(165, 284), Q(119, 284), Q(2805, 284),
                             Q(29, 71), -Q(2689, 284), Q(1, 360)))
    check_variant(Q(2), (Q(21, 38), Q(17, 38), Q(357, 38),
                          Q(25, 19), -Q(307, 38), Q(1, 144)))
    print("PASS exact terminal bounds, upper envelopes, adverse priors and validation pieces")
