#!/usr/bin/env python3
"""Check the conditionally independent binary refinement from the actual vote events."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O so arithmetic checks are enabled.")

START, JUMP = F(3, 4), F(7, 8)
RESIDUAL = (F(".05"), F(".15"))
BIT = (F(14, 19), F(2, 19))
D = F(19, 20)


def private_rows(m):
    if m == 1:
        return [(F(".90"), F(".80")), RESIDUAL]
    eps = F(1, 10000*m)
    # T and B are tail ratios and mistaken masses, including the residual.
    T = [None, F(1)] + [F(".97")-(i-2)*eps for i in range(2, m+1)]
    B, rows = D, []
    for i in range(1, m):
        ratio = F("1.133") if i == 1 else 7*(T[i]+T[i+1])/12
        remaining = B*(ratio-T[i])/(ratio-T[i+1])
        rows.append((ratio*(B-remaining), B-remaining))
        B = remaining
    assert F(".774") < B < F(".776")
    rows.append((B*T[m]-RESIDUAL[0], B-RESIDUAL[1]))
    assert F("1.122") < rows[-1][0]/rows[-1][1] < F("1.124")
    return rows + [RESIDUAL]


def threshold(pair):
    a, b = pair
    return 7*b/(3*a+7*b)


def verify(m):
    rows = private_rows(m)
    assert all(a > 0 and b > 0 for a, b in rows)
    assert tuple(map(sum, zip(*rows))) == (D, D)
    ratios = [a/b for a, b in rows]
    assert all(F(7, 9) < v < F(17, 15) for v in ratios[:-1])
    assert all(x > y for x, y in zip(ratios, ratios[1:]))
    tails = [sum(a for a, b in rows[i:])/sum(b for a, b in rows[i:]) for i in range(m+1)]
    assert all(tails[i] > 6*ratios[i]/7 > tails[i+1] for i in range(m))
    # Apply exactly the same two conditional bit probabilities to every label.
    yes = [(a*BIT[0], b*BIT[1]) for a, b in rows]
    no = [(a*(1-BIT[0]), b*(1-BIT[1])) for a, b in rows]
    direct, reviewed = [list(map(threshold, cells)) for cells in (rows, yes+no)]
    assert all(t < START for t in direct[:-1]+reviewed[:m+1])
    assert direct[-1] == JUMP
    entries = reviewed[m+1:]
    assert JUMP < entries[0] and entries == sorted(set(entries))
    # Recompute effective delivery probabilities with approval at equality.
    def rates(cells, times, q):
        approved = [p for p, t in zip(cells, times) if t <= q]
        return tuple(map(sum, zip(*approved)))

    def interval(q):
        d = rates(rows, direct, q)
        r = rates(yes+no, reviewed, q)
        def gain(x):
            def welfare(pair):
                w = x*pair[0]-2*(1-x)*pair[1]
                assert w >= 0
                return w
            return welfare(r)-welfare(d)
        return gain

    assert rates(rows, direct, START) == (F(".9"), F(".8"))
    assert rates(yes+no, reviewed, START) == (F(".7"), F(".1"))
    assert interval(START)(START) == F(".2")
    assert interval(START)(JUMP) == 0 and interval(JUMP)(JUMP) == -F(1, 160)
    # An affine piece is determined by its included endpoint and its left limit
    # at the next event. Ignore ties when counting strict sign reversals.
    grid = [START, JUMP] + entries + [F(1)]
    signs, roots = [], []
    for x, y in zip(grid, grid[1:]):
        gain = interval(x)
        left, right = gain(x), gain(y)
        signs.extend(z > 0 for z in (left, right) if z)
        if left*right < 0:
            root = x-left*(y-x)/(right-left)
            assert x < root < y and gain(root) == 0
            roots.append(root)
    assert roots == [2/(2+F(5, 17)*t) for t in tails[1:]]
    assert signs[0] and sum(x != y for x, y in zip(signs, signs[1:])) == 2*m+1
    assert interval(entries[-1])(entries[-1]) == interval(F(1))(F(1)) == 0


if __name__ == "__main__":
    for m in range(1, 33):
        verify(m)
    print("PASS  independent binary review, m=1..32, 2m+1 strict reversals")
