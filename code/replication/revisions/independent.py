"""Quarter-by-quarter independent reconstruction of renewal welfare.

This check uses actual site counts and the discounted state-occupancy system.
The checkrow calculation uses no policy solver or analytic renewal formula.
Only the final regression imports the analytic solver to compare answers.
One unit of capacity is active at time zero. The initial research and lost
capacity are applied later by the investigation calculation.
"""
from fractions import Fraction as Q
from itertools import product

BETA, LINK, HIT = Q(9, 10), Q(4, 5), Q(1, 2)
SWITCH, SHARE, EFFORT = Q(1, 10), Q(1, 100), Q(1, 10)
FIELDS = ('eligible', 'other', 'treasury', 'coverage', 'adoption', 'approval')


def _sites(j, b):
    # In each row the counts are (sites, approved, adopted, eligible, other).
    if j == 'R':
        harmed = (20, 25)[b]
        return [(30, 1, 1, 3, 0), (10, 1, 1, 0, 1), (20, 1, 0, 0, 0),
                (harmed, 0, 1, 1, 1), (40-harmed, 0, 1, 3, 0)]
    assert j == 'F'
    direct = (5, 15)[b]
    return [(direct, 1, 1, 3, 0), (100-direct, 0, 0, 0, 0)]


def _flow(j, b):
    f = {k: Q(0) for k in FIELDS}
    rows = _sites(j, b)
    assert sum(x[0] for x in rows) == 100
    for count, vote, adopted, p, n in rows:
        gains = (20*(p-2*adopted), 20*(n-2*adopted),
                 20*(4*adopted-p-n) - (1 if j == 'R' else 2),
                 Q(p, 3), adopted, vote)
        for k, x in zip(FIELDS, gains):
            f[k] += Q(count, 100)*x
    assert _weighted(f) == (1 if j == ('R', 'F')[b] else -1)
    return f


def _weighted(f):
    return 2*f['eligible'] + f['other'] + f['treasury']


def _solve(a):
    # Exact elimination on the augmented discounted-occupation equations.
    n = len(a)
    for col in range(n):
        pivot = next(i for i in range(col, n) if a[i][col])
        a[pivot], a[col] = a[col], a[pivot]
        a[col] = [v/a[col][col] for v in a[col]]
        for i in range(n):
            if i != col and a[i][col]:
                a[i] = [x-a[i][col]*y for x, y in zip(a[i], a[col])]
    return [row[-1] for row in a]


def checkrow(j, b, g, d, r, c):
    """Normalized discounted outcomes starting in an ordinary active block.

    j is R or F, b is 0 or 1, g is the gain, d the additional reporting lag,
    r the sampling rate and c the audit fee per attempt. Use rational inputs.
    """
    assert b in (0, 1) and j in ('R', 'F') and isinstance(d, int) and d >= 0
    g, r, c = map(Q, (g, r, c))
    assert 0 <= g <= 1 and 0 <= r <= 1 and c >= 0
    ordinary = _flow(j, b)
    certified = _flow(('R', 'F')[b], b)
    idle = {k: Q(0) for k in FIELDS}

    # A delegate with the next quarter's exposure compares two deviations.
    # The first quarter of the next block occurs d+1 quarters from now.
    keep = BETA**(d+1)*SHARE*ordinary['other']
    file = (1-g)*keep - 20*SHARE*EFFORT
    appeal = sum(Q(count, 100)*LINK for count, _, _, p, _ in _sites(j, b)
                 if p < 3 and file >= keep)
    active_start = ordinary.copy()
    active_start['other'] -= appeal*20*SHARE*EFFORT
    idle_start = idle.copy()
    idle_start['treasury'] -= r*c

    # Insert d additional quarters on every possible block transition.
    # The first draw fixes the next state. Interim cohorts cannot revise it.
    names = ['A', 'S', 'C']
    flow = [active_start, idle_start, certified]
    edges = [('C', 'C', Q(1), Q(0))]
    for src, dst, prob in [('A', 'A', 1-appeal*g), ('A', 'S', appeal*g),
                           ('S', 'S', 1-r*HIT), ('S', 'C', r*HIT)]:
        last = src
        for i in range(d):
            temp = (src, dst, i)
            names.append(temp)
            flow.append(ordinary if src == 'A' else idle)
            edges.append((last, temp, prob if i == 0 else Q(1), Q(0)))
            last = temp
        edges.append((last, dst, prob if d == 0 else Q(1),
                      SWITCH if src != dst else Q(0)))
    n = len(names)
    assert n == 3+4*d
    P = [[Q(0)]*n for _ in names]
    transition_fee = [Q(0)]*n
    for s, t, mass, fee in edges:
        i, h = names.index(s), names.index(t)
        P[i][h] += mass
        transition_fee[i] += BETA*mass*fee  # payable on arrival
    assert all(sum(row) == 1 and min(row) >= 0 for row in P)
    system = [[Q(i == k)-BETA*P[k][i] for k in range(n)]
              + [(1-BETA)*int(i == 0)] for i in range(n)]
    x = _solve(system)
    assert sum(x) == 1 and min(x) >= 0
    assert all(x[i] == (1-BETA)*int(i == 0) +
               BETA*sum(x[k]*P[k][i] for k in range(n)) for i in range(n))
    out = {f: sum(w*row[f] for w, row in zip(x, flow)) for f in FIELDS}
    out['treasury'] -= sum(w*k for w, k in zip(x, transition_fee))
    out['net'] = _weighted(out)
    assert 0 <= out['coverage'] <= out['adoption'] <= 1
    assert 0 <= out['approval'] <= 1
    return out


def main():
    count = 0
    for j, b, g, d, r in product(('R', 'F'), (0, 1), (Q(0), Q(1, 5), Q(3, 4), Q(1)),
                                (0, 1, 3), (Q(0), Q(1, 2), Q(1))):
        f = checkrow(j, b, g, d, r, Q(1, 5))
        if not g or (j == 'F' and not b):
            assert f['net'] == (1 if j == ('R', 'F')[b] else -1)
        if not r:
            assert f == checkrow(j, b, g, d, r, 0)
        count += 1
    for j, b, g in (('R', 0, Q(10, 117)), ('R', 1, Q(4, 45)), ('F', 1, Q(10, 27))):
        below = checkrow(j, b, g-Q(1, 10**6), 0, 0, 0)
        at = checkrow(j, b, g, 0, 0, 0)
        assert below['coverage'] > at['coverage']
    print('PASS independent quarterly state occupancy,', count, 'cases and three appeal ties')
    from renew import Charter, flow
    levels = tuple(map(Q, ('0', '1/5', '3/4', '1', '10/117', '4/45', '10/27')))
    grid = product(('R', 'F'), (0, 1), levels, (0, 1, 3),
                   (Q(0), Q(1, 2), Q(1)), (Q(0), Q(1, 5), Q(4)))
    rows = 0
    for j, b, g, d, r, c in grid:
        expected = checkrow(j, b, g, d, r, c)
        actual = flow(Charter(g=g, d=d, r=r, c=c), j, b)
        assert all(actual[k] == value for k, value in expected.items())
        rows += 1
    print('PASS comparison of all seven outcomes in', rows, 'renewal cases')


if __name__ == '__main__':
    main()
