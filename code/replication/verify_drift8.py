#!/usr/bin/env python3
"""Check drift.json independently of drift.py, its simplex and its policy search.

Run python3 -B verify_drift8.py next to continuous.py. An optional file argument
checks output from drift.py at arbitrary rational allowances instead of the grid.
"""
import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

from continuous import conditional_return, oracle, read

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

Z = tuple(product((0, 1), repeat=3))
codes = tuple(''.join(map(str, z)) for z in Z)
pilots = {'A': ('plain',), 'H': ('public',), 'AH': ('plain', 'public')}
modes = read('reward')['procedures']
grid = '0 1/20 1/10 1/5 3/10 2/5 11/24 47/100 85781/176112 1/2 1'.split()


def det(a, b, c):
    return (a[0]*(b[1]*c[2] - b[2]*c[1])
            - b[0]*(a[1]*c[2] - a[2]*c[1])
            + c[0]*(a[1]*b[2] - a[2]*b[1]))


def vertices(d):
    """Enumerate bases of (p,u,v) with 0 <= u,v <= 2d and p >= 0.

    The equations are normalization and E[Z_i - Z_T] + slack_i = d.
    Each nonbasic slack can be at either bound. At d=0 the two coincide.
    """
    assert 0 <= d <= 1
    cols = [(1, i-k, j-k) for i, j, k in Z] + [(0, 1, 0), (0, 0, 1)]
    out = set()
    for basis in combinations(range(10), 3):
        a, b, c = (cols[i] for i in basis)
        den = det(a, b, c)
        if not den:
            continue
        bounds = [(0,) if i in basis else (0, 2*d) for i in (8, 9)]
        for u, v in product(*bounds):
            rhs = (1, d-u, d-v)
            x = [Q(0)]*8 + [u, v]
            vals = det(rhs, b, c), det(a, rhs, c), det(a, b, rhs)
            for i, n in zip(basis, vals):
                x[i] = Q(n, den)
            if min(x) >= 0 and max(x[8:]) <= 2*d:
                p = tuple(x[:8])
                assert sum(p) == 1
                assert all(abs(sum(w*(z[i]-z[2]) for w, z in zip(p, Z))) <= d
                           for i in (0, 1))
                out.add(p)
    return out


def legal(tree, menu, steps=2, due=()):
    """Check rights, horizon and complete record maps, including delayed items."""
    if isinstance(tree, str):
        assert tree in ('R', 'F', 'O')
        return
    assert steps > 0 and isinstance(tree, dict) and len(tree) == 1
    (action, choices), = tree.items()
    if action in menu:
        assert not due
        rows = {lab: tuple(t[0] for t in tail)
                for lab, _, _, tail in modes[action]['kernel']}
        menu = ()
    elif action == 'W':
        assert due
        rows = {'wait': ()}
    else:
        assert action in ('D', 'L')
        rows = {action.lower()+sgn: () for sgn in '+-'}
    records = {lab+suffix: tail for lab, tail in rows.items()
               for suffix in (tuple(':'+l for l in due) or ('',))}
    assert isinstance(choices, dict) and choices.keys() == records.keys()
    for lab, node in choices.items():
        legal(node, menu, steps-1, records[lab])


@lru_cache(None)
def best(office, law):
    support = [(code, p) for code, p in zip(codes, law) if p]
    names, masses = zip(*support)
    return max(oracle(names, office, modes, masses).values())


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def masses(rows):
    weights = [Q(r['mass']) for r in rows]
    assert sum(weights) == 1 and min(weights) > 0
    return weights


def verify(office, cert, laws):
    assert cert['vertices'] == len(laws)
    plans = cert['lottery']
    x = masses(plans)
    returns = []
    for item in plans:
        legal(item['tree'], pilots[office])
        returns.append(tuple(conditional_return(item['tree'], z, modes) for z in Z))
    mixed = tuple(dot(x, values) for values in zip(*returns))
    gaps = {p: best(office, p)-dot(p, mixed) for p in laws}
    upper = max(gaps.values())

    adversary = cert['adversary']
    y = masses(adversary)
    support = []
    for item in adversary:
        law = item['law']
        assert set(law) <= set(codes) and min(map(Q, law.values())) > 0
        p = tuple(Q(law.get(code, 0)) for code in codes)
        assert p in laws and Q(item['informed']) == best(office, p)
        assert gaps[p] == upper  # Every adverse law is binding.
        support.append(p)
    pooled = tuple(dot(y, values) for values in zip(*support))
    optimum = best(office, pooled)
    assert all(dot(pooled, values) == optimum for values in returns)
    lower = dot(y, (best(office, p) for p in support)) - optimum
    assert lower == Q(cert['regret']) == upper, (office, lower, cert['regret'], upper)


def main():
    custom = len(sys.argv) > 1
    path = Path(sys.argv[1]) if custom else Path(__file__).with_name('drift.json')
    data = json.loads(path.read_text())
    assert data and (custom or set(data) == set(grid))
    total = 0
    for key in sorted(data, key=Q):
        laws = vertices(Q(key))
        assert set(data[key]) == set(pilots)
        for office in pilots:
            verify(office, data[key][office], laws)
            total += len(laws)
        print('PASS', key, len(laws), 'vertices, exact primal and dual equality for A, H, AH')
    print('PASS', len(data)*len(pilots), 'certificates,', total, 'vertex regrets')


if __name__ == '__main__':
    main()
