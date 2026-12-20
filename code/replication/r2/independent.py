"""Independent exact checks for the two evidence dates.

Only the exported pilot records and (for the pair test) the original policies
are inputs.  All welfare values use dynamic units and exclude office fees.
Run with python3 -B replication/r2/independent.py.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / 'm3' / 'results'
Z = tuple(format(i, '03b') for i in range(8))
PILOTS = {'A': ('plain',), 'H': ('public',), 'AH': ('plain', 'public')}
SIGN = {'O': 0, 'R': 1, 'F': -1}
DECAY = Q(24, 25)
ONE = Q(1)
ZERO = Q(0)


@lru_cache(None)
def _pilot(mode, bit):
    """Project the raw records onto a single P bit, including delayed items."""
    data = json.loads((RESULTS / 'reward.json').read_text())['procedures'][mode]
    rows = []
    for label, likelihood, factor, tail in data['kernel']:
        late = tuple((name, Q(chance[bit]), Q(change)) for name, chance, change in tail)
        if late:
            assert sum(x[1] for x in late) == 1
        rows.append((label, Q(likelihood[bit]), Q(factor), late))
    assert sum(x[1] for x in rows) == 1
    return Q(data['field'][bit]), tuple(rows)


def _purchase(action, t, z):
    if action in PILOTS['AH']:
        return _pilot(action, int(z[1]))
    if action == 'W':
        return ZERO, (('wait', ONE, ONE, ()),)
    if action == 'D':
        plus, cost = (3 + t) / 8, Q(1, 100)
    elif action == 'L':
        plus, cost = Q(19 + 12 * int(z[0]), 50), Q(1, 20)
    else:
        raise ValueError(action)
    letter = action.lower()
    return -cost, ((letter + '+', plus, ONE, ()),
                   (letter + '-', 1 - plus, ONE, ()))


def _initial(mix):
    """Keep the archive parameter and hidden type together along each path."""
    states = []
    for weight, t, law in mix:
        weight, t = Q(weight), Q(t)
        if weight < 0 or not 0 <= t <= 1 or sum(map(Q, law.values())) != 1:
            raise ValueError('Invalid weight, archive parameter or probability law')
        for z, prob in law.items():
            if z not in Z or Q(prob) < 0:
                raise ValueError('Invalid type or negative probability')
            if weight and Q(prob):
                states.append((weight * Q(prob), t, z, ()))
    if sum(row[0] for row in states) != 1:
        raise ValueError('The mixture must have total probability one')
    return states


def _solve(office, mix, tree):
    """Return a value and continuation for every eligible first action.

    A state row is (joint mass at this history, t, type, pending kernel).
    Rows with the same observed history share a decision. The pending kernel
    belongs to the row, so learning a receipt never reveals its probability.
    """
    def visit(states, date, k, modes, rule):
        if rule is None:
            chosen, children = None, None
        elif isinstance(rule, str) and rule in SIGN:
            chosen, children = rule, None
        elif isinstance(rule, dict) and len(rule) == 1:
            chosen, children = next(iter(rule.items()))
            if chosen in SIGN or not isinstance(children, dict):
                raise ValueError('Malformed nonterminal policy')
        else:
            raise ValueError('Malformed policy')

        net = k * sum(m if z[2] == '1' else -m for m, t, z, due in states)
        options = {a: (s * net, a) for a, s in SIGN.items() if chosen in (None, a)}
        if date < 2 and chosen not in SIGN:
            pending = bool(states[0][3])
            assert all(bool(due) == pending for m, t, z, due in states)
            assert not pending or not modes
            actions = ('L', 'D') + modes + (('W',) if pending else ())
            for a in actions:
                if chosen is not None and chosen != a:
                    continue
                nxt_modes = () if a in modes else modes
                total, groups, capacities = ZERO, {}, {}
                for m, t, z, due in states:
                    flow, outcomes = _purchase(a, t, z)
                    total += m * flow
                    # Cross current diagnostic and outstanding pilot receipt
                    # BEFORE maximizing. Immediate filing discards the receipt.
                    for label, p, change, tail in outcomes:
                        for suffix, q, factor in due or (('', ONE, ONE),):
                            obs = label + (':' + suffix if suffix else '')
                            rows = groups.setdefault(obs, [])
                            if p and q:
                                rows.append((m * p * q, t, z, tail))
                                k1 = k * DECAY * change * factor
                                previous = capacities.setdefault(obs, k1)
                                assert previous == k1
                assert sum(r[0] for rows in groups.values() for r in rows) == sum(r[0] for r in states)
                branches = {}
                for obs, rows in groups.items():
                    if not rows:
                        branches[obs] = 'O'
                        continue
                    continuation = None
                    if children is not None:
                        continuation = children[obs]
                        if continuation is None:
                            raise ValueError('Unspecified continuation at ' + obs)
                    sub = visit(rows, date + 1, capacities[obs], nxt_modes, continuation)
                    payoff, branches[obs] = max(sub.values(), key=lambda x: x[0])
                    total += payoff
                options[a] = total, {a: branches}
        if not options:
            raise ValueError('Action unavailable at this history')
        return options
    return visit(_initial(mix), 0, ONE, PILOTS[office], tree)


def value(office, mix, tree=None):
    """Best gross value, or gross value under a given deterministic tree.

    mix consists of (weight, t, {'000': probability, ...}) triples.
    Evidence flows, capacity and delay are included. No setup fee is charged.
    """
    return max(x[0] for x in _solve(office, mix, tree).values())


def first_actions(office, mix):
    """Value of each first action with its best feasible continuation."""
    return {a: x[0] for a, x in _solve(office, mix, None).items()}


def optimal(office, mix):
    """Return the best value and a full deterministic policy, retaining ties by order."""
    return max(_solve(office, mix, None).values(), key=lambda x: x[0])


# Standard form with four nonnegative slacks.  The five equality rows have
# rank five, by the simplex row and the identity in the last four columns.
# The slacks are unique given p. Thus enumerating feasible bases covers all
# vertices, including degenerate ones at d = 0 or 1.
def _det(cols):
    if len(cols) == 1:
        return cols[0][0]
    return sum((-1)**i * col[0] * _det(tuple(c[1:] for c in cols[:i] + cols[i+1:]))
               for i, col in enumerate(cols) if col[0])


@lru_cache(None)
def _bases():
    columns = []
    for z in Z:
        l, p, t = map(int, z)
        columns.append((1, l-t, t-l, p-t, t-p))
    columns.extend(tuple(int(i == j) for i in range(5)) for j in range(1, 5))
    # Cramer's rule on all 5-column bases. Evaluate the two RHS vectors
    # separately, so repeated vertex checks use only affine substitution.
    bases = []
    for idx in combinations(range(12), 5):
        cols = tuple(columns[i] for i in idx)
        det = _det(cols)
        if not det:
            continue
        def solve(rhs):
            return tuple(Q(_det(cols[:j] + (rhs,) + cols[j+1:]), det) for j in range(5))
        bases.append((idx, solve((1, 0, 0, 0, 0)), solve((0, 1, 1, 1, 1))))
    return bases


def vertices(d):
    """List all (t, sparse law) with t = Pr(T=1) at vertices of the d class."""
    d = Q(d)
    if not 0 <= d <= 1:
        raise ValueError('Radius must lie in [0,1]')
    found = {}
    for idx, base, rate in _bases():
        x = [a + d * b for a, b in zip(base, rate)]
        if min(x) < 0:
            continue
        p = {Z[i]: m for i, m in zip(idx, x) if i < 8 and m}
        t = sum((m for z, m in p.items() if z[2] == '1'), ZERO)
        assert sum(p.values()) == 1
        assert all(abs(sum(m for z, m in p.items() if z[j] == '1') - t) <= d for j in (0, 1))
        found[tuple(p.items())] = t, p
    return [found[k] for k in sorted(found)]


def examples():
    """Two interior laws, each with every margin equal to one half."""
    for i in (0, 1):
        p = {z: Q(7 if z[i] == z[2] else 1, 32) for z in Z}
        assert all(sum(m for z, m in p.items() if z[j] == '1') == Q(1, 2) for j in range(3))
        mix = [(ONE, Q(1, 2), p)]
        vals = first_actions('AH', mix)
        best, tree = optimal('AH', mix)
        assert best == value('AH', mix, tree) == max(vals.values())
        assert list(vals.values()).count(best) == 1
        yield p, vals, tree


def check():
    if not __debug__:
        raise SystemExit('Checks require assertions enabled')
    pair = json.loads((RESULTS / 'comparisons.json').read_text())['base']
    ends = [(ZERO, {'000': ONE}), (ONE, {'111': ONE})]
    for j, target in zip(PILOTS, ('0.767357171', '0.749903069', '0.746804357')):
        cert = pair[j]['minimax']
        alpha, pi = Q(cert['weight_left']), Q(cert['least_favorable'])
        returns = []
        for i, (t, p) in enumerate(ends):
            mix = [(ONE, t, p)]
            assert value(j, mix) == 1
            u, v = (value(j, mix, cert[side]['tree']) for side in ('left', 'right'))
            assert (u, v) == tuple(Q(cert[s]['payoffs'][i]) for s in ('left', 'right'))
            returns.append(alpha * u + (1 - alpha) * v)
        prior = [(1 - pi, *ends[0]), (pi, *ends[1])]
        best = value(j, prior)
        assert returns[0] == returns[1] == best == 1 - Q(cert['regret'])
        assert abs(1 - best - Q(target)) <= Q(1, 2 * 10**9)
        print('PASS pair', j, target)
    # Two D successes give payoff R only on that branch. The endpoint
    # mixture has a different value from a single law with identical z mass.
    dd = {'D': {'d-': 'O', 'd+': {'D': {'d-': 'O', 'd+': 'R'}}}}
    half = Q(1, 2)
    spread = [(half, t, p) for t, p in ends]
    pooled = [(ONE, half, {'000': half, '111': half})]
    costs = Q(1, 100) * (1 + Q(7, 16))
    assert value('AH', pooled, dd) == -costs
    assert value('AH', spread, dd) == DECAY**2 * Q(7, 128) - costs
    assert len(vertices(0)) == 7 and len(vertices(1)) == 8
    winners = []
    for p, vals, tree in examples():
        winners.append(next(iter(tree)))
        print('PASS common archive', {a: str(v) for a, v in vals.items()})
    assert winners[0] != winners[1]


if __name__ == '__main__':
    check()
