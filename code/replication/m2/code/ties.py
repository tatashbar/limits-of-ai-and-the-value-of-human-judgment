"""Reversed pilot approval ties. Exact values on the closure of voting cells.

All results use the two-date synthetic charter model. At a lower endpoint the
cell's vote is interpreted as the right-hand limit, even if the vote at that
point would differ under the reversed rule. Because actual z is weakly larger,
forced R remains feasible voluntarily on a discretionary draw. Thus these
endpoint values bound choices within the cells, including their mixtures.
"""
from fractions import Fraction as Q
from charter_check import (CHARTERS, CLOCK, COST, HALF, ONE, WORLD, ZERO,
                           choices, field, query)


def first_value(a, z, p):
    """Compute forced and discretionary branch values before the first report.

    Both include the test fee and any pilot field payoff. For A and H only the
    discretionary branch is available. Future choices use the full closure.
    """
    fee = COST[a]
    if a == 'P':
        fee -= sum(w * field(t, z)[3] for t, w in zip(WORLD, (1-p, p)))
    free = locked = -fee
    mass = ZERO
    for _, pr, tr, due in choices(a, z, None):
        x, y = (1-p)*pr[0], p*pr[1]
        if x+y == 0:
            continue
        mass += x+y
        pp = y/(x+y)
        k = CLOCK*tr
        child = query(CHARTERS, pp, 1, 1, 1, k, a != 'P', due)
        free += (x+y)*child.score(pp)
        locked += (y-x)*k
    assert mass == 1 and free >= locked
    return free, locked


def check():
    """Return JSON-ready rational records for both unattained closure optima."""
    out = {}
    z0 = Q(3, 35)
    assert CHARTERS == (ZERO, z0, HALF, Q(29, 35))
    for key, p, value in [('bayes', HALF, Q('.5153449184')),
                          ('least_favorable', Q(5008225, 11160987),
                           Q(3324566330139, 6510575750000))]:
        menu = {'O': ZERO, 'R': 2*p-1, 'F': 1-2*p}
        for a in ('A', 'H'):
            menu[a] = first_value(a, ZERO, p)[0]
        cells = {}
        for z in CHARTERS:
            free, forced = first_value('P', z, p)
            menu['P@'+str(z)] = free+(forced-free)*z
            cells[str(z)] = dict(free=free, forced=forced, slope=forced-free)
        assert menu['P@3/35'] == query(CHARTERS, p, 1).score(p) == value
        assert all(v < value for a, v in menu.items() if a != 'P@3/35')
        assert cells['3/35']['slope'] < 0
        out[key] = dict(prior_plus=p, closure_value=value, first_actions=menu,
                        pilot_cells=cells)
    return out


if __name__ == '__main__':
    import json
    print(json.dumps(check(), indent=2, default=str))
