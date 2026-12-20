"""Independent exact checks for Sections 10 and F.1–3. No data or imports from the paper."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

BETA, LINK, Z, E, SWITCH, FEE, HIT = map(Q, ('.9', '.8', '.1', '.01', '.1', '.2', '.5'))
FAST, SLOW = Q('.75'), Q('.2')
W = 1-BETA
JOBS = [('R', 0), ('R', 1), ('F', 1), ('F', 0)]
EPS = Q(1, 10**7)


@lru_cache(None)
def atoms(j, b):
    """Return hidden C, process code, P, N and mass from the base economy."""
    if j == 'R':
        cells = ((30, 20, 20, 10, 0, 20), (30, 15, 25, 10, 5, 15))[b]
        labels = ((1, 'paid', 3, 0), (1, 'failed', 0, 0), (1, 'fallback', 1, 1),
                  (0, 'paid', 0, 1), (0, 'failed', 0, 0), (0, 'fallback', 3, 0))
    else:
        assert j == 'F'
        ok = (5, 15)[b]
        cells = (70, 30-ok, ok)
        labels = ((1, 'refused', 0, 0), (0, 'refused', 0, 0), (0, 'paid', 3, 0))
    assert sum(cells) == 100
    return [(*row, Q(n, 100)) for row, n in zip(labels, cells) if n]


@lru_cache(None)
def ordinary(j, b):
    """Eligible, other, treasury, coverage and eligibility changes per quarter."""
    ans = [Q(0)] * 5
    for _, code, p, n, prob in atoms(j, b):
        adopted = int(code in ('paid', 'fallback'))
        rec = (20*(p-2*adopted), 20*(n-2*adopted),
               20*(4*adopted-p-n)-(1 if j == 'R' else 2), Q(p, 3), 0)
        ans = [x+prob*y for x, y in zip(ans, rec)]
    return tuple(ans)


def net(row):
    return 2*row[0]+row[1]+row[2]


@lru_cache(None)
def records(j, b, gain, L=1, link=LINK, share=Q(1)):
    """Observable process, receipt pair or None, petition and cut."""
    assert 0 <= gain <= 1 and 0 <= share <= 1 and 0 <= link <= 1
    law = defaultdict(Q)
    income = ordinary(j, b)
    silent = E * BETA**L * (share*income[1] + (1-share)*income[0])
    petition = (1-gain)*silent-20*E*Z
    for _, code, p, n, prob in atoms(j, b):
        for linked, lprob in [(True, link), (False, 1-link)]:
            files = linked and p < 3 and petition >= silent
            hazard = gain if files else 0
            for cut, cprob in [(True, hazard), (False, 1-hazard)]:
                if lprob*cprob:
                    receipt = (p, n) if linked else None
                    law[code, receipt, files, cut] += prob*lprob*cprob
    assert sum(law.values()) == 1
    return dict(law)


def hazards(*args):
    law = records(*args)
    return tuple(sum((p for o, p in law.items() if o[k]), Q(0)) for k in (2, 3))


def solve(rows):
    """Solve all five Bellman equations by exact elimination."""
    for j in range(len(rows)):
        a = rows[j][j]
        assert a
        rows[j] = [v/a for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [x-row[j]*y for x, y in zip(row, rows[j])]
    return [row[len(rows):] for row in rows]


def values(j, b, gain=FAST, L=1, link=LINK, share=Q(1), K=None,
           rate=Q(1), hit=HIT, fee=FEE, switch=SWITCH):
    """Review R/F, suspension and explicit protection countdown.

    Charge on arrival into the next block. Starting entry costs are sunk.
    A duration of None makes the protected state absorbing.
    """
    assert K is None or (K >= 1 and isinstance(K, int))
    D = BETA**L
    duration = K or 1
    states = ['R', 'F', 'S'] + list(range(1, duration+1))
    target = ('R', 'F')[b]
    matrix = []
    for s in states:
        now = [Q(0)]*5
        if s == 'S':
            now[2] -= W*rate*fee
            edges = [('S', 1-rate*hit), (duration, rate*hit)]
        else:
            reviewed = s in ('R', 'F')
            channel = s if reviewed else target
            now = [sum(W*BETA**i*x for i in range(L)) for x in ordinary(channel, b)]
            if reviewed:
                petitions, cuts = hazards(channel, b, gain, L, link, share)
                now[1] -= W*petitions*20*E*Z
                edges = [(s, 1-cuts), ('S', cuts)]
            else:
                nxt = s if K is None else (target if s == 1 else s-1)
                edges = [(nxt, Q(1))]
        left = [Q(k == s) for k in states]
        for dest, prob in edges:
            left[states.index(dest)] -= prob*D
            if (s == 'S') != (dest == 'S'):
                now[2] -= W*D*prob*switch
                now[4] += W*D*prob
        matrix.append(left+now)
    out = dict(zip(states, solve(matrix)))
    return out[j], out['S']


def fmt(row, decimals):
    """Round rational values before conversion for display."""
    return ' '.join(f'{float(round(x, d)):.{d}f}' for x, d in zip(row, decimals))


def test_behavior():
    for (j, b), m, good, first in zip(JOBS, ('1.30', '1.25', '.30', '.10'),
                                        ('.50', '.45', '.15', '.05'),
                                        (Q(10,117), Q(4,45), Q(10,27), Q(10,9))):
        x = ordinary(j, b)
        assert net(x) == (1 if j == ('R','F')[b] else -1)
        assert -x[1]/20 == Q(m) and Z/(BETA*Q(m)) == first
        assert sum(mass for c, t, p, n, mass in atoms(j,b) if p == 3) == Q(good)
        for vote in [True,False]:
            pool = [(c, mass) for c, t, p, n, mass in atoms(j,b)
                    if (t in ('paid','failed')) == vote]
            q = sum((c == (j == 'R'))*v for c, v in pool) / sum(v for _, v in pool)
            assert (1 if vote else -1)*(2*q-Q('1.4')) >= Q('.1')
        if first <= 1:
            assert hazards(j,b,first-EPS)[0] == 0
            assert hazards(j,b,first)[0] == LINK*(1-Q(good))
            assert hazards(j,b,first+EPS)[0] == LINK*(1-Q(good))
        else:
            assert hazards(j,b,Q(1))[1] == 0
        assert hazards(j,b,Q(1),1,LINK,Q(0))[0] == 0
    for j, b in JOBS:
        for g in (SLOW,FAST):
            x = ordinary(j,b)
            threshold = (20*Z/(BETA*g)+x[0])/(x[0]-x[1])
            if g == SLOW:
                cutoff = ((Q(59,126), Q(4,9))[b] if j == 'R' else None)
            else:
                cutoff = (Q(67,378), Q(16,135), Q(161,243), None)[JOBS.index((j,b))]
            assert (threshold if threshold <= 1 else None) == cutoff
            if threshold <= 1:
                assert not hazards(j,b,g,1,LINK,threshold-EPS)[1]
                assert hazards(j,b,g,1,LINK,threshold)[1] > 0
    for b in (0, 1):
        assert records('R',b,FAST)['failed', (0,0), True, True] == Q('.12')
        assert any(o[2] for o in records('F',b,FAST)) == bool(b)
    for j, g, L, ell in product(['R','F'], [Q(0),Q(10,117),Q(4,45),SLOW,FAST,Q(1)],
                                [1,2,5], [Q(0),LINK,Q(1)]):
        laws = [records(j,b,g,L,ell) for b in (0,1)]
        pos = [hazards(j,b,g,L,ell)[1] > 0 for b in (0,1)]
        assert (laws[0] == laws[1]) == (j == 'R' and not ell)
        assert (laws[0].keys() == laws[1].keys()) == (pos[0] == pos[1])
    print('PASS votes, receipts, delegate thresholds, standing and observable supports')


def test_flows():
    target = [
        '1.000 -25.500 23.500 0.0000 0.5500 0.0000',
        '0.581 -14.538 13.378 0.0026 0.3135 0.0430',
        '0.270 -6.664 6.123 -0.0004 0.1437 0.0739',
        '1.466 -20.076 17.478 0.3355 0.4377 0.0782',
        '1.785 -16.262 13.263 0.5713 0.3588 0.1343']
    menu = [(0,0), (SLOW,0), (FAST,0), (SLOW,1), (FAST,1)]
    for (g, r), check in zip(menu, target):
        both = [values('R',b,g,rate=Q(r))[0] for b in (0,1)]
        avg = [sum(v)/2 for v in zip(*both)]
        line = avg[:3]+[net(avg)]+avg[3:]
        assert fmt(line,[3,3,3,4,4,4]) == check
    for j, g, check in [('F',Q('.38'),'0.83062 1.00000'), ('R',FAST,'0.31718 -0.04901')]:
        assert fmt([net(values(j,1,g,L)[0]) for L in (1,2)], [5,5]) == check
    fresh, persistent = [], []
    for rho in [Q(0), Q('.5'), Q(1)]:
        q = Q('.04')+Q('.16')*rho
        fresh.append(net(values('R',1,link=1-q)[0]))
        persistent.append(sum(p*net(values('R',1,link=ell)[0]) for p,ell in [(q,0),(1-q,1)]))
    assert fmt(fresh,[6]*3) == '0.374899 0.348048 0.317179'
    assert fmt(persistent,[6]*3) == '0.331573 0.220609 0.109645'
    for K, target in zip([1,4,12,None], ['0.043367 0.194952 0.344037',
                                          '0.176057 0.210073 0.243231',
                                          '0.275252 0.221377 0.167872',
                                          '0.317179 0.226154 0.136020']):
        a, _ = values('R',1,K=K)
        assert fmt([net(a),*a[3:]], [6]*3) == target
    print('PASS quarterly welfare, coverage, changes, reporting lags, outages and expiry')


def test_prices():
    # Compare the analytic optimal search value with the direct transition
    # system under every tested constant check rate, including both extremes.
    checks = 0
    for b,K,L,g in product((0,1), (1,4,12,None), (1,2), (SLOW,FAST)):
        j = ('R','F')[b]
        D = BETA**L
        free, _ = values(j,b,g,L,rate=Q(0))
        x = free[-1]/W   # one change only under no tracing
        delay = Q(0) if K is None else D**K
        B = (1-delay*(1-net(free)))/W - SWITCH
        lam = x*delay
        cutoff = D*HIT*B
        if L == 1 and K is None:
            assert cutoff == Q('4.455')
        if L == 1 and g == FAST and K is not None:
            table = {1: ('1.461284','1.086400'), 4: ('2.272581','1.999290'),
                     12: ('3.515540','3.397898')}
            assert fmt([cutoff], [6]) == table[K][b]
        if L == 1 and K == 1 and g == FAST:
            assert cutoff == (Q(21627,14800), Q(242919,223600))[b]
            print('K=1, fast review, cause',b,'cutoff',cutoff)
        for price in [FEE, Q('1.2'), cutoff-EPS, cutoff, cutoff+EPS]:
            optimum = max(Q(0),cutoff-price)/(1-D+D*HIT*(1-lam))
            for r in [Q(0), Q(1,2), Q(1)]:
                _, susp = values(j,b,g,L,K=K,rate=r,fee=price)
                measured = net(susp)/W
                assert measured == r*(cutoff-price)/(1-D+D*r*HIT*(1-lam))
                assert measured <= optimum
                assert (measured == optimum) == (price == cutoff or r == int(price < cutoff))
                checks += 1
    print('PASS',checks,'certificate price and discounted value comparisons')


def test_delay():
    # Direct impulse paths at both endpoints and independent sums inside.
    for lag, cycle in [(0,[1,-1]), (1,[1,1,0,-1,-1,0])]:
        for h in [Q(2-lag), Q(1,2)]:
            a = [Q(0)]*lag + [Q(1)]
            for i in range(359):
                a.append(a[-1] - h*a[-1-lag])
            a = a[lag:]
            if h == 2-lag:
                assert a == cycle*(360//len(cycle))
                continue
            v = sum(x*x for x in a)/8
            c = sum(x*y for x,y in zip(a,a[1:]))/8
            exact = [(Q(1,6),Q(1,12)), (Q(3,10),Q(1,5))][lag]
            assert max(abs(v-exact[0]), abs(c-exact[1])) < Q(1,10**80)
            assert abs(sum(a)/2-1) < Q(1,10**45)
    print('PASS linear endpoints and impulse sums under fresh and persistent errors')


if __name__ == '__main__':
    test_behavior()
    test_flows()
    test_prices()
    test_delay()
