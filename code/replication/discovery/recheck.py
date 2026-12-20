"""Independent evaluation of the single-cycle investigation charter.

Run from the paper directory with
    python3 -B replication/discovery/recheck.py
or
    python3 -B replication/discovery/recheck.py --office AH --prior 1/4 1/4 1/2 --budget 9 --horizon 3

No optimization package, previously generated output or other paper code
is used. A complete transcript is scored from scratch under each cause,
including the joint likelihood of the archive labels, and all costs are
charged at the leaves. Budget inputs are hundredths of a welfare unit.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

CAUSES = (0, 1, 2)
EQUAL = (F(1, 3),) * 3
STALE = F(1, 4)
DECAY = F(24, 25)
OFFICES = ('A', 'H', 'AH')


def ratio(x):
    return F(str(x)) if isinstance(x, float) else F(x)


@lru_cache(None)
def respondents(cause, target, intensive):
    """Distribution of observable replies, disaggregating hidden incentives."""
    if target is None:
        reached = (F(4, 5), F(7, 10), F(1, 2))[cause]
        honest = cause
        false = (cause + 1) % 3
    else:
        reached = F(24, 25) if cause == target else F(1, 4)
        honest = int(cause == target)
        false = 1 - honest
    check = F(3 if intensive else 1, 4)
    out = {('absent', None): 1 - reached, ('decline', None): F(0)}
    for benefit, weight in [(F(0), F(3, 4)), (F(1, 5), F(1, 4))]:
        lie_premium = benefit - F(3, 5) * check
        # Entry costs are uniform. Truth wins both report choices on a tie.
        participates = F(4, 5) + max(F(0), lie_premium)
        assert 0 < participates < 1
        out['decline', None] += reached * weight * (1 - participates)
        claim = false if lie_premium > 0 else honest
        for marker, answer, prob in [('verified', honest, check),
                                     ('provisional', claim, 1 - check)]:
            key = (marker, answer)
            out[key] = out.get(key, F(0)) + reached * weight * participates * prob
    assert sum(out.values()) == 1
    return out


@lru_cache(None)
def search_joint(cause, labels, stale):
    """Ordered label likelihood after integrating out the common stale key."""
    resolvable = 1 - stale
    for label in labels:
        resolvable *= F(4, 5) if cause == label else F(1, 10)
    return resolvable + (stale if all(i == 0 for i in labels) else F(0))


@lru_cache(None)
def records(exam):
    """Record format: service, marker, label. Binary targets use 1 for Yes."""
    if exam == 'G':
        return (('G', 'desk', None),)
    if exam == 'S':
        return tuple(('S', 'index', i) for i in CAUSES)
    n = 3 if exam[0] == 'U' else 2
    return ((exam, 'absent', None), (exam, 'decline', None)) + tuple(
        (exam, k, i) for k in ('provisional', 'verified') for i in range(n))


@lru_cache(None)
def likelihood(history, stale):
    a = tuple(i for exam, _, i in history if exam == 'S')
    h = [(exam, marker, i) for exam, marker, i in history if exam[0] in 'UQ']
    assert len(h) <= 1 and len(a) <= 2
    prior_free = [search_joint(b, a, stale) for b in CAUSES]
    if h:
        exam, marker, i = h[0]
        target = None if exam.startswith('U') else int(exam[1])
        for b in CAUSES:
            field = respondents(b, target, exam.endswith('+'))
            prior_free[b] *= field.get((marker, i), F(0))
    return tuple(prior_free)


def conflict(r, s):
    """Only invoked when alternating specialists. No alarm on missing reports."""
    scan, local = (r, s) if r[0] == 'S' else (s, r)
    label = scan[2]
    method, _, response = local
    if response is None:
        return False
    prediction = label if method[0] == 'U' else int(label == int(method[1]))
    return prediction != response


@lru_cache(None)
def options(office, history):
    """Return the filings and all services with reserve, duration, actual bill."""
    unlocked = any(e == 'G' or (e[0] in 'US' and i == 2) for e, _, i in history)
    filings = CAUSES if unlocked else CAUSES[:2]
    menu = {} if unlocked else {'G': 1}
    if sum(e == 'S' for e, _, _ in history) < 2:
        menu['S'] = 10 if office == 'H' else 2
    if not any(e[0] in 'QU' for e, _, _ in history):
        for base in ['U'] + ['Q' + str(i) for i in filings]:
            for plus in ('', '+'):
                menu[base + plus] = (4 if base == 'U' else 3) + (
                    9 if office == 'A' else 0) + (2 if plus else 0)
    last = next((r for r in reversed(history) if r[0] != 'G'), None)
    choices = {}
    for k, cost in menu.items():
        change = (k != 'G' and last is not None and
                  ((k == 'S') != (last[0] == 'S')))
        branches = tuple((history + (rec,), cost + int(change) +
                          int(change and conflict(last, rec))) for rec in records(k))
        choices[k] = (cost + 2 * int(change), 1 + int(change), branches)
    return filings, choices


def first(office, prior, budget=10, horizon=3, *, stale=STALE):
    """Optimized value under each admissible first action, including immediate filing."""
    prior = tuple(map(ratio, prior))
    budget, stale = ratio(budget), ratio(stale)
    if (office not in OFFICES or len(prior) != 3 or min(prior) < 0 or sum(prior) != 1
            or budget < 0 or horizon < 0 or int(horizon) != horizon or not 0 <= stale <= 1):
        raise ValueError('Invalid office, cause probabilities, budget, dates or stale probability')

    def visit(history, spent, age):
        mass = tuple(p * l for p, l in zip(prior, likelihood(history, stale)))
        total = sum(mass)
        if not total:
            return {'O': F(0)}
        filings, available = options(office, history)
        # These are unconditional contributions, including the sunk fees.
        values = {'O': -total * F(spent, 100)}
        for i in filings:
            values[('R', 'F', 'R2')[i]] = values['O'] + (2 * mass[i] - total) * DECAY**age
        for k, (reserve, dates, branches) in available.items():
            if spent + reserve <= budget and age + dates <= horizon:
                values[k] = sum(max(visit(child, spent + bill, age + dates).values())
                                for child, bill in branches)
        return values

    return visit((), 0, 0)


def best(office, prior, budget=10, horizon=3, *, stale=STALE):
    """Optimal net expected welfare. prior must sum to one. Output is a Fraction."""
    return max(first(office, prior, budget, horizon, stale=stale).values())


def check():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    for b in CAUSES:
        for i in (None, 0, 1, 2):
            low = respondents(b, i, False)
            high = respondents(b, i, True)
            reached = 1 - low['absent', None]
            truth = b if i is None else int(i == b)
            lie = (b + 1) % 3 if i is None else 1 - truth
            assert low['decline', None] / reached == F(3, 16)
            assert low['verified', truth] / reached == F(13, 64)
            assert low['provisional', truth] / reached == F(9, 20)
            assert low['provisional', lie] / reached == F(51, 320)
            assert high['decline', None] / reached == F(1, 5)
            assert high['verified', truth] / reached == F(3, 5)
            assert high['provisional', truth] / reached == F(1, 5)
        assert sum(search_joint(b, labels, STALE) for labels in product(CAUSES, repeat=2)) == 1
    assert search_joint(1, (0, 0), STALE) == F(103, 400)
    assert search_joint(1, (0,), STALE)**2 != search_joint(1, (0, 0), STALE)
    for office in OFFICES:
        assert best(office, EQUAL, 0) == best(office, EQUAL, 50, 0) == 0
        assert best(office, (1, 0, 0)) == best(office, (0, 1, 0)) == 1
        assert best(office, (0, 0, 1), 0) == 0
        assert best(office, (0, 0, 1), 1, 1) == F(19, 20)
    assert best('A', EQUAL, 2, 1) == F(83, 250)
    assert best('H', EQUAL, 3, 1) == F('0.17274')  # Includes 0.0276 from observed refusals.
    assert best('H', EQUAL, 6, 1) == F('0.452')
    s0, s1, s2 = records('S')
    qyes = ('Q0', 'provisional', 1)
    assert conflict(qyes, s1) and not conflict(qyes, s0)
    assert not conflict(s1, ('U', 'absent', None))
    for hist in [(s0,), (s0, records('G')[0])]:
        reserve, dates, branches = options('AH', hist)[1]['U+']
        assert (reserve, dates) == (8, 2)
        assert {bill for _, bill in branches} == {7, 8}
    assert 'Q2' in options('AH', (s2,))[1]
    assert 'Q2' not in options('AH', (s1,))[1]
    # Agreement alone cannot account for the option to investigate a missing observation.
    # Under U+ the first-date truthful filings earn 0.452 after the initial fee.
    # With absence (1/3) the posterior is (.2,.3,.5), so after buying S
    # retain O on label 0 and follow 1 and 2. With refusal (2/15), the
    # posterior is (.4,.35,.25), so all three index labels are followed.
    missing = F(1, 3) * (DECAY**3 * F('.39') - F('.03'))
    refusal = F(2, 15) * (DECAY**3 * F('.4') - F('.03'))
    assert best('AH', EQUAL) == F('.452') + missing + refusal == F('.6002016')
    assert best('AH', EQUAL, 10, 2) == best('AH', EQUAL, 6, 3) == F('.452')
    for B, expected in ((7, 'S'), (8, 'S'), (9, 'Q0+'), (10, 'U+')):
        menu = first('AH', EQUAL, B, 3)
        assert [k for k, v in menu.items() if v == max(menu.values())] == [expected]
    print('PASS independent respondent, archive dependence, charge, list and resource checks')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prior', nargs=3, type=F, default=EQUAL)
    parser.add_argument('--office', choices=OFFICES)
    parser.add_argument('--budget', type=F, default=10)
    parser.add_argument('--horizon', type=int, default=3)
    parser.add_argument('--stale', type=F, default=STALE)
    args = parser.parse_args()
    check()
    for j in [args.office] if args.office else OFFICES:
        row = first(j, args.prior, args.budget, args.horizon, stale=args.stale)
        v = max(row.values())
        print(j, ' '.join(k for k, value in row.items() if value == v), v, f'{float(v):.12f}')
