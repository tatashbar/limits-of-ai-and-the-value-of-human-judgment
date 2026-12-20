"""Exact enumeration of the two private tests in the two-test control (Appendix E).

Use python3 -B replication/discovery/control.py with assertions enabled.
Prices and payoffs use units of the control, with one for a correct remedy.
A second-test premium f is additional to the two prices of 1/50.
No downloads, third-party packages or generated inputs are required.
"""

from fractions import Fraction as Q
from itertools import product
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Verification needs assertions. Do not use -O.")

ZERO = Q(0)
COST = Q(1, 50)
PAY_CUT = Q(2, 25)
CONFLICT_CUT = Q(1, 10)
D_MAX = Q(1, 5)
INDEPENDENT = Q(3, 50)
A_ONLY, H_ONLY = Q(19, 50), Q(2, 25)
ACTS = (0, 1, "O")       # label the two remedies 0 and 1
BITS = (0, 1)
TESTS = ("A", "H")


def outcomes(cause, d):
    """Conditional label distribution, constructed from the two error margins."""
    assert ZERO <= d <= D_MAX
    bad = 1-cause
    table = {(bad, bad): d,
             (bad, cause): Q(1, 5)-d,
             (cause, bad): Q(3, 10)-d,
             (cause, cause): Q(1, 2)+d}
    assert min(table.values()) >= 0 and sum(table.values()) == 1
    for j, err in enumerate((Q(1, 5), Q(3, 10))):
        assert sum(w for signals, w in table.items() if signals[j] != cause) == err
    return table


def payoff(action, cause):
    assert action in ACTS
    return 0 if action == "O" else 1 if action == cause else -2


class Plan(NamedTuple):
    first: str
    # A branch is a terminal choice, or a pair of terminal choices indexed
    # by the second test. Initial stopping uses a single terminal choice.
    branches: tuple

    def run(self, a, h):
        if self.first == "none":
            return self.branches[0], 0
        first, last = (a, h) if self.first == "A" else (h, a)
        choice = self.branches[first]
        if choice in ACTS:
            return choice, 1
        return choice[last], 2

    def counts(self):
        return {self.run(a, h)[1] for a, h in product(BITS, repeat=2)}

    def value(self, cause, d, premium=ZERO):
        total = ZERO
        for (a, h), mass in outcomes(cause, d).items():
            action, n = self.run(a, h)
            total += mass * (payoff(action, cause) - COST*n - premium*(n == 2))
        return total

    def mean(self, d, premium=ZERO):
        return sum(self.value(b, d, premium) for b in BITS) / 2


def plans():
    for action in ACTS:
        yield Plan("none", (action,))
    branches = ACTS + tuple(product(ACTS, repeat=2))
    for first in TESTS:
        for pair in product(branches, repeat=2):
            yield Plan(first, pair)


ALL = tuple(plans())
A = Plan("A", BITS)
H = Plan("H", BITS)
AGREE = Plan("A", ((0, "O"), ("O", 1)))
BOTH_USE_A = Plan("A", ((0, 0), (1, 1)))
FORCED = tuple(p for p in ALL if p.counts() == {2})


def optimum(d, premium, forced):
    gross = Q(1, 2)-d+max(ZERO, d-CONFLICT_CUT)
    both = gross - 2*COST - premium
    return both if forced else max(A_ONLY, both)


def continuation(first, label, d, policy):
    """Conditional welfare after the first label, treating its price as sunk."""
    pos = TESTS.index(first)
    total = mass = ZERO
    for cause in BITS:
        for pair, p in outcomes(cause, d).items():
            if pair[pos] == label:
                mass += p/2
                chosen = policy if policy in ACTS else policy[pair[1-pos]]
                total += p*payoff(chosen, cause)/2
    assert mass == Q(1, 2)
    return total / mass


def verify_branches():
    # Each fixed continuation is affine in d. An attaining continuation is
    # shared between both endpoints of each interval.
    for test, label in product(TESTS, BITS):
        stop = Q(2, 5) if test == "A" else Q(1, 10)
        for left, right in ((ZERO, CONFLICT_CUT), (CONFLICT_CUT, D_MAX)):
            if left == ZERO:
                rule = tuple(label if y == label else "O" for y in BITS)
            else:
                rule = (label, label) if test == "A" else BITS
            for d in (left, right):
                gross = max(Q(2, 5), Q(1, 2)-d)
                assert max(continuation(test, label, d, a) for a in ACTS) == stop
                assert max(continuation(test, label, d, r)
                           for r in product(ACTS, repeat=2)) == gross
                assert continuation(test, label, d, rule) == gross
                if test == "H":
                    assert gross-COST > stop
        for d in (ZERO, PAY_CUT, CONFLICT_CUT, D_MAX):
            gain = max(continuation(test, label, d, r)
                       for r in product(ACTS, repeat=2))-COST-stop
            if test == "A":
                assert (gain > 0) == (d < PAY_CUT)
                assert (gain == 0) == (d == PAY_CUT)


def verify_prices():
    # Every plan buys a second test with ex ante probability 0, 1/2 or 1.
    # That probability does not depend on d, so plan means are affine in
    # (d, premium). The half-strip premium >= 0 has two regions in the
    # optional problem, and two regions in the compulsory one.
    assert len(ALL) == 291 and len(FORCED) == 162
    for plan in ALL:
        prob = sum(isinstance(x, tuple) for x in plan.branches) * Q(1, 2)
        for d in (ZERO, D_MAX):
            assert plan.mean(d, ZERO)-plan.mean(d, Q(1)) == prob
        if plan in FORCED:
            assert prob == 1
    # Vertices of each region. The unbounded price rays cannot improve
    # any competitor since the optional high-price optimum pays no premium
    # and every compulsory plan pays exactly one premium.
    cases = (
        (False, AGREE, ((ZERO, ZERO), (PAY_CUT, ZERO), (ZERO, PAY_CUT))),
        (False, A, ((PAY_CUT, ZERO), (D_MAX, ZERO), (ZERO, PAY_CUT))),
        (True, AGREE, ((ZERO, ZERO), (CONFLICT_CUT, ZERO))),
        (True, BOTH_USE_A, ((CONFLICT_CUT, ZERO), (D_MAX, ZERO))),
    )
    for forced, candidate, corners in cases:
        for d, premium in corners:
            v = optimum(d, premium, forced)
            assert max(p.mean(d, premium) for p in (FORCED if forced else ALL)) == v
            for b in BITS:
                assert candidate.value(b, d, premium) == v
                # A plan chosen for the largest feasible d works for every
                # smaller d as well. Its conditional return is affine in d.
                assert candidate.value(b, ZERO, premium) >= v
    for first, target in (("A", A_ONLY), ("H", H_ONLY)):
        menu = [p for p in ALL if p.first in (first, "none") and max(p.counts()) <= 1]
        assert len(menu) == 12
        for d in (ZERO, D_MAX):
            assert max(p.mean(d) for p in menu) == target
    assert max(p.mean(ZERO) for p in ALL if p.first == "none") == 0


def verify_records():
    for d in (ZERO, INDEPENDENT, PAY_CUT, CONFLICT_CUT, D_MAX):
        for b in BITS:
            mass = {act: ZERO for act in ACTS}
            for signals, weight in outcomes(b, d).items():
                mass[AGREE.run(*signals)[0]] += weight
            assert (mass[b], mass[1-b], mass["O"]) == (Q(1, 2)+d, d, Q(1, 2)-2*d)
    for b in BITS:
        assert A.value(b, INDEPENDENT) == A_ONLY
        assert H.value(b, INDEPENDENT) == H_ONLY
        assert AGREE.value(b, INDEPENDENT) == Q(2, 5)
        # A label can be flipped privately to match H's marginal reliability.
        # The resulting joint law has simultaneous error 1/6, not 3/50.
        copied = {(a, h): (Q(4, 5) if a == b else Q(1, 5))
                          * (Q(5, 6) if h == a else Q(1, 6))
                  for a, h in product(BITS, repeat=2)}
        assert copied == outcomes(b, Q(1, 6))
        assert copied != outcomes(b, INDEPENDENT)


if __name__ == "__main__":
    verify_records()
    verify_branches()
    verify_prices()
    print("PASS 291 policies, including 162 compulsory, all d in [0,1/5] and premiums >= 0")
    print("Independent conditional errors: A=0.38, H=0.08, AH=0.40")
    print("d       optional    compulsory    agreement-only")
    for d in (ZERO, INDEPENDENT, PAY_CUT, CONFLICT_CUT, Q(1, 6), D_MAX):
        print(str(d).ljust(8), str(optimum(d, ZERO, False)).ljust(11),
              str(optimum(d, ZERO, True)).ljust(13), str(AGREE.mean(d)), sep="")
