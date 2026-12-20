#!/usr/bin/env python3
"""Independent, deterministic check of the identification model on a 100-case population.

All counts, readings and welfare totals are integers. Divide each of these by
100 for population analogues. Design prices are separate, unscaled units.
The enumeration checks the 1/100 lattice only. It does not prove sharpness or
sufficiency over the continuous class. A lattice witness *does* demonstrate
attainability, and a harmful witness defeats certification on the full class.
Run with Python 3.9+ and no dependencies. JSON is written to standard output.
"""
import json
from typing import NamedTuple


class Table(NamedTuple):
    # Approved but undelivered cases are distinct from outright refusals.
    good_delivered: int
    good_failed: int
    good_refused: int
    bad_delivered: int
    bad_failed: int
    bad_refused: int

    def welfare(self):
        # Delivered payoffs (+1, -2), failed (0, 0), fallback (-1, +1).
        # Five units cover the advice charge across the 100 cases.
        return (self.good_delivered - 2 * self.bad_delivered
                - self.good_refused + self.bad_refused - 5)

    def releases(self):
        good_approved = self.good_delivered + self.good_failed
        return {
            "A": self.good_delivered + self.bad_delivered,
            "X": self.good_delivered,
            "R": self.good_refused,
            "Q": good_approved + self.good_refused,
            "B": good_approved,
            "J": self.good_delivered - 2 * self.bad_delivered,
            "T": self.welfare(),
        }


def economies(screen=True, badge_error=10, paired=False):
    """Iterate over the integer tables, independently of any bound formula."""
    approved, refused = 60, 40
    for w in range(approved + 1):
        if screen and 100 * w < 75 * approved:
            continue
        for r in range(refused + 1):
            if screen and 100 * r > 65 * refused:
                continue
            if not 60 <= w + r <= 80 or (paired and w + r != 70):
                continue
            # A timely report reveals delivery and type. There are 20 good
            # and 5 bad reports, none on refusals. Other reports may be late.
            for x in range(20, w + 1):
                for y in range(5, approved - w + 1):
                    # Among approvals, order true deliveries first. Mark the
                    # first 40 cases. This minimizes badge disagreements.
                    if abs(x + y - 40) > badge_error:
                        continue
                    if paired and (x != 30 or x + y != 40):
                        continue
                    yield Table(x, w - x, r, y, approved - w - y, refused - r)


def extrema(tables):
    count, lo, hi = 0, None, None
    for t in tables:
        assert sum(t) == 100 and min(t) >= 0
        count += 1
        if lo is None or t.welfare() < lo.welfare():
            lo = t
        if hi is None or t.welfare() > hi.welfare():
            hi = t
    assert count
    return {"n_tables": count, "range": [lo.welfare(), hi.welfare()],
            "min_table": lo._asdict(), "max_table": hi._asdict()}


COST = {"A": 1, "X": 2, "R": 3, "Q": 3, "B": 2, "J": 4, "T": 8}
TRUTH = Table(33, 17, 12, 7, 3, 28)


def certify():
    """Check all 2^7 subsets. Keep an attaining table for each lower bound."""
    target = TRUTH.releases()
    assert target["T"] > 0
    n = 1 << len(COST)
    lower = [None] * n
    count = [0] * n
    for t in economies():
        observed = t.releases()
        # Every subset of identical readings accepts this economy.
        agree = sum(1 << i for i, k in enumerate(COST)
                    if target[k] == observed[k])
        m = agree
        while True:
            count[m] += 1
            if lower[m] is None or t.welfare() < lower[m].welfare():
                lower[m] = t
            if m == 0:
                break
            m = (m - 1) & agree
    assert count[-1] == 1 and lower[-1] == TRUTH
    minimal = []
    for m in range(n):
        if lower[m].welfare() <= 0:
            continue
        selected = [(i, k) for i, k in enumerate(COST) if m & (1 << i)]
        # Monotonicity makes deletion of one reading sufficient for minimality.
        without = {k: lower[m ^ (1 << i)] for i, k in selected}
        if any(t.welfare() > 0 for t in without.values()):
            continue
        minimal.append({
            "design": [k for i, k in selected],
            "cost": sum(COST[k] for i, k in selected),
            "n_tables": count[m],
            "lower": lower[m].welfare(),
            "min_table": lower[m]._asdict(),
            "deletion_witnesses": {
                k: {"welfare": t.welfare(), "table": t._asdict()}
                for k, t in without.items()
            },
        })
    return {"target": target, "costs": COST, "n_designs": n,
            "n_strictly_certifying": sum(t.welfare() > 0 for t in lower),
            "minimal": sorted(minimal, key=lambda d: (d["cost"], d["design"]))}


def main():
    result = {"denominator": 100, "cost_denominator": 1,
              "scope": "100-case lattice only",
              "main": extrema(economies()),
              "no_incentives": extrema(economies(screen=False)),
              "perfect_badge": extrema(economies(badge_error=0)),
              "paired": extrema(economies(paired=True)),
              "ex_post": certify()}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
