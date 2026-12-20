"""Exact screening checks for direct and publicly reviewed fixed proposals.

Standalone, Python standard library only. All inputs here are synthetic.
The proposal is chosen before the new official sees the signal. A ministry
can abstain. A tie in the official's political payoff is resolved by approval.
"""
from fractions import Fraction as F
import json

TAU = F(7, 10)
Q0 = F(3, 4)


def count_table(d=F(19, 20), n=None):
    """Conditional signal masses in (correct, mistaken) order.

    None gives the four-cell example, n gives the family with n omitted
    cells at q=3/4. d=1 gives the same gain with full execution on approval.
    """
    assert d in (F(19, 20), F(1))
    strong = F(7, 10), F(1, 10)
    common = d-F(9, 10), d-F(8, 10)
    if n is None:
        middle = [(F(15, 100), F(50, 100)), (F(5, 100), F(20, 100))]
    else:
        assert n >= 1
        a = [F(1, 16)**i for i in range(n)]
        b = [F(1, 8)**i for i in range(n)]
        middle = [(x/(5*sum(a)), F(7, 10)*y/sum(b)) for x, y in zip(a, b)]
    fine = [(a/d, b/d) for a, b in [strong] + middle + [common]]
    coarse = [tuple(map(sum, zip(*fine[:-1]))), fine[-1]]
    assert tuple(map(sum, zip(*fine))) == (1, 1)
    return coarse, fine


def cutoff(cell, tau=TAU):
    a, b = cell
    return tau*b/(tau*b+(1-tau)*a)


def outcome(q, table, d, tau=TAU):
    """Directly update political beliefs before computing social payoffs."""
    yes = []
    for a, b in table:
        p = q*a/(q*a+(1-q)*b)
        if p >= tau:
            yes.append((a, b))
    rates = tuple(d * sum((x[i] for x in yes), F(0)) for i in [0, 1])
    good, bad = q * rates[0], (1-q)*rates[1]
    v = good-2*bad
    return dict(rates=rates, uptake=good+bad, gross=v, optimal=max(F(0), v))


def gap(q, coarse, fine, d, tau=TAU):
    return outcome(q, fine, d, tau)['optimal'] - outcome(q, coarse, d, tau)['optimal']


def four_gap(q):
    if q < F(1, 4):
        return F(0)
    if q < F(56, 83):
        return F(9, 10)*q-F(1, 5)
    if q < F(70, 79):
        return (7-8*q)/5
    if q < F(28, 31):
        return F(2, 5)-F(9, 20)*q
    return F(0)


def check():
    out = {}
    for d in (F(19, 20), F(1)):
        coarse, fine = count_table(d)
        a = outcome(Q0, coarse, d)
        h = outcome(Q0, fine, d)
        assert (a['rates'], a['uptake'], a['optimal']) == ((F('.9'), F('.8')), F('.875'), F('.275'))
        assert (h['rates'], h['uptake'], h['optimal']) == ((F('.7'), F('.1')), F('.55'), F('.475'))
        common = F(7, 8) if d == F(19,20) else F(14,17)
        assert list(map(cutoff, coarse)) == [F(56,83), common]
        assert list(map(cutoff, fine)) == [F(1,4), F(70,79), F(28,31), common]
        pts = sorted({F(0), F(1), F(7,8), F(8,9)} |
                     {cutoff(c,t) for c in coarse+fine for t in [TAU,F(2,3)]})
        for l,r in zip(pts, pts[1:]):
            # Two interior points suffice to identify affine pieces.
            for q in [l, (2*l+r)/3, (l+2*r)/3, r]:
                assert gap(q,coarse,fine,d) == four_gap(q)
                assert gap(q,coarse,fine,d,F(2,3)) >= 0
        out[str(d)] = dict(plain=a, reviewed=h, conditional_laws=[coarse, fine],
                           direct_thresholds=list(map(cutoff,coarse)),
                           reviewed_thresholds=list(map(cutoff,fine)))
    d = F(19,20)
    coarse, fine = count_table(d)
    q = F(71,80)
    # A filed proposal precedes either private, public or binding
    # review. Only the strong signal is sufficient for endorsement.
    values = [outcome(q, t, d)['optimal'] for t in (coarse, fine, [fine[0]])]
    assert values == [F('.629375'),F('.630000'),F('.598750')]
    out['endorsement'] = dict(q=q, invisible=values[0], public=values[1], binding=values[2])
    family = {}
    for n in [1, 2, 3, 5, 10, 20]:
        coarse, fine = count_table(d,n)
        assert gap(Q0,coarse,fine,d)==F(1,5)
        cells = fine[1:-1]
        u = [cutoff(tuple(map(sum,zip(*cells[i:]))), F(2,3)) for i in range(n)]
        s = list(map(cutoff, cells))
        assert u[0]==F(7,8)
        for i in range(n):
            prev = s[i-1] if i else Q0
            assert prev < u[i] < s[i]
            assert gap((prev+u[i])/2,coarse,fine,d)>0
            assert gap(u[i],coarse,fine,d)==0
            assert gap((u[i]+s[i])/2,coarse,fine,d)<0
            assert gap(s[i],coarse,fine,d)>=0
        assert gap(s[-1],coarse,fine,d)==0
        # Give the official n+1 labels and a reviewer only one bit.
        # Each label i has two children. The common L is unsplit.
        strong_split = [(b,b/7) for _,b in cells]
        assert tuple(map(sum, zip(*strong_split))) == fine[0]
        plain_bit = [(a+x, b+y) for (a,b),(x,y) in zip(cells, strong_split)] + [fine[-1]]
        public_bit = cells + strong_split + [fine[-1]]
        assert all(cutoff(c)<Q0 for c in plain_bit[:-1])
        assert all(cutoff(c)==F(1,4) for c in strong_split)
        for q in [Q0, *u, *s, F(1)]:
            assert outcome(q,plain_bit,d)==outcome(q,coarse,d)
            assert outcome(q,public_bit,d)==outcome(q,fine,d)
        family[n] = dict(roots=u, approval_thresholds=s, strict_sign_reversals=2*n-1)
    out['family'] = family
    return out


if __name__ == '__main__':
    print(json.dumps(check(), indent=2, default=str))
