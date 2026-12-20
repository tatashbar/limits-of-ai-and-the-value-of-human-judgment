#!/usr/bin/env python3
"""Independent checks of the office comparisons, using only fractions and raw counts.

Run with python3 check_office8.py. The published boundaries serve as candidate
partitions. Exact tests of the affine pieces also exclude omitted interior kinks.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O so arithmetic checks are enabled.")

H, R, D = F(1, 2), F(4, 5), F(24, 25)
A = F(".252376112")
COUNTS = (((33, 7), (26, 9), (11, 14)), ((65, 5), (4, 4), (1, 21)))
TESTS = {"audit": (F(".01"), (F(3, 8), H)), "L": (F(".05"), (F(".38"), F(".62")))}
FACTORS = dict(zip("MNXGBU", map(F, (".9", ".8", ".65", "1", ".5", ".85"))))
ALL = ("plain", "private", "public", "binding", "sponsor")
OFFICES = (("plain",), ("public",), ("plain", "public"))


def flips():
    """T4. Construct effective masses and count actual changes, ignoring ties."""
    def fixed(q, rows):
        cells = [(g, b) for g, b in rows if 3*q*g >= 7*(1-q)*b]
        good = q*sum(g for g, b in cells)/20
        bad = (1-q)*sum(b for g, b in cells)/20
        return (good+bad, good-2*bad)
    direct = [(18, 16), (1, 3)]
    public = [(14, 2), (3, 10), (1, 4), (1, 3)]
    assert fixed(F(3, 4), direct) == (F(".875"), F(".275"))
    assert fixed(F(3, 4), public) == (F(".55"), F(".475"))
    assert [fixed(F(71, 80), arr)[1] for arr in (direct, public, public[:1])] == [
        F(".629375"), F(".630000"), F(".598750")]
    for n in range(1, 33):
        b = [F(7, 10) * 8**i / sum(8**j for j in range(n)) for i in reversed(range(n))]
        a = [F(1, 5) * 16**i / sum(16**j for j in range(n)) for i in reversed(range(n))]
        assert (sum(a)+sum(b), sum(b)*F(8, 7)) == (F(".90"), F(".8"))
        assert (sum(b), sum(b)/7) == (F(".70"), F(".1"))
        cuts = {F(3, 4), F(1), F(7, 8)}
        for i, (g, l) in enumerate(zip(a, b)):
            assert (g+l)/(l+l/7) > F(7, 9) > g/l
            cuts.add(7*l/(7*l+3*g))
            cuts.add(2*sum(b[i:])/(sum(a[i:])+2*sum(b[i:])))
        points = sorted(cuts)
        signs = []
        for q in sorted(cuts | {(u+v)/2 for u, v in zip(points, points[1:])}):
            gain = sum(2*(1-q)*l-q*g for g, l in zip(a, b) if 3*q*g < 7*(1-q)*l)
            if gain:
                signs.append(gain > 0)
        assert sum(x != y for x, y in zip(signs, signs[1:])) == 2*n-1


def vote(g, b):
    return "A" if g >= 3*b else "M" if 11*g >= 9*b else "N"


@lru_cache(None)
def kernel(mode, r, rule, perturb=0):
    """Joint immediate and delayed leaves. 'rule' fixes votes for one-sided limits."""
    leaves = defaultdict(lambda: [0, 0])
    scores = []
    for w, rows in enumerate(COUNTS):
        field, rating, approval, recorded, refused_good = -F(".08"), 0, 0, 0, 0
        for i, (g, b) in enumerate(rows):
            for y in (0, 1):
                # A balanced within-world swap for the calibration counterexample.
                shift = (perturb * (1-2*y) * (i*2-1)) if w == 0 and i < 2 else 0
                good = F(g, 100)*(r if y else 1-r) + shift
                bad = F(b, 100)*(1-r if y else r) - shift
                assert min(good, bad) >= 0
                if mode in ("public", "binding"):
                    v = vote(g*(rule if y else 1-rule)+100*shift,
                             b*(1-rule if y else rule)-100*shift)
                    if mode == "binding" and not y:
                        v = "N"
                else:
                    v = "A" if mode == "sponsor" else vote(g, b)
                if (v == "A") == bool(y):
                    rating += good+bad
                label = y if mode in ("private", "public", "binding") else None
                if v == "N":
                    refused_good += good
                    if mode == "early":
                        label = y
                if v != "A":
                    due = y if mode == "late" and v == "N" else None
                    leaves[(v, label, due)][w] += good+bad
                    continue
                approval += good+bad
                field += F(".15")*(good-2*bad)
                recorded += F(".30")*(good-bad)
                leaves[("X", label, None)][w] += (good+bad)/4
                for outcome, mass, verify in [("G", good, R), ("B", bad, F(".4"))]:
                    paid = F(3, 4)*mass
                    leaves[(outcome, label, None)][w] += paid*verify/2
                    leaves[("U", label, outcome)][w] += paid*verify/2
                    leaves[("U", label, "lost")][w] += paid*(1-verify)
        scores.append((field, rating, approval, recorded, refused_good))
        assert sum(p[w] for p in leaves.values()) == 1
    return dict(leaves), scores


def mul(x, y):
    return (x[0]*y[0], x[1]*y[1])


def stop(x):
    return abs(x[0]-x[1])


def split(x, probs):
    y = mul(x, probs)
    return y, (x[0]-y[0], x[1]-y[1])


def continue_value(x, k, future):
    """Immediate stopping or one more date. 'future' uses joint masses, no divisions."""
    choices = [k*stop(x)]
    if future is None:
        future = [(x, 1)]
    else:
        choices.append(k*D*sum(f*stop(z) for z, f in future))
    for cost, probs in TESTS.values():
        choices.append(-cost*sum(x)+k*D*sum(f*sum(map(stop, split(z, probs))) for z, f in future))
    return max(choices)


@lru_cache(None)
def launch(x, mode, r, rule, t):
    leaves, worlds = kernel(mode, r, rule)
    wh, rating, appr, rec, _ = [sum(mul(x, z)) for z in zip(*worlds)]
    groups = defaultdict(list)
    for (record, label, due), probs in leaves.items():
        factor = {"G": F(20, 17), "B": F(10, 17)}.get(due, 1)
        groups[record, label].append((mul(x, probs), factor))
    for (record, label), future in groups.items():
        p = tuple(sum(z) for z in zip(*(v for v, f in future)))
        k = D**(1+t)*FACTORS[record]
        pending = record == "U" or (mode == "late" and record == "N")
        wh += k*stop(p) if t else continue_value(p, k, future if pending else None)
    return wh, D**t*rating, D**t*appr, D**t*rec


def menus(modes, p=H, r=R, rule=None, fee=0):
    """Keep all proxy-relevant plans, optimizing welfare after the only pilot."""
    rule = r if rule is None else rule
    x = (1-p, p)

    def submit(z, mode, t):
        w, *scores = launch(z, mode, r, rule, t)
        return (w-(fee*sum(z) if mode == "public" else 0), *scores)

    plans = {"stop": (stop(x), 0, 0, 0)}
    plans.update({mode: submit(x, mode, 0) for mode in modes})
    for name, (cost, probs) in TESTS.items():
        branches = []
        for z in split(x, probs):
            b = {"skip": (continue_value(z, D, None), 0, 0, 0)}
            b.update({mode: submit(z, mode, 1) for mode in modes})
            branches.append(b)
        for i, j in product(*branches):
            w, *scores = map(sum, zip(branches[0][i], branches[1][j]))
            plans[(name, i, j)] = (w-cost, *scores)
    return plans


def value(*args, **kwargs):
    return max(menus(*args, **kwargs).values())[0]


def compare(x, y):
    return (x > y) - (x < y)


def fee_cells():
    """T8-9. Each competing surface is convex. Vertex and interior equality suffice."""
    l, u, c = F(42, 53), F(13, 16), F(27887229, 34591222)
    def P(r):
        return F(".4624901416")-F(".2628886504")*r
    def T(r):
        return F(".3509891184")-F(".1660378656")*r
    def J(r):
        return F(".3862348112")-F(".1660378656")*r
    floor, top = F(".1804"), F(".17")
    assert J(c) == A
    corners = {}
    for r in (l, u):
        assert P(r) < J(r) and T(r) < A
        corners[r] = [0, 2*(P(r)-T(r)), 2*(T(r)-floor), top]
        assert all(x < y for x, y in zip(corners[r], corners[r][1:]))
    for i in range(3):
        points = [(r, f) for r in (l, u) for f in corners[r][i:i+2]]
        points.append(tuple(sum(z)/4 for z in zip(*points)))
        for r, f in points:
            assert value(OFFICES[1], r=r, fee=f) == (P(r)-f, T(r)-f/2, floor)[i]
    h = 2*(J(l)-A)
    assert 0 < h < top
    for i, points in enumerate([[(l, 0), (l, h), (c, 0)],
                                [(l, h), (l, top), (u, top), (u, 0), (c, 0)]]):
        pts = [(r, F(f)) for r, f in points]
        pts.append(tuple(sum(z)/len(points) for z in zip(*pts)))
        for r, f in pts:
            assert value(OFFICES[2], r=r, fee=f) == (J(r)-f/2, A)[i]
    plans = menus(OFFICES[2])
    plain, public = (plans["L", m, m][0] for m in OFFICES[2])
    switched = plans["L", "plain", "public"][0]
    assert switched-max(plain, public) == F(".02195494368")
    assert A-max(plain, public) == F(".02092653696")
    assert switched-A == F(".00102840672")


def regions():
    """T10. Re-derive vote knots, solve on both sides and at all exact ties."""
    knots = {H, F(1)}
    for g, b in sum(COUNTS, ()):
        for a, c in ((9, 11), (3, 1)):
            x = F(a*b, a*b+c*g)
            knots.add(max(x, 1-x))
    a, b, c = F(132466823, 222824319), F(262642537, 328610813), F(27887229, 34591222)
    kinks = {F(2074736, 3167567), F(216600389, 236829371)}
    grid = sorted(knots | kinks | {a, b, c})
    assert len(knots) == 14
    def solve(r, rule):
        return tuple(value(m, r=r, rule=rule) for m in (OFFICES[1], OFFICES[2], ("binding",)))
    def signs(r):
        h, j, veto = solve(r, r)
        first = F(11, 20) < r < a
        assert compare(h, A) == (1 if first or F(11, 18) < r < b else
                                 0 if r < F(27, 53) or r in (a, b) else -1)
        assert compare(j, A) == int(first or F(11, 18) < r < c)
        assert compare(j, max(A, h)) == int(F(42, 53) <= r < c)
        assert veto == (F(".138324912")+F(".0612149856")*r
                        if F(3, 4) <= r < F(42, 53) else F(".1804")) < A
        return h
    sup = F(".38606565")
    assert all(signs(r) < sup for r in grid)
    assert signs(F(11, 18)) == F(74823971, 300000000)
    limits = {}
    slopes = {}
    for x, y in zip(grid, grid[1:]):
        m = (x+y)/2
        left, mid, right = [solve(r, m) for r in (x, m, y)]
        assert all(l+r == 2*t for l, t, r in zip(left, mid, right))
        assert signs(m) < sup
        assert compare(left[0], sup) == (0 if x == F(11, 18) else -1)
        assert right[0] < sup
        limits[x, "right"], limits[y, "left"] = left[0], right[0]
        slopes[x, "right"] = slopes[y, "left"] = (right[0]-left[0])/(y-x)
        # Neither competitor can cross A in the open segment.
        assert (left[0]-A)*(right[0]-A) >= 0
        for i in (0, 1):
            assert left[1] >= (A, left[0])[i] and right[1] >= (A, right[0])[i]
    for r in set(grid)-knots:
        assert (slopes[r, "left"] != slopes[r, "right"]) == (r in kinks)
    rounded = [
        (None, 252376, 252376), (252376, 201665, 201665), (201594, 247597, 247597),
        (240488, 240488, 260307), (249413, 249413, 386066), (338980, 358898, 358898),
        (349823, 349823, 296529), (292609, 254163, 254163), (248893, 248893, 180400),
        (180400, 180400, 219996), (195554, 195554, 180400), (180400, 180400, 180400),
        (180400, 180400, 180400), (180400, 180400, None)]
    for r, row in zip(sorted(knots), rounded):
        vals = [limits.get((r, "left")), signs(r), limits.get((r, "right"))]
        assert tuple(None if v is None else round(v*10**6) for v in vals) == row
    assert value(("private",), r=1) == F(".29867344")
    assert menus(OFFICES[1], r=1)["public"][0] == F(".165881792")


def priors():
    """T11 and Appendix C. Every claimed segment is checked against every action."""
    grid = list(map(F, """
    0 6318720/23277553 126973697/369458752 475/1157 3451070/8329301
    2150110/5021011 219876545/509262597 10273214/23058485 133/288
    146730983/316418478 8614147/18402632 747386750/1496004067
    178303605/355535953 183491/352426 7/12 706990/1192957 13906786/23351515
    182170/299017 6991775/11399013 1717979/2719624 236509/367574
    12560920/18539563 4605569/6608624 1""".split()))
    p0, p1, p2 = grid[1], grid[6], grid[12]
    def solve(p):
        a, h, j = [value(m, p=p) for m in OFFICES]
        assert compare(j, a) == int(p0 < p < p2)
        assert compare(j, max(a, h)) == int(p1 < p < p2)
        if p1 <= p <= p2:
            assert menus(OFFICES[2], p=p)["L", "plain", "public"][0] == j
        return a, h, j, j-max(a, h)
    rows = [solve(p) for p in grid]
    slopes = [set(), set(), set()]
    for i, (x, y) in enumerate(zip(grid, grid[1:])):
        assert x < y
        mid = solve((x+y)/2)
        for j, (l, m, r) in enumerate(zip(rows[i], mid, rows[i+1])):
            assert l+r == 2*m
            if j < 3:
                slopes[j].add((r-l)/(y-x))
    assert list(map(len, slopes)) == [10, 11, 12]
    assert [min(range(len(rows)), key=lambda i: rows[i][j]) for j in range(3)] == [9, 10, 12]
    assert max((row[3], p) for row, p in zip(rows, grid)) == (
        F(444615608777463, 57508225000000000), F(8614147, 18402632))
    assert 1-rows[12][2] == F(1659473742108281, 2222099706250000)
    mix = F(283324450, 355535953)
    for v, w in [(".3227275616", "-.01961536"), (".18408147584", ".524367584")]:
        assert mix*F(v)+(1-mix)*F(w) == rows[12][2]
    # Under the mixed route, enumerate the last filing after either diagnostic.
    for y, mode, z in [(1, "plain", F(".62")), (0, "public", F(".38"))]:
        leaves = kernel(mode, R, R)[0]
        switches = []
        for e, flag in {(e, f) for e, f, _ in leaves}:
            m = [sum(v[w] for (k, f, d), v in leaves.items() if (k, f) == (e, flag))
                 for w in (0, 1)]
            denom = (1-z)*m[0]+z*m[1]
            if denom and p1 < (cut := (1-z)*m[0]/denom) < p2:
                switches.append((e, flag, cut))
        assert switches == ([("B", None, F(133, 288))] if y else [])


def timing():
    """P5. Delayed refusal labels resolve only on consuming one more date."""
    for mode, i, j, b, m, c, n in [
        ("early", "3068485/4992433", "2876052/3167567",
         ".203280352", ".079878928", ".15726352", ".13056"),
        ("late", "385/563", "2233177/2644992",
         ".195605552", ".083017728", ".15987472", ".1253376"),
    ]:
        grid = [H, F(i), F(j), F(1)]
        assert A == F(b)+F(i)*F(m)
        assert F(b)+F(j)*F(m) == F(c)+F(j)*F(n)
        for x, y in zip(grid, grid[1:]):
            for r in (x, (x+y)/2, y):
                plans = menus((mode,), r=r)
                assert max(plans.values())[0] == plans[mode][0] == max(A, F(b)+F(m)*r, F(c)+F(n)*r)


def rewards():
    """T12 and P6. Compare entire strategies and check a calibration counterexample."""
    plans = menus(ALL)
    w = max(plans.values())[0]
    assert w == plans["private"][0] == F(".26966639712")
    for k, expected in [("L", ".26304814112"), ("audit", ".245713182")]:
        assert max(v[0] for name, v in plans.items() if name[0] == k) == F(expected)
    challenger = ("L", "private", "public")
    assert plans[challenger] == tuple(map(F, [".26304814112", ".7578624", ".600768", ".14658048"]))
    for i, (winner, denom, loss) in enumerate([
        ("binding", 7905041, ".12286848464"), ("sponsor", 3586641, ".20075190112"),
        ("public", 1512421, ".01748717584")], 1):
        s = max(v[i] for v in plans.values() if v[0] == w)
        cuts = {name: (w-v[0])/(w-v[0]+v[i]-s) for name, v in plans.items() if v[i] > s}
        assert min(cuts.values()) == cuts[challenger] == F(413641, denom)
        assert [k for k, v in plans.items() if v[i] == max(q[i] for q in plans.values())] == [winner]
        assert w-plans[winner][0] == F(loss)
        for world in (0, 1):
            score = {k: kernel(k, R, R)[1][world][i] for k in ALL}
            assert score[winner] == max(score.values()) > 0
    for mode, tv, actual, inverted in (
        ("private", ".339", ".060", ".06"), ("public", ".220", ".046", "-67/1500"),
        ("binding", ".05", ".144", None), ("sponsor", "0", "0", None)):
        leaves, scores = kernel(mode, R, R)
        immediate = defaultdict(lambda: [0, 0])
        for (e, y, d), probs in leaves.items():
            for w in (0, 1):
                immediate[e, y][w] += probs[w]
        assert sum(stop(p) for p in immediate.values())/2 == F(tv)
        assert sum(row[-1] for row in scores)/2 == F(actual)
        if inverted:
            n = sum(sum(v) for (e, y), v in immediate.items() if e == "N")/2
            ny = sum(immediate["N", 1])/2
            assert (ny-(1-R)*n)/(2*R-1) == F(inverted)
    leaves, worlds = kernel("public", R, R)
    swapped, others = kernel("public", R, R, F(".001"))
    assert leaves == swapped
    assert sum(alt[-1]-orig[-1] for orig, alt in zip(worlds, others))/2 == F(".0005")


if __name__ == "__main__":
    for check in (flips, fee_cells, regions, priors, timing, rewards):
        check()
    print("PASS  office comparisons, prior and accuracy regions, timing, rewards and selection")
