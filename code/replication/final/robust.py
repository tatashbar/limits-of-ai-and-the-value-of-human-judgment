"""Independent rational audit of Section 8 and Appendix D. Run with python3 -B.

Inputs are proposed plans, adverse laws and claimed numbers, with no solver,
derived kernels or project imports. Late labels stay hidden until the next
observation. Calculus with exact radical comparisons replaces subdivision.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json

DATA = Path(__file__).resolve().parents[1] / 'r2' / 'results'
Z = tuple(format(i, '03b') for i in range(8))
H, D, L = Q(1, 2), Q('.96'), Q('1.492')
OFFICES = {'A': ('plain',), 'H': ('public',), 'AH': ('plain', 'public')}
TERMINAL = {'R': 1, 'F': -1, 'O': 0}
FACTORS = dict(M=Q('.90'), N=Q('.80'), X=Q('.65'), G=Q(1), B=H, U=Q('.85'))
DUE = {'': Q(1), 'g': Q(20, 17), 'b': Q(10, 17), 'u': Q(1)}


@lru_cache(None)
def pilot(action, bit):
    """Represent a late outcome as a hidden component of the launch atom."""
    cells = (((33, 7), (26, 9), (11, 14)), ((65, 5), (4, 4), (1, 21)))[int(bit)]
    out = defaultdict(Q)
    flow = -Q('.08')
    for good, bad in cells:
        for y in ([None] if action == 'plain' else [0, 1]):
            g = Q(good, 100) * (1 if y is None else Q(1 + 3*y, 5))
            b = Q(bad, 100) * (1 if y is None else Q(4 - 3*y, 5))
            suffix = '' if y is None else '/' + str(y)
            rewards = (2*g - Q(6, 5)*(g+b), g - Q(9, 20)*(g+b), Q(0))
            vote = 'AMN'[rewards.index(max(rewards))]
            if vote != 'A':
                out[vote + suffix, ''] += g + b
                continue
            out['X' + suffix, ''] += (g+b)/4
            for mass, payoff, label, verify in [(g, 1, 'G', Q('.8')), (b, -2, 'B', Q('.4'))]:
                paid = 3*mass/4
                flow += Q('.2')*paid*payoff
                out[label + suffix, ''] += paid*verify/2
                out['U' + suffix, label.lower()] += paid*verify/2
                out['U' + suffix, 'u'] += paid*(1-verify)
    assert sum(out.values()) == 1
    return flow, tuple((o, p, FACTORS[o[0]], late) for (o, late), p in out.items())


@lru_cache(None)
def experiment(action, t, z):
    if action in OFFICES['AH']:
        return pilot(action, z[1])
    if action == 'W':
        return Q(0), (('wait', Q(1), Q(1), ''),)
    cost, s = (Q('.01'), (3+t)/8) if action == 'D' else (Q('.05'), Q(19+12*int(z[0]), 50))
    return -cost, tuple((action.lower()+k, p, Q(1), '') for k, p in [('+', s), ('-', 1-s)])


def values(office, rows, tree=None, launch=True, dates=2, capacity=Q(1)):
    # rows are (mass, archive parameter, profile, hidden pending label).
    signed = capacity * sum(w * (2*int(z[-1])-1) for w, t, z, late in rows)
    if isinstance(tree, str):
        return {tree: TERMINAL[tree]*signed}
    ans = {a: v*signed for a, v in TERMINAL.items()} if tree is None else {}
    if not dates:
        assert tree is None
        return ans
    pending = bool(rows[0][-1])
    assert all(bool(row[-1]) == pending for row in rows)
    legal = ('D', 'L') + (OFFICES[office] if launch else ()) + (('W',) if pending else ())
    if tree is not None:
        assert len(tree) == 1 and next(iter(tree)) in legal
        legal = tuple(tree)
    for a in legal:
        nxt, caps = defaultdict(list), {}
        value = Q(0)
        for mass, t, z, late in rows:
            flow, atoms = experiment(a, t, z)
            value += mass*flow
            for o, w, mult, new_late in atoms:
                record = o + (':' + late if pending else '')
                k = capacity * D * mult * DUE[late]
                assert k == caps.setdefault(record, k) and 0 <= k <= D**(3-dates)
                nxt[record].append((mass*w, t, z, new_late))
        assert sum(row[0] for group in nxt.values() for row in group) == sum(row[0] for row in rows)
        for o, group in nxt.items():
            continuation = None if tree is None else tree[a][o]
            assert tree is None or continuation is not None
            value += max(values(office, group, continuation,
                                launch and a not in OFFICES['AH'], dates-1, caps[o]).values())
        ans[a] = value
    return ans


def states(p, t, weight=Q(1)):
    assert sum(map(Q, p.values())) == 1 and all(Q(v) >= 0 and z in Z for z, v in p.items())
    return [(Q(w)*weight, t, z, '') for z, w in p.items() if Q(w)]


def dual(row, eta):
    rows = []
    for point in row['adverse']:
        t, p = Q(point['t']), point['p']
        assert t in (0, 1) and Q(point['weight']) > 0
        margins = [sum(Q(w)*int(z[i]) for z, w in p.items()) for i in range(3)]
        assert margins[2] == t and max(abs(m-t) for m in margins) <= eta
        rows += states(p, t, Q(point['weight']))
    assert sum(r[0] for r in rows) == 1
    net = {j: max(values(j, rows).values()) - (Q(row['fee']) if j == 'AH' else 0)
           for j in row['best_net']}
    assert net == {j: Q(x) for j, x in row['best_net'].items()}
    assert Q(row['regret']) == 1-max(net.values())


@lru_cache(None)
def vertices(e):
    """Intersect the margin square with each one-, two- or three-point support."""
    xy = [(int(z[0])-int(z[2]), int(z[1])-int(z[2])) for z in Z]
    found = set()

    def offer(*pairs):
        if any(w < 0 for i, w in pairs):
            return
        p = tuple((i, w) for i, w in pairs if w)
        if all(abs(sum(xy[i][a]*w for i, w in p)) <= e for a in [0, 1]):
            found.add(p)
    for i in range(8):
        offer((i, Q(1)))
    for i, j in combinations(range(8), 2):
        for a, m in product([0, 1], [-e, e]):
            if xy[i][a] != xy[j][a]:
                u = (m-xy[i][a])/(xy[j][a]-xy[i][a])
                offer((i, 1-u), (j, u))
    for i, j, k in combinations(range(8), 3):
        x, y = xy[i]
        a, b = xy[j][0]-x, xy[j][1]-y
        c, d = xy[k][0]-x, xy[k][1]-y
        det = a*d-b*c
        if det:
            for m, n in product([-e, e], repeat=2):
                u = ((m-x)*d-(n-y)*c)/det
                v = (a*(n-y)-b*(m-x))/det
                offer((i, 1-u-v), (j, u), (k, v))
    return tuple(sorted(found))


def sign(x):
    return (x > 0) - (x < 0)


def minimum_sign(poly, left, right):
    """Sign of the minimum of d+ct+bt²+at³. Use the local minimum only."""
    d, c, b, a = poly
    boundary = min(sign(d+t*(c+t*(b+a*t))) for t in (left, right))
    if not a:
        if b > 0 and 2*b*left < -c < 2*b*right:
            return min(boundary, sign(4*b*d-c*c))
        return boundary
    disc = b*b-3*a*c
    if disc <= 0:
        return boundary

    def root_minus(t):
        # Sign of (-b + sqrt(disc))/(3a) - t, including a < 0.
        h = b+3*a*t
        return sign(a)*(1 if h < 0 else sign(disc-h*h))

    if root_minus(left) > 0 and root_minus(right) < 0:
        h = 27*a*a*d - 9*a*b*c + 2*b**3
        return min(boundary, -1 if h < 0 else sign(h*h-4*disc**3))
    return boundary


@lru_cache(None)
def profile_polynomials(plan_text):
    plans = json.loads(plan_text)
    result = []
    for z in Z:
        ys = [sum(Q(w)*max(values(j, [(Q(1), t, z, '')], tr).values())
                  for w, j, tr in plans) for t in [Q(0), H, Q(1)]]
        a = 2*(ys[0]-2*ys[1]+ys[2])
        result.append((ys[0], ys[2]-ys[0]-a, a))
    return result


def primal(row, eta, office=None):
    """Check all relevant chords and both sides of the reported floor interval."""
    plans = row['plans']
    assert sum(Q(w) for w, j, tr in plans) == 1
    assert all(Q(w) > 0 and (office is None or office == j) for w, j, tr in plans)
    share = sum(Q(w) for w, j, tr in plans if j == 'AH')
    cost, R = share*Q(row['fee']), Q(row['regret'])
    if 'slope' in row:
        assert share == Q(row['slope']) and R == Q(row['intercept']) + cost
        assert all(Q(a) == Q(b)+cost for a, b in zip(row['base_floor'], row['floor']))
    lo, hi = map(Q, row['floor'])
    assert lo <= hi <= lo+Q(1, 10**12)
    curves = profile_polynomials(json.dumps(plans, sort_keys=True))
    pairs = set()
    for p in vertices(eta):
        t = sum((w*(i % 2) for i, w in p), Q(0))
        c = tuple(sum(w*curves[i][a] for i, w in p) for a in range(3))
        pairs.add((t, c))
    lowest = min(c[0]+t*(c[1]+t*c[2])-cost for t, c in pairs)
    assert lowest >= lo
    assert all(c[0]+t*(c[1]+t*c[2])-cost+R >= 1-L*min(t, 1-t) for t, c in pairs)
    hit = lowest <= hi
    if any(c[1] or c[2] for t, c in pairs):
        for (l, v), (r, w) in combinations(sorted(pairs), 2):
            if l == r:
                continue
            # Interpolate the profile distributions while the archive t moves from l to r.
            diff = [(wj-vj)/(r-l) for vj, wj in zip(v, w)]
            d, c, b = [vj-l*sj for vj, sj in zip(v, diff)]
            d, c, b, a = d-cost, c+diff[0], b+diff[1], diff[2]
            assert minimum_sign((d-lo, c, b, a), l, r) >= 0
            hit |= minimum_sign((d-hi, c, b, a), l, r) <= 0
            if l < H:
                assert minimum_sign((d+R-1, c+L, b, a), l, min(H, r)) >= 0
            if r > H:
                assert minimum_sign((d+R-1+L, c-L, b, a), max(H, l), r) >= 0
    assert hit


def archive_game():
    """Check all 147 pure archive trees on both branches of the continuum."""
    def G(e):
        return 27648*e**3-39120*e**2-545278*e+234755

    def payoff(plan, s, y, k=Q(1)):
        if isinstance(plan, int):
            return k*plan*y
        return -Q('.01')+(1-s)*payoff(plan[0], s, y, k*D)+s*payoff(plan[1], s, y, k*D)

    def scaled_gap(plan, e, branch):
        u = (5-e)*(576*e+1849)/20000
        v = (e+4)*(2375-576*e)/20000
        N, p = (u+v, u) if branch == 0 else (Q(224), 123-24*e)
        target = (Q('.23')-Q('.24')*e)*N-Q('.24')*p
        return target-(N-p)*payoff(plan, (3+e)/8, -1)-p*payoff(plan, (4-e)/8, 1)

    def bernstein(ys):
        # Invert the quartic Bernstein evaluation matrix at the five quarter points.
        a, b, c, d, e = ys
        u, v, w = 256*b-81*a-e, 16*c-a-e, 256*d-a-81*e
        s, r = (u+w-18*v)/48, (u-w)/96
        return a, (s+r)/2, (v-4*s)/6, (s-r)/2, e

    terminal = [-1, 0, 1]
    last = terminal + list(product(terminal, repeat=2))
    plans = terminal + list(product(last, repeat=2))
    assert len(plans) == 147
    assert G(Q('.421')) > 0 > G(Q('.422'))
    # G is strictly decreasing throughout by its negative derivative.
    assert minimum_sign((545278, 78240, -82944, 0), Q(0), Q(11, 24)) > 0
    for branch, (a, b) in enumerate([(Q(0), Q('.422')), (Q('.421'), Q(11, 24))]):
        xs = [a+(b-a)*i/4 for i in range(5)]
        for plan in plans:
            # Degree <= 4 after clearing the prior denominator, by two draws.
            ys = [scaled_gap(plan, e, branch) for e in xs]
            if min(bernstein(ys)) < 0:
                # The only possible changes of sign coincide exactly with G=0.
                if branch == 0:
                    assert plan == 1 and all(v == G(e)/2000000 for e, v in zip(xs, ys))
                else:
                    assert plan == ((-1, 1), 1) and all(v == -G(e)/20000 for e, v in zip(xs, ys))
    # Independent continuous floor test on the two clipped lines m=t +/- lambda.
    data = json.loads((DATA/'archive.json').read_text())
    l, r = map(Q, data.pop('cut'))
    assert G(l) > 0 > G(r) and r-l < Q(1, 10**15)
    for key, row in data.items():
        lam = Q(key)
        lo, hi = map(Q, row['floor'])
        assert lo <= hi <= lo+Q(1, 10**12)
        plans = [(w, 'A', tree) for w, tree in row['lottery']]
        curves = profile_polynomials(json.dumps(plans, sort_keys=True))
        assert all(c == curves[i % 2] for i, c in enumerate(curves))
        hit = False
        cuts = sorted(set([Q(0), lam, 1-lam, Q(1)]))
        for delta in [-lam, lam]:
            for a, b in zip(cuts, cuts[1:]):
                mi = lambda t: min(Q(1), max(Q(0), t+delta))
                slope = (mi(b)-mi(a))/(b-a)
                constant = mi(a)-slope*a
                c = [*curves[0], Q(0)]
                for i, (minus, plus) in enumerate(zip(curves[0], curves[1])):
                    c[i] += constant*(plus-minus)
                    c[i+1] += slope*(plus-minus)
                assert minimum_sign((c[0]-lo, *c[1:]), a, b) >= 0
                hit |= minimum_sign((c[0]-hi, *c[1:]), a, b) <= 0
        assert hit
        mix = [item for w, t, law in row['adverse'] for item in states(law, Q(t), Q(w))]
        assert 1-max(values('AH', mix).values()) == Q(row['regret'])
    print('PASS 147 archive plans on each parameter branch, ten archive floors and dual responses')


def main():
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    archive_game()
    cert = json.loads((DATA/'certificates.json').read_text())
    strip = json.loads((DATA/'sensitivity.json').read_text())['strip']
    for a, flows in [('plain', ('-.0515', '.0025')), ('public', ('-.014', '.0049'))]:
        assert [pilot(a, s)[0] for s in '01'] == list(map(Q, flows))
    for i, row in enumerate(cert['reversal']):
        assert {z: Q(w) for z, w in row['p'].items()} == {z: Q(7 if z[i] == z[2] else 1, 32) for z in Z}
        rows = states(row['p'], H)
        act = values('AH', rows)
        assert act == {k: Q(v) for k, v in row['action_values'].items()}
        assert max(act.values()) == max(values('AH', rows, row['policy']).values())
    maxima = []
    for j, target in zip(OFFICES, ('.252376112', '.25217922128', '.25340451872')):
        all_values = {(x, y): max(values(j, states({x: H, y: H}, H)).values())
                      for x, y in product(Z[::2], Z[1::2])}
        assert max(all_values.values()) == Q(target) == all_values['000', '111'] == all_values['110', '001']
        maxima.append(max(all_values.values()))
        assert max(values(j, states({z: Q(1, 4) for z in ['000', '111', '110', '001']}, H)).values()) == 0
    print('PASS primitive votes, hidden receipts, two reversals, 48 balanced values and sign witnesses')
    for key, block in cert['profiles'].items():
        eta = Q(key)
        assert len(vertices(eta)) == block['vertices']
        for j, row in block['fixed'].items():
            assert set(row['best_net']) == {j} and Q(row['fee']) == 0
            dual(row, eta)
            primal(row, eta, j)
        lines = []
        for row in block['lottery']:
            primal(row, eta)
            lines.append((Q(row['intercept']), Q(row['slope'])))
        knots = [Q(0)] + [(a2-a)/(b-b2) for (a, b), (a2, b2) in zip(lines, lines[1:])] + [Q(1)]
        assert knots == sorted(set(knots)) == [Q(row['fee']) for row in block['dual']]
        for f, row in zip(knots, block['dual']):
            assert set(row['best_net']) == set(OFFICES)
            dual(row, eta)
            assert Q(row['regret']) == min(a+f*b for a, b in lines)
        # The full-game dual at f=1 is also a lower certificate for standalone lotteries.
        assert lines[-1] == (Q(block['fixed']['H']['regret']), 0)
        print('PASS fixed fees, lotteries, all floors and continuum inequalities at eta', key)
    assert len(strip) == 20
    for i, row in enumerate(strip):
        l, r = Q(i, 400), Q(i+1, 400)
        assert l == Q(row['low']) and r == Q(row['high'])
        assert [set(x['best_net']) for x in row['dual']] == [{'A'}, {'H'}]
        for x in row['dual']:
            dual(x, l)
        primal(row['primal'], r, 'AH')
        gap = min(Q(x['regret']) for x in row['dual']) - Q(row['primal']['regret'])
        assert gap == Q(row['margin']) and gap > Q('.00042834')
    print('PASS 20 closed fee intervals, minimum margin', min(Q(x['margin']) for x in strip))
    # The sign policy pays 1-2q-k. At share rho the benchmark dominates by
    # at most (1-rho)R+rho*k because B <= 1-2*(1-max(maxima))*q. At t=0,1
    # sign payoff is exactly 1-k, so every checked dual gives equality.
    rho = (2*(1-max(maxima))-L)/(2-L)
    assert rho == Q(1860879, 793750000)
    assert (1-rho)*L + 2*rho == 2*(1-max(maxima))
    R = Q(cert['profiles']['0']['dual'][0]['regret'])
    assert R == Q(1659473742108281, 2222099706250000)
    assert R-max(maxima) < H < R and (1-rho)*R + rho*H < R
    print('PASS randomized exact sign purchase through share', rho, 'price cutoff at zero margins and fees', R)

    # At zero fees and zero margins a sharper share is available. The baseline
    # policy ignores the archive. Its loss mixed with sign filing is convex on
    # each side of t=1/2, so test vertices plus all chord cuts at the midpoint.
    baseline = cert['profiles']['0']['lottery'][0]
    curves = profile_polynomials(json.dumps(baseline['plans'], sort_keys=True))
    assert all(b == c == 0 for a, b, c in curves)
    points = [(sum(w*(i % 2) for i, w in p), tuple(dict(p).get(i, Q(0)) for i in range(8)))
              for p in vertices(Q(0))]
    cut = set(points)
    for (a, v), (b, w) in product(points, repeat=2):
        if a < H < b:
            alpha = (b-H)/(b-a)
            cut.add((H, tuple(alpha*i+(1-alpha)*j for i, j in zip(v, w))))
    caps = {}
    for t, p in cut:
        B = max(values('AH', states(dict(zip(Z, p)), t)).values())
        J = sum(w*c[0] for w, c in zip(p, curves))
        slack, erosion = R-B+J, R+J-abs(2*t-1)
        assert slack >= 0
        if erosion > 0:
            caps[tuple(i for i, x in enumerate(p) if x)] = slack/erosion
    assert len(cut) == 11
    assert min(caps.values()) == caps[1, 6] == Q(139988236751338687, 421533290056406000)
    assert min(caps.values()) > Q('.30')
    print('PASS zero-margin baseline mixed with sign filing, maximum share on the endpoint bound', min(caps.values()))
    print('At price 1/2, buying with probability 3/10 gives regret', Q('.7')*R+Q('.15'))


if __name__ == '__main__':
    main()
