"""Two-date evidence model of Sections 5 and 8 (own implementation, exact arithmetic).

Hidden profile z = (I, P, T): I selects the diagnostic technology (positive reading .38 / .62),
P the pilot technology (economy - / +), T the national return (R pays 2T-1, F pays 1-2T, per
unit of capacity). Archive: two pre-drawn refusal outcomes a1, a2, success probability
s(t) = (3+t)/8, used by an audit D_a at date 1 or 2.
A law is (p, t) with p a distribution over the 8 profiles. A mixture of laws is handled by
unnormalized masses over (law, z, a1, a2).
Offices: 'A' plain pilots, 'H' public pilots (reading accuracy r), 'AH' either at launch.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product

D = Fr(96, 100)
d_deliv = Fr(3, 4)
r1, r0, delta = Fr(8, 10), Fr(4, 10), Fr(1, 2)
SIG = {0: [(Fr(33, 100), Fr(7, 100)), (Fr(26, 100), Fr(9, 100)), (Fr(11, 100), Fr(14, 100))],
       1: [(Fr(65, 100), Fr(5, 100)), (Fr(4, 100), Fr(4, 100)), (Fr(1, 100), Fr(21, 100))]}
TO = {'M': Fr(9, 10), 'N': Fr(8, 10), 'X': Fr(65, 100), 'G': Fr(1), 'B': Fr(1, 2), 'U': Fr(85, 100)}
FDUE = {'g': Fr(20, 17), 'b': Fr(10, 17), 'u': Fr(1)}
PROFILES = list(product((0, 1), repeat=3))  # (I, P, T)


def vote(q, sigma=Fr(0)):
    if 2 * q - Fr(6, 5) + sigma >= max(q - Fr(9, 20), 0):
        return 'A'
    if q - Fr(9, 20) >= 0:
        return 'M'
    return 'N'


@lru_cache(maxsize=None)
def pilot_kernel(theta, proc, r=Fr(8, 10), fee=Fr(8, 100)):
    """Return (flow, {(record, label): (prob, factor)}, {label: due law {y: prob}})."""
    labels = [None] if proc == 'plain' else [0, 1]
    g, l, m, n = ({y: Fr(0) for y in labels} for _ in range(4))
    for c1, c0 in SIG[theta]:
        for y in labels:
            if y is None:
                a1, a0 = c1, c0
            else:
                a1 = c1 * (r if y == 1 else 1 - r)
                a0 = c0 * (r if y == 0 else 1 - r)
            if a1 + a0 == 0:
                continue
            v = vote(a1 / (a1 + a0))
            if v == 'A':
                g[y] += a1; l[y] += a0
            elif v == 'M':
                m[y] += a1 + a0
            else:
                n[y] += a1 + a0
    flow = Fr(20, 100) * d_deliv * (sum(g.values()) - 2 * sum(l.values())) - fee
    rec, due = {}, {}
    for y in labels:
        A1, A0 = d_deliv * g[y], d_deliv * l[y]
        rec[('M', y)] = m[y]
        rec[('N', y)] = n[y]
        rec[('X', y)] = (1 - d_deliv) * (g[y] + l[y])
        rec[('G', y)] = A1 * r1 * (1 - delta)
        rec[('B', y)] = A0 * r0 * (1 - delta)
        U = A1 * (1 - r1 * (1 - delta)) + A0 * (1 - r0 * (1 - delta))
        rec[('U', y)] = U
        if U:
            due[y] = {'g': A1 * r1 * delta / U, 'b': A0 * r0 * delta / U,
                      'u': (A1 * (1 - r1) + A0 * (1 - r0)) / U}
    return flow, rec, due


class Law:
    def __init__(self, p, t):
        self.p = {z: Fr(v) for z, v in p.items()}
        self.t = Fr(t)
        self.s = (3 + self.t) / 8


def hidden(laws, weights):
    states, mass = [], []
    for li, (law, w) in enumerate(zip(laws, weights)):
        for z in PROFILES:
            for a1 in (0, 1):
                for a2 in (0, 1):
                    pz = law.p.get(z, Fr(0))
                    states.append((li, z, a1, a2))
                    mass.append(Fr(w) * pz * (law.s if a1 else 1 - law.s) * (law.s if a2 else 1 - law.s))
    return states, tuple(mass)


class Game:
    def __init__(self, laws, weights, office='A', r=Fr(8, 10), dates=2, vouchers=2,
                 setup=Fr(0), diag=(Fr(38, 100), Fr(62, 100)), allow_audit=True, allow_pilot=True,
                 public_fee_extra=Fr(0)):
        self.laws = laws
        self.states, self.init = hidden(laws, weights)
        self.office = office
        self.r = Fr(r)
        self.dates, self.vouchers = dates, vouchers
        self.setup = Fr(setup)
        self.diag = diag
        self.allow_audit, self.allow_pilot = allow_audit, allow_pilot
        self.pfe = public_fee_extra
        self.procs = {'A': ['plain'], 'H': ['public'], 'AH': ['plain', 'public']}[office]


def terminal(g, x, k):
    vR = sum(xi * (2 * z[2] - 1) for (li, z, a1, a2), xi in zip(g.states, x))
    return k * max(Fr(0), vR, -vR), ('R' if vR > 0 else 'F' if vR < 0 else 'O')


def actions(g, h, b, j, pend):
    acts = []
    if h == 0:
        return acts
    if pend is not None:
        acts.append(('W',))
    if b > 0:
        if g.allow_audit:
            acts.append(('Da',))
        acts.append(('L',))
        if j and g.allow_pilot and pend is None:
            for pr in g.procs:
                acts.append(('P', pr))
    return acts


def branches(g, a, x, h, b, j, k, pend):
    """List of (record, child masses, flow*mass-weighted, child state)."""
    date = g.dates - h + 1
    nS = len(g.states)
    # due record law for pending item
    if pend is not None:
        proc, y = pend
        dues = []
        for rec_y in ('g', 'b', 'u'):
            lik = []
            for (li, z, a1, a2) in g.states:
                _, _, due = pilot_kernel(z[1], proc, g.r)
                lik.append(due.get(y, {}).get(rec_y, Fr(0)))
            dues.append((rec_y, tuple(lik), FDUE[rec_y]))
    else:
        dues = [(None, tuple([Fr(1)] * nS), Fr(1))]
    out = []
    if a[0] == 'W':
        new = [(('W',), tuple([Fr(1)] * nS), Fr(1), [Fr(0)] * nS, None, 0, 0)]
    elif a[0] == 'Da':
        new = []
        for o in (1, 0):
            lik = tuple(((a1 if date == 1 else a2) == o) * Fr(1) for (li, z, a1, a2) in g.states)
            new.append((('Da', o), lik, Fr(1), [Fr(-1, 100)] * nS, None, 1, 0))
    elif a[0] == 'L':
        new = []
        for o in (1, 0):
            lik = tuple((g.diag[z[0]] if o else 1 - g.diag[z[0]]) for (li, z, a1, a2) in g.states)
            new.append((('L', o), lik, Fr(1), [Fr(-5, 100)] * nS, None, 1, 0))
    else:
        proc = a[1]
        fee = Fr(8, 100) + (g.pfe if proc == 'public' else 0)
        recs = {}
        flows = []
        for (li, z, a1, a2) in g.states:
            flow, rec, due = pilot_kernel(z[1], proc, g.r, fee)
            flows.append(flow)
        keys = set()
        for th in (0, 1):
            keys |= set(pilot_kernel(th, proc, g.r, fee)[1].keys())
        new = []
        for key in sorted(keys, key=str):
            lik = tuple(pilot_kernel(z[1], proc, g.r, fee)[1].get(key, Fr(0)) for (li, z, a1, a2) in g.states)
            npend = (proc, key[1]) if key[0] == 'U' else None
            new.append((('P', proc) + key, lik, TO[key[0]], flows, npend, 1, 1))
    for (rec, lik, fac, flows, npend, dv, dj) in new:
        for (dy, dlik, dfac) in dues:
            xo = tuple(xi * l1 * l2 for xi, l1, l2 in zip(x, lik, dlik))
            if not any(xo):
                continue
            flowmass = sum(xo_i * f for xo_i, f in zip(xo, flows))
            child = (xo, h - 1, b - dv, j - dj, k * D * fac * dfac, npend)
            out.append(((rec, dy), xo, flowmass, child))
    return out


def solve(g, root=None, policy_out=None):
    @lru_cache(maxsize=None)
    def V(x, h, b, j, k, pend):
        best = (terminal(g, x, k)[0], ('stop',))
        for a in actions(g, h, b, j, pend):
            tot = Fr(0)
            for rec, xo, fm, child in branches(g, a, x, h, b, j, k, pend):
                tot += fm + V(*child)[0]
            if tot > best[0]:
                best = (tot, a)
        return best
    s0 = (g.init, g.dates, g.vouchers, 1, Fr(1), None)
    if root is None:
        val = V(*s0)[0]
    elif root == ('stop',):
        val = terminal(g, g.init, Fr(1))[0]
    else:
        val = sum((fm + V(*child)[0] for rec, xo, fm, child in branches(g, root, *s0)), Fr(0))
    if policy_out is not None:
        def walk(state, path, forced=None):
            a = forced if forced is not None else V(*state)[1]
            if a == ('stop',):
                policy_out[path] = ('file', terminal(g, state[0], state[4])[1])
                return
            policy_out[path] = a
            for rec, xo, fm, child in branches(g, a, *state):
                walk(child, path + (rec,))
        walk(s0, (), root)
    return val - g.setup * sum(g.init)


def evaluate(g, pol):
    """Value of a fixed policy (path -> action or ('file', R/F/O)). Missing paths: optimal stop."""
    def go(state, path):
        x, h, b, j, k, pend = state
        a = pol.get(path)
        if a is None:
            return terminal(g, x, k)[0]
        if a[0] == 'file':
            vR = sum(xi * (2 * z[2] - 1) for (li, z, a1, a2), xi in zip(g.states, x))
            return k * {'R': vR, 'F': -vR, 'O': Fr(0)}[a[1]]
        if a == ('stop',):
            return terminal(g, x, k)[0]
        return sum((fm + go(child, path + (rec,)) for rec, xo, fm, child in branches(g, a, *state)), Fr(0))
    return go((g.init, g.dates, g.vouchers, 1, Fr(1), None), ()) - g.setup * sum(g.init)


def two_economies(pi):
    """The original pair: economy - = profile 000 with t=0, economy + = 111 with t=1."""
    return [Law({(0, 0, 0): 1}, 0), Law({(1, 1, 1): 1}, 1)], [1 - Fr(pi), Fr(pi)]


def pilot_approved(theta, proc, r=Fr(8, 10)):
    """Approved masses (C=1, C=0) of a pilot."""
    labels = [None] if proc == 'plain' else [0, 1]
    g = l = Fr(0)
    for c1, c0 in SIG[theta]:
        for y in labels:
            a1 = c1 if y is None else c1 * (r if y == 1 else 1 - r)
            a0 = c0 if y is None else c0 * (r if y == 0 else 1 - r)
            if a1 + a0 and vote(a1 / (a1 + a0)) == 'A':
                g += a1; l += a0
    return g, l


def incidence(g, pol):
    """Household accounts of a fixed plan (Section 8.8 table). Dynamic units (.05 original)."""
    acc = dict(elig=Fr(0), other=Fr(0), treas=Fr(0), adopt=Fr(0), cover=Fr(0))

    def go(state, path):
        x, h, b, j, k, pend = state
        a = pol.get(path)
        if a is None or a == ('stop',) or a[0] == 'file':
            fil = terminal(g, x, k)[1] if (a is None or a == ('stop',)) else a[1]
            for (li, z, a1, a2), xi in zip(g.states, x):
                if not xi:
                    continue
                T = z[2]
                r_ = k if fil == 'R' else 0
                f_ = k if fil == 'F' else 0
                hh = (Fr(20, 100) if T == 1 else Fr(25, 100)) * r_
                dd = (Fr(5, 100) if T == 1 else Fr(15, 100)) * f_
                ad = Fr(8, 10) * r_ + dd
                P = 3 * (Fr(7, 10) * r_ - hh + dd) + hh
                N = Fr(1, 10) * r_ + hh
                acc['elig'] += xi * 20 * (P - 2 * ad)
                acc['other'] += xi * 20 * (N - 2 * ad)
                acc['treas'] += xi * (20 * (4 * ad - P - N) - (r_ + 2 * f_))
                acc['adopt'] += xi * ad
                acc['cover'] += xi * P / 3
            return
        if a[0] in ('Da', 'L'):
            fee = Fr(1, 100) if a[0] == 'Da' else Fr(5, 100)
            acc['treas'] -= fee * sum(x)
        if a[0] == 'P':
            proc = a[1]
            for (li, z, a1, a2), xi in zip(g.states, x):
                ga, la = pilot_approved(z[1], proc, g.r)
                acc['elig'] += xi * Fr(20, 100) * d_deliv * (ga - 2 * la)
                acc['other'] += xi * Fr(20, 100) * d_deliv * (-2 * ga - la)
                acc['treas'] += xi * (Fr(20, 100) * d_deliv * (ga + 3 * la) - Fr(8, 100))
        for rec, xo, fm, child in branches(g, a, *state):
            go(child, path + (rec,))
    go((g.init, g.dates, g.vouchers, 1, Fr(1), None), ())
    acc['net'] = 2 * acc['elig'] + acc['other'] + acc['treas']
    return acc
