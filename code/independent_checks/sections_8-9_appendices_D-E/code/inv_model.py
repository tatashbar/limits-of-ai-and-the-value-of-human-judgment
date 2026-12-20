"""Investigation model of Section 9 and Appendix E (own implementation, exact arithmetic).

Hidden state: cause b in {0,1,2} and stale indicators (s1, s2) of the two file batches.
Remedies: R (cause 0), F (cause 1), R2 (cause 2). R2 must be prepared (G, screen label 2,
or an open reply naming 2). Filing value +1 for the matching remedy, -1 otherwise, times
capacity .96^t, t = dates used. Fees in points, 1 point = .01 dynamic units.
Switching specialist (file <-> field) costs one extra date and one point, plus one point if
the two findings disagree; feasibility requires fee + 2 points of reserve (unless exempted).
"""
from fractions import Fraction as Fr
from functools import lru_cache

D = Fr(96, 100)


def cells(q):
    """Response cells conditional on contact for verification probability q.
    Returns (decline, verified truth, provisional truth, provisional error)."""
    q = Fr(q)
    a, sanction = Fr(2, 10), Fr(6, 10) * q
    lie = a > sanction
    if lie:
        resp_t = Fr(8, 10) + a - sanction
        dec = Fr(3, 4) * Fr(2, 10) + Fr(1, 4) * (1 - resp_t)
        vt = q * (Fr(3, 4) * Fr(8, 10) + Fr(1, 4) * resp_t)
        pt = (1 - q) * Fr(3, 4) * Fr(8, 10)
        pe = (1 - q) * Fr(1, 4) * resp_t
    else:
        dec = Fr(2, 10)
        vt = q * Fr(8, 10)
        pt = (1 - q) * Fr(8, 10)
        pe = Fr(0)
    return dec, vt, pt, pe


class Model:
    def __init__(self, prior=(Fr(1, 3),) * 3, gamma=Fr(1, 4), rho=Fr(1), q_int=Fr(3, 4),
                 q_ord=Fr(1, 4), budget=10, T=3, office='AH', x_redraw=Fr(0),
                 gamma_by_cause=None, pool_nulls=False, exempt_null_reserve=False,
                 compulsory=False, handoff_dates=1, linkable=False):
        self.prior = [Fr(p) for p in prior]
        self.gamma = Fr(gamma)
        self.gbc = [Fr(g) for g in gamma_by_cause] if gamma_by_cause else [self.gamma] * 3
        self.rho = Fr(rho)
        self.cells = {False: cells(q_ord), True: cells(q_int)}
        self.budget, self.T = budget, T
        self.x = Fr(x_redraw)
        self.pool_nulls = pool_nulls
        self.exempt = exempt_null_reserve
        self.compulsory = compulsory
        self.hd = handoff_dates
        self.linkable = linkable
        fees = {'A': dict(G=1, S=2, Q=12, U=13), 'H': dict(G=1, S=10, Q=3, U=4),
                'AH': dict(G=1, S=2, Q=3, U=4)}
        self.fee = fees[office] if isinstance(office, str) else office
        # hidden states
        self.states = []
        init = []
        for b in range(3):
            g = self.gbc[b]
            for s1 in (0, 1):
                for s2 in (0, 1):
                    common = (g if s1 == s2 == 1 else (1 - g) if s1 == s2 == 0 else 0)
                    indep = (g if s1 else 1 - g) * (g if s2 else 1 - g)
                    pr = (1 - self.x) * common + self.x * indep
                    self.states.append((b, s1, s2))
                    init.append(self.prior[b] * pr)
        self.init = tuple(init)

    # ---- observation kernels: return list of (record, likelihood tuple over states)
    def screen(self, k):
        out = {}
        for z in range(3):
            lik = []
            for (b, s1, s2) in self.states:
                s = (s1, s2)[k]
                if self.linkable:
                    lik.append(Fr(1) if z == b else Fr(0))
                elif s:
                    lik.append(Fr(1) if z == 0 else Fr(0))
                else:
                    lik.append(Fr(7, 10) * (z == b) + Fr(1, 10))
            out[('S', z)] = tuple(lik)
        return out

    def contact(self, kind, i, intensive):
        dec, vt, pt, pe = self.cells[intensive]
        recs = {}

        def add(rec, idx, p):
            if rec not in recs:
                recs[rec] = [Fr(0)] * len(self.states)
            recs[rec][idx] += p
        for idx, (b, s1, s2) in enumerate(self.states):
            if kind == 'U':
                r = self.rho * (Fr(8, 10), Fr(7, 10), Fr(5, 10))[b]
            else:
                r = self.rho * (Fr(96, 100) if b == i else Fr(25, 100))
            nullc = 'null' if self.pool_nulls else 'nc'
            nullr = 'null' if self.pool_nulls else 'ref'
            add((kind, nullc), idx, 1 - r)
            add((kind, nullr), idx, r * dec)
            if kind == 'U':
                add(('U', b, 'v'), idx, r * vt)
                add(('U', b, 'p'), idx, r * pt)
                add(('U', (b + 1) % 3, 'p'), idx, r * pe)
            else:
                t = (b == i)
                add(('Q', t, 'v', i), idx, r * vt)
                add(('Q', t, 'p', i), idx, r * pt)
                add(('Q', not t, 'p', i), idx, r * pe)
        return {k: tuple(v) for k, v in recs.items() if any(v)}



def conflict(rep, z):
    """Disagreement between a field record and a file label z."""
    if rep[1] in ('nc', 'ref', 'null'):
        return 0
    if rep[0] == 'U':
        return 1 if rep[1] != z else 0
    ans, i = rep[1], rep[3]
    return 1 if ans != (z == i) else 0


def solve(m, root=None, stats=None, trace=None):
    """Optimal value. root: force the first action. stats: if a dict, collect the
    distribution of terminal outcomes of the optimal policy (keyed by hidden state)."""
    nS = len(m.states)

    def stopval(x, t, prep):
        k = D ** t
        best, arg = Fr(0), 'O'
        for i in range(3):
            if prep[i]:
                val = sum((xi if b == i else -xi) for (b, _, _), xi in zip(m.states, x))
                if k * val > best:
                    best, arg = k * val, i
        return best, arg

    def actions(prep, screens, field, genused):
        acts = []
        if not prep[2] and not genused:
            acts.append(('G',))
        if screens < 2:
            acts.append(('S', screens))
        if not field:
            acts += [('U', None, False), ('U', None, True)]
            for i in range(3):
                if prep[i]:
                    acts += [('Q', i, False), ('Q', i, True)]
        return acts

    def expand(a, x, t, spent, prep, screens, field, last_spec, file_label, field_rep, genused, both):
        """Yield (rec, xo, mass, cost, child_state) for action a, or None if infeasible."""
        kind = a[0]
        spec = None if kind == 'G' else ('file' if kind == 'S' else 'field')
        fee = m.fee[kind] + (2 if (kind in 'QU' and a[2]) else 0)
        switch = spec is not None and last_spec is not None and spec != last_spec
        dates = 1 + (m.hd if switch else 0)
        if t + dates > m.T:
            return None
        reserve = fee + (2 if switch else 0)
        if switch and m.exempt and spec == 'file' and field_rep is not None and field_rep[1] in ('nc', 'ref', 'null'):
            reserve = fee + 1
        if reserve > m.budget - spent:
            return None
        if kind == 'G':
            kern = {('G',): tuple([Fr(1)] * nS)}
        elif kind == 'S':
            kern = m.screen(a[1])
        else:
            kern = m.contact(kind, a[1], a[2])
        out = []
        for rec, lik in kern.items():
            xo = tuple(xi * li for xi, li in zip(x, lik))
            mass = sum(xo)
            if not any(xo):
                continue
            cost = fee + (1 if switch else 0)
            nprep = list(prep)
            nfl, nfr = file_label, field_rep
            if kind == 'G':
                nprep[2] = True
            elif kind == 'S':
                z = rec[1]
                if z == 2:
                    nprep[2] = True
                nfl = z
                if switch and field_rep is not None:
                    cost += conflict(field_rep, z)
            else:
                nfr = rec
                if kind == 'U' and rec[1] == 2:
                    nprep[2] = True
                if switch and file_label is not None:
                    cost += conflict(rec, file_label)
            nboth = (both[0] or kind == 'S', both[1] or kind in 'QU')
            child = (xo, t + dates, spent + cost, tuple(nprep), screens + (kind == 'S'),
                     field or kind in 'QU', spec if spec else last_spec, nfl, nfr,
                     genused or kind == 'G', nboth)
            out.append((rec, xo, mass, cost, child))
        return out

    @lru_cache(maxsize=None)
    def V(x, t, spent, prep, screens, field, last_spec, file_label, field_rep, genused, both):
        cands = []
        if not (m.compulsory and both != (True, True)):
            cands.append((stopval(x, t, prep)[0], ('stop',)))
        for a in actions(prep, screens, field, genused):
            ex = expand(a, x, t, spent, prep, screens, field, last_spec, file_label, field_rep, genused, both)
            if ex is None:
                continue
            total = sum((V(*child)[0] - mass * Fr(cost, 100) for rec, xo, mass, cost, child in ex), Fr(0))
            cands.append((total, a))
        if not cands:
            return (Fr(-10 ** 9), ('none',))
        return max(cands, key=lambda c: c[0])

    s0 = (m.init, 0, 0, (True, True, False), 0, False, None, None, None, False, (False, False))
    if root is None:
        val = V(*s0)
    elif root == ('stop',):
        val = (stopval(m.init, 0, (True, True, False))[0], root)
    else:
        ex = expand(root, *s0)
        if ex is None:
            return None
        val = (sum((V(*child)[0] - mass * Fr(cost, 100) for rec, xo, mass, cost, child in ex), Fr(0)), root)
    if stats is not None or trace is not None:
        stats = {} if stats is None else stats
        # follow the optimal policy and record terminal outcomes per hidden state
        def walk(state, forced=None, path=()):
            x, t = state[0], state[1]
            a = forced if forced is not None else V(*state)[1]
            if a == ('stop',):
                _, arg = stopval(x, t, state[3])
                if trace is not None:
                    trace.append((path, 'file ' + str(arg), float(sum(x))))
                for idx, xi in enumerate(x):
                    if xi:
                        stats.setdefault((m.states[idx], arg, t), [Fr(0), Fr(0)])
                        stats[(m.states[idx], arg, t)][0] += xi
                        stats[(m.states[idx], arg, t)][1] += xi * Fr(state[2], 100)
                return
            if trace is not None:
                trace.append((path, a, float(sum(x))))
            for rec, xo, mass, cost, child in expand(a, *state):
                walk(child, None, path + (rec,))
        walk(s0, root)
    return val[0]



def optimal_policy(m):
    """Return (value, policy dict path -> action) of the optimal policy found by solve."""
    tr = []
    v = solve(m, trace=tr)
    pol = {}
    for path, a, _ in tr:
        pol[path] = a
    return v, pol


def evaluate_policy(m, pol):
    """Expected net value of a fixed policy (paths -> action) under model m.
    Unlisted paths: stop with the best available filing."""
    nS = len(m.states)
    total = Fr(0)
    # replicate the transition logic by calling solve's expand through a forced walk
    # (simple re-implementation)
    def stopval(x, t, prep, forced=None):
        k = D ** t
        if forced is not None:
            if forced == 'O':
                return Fr(0)
            i = forced
            return k * sum((xi if b == i else -xi) for (b, _, _), xi in zip(m.states, x))
        best = Fr(0)
        for i in range(3):
            if prep[i]:
                best = max(best, k * sum((xi if b == i else -xi) for (b, _, _), xi in zip(m.states, x)))
        return best
    out = []

    def go(path, x, t, spent, prep, screens, field, last_spec, file_label, field_rep, genused):
        a = pol.get(path)
        if a is None or (isinstance(a, str) and a.startswith('file')):
            if a is None:
                return stopval(x, t, prep)
            arg = a.split()[1]
            arg = 'O' if arg == 'O' else int(arg)
            if arg != 'O' and not prep[arg]:
                raise ValueError('unprepared filing')
            return stopval(x, t, prep, arg)
        kind = a[0]
        spec = None if kind == 'G' else ('file' if kind == 'S' else 'field')
        fee = m.fee[kind] + (2 if (kind in 'QU' and a[2]) else 0)
        switch = spec is not None and last_spec is not None and spec != last_spec
        dates = 1 + (m.hd if switch else 0)
        if kind == 'G':
            kern = {('G',): tuple([Fr(1)] * nS)}
        elif kind == 'S':
            kern = m.screen(a[1])
        else:
            kern = m.contact(kind, a[1], a[2])
        tot = Fr(0)
        for rec, lik in kern.items():
            xo = tuple(xi * li for xi, li in zip(x, lik))
            mass = sum(xo)
            if not any(xo):
                continue
            cost = fee + (1 if switch else 0)
            nprep = list(prep); nfl, nfr = file_label, field_rep
            if kind == 'G':
                nprep[2] = True
            elif kind == 'S':
                if rec[1] == 2:
                    nprep[2] = True
                nfl = rec[1]
                if switch and field_rep is not None:
                    cost += conflict(field_rep, rec[1])
            else:
                nfr = rec
                if kind == 'U' and rec[1] == 2:
                    nprep[2] = True
                if switch and file_label is not None:
                    cost += conflict(rec, file_label)
            tot += go(path + (rec,), xo, t + dates, spent + cost, tuple(nprep), screens + (kind == 'S'),
                      field or kind in 'QU', spec if spec else last_spec, nfl, nfr,
                      genused or kind == 'G') - mass * Fr(cost, 100)
        return tot
    return go((), m.init, 0, 0, (True, True, False), 0, False, None, None, None, False)


def envelope(make_model, lo, hi):
    """Exact upper envelope of the optimal value as a function of a scalar parameter.
    make_model(x) -> Model. Returns sorted list of kink points and dict x -> value."""
    cache = {}

    def V(x):
        if x not in cache:
            cache[x] = optimal_policy(make_model(x))
        return cache[x]

    def line(pol, x0, x1):
        return evaluate_policy(make_model(x0), pol), evaluate_policy(make_model(x1), pol)
    kinks = []

    def rec(l, r, depth=0):
        vl, pl = V(l); vr, pr = V(r)
        # line of pl evaluated at r, line of pr at l
        pl_r = evaluate_policy(make_model(r), pl)
        if pl_r == vr:
            return
        pr_l = evaluate_policy(make_model(l), pr)
        if pr_l == vl:
            return
        # lines: pl: vl at l, pl_r at r ; pr: pr_l at l, vr at r
        sl = (pl_r - vl) / (r - l); sr = (vr - pr_l) / (r - l)
        xs = l + (vl - pr_l) / (sr - sl)
        vx, px = V(xs)
        lx = vl + sl * (xs - l)
        if vx == lx:
            kinks.append(xs)
            return
        rec(l, xs, depth + 1); rec(xs, r, depth + 1)
    rec(Fr(lo), Fr(hi))
    return sorted(set(kinks)), cache


class MixModel:
    """Several laws (Model objects) with weights; the office sees only the records.
    Weights may be signed (used for linear functionals of returns)."""
    def __init__(self, models, weights):
        m0 = models[0]
        for k in ('fee', 'budget', 'T', 'pool_nulls', 'exempt', 'compulsory', 'hd'):
            setattr(self, k, getattr(m0, k))
        self.models = models
        self.states = [s for m in models for s in m.states]
        self.init = tuple(Fr(w) * xi for m, w in zip(models, weights) for xi in m.init)

    def screen(self, k):
        parts = [m.screen(k) for m in self.models]
        keys = set().union(*parts)
        return {r: tuple(v for m, p in zip(self.models, parts) for v in p.get(r, (Fr(0),) * len(m.states))) for r in keys}

    def contact(self, kind, i, intensive):
        parts = [m.contact(kind, i, intensive) for m in self.models]
        keys = set().union(*parts)
        return {r: tuple(v for m, p in zip(self.models, parts) for v in p.get(r, (Fr(0),) * len(m.states))) for r in keys}
