"""Paper VIII: an independent exact solver for the dynamic two-economy model of Section 5,
written from the text of Sections 5.1-5.5, 5.8 and Appendix B.1 only.  It is used by
appendix_b.py to recompute the numbers of Appendix B.

Model (world order (-,+)):
  terminal vectors  v_F=(k,-k)-tau, v_R=(-k,k)-tau, v_O=(0,0);
  evidence actions spend one date, multiply capacity by D*t_o (and f_y for a due report):
    audit (fee .01, positive w.p. 3/8, 1/2), diagnostic (fee .05, positive w.p. .38,.62),
    pilot (fee .08 + surcharge, at most one, field return .20 d (g-2l)), wait (only with a
    pending report, no fee, no voucher);
  audit, diagnostic and pilot each use one voucher.
Value sets are kept as exact upper envelopes of 2-vectors (Theorem 5 / equation (plans)).
"""
from fractions import Fraction as Fr
from functools import lru_cache

F = Fr

SIGNALS = {  # per hundred: (signal, C) -> mass, economy - then +
    '-': {('S', 1): 33, ('S', 0): 7, ('I', 1): 26, ('I', 0): 9, ('L', 1): 11, ('L', 0): 14},
    '+': {('S', 1): 65, ('S', 0): 5, ('I', 1): 4, ('I', 0): 4, ('L', 1): 1, ('L', 0): 21},
}

BASE = dict(h=2, bv=2, j=1, D=F('.96'), d=F('.75'), cP=F('.08'), sur=F(0),
            audit=(F('.01'), F(3, 8), F(1, 2)), diag=(F('.05'), F('.38'), F('.62')),
            r1=F('.8'), r0=F('.4'), delta=F('.5'),
            t=dict(M=F('.9'), N=F('.8'), X=F('.65'), G=F(1), B=F('.5'), U=F('.85')),
            fy=dict(g=F(20, 17), b=F(10, 17), u=F(1)),
            sigma=F(0), tau=F(0), procs=(('plain', None),), acc=F('.8'), zs=(F(0),),
            use_audit=True, use_diag=True, signals=SIGNALS)


def vote(p, sigma):
    ap = 2 * p - F(6, 5) + sigma
    am = p - F(9, 20)
    if ap >= am and ap >= 0:
        return 'A'
    if am >= 0:
        return 'M'
    return 'N'


def pilot_law(P, proc, z):
    """Return (field return vector, list of records).  Record: (key, K-, K+, t_o, due)
    with due = None or tuple of (L-, L+, f_y)."""
    d, r1, r0, de = P['d'], P['r1'], P['r0'], P['delta']
    sigma = P['sigma'] + (F(-1, 5) + z / 4 if P.get('commit') else 0)
    acc = P['acc']
    rec = {}
    field = []
    for th in ('-', '+'):
        S = P['signals'][th]
        R = {}
        g = l = F(0)
        for s in ('S', 'I', 'L'):
            m1, m0 = F(S[(s, 1)], 100), F(S[(s, 0)], 100)
            if proc == 'plain':
                labels = [(None, F(1), F(1))]
            else:
                labels = [(1, acc, 1 - acc), (0, 1 - acc, acc)]   # (Y, P(Y|C=1), P(Y|C=0))
            for Y, l1, l0 in labels:
                a1, a0 = m1 * l1, m0 * l0
                if a1 + a0 == 0:
                    continue
                if proc in ('public', 'binding'):
                    p = a1 / (a1 + a0)
                else:
                    p = m1 / (m1 + m0)
                v = vote(p, sigma)
                if proc == 'binding' and Y == 0:
                    v = 'N'
                lab = None if proc == 'plain' else Y
                def add(key, val):
                    R[key] = R.get(key, F(0)) + val
                if v in ('M', 'N'):
                    add((v, lab), a1 + a0)
                    continue
                g += a1; l += a0
                add(('X', lab), (1 - d) * (a1 + a0))
                add(('G', lab), d * a1 * r1 * (1 - de))
                add(('B', lab), d * a0 * r0 * (1 - de))
                add(('U', lab), d * a1 * (1 - r1 * (1 - de)) + d * a0 * (1 - r0 * (1 - de)))
                add(('g', lab), d * a1 * r1 * de)
                add(('b', lab), d * a0 * r0 * de)
                add(('u', lab), d * a1 * (1 - r1) + d * a0 * (1 - r0))
        rec[th] = R
        field.append(F('.20') * d * (g - 2 * l) - P['cP'] - (P['sur'] if proc != 'plain' else 0))
    keys = set(rec['-']) | set(rec['+'])
    out = []
    labs = sorted({k[1] for k in keys}, key=lambda x: -1 if x is None else x)
    for lab in labs:
        for o in ('M', 'N', 'X', 'G', 'B', 'U'):
            Km, Kp = rec['-'].get((o, lab), F(0)), rec['+'].get((o, lab), F(0))
            if Km == 0 and Kp == 0:
                continue
            due = None
            if o == 'U':
                due = tuple(((rec['-'].get((y, lab), F(0)) / Km if Km else F(0)),
                             (rec['+'].get((y, lab), F(0)) / Kp if Kp else F(0)), P['fy'][y])
                            for y in ('g', 'b', 'u'))
            out.append(((o, lab), Km, Kp, P['t'][o], due))
    return (field[0], field[1]), out


def prune(vecs):
    """Upper envelope on pi in [0,1] of lines v- + pi (v+ - v-)."""
    vecs = sorted(set(vecs), key=lambda v: (v[1] - v[0], v[0]))
    # keep, for each slope, the largest intercept
    by = {}
    for v in vecs:
        s = v[1] - v[0]
        if s not in by or v[0] > by[s][0]:
            by[s] = v
    lines = sorted(by.values(), key=lambda v: v[1] - v[0])
    hull = []
    for v in lines:
        while hull:
            # drop dominated on [0,1]
            u = hull[-1]
            if u[0] <= v[0] and u[1] <= v[1]:
                hull.pop(); continue
            if len(hull) >= 2:
                w = hull[-2]
                # intersection x of w,u and x of w,v
                xu = (w[0] - u[0]) / ((u[1] - u[0]) - (w[1] - w[0]))
                xv = (w[0] - v[0]) / ((v[1] - v[0]) - (w[1] - w[0]))
                if xv <= xu:
                    hull.pop(); continue
            break
        hull.append(v)
    # restrict to [0,1]: remove lines only best outside
    res = []
    for idx, v in enumerate(hull):
        lo = F(0) if idx == 0 else (hull[idx - 1][0] - v[0]) / ((v[1] - v[0]) - (hull[idx - 1][1] - hull[idx - 1][0]))
        hi = F(1) if idx == len(hull) - 1 else (v[0] - hull[idx + 1][0]) / ((hull[idx + 1][1] - hull[idx + 1][0]) - (v[1] - v[0]))
        if max(lo, F(0)) < min(hi, F(1)):
            res.append(v)
    return tuple(res)


def crosssum(A, B):
    return prune([(a[0] + b[0], a[1] + b[1]) for a in A for b in B])


class Solver:
    def __init__(self, **kw):
        self.P = dict(BASE)
        self.P.update(kw)
        self.cache = {}
        self.law_cache = {}

    def law(self, proc, z):
        key = (proc, z)
        if key not in self.law_cache:
            self.law_cache[key] = pilot_law(self.P, proc, z)
        return self.law_cache[key]

    def terminal(self, k):
        t = self.P['tau']
        return prune([(k - t, -k - t), (-k - t, k - t), (F(0), F(0))])

    def actions(self, h, bv, j, k, pend):
        """yield (name, vector set) for each first action at this state."""
        P = self.P
        yield ('stop', self.terminal(k))
        if h == 0:
            return
        dues = pend if pend is not None else ((F(1), F(1), F(1)),)
        def branch(r, obs, newj, newbv, forced_z=F(0)):
            acc = (r,)
            acc = prune([r])
            for (Km, Kp, t, due) in obs:
                for (Lm, Lp, fy) in dues:
                    wm, wp = Km * Lm, Kp * Lp
                    if wm == 0 and wp == 0:
                        continue
                    kc = k * P['D'] * t * fy
                    child = self.values(h - 1, newbv, newj, kc, due)
                    if forced_z:
                        kR = k * P['D'] * t      # forced filing immediately after the record
                        fR = (-kR - P['tau'], kR - P['tau'])
                        child = prune([(forced_z * fR[0] + (1 - forced_z) * c[0],
                                        forced_z * fR[1] + (1 - forced_z) * c[1]) for c in child])
                    acc = crosssum(acc, prune([(wm * c[0], wp * c[1]) for c in child]))
            return acc
        if bv >= 1 and P['use_audit']:
            c, pm, pp = P['audit']
            yield ('audit', branch((-c, -c), [(pm, pp, F(1), None), (1 - pm, 1 - pp, F(1), None)], j, bv - 1))
        if bv >= 1 and P['use_diag']:
            c, pm, pp = P['diag']
            yield ('diag', branch((-c, -c), [(pm, pp, F(1), None), (1 - pm, 1 - pp, F(1), None)], j, bv - 1))
        if bv >= 1 and j >= 1 and pend is None:
            for proc, _ in P['procs']:
                for z in P['zs']:
                    field, recs = self.law(proc, z)
                    obs = [(Km, Kp, t, due) for (_, Km, Kp, t, due) in recs]
                    yield ((proc, z), branch(field, obs, j - 1, bv - 1, forced_z=z))
        if pend is not None:
            yield ('wait', branch((F(0), F(0)), [(F(1), F(1), F(1), None)], j, bv))

    def values(self, h, bv, j, k, pend):
        key = (h, bv, j, k, pend)
        if key not in self.cache:
            allv = []
            for _, vs in self.actions(h, bv, j, k, pend):
                allv += list(vs)
            self.cache[key] = prune(allv)
        return self.cache[key]

    def root(self):
        P = self.P
        return (P['h'], P['bv'], P['j'], F(1), None)

    def first_actions(self, pi):
        out = {}
        for name, vs in self.actions(*self.root()):
            out[name] = max(v[0] + pi * (v[1] - v[0]) for v in vs)
        return out

    def V(self, pi):
        return max(v[0] + pi * (v[1] - v[0]) for v in self.values(*self.root()))

    def regret(self):
        vs = self.values(*self.root())
        B = (max(v[0] for v in vs), max(v[1] for v in vs))
        # candidate maximisers of w_pi B - V(pi): envelope vertices and endpoints
        cands = {F(0), F(1)}
        for a in range(len(vs)):
            for b in range(a + 1, len(vs)):
                u, w = vs[a], vs[b]
                ds = (w[1] - w[0]) - (u[1] - u[0])
                if ds != 0:
                    x = (u[0] - w[0]) / ds
                    if 0 <= x <= 1:
                        cands.add(x)
        best = max(cands, key=lambda x: (B[0] + x * (B[1] - B[0])) - self.V(x))
        return B, best, (B[0] + best * (B[1] - B[0])) - self.V(best)
