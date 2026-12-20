"""Exact model of Section 5 (learning) of Paper VIII, written independently from the text.

Worlds: index 0 is the economy '-', index 1 is '+'. A plan value is a pair (J_-, J_+) of Fractions.
Everything is exact rational arithmetic. Only the text of Sections 2, 3 and 5 was used.
"""
from fractions import Fraction as Fr
from functools import lru_cache

F = Fr
D = F(96, 100)          # calendar retention per evidence date
R1, R0, DELTA = F(8, 10), F(4, 10), F(1, 2)
T_FACT = {'M': F(9, 10), 'N': F(8, 10), 'X': F(65, 100), 'G': F(1), 'B': F(1, 2), 'U': F(85, 100)}
DUE_FACT = {'g': F(20, 17), 'b': F(10, 17), 'u': F(1)}
AUDIT = ((F(3, 8), F(1, 2)), F(1, 100))       # positive prob by world, fee
DIAG = ((F(38, 100), F(62, 100)), F(5, 100))

# signal cells: world -> list of (signal, C, mass)
SIG = {0: [('S', 1, 33), ('S', 0, 7), ('I', 1, 26), ('I', 0, 9), ('L', 1, 11), ('L', 0, 14)],
       1: [('S', 1, 65), ('S', 0, 5), ('I', 1, 4), ('I', 0, 4), ('L', 1, 1), ('L', 0, 21)]}


def vote(p, sigma):
    """Political choice at posterior p on C=1 (ties: approval, amendment, refusal)."""
    a = 2 * p - F(6, 5) + sigma
    m = p - F(9, 20)
    if a >= m and a >= 0:
        return 'A'
    if m >= 0:
        return 'M'
    return 'N'


def pilot(proc='plain', r=None, sigma=F(0), d=F(3, 4), fee=F(8, 100), f=F(0), sig=None):
    """Return (reward vector, obs) for one pilot.

    proc: 'plain', 'private', 'public', 'binding', 'ref_now' (label released on refusal at once),
          'ref_late' (label on refusal released one date later).
    obs: dict key -> dict(p=[p_-,p_+], t=capacity factor, due=None or dict dk -> dict(p=[..], f=factor))
    """
    sig = SIG if sig is None else sig
    rec = {}
    duemass = {}
    rew = []
    for th in (0, 1):
        gA = F(0)
        lA = F(0)
        cells = {}
        for s, c, m in sig[th]:
            cells.setdefault(s, {})[c] = F(m, 100)
        for s, cm in cells.items():
            g = cm.get(1, F(0))
            b = cm.get(0, F(0))
            labels = (None,) if proc == 'plain' else (0, 1)
            for y in labels:
                for c, mass0 in ((1, g), (0, b)):
                    if y is None:
                        lik = F(1)
                    else:
                        lik = r if y == c else 1 - r
                    mass = mass0 * lik
                    if mass == 0:
                        continue
                    if proc in ('public', 'binding'):
                        l1 = r if y == 1 else 1 - r
                        l0 = r if y == 0 else 1 - r
                        p = g * l1 / (g * l1 + b * l0)
                    else:
                        p = g / (g + b)
                    v = vote(p, sigma)
                    if proc == 'binding' and y == 0:
                        v = 'N'
                    vis = y if proc in ('private', 'public', 'binding') else None

                    def add(key, x, t, th=th):
                        e = rec.setdefault(key, {'p': [F(0), F(0)], 't': t})
                        assert e['t'] == t
                        e['p'][th] += x
                    if v == 'M':
                        add(('M', vis), mass, T_FACT['M'])
                    elif v == 'N':
                        if proc == 'ref_now':
                            add(('N', y), mass, T_FACT['N'])
                        elif proc == 'ref_late':
                            add(('N', None), mass, T_FACT['N'])
                            dm = duemass.setdefault(('N', None), {})
                            e = dm.setdefault(('flag', y), [F(0), F(0)])
                            e[th] += mass
                        else:
                            add(('N', vis), mass, T_FACT['N'])
                    else:
                        if c == 1:
                            gA += mass
                        else:
                            lA += mass
                        add(('X', vis), mass * (1 - d), T_FACT['X'])
                        rr = R1 if c == 1 else R0
                        if c == 1:
                            add(('G', vis), mass * d * rr * (1 - DELTA), T_FACT['G'])
                        else:
                            add(('B', vis), mass * d * rr * (1 - DELTA), T_FACT['B'])
                        add(('U', vis), mass * d * (1 - rr * (1 - DELTA)), T_FACT['U'])
                        dm = duemass.setdefault(('U', vis), {})
                        lk = 'g' if c == 1 else 'b'
                        for dk, x in ((lk, mass * d * rr * DELTA), ('u', mass * d * (1 - rr))):
                            e = dm.setdefault(dk, [F(0), F(0)])
                            e[th] += x
        rew.append(F(20, 100) * d * (gA - 2 * lA) - fee - f)
    obs = {}
    for key, e in rec.items():
        if e['p'][0] == 0 and e['p'][1] == 0:
            continue
        due = None
        if key in duemass:
            due = {}
            for dk, x in duemass[key].items():
                cond = [x[th] / e['p'][th] if e['p'][th] else F(0) for th in (0, 1)]
                fac = DUE_FACT[dk] if dk in DUE_FACT else F(1)
                due[dk] = {'p': cond, 'f': fac}
            due = freeze_due(due)
        obs[key] = {'p': list(e['p']), 't': e['t'], 'due': due}
    return tuple(rew), obs


def freeze_due(due):
    return tuple(sorted((dk, tuple(v['p']), v['f']) for dk, v in due.items()))


# ---------------------------------------------------------------- envelopes of plan lines

def val(v, pi):
    return (1 - pi) * v[0] + pi * v[1]


def envelope(lines):
    """lines: list of (vec, desc). Keep the lines that are maximal on an open subinterval of [0,1]."""
    if not lines:
        return []
    # dedupe
    best = {}
    for v, dsc in lines:
        if v not in best:
            best[v] = dsc
    L = list(best.items())
    slope = lambda v: v[1] - v[0]
    cur = F(0)
    # max at 0, tie -> max slope
    c = max(L, key=lambda x: (x[0][0], slope(x[0])))
    out = [c]
    while True:
        a0, m0 = c[0][0], slope(c[0])
        nxt = None
        for v, dsc in L:
            m = slope(v)
            if m > m0:
                x = (a0 - v[0]) / (m - m0)
                if x < cur:
                    x = cur
                if nxt is None or x < nxt[0] or (x == nxt[0] and m > slope(nxt[1][0])):
                    nxt = (x, (v, dsc))
        if nxt is None or nxt[0] >= 1:
            break
        if nxt[0] == cur and cur != 0:
            # tie at the current point with a steeper line: it takes over immediately
            pass
        cur = nxt[0]
        c = nxt[1]
        if out and out[-1][0] != c[0]:
            # if previous line is best only at a single point, drop it
            out.append(c)
    # remove lines that are best only on a degenerate interval: recompute
    res = []
    for i, (v, dsc) in enumerate(out):
        res.append((v, dsc))
    return prune_points(res)


def prune_points(env):
    """drop envelope lines whose interval of optimality has zero length"""
    if len(env) <= 1:
        return env
    slope = lambda v: v[1] - v[0]
    pts = [F(0)]
    for i in range(len(env) - 1):
        v, w = env[i][0], env[i + 1][0]
        pts.append((v[0] - w[0]) / (slope(w) - slope(v)))
    pts.append(F(1))
    keep = [env[i] for i in range(len(env)) if pts[i + 1] > pts[i]]
    if len(keep) != len(env):
        return prune_points(keep)
    return keep


def breakpoints(env):
    slope = lambda v: v[1] - v[0]
    pts = []
    for i in range(len(env) - 1):
        v, w = env[i][0], env[i + 1][0]
        pts.append((v[0] - w[0]) / (slope(w) - slope(v)))
    return pts


def vmax(env, pi):
    return max(val(v, pi) for v, _ in env)


def argmax(env, pi):
    return max(env, key=lambda x: val(x[0], pi))


# ---------------------------------------------------------------- the dynamic program

class Model:
    """procs: tuple of pilot procedures available (each a tuple of kwargs for pilot()).
    prune: if True keep only envelope lines (sufficient for values at every prior)."""

    def __init__(self, procs, audit=AUDIT, diag=DIAG, tau=F(0), extra_tests=()):
        self.procs = procs
        self.tests = [('Da', audit), ('L', diag)] + list(extra_tests)
        self.tau = tau
        self.cache = {}
        self.pil = {}
        for name, kw in procs:
            self.pil[name] = pilot(**kw)

    def terminal(self, k):
        t = self.tau
        return [((-k - t, k - t), 'R'), ((k - t, -k - t), 'F'), ((F(0), F(0)), 'O')]

    def outcomes(self, action, pend):
        """list of (key, lam vector, factor, newpend), reward vector"""
        due = pend if pend is not None else (('-', (F(1), F(1)), F(1)),)
        if action == 'W':
            base = [(('w',), (F(1), F(1)), F(1), None)]
            rew = (F(0), F(0))
        elif action in [t[0] for t in self.tests]:
            (pp, fee) = dict(self.tests)[action]
            base = [(('+',), pp, F(1), None), (('-',), (1 - pp[0], 1 - pp[1]), F(1), None)]
            rew = (-fee, -fee)
        else:
            rew, obs = self.pil[action]
            base = [(key, tuple(o['p']), o['t'], o['due']) for key, o in obs.items()]
        out = []
        for key, lam, t, newp in base:
            for dk, dp, df in due:
                l2 = (lam[0] * dp[0], lam[1] * dp[1])
                if l2 == (0, 0):
                    continue
                out.append(((key, dk), l2, t * df, newp))
        return out, rew

    def actions(self, h, j, b, pend):
        acts = []
        if h >= 1:
            if pend is not None:
                acts.append('W')
            if b >= 1:
                acts += [t[0] for t in self.tests]
                if j:
                    acts += [name for name, _ in self.procs]
        return acts

    def plans(self, h, k, j=1, b=2, pend=None, only=None):
        """Envelope of plan vectors. only: restrict the first action (list) for this node."""
        key = (h, k, j, b, pend, only)
        if key in self.cache:
            return self.cache[key]
        lines = [] if only is not None else self.terminal(k)
        if only is not None and 'stop' in only:
            lines = self.terminal(k)
        for a in self.actions(h, j, b, pend):
            if only is not None and a not in only:
                continue
            lines += self.action_lines(a, h, k, j, b, pend)
        env = envelope(lines)
        self.cache[key] = env
        return env

    def action_lines(self, a, h, k, j, b, pend, child=None):
        outs, rew = self.outcomes(a, pend)
        acc = [(rew, a)]
        for (key, lam, fac, newp) in outs:
            nj = j - (1 if a in self.pil else 0)
            nb = b - (0 if a == 'W' else 1)
            kids = self.plans(h - 1, k * D * fac, nj, nb, newp) if child is None else child(key, h - 1, k * D * fac, nj, nb, newp)
            new = []
            for v, dsc in acc:
                for w, d2 in kids:
                    new.append(((v[0] + lam[0] * w[0], v[1] + lam[1] * w[1]), dsc))
            acc = envelope(new)
        return acc


def regret(env):
    """min over lotteries of max regret, by Theorem dual: max_pi w_pi B - V(pi). Returns (value, pi*, B)."""
    B = (vmax(env, F(0)), vmax(env, F(1)))
    cands = [F(0), F(1)] + breakpoints(env)
    best = None
    for p in cands:
        g = val(B, p) - vmax(env, p)
        if best is None or g > best[0]:
            best = (g, p)
    return best[0], best[1], B


def lottery(env, pi):
    """two active lines at pi and the mixing weight on the left (lower slope) line giving equal regret"""
    vals = [(val(v, pi), v) for v, _ in env]
    m = max(x for x, _ in vals)
    act = sorted([v for x, v in vals if x == m], key=lambda v: v[1] - v[0])
    return act


def fmt(x, n=12):
    return f"{float(x):.{n}f}"


class Checker:
    def __init__(self, name):
        self.name = name
        self.ok = True
        self.n = 0

    def eq(self, label, got, want, tol=None):
        self.n += 1
        if tol is None:
            good = (got == want)
        else:
            good = abs(F(got) - F(want)) <= F(tol)
        if not good:
            self.ok = False
        print(f"[{'ok' if good else 'FAIL'}] {label}: computed {got if tol is None else fmt(got, 12)} ; text {want if tol is None else fmt(F(want), 12)}")
        return good

    def true(self, label, cond):
        self.n += 1
        if not cond:
            self.ok = False
        print(f"[{'ok' if cond else 'FAIL'}] {label}")
        return cond

    def finish(self):
        print(f"{self.n} checks")
        print("RESULT: PASS" if self.ok else "RESULT: FAIL")
