"""Procurement model of Section 11 (binary submodel of Section 9 with renewal charters), rebuilt
from the text: Section 9.2-9.4 (services, prices, handoffs, file and field technologies,
response cells), Appendix E recursion (eq:disc), Appendix F.5 terminal payoff with charters.

Exact arithmetic.  Library module: imported by the check programs procure_checks.py and
pricing.py.  Cause order (0,1); t = probability of cause 0.
"""
from fractions import Fraction as F
from functools import lru_cache
import importlib.util, os, sys

# ---- renewal charters (from renewal.py, same folder) ----
_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("renewal_mod", os.path.join(_here, "renewal_lib.py"))
renewal = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(renewal)

CHARTERS = {  # name: (gain g, tracing rate r)
    'fixed': (F(0), 0),
    'slow': (F(1, 5), 0),
    'fast': (F(3, 4), 0),
    'slow_guard': (F(1, 5), 1),
    'guard': (F(3, 4), 1),
}


def charter_values(menu):
    """list of (label, (J0, J1)) available at settlement"""
    if isinstance(menu, (list, tuple)):
        names = list(menu)
    else:
        names = ['fixed'] if menu == 'fixed' else list(CHARTERS)
    out = []
    for nm in names:
        g, r = CHARTERS[nm]
        for j in ('R', 'F'):
            v = tuple(renewal.account(j, b, g, 0, r)['net'] for b in (0, 1))
            out.append((f"{j}_{nm}", v))
    return out


# ---- research technology ----
GAMMA = F(1, 4)
CAP = F(24, 25)
ORD = dict(decl=F(3, 16), vt=F(13, 64), pt=F(9, 20), pe=F(51, 320))
INT = dict(decl=F(1, 5), vt=F(3, 5), pt=F(1, 5), pe=F(0))
OPEN_REACH = (F(4, 5), F(7, 10))
PRICES = {'A': dict(S=2, Q=12, U=13), 'H': dict(S=10, Q=3, U=4), 'AH': dict(S=2, Q=3, U=4)}


def file_joint(labels, b, gamma=GAMMA):
    n = len(labels)
    p = gamma if all(z == 0 for z in labels) else F(0)
    prod = F(1)
    for z in labels:
        prod *= F(7, 10) * (1 if z == b else 0) + F(1, 10)
    return p + (1 - gamma) * prod


def field_records(kind, i, intensive, b):
    """records of a field order: list of (record, prob given b).  kind 'Q' (target i) or 'U'."""
    cells = INT if intensive else ORD
    if kind == 'Q':
        reach = F(24, 25) if i == b else F(1, 4)
        truth = 'yes' if i == b else 'no'
        false = 'no' if truth == 'yes' else 'yes'
    else:
        reach = OPEN_REACH[b]
        truth = b
        false = (b + 1) % 3
    recs = {('none',): 1 - reach, ('decl',): reach * cells['decl']}
    recs[('ver', truth)] = reach * cells['vt']
    recs[('prov', truth)] = recs.get(('prov', truth), 0) + reach * cells['pt']
    recs[('prov', false)] = recs.get(('prov', false), 0) + reach * cells['pe']
    return {k: v for k, v in recs.items() if v != 0 or True}


def conflict(field_rec, field_kind, field_target, label):
    if field_rec[0] in ('none', 'decl'):
        return False
    ans = field_rec[1]
    if field_kind == 'U':
        return ans != label
    implied = 'yes' if label == field_target else 'no'
    return ans != implied


class Model:
    def __init__(self, office='AH', menu='choice', fee=F(1, 5), budget=9, dates=3, gamma=GAMMA,
                 conflict_reserve=True):
        self.office, self.menu, self.fee = office, menu, F(fee)
        self.budget, self.dates, self.gamma = budget, dates, gamma
        self.prices = PRICES[office]
        self.charters = charter_values(menu)
        self.reserve = conflict_reserve

    def field_actions(self):
        acts = []
        for kind in ('Q', 'U'):
            for intensive in (False, True):
                targets = (0, 1) if kind == 'Q' else (None,)
                for i in targets:
                    acts.append((kind, i, intensive))
        return acts

    def terminal(self, lik, k, w):
        best_val, best_vec, best_lab = F(0), (F(0), F(0)), 'O'
        for lab, J in self.charters:
            vec = (k * lik[0] * J[0], k * lik[1] * J[1])
            val = w[0] * vec[0] + w[1] * vec[1]
            if val > best_val:
                best_val, best_vec, best_lab = val, vec, lab
        return best_val, best_vec, ('stop', best_lab)

    def solve(self, t, fee=None, first=None):
        """prior-optimal plan at prior t (prob of cause 0): returns (value, vector, n_vec, tree)
        vector = per-cause net payoff, n_vec = per-cause probability of a field appointment."""
        fee = self.fee if fee is None else F(fee)
        w = (F(t), 1 - F(t))
        memo = {}

        def rec(dates, pts, labels, field, last, lik, k):
            # field = None or (kind, target, intensive, record)
            key = (dates, pts, labels, field, last, lik, k)
            if key in memo:
                return memo[key]
            root = first is not None and labels == () and field is None
            best = self.terminal(lik, k, w) + ((F(0), F(0)),)
            best = (best[0], best[1], best[3], best[2])
            if root:
                best = (F(-10 ** 6), (F(0), F(0)), (F(0), F(0)), ('none',))
            # screen
            if len(labels) < 2 and (not root or first == 'S'):
                switch = last == 'field'
                need_d = 2 if switch else 1
                need_p = self.prices['S'] + (2 if (switch and self.reserve) else (1 if switch else 0))
                if dates >= need_d and pts >= need_p:
                    tot, vec, nvec, sub = F(0), [F(0), F(0)], [F(0), F(0)], {}
                    for z in (0, 1, 2):
                        newlab = labels + (z,)
                        l2 = tuple(lik[b] * file_joint(newlab, b, self.gamma) / file_joint(labels, b, self.gamma)
                                   for b in (0, 1))
                        if l2 == (0, 0):
                            continue
                        bill = self.prices['S']
                        if switch:
                            bill += 1 + (1 if conflict(field[3], field[0], field[1], z) else 0)
                        k2 = k * CAP ** need_d
                        v, vv, nn, tr = rec(dates - need_d, pts - bill, newlab, field, 'file', l2, k2)
                        cost = (l2[0] * F(bill, 100), l2[1] * F(bill, 100))
                        vv = (vv[0] - cost[0], vv[1] - cost[1])
                        tot += v - (w[0] * cost[0] + w[1] * cost[1])
                        vec[0] += vv[0]; vec[1] += vv[1]
                        nvec[0] += nn[0]; nvec[1] += nn[1]
                        sub[z] = tr
                    if tot > best[0]:
                        best = (tot, tuple(vec), tuple(nvec), ('S', sub))
            # field
            if field is None:
                switch = last == 'file'
                need_d = 2 if switch else 1
                for (kind, i, intensive) in self.field_actions():
                    if root and first != f"{kind}{'' if i is None else i}{'+' if intensive else '-'}":
                        continue
                    price = self.prices[kind] + (2 if intensive else 0)
                    need_p = price + (2 if (switch and self.reserve) else (1 if switch else 0))
                    if dates < need_d or pts < need_p:
                        continue
                    tot, vec, nvec, sub = F(0), [F(0), F(0)], [F(0), F(0)], {}
                    recs0 = field_records(kind, i, intensive, 0)
                    recs1 = field_records(kind, i, intensive, 1)
                    allrecs = set(recs0) | set(recs1)
                    for r_ in sorted(allrecs, key=str):
                        l2 = (lik[0] * recs0.get(r_, 0), lik[1] * recs1.get(r_, 0))
                        if l2 == (0, 0):
                            continue
                        bill = price
                        if switch:
                            bill += 1 + (1 if conflict(r_, kind, i, labels[-1]) else 0)
                        k2 = k * CAP ** need_d
                        fld = (kind, i, intensive, r_)
                        v, vv, nn, tr = rec(dates - need_d, pts - bill, labels, fld, 'field', l2, k2)
                        cost = (l2[0] * (F(bill, 100) + fee), l2[1] * (F(bill, 100) + fee))
                        vv = (vv[0] - cost[0], vv[1] - cost[1])
                        tot += v - (w[0] * cost[0] + w[1] * cost[1])
                        vec[0] += vv[0]; vec[1] += vv[1]
                        nvec[0] += l2[0] + nn[0]; nvec[1] += l2[1] + nn[1]
                        sub[r_] = tr
                    if tot > best[0]:
                        best = (tot, tuple(vec), tuple(nvec), (f"{kind}{'' if i is None else i}{'+' if intensive else '-'}", sub))
            memo[key] = best
            return best

        return rec(self.dates, self.budget, (), None, None, (F(1), F(1)), F(1))


def line_value(vec, t):
    return F(t) * vec[0] + (1 - F(t)) * vec[1]


def envelope(model, fee=None, lo=F(0), hi=F(1)):
    """upper envelope of plan lines on [lo,hi] by the split-at-crossing method of the text.
    returns sorted list of (left endpoint, vector, nvec, tree)."""
    cache = {}

    def at(t):
        if t not in cache:
            v, vec, nvec, tree = model.solve(t, fee)
            cache[t] = (v, vec, nvec, tree)
        return cache[t]

    pieces = []

    def go(l, r, Ll, Lr):
        vl, vr = Ll[1], Lr[1]
        if vl == vr:
            pieces.append((l, Ll))
            return
        # crossing of the two lines: vl(t)=vr(t)
        a0, a1 = vl
        b0, b1 = vr
        denom = (a0 - a1) - (b0 - b1)
        if denom == 0:
            pieces.append((l, Ll)); return
        tc = (b1 - a1) / denom
        if not (l < tc < r):
            # one dominates on whole interval
            if line_value(vl, (l + r) / 2) >= line_value(vr, (l + r) / 2):
                pieces.append((l, Ll))
            else:
                pieces.append((l, Lr))
            return
        Lc = at(tc)
        if Lc[0] == line_value(vl, tc):
            pieces.append((l, Ll))
            pieces.append((tc, Lr))
            return
        go(l, tc, Ll, Lc)
        go(tc, r, Lc, Lr)

    go(lo, hi, at(lo), at(hi))
    # merge consecutive identical lines
    out = []
    for p in sorted(pieces, key=lambda x: x[0]):
        if out and out[-1][1][1] == p[1][1]:
            continue
        out.append(p)
    return out


# ---------- evaluation of a fixed plan tree in one cause, with group accounts ----------
def charter_account(model, label, b):
    if label == 'O':
        return dict(net=F(0), elig=F(0), oth=F(0), tre=F(0), adopt=F(0), paid=F(0))
    j, nm = label.split('_', 1)
    g, r = CHARTERS[nm]
    a = renewal.account(j, b, g, 0, r)
    return {k: a[k] for k in ('net', 'elig', 'oth', 'tre', 'adopt', 'paid')}


def evaluate(model, tree, b, fee=None):
    """expected accounts of a plan tree in cause b.  Research fees and the field fee are charged
    to the treasury (dynamic units).  Returns dict net, elig, oth, tre, adopt, paid, n (field prob)."""
    fee = model.fee if fee is None else F(fee)
    keys = ('net', 'elig', 'oth', 'tre', 'adopt', 'paid', 'n')

    def walk(node, dates, pts, labels, field, last, prob, k):
        out = dict.fromkeys(keys, F(0))
        if node[0] == 'stop':
            acc = charter_account(model, node[1], b)
            for kk in ('net', 'elig', 'oth', 'tre', 'adopt', 'paid'):
                out[kk] = prob * k * acc[kk]
            return out
        act, sub = node
        if act == 'S':
            switch = last == 'field'
            nd = 2 if switch else 1
            for z, child in sub.items():
                newlab = labels + (z,)
                p2 = prob * file_joint(newlab, b, model.gamma) / file_joint(labels, b, model.gamma)
                bill = model.prices['S'] + ((1 + (1 if conflict(field[3], field[0], field[1], z) else 0)) if switch else 0)
                res = walk(child, dates - nd, pts - bill, newlab, field, 'file', p2, k * CAP ** nd)
                res['net'] -= p2 * F(bill, 100); res['tre'] -= p2 * F(bill, 100)
                for kk in keys:
                    out[kk] += res[kk]
            return out
        kind = act[0]
        i = None if kind == 'U' else int(act[1])
        intensive = act.endswith('+')
        switch = last == 'file'
        nd = 2 if switch else 1
        price = model.prices[kind] + (2 if intensive else 0)
        recs = field_records(kind, i, intensive, b)
        for r_, child in sub.items():
            p2 = prob * recs.get(r_, F(0))
            bill = price + ((1 + (1 if conflict(r_, kind, i, labels[-1]) else 0)) if switch else 0)
            res = walk(child, dates - nd, pts - bill, labels, (kind, i, intensive, r_), 'field', p2, k * CAP ** nd)
            c = p2 * (F(bill, 100) + fee)
            res['net'] -= c; res['tre'] -= c
            res['n'] += p2
            for kk in keys:
                out[kk] += res[kk]
        return out

    return walk(tree, model.dates, model.budget, (), None, None, F(1), F(1))
