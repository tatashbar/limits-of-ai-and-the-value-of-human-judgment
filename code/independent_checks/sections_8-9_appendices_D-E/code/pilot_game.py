"""Double oracle for the robust office games of Section 8 (own implementation)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_model import *
import numpy as np
from scipy.optimize import linprog


def lp(Bcol, rows, fees):
    J = np.array([[float(v) for v in r] for r in rows]); n, k = J.shape
    B = np.array([float(b) for b in Bcol]); fz = np.array([float(f) for f in fees])
    c = np.zeros(n + 1); c[-1] = 1
    A_ub = np.hstack([-J.T + fz[None, :], -np.ones((k, 1))]); b_ub = -B
    A_eq = np.hstack([np.ones((1, n)), np.zeros((1, 1))])
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1],
                  bounds=[(0, None)] * n + [(None, None)], method='highs')
    return res.fun, res.x[:n], -res.ineqlin.marginals


def game(cols, Bcol, offices, fee=None, maxit=100, verbose=False, r=Fr(8, 10)):
    """cols: list of Law. Minimize over lotteries of plans of the allowed offices the max over
    columns of B - J (+ fee of the office for AH). Returns value, lower bound, weights, rows."""
    fee = fee or {}
    rows, fees, labels, pols = [], [], [], []

    def add(off, pol):
        rows.append([evaluate(Game([c], [1], office=off, r=r), pol) for c in cols])
        fees.append(fee.get(off, Fr(0))); labels.append(off); pols.append(pol)
    for off in offices:
        add(off, {(): ('file', 'O')})
    for it in range(maxit):
        val, w, y = lp(Bcol, rows, fees)
        yfr = [Fr(float(v)).limit_denominator(10 ** 14) if v > 1e-13 else Fr(0) for v in y]
        best, newrows = None, []
        for off in offices:
            pol = {}
            v = solve(Game(cols, yfr, office=off, r=r), policy_out=pol) - fee.get(off, Fr(0)) * sum(yfr)
            if best is None or v > best:
                best = v
            newrows.append((v, off, pol))
        lower = float(sum(a * b for a, b in zip(yfr, Bcol)) - best)
        if verbose:
            print(it, val, lower, len(rows))
        if val - lower < 1e-9:
            return val, lower, w, rows, labels, pols, y
        for v, off, pol in newrows:
            cur = sum(float(yy) * (sum(wi * float(rw[j]) for wi, rw in zip(w, rows)) - sum(wi * float(f) for wi, f in zip(w, fees))) for j, yy in enumerate(yfr))
            if float(v) > cur + 1e-12:
                add(off, pol)
    raise RuntimeError('no convergence')


def state_values(pol, office, r=Fr(8, 10)):
    """v[(z,a1,a2)] = contribution of the fixed policy conditional on the hidden state."""
    g = Game([Law({z: Fr(1, 8) for z in PROFILES}, Fr(1, 2))], [1], office=office, r=r)
    out = {}
    for i, st in enumerate(g.states):
        g.init = tuple(Fr(1) if j == i else Fr(0) for j in range(len(g.states)))
        out[st[1:]] = evaluate(g, pol)
    return out


def J(vals, p, t):
    s = (3 + Fr(t)) / 8
    tot = Fr(0)
    for (z, a1, a2), v in vals.items():
        tot += p.get(z, 0) * (s if a1 else 1 - s) * (s if a2 else 1 - s) * v
    return tot
