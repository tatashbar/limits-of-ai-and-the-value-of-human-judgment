"""Double-oracle solver for the robust investigation games (Section 9.10, Theorem th:rob2)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv_model import *
import numpy as np
from scipy.optimize import linprog


def lp_min_max_regret(Bcol, rows):
    """rows: list of return vectors (exact Fractions). Minimize max_col (B - J)."""
    J = np.array([[float(v) for v in r] for r in rows])
    n, k = J.shape
    B = np.array([float(b) for b in Bcol])
    # variables w (n), v
    c = np.zeros(n + 1); c[-1] = 1
    A_ub = np.hstack([-J.T, -np.ones((k, 1))]); b_ub = -B
    A_eq = np.hstack([np.ones((1, n)), np.zeros((1, 1))]); b_eq = [1]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0, None)] * n + [(None, None)], method='highs')
    y = -res.ineqlin.marginals
    return res.fun, res.x[:n], y


def solve_game(columns, Bcol, offices, own=None, tol=1e-12, start_rows=None, verbose=False):
    """columns: list of Model kwargs dicts (without office). offices: list of offices allowed
    (lottery over them). Bcol: comparator values per column. Returns (value, weights, rows, y)."""
    rows, labels = [], []

    def add_plan(off, pol):
        r = [evaluate_policy(Model(office=off, **col), pol) for col in columns]
        rows.append(r); labels.append(off)
    # start: retain O
    for off in offices:
        add_plan(off, {(): 'file O'})
    for it in range(200):
        val, w, y = lp_min_max_regret(Bcol, rows)
        # best responses
        lower = None; improved = False
        yfr = [Fr(float(v)).limit_denominator(10 ** 15) if v > 1e-14 else Fr(0) for v in y]
        best_total = None
        for off in offices:
            mm = MixModel([Model(office=off, **col) for col in columns], yfr)
            v, pol = optimal_policy(mm)
            r = [evaluate_policy(Model(office=off, **col), pol) for col in columns]
            gain = sum(float(a) * float(b) for a, b in zip(yfr, r))
            if best_total is None or gain > best_total:
                best_total = gain
            # current LP value of the best mixture against y:
            if gain > sum(float(yy) * float(sum(wi * float(rr[j]) for wi, rr in zip(w, rows)))
                          for j, yy in enumerate(yfr)) + tol and r not in rows:
                rows.append(r); labels.append(off); improved = True
        lowerb = sum(float(a) * float(b) for a, b in zip(yfr, Bcol)) - best_total
        if verbose:
            print(it, val, lowerb)
        if not improved or val - lowerb < 1e-11:
            return val, lowerb, w, rows, labels, y
    raise RuntimeError('no convergence')
