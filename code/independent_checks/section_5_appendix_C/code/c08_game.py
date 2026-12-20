"""Appendix C.4 'Solving for any intermediate drift allowance': vertex counts and optimized regrets.
Own implementation: exact vertex enumeration, exact comparator values, a restricted game over complete
plans solved by linear programming (scipy, floating point), then EXACT two-sided certificates:
lower = sum_l y_l B_l - B(sum_l y_l P_l), upper = max_l (B_l - J_x(P_l)) with rationalized lotteries."""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import F, fmt, Checker
from joint5 import Joint, STR, law_value
import numpy as np
from scipy.optimize import linprog

ck = Checker('game')


def margins_rows():
    # g_i(P) = m_i - m_T, i = 0 (date 1), 1 (date 2)
    rows = []
    for i in (0, 1):
        rows.append({z: F(int(z[i] == 1) - int(z[2] == 1)) for z in STR})
    return rows


def solve_exact(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def vertices(eps):
    rows = margins_rows()
    out = []
    for k in (1, 2, 3):
        for S in itertools.combinations(STR, k):
            for rs in itertools.combinations(range(2), k - 1):
                for signs in itertools.product((-1, 1), repeat=k - 1):
                    A = [[F(1)] * k]
                    b = [F(1)]
                    for ri, sg in zip(rs, signs):
                        A.append([rows[ri][z] for z in S])
                        b.append(sg * eps)
                    sol = solve_exact(A, b)
                    if sol is None or any(x <= 0 for x in sol):
                        continue
                    P = dict(zip(S, sol))
                    if all(abs(sum(P.get(z, 0) * row[z] for z in STR)) <= eps for row in rows):
                        key = tuple(sorted(P.items()))
                        if key not in [tuple(sorted(q.items())) for q in out]:
                            out.append(P)
    return out


def rationalize(v, den=10 ** 12):
    v = [max(0.0, x) for x in v]
    q = [F(round(x * den), den) for x in v]
    s = sum(q)
    return [x / s for x in q]


def solve_game(office, eps, verbose=False):
    jn = Joint(office)
    V = vertices(eps)
    B = [jn.best(P)[0] for P in V]
    plans = ['O']
    coefs = [jn.coeffs('O')]
    while True:
        # regret matrix R[p][l] = B_l - J_p(P_l)
        R = np.array([[float(B[l] - law_value(c, V[l])) for l in range(len(V))] for c in coefs])
        n, m = R.shape
        # min t s.t. R^T x <= t, sum x = 1
        cvec = np.zeros(n + 1); cvec[-1] = 1
        A_ub = np.hstack([R.T, -np.ones((m, 1))])
        res = linprog(cvec, A_ub=A_ub, b_ub=np.zeros(m), A_eq=np.hstack([np.ones((1, n)), np.zeros((1, 1))]), b_eq=[1],
                      bounds=[(0, None)] * n + [(None, None)], method='highs')
        x = res.x[:n]
        y = -res.ineqlin.marginals
        yq = rationalize(y)
        Pbar = {z: sum(yq[l] * V[l].get(z, 0) for l in range(m)) for z in STR}
        bv, bp = jn.best(Pbar)
        lower = sum(yq[l] * B[l] for l in range(m)) - bv
        if bv - sum(yq[l] * max(law_value(c, V[l]) for c in [coefs[i] for i in range(n) if x[i] > 1e-12] or coefs) for l in range(m)) > F(1, 10 ** 9) and bp not in plans:
            pass
        # add the best response if it lowers regret against y
        newc = jn.coeffs(bp)
        val_new = sum(yq[l] * (B[l] - law_value(newc, V[l])) for l in range(m))
        if bp not in plans and val_new < F(res.fun) - F(1, 10 ** 10):
            plans.append(bp)
            coefs.append(newc)
            continue
        xq = rationalize(x)
        upper = max(B[l] - sum(xq[i] * law_value(coefs[i], V[l]) for i in range(n)) for l in range(m))
        return len(V), lower, upper, len(plans)


table = [(F(0), 7, '0.767357', '0.749903', '0.746804'), (F(5, 100), 64, '0.796672', '0.779923', '0.777993'),
         (F(10, 100), 64, '0.824970', '0.809957', '0.808730'), (F(20, 100), 64, '0.876639', '0.869790', '0.867415'),
         (F(30, 100), 64, '0.926409', '0.925262', '0.920396'), (F(40, 100), 56, '0.974611', '0.969747', '0.969747'),
         (F(11, 24), 56, '1', '0.990390', '0.990390'), (F(47, 100), 56, '1', '0.994355', '0.994355'),
         (F(85781, 176112), 56, '1', '1', '1')]
for eps, nv, *vals in table:
    for n, w in zip(('A', 'H', 'AH'), vals):
        cnt, lo, up, npl = solve_game(n, eps)
        print(f'eps={float(eps):.6f} {n}: vertices {cnt}, regret in [{fmt(lo, 9)}, {fmt(up, 9)}], plans {npl}')
        ck.eq(f'eps={float(eps):.4f} {n}: vertex count', cnt, nv)
        ck.true(f'eps={float(eps):.4f} {n}: certified bounds within 2e-7 of each other', up - lo <= F(2, 10 ** 7))
        ck.eq(f'eps={float(eps):.4f} {n}: optimized regret (6 decimals)', (lo + up) / 2, F(w), tol=F(6, 10 ** 7))
ck.finish()
