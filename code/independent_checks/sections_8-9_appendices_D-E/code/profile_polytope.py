"""Vertices of the calibrated profile class (eq. cal) at lambda = 0 (t = m)."""
from fractions import Fraction as Fr
from itertools import combinations, product
import sympy as sp

PROFILES = list(product((0, 1), repeat=3))


def vertices(eta):
    eta = Fr(eta)
    rows = []  # constraint rows a.p <= b  (both sides of the two margin restrictions)
    for i in (0, 1):
        a = [Fr(z[i] - z[2]) for z in PROFILES]
        rows.append((a, eta)); rows.append(([-v for v in a], eta))
    out = set()
    for k in (1, 2, 3, 4):
        for supp in combinations(range(8), k):
            for act in combinations(range(len(rows)), k - 1):
                M = [[Fr(1) if j in supp else Fr(0) for j in range(8)]]
                rhs = [Fr(1)]
                for ai in act:
                    M.append(rows[ai][0]); rhs.append(rows[ai][1])
                A = sp.Matrix([[M[r][j] for j in supp] for r in range(k)])
                if A.det() == 0:
                    continue
                sol = A.LUsolve(sp.Matrix(rhs))
                p = [Fr(0)] * 8
                for jj, j in enumerate(supp):
                    p[j] = Fr(int(sp.fraction(sol[jj])[0]), int(sp.fraction(sol[jj])[1]))
                if min(p) < 0:
                    continue
                if all(sum(a[j] * p[j] for j in range(8)) <= b for a, b in rows):
                    out.add(tuple(p))
    return sorted(out)


if __name__ == '__main__':
    ok = True
    for eta, n in ((Fr(0), 7), (Fr(1, 20), 64), (Fr(1, 4), 64)):
        V = vertices(eta)
        ext = sum(1 for p in V if sum(p[j] * PROFILES[j][2] for j in range(8)) in (0, 1))
        good = len(V) == n
        ok = ok and good
        print(('PASS' if good else 'FAIL') + ' eta=%s: %d vertices (printed %d), %d with t in {0,1}' % (eta, len(V), n, ext))
    print('RESULT: PASS' if ok else 'RESULT: FAIL')
