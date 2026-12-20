"""Paper VIII, Section 3.5: all 128 measurement subsets of the design example.

P is the identified set of the coarse release of Section 3.3 in the coordinates
v=(a,x,w,r):  .30<=a<=.50, .45<=w<=.55, x>=.20, x>=a+w-.60, x<=a-.05, x<=w,
r>=0, r>=.60-w, r<=.26, r<=.80-w.   W = 3x-2a+.35-2r.
For every subset S of the readings {A,X,R,Q,B,J,T} the program computes the exact welfare
interval on P intersected with the readings of the stated population (exact vertex
enumeration in rational arithmetic) and the kernel condition of Theorem 3, and compares
with both columns of the printed table, the three maximal non-certifying subsets and their
witnesses, the XQ example and the fee remark.
Run: python3 -I -B designs.py
"""
from fractions import Fraction as Fr
from itertools import combinations

F = Fr
fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


# inequality constraints g.v <= h
ineq = [((-1, 0, 0, 0), F('-.30')), ((1, 0, 0, 0), F('.50')),
        ((0, 0, -1, 0), F('-.45')), ((0, 0, 1, 0), F('.55')),
        ((0, -1, 0, 0), F('-.20')), ((1, -1, 1, 0), F('.60')),
        ((-1, 1, 0, 0), F('-.05')), ((0, 1, -1, 0), F(0)),
        ((0, 0, 0, -1), F(0)), ((0, 0, -1, -1), F('-.60')),
        ((0, 0, 0, 1), F('.26')), ((0, 0, 1, 1), F('.80'))]
rows = {'A': (1, 0, 0, 0), 'X': (0, 1, 0, 0), 'R': (0, 0, 0, 1), 'Q': (0, 0, 1, 1),
        'B': (0, 0, 1, 0), 'J': (-2, 3, 0, 0), 'T': (-2, 3, 0, -2)}
const = {'T': F('.35')}
fee = {'A': 1, 'X': 2, 'R': 3, 'Q': 3, 'B': 2, 'J': 4, 'T': 8}
pop = (F('.40'), F('.33'), F('.50'), F('.12'))
dW = (-2, 3, 0, -2)
W = lambda v: 3 * v[1] - 2 * v[0] + F('.35') - 2 * v[3]
dot = lambda g, v: sum(Fr(gi) * vi for gi, vi in zip(g, v))
read = {k: dot(g, pop) + const.get(k, 0) for k, g in rows.items()}
check("printed readings", tuple(read[k] for k in 'AXRQBJT'),
      (F('.40'), F('.33'), F('.12'), F('.62'), F('.50'), F('.19'), F('.30')))
check("population W", W(pop), F('.30'))
assert all(dot(g, pop) < h for g, h in ineq)
print("ok   stated population satisfies every inequality strictly (dimension four)")


def solve(A, b):
    """Exact Gauss-Jordan for a square system; None if singular."""
    n = len(A)
    M = [[Fr(x) for x in A[i]] + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return tuple(M[i][n] / M[i][i] for i in range(n))


def rank(A):
    M = [[Fr(x) for x in r] for r in A]
    rk, cols = 0, len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def vertices(S):
    eqs = [(rows[k], read[k] - const.get(k, 0)) for k in S]
    basis = []
    for e in eqs:
        if rank([x[0] for x in basis] + [e[0]]) == len(basis) + 1:
            basis.append(e)
    out = set()
    for comb in combinations(range(len(ineq)), 4 - len(basis)):
        A = [e[0] for e in basis] + [ineq[i][0] for i in comb]
        b = [e[1] for e in basis] + [ineq[i][1] for i in comb]
        v = solve(A, b)
        if v is None:
            continue
        if all(dot(e[0], v) == e[1] for e in eqs) and all(dot(g, v) <= h for g, h in ineq):
            out.add(v)
    return out


cache = {}
def interval(S):
    S = ''.join(sorted(S))
    if S not in cache:
        V = vertices(S)
        cache[S] = (min(W(v) for v in V), max(W(v) for v in V), V)
    return cache[S]


letters = 'AXRQBJT'
canon = lambda S: ''.join(c for c in letters if c in S)
subsets = [''.join(c) for t in range(0, 8) for c in combinations(letters, t)]
assert len(subsets) == 128


def sufficient(S):
    if not S:
        return False
    A = [rows[k] for k in S]
    return rank(A) == rank(A + [dW])

info = {}
for S in subsets:
    lo, hi, _ = interval(S)
    info[S] = (lo, hi, lo >= 0, sufficient(S))
print("ok   intervals for all 128 subsets computed by exact vertex enumeration")

cert = [S for S in subsets if info[S][2]]
mincert = [S for S in cert if all(not info[''.join(c for c in S if c != d)][2] for d in S)]
cost = lambda S: sum(fee[c] for c in S)
got_left = sorted([(cost(S), S, info[S][0], info[S][1]) for S in mincert])
want_left = sorted([(3, 'AX', F('.02'), F('.40')), (3, 'R', F('.07'), F('.46')), (4, 'J', F('.02'), F('.44')),
                    (5, 'QB', F('.11'), F('.46')), (5, 'XQ', F('.04'), F('.44')), (8, 'T', F('.30'), F('.30'))])
norm = lambda L: sorted([(c, ''.join(sorted(s)), lo, hi) for c, s, lo, hi in L])
check("left column: minimal certifying bundles, fees and intervals", norm(got_left), norm(want_left))
suff = [S for S in subsets if info[S][3]]
minsuff = [S for S in suff if all(not info[''.join(c for c in S if c != d)][3] for d in S)]
check("right column: minimal sufficient bundles and fees",
      sorted((cost(S), ''.join(sorted(S))) for S in minsuff),
      sorted((c, ''.join(sorted(s))) for c, s in [(6, 'AXR'), (7, 'RJ'), (8, 'AXQB'), (8, 'T'), (9, 'QBJ')]))
noncert = [S for S in subsets if not info[S][2]]
maxnon = [S for S in noncert if all(info[canon(S + d)][2] for d in letters if d not in S)]
check("maximal non-certifying subsets", sorted(''.join(sorted(S)) for S in maxnon), sorted(['AB', 'AQ', 'BX']))
wit = {'AB': (F('.40'), F('.30'), F('.50'), F('.26')), 'AQ': (F('.40'), F('.25'), F('.45'), F('.17')),
       'BX': (F('.43'), F('.33'), F('.50'), F('.26'))}
for S, v in wit.items():
    inP = all(dot(g, v) <= h for g, h in ineq)
    same = all(dot(rows[k], v) + const.get(k, 0) == read[k] for k in S)
    check(f"witness for {S}: in P, same readings, W<0", (inP, same, W(v) < 0), (True, True, True))
    check(f"witness for {S} attains the minimum", W(v), info[canon(S)][0])
check("XQ example", (F('.99') - F('.96') + F('.35') - F('.34')), info[canon('XQ')][0])
check("fee remark: R certifies .04, AX permits -.01",
      (info['R'][0] - F('.03'), info['AX'][0] - F('.03')), (F('.04'), F('-.01')))
print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
