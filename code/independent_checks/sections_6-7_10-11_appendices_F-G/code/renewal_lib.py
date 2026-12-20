"""Renewal model of Section 10 and Appendix F (sections F.2-F.4, F.6, F.7), rebuilt from the text.

Exact arithmetic (fractions).  Units: one dynamic unit = .05 original units; flows per quarter,
normalized by (1-beta).  Cause b=0 favours the registry R, b=1 the assisted channel F.
(library part of renewal.py; the checks are in renewal.py)
Checks every printed number of Section 10 and of Appendix F, sections F.3 (accounting), F.6
(expiry prices), F.7 (standing), and Theorems 28-29 / Proposition 10 as far as they are numeric.
"""
from fractions import Fraction as Fr

F = Fr
fails = []
count = 0


def check(name, computed, printed, tol=None):
    """printed given as a string; agreement means computed rounds to printed at its precision."""
    global count
    count += 1
    if isinstance(printed, Fr):
        ok = computed == printed
        shown = str(printed)
    else:
        s = printed
        neg = s.startswith('-')
        digits = len(s.split('.')[1]) if '.' in s else 0
        p = Fr(s)
        half = Fr(1, 2 * 10 ** digits) if tol is None else Fr(tol)
        ok = abs(computed - p) <= half
        shown = s
    print(f"{'ok  ' if ok else 'FAIL'} {name}: printed {shown}, computed {float(computed):.12f}")
    if not ok:
        fails.append(name)


# ---- benchmark primitives ----
BETA = F(9, 10)
ELL = F(4, 5)        # linkage probability
E_SHARE = F(1, 100)
Z = F(1, 10)
KAPPA = F(1, 10)
A_HIT = F(1, 2)
C_CHECK = F(1, 5)
R_HARM = {0: F(1, 5), 1: F(1, 4)}
Q_DIRECT = {0: F(1, 20), 1: F(3, 20)}


def quarter_lines(j, b):
    """Expected per-quarter change relative to O, original units, for filing j in cause b.
    Returns dict: eligible, other, treasury (before petition/audit/change costs), paid share,
    adoption, Pr(P=3), Pr(P<3), M (other group's loss), G (eligible gross gain)."""
    # ledger of Section 2.4: eligible P-2, other N-2, treasury 4-P-N on adopted paths
    if j == 'R':
        rb = R_HARM[b]
        paths = [  # (prob, P, N)  adopted paths; failure .20 keeps O (zero change)
            (F(3, 10), 3, 0),          # good execution
            (F(1, 10), 0, 1),          # bad (mistaken) execution
            (rb, 1, 1),                # harmful fallback
            (F(2, 5) - rb, 3, 0),      # full fallback
        ]
        prep = F(1, 20)
    else:
        qb = Q_DIRECT[b]
        paths = [(qb, 3, 0)]           # refusal leaves O
        prep = F(1, 10)
    elig = sum(p * (P - 2) for p, P, N in paths)
    oth = sum(p * (N - 2) for p, P, N in paths)
    tre = sum(p * (4 - P - N) for p, P, N in paths) - prep
    adopt = sum(p for p, P, N in paths)
    p3 = sum(p for p, P, N in paths if P == 3)
    paid = sum(p * P for p, P, N in paths) / 3
    M = 2 * adopt - sum(p * N for p, P, N in paths)
    G = sum(p * P for p, P, N in paths) - 2 * adopt
    return dict(elig=elig, oth=oth, tre=tre, net=2 * elig + oth + tre, adopt=adopt, p3=p3,
                plow=1 - p3, paid=paid, M=M, G=G)


def hazard(j, b, g, d, ell=ELL):
    q = quarter_lines(j, b)
    DL = BETA ** (1 + d)
    if g == 0:
        return F(0), F(0)
    petition = DL * g * q['M'] >= Z
    p = ell * q['plow'] if petition else F(0)
    return p, g * p


def account(j, b, g, d, r, ell=ELL, a=A_HIT, c=C_CHECK, kappa=KAPPA):
    """Normalized discounted account (dynamic units) for initial filing j in cause b with
    review gain g, delay d, tracing rate r.  Returns dict with eligible, other, treasury, net,
    paid, changes, X, Y, h, p."""
    w = 1 - BETA
    D = BETA ** (1 + d)
    p, h = hazard(j, b, g, d, ell)
    X = D * h / (1 - D + D * h) if h else F(0)
    Y = D * r * a / (1 - D + D * r * a) if r * a else F(0)
    U = quarter_lines(j, b)
    star = 'R' if b == 0 else 'F'
    Us = quarter_lines(star, b)
    occ_a, occ_c = 1 - X, X * Y
    elig = 20 * (occ_a * U['elig'] + occ_c * Us['elig'])
    oth = 20 * (occ_a * U['oth'] + occ_c * Us['oth']) - 20 * E_SHARE * Z * w * p / (1 - D + D * h)
    audit = w * X * r * c / (1 - D + D * r * a) if r else F(0)
    tre = 20 * (occ_a * U['tre'] + occ_c * Us['tre']) - audit - w * kappa * X * (1 + Y)
    net = 2 * elig + oth + tre
    paid = occ_a * U['paid'] + occ_c * Us['paid']
    changes = w * X * (1 + Y)
    adopt = occ_a * U['adopt'] + occ_c * Us['adopt']
    return dict(elig=elig, oth=oth, tre=tre, net=net, paid=paid, changes=changes, X=X, Y=Y,
                h=h, p=p, adopt=adopt)


