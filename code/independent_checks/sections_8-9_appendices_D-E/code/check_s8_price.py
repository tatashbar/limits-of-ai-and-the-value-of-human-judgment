"""Section 8.6 office table (worst regrets and floors at lambda = 0) and the upper-bound test of
Appendix D (eq. cubicbound). Lower bound: exact game on the terminally certain vertices (double
oracle, exact best responses, floating LP). Upper bound: the optimal mixture is tested against
J + R - 1 + 1.492 min(t,1-t) >= 0 on every chord between vertices of the slice m = t (grid of 4001
points per chord; numerical test, not a certificate). Floors: minimum of the return
over the class, by a 4001-point search on every chord (floating point)."""
import sys, os, time, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_game import *
from profile_polytope import vertices, PROFILES
import numpy as np
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)
    ok = ok and bool(cond)


mval = lambda p: sum(p[j] * PROFILES[j][2] for j in range(8))
printed = {Fr(0): ((.767357171, .749903069, .746804357), (-.329598282, -.337189853, -.367403479)),
           Fr(1, 20): ((.796671558, .779922626, .777992950), (-.331048922, -.338411466, -.359785092)),
           Fr(1, 4): ((.881227989, .861739688, .861739688), (-.123451187, -.141330645, -.141330645)),
           Fr(1, 2): ((.888367565, .888367565, .888367565), (-.011447288, -.011447288, -.011447288))}
for eta, (regs, floors) in printed.items():
    if eta < Fr(1, 2):
        V = vertices(eta)
    else:
        V = [tuple(Fr(1) if j == i else Fr(0) for j in range(8)) for i in range(8)]
    ext = [p for p in V if mval(p) in (0, 1)]
    cols = [Law({PROFILES[j]: p[j] for j in range(8) if p[j]}, mval(p)) for p in ext]
    for k, off in enumerate(('A', 'H', 'AH')):
        val, low, w, rows, lab, pols, y = game(cols, [Fr(1)] * len(cols), [off])
        sv = [state_values(pol, off) for pol in pols]
        keys = list(sv[0].keys())
        mix = np.array([sum(float(wi) * float(s[kk]) for wi, s in zip(w, sv)) for kk in keys])
        Pm = np.array([[1.0 if keys[i][0] == PROFILES[j] else 0.0 for j in range(8)] for i in range(len(keys))])
        A1 = np.array([kk[1] for kk in keys]); A2 = np.array([kk[2] for kk in keys])
        Tz = np.array([PROFILES[j][2] for j in range(8)], dtype=float)

        def Jf(P):  # P: n x 8 array of profile laws; t = m
            tt = P @ Tz; s = (3 + tt) / 8
            arch = np.where(A1[None, :] == 1, s[:, None], 1 - s[:, None]) * np.where(A2[None, :] == 1, s[:, None], 1 - s[:, None])
            return ((P @ Pm.T) * arch) @ mix, tt
        Va = np.array([[float(x) for x in p] for p in V])
        slack, floor = 1e9, 1e9
        lam = np.linspace(0, 1, 4001)
        for a, b in itertools.combinations_with_replacement(range(len(V)), 2):
            P = lam[:, None] * Va[a][None, :] + (1 - lam[:, None]) * Va[b][None, :]
            Jv, tt = Jf(P)
            slack = min(slack, (Jv + val - 1 + 1.492 * np.minimum(tt, 1 - tt)).min())
            floor = min(floor, Jv.min())
        chk('eta=%s %s: game value %.9f = printed %.9f; lower bound %.9f; cubic slack %.1e >= 0; floor %.9f (printed %.9f)'
            % (eta, off, val, regs[k], low, slack, floor, floors[k]),
            abs(val - regs[k]) < 6e-10 and abs(val - low) < 1e-9 and slack > -1e-9 and abs(floor - floors[k]) < 2e-9)
print('RESULT: PASS' if ok else 'RESULT: FAIL')
