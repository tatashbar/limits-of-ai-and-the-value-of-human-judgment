"""Sections 8.6-8.7: starting probabilities of the optimal lotteries and the procurement lottery
lines (lower-bound game on the terminally certain vertices, lambda = 0; the upper bound for the
fee-free rows is tested in check_s8_price.py)."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_game import *
from profile_polytope import vertices, PROFILES
mval = lambda p: sum(p[j] * PROFILES[j][2] for j in range(8))
ok = True


def chk(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)
    ok = ok and bool(cond)


lines = {Fr(0): [(.746804357, .796893950), (.747428616, .320054777), (.749903069, 0)],
         Fr(1, 20): [(.777992950, .462358747), (.778186539, .311214593), (.779922626, 0)]}
starts = {Fr(0): ('AH', {"('L',)": .796894, "('P', 'plain')": .203106}),
          Fr(1, 20): ('AH', {"('L',)": .462359, "('P', 'public')": .471705, "('P', 'plain')": .065936}),
          Fr(1, 4): ('H', {"('Da',)": .124512, "('P', 'public')": .875488})}
for eta in (Fr(0), Fr(1, 20), Fr(1, 4)):
    ext = [p for p in vertices(eta) if mval(p) in (0, 1)]
    cols = [Law({PROFILES[j]: p[j] for j in range(8) if p[j]}, mval(p)) for p in ext]
    off, want = starts[eta]
    val, low, w, rows, lab, pols, y = game(cols, [Fr(1)] * len(cols), [off])
    first = {}
    for wi, pol in zip(w, pols):
        if wi > 1e-9:
            first[str(pol[()])] = first.get(str(pol[()]), 0) + wi
    chk('eta=%s %s: first-action probabilities %s' % (eta, off, {k: round(v, 6) for k, v in first.items()}),
        set(first) == set(want) and all(abs(first[k] - want[k]) < 1e-6 for k in want))
    if eta in lines:
        for f in (Fr(0), Fr(1, 1000), Fr(2, 1000), Fr(4, 1000), Fr(6, 1000), Fr(1, 100)):
            val, low, w, rows, lab, pols, y = game(cols, [Fr(1)] * len(cols), ['A', 'H', 'AH'], fee={'AH': f})
            env = min(a + wj * float(f) for a, wj in lines[eta])
            chk('eta=%s f=%s: lottery regret %.9f = lower envelope of printed lines %.9f' % (eta, float(f), val, env),
                abs(val - env) < 2e-9 and abs(val - low) < 1e-9)
print('RESULT: PASS' if ok else 'RESULT: FAIL')
