"""Appendix D, proof of th:price2, 'A full interval of local responses': regrets at eta = i/400
(lower-bound game on terminally certain vertices; equality with the true value relies on the
upper-bound test of check_s8_price.py at the displayed rows) and the twenty differences."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot_game import *
from profile_polytope import vertices, PROFILES
mval = lambda p: sum(p[j] * PROFILES[j][2] for j in range(8))
R = []
for i in range(0, 21):
    eta = Fr(i, 400)
    ext = [p for p in vertices(eta) if mval(p) in (0, 1)]
    cols = [Law({PROFILES[j]: p[j] for j in range(8) if p[j]}, mval(p)) for p in ext]
    vals = [game(cols, [Fr(1)] * len(cols), [off])[0] for off in ('A', 'H', 'AH')]
    R.append(vals)
    print(i, ' '.join('%.10f' % v for v in vals), flush=True)
diffs = [min(R[i][0], R[i][1]) - R[i + 1][2] for i in range(20)]
print('smallest difference %.9f (printed: exceeds .00042834)' % min(diffs))
mono = all(R[i + 1][k] >= R[i][k] - 1e-12 for i in range(20) for k in range(3))
ok = min(diffs) > .00042834 and mono
print('PASS twenty differences exceed .00042834 and regrets are nondecreasing in eta' if ok else 'FAIL')
print('RESULT: PASS' if ok else 'RESULT: FAIL')
