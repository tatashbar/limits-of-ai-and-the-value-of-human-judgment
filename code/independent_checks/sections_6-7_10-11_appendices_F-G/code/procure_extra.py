"""Appendix F.5, last paragraph of the proof of Theorem 30: rival first actions at the fixed-filing
mixture prior, and the fair mixture of standalone intensive questions.  Exact arithmetic."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import procure as P
fails, count = [], 0
def check(name, ok, info=''):
    global count
    count += 1
    print(f"{'ok  ' if ok else 'FAIL'} {name} {info}")
    if not ok:
        fails.append(name)
for f in (F(17, 100), F(1, 5)):
    m = P.Model('AH', 'fixed', f)
    env = P.envelope(m)
    kn = [l for l, _ in env] + [F(1)]
    vals = [m.solve(x)[0] for x in kn]
    t = kn[vals.index(min(vals))]
    check(f"f={f}: minimizing prior .547785154", abs(t - F('0.547785154')) < F(1, 10 ** 9), f"{float(t):.9f}")
    best = m.solve(t)[0]
    check(f"f={f}: value .824517475-f", abs(best + f - F('0.824517475')) < F(1, 10 ** 9))
    rivals = {}
    for a in ('S', 'Q0-', 'Q0+', 'Q1-', 'Q1+', 'U-', 'U+'):
        rivals[a] = m.solve(t, first=a)[0]
    order = sorted(rivals.items(), key=lambda kv: -kv[1])
    print("     first-action values:", [(a, round(float(v), 6)) for a, v in order])
    check(f"f={f}: Q0+ best first action", order[0][0] == 'Q0+')
    check(f"f={f}: best different initial action is Q1+", order[1][0] == 'Q1+')
    check(f"f={f}: lower by more than .0018", order[0][1] - order[1][1] > F(18, 10000), f"{float(order[0][1]-order[1][1]):.6f}")
    # also stop
    stopv = max(F(0), max(P.line_value(J, t) for _, J in m.charters))
    check(f"f={f}: immediate filing worse", stopv < order[1][1])
    # H: fair mixture of the standalone intensive questions guarantees .8236 - f
    h = P.Model('H', 'fixed', f)
    q0 = h.solve(F(1, 2), first='Q0+')[1]
    q1 = h.solve(F(1, 2), first='Q1+')[1]
    mix = ((q0[0] + q1[0]) / 2, (q0[1] + q1[1]) / 2)
    check(f"f={f}: H fair mixture of Q0+ and Q1+ guarantees .8236-f", min(mix) == F('0.8236') - f, str([float(x) for x in mix]))
    check(f"f={f}: no standalone exceeds it at t=1/2", max(P.Model(o, 'fixed', f).solve(F(1, 2))[0] for o in ('A', 'H')) <= F('0.8236') - f)
print(f"\n{count} comparisons, {len(fails)} failures")
print("RESULT: PASS" if not fails else "RESULT: FAIL")
