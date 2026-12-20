"""Paper VIII, Section 1: numbers and claims of the introduction that rest on the dynamic
model, recomputed with the independent solver dynamic.py.
  - best public procedure at equal priors: .358898 (r=.75), .252179 (r=.80), .180400 (r=1);
  - an optional perfect private reading: .298673;
  - on a refusal record a positive reading lowers the posterior of + under private review
    and raises it to one under public review (r=.8).
Run: python3 -I -B intro_claims.py   (from the code folder)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dynamic import Solver, F, pilot_law, BASE

fails = []


def check(name, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {name}: got {got} want {want}")
    if not ok:
        fails.append(name)


half = F(1, 2)
r6 = lambda x: f"{float(x):.6f}".replace('0.', '.', 1)
for r, want in [(F('.75'), '.358898'), (F('.8'), '.252179'), (F(1), '.180400')]:
    check(f"public procedure value at r={r}", r6(Solver(procs=(('public', None),), acc=r).V(half)), want)
check("optional perfect private reading", r6(Solver(procs=(('plain', None), ('private', None)), acc=F(1)).V(half)), '.298673')

P = dict(BASE); P['acc'] = F('.8')
post = lambda Km, Kp: Kp / (Km + Kp)
recs = {k: (Km, Kp) for (k, Km, Kp, t, due) in pilot_law(P, 'private', F(0))[1]}
pN = post(*recs[('N', 1)])
plain = {k: (Km, Kp) for (k, Km, Kp, t, due) in pilot_law(P, 'plain', F(0))[1]}
p0 = post(*plain[('N', None)])
print(f"     private: P(+|N)={p0} ({float(p0):.4f}), P(+|N,Y=1)={pN} ({float(pN):.4f})")
check("private: positive reading on a refusal lowers the posterior", (pN < p0, pN < half), (True, True))
pub = {k: (Km, Kp) for (k, Km, Kp, t, due) in pilot_law(P, 'public', F(0))[1]}
check("public: positive reading on a refusal gives posterior one", post(*pub[('N', 1)]), F(1))
print("RESULT:", "PASS" if not fails else "FAIL " + str(fails))
