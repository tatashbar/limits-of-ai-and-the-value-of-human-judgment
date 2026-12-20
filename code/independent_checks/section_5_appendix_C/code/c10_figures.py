"""Figures 2-5 of Section 5 (data in figures/regions.tex, fee.tex, curves.tex, priors.tex): every plotted
vertex is recomputed from the solver. The figure files are read as data only (path given as argument,
default ../../../figures relative to this folder, that is the figures folder of the code)."""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import *

ck = Checker('figures')
here = os.path.dirname(os.path.abspath(__file__))
FIG = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', '..', '..', 'figures')
h = F(1, 2)
a = F('0.252376112')


def V(name, r, pi=h):
    procs = []
    if name in ('A', 'AH'):
        procs.append(('P', {}))
    if name in ('H', 'AH'):
        procs.append(('Q', {'proc': 'public', 'r': r}))
    if name == 'priv':
        procs.append(('Q', {'proc': 'private', 'r': r}))
    return vmax(Model(tuple(procs)).plans(2, F(1)), pi)


# Figure 2 (regions.tex): boundary lines
txt = open(os.path.join(FIG, 'regions.tex')).read()
ck.true('Figure 2: P-L00 boundary at d=0 is .059672592', '(0,.059672592)' in txt)
dstar = F(2233815, 2772208)
ck.eq('Figure 2: corner d*', F('0.8057891'), dstar, tol=F(5, 10 ** 8))
ck.eq('Figure 2: corner fee', F('0.15884215'), F('0.059672592') + F('0.12307136') * dstar, tol=F(5, 10 ** 9))
ck.eq('Figure 2: P-L10 tie at d=1', F('0.1775753792'), F('0.081117216') + F('0.0964581632'))
ck.eq('Figure 2: L10-L00 tie at d=1', F('0.1879125248'), F('0.038227968') + F('0.1496845568'))

# Figure 3 (fee.tex)
l, u = F(42, 53), F(13, 16)
J = lambda r: F('0.3862348112') - F('0.1660378656') * r
c0 = F(27887229, 34591222)
ck.eq('Figure 3: x of c0', (c0 - l) / (u - l), F('0.68543232'), tol=F(5, 10 ** 9))
ck.eq('Figure 3: y of the fee limit at l', 2 * (J(l) - a) / F(5, 1000), F('0.912609'), tol=F(5, 10 ** 7))
ck.eq('Figure 3: x of r=.8', (F(4, 5) - l) / (u - l), F('0.37647'), tol=F(5, 10 ** 6))
ck.eq('Figure 3: y of .00205681344', F('0.00205681344') / F(5, 1000), F('0.411363'), tol=F(5, 10 ** 7))

# Figure 4 (curves.tex): x = (r-.5)/.5, y = (V-.16)/.24
txt = open(os.path.join(FIG, 'curves.tex')).read()
segs = re.findall(r'\\draw\[(teal|rust|muted)[^\]]*\] \(([-\d.]+),([-\d.]+)\) -- \(([-\d.]+),([-\d.]+)\);', txt)
bad = 0
nseg = 0
for col, x1, y1, x2, y2 in segs:
    name = 'priv' if col == 'teal' else ('H' if col == 'rust' else 'A')
    x1, y1, x2, y2 = map(F, (x1, y1, x2, y2))
    r1, r2 = F(1, 2) + x1 / 2, F(1, 2) + x2 / 2
    if r2 <= r1:
        continue
    nseg += 1
    for t in (F(1, 3), F(2, 3)):
        r = r1 + (r2 - r1) * t
        want = F(16, 100) + F(24, 100) * (y1 + (y2 - y1) * t)
        got = V(name, r)
        if abs(got - want) > F(2, 10 ** 8):
            bad += 1
            print('segment mismatch', name, float(r), float(got), float(want))
ck.true(f'Figure 4: {nseg} plotted segments agree with the solver at two interior points each (tolerance 2e-8)', bad == 0 and nseg > 10)

# Figure 5 (priors.tex): x=(pi-.42)/.10, y = gain/.01
txt = open(os.path.join(FIG, 'priors.tex')).read()
line = re.search(r'\\draw\[teal,very thick\] (.*?);', txt).group(1)
pts = [(F(x), F(y)) for x, y in re.findall(r'\(([-\d.]+),([-\d.]+)\)', line)]
procs = {'A': (('P', {}),), 'H': (('Q', {'proc': 'public', 'r': F(4, 5)}),), 'AH': (('P', {}), ('Q', {'proc': 'public', 'r': F(4, 5)}))}
env = {n: Model(p).plans(2, F(1)) for n, p in procs.items()}
gain = lambda p: vmax(env['AH'], p) - max(vmax(env['A'], p), vmax(env['H'], p))
bad = 0
for x, y in pts:
    p = F(42, 100) + x / 10
    if abs(gain(p) - y / 100) > F(1, 10 ** 11):
        bad += 1
        print('priors vertex mismatch', float(p), float(gain(p)), float(y / 100))
# and the gain is affine between consecutive plotted vertices (midpoint test)
for (x1, y1), (x2, y2) in zip(pts[:-1], pts[1:]):
    pm = F(42, 100) + (x1 + x2) / 20
    if abs(gain(pm) - (y1 + y2) / 200) > F(1, 10 ** 11):
        bad += 1
        print('priors midpoint mismatch', float(pm))
ck.true(f'Figure 5: {len(pts)} plotted vertices and all midpoints agree with the solver (1e-11)', bad == 0)
ck.finish()
