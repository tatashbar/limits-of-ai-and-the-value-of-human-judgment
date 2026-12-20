"""Figure 1 of the text: least attainable welfare phi(r) in the coarse release of Section 3.3.

phi(r) = .65 - 5r on [.05,.10], .55 - 4r on [.10,.15], .25 - 2r on [.15,.26] (Theorem 2);
zero at r* = 11/80. Black and grey only. Run from the top folder of the code: python3 -I -B figure_scripts/profile_figure1.py [output.pdf]
(default output figures/profile.pdf)
"""
import sys
from fractions import Fraction as Fr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def phi(r):
    r = Fr(r)
    if r <= Fr(1, 10):
        return Fr(65, 100) - 5 * r
    if r <= Fr(15, 100):
        return Fr(55, 100) - 4 * r
    return Fr(25, 100) - 2 * r

knots = [Fr(5, 100), Fr(10, 100), Fr(11, 80), Fr(15, 100), Fr(26, 100)]
rstar = Fr(11, 80)
assert phi(rstar) == 0 and phi(Fr(5, 100)) == Fr(40, 100) and phi(Fr(26, 100)) == Fr(-27, 100)

plt.rcParams.update({"font.family": "serif", "font.size": 10, "pdf.fonttype": 42})
# all text in Computer Modern, as in the TikZ figures of the paper
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False})
fig, ax = plt.subplots(figsize=(6.0, 3.4))
xs = [float(k) for k in knots]
ys = [float(phi(k)) for k in knots]
ax.axvspan(0.05, float(rstar), color="0.88", zorder=0)
ax.axhline(0, color="0.5", lw=0.8)
ax.axvline(float(rstar), color="0.3", lw=0.9, ls="--")
ax.plot(xs[:3], ys[:3], color="black", lw=1.8, ls="-")
ax.plot(xs[2:], ys[2:], color="black", lw=1.8, ls=(0, (5, 2)))
ax.plot(xs, ys, "o", color="black", ms=3.5)
ax.set_xlim(0.04, 0.27)
ax.set_xticks([0.05, 0.10, float(rstar), 0.20, 0.26])
ax.set_xticklabels([".05", ".10", ".1375", ".20", ".26"])
ax.set_yticks([-0.27, -0.05, 0, 0.15, 0.40])
ax.set_yticklabels(["$-$.27", "$-$.05", "0", ".15", ".40"])  # math minus: cmr10 has no Unicode minus
ax.set_xlabel("Harmful fallbacks as a share of all offers, $r$")
ax.set_ylabel(r"Least net welfare per offer, $\phi(r)$")
ax.annotate("zero at $r_*=11/80$ (13.75% of offers,\n34.375% of refusals)", xy=(float(rstar), 0),
            xytext=(0.165, 0.22), fontsize=9, arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "figures/profile.pdf", metadata={"CreationDate": None, "ModDate": None})
print("profile figure written")
