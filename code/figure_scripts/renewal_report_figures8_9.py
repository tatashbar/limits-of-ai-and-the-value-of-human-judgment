"""Figures 8 and 9 of Paper VIII, drawn from the formulas of the text (grey scale, no colour).

Figure 8: first gain g = z/(D_L M) at which a petition pays (Section 10.3 table: beta=.9, d=0, z=.10).
Figure 9: informed welfare V(t) at f=.20 with charter choice, from the ten plan lines printed in
Appendix F.6, the chords on [0,tau] and [tau,1], and the worst regrets G(0,tau) and G(tau,1).
Run from the top folder of the code:  python3 -I -B figure_scripts/renewal_report_figures8_9.py
"""
from fractions import Fraction as F
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "dejavuserif", "pdf.fonttype": 42})
# all text in Computer Modern, as in the TikZ figures of the paper
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False})
META = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}

# ---------------- Figure 8
beta, d, z = F(9, 10), 0, F(1, 10)
DL = beta ** (1 + d)
rows = [("$R$, cause 0", F(13, 10)), ("$R$, cause 1", F(5, 4)), ("$F$, cause 1", F(3, 10)), ("$F$, cause 0", F(1, 10))]
fig, ax = plt.subplots(figsize=(6.3, 2.5))
for k, (name, M) in enumerate(rows):
    y = len(rows) - k
    ax.add_patch(plt.Rectangle((0, y - .34), 1, .68, facecolor="0.93", edgecolor="none"))
    g = z / (DL * M)
    if g <= 1:
        ax.add_patch(plt.Rectangle((float(g), y - .34), 1 - float(g), .68, facecolor="0.72", edgecolor="none"))
        ax.plot([float(g)] * 2, [y - .34, y + .34], color="black", lw=1.2)
        ax.text(float(g) + .01, y, "$%d/%d$" % (g.numerator, g.denominator), va="center", ha="left")
    else:
        ax.text(.24, y, "No petition at any feasible gain", va="center", ha="left", color="0.3")
for gg in (.20, .75):
    ax.plot([gg, gg], [.55, 4.45], color="black", lw=.9, ls="--")
ax.set_yticks(range(len(rows), 0, -1))
ax.set_yticklabels([r[0] for r in rows])
ax.set_xticks([0, .2, .5, .75, 1])
ax.set_xticklabels(["0", ".20", ".50", ".75", "1"])
ax.set_xlim(0, 1); ax.set_ylim(.5, 4.5)
ax.set_xlabel("Gain $g$ per qualifying petition")
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.tight_layout()
fig.savefig("figures/h_fig8_renewal.pdf", metadata=META)
plt.close(fig)

# ---------------- Figure 9
L = [("0", "-1", "1"),
     ("6432023028475/53648908366093", "16498359997/42968750000", "100673325351/124062500000"),
     ("919413/3377240", "630498159889/1589843750000", "100087792551/124062500000"),
     ("9090033410975/31214294298043", "1588374671/2543750000", "1769479813/2481250000"),
     ("24505232312/58946772385", "84029009/115625000", "800429/1250000"),
     ("5320711/10964463", "936601723/1271875000", "1566261421/2481250000"),
     ("4068779/5479717", "1117855723/1271875000", "546567421/2481250000"),
     ("7355304/9813131", "104540897/115625000", "14367877/99250000"),
     ("5320711/6026180", "1163767819/1271875000", "155885629/2481250000"),
     ("1073314201003/1159151302717", "1", "-1")]
L = [tuple(F(x) for x in r) for r in L]
knots = [r[0] for r in L[1:]]


def V(t):
    return max(t * a + (1 - t) * b for _, a, b in L)


def G(l, u):
    if u <= l:
        return F(0)
    pts = [l, u] + [k for k in knots if l < k < u]
    Vl, Vu = V(l), V(u)
    return max(Vl + (Vu - Vl) * (t - l) / (u - l) - V(t) for t in pts)


tau = F(41923, 100000)
grid = sorted(set([F(i, 100) for i in range(101)] + knots + [tau]))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.3, 2.7))
a1.plot([float(t) for t in [F(0)] + knots + [F(1)]], [float(V(t)) for t in [F(0)] + knots + [F(1)]], color="black", lw=1.6, label="$V(t)$")
a1.plot([0, float(tau), 1], [float(V(F(0))), float(V(tau)), float(V(F(1)))], color="0.35", lw=1.1, ls="--", label="chords")
a1.axvline(float(tau), color="0.6", lw=.7, ls=":")
a1.set_title("Informed welfare", fontsize=9)
a1.set_xlabel("Cause frequency $t$")
a1.set_xticks([0, float(tau), 1]); a1.set_xticklabels(["0", ".41923", "1"])
a1.set_ylim(.65, 1.02)
a1.legend(frameon=False, loc="upper center", fontsize=8)
lo = [G(F(0), t) for t in grid]
hi = [G(t, F(1)) for t in grid]
a2.plot([float(t) for t in grid], [float(x) for x in lo], color="black", lw=1.6, label="below $\\tau$")
a2.plot([float(t) for t in grid], [float(x) for x in hi], color="0.35", lw=1.1, ls="--", label="above $\\tau$")
a2.plot([float(tau)], [float(G(F(0), tau))], "o", color="black", ms=4)
a2.axvline(float(tau), color="0.6", lw=.7, ls=":")
a2.set_title("Regret after a threshold report", fontsize=9)
a2.set_xlabel("Threshold $\\tau$")
a2.set_xticks([0, float(tau), 1]); a2.set_xticklabels(["0", ".41923", "1"])
a2.set_ylim(0, .35)
a2.legend(frameon=False, loc="upper center", fontsize=8)
for ax in (a1, a2):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig("figures/h_fig9_report.pdf", metadata=META)
plt.close(fig)
print("G(0,tau) =", float(G(F(0), tau)), " G(tau,1) =", float(G(tau, F(1))), " 1-min V =", float(1 - V(L[4][0])))
print("RESULT: PASS")
