"""Figure 7 of Paper VIII: joint net value less the better standalone value at the ten-point, three-date
benchmark of Section 9.7, varying one parameter at a time (new barrier nu, stale key gamma, reach rho).

The gain is piecewise affine in each parameter (Theorem 25). The nodes below are the merged policy
intersections with the gain at each node, in dynamic units (.05 original); they are recomputed in exact
arithmetic by the check program of Section 9.7 (agreement to 1e-9). Drawn in black and grey.
Run from the top folder of the code:  python3 -I -B figure_scripts/investigation_gain_regions_figure7.py
"""
from fractions import Fraction as F
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
# all text in Computer Modern, as in the TikZ figures of the paper
matplotlib.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False})

NU = [(0.0, 0.004828138), (0.015384615, 0.004788677), (0.096168473, 0.004581471), (0.098514477, 0.006730365),
      (0.140447683, 0.055408211), (0.157894737, 0.082072994), (0.182389937, 0.121053754),
      (0.187378168, 0.129868977), (0.304109768, 0.144530989), (0.33817337, 0.14880953),
      (0.377603267, 0.126606732), (0.384457405, 0.122747198), (0.478481013, 0.069802925),
      (0.541553181, 0.03428727), (0.581993569, 0.032558977), (0.605197055, 0.033163461),
      (0.662312407, 0.021463463), (0.738213626, 0.005915206), (0.767089618, 0.0), (0.891102086, 0.0),
      (0.911634105, 0.0), (0.933713519, 0.0), (1.0, 0.0)]
GAMMA = [(0.0, 0.12972608), (0.026785714, 0.141718949), (0.116071429, 0.181695177), (0.117647059, 0.180988875),
         (0.375, 0.11723584), (0.565217391, 0.070114031), (0.900269353, 0.005294118), (0.9347915, 0.0),
         (0.947916667, 0.0), (1.0, 0.0)]
RHO = [(0.0, 0.0), (0.21869323, 0.0), (0.368456812, 0.027404502), (0.609375, 0.10913752),
       (0.689655172, 0.136373076), (0.765625, 0.1686436), (1.0, 0.1482016)]

# (title, nodes, maximizer and maximum gain, tie point) with the exact fractions of Theorem 25
PANELS = [
    (r"New barrier $\nu$", NU, (F(2329, 6887), F(320266011, 2152187500)), F(2455269, 3200759)),
    (r"Stale key $\gamma$", GAMMA, (F(13, 112), F(1987291, 10937500)), F(223991, 239616)),
    (r"Reach factor $\rho$", RHO, (F(49, 64), F(421609, 2500000)), F(625275, 2859142)),
]

fig, axes = plt.subplots(1, 3, figsize=(6.4, 2.1), sharey=True)
for ax, (title, pts, (xm, ym), tie) in zip(axes, PANELS):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.fill_between(xs, ys, 0, color="0.88", linewidth=0)
    ax.plot(xs, ys, color="black", linewidth=1.4)
    ax.plot([float(xm)], [float(ym)], marker="o", markersize=4.5, color="black")
    ax.plot([float(tie)], [0], marker="o", markersize=5, markerfacecolor="white", markeredgecolor="black",
            clip_on=False, zorder=5)
    ax.plot([float(tie), float(tie)], [0.009, 0.074], color="black", linestyle=":", linewidth=0.9)
    ax.text(float(tie), 0.084, "%.4f" % float(tie), ha="center", fontsize=8,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_title(title, fontsize=9)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.2)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", ".5", "1"])
    ax.set_yticks([0, 0.1, 0.2])
    ax.set_yticklabels(["0", ".1", ".2"])
    ax.grid(axis="y", color="0.8", linewidth=0.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
fig.tight_layout()
fig.savefig("figures/investigation_gain_regions.pdf", metadata={"CreationDate": None, "ModDate": None})
print("wrote figures/investigation_gain_regions.pdf")
