"""Figure 6 of Paper VIII: fees below which joint authority (office AH) strictly improves on the best
standalone choice, at lambda = 0.

The four end points are the break-even fees of the office table of Section 8.6 and the last breakpoints
of the lottery table of Section 8.7 (in thousandths of a dynamic unit). Drawn in black and grey.
Run from the top folder of the code:  python3 -I -B figure_scripts/joint_office_fees_figure6.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
# all text in Computer Modern, as in the TikZ figures of the paper
matplotlib.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False})

# (row label, fee in units of .001 dynamic units)
ROWS = [
    (r"$\eta=$ 0, fixed office", 3.098712),
    (r"$\eta=$ 0, lottery", 7.731339),
    (r"$\eta=$ .05, fixed office", 1.929676),
    (r"$\eta=$ .05, lottery", 5.578423),
]

fig, ax = plt.subplots(figsize=(6.0, 1.9))
for k, (lab, fee) in enumerate(ROWS):
    y = len(ROWS) - 1 - k
    ax.plot([0, 8], [y, y], color="0.85", linewidth=6, solid_capstyle="butt")
    ax.plot([0, fee], [y, y], color="black", linewidth=6, solid_capstyle="butt")
    ax.plot([fee], [y], marker="o", markersize=6, markerfacecolor="white", markeredgecolor="black")
    ax.text(fee + 0.15, y + 0.22, "%.3f" % fee, fontsize=8)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[0] for r in reversed(ROWS)])
ax.set_xlim(0, 8.6)
ax.set_ylim(-0.6, len(ROWS) - 0.4)
ax.set_xticks([0, 2, 4, 6, 8])
ax.set_xlabel("setup fee $f$ (thousandths of a dynamic unit)")
for side in ("top", "right", "left"):
    ax.spines[side].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.tight_layout()
fig.savefig("figures/joint_office_fees.pdf", metadata={"CreationDate": None, "ModDate": None})
print("wrote figures/joint_office_fees.pdf")
