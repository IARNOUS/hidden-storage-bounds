"""Figure 1. Run with Python 3, NumPy and Matplotlib, without external data."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

folder = Path(__file__).resolve().parent
plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 10,
    "axes.labelsize": 10.6, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 3,
    "ytick.major.size": 3, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.pad": 3, "ytick.major.pad": 3, "axes.labelpad": 2,
    "svg.fonttype": "path", "svg.hashsalt": "reservoir-areas", "pdf.fonttype": 42
})
Q, theta = 3., .5
t = np.linspace(0., 1., 501)
q = Q - (Q-theta)*t
A = (Q+theta)/2

def upper_limit(area):
    return (A-theta*area)/(1-theta)

# For this affine record, L_n is the area of a right triangle.
def triangle(n):
    return (n-1)**2/(2*(Q-theta))

fig = plt.figure(figsize=(6.72, 1.72))
left = fig.add_axes([.078, .239, .333, .685])
right = fig.add_axes([.629, .239, .338, .685])
fig.text(.001, .916, "(a)", fontsize=10)
fig.text(.469, .916, "(b)", fontsize=10)
number = FuncFormatter(lambda x, _: f"{x:g}")
for axis in (left.xaxis, left.yaxis, right.xaxis):
    axis.set_major_formatter(number)

# First fill the larger triangle, then the part shared by both counts.
for n, color in ((3, ".878"), (2, ".57")):
    K = Q-n+1
    crossing = (Q-K)/(Q-theta)
    left.fill([0, 0, crossing], [Q, K, K], fc=color, ec="none")
    left.plot([0, 1.01], [K, K], color=".2", lw=.75, ls=(0, (4.1, 2.3)))
    left.plot([crossing, crossing], [0, K], color=".40", lw=.7, ls=(0, (1.3, 2)))
    left.plot(crossing, K, "ko", ms=2.75, zorder=3)
    left.text(1.04, K, f"$K_{n}$", va="center", ha="left")
left.plot(t, q, color="k", lw=1.15)
left.text(.09, 2.16, "$L_2$", fontsize=10)
left.text(.649, 1.545, "$q(t)$", fontsize=10)
left.set(xlim=(0, 1.02), ylim=(0, 3.12), xticks=np.arange(0, 1.01, .2),
         yticks=[0, 1, 2, 3], xlabel="Time  $t$", ylabel="Total outflow")

# Hollow endpoints denote strict inequalities, including C > A.
rows = [("Final readings", A, upper_limit(0), False),
        ("Record,  $n=2$", A, upper_limit(triangle(2)), False),
        ("Record,  $n=3$", A, upper_limit(triangle(3)), False),
        ("$n=2$,  $C_i"+r"\geq 1$", 2., upper_limit(1), True)]
for j, (_, lo, hi, closed) in enumerate(rows):
    y = 3-j
    right.plot([lo, hi], [y]*2, "-o", color="k", lw=1., ms=4.0,
               mfc="black" if closed else "white", mew=.9)
    right.text(hi+.078, y, f"{hi:.1f}", va="center", ha="left", fontsize=9.6)
right.spines["left"].set_visible(False)
right.spines["bottom"].set_bounds(1.75, 3.5)
right.set(xlim=(1.68, 3.8), ylim=(-.53, 3.45), xticks=[1.75, 2., 2.5, 3., 3.5],
          yticks=[3, 2, 1, 0], yticklabels=[r[0] for r in rows], xlabel="Total initial volume  $C$")
right.tick_params(axis="y", length=0, pad=3)

for ext in ("pdf", "svg"):
    metadata = {"CreationDate": None, "ModDate": None} if ext == "pdf" else {"Date": None}
    fig.savefig(folder/("reservoirs."+ext), metadata=metadata)
plt.close(fig)
