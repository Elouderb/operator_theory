"""Figure for paper 3: locus.pdf.

Run from the paper3/ directory with the project virtualenv:

    ../.venv/bin/python figures/make_figures.py

Vector PDF, 5.4 inches wide, two panels, serif, untitled (the caption carries
the description).  House style follows paper2/figures/make_figures.py.

Everything drawn is a closed form of the manuscript:

    L_1  : a + b = ab                     (Definition 2.1)
    L_2  : a^b = ab, the FULL zero set    (Definition 2.1)
           = {a = b^{1/(b-1)}, b != 1}  u  {b = 1}
           -- both branches, meeting at (e,1); the b < 1 branch carries the
              witness (4, 1/2), which is on L_2 and not on L_1.
    Gamma: L_u = R_v, with
           L_u(a,b) = ab(ab - a - b),  R_v(a,b) = (b-1) ln a - ln b
           (the two one-sided rank tangents at r = 2, Section 6).

Marked points: (2,2) = L_1 n L_2, the unique C^3 / analytic point; and the
second C^2 point (a_2, b_2) = (0.363248758..., 1.296444894...), which the
manuscript reports as computer-assisted.  Both are recomputed here at 40
digits and asserted, so the figure cannot silently disagree with the text.
"""

import os

import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mp, mpf, mpmathify, exp, log, findroot

mp.dps = 40

OUT = os.path.dirname(os.path.abspath(__file__))

# restrained palette, matching paper2/figures/make_figures.py
BLUE = "#1f3b73"
MID = "#5d5aa0"
BRICK = "#a5432a"
GREY = "#7a7a7a"
DARK = "#222222"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif"],
    "font.size": 9,
    "axes.linewidth": 0.7,
    "axes.edgecolor": "#444444",
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})

A2 = mpmathify("0.363248758185884206674568137902")
B2 = mpmathify("1.29644489472669864728668210107")


def Lu(a, b):
    return a * b * (a * b - a - b)


def Rv(a, b):
    return (b - 1) * log(a) - log(b)


def gap(a, b):
    return Lu(a, b) - Rv(a, b)


def grid(lo, hi, n):
    lo, hi = mpf(lo), mpf(hi)
    return [lo + (hi - lo) * k / (n - 1) for k in range(n)]


def loci_one(alo, ahi, n):
    """L_1: b = a/(a-1); meets the quadrant only for a > 1."""
    xs = grid(alo, ahi, n)
    return [float(a) for a in xs], [float(a / (a - 1)) for a in xs]


def loci_two(blo, bhi, n):
    """One branch of L_2: a = b^{1/(b-1)}, parametrised by b."""
    bs = grid(blo, bhi, n)
    return ([float(exp(log(b) / (b - 1))) for b in bs], [float(b) for b in bs])


def gamma_contour(ax, xlim, ylim, n=900):
    """Gamma = {L_u = R_v}, drawn as the zero contour of L_u - R_v.

    A contour finds every component in the window, which a graph-wise
    continuation in b would not: Gamma is not a graph over either axis.
    """
    eps = 1e-9
    A = np.linspace(max(xlim[0], eps), xlim[1], n)
    B = np.linspace(max(ylim[0], eps), ylim[1], n)
    AA, BB = np.meshgrid(A, B)
    G = AA * BB * (AA * BB - AA - BB) - ((BB - 1) * np.log(AA) - np.log(BB))
    return ax.contour(AA, BB, G, levels=[0.0], colors=[MID],
                      linewidths=1.25, linestyles=[(0, (5, 2))], zorder=2)


def check():
    """The two marked points are on the curves the caption says they are."""
    assert abs(gap(A2, B2)) < mpf(10) ** -25
    assert abs(Lu(A2, B2) - (-2 * (A2 * B2 - 1) ** 2)) < mpf(10) ** -25
    assert abs(gap(2, 2)) < mpf(10) ** -30
    assert abs(2 + 2 - 2 * 2) < mpf(10) ** -30
    assert abs(mpf(4) ** mpf("0.5") - 4 * mpf("0.5")) < mpf(10) ** -30
    return float(Lu(A2, B2))


def draw(ax, xlim, ylim, zoom):
    a1x, a1y = loci_one("1.02", 60, 900)
    ax.plot(a1x, a1y, color=BLUE, lw=1.4, zorder=3,
            label=r"$\mathcal{L}_1:\ a+b=ab$" if not zoom else None)

    # L_2, upper branch b > 1 (from (e,1) to (1,inf)) and lower branch b < 1
    u2x, u2y = loci_two("1.0005", 60, 900)
    l2x, l2y = loci_two("0.02", "0.9995", 900)
    lab = r"$\mathcal{L}_2:\ a^{b}=ab$ (full)" if not zoom else None
    ax.plot(u2x, u2y, color=BRICK, lw=1.4, zorder=3, label=lab)
    ax.plot(l2x, l2y, color=BRICK, lw=1.4, zorder=3)
    ax.plot([xlim[0], xlim[1]], [1, 1], color=BRICK, lw=1.4, zorder=3)

    gamma_contour(ax, xlim, ylim)
    if not zoom:
        ax.plot([], [], color=MID, lw=1.25, ls=(0, (5, 2)),
                label=r"$\Gamma:\ L_u=R_v$")

    ax.plot([2], [2], "o", ms=4.2, mfc=DARK, mec=DARK, zorder=5)
    ax.plot([float(A2)], [float(B2)], "o", ms=4.2, mfc="white",
            mec=DARK, mew=1.0, zorder=5)
    if not zoom:
        ax.plot([4], [0.5], "s", ms=3.4, mfc="white", mec=BRICK, mew=1.0,
                zorder=5)

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(r"$a$", labelpad=1.5)
    ax.set_ylabel(r"$b$", labelpad=1.5)


def figure():
    val = check()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(5.4, 2.55),
                                   gridspec_kw={"wspace": 0.30})

    draw(ax1, (0.0, 5.0), (0.0, 5.0), zoom=False)
    ax1.annotate(r"$(2,2)$", xy=(2, 2), xytext=(2.28, 2.34),
                 fontsize=7.5, color=DARK)
    ax1.annotate(r"$(4,\frac{1}{2})$", xy=(4, 0.5), xytext=(3.22, 0.22),
                 fontsize=7.5, color=BRICK)
    ax1.annotate(r"$b=1$", xy=(4.6, 1.0), xytext=(4.28, 0.72),
                 fontsize=7, color=BRICK)
    ax1.annotate(r"$(a_2,b_2)$", xy=(float(A2), float(B2)),
                 xytext=(0.80, 0.40), fontsize=7.5, color=DARK,
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=DARK,
                                 shrinkA=1, shrinkB=3))
    ax1.legend(loc="upper right", fontsize=6.8, handlelength=1.9,
               borderaxespad=0.25, labelspacing=0.28)

    draw(ax2, (1.2, 3.4), (1.2, 3.4), zoom=True)
    ax2.annotate(r"$(2,2)$", xy=(2, 2), xytext=(2.12, 2.22),
                 fontsize=7.5, color=DARK)
    ax2.set_xticks([1.5, 2.0, 2.5, 3.0])
    ax2.set_yticks([1.5, 2.0, 2.5, 3.0])

    fig.savefig(os.path.join(OUT, "locus.pdf"), format="pdf",
                bbox_inches="tight")
    plt.close(fig)
    return val


if __name__ == "__main__":
    v = figure()
    print("wrote", os.path.join(OUT, "locus.pdf"))
    print("L_u = R_v = %.12f at (a_2,b_2)" % v)
