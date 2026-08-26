"""Figure for the note: Fq.pdf.

Run from the paper2/ directory with the project virtualenv:

    ../.venv/bin/python figures/make_figures.py

Vector PDF, 5 inches wide, serif, untitled (the caption carries the
description).  The curves use exactly the closed form of Definition 0.2 of
theorems/deformed_factorial.md,

    alpha        = (1-q)/q
    F_q(x)       = W(alpha * Gamma(x+1) * exp(alpha * T(x))) / alpha
    T(x)         = x(x+1)/2

with the two endpoints drawn as the envelopes they are: F_0 = T and
F_1 = Gamma(.+1).  The marked points are the two rank-invariant points
(1,1) and (3,6) of Proposition 1.4 (T = Gamma(.+1) exactly on {1,3}).
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mp, mpf, lambertw, exp, gamma

mp.dps = 30

OUT = os.path.dirname(os.path.abspath(__file__))

# restrained palette: two accents for the interior q, a neutral for the
# envelopes, matching paper/figures/make_figures.py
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


def tri(x):
    return x * (x + 1) / 2


def F(q, x):
    """The deformed factorial, closed form (Definition 0.2); q in (0,1)."""
    al = (1 - q) / q
    return lambertw(al * gamma(x + 1) * exp(al * tri(x))) / al


def curve(q, xs):
    if q == 0:
        return [float(tri(x)) for x in xs]
    if q == 1:
        return [float(gamma(x + 1)) for x in xs]
    return [float(F(q, x).real) for x in xs]


def grid(lo, hi, n):
    lo, hi = mpf(lo), mpf(hi)
    return [lo + (hi - lo) * k / (n - 1) for k in range(n)]


def figure():
    qs = [(mpf(0), GREY, "--", 1.2, r"$q = 0$:  $T(x)$"),
          (mpf('0.25'), BLUE, "-", 1.3, r"$q = 1/4$"),
          (mpf('0.5'), MID, "-", 1.3, r"$q = 1/2$"),
          (mpf('0.75'), BRICK, "-", 1.3, r"$q = 3/4$"),
          (mpf(1), GREY, "-", 1.2, r"$q = 1$:  $\Gamma(x+1)$")]

    xs_a = grid('-0.9', 6, 260)
    xs_b = grid('0.8', '3.4', 160)
    xf_a = [float(x) for x in xs_a]
    xf_b = [float(x) for x in xs_b]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(5.0, 2.6),
        gridspec_kw={"width_ratios": [1.28, 1.0], "wspace": 0.28})

    for q, col, ls, lw, lab in qs:
        ya = curve(q, xs_a)
        if q == 0:  # T <= 0 on (-1,0]: the log axis cannot show it
            pts = [(x, y) for x, y in zip(xf_a, ya) if y > 0.02]
            ax1.plot([p[0] for p in pts], [p[1] for p in pts],
                     color=col, ls=ls, lw=lw, label=lab)
        else:
            ax1.plot(xf_a, ya, color=col, ls=ls, lw=lw, label=lab)
        ax2.plot(xf_b, curve(q, xs_b), color=col, ls=ls, lw=lw)

    for ax in (ax1, ax2):
        for x0, y0 in ((1.0, 1.0), (3.0, 6.0)):
            ax.plot([x0], [y0], marker="o", ms=3.6, color=DARK, zorder=5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlabel(r"$x$")

    ax1.set_yscale("log")
    ax1.set_xlim(-1.0, 6.0)
    ax1.set_ylim(0.02, 2000)
    ax1.axvline(0.0, color="#bbbbbb", lw=0.6, zorder=0)
    ax1.annotate(r"$(1,1)$", xy=(1.0, 1.0), xytext=(1.05, 0.28),
                 fontsize=7.5, color=DARK)
    ax1.annotate(r"$(3,6)$", xy=(3.0, 6.0), xytext=(3.15, 2.1),
                 fontsize=7.5, color=DARK)
    ax1.legend(loc="lower right", fontsize=7, handlelength=1.6,
               borderaxespad=0.2, labelspacing=0.25)

    ax2.set_xlim(0.8, 3.4)
    ax2.set_ylim(0.0, 9.0)
    ax2.annotate(r"$(1,1)$", xy=(1.0, 1.0), xytext=(0.92, 1.7),
                 fontsize=7.5, color=DARK)
    ax2.annotate(r"$(3,6)$", xy=(3.0, 6.0), xytext=(2.42, 6.6),
                 fontsize=7.5, color=DARK)

    fig.savefig(os.path.join(OUT, "Fq.pdf"), format="pdf",
                bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    figure()
    print("wrote", os.path.join(OUT, "Fq.pdf"))
