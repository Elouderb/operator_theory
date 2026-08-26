"""Figures for the paper: bifurcation.pdf and locus.pdf.

Run from the paper/ directory with the project virtualenv:

    ../.venv/bin/python figures/make_figures.py

Both figures are vector PDFs, 5 inches wide, serif, untitled (captions carry
the description).  The bifurcation curves use exactly the formulas verified in
verify_construction_A.py:

    alpha   = (1-q)/q
    a_+(q)  = W(alpha * exp(alpha + 1/e)) / alpha
    L_-(q)  = W(2*alpha/e) / (2*alpha)
    a_-(q)  = W(alpha * exp(alpha + log(L_-)/L_-)) / alpha
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mpf, lambertw, log, exp, e as E

OUT = os.path.dirname(os.path.abspath(__file__))

# restrained two-colour palette plus a neutral for reference lines
BLUE = "#1f3b73"
BRICK = "#a5432a"
GREY = "#7a7a7a"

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


def alpha(q):
    return (1 - q) / q


def a_plus(q):
    al = alpha(q)
    return lambertw(al * exp(al + 1 / E)) / al


def L_minus(q):
    al = alpha(q)
    return lambertw(2 * al / E) / (2 * al)


def a_minus(q):
    al = alpha(q)
    Lm = L_minus(q)
    return lambertw(al * exp(al + log(Lm) / Lm)) / al


def bifurcation():
    n = 400
    qs = [mpf('0.05') + (mpf('0.999') - mpf('0.05')) * k / (n - 1) for k in range(n)]
    ap = [float(a_plus(q).real) for q in qs]
    am = [float(a_minus(q).real) for q in qs]
    qf = [float(q) for q in qs]

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(5.0, 3.5), sharex=True,
        gridspec_kw={"height_ratios": [1, 1], "hspace": 0.12})

    ax1.plot(qf, ap, color=BLUE, lw=1.6)
    ax1.axhline(float(E ** (1 / E)), color=GREY, ls="--", lw=0.9)
    ax1.text(0.07, float(E ** (1 / E)) - 0.022, r"$e^{1/e}$", color=GREY,
             va="top", fontsize=8)
    ax1.set_ylabel(r"$a_+(q)$")
    ax1.set_ylim(1.0, 1.50)

    ax2.plot(qf, am, color=BRICK, lw=1.6)
    ax2.axhline(float(E ** (-E)), color=GREY, ls="--", lw=0.9)
    ax2.text(0.07, float(E ** (-E)) * 1.5, r"$e^{-e}$", color=GREY, fontsize=8)
    ax2.set_yscale("log")
    ax2.set_ylabel(r"$a_-(q)$   (log scale)")
    ax2.set_xlabel(r"$q$")
    ax2.set_ylim(1e-18, 3.0)

    for ax in (ax1, ax2):
        ax.set_xlim(0.05, 1.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.savefig(os.path.join(OUT, "bifurcation.pdf"), format="pdf",
                bbox_inches="tight")
    plt.close(fig)


def locus():
    lo, hi = 0.5, 6.0
    n = 800

    # L_1 : a + b = ab, i.e. b = a/(a-1) on a > 1
    a1, b1 = [], []
    for k in range(n):
        a = 1.0 + (hi - 1.0) * (k + 1) / n
        b = a / (a - 1.0)
        if lo <= b <= hi:
            a1.append(a)
            b1.append(b)

    # L_2 : a^b = ab, i.e. a = b^(1/(b-1)); a -> e as b -> 1
    a2, b2 = [], []
    for k in range(n + 1):
        b = lo + (hi - lo) * k / n
        a = float(E) if abs(b - 1.0) < 1e-9 else b ** (1.0 / (b - 1.0))
        if lo <= a <= hi:
            a2.append(a)
            b2.append(b)

    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    ax.plot(a1, b1, color=BLUE, lw=1.6, label=r"$\mathcal{L}_1:\ a + b = ab$")
    ax.plot(a2, b2, color=BRICK, lw=1.6, label=r"$\mathcal{L}_2:\ a^b = ab$")
    ax.plot([2.0], [2.0], marker="o", ms=4.5, color="#222222", zorder=5)
    ax.annotate(r"$(2,2)$", xy=(2.0, 2.0), xytext=(2.25, 2.35),
                fontsize=8, color="#222222")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$a$")
    ax.set_ylabel(r"$b$")
    ax.legend(loc="upper right", fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.savefig(os.path.join(OUT, "locus.pdf"), format="pdf",
                bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    bifurcation()
    locus()
    print("wrote", os.path.join(OUT, "bifurcation.pdf"))
    print("wrote", os.path.join(OUT, "locus.pdf"))
