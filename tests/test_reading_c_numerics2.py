"""Reading C numerics, part 2 (card 035e899b): the singularity at z = +1 and
linear combinations.  Driven by tests/test_reading_c_numerics.py --- run that."""
import numpy as np
import mpmath as mp
from test_reading_c_numerics import D_closed, P1, P3


def test_4_singularity_at_plus_one(check, c1, c3, N, FULL):
    """Fit D(1-u) ~ A/u + B ln(1/u) + C  (the span shape) and look at what is left."""
    mp.mp.dps = 50
    print("\n== 4. nature of the singularity at z = +1 ==")
    us = [mp.mpf(10) ** -k for k in range(1, 8)]
    Dv = {}
    for nm, P in (("e1", P1), ("e3", P3)):
        for u in us:
            Dv[nm, u] = D_closed(1 - u, P, J=400)
    print("     sol  u-window     A            B            C")
    smallAB = []
    for nm in ("e1", "e3"):
        for i in range(5):
            M, b = mp.matrix(3, 3), mp.matrix(3, 1)
            for r, u in enumerate(us[i:i + 3]):
                M[r, 0], M[r, 1], M[r, 2], b[r] = 1 / u, mp.log(1 / u), 1, Dv[nm, u]
            s = mp.lu_solve(M, b)
            print("     %-4s 1e-%d..1e-%d  %11.3e  %11.3e  %.9f"
                  % (nm, i + 1, i + 3, float(s[0]), float(s[1]), float(s[2])))
            if i == 4:
                smallAB.append((abs(s[0]), abs(s[1]), abs(s[2] - 2)))
    check("4a  pole/log coefficients A, B -> 0 and C -> D(1) = 2 (no span-type blow-up)",
          all(a < 1e-10 and b < 1e-4 and c < 1e-3 for a, b, c in smallAB),
          "|A|,|B|,|C-2| = " + ", ".join("%.1e/%.1e/%.1e" % t for t in smallAB))
    print("     residual 2 - D(1-u) and 2 - D(1-u) - 2 P'(1) u:")
    resid = []
    for nm, dp in (("e1", 2), ("e3", 6)):
        row = [(u, 2 - Dv[nm, u], 2 - Dv[nm, u] - dp * u) for u in us[:5]]
        resid.append(row)
        print("     %-4s " % nm + "  ".join("u=1e-%d: %s / %s"
              % (int(-mp.log10(u)), mp.nstr(a, 6), mp.nstr(b, 6)) for u, a, b in row))
    check("4b  2 - D(1-u) = 2 P'(1) u + O(u^2), one sign, no oscillation",
          all(a > 0 and abs(b) < 10 * float(u) ** 2 for row in resid for u, a, b in row), "")

    # one-sided Taylor coefficients at z = 1: g_k = D^(k)(1)/k! = sum_n C(n,k) c_n
    # (all terms positive: cancellation-free).  g_k^(1/k) -> infinity  <=>  radius 0.
    ks = list(range(2, (40 if FULL else 26), 2))
    slopes, qs = [], []
    for nm, c in (("e1", c1), ("e3", c3)):
        g = [mp.fsum(mp.binomial(n, k) * c[n] for n in range(k, N + 1)) for k in ks]
        r = [float(gk ** (mp.mpf(1) / k)) for gk, k in zip(g, ks)]
        q = [float((gk / mp.factorial(k)) ** (mp.mpf(1) / k)) for gk, k in zip(g, ks)]
        print("     %s: g_k^(1/k) = %s" % (nm, ["%.2f" % v for v in r]))
        print("     %s: (g_k/k!)^(1/k) = %s" % (nm, ["%.3f" % v for v in q]))
        h = len(ks) // 2
        slopes.append(np.polyfit(np.array(ks[h:], dtype=float), np.array(r[h:]), 1)[0])
        qs.append(q[-1])
    check("4c  D is C^infty at z=1 (all g_k finite) but g_k^(1/k) grows linearly in k =>"
          " Taylor radius 0 at z=1, with g_k ~ k! q^k (Gevrey-1)",
          all(0.15 < s < 0.45 for s in slopes) and all(0.5 < q < 1.0 for q in qs),
          "slopes %s (predicted 1/(2e ln 2) = %.3f), q = %s"
          % (["%.3f" % s for s in slopes], 1 / (2 * np.e * np.log(2)),
             ["%.3f" % q for q in qs]))


def test_5_combinations(check, c1, c3, N):
    """Does some combination D_e1 - lam D_e3 become analytic at +-1?"""
    print("\n== 5. linear combinations: is the singularity ever cancelled? ==")
    ns = [n for n in range(N // 2, N + 1, 2)]
    rat = [c1[n] / c3[n] for n in ns]
    spread = max(abs(r / rat[-1] - 1) for r in rat)
    print("     c_n(e1)/c_n(e3) = %s (constant to %.1e over n = %d..%d)"
          % (mp.nstr(rat[-1], 25), float(spread), ns[0], ns[-1]))
    check("5a  leading singular amplitudes are proportional: c_n(e1)/c_n(e3) -> lam",
          spread < 1e-15, "spread %.2e" % float(spread))
    lam = rat[len(rat) // 2]
    d = {n: c1[n] - lam * c3[n] for n in range(2, N + 1, 2)}
    sub = [n for n in range(60, min(N // 2, 900) + 1, 2) if d[n] != 0]
    x = np.array(sub, dtype=float)
    y = np.array([float(mp.log(abs(d[n]))) for n in sub])
    r_sq = np.abs(y - np.vstack([np.ones_like(x), np.sqrt(x)]).T @
                  np.linalg.lstsq(np.vstack([np.ones_like(x), np.sqrt(x)]).T, y, rcond=None)[0]).max()
    r_ge = np.abs(y - np.vstack([np.ones_like(x), x]).T @
                  np.linalg.lstsq(np.vstack([np.ones_like(x), x]).T, y, rcond=None)[0]).max()
    sgn = [n for n in sub[1:] if mp.sign(d[n]) != mp.sign(d[n - 2])]
    print("     |c_n(e1) - lam c_n(e3)|: sqrt(n)-fit maxres %.2f, geometric-fit maxres %.2f"
          % (r_sq, r_ge))
    print("     sign changes of the difference at n = %s ..." % sgn[:12])
    check("5b  the difference still decays sub-exponentially (radius stays 1): "
          "sqrt(n) model beats a geometric one", r_sq < r_ge, "%.2f vs %.2f" % (r_sq, r_ge))
    check("5c  the difference oscillates in sign (a second, complex singular mode)",
          len(sgn) > 8, "%d sign changes" % len(sgn))
