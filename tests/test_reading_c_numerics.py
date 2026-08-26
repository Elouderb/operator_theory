"""Reading C numerics (card 035e899b): is a non-span solution of

    (E)   D(z) + D(-z) = D(zeta(z)),   zeta(z) = (1+z^2)/2,

ever analytic at z = -1 (equivalently: is G := D(zeta) - D = D(-.) analytic
at z = +1)?  Span members: D1 = 2/(1-z), D2 = ln(2/(1-z)).

Key tool.  The unique bounded solution with odd part P is

    D(z) = P(z) + sum_{j>=1} 2^-j P(zeta^j(z)),                          (CF)

(the odd part of every zeta^j-term vanishes since zeta is even; substituting
gives (E) termwise).  (CF) converges geometrically on the closed disc, so D,
its Taylor jets at any z0, and its boundary values are computable to any
precision without ever solving the coefficient system (*).  We check (CF)
against the (*) solver of tests/test_characterization.py.

Run:  python tests/test_reading_c_numerics.py [--full]
"""
import sys, os
import numpy as np
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
FULL = "--full" in sys.argv
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + detail) if detail else ""))


# --------------------------------------------------------------------------- #
#  closed form (CF), boundary DFT, Taylor jets                                 #
# --------------------------------------------------------------------------- #
def zeta(z):
    return (1 + z * z) / 2


def orbit_depth():
    return int(3.33 * mp.mp.dps) + 20


def D_closed(z, P, J=None):
    J = J or orbit_depth()
    s, w, h = P(z), z, mp.mpf(1)
    for _ in range(J):
        w = zeta(w)
        h /= 2
        s += h * P(w)
    return s


def _fft(a):
    n = len(a); j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit; bit >>= 1
        j |= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    ln = 2
    while ln <= n:
        ang = -2 * mp.pi / ln
        wl = mp.mpc(mp.cos(ang), mp.sin(ang))
        for i in range(0, n, ln):
            w = mp.mpc(1)
            for k in range(i, i + ln // 2):
                u, v = a[k], a[k + ln // 2] * w
                a[k], a[k + ln // 2] = u + v, u - v
                w *= wl
        ln <<= 1
    return a


def taylor_coeffs(Ps, N, M):
    """c_0..c_N for each odd part in Ps, by DFT of (CF) on |z| = 1."""
    J, half = orbit_depth(), M // 2
    vals = [[None] * M for _ in Ps]
    for l in range(half + 1):
        th = 2 * mp.pi * l / M
        orb = [mp.mpc(mp.cos(th), mp.sin(th))]
        for _ in range(J):
            orb.append(zeta(orb[-1]))
        for i, P in enumerate(Ps):
            s, h = P(orb[0]), mp.mpf(1)
            for k in range(1, J + 1):
                h /= 2
                s += h * P(orb[k])
            vals[i][l] = s
            if 0 < l < half:
                vals[i][M - l] = mp.conj(s)
    out = []
    for i in range(len(Ps)):
        A = _fft(list(vals[i]))
        out.append([(A[n] / M).real for n in range(N + 1)])
    return out


def _smul(a, b, K):
    out = [mp.mpf(0)] * (K + 1)
    for i, ai in enumerate(a):
        if ai:
            for j in range(min(K - i, len(b) - 1) + 1):
                out[i + j] += ai * b[j]
    return out


def jet(z0, K, Pjet):
    """Taylor coefficients d_0..d_K of D at z0, |z0| < 1, from (CF)."""
    S = [mp.mpf(z0), mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
    d, h = list(Pjet(S, K)), mp.mpf(1)
    for _ in range(orbit_depth()):
        S = _smul(S, S, K)
        S = [(x if i else 1 + x) / 2 for i, x in enumerate(S)]
        h /= 2
        Q = Pjet(S, K)
        for i in range(K + 1):
            d[i] += h * Q[i]
    return d


def fit_R(d, k0, k1):
    """Radius of convergence from ln|d_k| = A + B k + C sqrt(k) + E ln k."""
    ks = [k for k in range(k0, k1 + 1) if d[k] != 0]
    y = np.array([float(mp.log(abs(d[k]))) for k in ks])
    k = np.array(ks, dtype=float)
    A = np.vstack([np.ones_like(k), k, np.sqrt(k), np.log(k)]).T
    co, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(np.exp(-co[1])), float(np.abs(y - A @ co).max())


P1 = lambda z: z
P3 = lambda z: z ** 3
J1 = lambda S, K: S
J3 = lambda S, K: _smul(_smul(S, S, K), S, K)


# --------------------------------------------------------------------------- #
#  1.  Taylor coefficients for the odd data e1, e3                             #
# --------------------------------------------------------------------------- #
COEF = {}


def test_1_coefficients():
    N, M, dps = (2000, 4096, 80) if FULL else (800, 2048, 60)
    mp.mp.dps = dps
    print("\n== 1. coefficients (N=%d, M=%d, %d dps) ==" % (N, M, dps))
    c1, c3 = taylor_coeffs([P1, P3], N, M)
    COEF["e1"], COEF["e3"], COEF["N"] = c1, c3, N

    pub = ["0.5892836537", "0.3429835769", "0.0542483836", "0.0085406970", "0.0032694622"]
    err = max(abs(c1[2 * i] - mp.mpf(p)) for i, p in enumerate(pub))
    check("1a  c_0,c_2,c_4,c_6,c_8 (e1) match characterization.md", err < mp.mpf("1e-9"),
          "max dev %s" % mp.nstr(err, 3))
    odd = max(max(abs(c1[n]) for n in range(3, N, 2)), abs(c1[1] - 1),
              max(abs(c3[n]) for n in range(5, N, 2)), abs(c3[3] - 1), abs(c3[1]))
    check("1b  odd part reproduced exactly (e1: z, e3: z^3)", odd < mp.mpf("1e-%d" % (dps - 12)),
          "max dev %s" % mp.nstr(odd, 3))

    def star(c, m):                       # sum_{n>=m} C(n,m) 2^-n c_n - 2 c_2m
        return mp.fsum(mp.binomial(n, m) * mp.mpf(2) ** -n * c[n]
                       for n in range(m, N + 1)) - 2 * c[2 * m]
    e = max(abs(star(c, m)) for c in (c1, c3) for m in range(0, 31))
    check("1c  Taylor system (*) holds for m = 0..30", e < mp.mpf("1e-40"), "max |res| %s" % mp.nstr(e, 3))

    def Dser(c, z):
        return mp.fsum(c[n] * z ** n for n in range(N + 1))
    zs = [mp.mpf(s) for s in ("0.3", "-0.45", "0.6", "0.81", "-0.9")]
    e1 = max(abs(Dser(c, z) + Dser(c, -z) - Dser(c, zeta(z))) for c in (c1, c3) for z in zs)
    check("1d  (E) from the series, |z| <= 0.9", e1 < mp.mpf("1e-30"), "max |res| %s" % mp.nstr(e1, 3))
    e2 = max(abs(Dser(c, z) - D_closed(z, P)) for c, P in ((c1, P1), (c3, P3)) for z in zs)
    check("1e  series == closed form (CF)", e2 < mp.mpf("1e-30"), "max dev %s" % mp.nstr(e2, 3))

    ks = [k for k in range(N // 2, N + 1, 2)]
    x = np.array(ks, dtype=float)
    A = np.vstack([np.ones_like(x), np.sqrt(x), np.log(x)]).T
    b_true = float(2 * mp.sqrt(2 * mp.log(2)))
    for nm, c in (("e1", c1), ("e3", c3)):
        y = np.array([float(mp.log(c[k])) for k in ks])
        co, *_ = np.linalg.lstsq(A, y, rcond=None)
        print("     %s: ln c_n = %.4f %+.6f sqrt(n) %+.4f ln n   (rms %.1e)"
              % (nm, co[0], co[1], co[2], float(np.abs(y - A @ co).std())))
        check("1f  %s: sqrt(n) rate matches -2*sqrt(2 ln 2) = %.6f" % (nm, -b_true),
              abs(-co[1] - b_true) < 0.01, "fitted %.6f" % -co[1])


# --------------------------------------------------------------------------- #
#  2.  radius of convergence of the Taylor expansion at z0 = -1 + delta        #
# --------------------------------------------------------------------------- #
def test_2_radius_at_minus_one():
    K, dps = (140, 60) if FULL else (90, 50)
    mp.mp.dps = dps
    lo, hi = K // 3, K
    print("\n== 2. Taylor radius at z0 = -1+delta (K=%d, %d dps) ==" % (K, dps))

    d = jet(0, K, J1)                                     # e1 at z0 = 0: R = 1
    R, res = fit_R(d, lo, hi)
    check("2a  calibration: e1 at z0 = 0 gives R = 1", abs(R - 1) < 0.01, "R = %.6f" % R)

    for dl in (0.2, 0.05, 0.01):                          # control D2 = ln(2/(1-z))
        dk = [mp.mpf(0)] + [1 / (mp.mpf(k) * mp.mpf(2 - dl) ** k) for k in range(1, K + 1)]
        R, _ = fit_R(dk, lo, hi)
        check("2b  control D2 at z0 = -1+%.2f: R = 2-delta = %.2f" % (dl, 2 - dl),
              abs(R - (2 - dl)) < 1e-6, "R = %.6f" % R)

    print("     solution   delta      R(delta)     R/delta   fit resid")
    ratios = []
    for nm, Pj in (("e1", J1), ("e3", J3)):
        for dl in (0.2, 0.1, 0.05, 0.02, 0.01):
            R, res = fit_R(jet(-1 + mp.mpf(dl), K, Pj), lo, hi)
            ratios.append(R / dl)
            print("     %-8s  %6.3f   %.7f   %.4f    %.1e" % (nm, dl, R, R / dl, res))
    check("2c  R(delta)/delta = 1 +- 3%% for e1, e3 (z = -1 is singular)",
          max(abs(r - 1) for r in ratios) < 0.03,
          "max dev %.3f" % max(abs(r - 1) for r in ratios))


# --------------------------------------------------------------------------- #
#  3.  Fatou coordinate of u -> u - u^2/2  (u = 1-z) and the transported D     #
# --------------------------------------------------------------------------- #
def fatou_coeffs(K=12):
    """alpha(u) ~ 2/u + ln u + sum a_i u^i  (a_1 = 1/4, a_2 = 1/12, a_3 = 13/288)."""
    a = [mp.mpf(0)] * (K + 2)
    for N in range(2, K + 2):
        s = mp.fsum(a[i] * mp.binomial(i, N - i) * (mp.mpf(-1) / 2) ** (N - i) for i in range(1, N - 1))
        a[N - 1] = ((1 - mp.mpf(1) / N) / mp.mpf(2) ** N + s) * 2 / (N - 1)
    return a[1:K + 1]


def alpha(u, A, n=400):
    u = mp.mpf(u)
    for _ in range(n):
        u = u - u * u / 2
    return 2 / u + mp.log(u) + mp.fsum(ai * u ** (i + 1) for i, ai in enumerate(A)) - n


def u_of_alpha(al, A):
    f = lambda u: alpha(u, A) - al
    return mp.findroot(f, (1 / mp.mpf(al), 4 / mp.mpf(al)), solver="bisect",
                       tol=mp.mpf(10) ** (-mp.mp.dps + 3))


def test_3_fatou():
    mp.mp.dps = 40
    A = fatou_coeffs(12)
    print("\n== 3. Fatou coordinate (a_1..a_3 = %s) ==" % [mp.nstr(x, 6) for x in A[:3]])
    e = max(abs(alpha(u - u * u / 2, A) - alpha(u, A) - 1) for u in
            [mp.mpf(s) for s in ("0.5", "0.2", "0.05", "0.005")])
    check("3a  alpha(zeta) = alpha + 1", e < mp.mpf("1e-30"), "max |res| %s" % mp.nstr(e, 3))

    u0 = u_of_alpha(10, A)
    w = [1 - u0]
    for _ in range(6 + orbit_depth()):
        w.append(zeta(w[-1]))
    print("     alpha    D1=2/u      D2=ln(2/u)   F_e1          dF_e1        F_e3          dF_e3")
    Fs = {}
    for tag, P in (("e1", P1), ("e3", P3)):
        T = [mp.mpf(0)] * (len(w))
        for m in range(len(w) - 2, -1, -1):
            T[m] = (P(w[m + 1]) + T[m + 1]) / 2
        Fs[tag] = ([P(w[m]) + T[m] for m in range(7)], [T[m] - P(w[m]) for m in range(7)])
    for m in range(6):
        u = 1 - w[m]
        print("     %5d  %10.6f  %10.6f   %s  %s  %s  %s" % (
            10 + m, float(2 / u), float(mp.log(2 / u)), mp.nstr(Fs["e1"][0][m], 10),
            mp.nstr(Fs["e1"][1][m], 6), mp.nstr(Fs["e3"][0][m], 10), mp.nstr(Fs["e3"][1][m], 6)))
    e = max(abs(Fs[t][0][m + 1] - Fs[t][0][m] - Fs[t][1][m]) for t in Fs for m in range(6))
    check("3b  F(a+1) - F(a) = G(z(a)) = D(-z(a))", e < mp.mpf("1e-30"), "max |res| %s" % mp.nstr(e, 3))
    e = max(abs(2 / (1 - w[m + 1]) - 2 / (1 - w[m]) - 2 / (1 + w[m])) for m in range(6))
    check("3c  same for the span member D1", e < mp.mpf("1e-30"), "max |res| %s" % mp.nstr(e, 3))

    def chat(f, beta, h):
        M0 = 16
        return abs(mp.fsum(f(u_of_alpha(mp.mpf(beta) + mp.mpf(j) / M0, A)) *
                           mp.expjpi(mp.mpf(-2 * h * j) / M0) for j in range(M0)) / M0)
    fs = [("D1", lambda u: 2 / u), ("D2", lambda u: mp.log(2 / u)),
          ("e1", lambda u: D_closed(1 - u, P1)), ("e3", lambda u: D_closed(1 - u, P3))]
    print("     Fourier coefficients of F over one period [beta, beta+1]:")
    tab = {}
    for beta in ((20, 40, 80, 160) if FULL else (20, 40, 80)):
        tab[beta] = {nm: (chat(f, beta, 1), chat(f, beta, 2)) for nm, f in fs}
        print("     beta=%3d  " % beta + "  ".join("%s |c1|=%.3e |c2|=%.3e" % (nm, float(tab[beta][nm][0]),
              float(tab[beta][nm][1])) for nm, _ in fs))
    bs = sorted(tab)
    for nm in ("e1", "e3"):
        r = [float(tab[bs[i]][nm][0] / tab[bs[i + 1]][nm][0]) for i in range(len(bs) - 1)]
        check("3d  |c1| ~ beta^-2 for %s (smooth trend only, no periodic part)" % nm,
              all(3.2 < x < 4.1 for x in r) and all(r[i] <= r[i + 1] for i in range(len(r) - 1)),
              "ratios per doubling %s -> 4" % ["%.2f" % x for x in r])
    b1 = bs[-1]
    check("3e  |c1| -> 1/(2pi) for D1, ~1/beta for D2 (span members grow)",
          abs(float(tab[b1]["D1"][0]) - 1 / (2 * float(mp.pi))) < 5e-3 and
          abs(float(tab[b1]["D2"][0]) * b1 * 2 * float(mp.pi) - 1) < 0.05,
          "D1 %.5f vs %.5f" % (float(tab[b1]["D1"][0]), 1 / (2 * float(mp.pi))))


def main():
    test_1_coefficients()
    test_2_radius_at_minus_one()
    test_3_fatou()
    import test_reading_c_numerics2 as T2
    T2.test_4_singularity_at_plus_one(check, COEF["e1"], COEF["e3"], COEF["N"], FULL)
    T2.test_5_combinations(check, COEF["e1"], COEF["e3"], COEF["N"])
    bad = [n for n, ok, _ in RESULTS if not ok]
    print("\n%d/%d checks passed" % (len(RESULTS) - len(bad), len(RESULTS)))
    for n in bad:
        print("  FAILED: " + n)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
