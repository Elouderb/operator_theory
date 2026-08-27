#!/usr/bin/env python
"""
Numerical support for  theorems/window_sharpness.md  (card 1aa82d06).

The sharp window over ALL 1-periodic profiles for the impostors of
deformed_factorial.md Prop. G, deformed_hierarchy.md Thm. B, third_strip_order.md Thm. 4.1.

Reduction (Lemma 2.2):  F = f_k + w is k-convex on (0,inf)  <=>  w^{(k+1)} >= -(1-q),
so with A = 1-q and r = k+1 the problem is the ONE-SIDED periodic extremal problem
    max osc(w)   over 1-periodic w with w^{(r)} >= -A,
whose extremal is the Bernoulli monospline  w* = -(A/r!)[B_r({x-t0}) - const]  and whose value is
    W_k = A * osc(B_{k+1}) / (k+1)!        ( = A/8 at k=1 ).
The fundamental-amplitude window is 2A/(2pi)^{k+1}, exactly twice the cosine window of Thm. B.

Groups
------
 1. Omega_r = osc B_r: closed forms (r even: |B_r|(2-2^{1-r}); r=3: sqrt3/18); W_k/A; cosine ratios.
 2. Uniqueness of the extrema of B_r on the circle (needed for uniqueness of the extremal).
 3. Reduction Lemma: w* is globally admissible; 1.05*w* fails, far out only.
 4. Discretized LP over grid values: max osc  ==  A*Omega_r/r!,  k=1,2, q in {.25,.5,.9};
    the LP optimizer matches the Bernoulli monospline in shape.
 5. Discretized LP over Fourier modes: max fundamental amplitude == 2A cos(pi/(M+2))/(2pi)^r
    (Fejer), -> 2A/(2pi)^r; the cosine profile achieves exactly one half.
 6. Third strip (Thm. 6.2): Delta(s) = ln((1-e^-s)/s) + s/(1-e^-s) - 1 against brute force,
    Delta ~ s^2/8, cosine ratio -> 4/pi^2.
 7. Favard cross-check: the Euler spline reproduces K_r (r<=4); exact one-sided/two-sided
    ratios 2, 2, 8sqrt3/9, 8/5.
 8. Section 5.2: the extremal is only EVENTUALLY j-convex for j<k (k=2, q=1/2), and f_2 itself
    is already non-convex near 0.
 9. Prop. 3.5: the mu-family increases to the sharp constant (sup not attained in C^{k+1}).
"""
import os, sys, math, random
import numpy as np
import mpmath as mp
from scipy.optimize import linprog
from scipy.special import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
mp.mp.dps = 25
TOL = 1e-9


_CRIT = {}


def bern_critical(r, n=400):
    """Exact critical set of B_r on the circle: {0} together with the zeros of B_{r-1} in (0,1).

    B_r' = r B_{r-1}, so the interior critical points are the zeros of B_{r-1}; x = 0 == 1 is
    included because for r = 2 it is a corner of the circle function (B_1(0) != 0), and for
    r >= 3 it is a zero of B_{r-1} anyway.  Roots are bracketed on a coarse grid and polished
    by bisection to full precision -- no grid error survives (referee D2 and its collateral).
    """
    if r in _CRIT:
        return _CRIT[r]
    f = lambda x: mp.bernpoly(r - 1, x)
    xs = [mp.mpf(i) / n for i in range(n + 1)]
    vs = [f(x) for x in xs]
    cands = [mp.mpf(0)]
    for i in range(n):
        if vs[i] == 0:
            cands.append(xs[i])
        elif vs[i] * vs[i + 1] < 0:
            cands.append(mp.findroot(f, (xs[i], xs[i + 1]), solver='bisect',
                                     tol=mp.mpf(10) ** (-2 * mp.mp.dps)))
    _CRIT[r] = sorted(set(cands))
    return _CRIT[r]


def bern_ext(r):
    """((sup B_r, argsup), (inf B_r, arginf)) over the circle, exactly.

    r = 1 is special: B_1(x) = x - 1/2 is discontinuous on the circle (a sawtooth), so the
    extrema are the one-sided endpoint values +-1/2 and Omega_1 = 1.
    """
    if r == 1:
        return (mp.mpf(1) / 2, mp.mpf(1)), (-mp.mpf(1) / 2, mp.mpf(0))
    vs = [(mp.bernpoly(r, x), x) for x in bern_critical(r)]
    return max(vs), min(vs)


def Omega(r):
    (M, _), (m, _) = bern_ext(r)
    return M - m


def W_over_A(k):
    return Omega(k + 1) / mp.factorial(k + 1)


def monospline(k, A, sign=-1):
    """w*(x) with knot placed so that w* has the sign convention of p_eps (sign=-1: w*<=0)."""
    r = k + 1
    (_, xM), (_, xm) = bern_ext(r)
    s_ext = (xm if sign == -1 else xM)                   # {-t0} = argmin B_r  ->  w <= 0
    c = mp.bernpoly(r, s_ext)
    t0 = -s_ext
    return lambda x: -(A / mp.factorial(r)) * (mp.bernpoly(r, mp.frac(x - t0)) - c)


def monospline_deriv(k, A, j, sign=-1):
    """w*^{(j)}(x) = -(A/(r-j)!) B_{r-j}({x-t0}),  0 <= j <= r  (B_r^{(j)} = r!/(r-j)! B_{r-j})."""
    r = k + 1
    (_, xM), (_, xm) = bern_ext(r)
    t0 = -(xm if sign == -1 else xM)
    return lambda x: -(A / mp.factorial(r - j)) * mp.bernpoly(r - j, mp.frac(x - t0))


def ell_deriv(k, x):
    """ell_k^{(k+1)}(x), k = 1, 2 (Sign Lemma 2.3, summed in closed form)."""
    if k == 1:
        return mp.zeta(2, x)
    if k == 2:
        return 2 * (mp.zeta(2, x) - x * mp.zeta(3, x))
    raise ValueError


# ----------------------------------------------------------------- group 1
def test_bernoulli_constants():
    assert abs(Omega(2) - mp.mpf(1) / 4) < 1e-12
    assert abs(Omega(3) - mp.sqrt(3) / 18) < 1e-25
    assert abs(Omega(4) - mp.mpf(1) / 16) < 1e-12
    for r in (2, 4, 6):
        assert abs(Omega(r) - abs(mp.bernoulli(r)) * (2 - mp.mpf(2) ** (1 - r))) < 1e-12
    assert abs(W_over_A(1) - mp.mpf(1) / 8) < 1e-12
    assert abs(W_over_A(2) - mp.sqrt(3) / 108) < 1e-25
    assert abs(Omega(6) - mp.mpf(3) / 64) < 1e-25 and abs(Omega(8) - mp.mpf(17) / 256) < 1e-25
    assert abs(W_over_A(3) - mp.mpf(1) / 384) < 1e-12
    assert abs(W_over_A(5) - mp.mpf(1) / 15360) < 1e-12
    # closed form for k odd, and the cosine ratio
    for k in (1, 3, 5):
        cf = 2 * mp.zeta(k + 1) * (2 - mp.mpf(2) ** (-k)) / (2 * mp.pi) ** (k + 1)
        assert abs(W_over_A(k) - cf) < 1e-12
    ratios = [float(2 * mp.factorial(k + 1) / ((2 * mp.pi) ** (k + 1) * Omega(k + 1)))
              for k in range(1, 7)]
    assert abs(ratios[0] - 4 / math.pi ** 2) < 1e-9
    assert abs(ratios[2] - 48 / math.pi ** 4) < 1e-9
    assert abs(ratios[4] - 480 / math.pi ** 6) < 1e-9
    assert ratios[0] < 0.41                   # k=1 is the outlier: 4/pi^2
    for k in range(2, 7):                     # k>=2: alternates about 1/2, converging to it
        assert abs(ratios[k - 1] - 0.5) < 0.01, (k, ratios[k - 1])
        assert (ratios[k - 1] - 0.5) * (-1) ** k > 0, (k, ratios[k - 1])
    assert abs(ratios[5] - 0.5) < 2e-4
    print("      Omega_2..6 =", [float(Omega(r)) for r in range(2, 7)])
    print("      cosine/sharp, k=1..6 =", ["%.7f" % x for x in ratios])


# ----------------------------------------------------------------- group 2
def test_bernoulli_zero_counts():
    """Both classical zero counts (Lem. 3.2'): B_{2m+1} vanishes on [0,1] exactly at 0,1/2,1;
    B_{2m} has exactly two zeros in (0,1).  Checked for 1 <= j <= 8 with exact root polishing."""
    for j in range(1, 9):
        zs = [x for x in bern_critical(j + 1) if x > 0]      # zeros of B_j in (0,1)
        vals = [abs(mp.bernpoly(j, x)) for x in zs]
        assert all(v < mp.mpf(10) ** (-20) for v in vals), (j, [mp.nstr(v, 5) for v in vals])
        if j == 1:
            assert len(zs) == 1 and abs(zs[0] - mp.mpf(1) / 2) < 1e-25
        elif j % 2 == 1:                                     # odd index >= 3: {0, 1/2, 1}
            assert len(zs) == 1 and abs(zs[0] - mp.mpf(1) / 2) < 1e-25, (j, zs)
            assert abs(mp.bernpoly(j, 0)) < mp.mpf(10) ** (-20)
        else:                                                # even index: exactly two in (0,1)
            assert len(zs) == 2, (j, zs)
            assert abs(zs[0] + zs[1] - 1) < 1e-20            # symmetric about 1/2
            assert abs(mp.bernpoly(j, 0)) > 1e-3             # 0 is NOT a zero  -> not critical
    print("      zeros of B_j in (0,1), j=1..8:", [len([x for x in bern_critical(j + 1) if x > 0])
                                                   for j in range(1, 9)])


def test_bernoulli_unique_extrema():
    """max and min of B_r on the circle are each attained at a single point."""
    n = 20000
    for r in range(2, 8):
        vs = np.array([float(mp.bernpoly(r, mp.mpf(i) / n)) for i in range(n)])
        for target in (vs.max(), vs.min()):
            near = np.where(np.abs(vs - target) < 1e-7 * max(1.0, abs(target)))[0]
            spread = min((near.max() - near.min()) % n, (near.min() - near.max()) % n)
            assert spread < n // 50, (r, target, spread)


# ----------------------------------------------------------------- group 3
def test_reduction_lemma():
    for k in (1, 2):
        for q in (mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.9')):
            A = 1 - q
            w = monospline(k, A)
            r = k + 1
            dr = monospline_deriv(k, A, r)
            d1 = monospline_deriv(k, A, 1)
            # the analytic derivative agrees with a finite difference of w away from the knot
            hh = mp.mpf('1e-8')
            assert abs((w(mp.mpf('1.37') + hh) - w(mp.mpf('1.37') - hh)) / (2 * hh)
                       - d1(mp.mpf('1.37'))) < 1e-12
            # away from the knot  w^{(r)} = -A exactly, so F^{(r)} = q*ell > 0
            for x in ['1.37', '2.61', '10.5', '100.25', '1000.5']:
                x = mp.mpf(x)
                assert abs(dr(x) + A) < 1e-18, (k, float(q), float(x), float(dr(x)))
                assert (1 - q) + q * ell_deriv(k, x) + dr(x) > 0
            # 1.05 * w* : admissible near 0, fails far out  (finite range does NOT bind)
            bad = mp.mpf('1.05')
            far = mp.mpf(1000)
            assert (1 - q) + q * ell_deriv(k, far) - bad * A < 0
            near = mp.mpf('0.05')
            assert (1 - q) + q * ell_deriv(k, near) - bad * A > 0
            assert abs(w(mp.mpf(3))) < 1e-20 and abs(w(mp.mpf(1))) < 1e-20   # w(Z) = 0
            assert max(w(mp.mpf(i) / 2000) for i in range(2000)) <= 0            # w <= 0
            assert abs(max(-w(mp.mpf(i) / 2000) for i in range(2000))
                       - A * W_over_A(k)) < 1e-5 * A


# ----------------------------------------------------------------- group 4
def _grid_lp(k, A, N, ds=None):
    r = k + 1
    h = 1.0 / N
    coef = [((-1) ** (r - i)) * comb(r, i, exact=True) for i in range(r + 1)]
    rows = np.zeros((N, N))
    for j in range(N):
        for i, c in enumerate(coef):
            rows[j, (j + i) % N] += c
    Aub, bub = -rows, np.full(N, A * h ** r)
    Aeq = np.zeros((1, N)); Aeq[0, 0] = 1.0
    best = (-1.0, None, None)
    for d in (range(1, N) if ds is None else ds):
        c = np.zeros(N); c[d] = -1.0
        res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=np.zeros(1),
                      bounds=[(None, None)] * N, method='highs')
        assert res.status == 0, (k, N, d, res.message)
        if -res.fun > best[0]:
            best = (-res.fun, d, res.x)
    return best


def test_lp_sup_norm():
    for k in (1, 2):
        sharp_over_A = float(W_over_A(k))
        for q in (0.25, 0.5, 0.9):
            A = 1 - q
            val, d, x = _grid_lp(k, A, 100)
            rel = abs(val - A * sharp_over_A) / (A * sharp_over_A)
            assert rel < 3e-4, (k, q, val, A * sharp_over_A)
            win = [e for e in range(1, 200) if abs(e / 200.0 - d / 100.0) < 0.06]
            val2, d2, _ = _grid_lp(k, A, 200, win)
            rel2 = abs(val2 - A * sharp_over_A) / (A * sharp_over_A)
            assert rel2 < rel + 1e-12 and rel2 < 1e-4, (k, q, val2, rel2)
            # shape: the LP optimizer is the Bernoulli monospline (min at the gauge point)
            w = monospline(k, A, sign=+1)
            off = d / 100.0
            pred_off = 1.0 / math.sqrt(3) if k == 2 else 0.5
            assert abs(off - pred_off) < 0.02, (k, off, pred_off)
            xs = np.array(x) - np.array(x).min()
            ws = np.array([float(w(mp.mpf(j) / 100)) for j in range(100)])
            ws -= ws.min()
            dist = min(max(abs(np.roll(ws, sh) - xs)) for sh in range(100))
            assert dist < 2e-3 * A * float(W_over_A(k)) * 100, (k, q, dist)
            print("      k=%d q=%.2f  sharp=%.8f  LP100=%.8f (rel %.1e)  LP200=%.8f (rel %.1e)"
                  "  argmax/N=%.3f" % (k, q, A * sharp_over_A, val, rel, val2, rel2, d2 / 200.0))


# ----------------------------------------------------------------- group 5
def _fourier_lp(k, A, M, ngrid=3000):
    r = k + 1
    th = 2 * np.pi * np.arange(ngrid) / ngrid
    cols = []
    for n in range(1, M + 1):
        s = float(n) ** r                      # variables rescaled by (2pi)^r
        cols.append(s * np.cos(n * th + r * np.pi / 2))
        cols.append(s * np.sin(n * th + r * np.pi / 2))
    G = np.array(cols).T
    c = np.zeros(2 * M); c[0] = -1.0
    res = linprog(c, A_ub=-G, b_ub=np.full(ngrid, A / (2 * np.pi) ** r),
                  bounds=[(None, None)] * (2 * M), method='highs')
    assert res.status == 0, res.message
    return -res.fun


def test_lp_fundamental_amplitude():
    for k in (1, 2):
        r = k + 1
        for q in (0.25, 0.5, 0.9):
            A = 1 - q
            sup = 2 * A / (2 * math.pi) ** r
            for M in (4, 8, 16, 32):
                v = _fourier_lp(k, A, M)
                fejer = 2 * A * math.cos(math.pi / (M + 2)) / (2 * math.pi) ** r
                assert abs(v - fejer) < 1e-4 * fejer, (k, q, M, v, fejer)
            assert abs(v - sup) / sup < 5e-3 and v < sup
            eps_max = A / (2 * math.pi) ** r     # Thm. B window: cosine amplitude
            assert abs(eps_max / sup - 0.5) < 1e-14
            print("      k=%d q=%.2f  LP(M=32)=%.10f  sup=%.10f  cosine/sup=%.3f"
                  % (k, q, v, sup, eps_max / sup))


# ----------------------------------------------------------------- group 6
def _Delta(s):
    return math.log((1 - math.exp(-s)) / s) + s / (1 - math.exp(-s)) - 1


def test_third_strip_model():
    for s in (0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0):
        mu = math.exp(-s)
        # brute force over the single-kink family: -min_t [(1-t)ln mu - ln(mu + t(1-mu))]
        brute = -min((1 - t / 4000.0) * math.log(mu) - math.log(mu + (t / 4000.0) * (1 - mu))
                     for t in range(1, 4000))
        assert abs(brute - _Delta(s)) < 1e-6 * max(1.0, _Delta(s)), (s, brute, _Delta(s))
        assert _Delta(s) < s * s / 8                      # Delta = s^2/8 + O(s^3), from below
    assert abs(_Delta(0.01) / (0.01 ** 2 / 8) - 1) < 2e-5
    ratios = [s * s / (2 * math.pi * _Delta(s) * math.sqrt(math.pi ** 2 + s * s))
              for s in (0.01, 0.1, 0.25, 0.5, 1.0, 2.0)]
    assert abs(ratios[0] - 4 / math.pi ** 2) < 1e-5
    assert all(ratios[i] > ratios[i + 1] for i in range(len(ratios) - 1))
    assert max(ratios) < 4 / math.pi ** 2 + 1e-9
    print("      Delta(s), s=.01,.1,.25,.5,1,2:", ["%.8f" % _Delta(s)
                                                   for s in (.01, .1, .25, .5, 1, 2)])
    print("      cosine/sharp (third strip):", ["%.6f" % x for x in ratios])
    _third_strip_extremality()


def _V_grid(atoms, mu, ng):
    """V(h) = v(h) mu^{-h} on a grid, for sigma_0 = sum a_i delta_{t_i}  (Thm. 6.2)."""
    h = np.arange(ng) / ng
    b = 1.0 - mu
    V = np.zeros(ng)
    for t, a in atoms:
        n0 = np.where(t > h, 0.0, 1.0)
        V += a * mu ** (-h) * mu ** n0 * ((t - h) / b + n0 / b + mu / b ** 2)
    return V


def _third_strip_extremality(seed=7):
    """Thm. 6.2 EXTREMALITY (referee §8): no multi-atom sigma_0 beats the single Dirac."""
    rng = random.Random(seed)
    for s in (0.25, 0.5, 1.0, 2.0, 4.0):
        mu, D = math.exp(-s), _Delta(s)
        V = _V_grid([(0.0, 1.0)], mu, 200000)
        dirac = math.log(V.max() / V.min())
        assert abs(dirac - D) < 1e-8, (s, dirac, D)
        worst = 0.0
        for _ in range(40):
            atoms = [(rng.random(), rng.random() + 0.05) for _ in range(rng.randint(2, 4))]
            V = _V_grid(atoms, mu, 4000)
            worst = max(worst, math.log(V.max() / V.min()))
        V = _V_grid([((i + 0.5) / 60, 1.0 / 60) for i in range(60)], mu, 4000)
        uni = math.log(V.max() / V.min())
        assert worst < D and uni < D, (s, worst, uni, D)
        print("      s=%4.2f  Delta=%.8f  Dirac err=%.1e  worst multi-atom=%.8f  uniform=%.8f"
              % (s, D, abs(dirac - D), worst, uni))


# ----------------------------------------------------------------- group 7
def test_favard_crosscheck():
    K = {1: mp.pi / 2, 2: mp.pi ** 2 / 8, 3: mp.pi ** 3 / 24, 4: 5 * mp.pi ** 4 / 384}
    # the VALUES are derived from the defining series, not cited:
    #   r odd  -> sum = lambda(r+1) = (1-2^{-(r+1)}) zeta(r+1);  r even -> sum = beta(r+1)
    lam = lambda t: (1 - mp.mpf(2) ** (-t)) * mp.zeta(t)
    bet = lambda t: mp.nsum(lambda j: mp.mpf(-1) ** int(j) / (2 * int(j) + 1) ** t, [0, mp.inf])
    assert abs(lam(2) - mp.pi ** 2 / 8) < 1e-20 and abs(lam(4) - mp.pi ** 4 / 96) < 1e-20
    assert abs(bet(3) - mp.pi ** 3 / 32) < 1e-15 and abs(bet(5) - 5 * mp.pi ** 5 / 1536) < 1e-15
    for r, sm in ((1, lam(2)), (2, bet(3)), (3, lam(4)), (4, bet(5))):
        assert abs((4 / mp.pi) * sm - K[r]) < 1e-15, (r, sm, K[r])
    for r in (1, 2, 3, 4):
        kr = (4 / mp.pi) * mp.nsum(lambda j: mp.mpf(-1) ** (int(j) * (r + 1))
                                   / (2 * int(j) + 1) ** (r + 1), [0, mp.inf])
        assert abs(kr - K[r]) < 1e-6, (r, kr, K[r])
        # two-sided (Euler spline): w^{(r)} = +-1 square wave
        N = 400000
        u = np.where(np.arange(N) / N < 0.5, 1.0, -1.0)
        for _ in range(r):
            u = np.cumsum(u) / N
            u -= u.mean()
        euler = (2 * math.pi) ** r * (u.max() - u.min()) / 2
        assert abs(euler - float(K[r])) < 2e-4 * float(K[r]), (r, euler, float(K[r]))
        one = (2 * mp.pi) ** r * Omega(r) / (2 * mp.factorial(r))
        exact = {1: mp.mpf(2), 2: mp.mpf(2), 3: 8 * mp.sqrt(3) / 9, 4: mp.mpf(8) / 5}[r]
        assert abs(one / K[r] - exact) < 1e-7, (r, one / K[r], exact)
        print("      r=%d  K_r=%.8f  Euler=%.8f  one-sided/K_r=%.7f" %
              (r, float(K[r]), euler, float(one / K[r])))
    # the ratio one-sided / K_r tends to pi/2 (numerator -> 2, K_r -> 4/pi)
    big = [float((2 * mp.pi) ** r * Omega(r) / (2 * mp.factorial(r))) for r in (8, 12, 16)]
    Kbig = [float((4 / mp.pi) * mp.nsum(lambda j: mp.mpf(-1) ** (int(j) * (r + 1))
                                        / (2 * int(j) + 1) ** (r + 1), [0, mp.inf]))
            for r in (8, 12, 16)]
    rr = [b / kk for b, kk in zip(big, Kbig)]
    assert abs(rr[-1] - math.pi / 2) < 1e-3 and abs(rr[0] - math.pi / 2) < 1e-2
    assert all(abs(rr[i + 1] - math.pi / 2) < abs(rr[i] - math.pi / 2) for i in range(2))
    print("      one-sided/K_r at r=8,12,16: %s  -> pi/2 = %.7f"
          % (["%.7f" % x for x in rr], math.pi / 2))


# ----------------------------------------------------------------- group 8
def test_lower_order_eventual_only():
    from test_deformed_hierarchy import f_k
    q, k = mp.mpf('0.5'), 2
    A = 1 - q
    w = monospline(k, A)
    d1 = lambda x: mp.diff(lambda t: f_k(q, k, t), x)
    d2 = lambda x: mp.diff(lambda t: f_k(q, k, t), x, 2)
    w1, w2 = monospline_deriv(k, A, 1), monospline_deriv(k, A, 2)
    F1 = lambda x: d1(x) + w1(x)
    F2 = lambda x: d2(x) + w2(x)
    vals1 = {x: float(F1(mp.mpf(x))) for x in ('0.1', '0.2', '0.3', '0.5', '0.8', '1.0')}
    vals2 = {x: float(F2(mp.mpf(x))) for x in ('0.1', '0.2', '0.3', '0.5', '1.0')}
    assert vals1['0.2'] < 0 and vals1['0.3'] < 0 and vals1['0.5'] < 0 and vals1['1.0'] > 0
    assert vals2['0.1'] < 0 and vals2['0.2'] < 0 and vals2['0.3'] < 0 and vals2['0.5'] > 0
    # VALUES, not just signs (referee D2): the exact-knot numbers quoted in section 5.2
    want1 = {'0.1': +0.0405144, '0.2': -0.0316356, '0.3': -0.0482064,
             '0.5': -0.0425728, '0.8': +0.0190000, '1.0': +0.0875281}
    want2 = {'0.1': -0.7845501, '0.2': -0.6621198, '0.3': -0.0587950,
             '0.5': +0.1076080, '1.0': +0.3895216}
    for x, v in want1.items():
        assert abs(vals1[x] - v) < 1e-6, ("F'", x, vals1[x], v)
    for x, v in want2.items():
        assert abs(vals2[x] - v) < 1e-6, ('F"', x, vals2[x], v)
    assert abs(float(w2(mp.mpf('0.1'))) + 0.1943376) < 1e-6
    assert abs(float(d2(mp.mpf('0.1'))) + 0.5902125) < 1e-6
    assert abs(float(max(-w(mp.mpf(i) / 4000) for i in range(4000))) - 0.008018754) < 1e-8
    # the failure is inherited from f_2, not caused by the profile
    assert float(d2(mp.mpf('0.1'))) < 0
    assert float(d1(mp.mpf('0.3'))) < 0
    print("      F'  at .1,.2,.3,.5,.8,1 :",
          ["%+.7f" % vals1[x] for x in ('0.1', '0.2', '0.3', '0.5', '0.8', '1.0')])
    print("      F'' at .1,.2,.3,.5,1    :",
          ["%+.7f" % vals2[x] for x in ('0.1', '0.2', '0.3', '0.5', '1.0')])
    # Cor. 5.1: osc(w'') <= A*Omega_1 = A for EVERY admissible profile at k=2, and the mean of
    # w'' is 0, so max w'' <= A; f_2''(0.1) + A < 0 makes global convexity impossible for all of them
    assert float(d2(mp.mpf('0.1'))) + float(A) < 0
    assert float(max(w2(mp.mpf(i) / 2000) for i in range(2000))) <= float(A) + 1e-12
    print("      w*''(0.1) = %+.7f ;  f_2''(0.1) = %+.7f ;  f_2''(0.1)+A = %+.7f (Cor. 5.1: < 0)"
          % (float(w2(mp.mpf('0.1'))), float(d2(mp.mpf('0.1'))),
             float(d2(mp.mpf('0.1'))) + float(A)))


# ----------------------------------------------------------------- group 9
def test_mu_family_not_attained():
    """Prop. 3.5: piecewise-constant w^{(r)} profiles increase to the sharp constant."""
    for k in (1, 2):
        r, A = k + 1, 0.5
        sharp = A * float(W_over_A(k))
        prev, N = -1.0, 600
        for mu in (0.5, 0.25, 0.1, 0.05, 0.02):
            m = max(1, int(round(mu * N)))
            nu = np.full(N, -A)
            nu[:m] = A * (N - m) / m
            v = np.fft.fft(nu)
            n = np.fft.fftfreq(N, d=1.0 / N)
            with np.errstate(divide='ignore', invalid='ignore'):
                wh = np.where(n == 0, 0.0, v / (2j * np.pi * n) ** r)
            wv = np.real(np.fft.ifft(wh))
            osc = wv.max() - wv.min()
            assert osc < sharp * (1 + 1e-6), (k, mu, osc, sharp)
            assert osc > prev
            prev = osc
        assert prev / sharp > 0.9
        print("      k=%d  osc(mu=0.02)=%.8f  sharp=%.8f  ratio=%.4f" % (k, prev, sharp, prev / sharp))


def test_ell_limit_at_zero():
    """Referee D1: ell_k^{(k+1)}(0+) is FINITE for every k >= 2 (the N=0 term of the Sign-Lemma
    series carries binom(0,k-1) = 0); only k = 1 blows up.  So the finite-range relaxation factor
    of Rem. 2.3 / section 5.1 is bounded for k >= 2."""
    z = mp.zeta
    closed = {2: 2 * z(2),
              3: 3 * (z(2) - z(3)),
              4: 4 * (z(2) - 3 * z(3) + 2 * z(4))}
    for k, val in closed.items():
        ser = mp.factorial(k) * mp.nsum(
            lambda N: mp.binomial(int(N), k - 1) / mp.mpf(int(N)) ** (k + 1), [1, mp.inf])
        assert abs(ser - val) < 1e-18, (k, ser, val)
        assert val < mp.inf and val > 0
        # and the series at small x is close to the limit
        x = mp.mpf('1e-4')
        near = mp.factorial(k) * mp.nsum(
            lambda N: mp.binomial(int(N), k - 1) / (x + mp.mpf(int(N))) ** (k + 1), [1, mp.inf])
        assert abs(near - val) < 1e-2 * val, (k, near, val)
    assert mp.zeta(2, mp.mpf('1e-3')) > 1e6                  # k = 1 really does blow up
    print("      ell_k^{(k+1)}(0+):  k=1 +inf ;  k=2 %s ;  k=3 %s ;  k=4 %s"
          % (mp.nstr(closed[2], 8), mp.nstr(closed[3], 8), mp.nstr(closed[4], 8)))


TESTS = [test_bernoulli_constants, test_bernoulli_zero_counts,
         test_bernoulli_unique_extrema, test_reduction_lemma,
         test_lp_sup_norm, test_lp_fundamental_amplitude, test_third_strip_model,
         test_favard_crosscheck, test_lower_order_eventual_only, test_mu_family_not_attained,
         test_ell_limit_at_zero]


def main():
    failed = 0
    print("theorems/window_sharpness.md  --  numerical verification\n")
    for t in TESTS:
        print("  running %s" % t.__name__)
        try:
            t()
            print("  ok   %s" % t.__name__)
        except AssertionError as e:
            failed += 1
            print("  *** FAILED %s: %s" % (t.__name__, e))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
