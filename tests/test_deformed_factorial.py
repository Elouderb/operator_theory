#!/usr/bin/env python
"""
Numerical support for  research/feasibility_factorial.md  (card 7009b0b2).

The deformed factorial of checkpoint Sec.64-67 is

    F_q(x) = Phi_q^{-1}[ G_q(x) ],   G_q(x) = (1-q) x(x+1)/2 + q ln Gamma(x+1),
    Phi_q(x) = (1-q) x + q ln x,     Phi_q^{-1}(s) = W(alpha e^{s/q}) / alpha,
    alpha = (1-q)/q,                 A_q(a,b) = Phi_q^{-1}(Phi_q a + Phi_q b).

In generator coordinates, with f(x) := G_q(x-1), the recurrence F_q(x+1) =
A_q(F_q(x), x+1) is exactly KRULL'S EQUATION with the generator as its own
inhomogeneity,  Delta f(x) = Phi_q(x),  f(1) = 0,  whose canonical solution is
f_q(x) = (1-q) x(x-1)/2 + q ln Gamma(x).  See theorems/deformed_factorial.md.

What is verified (16 groups)
----------------------------
 1. Recurrence, identity value F_q(0) = e_q, agreement with the finite A_q-fold.
 2. Rank-invariant points: F_q(1)=1, F_q(3)=6 for all q, and no others.
 3. Endpoint degeneration: q -> 0 gives the triangular numbers, q -> 1 Gamma.
 4. Delta f_q = Phi_q and f_q(1) = 0 (the closed form solves Krull's equation).
 5. Order count: Delta g(n) -> 1-q != 0, Delta^2 g(n) -> 0: the order is p = 2.
 6. f_n^2[g] -> f_q (deformed Gauss limit); control: f_n^1[g] -> q ln Gamma(x).
 7. Proposition G: for eps < (1-q)/(4 pi^2) the impostor f_q + eps(cos 2pi x - 1)
    solves the same equation, same normalisation, and is strictly CONVEX.
 8. Proposition H: f_q''' = q psi'' < 0 (2-concave); the impostor's f''' oscillates.
 9. The deformed Stirling formula of feasibility Sec.4(a).
10. Prop 1.3 (sandwich): min(T,Gamma) <= F_q <= max(T,Gamma), strict off {1,3}.
11. Prop 1.4: phi = lnGamma(x+1) - ln T(x) is strictly convex (so {1,3} is the whole
    rank-invariant set) and phi < 0 exactly on (1,3).
12. Prop 1.5(3): on (-1,0) the q -> 0 limit is 0, not T(x): F_q ~ Gamma(x+1)e^{T/kappa}.
13. Theorem S: the two-sided error bound and the -2 kappa^2 ln x / x leading term.
14. Props H.3(b')/H.4: f_q''(T) - f_q''(T+1) = q/T^2 exactly; the witness f_q +
    eps_T(cos 2pi x - 1), eps_T = q/(8 pi^3 (T+1)^2), is 2-concave on [T,T+1].
15. Props 7.1-7.2: B_q = M_q exactly on {e_q} x (0,inf); M_q is not associative.
16. Prop 1.6 (monotonicity in q): the exact derivative (M) against a central
    difference, its sign on (-1,0], (0,1), (1,3), (3,inf), monotone sampling in q,
    constancy at x = 1, 3; and Remark 7.6 (F_q(n) is quadratic, so the naive
    deformed exponential's terms never reach the moving identity e_q).

Run:  .venv/bin/python tests/test_deformed_factorial.py
"""

import sys
from mpmath import mp, mpf, lambertw, gamma, loggamma, log, exp, psi, pi, cos, sin, findroot

mp.dps = 30
TOL = mpf(10) ** (-25)

QS = [mpf('0.1'), mpf('0.25'), mpf('0.4'), mpf('0.5'), mpf('0.75'), mpf('0.9')]


def alpha(q):
    return (1 - q) / q


def Phi(q, x):
    return (1 - q) * x + q * log(x)


def Phinv(q, s):
    a = alpha(q)
    return lambertw(a * exp(s / q)).real / a


def A(q, a, b):
    return Phinv(q, Phi(q, a) + Phi(q, b))


def e_q(q):
    a = alpha(q)
    return lambertw(a).real / a


def G(q, x):
    return (1 - q) * x * (x + 1) / 2 + q * loggamma(x + 1)


def F(q, x):
    return Phinv(q, G(q, x))


def f_q(q, x):
    """The Krull solution in generator coordinates: f_q(x) = G_q(x-1)."""
    return (1 - q) * x * (x - 1) / 2 + q * loggamma(x)


def g(q, x):
    """The inhomogeneity: Delta f_q = g = Phi_q itself."""
    return Phi(q, x)


def test_recurrence_identity_fold():
    worst = mpf(0)
    for q in QS:
        for x in [mpf('0.3'), mpf('1.7'), mpf('2.5'), mpf('5.25'), mpf('12.125')]:
            worst = max(worst, abs(F(q, x + 1) - A(q, F(q, x), x + 1)))
        assert abs(F(q, mpf(0)) - e_q(q)) < TOL, "F_q(0) != e_q at q=%s" % q
        acc = mpf(1)
        for n in range(2, 9):
            acc = A(q, acc, mpf(n))
            assert abs(acc - F(q, mpf(n))) < TOL, "fold mismatch at q=%s n=%d" % (q, n)
    assert worst < TOL, "recurrence residual %s" % worst
    print("1. recurrence / F_q(0)=e_q / fold agreement: max residual %s" % mp.nstr(worst, 5))


def test_rank_invariant_points():
    for q in QS:
        assert abs(F(q, mpf(1)) - 1) < TOL
        assert abs(F(q, mpf(3)) - 6) < TOL
    h = lambda x: gamma(x + 1) - x * (x + 1) / 2
    roots, x, prev = [], mpf('0.001'), h(mpf('0.001'))
    while x < 25:
        nx = x + mpf('0.005')
        cur = h(nx)
        if (prev < 0) != (cur < 0):
            roots.append(findroot(h, (x, nx), solver='bisect'))
        prev, x = cur, nx
    roots = [r for r in roots]
    assert abs(h(mpf(1))) < TOL and abs(h(mpf(3))) < TOL
    assert len(roots) == 2, "expected exactly two sign changes, got %s" % roots
    assert abs(roots[0] - 1) < mpf('1e-8') and abs(roots[1] - 3) < mpf('1e-8')
    print("2. F_q(1)=1, F_q(3)=6 for all q; rank-invariant set = {1, 3} exactly")


def test_endpoint_degeneration():
    x = mpf('4.5')
    tri, gam = x * (x + 1) / 2, gamma(x + 1)
    assert abs(F(mpf('1e-10'), x) - tri) < mpf('1e-8'), "q->0 does not give triangular"
    assert abs(F(1 - mpf('1e-10'), x) - gam) < mpf('1e-6'), "q->1 does not give Gamma"
    assert abs(F(mpf('1e-6'), x) - tri) < mpf('1e-4')
    assert abs(F(1 - mpf('1e-6'), x) - gam) < mpf('1e-2')
    print("3. endpoints: q->0 gives x(x+1)/2 = %s, q->1 gives Gamma(x+1) = %s"
          % (mp.nstr(tri, 8), mp.nstr(gam, 8)))


def test_krull_equation():
    worst = mpf(0)
    for q in QS:
        assert abs(f_q(q, mpf(1))) < TOL
        for x in [mpf('0.7'), mpf(2), mpf('5.5'), mpf(20)]:
            worst = max(worst, abs(f_q(q, x + 1) - f_q(q, x) - g(q, x)))
        for x in [mpf('0.3'), mpf('2.75')]:
            assert abs(Phi(q, F(q, x)) - f_q(q, x + 1)) < TOL
    assert worst < TOL
    print("4. Delta f_q = Phi_q, f_q(1) = 0, Phi_q(F_q(x)) = f_q(x+1): residual %s"
          % mp.nstr(worst, 5))


def test_order_is_two():
    for q in QS:
        d1 = [g(q, mpf(n) + 1) - g(q, mpf(n)) for n in (10, 1000, 100000)]
        d2 = [g(q, mpf(n) + 2) - 2 * g(q, mpf(n) + 1) + g(q, mpf(n)) for n in (10, 1000, 100000)]
        assert abs(d1[-1] - (1 - q)) < mpf('1e-4'), "Delta g does not tend to 1-q"
        assert abs(d1[-1]) > mpf('0.05'), "Delta g -> 0: the p=1 hypothesis would hold"
        assert abs(d2[0]) > abs(d2[1]) > abs(d2[2]) and abs(d2[-1]) < mpf('1e-9')
    print("5. Delta g(n) -> 1-q != 0 but Delta^2 g(n) -> 0: Marichal-Zenaidi order p = 2")


def _fn(q, x, n, p):
    """Marichal-Zenaidi f_n^p[g](x), tutorial Sec.1 (binomial(x,1)=x, binomial(x,2)=x(x-1)/2)."""
    s = sum(g(q, mpf(k)) for k in range(1, n)) - sum(g(q, x + k) for k in range(0, n))
    if p >= 1:
        s += x * g(q, mpf(n))
    if p >= 2:
        s += x * (x - 1) / 2 * (g(q, mpf(n) + 1) - g(q, mpf(n)))
    return s


def test_gauss_limit():
    q = mpf('0.4')
    for x in [mpf('0.5'), mpf('2.75')]:
        errs = [abs(_fn(q, x, n, 2) - f_q(q, x)) for n in (50, 500, 5000)]
        assert errs[0] > errs[1] > errs[2] and errs[2] < mpf('1e-7')
        assert errs[1] / errs[2] > 50, "p=2 limit not converging at the expected rate"
        # control: the p=1 (Krull/Gauss) limit converges to the WRONG function
        wrong = _fn(q, x, 20000, 1)
        assert abs(wrong - q * loggamma(x)) < mpf('1e-4'), "p=1 limit is not q ln Gamma"
        assert abs(wrong - f_q(q, x)) > mpf('1e-2'), "p=1 limit unexpectedly correct"
    print("6. f_n^2[g] -> f_q (deformed Gauss limit); f_n^1[g] -> q ln Gamma(x), the wrong one")


def test_convex_impostor():
    """Proposition G: Bohr-Mollerup's literal analogue fails for every q < 1."""
    for q in QS:
        eps = (1 - q) / (8 * pi ** 2)          # strictly below the bound (1-q)/(4 pi^2)
        pert = lambda x: eps * (cos(2 * pi * x) - 1)
        assert abs(pert(mpf(1))) < TOL and abs(pert(mpf(4)) - pert(mpf(3))) < TOL
        # same equation, same normalisation
        for x in [mpf('0.7'), mpf(2), mpf('5.5')]:
            lhs = f_q(q, x + 1) + pert(x + 1) - (f_q(q, x) + pert(x))
            assert abs(lhs - g(q, x)) < TOL
        assert abs(f_q(q, mpf(1)) + pert(mpf(1))) < TOL
        # ... yet strictly convex everywhere
        second = lambda x: (1 - q) + q * psi(1, x) - eps * 4 * pi ** 2 * cos(2 * pi * x)
        lo = min(second(mpf(i) / 40) for i in range(1, 4001))
        assert lo > 0, "impostor is not convex at q=%s (min f'' = %s)" % (q, lo)
        # and it differs from F_q
        assert abs(pert(mpf('2.5'))) > mpf('1e-4')
    print("7. Prop. G: convex impostors exist for every q < 1 (window eps < (1-q)/4pi^2)")


def test_third_derivative_signs():
    """Proposition H: f_q is 2-concave; the impostor is neither 2-convex nor 2-concave."""
    for q in QS:
        for x in [mpf(1), mpf(5), mpf(50), mpf(5000)]:
            assert q * psi(2, x) < 0, "f_q''' should be negative"
            assert (1 - q) + q * psi(1, x) > 0, "f_q'' should be positive"
        # delta(x) = -q psi''(x) <= q/(x-1)^2  (the bound used in Prop. H(b))
        for x in [mpf(2), mpf(10), mpf(1000)]:
            assert -q * psi(2, x) <= q / (x - 1) ** 2 + TOL
        eps = (1 - q) / (8 * pi ** 2)
        d3 = lambda x: q * psi(2, x) + eps * 8 * pi ** 3 * sin(2 * pi * x)
        for T in (10, 100, 10000):
            assert d3(mpf(T) + mpf('0.25')) > 0 > d3(mpf(T) + mpf('0.75')), \
                "impostor's third derivative stopped changing sign at T=%d" % T
    print("8. Prop. H: f_q''' = q psi'' < 0 (2-concave); impostor's f''' oscillates forever")


def test_deformed_stirling():
    for q in [mpf('0.25'), mpf('0.5'), mpf('0.9')]:
        res = []
        for x in [mpf(20), mpf(200), mpf(2000), mpf(20000)]:
            approx = x * (x + 1) / 2 + (q / (1 - q)) * (
                (x - mpf(3) / 2) * log(x) - x + log(8 * pi) / 2)
            res.append(abs(F(q, x) - approx))
        assert res[0] > res[1] > res[2] > res[3], "Stirling residual not decreasing at q=%s" % q
        assert res[3] < mpf('0.1') * (q / (1 - q)), "Stirling residual too large at q=%s" % q
    print("9. deformed Stirling: F_q(x) = x(x+1)/2 + q/(1-q)[(x-3/2)ln x - x + ln(8pi)/2] + o(1)")


def T_(x):
    return x * (x + 1) / 2

def phi(x):
    return loggamma(x + 1) - log(x) - log(x + 1) + log(2)

def test_sandwich():
    """Prop 1.3: F_q lies between the triangular and the factorial value."""
    for q in QS:
        for x in [mpf('-0.5'), mpf('0.1'), mpf(1), mpf(2), mpf(3), mpf('4.5'), mpf(10)]:
            t, g_, y = T_(x), gamma(x + 1), F(q, x)
            assert min(t, g_) - TOL <= y <= max(t, g_) + TOL, "sandwich fails at q=%s x=%s" % (q, x)
            if x not in (mpf(1), mpf(3)):
                assert min(t, g_) + TOL < y < max(t, g_) - TOL, "not strict at %s" % x
    print("10. Prop 1.3: min(T,Gamma) <= F_q <= max(T,Gamma), strict off {1,3}")


def test_phi_strictly_convex():
    """Prop 1.4: phi'' = psi'(x+1) + 1/x^2 + 1/(x+1)^2 > 0, so at most two roots."""
    for x in [mpf('0.01'), mpf('0.5'), mpf(1), mpf(3), mpf(100), mpf(10000)]:
        assert psi(1, x + 1) + 1 / x ** 2 + 1 / (x + 1) ** 2 > 0
    assert abs(phi(mpf(1))) < TOL and abs(phi(mpf(3))) < TOL
    for x in [mpf('1.5'), mpf(2), mpf('2.5')]:
        assert phi(x) < 0, "phi should be negative on (1,3)"
    for x in [mpf('0.1'), mpf('0.9'), mpf('3.1'), mpf(10), mpf(100)]:
        assert phi(x) > 0, "phi should be positive off [1,3]"
    print("11. Prop 1.4: phi'' > 0 (strict convexity) => rank-invariant set is exactly {1,3}")


def test_negative_strip_collapse():
    """Prop 1.5(3): on (-1,0) the q -> 0 limit is 0, not T(x) < 0."""
    x, prev = mpf('-0.5'), None
    for q in [mpf('1e-2'), mpf('1e-3'), mpf('1e-4')]:
        k, y = q / (1 - q), F(q, x)
        assert y > 0 > T_(x)
        assert abs(log(y) - (log(gamma(x + 1)) + (T_(x) - y) / k)) < mpf('1e-20')
        assert prev is None or y < prev, "F_q(-1/2) should collapse to 0 as q -> 0"
        prev = y
    assert F(mpf('1e-3'), x) < mpf('1e-50')
    print("12. Prop 1.5(3): F_q(-1/2) -> 0 (not T = -0.125) as q -> 0, exponentially fast")


def test_stirling_bounds():
    """Theorem S(2),(3): explicit two-sided bound and the -2 kappa^2 ln x / x term."""
    for q in [mpf('0.25'), mpf('0.5'), mpf('0.9')]:
        k = q / (1 - q)
        for x in [mpf(3), mpf(20), mpf(200), mpf(2000), mpf(20000)]:
            S = T_(x) + k * ((x - mpf(3) / 2) * log(x) - x + log(8 * pi) / 2)
            R = F(q, x) - S
            lo = -k * (1 + 2 * k * log(x)) / x
            hi = -k * (mpf(11) / (12 * x) - 1 / (2 * x ** 2))
            assert lo <= R <= hi < 0, "Theorem S bound fails at q=%s x=%s (R=%s)" % (q, x, R)
        b = mpf(20000)
        pred = -2 * k ** 2 * log(b) / b - k * (mpf(11) / 12 - 2 * k) / b
        Rb = F(q, b) - (T_(b) + k * ((b - mpf(3) / 2) * log(b) - b + log(8 * pi) / 2))
        assert abs(Rb - pred) < mpf('0.02') * abs(pred), "leading term off at q=%s" % q
    print("13. Theorem S: two-sided bound holds; leading term -2k^2 ln x/x - k(11/12-2k)/x")


def test_period_decrement_and_witness():
    """Props H.3(b') and H.4: the exact decrement q/T^2 and the 2-concave witness."""
    for q in QS:
        for Tv in [mpf(1), mpf(3), mpf('7.5'), mpf(100)]:
            assert abs(q * psi(1, Tv) - q * psi(1, Tv + 1) - q / Tv ** 2) < TOL, "decrement"
        for Tv in [mpf(1), mpf(3), mpf(10), mpf(100)]:
            eps = q / (8 * pi ** 3 * (Tv + 1) ** 2)
            d3 = lambda x: q * psi(2, x) + 8 * pi ** 3 * eps * sin(2 * pi * x)
            assert max(d3(Tv + mpf(i) / 200) for i in range(201)) <= 0, \
                "witness not 2-concave on [T,T+1] at q=%s T=%s" % (q, Tv)
            assert abs(8 * pi ** 2 * eps - q / (pi * (Tv + 1) ** 2)) < TOL
            assert abs(eps * (cos(2 * pi * mpf('1.5')) - 1)) > 0    # differs from f_q
    print("14. Props H.3(b')/H.4: decrement q/T^2 exact; bounded-interval witness is 2-concave")


def test_fork_lemmas():
    """Props 7.1-7.2: B_q = M_q exactly at a = e_q; M_q is not associative."""
    for q in QS:
        eq = e_q(q)
        B = lambda a, b: Phinv(q, Phi(q, a) * Phi(q, b))
        M = lambda a, b: Phinv(q, b * Phi(q, a))
        for b in [mpf('0.3'), mpf(1), mpf(2), mpf(7)]:
            assert abs(B(eq, b) - M(eq, b)) < TOL and abs(B(eq, b) - eq) < TOL
            for a in [mpf('0.2'), mpf(1), mpf(3)]:
                assert abs(B(a, b) - M(a, b)) > mpf('1e-6'), "B_q = M_q at a=%s b=%s" % (a, b)
        assert abs(M(M(mpf('1.7'), mpf('2.3')), mpf('0.6'))
                   - M(mpf('1.7'), M(mpf('2.3'), mpf('0.6')))) > mpf('1e-6')
    print("15. Props 7.1-7.2: B_q = M_q only at a = e_q; M_q non-associative")


def Tri(x):
    """The triangular function T(x) = x(x+1)/2 of Definition 0.2."""
    return x * (x + 1) / 2


def dFdq(q, x):
    """Prop 1.6 (M), exact:  dF/dq = (F - T)/(q Phi_q'(F)) = (lnGamma - lnF)/((1-q) Phi_q'(F))."""
    y = F(q, x)
    return (y - Tri(x)) / (q * ((1 - q) + q / y))


def test_monotonicity_in_q():
    """Prop 1.6: sign(dF_q(x)/dq) = sign(Gamma(x+1) - T(x)); Rem 7.6: no fold-series converges."""
    NEG = [mpf('-0.9'), mpf('-0.5'), mpf('-0.1'), mpf(0)]          # (-1,0], T <= 0 < F
    LOW = [mpf('0.25'), mpf('0.5'), mpf('0.75')]                   # (0,1),  T < F < Gamma
    MID = [mpf('1.5'), mpf(2), mpf('2.5')]                         # (1,3),  Gamma < F < T
    HIGH = [mpf('3.5'), mpf(4), mpf(7), mpf(12)]                   # (3,inf),T < F < Gamma
    h = mpf('1e-10')
    worst_d, npts = mpf(0), 0
    for q in QS:
        for x in NEG + LOW + MID + HIGH:
            fd = (F(q + h, x) - F(q - h, x)) / (2 * h)             # central difference
            ex = dFdq(q, x)
            rel = abs(fd - ex) / max(mpf(1), abs(ex))
            assert rel < mpf('1e-8'), "(M) vs finite difference: %s at q=%s x=%s" % (rel, q, x)
            worst_d, npts = max(worst_d, rel), npts + 1
            want = 1 if (gamma(x + 1) - Tri(x)) > 0 else -1
            assert (1 if fd > 0 else -1) == want, "wrong sign of dF/dq at q=%s x=%s" % (q, x)
            assert (1 if ex > 0 else -1) == want, "wrong sign of (M) at q=%s x=%s" % (q, x)
    # the second closed form of (M), and constancy at the rank-invariant points
    for q in QS:
        for x in NEG + LOW + MID + HIGH:
            y = F(q, x)
            alt = (loggamma(x + 1) - log(y)) / ((1 - q) * ((1 - q) + q / y))
            assert abs(alt - dFdq(q, x)) < mpf('1e-20'), "the two forms of (M) disagree"
        for x in [mpf(1), mpf(3)]:
            assert abs(dFdq(q, x)) < TOL and abs(F(q, x) - Tri(x)) < TOL, "not constant at x=%s" % x
    # strict monotone sampling along q, and the Prop 1.6(3) range
    grid = [mpf(k) / 20 for k in range(1, 20)]                     # q = 0.05, 0.10, ..., 0.95
    for x, up in [(mpf('-0.5'), True), (mpf('0.5'), True), (mpf(2), False), (mpf(5), True)]:
        vals = [F(q, x) for q in grid]
        for a, b in zip(vals, vals[1:]):
            assert (b > a) if up else (b < a), "not monotone in q at x=%s" % x
        lo = mpf(0) if x < 0 else min(Tri(x), gamma(x + 1))
        assert lo < min(vals) and max(vals) < max(Tri(x), gamma(x + 1)), "range violates 1.6(3)"
    # Rem 7.6(b): T(n) <= F_q(n) <= T(n) + kappa ln n!,  F_q(n)^{1/n} -> 1  (quadratic growth)
    for q in QS:
        kap = q / (1 - q)
        for n in [mpf(3), mpf(10), mpf(200), mpf(2000)]:
            y = F(q, n)
            assert Tri(n) - TOL <= y <= Tri(n) + kap * loggamma(n + 1) + TOL, \
                "(7.6.1) fails at q=%s n=%s" % (q, n)
        assert abs(F(q, mpf(20000)) ** (1 / mpf(20000)) - 1) < mpf('0.01'), "F_q(n)^{1/n} -> 1 fails"
    # Rem 7.6(a),(c): the terms x^n/F_q(n) never approach e_q, and |Phi_q(t_n)| diverges
    for q in QS:
        for x in [mpf('0.5'), mpf(1), mpf('1.2'), mpf(3)]:
            r = [abs(Phi(q, x ** n / F(q, mpf(n)))) for n in (1000, 2000)]
            assert r[0] > 1 and r[1] > r[0], "term test passes?! q=%s x=%s r=%s" % (q, x, r)
    print("16. Prop 1.6: (M) exact (max rel. err %s over %d pts), signs +/-/0 correct, "
          "monotone on q=0.05..0.95; Rem 7.6: (7.6.1), F_q(n)^(1/n)->1, naive E_q diverges"
          % (mp.nstr(worst_d, 3), npts))


TESTS = [
    test_recurrence_identity_fold,
    test_rank_invariant_points,
    test_endpoint_degeneration,
    test_krull_equation,
    test_order_is_two,
    test_gauss_limit,
    test_convex_impostor,
    test_third_derivative_signs,
    test_deformed_stirling,
    test_sandwich,
    test_phi_strictly_convex,
    test_negative_strip_collapse,
    test_stirling_bounds,
    test_period_decrement_and_witness,
    test_fork_lemmas,
    test_monotonicity_in_q,
]


def main():
    print("mpmath precision: %d decimal digits\n" % mp.dps)
    failed = 0
    for t in TESTS:
        try:
            t()
        except AssertionError as e:
            failed += 1
            print("  *** FAILED %s: %s" % (t.__name__, e))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
