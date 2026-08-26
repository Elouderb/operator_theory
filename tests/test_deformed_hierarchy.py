#!/usr/bin/env python
"""
Numerical support for  theorems/deformed_hierarchy.md  (card e7b9c425).

The deformed factorial HIERARCHY iterates the A_q-fold:

    F^[0]_q(x) = x,   F^[k]_q(n) = Fold_{A_q}( F^[k-1]_q(1), ..., F^[k-1]_q(n) ),

so in generator coordinates G^[k] = Phi_q o F^[k] one has G^[k](n) = sum_{j<=n} G^[k-1](j),
and, splitting into a polynomial half and a log half,

    G^[k] = (1-q) P_k + q L_k,   P_k(x) = binom(x+k, k+1),
    L_k(x) = sum_{m<k} c_{k,m}(x) lam_m(x+1),  lam_m(x) = zeta'(-m,x) - zeta'(-m),
    sum_m c_{k,m}(x) t^m = binom(x-t+k-1, k-1)          (Theorem 0.7)

with L_0 = ln, L_1 = lnGamma(.+1), L_2 = ln BarnesG(.+2).  With the unit shift
f_k(x) := G^[k](x-1) the recurrence is KRULL'S EQUATION AT LEVEL k,

    (K_k)   Delta f = g_k := G^[k-1]   on (0,inf),   f(1) = 0,

whose least Marichal-Zenaidi order is p = k+1 for every q in [0,1) and p = k at q = 1.

What is verified (12 groups)
----------------------------
 1. Lemma 0.4: P_k = binom(x+k,k+1), Delta P_k = P_{k-1}(.+1), Delta^{k+1}P_k = 1,
    Delta^{k+2}P_k = 0, calP_k^{(k+1)} = 1 -- symbolically, k <= 4.
 2. Lemma 0.6: Delta lam_m = x^m ln x, lam_m(1) = 0, lam_0 = lnGamma,
    lam_1 = (x-1)lnGamma - ln BarnesG, and lam_m^{(j)} = (-1)^{j+m} m!(j-m-1)! zeta(j-m,x).
 3. Theorem 0.7: Delta L_k(x) = L_{k-1}(x+1), L_k(n) = sum_{j<=n}L_{k-1}(j), L_k(0) = 0,
    L_2 = ln BarnesG(x+2), and Delta^j L_k = L_{k-j}(.+j).
 4. Lemma 1.1 (the order count): Delta^k g_k -> 1-q != 0 and Delta^{k+1} g_k -> 0 with
    |Delta^{k+1} g_k(n)| <= q/n^2, for k = 1,2,3.
 5. Lemma 2.3 (SIGN LEMMA): ell_k^{(j)}(x) = (-1)^{k+j+1}(j-1)! sum_N binom(N,k-1)(x+N)^{-j}
    for j >= k+1; in particular ell_k^{(k+1)} > 0 and ell_k^{(k+2)} < 0.
 6. Definition 0.1 (fold identity) for k = 2,3 at q in {0.25,0.5,0.9}.
 7. Krull residuals: Delta f_k = g_k and f_k(1) = 0, k = 1,2,3; the impostor solves the
    same equation and agrees with F^[k]_q at every integer.
 8. Theorem B at the WINDOW ENDPOINT eps = (1-q)/(2pi)^{k+1}: the sampled (k+1)-st
    derivative of f_k + eps(cos 2pi x - 1) is > 0 (global k-convexity), while its
    (k+2)-nd derivative changes sign in every far unit interval.
 9. q -> 1: F^[2]_q(n) -> BarnesG(n+2) = superfactorial; q -> 0: F^[2]_q(n) -> binom(n+2,3).
10. Props 6.1/6.2: sandwich, level-2 invariant set {1, 2.883648...}, the value table.

Run:  .venv/bin/python tests/test_deformed_hierarchy.py
"""
import sys

import sympy as sp
from mpmath import (mp, mpf, mpmathify, binomial, barnesg, cos, diff, exp, factorial,
                    lambertw, log, loggamma, pi, psi, zeta)

mp.dps = 30
TOL = mpf(10) ** (-20)
QS = [mpf('0.25'), mpf('0.5'), mpf('0.9')]


# ---------------------------------------------------------------- the objects


def alpha(q):
    return (1 - q) / q


def Phi(q, x):
    return (1 - q) * x + q * log(x)


def Phinv(q, s):
    a = alpha(q)
    return (lambertw(a * exp(s / q)) / a).real


def A(q, a, b):
    return Phinv(q, Phi(q, a) + Phi(q, b))


def e_q(q):
    return Phinv(q, mpf(0))


def P(k, x):
    """P_k(x) = binom(x+k, k+1)."""
    return binomial(x + k, k + 1)


def lam(m, x):
    """lam_m(x) = zeta'(-m,x) - zeta'(-m); Delta lam_m = x^m ln x, lam_m(1) = 0."""
    return zeta(-m, x, 1) - zeta(-m, 1, 1)


def polymul(a, b):
    """multiply two coefficient lists (index = power)."""
    out = [mpf(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def qkernel_t(k, x):
    """coefficients c_{k,m}(x), m = 0..k-1, of binom(x-t+k-1, k-1) in powers of t."""
    c = [mpf(1)]
    for i in range(1, k):
        c = polymul(c, [x + i, mpf(-1)])          # factor (x + i - t)
    return [ci / factorial(k - 1) for ci in c]


def qkernel_u(k, x):
    """coefficients a_i of binom(N, k-1) written as a polynomial in u = x + N."""
    c = [mpf(1)]
    for i in range(k - 1):
        c = polymul(c, [-(x + i), mpf(1)])        # factor (u - x - i)
    return [ci / factorial(k - 1) for ci in c]


def L(k, x):
    """L_k, the k-fold iterated log-gamma (Theorem 0.7).  L_0 = ln."""
    if k == 0:
        return log(x)
    return sum(c * lam(m, x + 1) for m, c in enumerate(qkernel_t(k, x)))


def Gk(q, k, x):
    """G^[k] = (1-q) P_k + q L_k;  G^[0] = Phi_q."""
    return (1 - q) * P(k, x) + q * L(k, x)


def Fk(q, k, x):
    """F^[k]_q = Phi_q^{-1} o G^[k];  F^[0]_q = id."""
    return x if k == 0 else Phinv(q, Gk(q, k, x))


def f_k(q, k, x):
    """generator coordinate with the unit shift: f_k(x) = G^[k](x-1)."""
    return Gk(q, k, x - 1)


def g_k(q, k, x):
    """the inhomogeneity of (K_k): g_k = G^[k-1]."""
    return Gk(q, k - 1, x)


def delta_n(fun, n, x):
    """n-th forward difference of fun at x."""
    return sum((-1) ** (n - i) * int(sp.binomial(n, i)) * fun(x + i) for i in range(n + 1))


def series_sign_lemma(k, j, x):
    """(-1)^{k+j+1}(j-1)! sum_{N>=0} binom(N,k-1)(x+N)^{-j}, EXACTLY, via Hurwitz zetas."""
    tot = sum(a * zeta(j - i, x) for i, a in enumerate(qkernel_u(k, x)))
    return (-1) ** (k + j + 1) * factorial(j - 1) * tot


# ---------------------------------------------------------------- the groups


def test_polynomial_half():
    """1. Lemma 0.4, symbolically, for k <= 4."""
    x = sp.symbols('x')

    def D(e, n=1):
        for _ in range(n):
            e = sp.expand(e.subs(x, x + 1) - e)
        return sp.expand(e)

    def poly_P(k):                       # binom(x+k, k+1) as an expanded polynomial
        return sp.expand(sp.prod([(x + i) for i in range(k + 1)]) / sp.factorial(k + 1))

    for k in range(0, 5):
        Pk = poly_P(k)
        assert sp.simplify(Pk - sp.binomial(x + k, k + 1).rewrite(sp.factorial)) == 0, k
        assert sp.degree(Pk, x) == k + 1 and sp.LC(sp.Poly(Pk, x)) == sp.Rational(1, sp.factorial(k + 1))
        if k >= 1:
            assert sp.expand(D(Pk) - poly_P(k - 1).subs(x, x + 1)) == 0, k          # Delta P_k = P_{k-1}(.+1)
        assert D(Pk, k + 1) == 1, k
        assert D(Pk, k + 2) == 0, k
        calP = sp.expand(Pk.subs(x, x - 1))                              # the unit shift
        assert sp.diff(calP, x, k + 1) == 1, k
        assert sp.diff(calP, x, k + 2) == 0, k
        assert Pk.subs(x, 0) == 0, k


def test_lambda_calculus():
    """2. Lemma 0.6."""
    for m in range(0, 4):
        assert abs(lam(m, mpf(1))) < TOL
        for x in [mpf('0.7'), mpf('2.3'), mpf(5)]:
            assert abs(lam(m, x + 1) - lam(m, x) - x ** m * log(x)) < TOL, (m, x)
        for x in [mpf('2.35'), mpf('4.1')]:                       # the derivative formula
            for j in range(m + 2, m + 5):
                num = diff(lambda t: lam(m, t), x, j)
                cf = (-1) ** (j + m) * factorial(m) * factorial(j - m - 1) * zeta(j - m, x)
                assert abs(num - cf) < TOL * max(1, abs(cf)), (m, j, x)
                assert (cf > 0) == ((-1) ** (j + m) > 0)
    for x in [mpf('0.7'), mpf('2.3'), mpf(5)]:
        assert abs(lam(0, x) - loggamma(x)) < TOL                  # Lerch
        assert abs(lam(1, x) - ((x - 1) * loggamma(x) - log(barnesg(x)))) < TOL


def test_iterated_loggamma():
    """3. Theorem 0.7."""
    for k in [1, 2, 3, 4]:
        assert abs(L(k, mpf(0))) < TOL, k
        for x in [mpf('0.6'), mpf('1.7'), mpf(3), mpf('4.5')]:
            assert abs(L(k, x + 1) - L(k, x) - L(k - 1, x + 1)) < TOL, (k, x)
        for n in range(1, 7):
            tot = sum(L(k - 1, mpf(j)) for j in range(1, n + 1))
            assert abs(L(k, mpf(n)) - tot) < TOL, (k, n)
        for x in [mpf('1.3'), mpf('3.7')]:                        # Delta^j L_k = L_{k-j}(.+j)
            for j in range(0, k + 1):
                assert abs(delta_n(lambda t: L(k, t), j, x) - L(k - j, x + j)) < TOL, (k, j)
            assert abs(delta_n(lambda t: L(k, t), k + 1, x) - log(1 + 1 / (x + k))) < TOL, k
    for x in [mpf('0.3'), mpf(2), mpf('4.4')]:
        assert abs(L(1, x) - loggamma(x + 1)) < TOL
        assert abs(L(2, x) - log(barnesg(x + 2))) < TOL


def test_order_count():
    """4. Lemma 1.1: least MZ order is k+1, and Delta^k g_k -> 1-q != 0."""
    for k in [1, 2, 3]:
        for q in QS:
            for n in [mpf(6), mpf(20), mpf(60)]:
                d_k = delta_n(lambda t: g_k(q, k, t), k, n)
                d_k1 = delta_n(lambda t: g_k(q, k, t), k + 1, n)
                assert abs(d_k - ((1 - q) + q * log(1 + 1 / (n + k - 1)))) < TOL, (k, q, n)
                assert abs(d_k1 - q * log(1 - 1 / (n + k) ** 2)) < TOL, (k, q, n)
                assert abs(d_k1) <= q / n ** 2, (k, q, n)
                assert abs(d_k - (1 - q)) < q * 2 / n              # -> 1-q
            assert abs(delta_n(lambda t: g_k(q, k, t), k, mpf(10) ** 6) - (1 - q)) < mpf('1e-6')


def test_sign_lemma():
    """5. Lemma 2.3: the series formula, and the signs of ell_k^{(k+1)}, ell_k^{(k+2)}."""
    def ell(k, x):
        return L(k, x - 1)

    for k in [1, 2, 3]:
        for j in [k + 1, k + 2, k + 3]:
            for x in [mpf('1.4'), mpf('2.35'), mpf('6.2')]:
                num = diff(lambda t: ell(k, t), x, j)
                ser = series_sign_lemma(k, j, x)
                assert abs(num - ser) < mpf('1e-18') * max(1, abs(ser)), (k, j, x, num, ser)
                assert (num > 0) == ((-1) ** (k + j + 1) > 0), (k, j, x)
        for x in [mpf('0.35'), mpf(1), mpf(3), mpf(17)]:
            assert diff(lambda t: ell(k, t), x, k + 1) > 0, (k, x)      # THE sign result
            assert diff(lambda t: ell(k, t), x, k + 2) < 0, (k, x)
        # asymptotics ell_k^{(j)} ~ (-1)^{k+j+1} (j-k-1)! x^{k-j}
        x = mpf(300)
        for j in [k + 1, k + 2]:
            approx = (-1) ** (k + j + 1) * factorial(j - k - 1) * x ** (k - j)
            assert abs(series_sign_lemma(k, j, x) / approx - 1) < mpf('0.02'), (k, j)


def test_fold_identity():
    """6. Definition 0.1: F^[k]_q(n) is the A_q-fold of F^[k-1]_q(1..n), k = 2,3."""
    for q in QS:
        for k in [2, 3]:
            acc = e_q(q)
            for n in range(1, 8):
                acc = A(q, acc, Fk(q, k - 1, mpf(n)))
                assert abs(acc - Fk(q, k, mpf(n))) < TOL * max(1, abs(acc)), (q, k, n)
            assert abs(Fk(q, k, mpf(0)) - e_q(q)) < TOL
            assert abs(Fk(q, k, mpf(1)) - 1) < TOL                      # invariant point


def test_krull_residuals():
    """7. (K_k): Delta f_k = g_k, f_k(1) = 0; the impostor solves it too."""
    for q in QS:
        for k in [1, 2, 3]:
            assert abs(f_k(q, k, mpf(1))) < TOL, (q, k)
            for x in [mpf('0.4'), mpf(1), mpf('2.7'), mpf(5)]:
                r = f_k(q, k, x + 1) - f_k(q, k, x) - g_k(q, k, x)
                assert abs(r) < TOL * max(1, abs(g_k(q, k, x))), (q, k, x, r)
            eps = (1 - q) / (2 * pi) ** (k + 1)

            def F(x, q=q, k=k, eps=eps):
                return f_k(q, k, x) + eps * (cos(2 * pi * x) - 1)

            assert abs(F(mpf(1))) < TOL
            for x in [mpf('0.4'), mpf('2.7'), mpf(5)]:
                assert abs(F(x + 1) - F(x) - g_k(q, k, x)) < TOL * max(1, abs(g_k(q, k, x)))
            for n in range(0, 6):                                       # same discrete data
                assert abs(F(mpf(n + 1)) - f_k(q, k, mpf(n + 1))) < TOL


def imp_deriv(q, k, eps, x, j):
    """j-th derivative (j >= k+1) of F = f_k + eps(cos 2pi x - 1), analytically:
    calP_k^{(k+1)} = 1, calP_k^{(k+2)} = 0 (Lem. 0.4), ell_k^{(j)} by the Sign Lemma."""
    poly = (1 - q) if j == k + 1 else mpf(0)
    return (poly + q * series_sign_lemma(k, j, x)
            + eps * (2 * pi) ** j * cos(2 * pi * x + j * pi / 2))


def test_impostor_window_endpoint():
    """8. Theorem B at eps = (1-q)/(2pi)^{k+1}: F^{(k+1)} > 0 but F^{(k+2)} changes sign."""
    for q in QS:
        for k in [1, 2, 3]:
            eps = (1 - q) / (2 * pi) ** (k + 1)

            def F(x, q=q, k=k, eps=eps):
                return f_k(q, k, x) + eps * (cos(2 * pi * x) - 1)

            for x in [mpf('1.3'), mpf('4.75')]:            # analytic vs numerical derivative
                for j in [k + 1, k + 2]:
                    assert abs(diff(F, x, j) - imp_deriv(q, k, eps, x, j)) < mpf('1e-16'), (q, k, j)
            lo = None
            for i in range(0, 41):                         # two full periods, endpoint included
                x = mpf(1) + mpf(i) / 20
                d = imp_deriv(q, k, eps, x, k + 1)
                lo = d if lo is None else min(lo, d)
                assert d > 0, (q, k, x, d)                 # k-CONVEX at the window endpoint
            assert lo > 0
            for x in [mpf(10), mpf(100), mpf(1000)]:       # still k-convex far out
                assert min(imp_deriv(q, k, eps, x + mpf(i) / 8, k + 1) for i in range(8)) > 0

            eps2 = eps * mpf('1.5')                        # a larger amplitude destroys it
            worst = min(imp_deriv(q, k, eps2, mpf(20) + mpf(i) / 20, k + 1) for i in range(21))
            assert worst < 0, (q, k, worst)

            T = mpf(2) + (k * (k + 1) * q / (2 * eps * (2 * pi) ** (k + 2))) ** mpf('0.5')
            vals = [imp_deriv(q, k, eps, T + mpf(i) / 24, k + 2) for i in range(25)]
            assert max(vals) > 0 > min(vals), (q, k)       # neither (k+1)-convex nor -concave


def test_endpoints_barnes():
    """9. q -> 1 gives the superfactorial (Barnes G), q -> 0 the tetrahedral numbers."""
    for n in range(1, 7):
        sup = mpf(1)
        for j in range(1, n + 1):
            sup *= factorial(j)
        assert abs(barnesg(n + 2) - sup) < TOL * sup                 # G(n+2) = prod_{j<=n} j!
        assert abs(exp(L(2, mpf(n))) - sup) < mpf('1e-18') * sup     # e^{L_2} = superfactorial
        Pi = P(2, mpf(n))
        for q in [mpf('0.999'), mpf('0.99999')]:                     # (E): |ln y - ln E| <= |E-P|/kappa
            y = Fk(q, 2, mpf(n))
            assert abs(log(y) - log(sup)) <= (1 + mpf('1e-9')) * (1 - q) / q * abs(sup - Pi)
        for q in [mpf('1e-4'), mpf('1e-6')]:                         # (E): |y - P| <= kappa|ln P - ln E|
            y = Fk(q, 2, mpf(n))
            assert abs(y - Pi) <= (1 + mpf('1e-9')) * q / (1 - q) * abs(log(Pi) - log(sup))
            assert abs(y - Pi) < mpf('1e-2')
        if n <= 4:                                                   # genuine convergence to Barnes G
            assert abs(Fk(mpf('0.99999'), 2, mpf(n)) / sup - 1) < mpf('0.01'), n
    # monotone convergence in q at n = 4, both ends
    seq = [Fk(q, 2, mpf(4)) for q in [mpf('1e-3'), mpf('0.1'), mpf('0.5'), mpf('0.9'),
                                      mpf('0.99'), mpf('0.9999')]]
    assert all(a < b for a, b in zip(seq, seq[1:])), seq
    assert abs(seq[0] - 20) < mpf('0.1') and seq[-1] > 200


def test_sandwich_and_invariants():
    """10. Props 6.1/6.2 and the value table of Sec. 6.3."""
    for q in QS:
        for x in [mpf('0.5'), mpf(1), mpf(2), mpf('2.4'), mpf(3), mpf(5)]:
            for k in [1, 2, 3]:
                y, Pi, E = Fk(q, k, x), P(k, x), exp(L(k, x))
                assert min(Pi, E) - TOL <= y <= max(Pi, E) + TOL, (q, k, x)
        assert abs(Fk(q, 2, mpf(1)) - 1) < TOL                       # x = 1 invariant
    # level-2 invariant set is exactly {1, x2*}
    phi2 = lambda t: L(2, t) - log(P(2, t))
    assert abs(phi2(mpf(1))) < TOL
    xstar = mp.findroot(phi2, mpf('2.88'))
    assert abs(xstar - mpf('2.88364808456867103')) < mpf('1e-15')
    assert phi2(mpf(2)) < 0 < phi2(mpf(3))
    def phi2_second(x):                                              # Prop. 6.2, analytically
        return (psi(0, x + 1) + (x + 1) * psi(1, x + 1) - 1
                + 1 / x ** 2 + 1 / (x + 1) ** 2 + 1 / (x + 2) ** 2)

    for x in [mpf('0.3'), mpf(2), mpf('7.5')]:
        assert abs(diff(phi2, x, 2) - phi2_second(x)) < mpf('1e-18'), x
    for i in range(1, 2000):                                         # strict convexity of phi2
        assert phi2_second(mpf(i) / 20) > 0, i
    for q in QS:                                                     # invariance at x2*
        assert abs(Fk(q, 2, xstar) - P(2, xstar)) < mpf('1e-15')
    table = {'0.25': ['3.787175558', '10.05881896', '20.87480584', '37.27735539'],
             '0.5': ['3.453700822', '10.16587056', '22.54734324', '41.71948396'],
             '0.9': ['2.391402920', '10.88099809', '38.18472437', '88.68795340']}
    for qs, row in table.items():
        for n, want in zip(range(2, 6), row):
            got = Fk(mpf(qs), 2, mpf(n))
            assert abs(got - mpf(want)) < mpf('1e-8') * got, (qs, n, got, want)


def test_wrong_order_limit():
    """11. Remark 3.2: the MZ limit at the WRONG order p = k converges, to f_k - (1-q)C(x,k+1)."""
    def fn(q, k, x, n, p):
        g = lambda t: g_k(q, k, t)
        return (sum(g(mpf(i)) for i in range(1, n)) - sum(g(x + i) for i in range(0, n))
                + sum(binomial(x, j) * delta_n(g, j - 1, mpf(n)) for j in range(1, p + 1)))

    q = mpf('0.5')
    for k in [1, 2]:
        for x in [mpf('1.5'), mpf('2.75')]:
            n = 400
            tail = abs(binomial(x, k + 1)) * q * log(1 + mpf(1) / n) + mpf('1e-4')
            right = fn(q, k, x, n, k + 1)                     # the correct order p = k+1
            wrong = fn(q, k, x, n, k)                         # the trap:  p = k
            assert abs(right - f_k(q, k, x)) < mpf('1e-4'), (k, x, right)
            assert abs(wrong - (f_k(q, k, x) - (1 - q) * binomial(x, k + 1))) < 3 * tail, (k, x, wrong)
            assert abs(wrong - f_k(q, k, x)) > mpf('0.01'), (k, x)   # a WRONG answer
        if k == 1:                                            # Remark 3.4 of deformed_factorial.md
            for x in [mpf('1.5'), mpf('2.75')]:
                assert abs(f_k(q, 1, x) - (1 - q) * binomial(x, 2) - q * loggamma(x)) < TOL, x


def test_low_derivative_blowup():
    """12. Lemma D.0: ell_k^{(i)} -> +infinity for 1 <= i <= k (k = 2,3)."""
    ell = lambda k, x: L(k, x - 1)
    for k in [1, 2, 3]:
        for i in range(1, k + 1):
            vals = [diff(lambda t: ell(k, t), mpf(x), i) for x in [2, 20, 300]]
            assert vals[0] < vals[1] < vals[2], (k, i, vals)
            assert vals[2] > 5, (k, i, vals[2])               # blow-up, not a finite limit
            # the unit difference is the level-(k-1) derivative (the induction step)
            if k >= 2:
                x = mpf('3.4')
                assert abs((ell(k, x + 1) - ell(k, x)) - L(k - 1, x)) < TOL
                d = diff(lambda t: ell(k, t), x + 1, i) - diff(lambda t: ell(k, t), x, i)
                assert abs(d - diff(lambda t: ell(k - 1, t), x + 1, i)) < mpf('1e-16'), (k, i)
    # the referee's reference values (q-free)
    assert abs(diff(lambda t: ell(2, t), mpf(300), 1) - mpf('1412.05')) < mpf('0.01')
    assert abs(diff(lambda t: ell(2, t), mpf(300), 2) - mpf('5.70378')) < mpf('1e-4')
    assert abs(diff(lambda t: ell(3, t), mpf(300), 3) - mpf('5.70545')) < mpf('1e-4')


TESTS = [
    test_polynomial_half,
    test_lambda_calculus,
    test_iterated_loggamma,
    test_order_count,
    test_sign_lemma,
    test_fold_identity,
    test_krull_residuals,
    test_impostor_window_endpoint,
    test_endpoints_barnes,
    test_sandwich_and_invariants,
    test_wrong_order_limit,
    test_low_derivative_blowup,
]


def main():
    print("mpmath precision: %d decimal digits\n" % mp.dps)
    failed = 0
    for t in TESTS:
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
