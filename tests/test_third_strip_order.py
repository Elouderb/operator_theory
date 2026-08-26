#!/usr/bin/env python
"""Numerical support for theorems/third_strip_order.md (card 4561ae2f).

Regime (A) of theorems/third_strip.md: e_q < a < a_+(q), a != 1, f=f_{q,a} increasing and
convex, multiplier lam in (0,1), Koenigs psi with psi o f = lam psi, psi(L)=0, psi'(L)=1.
eta := psi/psi' is the (normalized) infinitesimal generator: eta o f = f' * eta, and the
regular strip is the flow  T_q' = l*eta(T_q),  l := ln lam < 0.

Groups: 1 generator + transport identity (2.1)-(2.3) | 2 the unit shift Phi_q(T(h)) =
Phi_q(a) T(h-1) (Lemma 1.2) | 3 signs of T'' and (Phi_q o T)'' at 8 (q,a) pairs (Thm 3.1,
Prop 3.2) | 4 eta' > 1 on (0,L) for a>1; eta' < 1 and strictly decreasing along backward orbits for
a<1, near the MEAN ln kappa/ln lam (Prop 3.4) | 4b the (0.99,0.999) counterexample: eta'
changes sign, so T_q is NOT convex on all of R for a<1 (Rem 3.6) | 5 periodic defect of the
perturbed solution (Lemma 1.1) | 6 impostor window eps_* = m l^2/(4 pi sqrt(pi^2+m^2 l^2))
(Thm 4.1) on the local grid, 6b the same in the SATURATION region where the estimate is
saturated (sharp within 5%) | 7 no finite selecting order: sign T^{(k+1)} = sigma(-1)^{k+1},
k<=3, via mpmath.diff (Thm 5.1) | 8 order 0 fails in the Koenigs coordinate too (Prop 6.1) |
9 q=1 Szekeres (Sec 7.2).

CAVEAT (referee round 1, theorems/third_strip_order_REFEREE.md Sec 5): for a<1 the value
ln kappa/ln lam used below as `m` is the MEAN of the asymptotically log-periodic profile of
eta', not its infimum; it over-estimates inf eta' (by <= 2.4e-3 relative at the pairs tested)
and inf eta' can be negative elsewhere in regime (A) -- see group 4b.  eps_* is increasing in
m, so the tabulated windows are UPPER estimates of what Thm 4.1 licenses for a<1.

Reuses the Koenigs harness of tests/test_third_strip.py.  Run: .venv/bin/python tests/test_third_strip_order.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_third_strip import (mp, mpf, K_of, Koenigs, f, finv, Phi, PhiInv, e_q, a_plus,
                              Lfix, mult, regular_tetration, ok)
from mpmath import log, exp, cos, sin, pi, sqrt, diff, findroot

mp.dps = 25
TOL = mpf(10) ** (-18)

# (q,a) pairs: four with a<1 (T_q convex) and four with 1<a<a_+(q) (T_q concave).
PAIRS = [('0.5', '0.8'), ('0.25', '0.9'), ('0.75', '0.9'), ('0.5', '0.72'),
         ('0.5', '1.15'), ('0.75', '1.2'), ('0.25', '1.05'), ('0.5', '1.18')]


# ------------------------------------------------------------------ Koenigs-side helpers
def dpsi(K, y):
    """psi'(y), analytically: psi = ser(f^n(y)-L)/lm^n, so psi' = ser'(...)*(f^n)'/lm^n."""
    z, n, prod = y, 0, mpf(1)
    while abs(z - K.L) > K.tol and n < 4000:
        prod *= diff(K.g, z); z = K.g(z); n += 1
    dser = sum(k * K.c[k] * (z - K.L) ** (k - 1) for k in range(1, K.N + 1))
    return dser * prod / K.lm ** n


def eta(K, y):   return K.psi(y) / dpsi(K, y)
def etap(K, y):  return diff(lambda t: eta(K, t), y)


def Teps(K, eps, h):
    """The perturbed solution T_[p] with p(h) = eps (cos 2 pi h - 1)  (Lemma 1.1, Thm 4.1)."""
    return K.psiinv(K.lm ** h * exp(eps * (cos(2 * pi * h) - 1)) * K.psi(1))


def setup(qs, as_):
    """Returns q, a, K, l=ln lam, sigma=sign psi(1), m=inf eta', eps_*, and a safe h-grid."""
    q, a = mpf(qs), mpf(as_)
    K = K_of(q, a); l = log(K.lm)
    base = [mpf(i) / 6 for i in range(-12, 31)]                     # h in [-2, 5]
    if a < 1:
        m = log(Phi(q, a) / (1 - q)) / l        # = ln kappa/ln lam: the MEAN of the profile
        # R of eta' (Prop 3.4(3)), an over-estimate of inf eta' -- see the module caveat.
        sigma, grid = mpf(1), base
    else:
        m = mpf(1)                                                  # Theorem 3.1: eta' > 1
        h_min = log(K.psi(e_q(q)) / K.psi(1)) / l - 1               # Prop 2.5(4)
        sigma, grid = mpf(-1), [h for h in base if h > h_min + mpf('0.25')]
    eps_star = m * l ** 2 / (4 * pi * sqrt(pi ** 2 + m ** 2 * l ** 2))
    return q, a, K, l, sigma, m, eps_star, grid


def orbit_data(q, a, Y, tol=mpf(10) ** (-45)):
    """Series-free eta(Y), eta'(Y), psi(Y) for Y > L: forward orbit to L, then the exact
       telescoping (3.1) backwards from eta(L+x)=x+O(x^2), eta'(L+x)=1+O(x).  Uses no
       Schroeder series, so it is independent of the Koenigs class."""
    L, lm, Pa = Lfix(q, a), mult(q, a), Phi(q, a)
    ys = [Y]
    while abs(ys[-1] - L) > tol and len(ys) < 400000: ys.append(f(q, a, ys[-1]))
    dP = lambda x: (1 - q) + q / x
    et, ep, ps = ys[-1] - L, mpf(1), ys[-1] - L
    for n in range(len(ys) - 2, -1, -1):
        z = ys[n + 1]
        et = et * dP(z) / Pa                                   # eta(y_n) = eta(y_{n+1})/f'
        ep = ep - q * Pa / (z ** 2 * dP(z) ** 2) * et           # Lemma 3.0, read backwards
        ps = ps / lm
    return et, ep, ps


# --------------------------------------------------------------------- test groups
def t01_generator_and_transport():
    """eta o f = f' eta; T_q' = l eta(T_q), T_q'' = l^2 eta eta'; transport identity (2.3)
       T'' = eta(T)[u'^2 eta'(T) + u''] for a perturbed solution."""
    for (qs, as_) in PAIRS[:2] + PAIRS[4:6]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        for ys in ['0.55', '0.9', '1.3']:
            y = mpf(ys)
            ok(abs(dpsi(K, y) - diff(K.psi, y)) < mpf(10) ** (-15), "psi' analytic vs numeric")
            ok(abs(eta(K, K.g(y)) - diff(K.g, y) * eta(K, y)) < mpf(10) ** (-15),
               "generator equation eta o f = f' eta")
        for hs in ['-0.5', '0.5', '2.25']:
            h = mpf(hs)
            if h <= grid[0]: continue
            T = K.T(h)
            ok(abs(diff(K.T, h) - l * eta(K, T)) < mpf(10) ** (-15), "T_q' = l eta(T_q)")
            ok(abs(diff(K.T, h, 2) - l ** 2 * eta(K, T) * etap(K, T)) < mpf(10) ** (-12),
               "T_q'' = l^2 eta eta'  (2.2)")
            eps = eps_star
            Te = lambda x: Teps(K, eps, x)
            u1 = l - 2 * pi * eps * sin(2 * pi * h)
            u2 = -4 * pi ** 2 * eps * cos(2 * pi * h)
            y = Te(h)
            ok(abs(diff(Te, h, 2) - eta(K, y) * (u1 ** 2 * etap(K, y) + u2)) < mpf(10) ** (-12),
               "transport identity (2.3) for the perturbed solution")


def t02_unit_shift():
    """Lemma 1.2: Phi_q(T(h)) = Phi_q(a) T(h-1) for every solution of (R3); hence
       (Phi_q o T)'' (h) = Phi_q(a) T''(h-1) and the two natural coordinates are one axiom."""
    for (qs, as_) in PAIRS[:2] + PAIRS[4:6]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        for sol in (K.T, lambda x: Teps(K, eps_star, x)):
            for hs in ['0.4', '1.75', '3.0']:
                h = mpf(hs)
                ok(abs(Phi(q, sol(h)) - Phi(q, a) * sol(h - 1)) < TOL,
                   "Phi_q(T(h)) = Phi_q(a) T(h-1)")
                lhs = diff(lambda x: Phi(q, sol(x)), h, 2)
                ok(abs(lhs - Phi(q, a) * diff(sol, h - 1, 2)) < mpf(10) ** (-12),
                   "(Phi_q o T)''(h) = Phi_q(a) T''(h-1)")


def t03_second_derivative_signs():
    """Thm 3.1 / Prop 3.2: sign T_q'' = sigma on the LOCAL grid h in [-2,5], at 8 (q,a) pairs,
       in BOTH natural coordinates.  For a>1 this is global (Thm 3.1); for a<1 it is only the
       window -- the sign does change at large negative h, see group 4b."""
    for (qs, as_) in PAIRS:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        ok(sigma == (1 if a < 1 else -1) and (K.psi(1) > 0) == (a < 1), "sigma = sign psi(1)")
        for h in grid[::3]:
            ok(sigma * diff(K.T, h, 2) > 0, "sign T_q'' = sigma at (q,a,h)=(%s,%s,%s)" % (qs, as_, h))
            ok(sigma * diff(lambda x: Phi(q, K.T(x)), h, 2) > 0, "sign (Phi_q o T_q)'' = sigma")
        ok(-sigma * diff(K.T, grid[len(grid) // 2]) > 0,
           "T_q decreasing for a<1, increasing for a>1")


def t04_eta_prime():
    """Thm 3.1: eta' > 1 on (0,L) when a>1.  Prop 3.2(1): eta' < 1 on (L,inf) when a<1.
       eta'(L)=1.  Prop 3.4: f' < kappa < 1 and eta' -> ln kappa / ln lam for a<1."""
    for (qs, as_) in PAIRS:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        L = K.L
        ok(abs(etap(K, L) - 1) < mpf(10) ** (-12), "eta'(L) = 1")
        if a > 1:
            for t in ['0.02', '0.2', '0.5', '0.8', '0.95', '0.999']:
                y = L * mpf(t)
                d0 = diff(K.g, y, 2) / diff(K.g, y) * abs(eta(K, y))
                ok(etap(K, y) > 1 + d0 - mpf(10) ** (-12),
                   "eta' >= 1 + f''|eta|/f' on (0,L)  [Theorem 3.1]")
        else:
            kap = Phi(q, a) / (1 - q)
            ok(0 < kap < 1, "0 < kappa < 1 for a<1")
            for ys in ['0.9', '2.0', '9.0', '60.0']:
                ok(diff(K.g, mpf(ys)) < kap, "f' < kappa everywhere  [Prop 3.4(1)]")
            for t in ['0.05', '0.5', '3', '30']:
                ok(etap(K, L + mpf(t)) < 1, "eta' < 1 on (L,inf)  [Prop 3.2(1)]")
            far = etap(K, L + mpf(2000))
            ok(abs(far - m) < mpf('0.005'),
               "eta'(L+2000) near the MEAN ln kappa/ln lam -- not a limit  [Prop 3.4(3)]")
            ok(m > 0, "the mean is positive at this (q,a)")
            # Prop 3.4(2) [PROVED]: eta' strictly decreases along every backward orbit.
            z, prev = L + mpf(1), None
            for _ in range(6):
                z = Phi(q, z) / Phi(q, a)                      # f^{-1}(z) > z
                cur = etap(K, z)
                if prev is not None:
                    ok(cur < prev, "eta' strictly decreasing along the backward orbit")
                prev = cur


def t04b_counterexample():
    """Rem 3.6 (referee Sec 5): at (q,a)=(0.99,0.999), in regime (A), eta' CHANGES SIGN, so
       T_q is NOT convex on all of R for e_q<a<1 and Thm 4.1's hypothesis m>0 fails there.
       Series-free evaluation (orbit_data), independent of the Schroeder series."""
    mp.dps = 60
    try:
        q, a = mpf('0.99'), mpf('0.999')
        ok(e_q(q) < a < 1, "(0.99,0.999) is in regime (A) with a<1")
        L, lm, kap = Lfix(q, a), mult(q, a), Phi(q, a) / (1 - q)
        l = log(lm); mean = log(kap) / l
        _, _, psi1 = orbit_data(q, a, mpf(1))
        vals = {}
        for Y in ['10', '1000', '6686.7', '10000']:
            et, ep, ps = orbit_data(q, a, mpf(Y))
            vals[Y] = (ep, l ** 2 * et * ep, log(ps / psi1) / l)
            ok(et > 0, "eta > 0 on (L,inf)")
        ok(vals['10'][0] > 0 and vals['1000'][0] > 0 and vals['10000'][0] > 0, "eta' > 0 at 10, 1e3, 1e4")
        ok(vals['6686.7'][0] < 0, "eta'(6686.7) < 0: inf eta' < 0, so m <= 0")
        ok(abs(vals['6686.7'][0] + mpf('7.3916e-4')) < mpf('1e-7'), "eta'(6686.7) = -7.3916e-4")
        ok(vals['6686.7'][1] < 0 and vals['10000'][1] > 0, "T_q'' changes sign: NOT convex on R")
        ok(abs(vals['6686.7'][2] + mpf('8.84466')) < mpf('1e-4')
           and abs(vals['10000'][2] + mpf('10.68526')) < mpf('1e-4'), "the heights h(y)")
        # mean of the asymptotic profile R over one period of ln y
        N, acc, lo, hi = 24, mpf(0), None, None
        for i in range(N):
            _, ep, _ = orbit_data(q, a, mpf(10) ** 8 * exp(mpf(i) / N * abs(log(kap))))
            acc += ep; lo = ep if lo is None else min(lo, ep); hi = ep if hi is None else max(hi, ep)
        ok(abs(acc / N - mean) < mpf('1e-5'), "mean R = ln kappa/ln lam  [Prop 3.4(3)]")
        ok(lo < 0 < hi, "the profile R straddles 0 at (0.99,0.999)")
    finally:
        mp.dps = 25


def t05_periodic_defect():
    """Lemma 1.1 for a perturbed solution: T_eps solves (R3), T_eps(0)=1, T_eps(1)=a, agrees
       with T_q at every integer, and its Koenigs defect is exactly p(h)=eps(cos 2 pi h -1),
       1-periodic with p(0)=0 and p(1/2) = -2 eps != 0."""
    for (qs, as_) in PAIRS[:2] + PAIRS[4:6]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        eps = eps_star
        Te = lambda x: Teps(K, eps, x)
        p = lambda x: log(abs(K.psi(Te(x)))) - x * l - log(abs(K.psi(1)))
        ok(abs(Te(mpf(0)) - 1) < TOL and abs(Te(mpf(1)) - a) < TOL, "T_eps(0)=1, T_eps(1)=a")
        for hs in ['0.15', '0.5', '1.7']:
            h = mpf(hs)
            ok(abs(Te(h + 1) - f(q, a, Te(h))) < TOL, "T_eps solves the recurrence (R3)")
            ok(abs(p(h) - eps * (cos(2 * pi * h) - 1)) < mpf(10) ** (-15), "defect = p_eps")
            ok(abs(p(h) - p(h + 1)) < mpf(10) ** (-15), "defect is 1-periodic")
        ok(abs(p(mpf(0))) < mpf(10) ** (-15), "p(0)=0")
        ok(abs(p(mpf('0.5')) + 2 * eps) < mpf(10) ** (-15), "p(1/2) = -2 eps")
        for n in [0, 1, 2, 3]:
            ok(abs(Te(mpf(n)) - K.T(mpf(n))) < TOL, "T_eps(n) = T_q(n): integer data blind")
        ok(abs(Te(mpf('0.5')) - K.T(mpf('0.5'))) > mpf(10) ** (-6), "T_eps != T_q")


def t06_impostor_window():
    """Thm 4.1 on the LOCAL grid h in [-2,5]: at eps = eps_* = m l^2/(4 pi sqrt(pi^2+m^2 l^2))
       the impostor is still convex (a<1) / concave (a>1); at 4 eps_* it is not.  8 pairs.
       For a<1 this grid is not where the estimate saturates -- see group 6b."""
    for (qs, as_) in PAIRS:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        worst_in = max(-sigma * diff(lambda x: Teps(K, eps_star, x), h, 2) for h in grid)
        ok(worst_in < 0, "inside the window: sigma T_eps'' > 0 on the grid (%s,%s)" % (qs, as_))
        worst_out = max(-sigma * diff(lambda x: Teps(K, 4 * eps_star, x), h, 2) for h in grid)
        ok(worst_out > 0, "outside (4 eps_*): convexity/concavity fails (%s,%s)" % (qs, as_))
        ok(abs(eps_star - m * l ** 2 / (4 * pi * sqrt(pi ** 2 + m ** 2 * l ** 2))) < TOL,
           "window formula")
        if m * abs(l) <= pi * sqrt(3):
            ok(eps_star >= m * l ** 2 / (8 * pi ** 2), "Cor 4.2 simplified window")


def t06b_saturation_window():
    """Sharpness where the estimate of Thm 4.1 is actually saturated (eta'(T) ~ m): h -> -inf
       for a<1, h -> +inf for a>1.  Q(h) = p'' + (l+p')^2 eta'(T_eps(h)) has sign = sigma T''.
       At eps_* the sign holds; at 1.2 eps_* it is lost -- the window is sharp within 20% on
       these four pairs, and within 5% at three of them (referee Sec 10)."""
    for (qs, as_) in [PAIRS[0], PAIRS[2], PAIRS[4], PAIRS[5]]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        lo = mpf(-13) if a < 1 else mpf(4)
        win = [lo + mpf(i) / 20 for i in range(21)]
        Q = lambda eps, h: (-4 * pi ** 2 * eps * cos(2 * pi * h)
                            + (l - 2 * pi * eps * sin(2 * pi * h)) ** 2 * etap(K, Teps(K, eps, h)))
        ok(min(Q(eps_star, h) for h in win) > 0,
           "saturation region: sign holds at eps_* (%s,%s)" % (qs, as_))
        ok(min(Q(mpf('1.2') * eps_star, h) for h in win) < 0,
           "saturation region: sign lost at 1.2 eps_* (%s,%s)" % (qs, as_))


def t07_no_finite_order():
    """Thm 5.1: for every k<=3 there is eps_k>0 with sign T_eps^{(k+1)} = sigma(-1)^{k+1} on a
       half-line -- the same sign pattern as T_q -- so no eventual k-convexity/k-concavity
       axiom separates them.  Empirically eps_k = (|l|/2pi)^{k+1}/4 is admissible and 16 eps_k
       is not: the order-k window shrinks geometrically in k, like (|ln lam|/2pi)^{k+1}.
       Derivatives by mpmath.diff (central differences of step 1/8 are too crude at order 4)."""
    HS = ['3', '3.25', '3.5', '3.75', '5']
    for (qs, as_) in PAIRS[:2] + PAIRS[4:6]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        for k in range(4):
            want = sigma * (-1) ** (k + 1)
            eps_k = (abs(l) / (2 * pi)) ** (k + 1) / 4
            for hs in HS:
                ok(want * diff(K.T, mpf(hs), k + 1) > 0,
                   "sign T_q^{(%d)} = sigma(-1)^{%d} at h=%s (%s,%s)" % (k + 1, k + 1, hs, qs, as_))
                ok(want * diff(lambda x: Teps(K, eps_k, x), mpf(hs), k + 1) > 0,
                   "impostor keeps the order-%d sign at h=%s (%s,%s)" % (k, hs, qs, as_))
            ok(min(want * diff(lambda x: Teps(K, 16 * eps_k, x), mpf(hs), k + 1) for hs in HS) < 0,
               "order-%d sign lost at 16 eps_k (%s,%s)" % (k, qs, as_))
            ok(abs(Teps(K, eps_k, mpf('0.5')) - K.T(mpf('0.5'))) > mpf(10) ** (-8),
               "the order-%d impostor really differs from T_q" % k)


def t08_koenigs_order_zero():
    """Prop 6.1: order 0 fails in the Koenigs coordinate too -- for eps < |l|/2pi the defect
       keeps u strictly decreasing -- while order 1 there is exactly Theorem 3.1: u affine for
       T_q, and u'' = p'' != 0 for the impostor."""
    for (qs, as_) in PAIRS[:2] + PAIRS[4:6]:
        q, a, K, l, sigma, m, eps_star, grid = setup(qs, as_)
        eps = min(eps_star, abs(l) / (4 * pi))
        u = lambda x: log(abs(K.psi(Teps(K, eps, x))))
        for hs in ['0.1', '0.35', '0.6', '0.9']:
            h = mpf(hs)
            ok(diff(u, h) < 0, "u strictly decreasing: 0-concave, yet T_eps != T_q")
        ok(diff(u, mpf('0.5'), 2) > 0 and diff(u, mpf(0), 2) < 0,
           "u'' changes sign: not convex on any interval of length 1 (Thm 3.1)")
        uq = lambda x: log(abs(K.psi(K.T(x))))
        ok(abs(diff(uq, mpf('0.7'), 2)) < mpf(10) ** (-12), "u affine for T_q")


def t09_szekeres_q1():
    """Sec 7.2: at q=1, f(y)=a^y with 1<a<e^{1/e} has L in (1,e), lam=ln L in (0,1), sigma=-1;
       regular tetration is strictly concave and admits concave analytic impostors."""
    for as_ in ['1.4', '1.44']:
        a = mpf(as_); K = regular_tetration(a); l = log(K.lm)
        ok(1 < K.L < mp.e and 0 < K.lm < 1, "L in (1,e), lam in (0,1)")
        ok(abs(K.lm - log(K.L)) < mpf(10) ** (-18), "lam = ln L")
        ok(K.psi(1) < 0, "sigma = -1")
        grid = [mpf(i) / 4 for i in range(-2, 17)]
        for h in grid[::2]:
            ok(diff(K.T, h, 2) < 0, "regular tetration strictly concave (Thm 3.1 at q=1)")
            ok(abs(K.T(h + 1) - a ** K.T(h)) < TOL, "T(h+1) = a^T(h)")
        eps_star = l ** 2 / (4 * pi * sqrt(pi ** 2 + l ** 2))
        ok(max(diff(lambda x: Teps(K, eps_star, x), h, 2) for h in grid) < 0,
           "impostor still concave inside the window")
        ok(max(diff(lambda x: Teps(K, 4 * eps_star, x), h, 2) for h in grid) > 0,
           "concavity fails at 4 eps_*")
        ok(abs(Teps(K, eps_star, mpf(2)) - K.T(mpf(2))) < TOL
           and abs(Teps(K, eps_star, mpf('0.5')) - K.T(mpf('0.5'))) > mpf(10) ** (-6),
           "impostor matches at integers, differs at half-integers")


TESTS = [t01_generator_and_transport, t02_unit_shift, t03_second_derivative_signs,
         t04_eta_prime, t04b_counterexample, t05_periodic_defect, t06_impostor_window,
         t06b_saturation_window, t07_no_finite_order, t08_koenigs_order_zero, t09_szekeres_q1]


def main():
    failed = 0
    for t in TESTS:
        try:
            t(); print("OK   %s  --  %s" % (t.__name__, (t.__doc__ or "").split("\n")[0]))
        except Exception as exc:
            failed += 1; print("FAIL %s: %s" % (t.__name__, exc))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
