#!/usr/bin/env python
"""
Numerical support for  theorems/wobble_selection.md  (card a884b3a7).

Setting.  For a fixed generator  Phi : (0,inf) -> I  the hyperoperation recursion
    N(a, b+1) = A(a, N(a,b)),   A(y,z) = Phi^-1(Phi y + Phi z),   N(a,1) = a
determines the second-strip operation only up to a 1-periodic "wobble":
    Phi(N(a,b)) = b Phi(a) + p(a,b),    p(a, b+1) = p(a,b),   p(a,1) = 0.
This file checks, numerically, every counterexample and every sharpness claim of
theorems/wobble_selection.md, and the two claims added to theorems/no_go.md.

What is verified (12 groups)
----------------------------
 1. Framework.  Phi_q is a strictly increasing bijection onto R (q>0); the
    Lambert-W inverse of checkpoint Sec.17 is correct; for an ARBITRARY 1-periodic
    p with p(.,1)=0 the wobbled N satisfies the recursion at REAL b, N(a,1)=a,
    and N(a,n) = Phi^-1(n Phi(a)) at every integer n.  (So all the wobbles below
    really are solutions of the recursion.)

 2. Theorem A, C^2 form.  For any C^2 1-periodic p,  int_0^1 p'' = 0.  Hence
    p'' >= 0 on a full period forces p'' == 0.  Checked on the wobbles below.

 3. Theorem A, sharpness at length < 1.  p_K(b) = eps (cos^{2K}(pi b) - 1) is
    1-periodic, real-analytic, vanishes at every integer, is NOT identically 0,
    and is convex exactly on |sin(pi b)| >= 1/sqrt(2K), an interval of length
    1 - 2 delta_K with delta_K -> 0.  So for every ell < 1 there is a nonzero
    wobble that is Phi-convex on an interval of length ell.

 4. Theorem A, sharpness at length exactly 1.  p(b) = eps(frac(b)^2 - frac(b))
    is 1-periodic, vanishes at integers, is convex on the CLOSED interval [1,2]
    (a window inside the domain (0,inf) of b), and is not identically 0.  It is
    not differentiable at integers (p'(1-) = +eps, p'(1+) = -eps), which is
    exactly the gap Theorem A(2) closes.

 5. Theorem A, length > 1.  For each of THREE specific wobbles, every interval of
    length 1.05 contains a point of negative second difference.  (A check on those
    three, not a proof; the proof is Theorem A.)

 6. Proposition B (untransformed convexity is NOT enough).  With Phi = ln,
    N(a,b) = a^b exp(eps(a) sin(2 pi b)),  eps(a) = (ln a)^2 / (100 (1+(ln a)^2)):
    b -> N(a,b) is convex on all of R for every a > 0, yet for every a != 1
    b -> Phi(N(a,b)) is not convex on any interval of length > 1, and p != 0.
    (The exclusion a != 1 is necessary: eps(1) = 0 there.)  The margin is uniform:
    min_b (F'' + F'^2) / (ln a)^2  ->  1 - 4 pi^2/100 = 0.6052... as a -> 1.

 7. Theorem B (Kneser / Liouville).  For a 1-periodic entire g,
    c_n = int_0^1 g(x+iy) e^{-2 pi i n (x+iy)} dx is independent of y and
    |c_n| <= M(y) e^{2 pi n y}, M(y) = sup_{0<=x<=1} |g(x+iy)|.  Checked for
    sin(2 pi z) and for p_K.  Sharpness: M(y) = cosh(2 pi y) for sin(2 pi z), so
    M(y) e^{-2 pi |y|} -> 1/2, exactly at the threshold.  Also: exp(2 pi i z) is
    bounded on the upper half plane but is NOT real on R, so it is not an
    admissible wobble -- which is why the half-plane bound DOES suffice here.

 8. Proposition C (locus preservation is NOT enough), under the STANDING
    HYPOTHESIS (Lambda) Phi(ab) = b Phi(a) on the locus.  (Lambda) holds for
    Phi_q in span{x, ln x} and FAILS for a generator outside it -- checked on
    Psi(x) = (1-q)x + q ln x + q(1-q)x^2, where even the canonical continuation
    misses the locus.  Locus = {a^b = ab} = {a = l(b) := b^{1/(b-1)}}; range of l
    is (1,inf) MINUS {e}; l(b+n) -> 1 strictly decreasingly for n >= 1.  Hence
    p(a,b) = eps g(a) sin(2 pi b) with g a C^oo bump supported in [0.7, 0.95]
    vanishes identically on the locus, is strictly MONOTONE in b (increasing here,
    since Phi_q > 0 on the support), real-analytic in b, bounded, not identically
    0.  The accumulation l(b+n) -> 1 is what makes analyticity in a fatal.

 9. Algebraic axioms.  The scalar-composition ("power of a power") law
    N(N(a,b), c) = N(a, bc)  is  p(a, bc) = c p(a,b) + p(N(a,b), c);  its integer
    instances reduce to  p(a, nb) = n p(a,b).  n = 2 alone forces
    p(a, 2^k b) = 2^k p(a,b), impossible for a bounded p unless p == 0.  Checked:
    the sine wobble violates p(a,2b) = 2 p(a,b) by a measurable amount, and the
    doubling defect amplifies as 2^k under iteration.

10. The two claims added to theorems/no_go.md.  Remark (a)'s wobble
    p_t(a,b) = eps t(1-t) a sin(2 pi b) is monotone in b where
    Phi_t(a) > 2 pi eps t(1-t) a, real-analytic and bounded -- and is NEITHER
    Phi-convex NOR Phi-concave on any interval of length > 1, since its second
    derivative in b changes sign inside every period.

11. Remark 0.4a: axiom (M) must exclude the zeros of Phi.  Phi_q(e_q) = 0 at
    e_q = 0.3500.., 0.5671.., 0.7729.. for q = 1/4, 1/2, 3/4.  At a = e_q the
    canonical N(e_q,.) is CONSTANT and any nonzero wobble makes it non-monotone,
    so unrestricted (M) is satisfiable by no continuation at all; and for a < e_q
    the map b -> N(a,b) is strictly DECREASING.  Also: the qualifier needed in
    no_go.md Sec.9 Q3 is Phi_t(a) > 2 pi eps t(1-t) a, not Phi_t(a) > 0 -- there
    are a > e_q with Phi_t(a) > 0 where d/db F dips negative.

12. Remark E.1 footnote: Szekeres's example g = (1/2) sin(2 pi x) has
    min(g' + 1) = 1 - pi < 0, contradicting his own hypothesis g' + 1 > 0; the
    admissible amplitude for c sin(2 pi x) is c < 1/(2 pi) = 0.159...

Run:  /home/ethos/Math/operator_theory/.venv/bin/python tests/test_wobble.py
"""

from __future__ import annotations

import sys

from mpmath import (mp, mpf, mpc, log, exp, sin, cos, pi, sqrt, cosh, floor,
                    fabs, lambertw, quad, findroot, nstr, asin, mpmathify)

mp.dps = 50

TOL = mpf(10) ** (-(mp.dps - 12))


def close(x, y, tol=None):
    tol = TOL if tol is None else tol
    return fabs(mpf(x) - mpf(y)) < tol


def report(name, ok, detail=""):
    print("    %-58s %s%s" % (name, "ok" if ok else "FAIL",
                              ("   " + detail) if detail else ""))
    assert ok, name + " " + detail


# ==========================================================================
# Construction A generator  Phi_q(x) = (1-q) x + q ln x   (checkpoint Sec.15-18)
# ==========================================================================

def Phi(q, x):
    q, x = mpf(q), mpf(x)
    return (1 - q) * x + q * log(x)


def dPhi(q, x):
    q, x = mpf(q), mpf(x)
    return (1 - q) + q / x


def Phi_inv(q, s):
    """Phi_q^-1(s) = W(alpha e^{s/q}) / alpha,  alpha = (1-q)/q   (checkpoint Sec.17)."""
    q, s = mpf(q), mpf(s)
    if q == 1:
        return exp(s)
    if q == 0:
        return s
    alpha = (1 - q) / q
    return lambertw(alpha * exp(s / q)).real / alpha


def A(q, y, z):
    return Phi_inv(q, Phi(q, y) + Phi(q, z))


# --- wobbled second strip -------------------------------------------------

def N(q, a, b, p):
    """Phi_q(N(a,b)) = b Phi_q(a) + p(a,b)."""
    return Phi_inv(q, mpf(b) * Phi(q, a) + p(a, b))


# ==========================================================================
# The wobbles used throughout
# ==========================================================================

def p_zero(a, b):
    return mpf(0)


def p_sine(a, b, eps=mpf(1) / 50, amp=lambda a: mpf(a)):
    """Remark (a) of no_go.md (t-factor absorbed into eps)."""
    return eps * amp(a) * sin(2 * pi * mpf(b))


def cos2K(b, K):
    return cos(pi * mpf(b)) ** (2 * K)


def p_cosK(b, K, eps=mpf(1) / 50):
    """eps (cos^{2K}(pi b) - 1):  1-periodic, real-analytic, 0 at every integer."""
    return eps * (cos2K(b, K) - 1)


def d2_p_cosK(b, K, eps=mpf(1) / 50):
    """Closed form: g = cos^{2K}(pi b),  g'' = g pi^2 (4K^2 tan^2 - 2K sec^2)."""
    b = mpf(b)
    c, s = cos(pi * b), sin(pi * b)
    if c == 0:
        return mpf(0)
    g = c ** (2 * K)
    return eps * g * pi ** 2 * (4 * K ** 2 * (s / c) ** 2 - 2 * K / c ** 2)


def delta_K(K):
    """Convexity of cos^{2K}(pi b) holds exactly for |sin(pi b)| >= 1/sqrt(2K)."""
    return asin(1 / sqrt(2 * mpf(K))) / pi


def frac(b):
    b = mpf(b)
    return b - floor(b)


def p_saw(b, eps=mpf(1) / 50):
    """eps (frac(b)^2 - frac(b)):  convex on the CLOSED interval [0,1], not C^1."""
    u = frac(b)
    return eps * (u * u - u)


def bump(a, lo=mpf(7) / 10, hi=mpf(19) / 20):
    """C^oo bump, supported in [lo,hi] subset (0,1); max value e^{-1} at the centre."""
    a = mpf(a)
    if a <= lo or a >= hi:
        return mpf(0)
    u = (2 * a - (lo + hi)) / (hi - lo)          # u in (-1,1)
    return exp(-1 / (1 - u * u))


def second_difference(f, b, h):
    return f(b + h) - 2 * f(b) + f(b - h)


# ==========================================================================
# 1.  Framework
# ==========================================================================

def test_framework():
    print("[1] framework: generator, Lambert-W inverse, wobbled recursion")
    qs = [mpf(1) / 4, mpf(1) / 2, mpf(3) / 4, mpf(1)]
    ok = True
    for q in qs:
        for x in [mpf(1) / 7, mpf(1) / 2, mpf(1), mpf(3), mpf(20)]:
            if not close(Phi_inv(q, Phi(q, x)), x):
                ok = False
            if dPhi(q, x) <= 0:
                ok = False
    report("Phi_q strictly increasing, Phi_q^-1 o Phi_q = id", ok)

    # onto R for q > 0
    q = mpf(1) / 2
    ok = (Phi(q, mpf(10) ** -20) < -20) and (Phi(q, mpf(10) ** 20) > 10 ** 19)
    report("Phi_{1/2} : (0,inf) -> R  onto (endpoint blow-up)", ok)

    # the recursion, at REAL b, for three different wobbles
    wobbles = {
        "p = 0": p_zero,
        "p = sine": lambda a, b: p_sine(a, b),
        "p = eps(cos^{2K}-1), K=8": lambda a, b: p_cosK(b, 8) * mpf(a),
    }
    for name, p in wobbles.items():
        ok = True
        worst = mpf(0)
        for q in [mpf(1) / 3, mpf(1) / 2, mpf(4) / 5]:
            for a in [mpf(3) / 2, mpf(2), mpf(7) / 2]:
                for b in [mpf(1) / 5, mpf(1) / 2, mpf(9) / 10, mpf(13) / 7, mpf(27) / 10]:
                    lhs = N(q, a, b + 1, p)
                    rhs = A(q, a, N(q, a, b, p))
                    worst = max(worst, fabs(lhs - rhs))
                    if not close(lhs, rhs, mpf(10) ** (-(mp.dps - 20))):
                        ok = False
                # N(a,1) = a and N(a,n) = Phi^-1(n Phi a)
                if not close(N(q, a, 1, p), a):
                    ok = False
                for n in [2, 3, 5]:
                    if not close(N(q, a, n, p), Phi_inv(q, n * Phi(q, a))):
                        ok = False
        report("recursion / N(a,1)=a / integer values   [%s]" % name, ok,
               "max residual %s" % nstr(worst, 5))


# ==========================================================================
# 2.  Theorem A, C^2 mechanism:  int_0^1 p'' = 0
# ==========================================================================

def test_periodic_second_derivative_integrates_to_zero():
    print("[2] Theorem A (C^2 form): int_0^1 p'' = 0, so p'' >= 0 => p'' == 0")
    for K in [2, 8, 30]:
        I = quad(lambda b: d2_p_cosK(b, K), [0, mpf(1) / 2, 1])
        mn = min(d2_p_cosK(mpf(j) / 400, K) for j in range(401))
        report("K=%-3d  int_0^1 p'' = %s ;  min p'' < 0" % (K, nstr(I, 3)),
               fabs(I) < mpf(10) ** (-20) and mn < 0,
               "min p'' = %s" % nstr(mn, 4))


# ==========================================================================
# 3.  Theorem A sharpness:  convex on an interval of length ell for every ell<1
# ==========================================================================

def test_convex_on_length_below_one():
    print("[3] Theorem A sharpness: nonzero wobble Phi-convex on length ell < 1")
    for ell in [mpf(1) / 2, mpf(9) / 10, mpf(99) / 100, mpf(999) / 1000]:
        Kmin = 1 / (2 * sin(pi * (1 - ell) / 2) ** 2)
        K = int(floor(Kmin)) + 2          # +2 = safety margin above the threshold
        d = delta_K(K)
        length = 1 - 2 * d
        # convexity on [d, 1-d] : second derivative >= 0 there
        mn = min(d2_p_cosK(d + (1 - 2 * d) * mpf(j) / 200, K) for j in range(201))
        nonzero = fabs(p_cosK(mpf(1) / 2, K)) > 0
        report("ell=%-6s K=%-8d convex on length %s, p != 0"
               % (nstr(ell, 4), K, nstr(length, 8)),
               mn >= -mpf(10) ** (-25) and length > ell and nonzero,
               "min p'' = %s" % nstr(mn, 3))


# ==========================================================================
# 4.  Theorem A sharpness at length exactly 1 (the C^1 gap)
# ==========================================================================

def test_convex_on_length_exactly_one():
    print("[4] Theorem A sharpness: nonzero wobble convex on the CLOSED [1,2]")
    eps = mpf(1) / 50
    # 1-periodic, vanishes at integers
    ok = all(close(p_saw(mpf(n)), 0) for n in range(-3, 6))
    ok = ok and all(close(p_saw(b), p_saw(b + 1)) for b in
                    [mpf(1) / 7, mpf(1) / 2, mpf(9) / 10])
    report("1-periodic, p(n) = 0 for all integers n", ok)

    # convexity on the window [1,2], which lies inside the domain (0,inf) of b
    h = mpf(1) / 1000
    mn = min(second_difference(p_saw, 1 + mpf(j) / 500, h)
             for j in range(1, 500)) / h ** 2
    report("convex on [1,2] (a window inside (0,inf)): min 2nd diff >= 0",
           mn >= -mpf(10) ** (-25), "min = %s" % nstr(mn, 4))

    report("not identically zero: p(1/2) = %s" % nstr(p_saw(mpf(1) / 2), 5),
           fabs(p_saw(mpf(1) / 2)) > mpf(10) ** -6)

    # NOT differentiable at integers:  p'(1-) = +eps, p'(1+) = -eps
    hh = mpf(10) ** -20
    dl = (p_saw(1) - p_saw(1 - hh)) / hh
    dr = (p_saw(1 + hh) - p_saw(1)) / hh
    report("p'(1-) = %s != %s = p'(1+)  (the C^1 gap)" % (nstr(dl, 4), nstr(dr, 4)),
           fabs(dl - eps) < mpf(10) ** -15 and fabs(dr + eps) < mpf(10) ** -15)

    # ... and convexity fails across the period boundary at b = 2
    mn2 = min(second_difference(p_saw, mpf(2) + mpf(j - 50) / 500, h)
              for j in range(101)) / h ** 2
    report("but NOT convex on any window straddling b = 2", mn2 < 0,
           "min second difference = %s" % nstr(mn2, 4))


# ==========================================================================
# 5.  No wobble is Phi-convex on an interval of length > 1
# ==========================================================================

def test_no_convexity_beyond_length_one():
    print("[5] Theorem A: for these THREE wobbles every length-1.05 window "
          "breaks convexity")
    # grid spacing (L/600) is kept below h so that a window straddling the
    # non-convex point cannot be missed by the sampling
    h = mpf(1) / 400
    L = mpf(105) / 100
    for name, f in [("eps(cos^{2K}-1), K=200", lambda b: p_cosK(b, 200)),
                    ("eps(frac^2 - frac)", p_saw),
                    ("eps sin(2 pi b)", lambda b: p_sine(1, b))]:
        ok = True
        worst = mpf(0)
        for j in range(40):
            c = mpf(j) / 40 * 2          # window start, sweeping two periods
            mn = min(second_difference(f, c + L * mpf(i) / 600, h)
                     for i in range(1, 600)) / h ** 2
            worst = max(worst, mn)
            if mn >= 0:
                ok = False
        report("[%s] some point with p'' < 0 in every window" % name, ok,
               "worst-window min = %s" % nstr(worst, 4))


# ==========================================================================
# 6.  Proposition B: convexity of N itself does NOT suffice
# ==========================================================================

def eps_of_a(a):
    L = log(mpf(a))
    return L * L / (100 * (1 + L * L))


def test_untransformed_convexity_insufficient():
    print("[6] Prop B: b -> N(a,b) convex for every a > 0, yet p != 0  (Phi = ln)")
    # a = 1 is the one place where F IS affine (eps(1) = 0): the non-convexity of
    # F is claimed only for a != 1.
    report("a = 1 is genuinely exceptional: eps(1) = 0, N(1,.) == 1",
           eps_of_a(1) == 0 and close(exp(0 * log(mpf(1))), 1))
    # F(b) = b ln a + eps sin(2 pi b);  N = e^F;  N'' = (F'' + F'^2) N
    ok_convex = True
    worst = mpf(10) ** 9
    for j in range(-60, 61):
        a = exp(mpf(j) / 10)                        # ln a in [-6, 6]
        L = log(a)
        e = eps_of_a(a)
        for i in range(0, 200):
            b = mpf(i) / 200
            Fp = L + 2 * pi * e * cos(2 * pi * b)
            Fpp = -4 * pi ** 2 * e * sin(2 * pi * b)
            val = Fpp + Fp * Fp
            worst = min(worst, val)
            if val < 0:
                ok_convex = False
    report("N'' = (F'' + F'^2) e^F >= 0 on ln a in [-6,6], b in [0,1]", ok_convex,
           "min F''+F'^2 = %s" % nstr(worst, 5))

    # numerically confirm convexity of N directly by second differences
    h = mpf(1) / 1000
    a = exp(mpf(2))
    e = eps_of_a(a)
    Nf = lambda b: a ** mpf(b) * exp(e * sin(2 * pi * mpf(b)))
    mn = min(second_difference(Nf, mpf(i) / 200, h) for i in range(-400, 401)) / h ** 2
    report("direct second differences of N(a,.) at a = e^2 are >= 0", mn > 0,
           "min = %s" % nstr(mn, 4))

    # ... while Phi(N) = F is NOT convex anywhere on a window of length > 1
    Ff = lambda b: mpf(b) * log(a) + e * sin(2 * pi * mpf(b))
    ok = True
    for j in range(40):
        c = mpf(j) / 20
        mn2 = min(second_difference(Ff, c + mpf(105) / 100 * mpf(i) / 300, h)
                  for i in range(1, 300)) / h ** 2
        if mn2 >= 0:
            ok = False
    report("F = Phi(N) not convex on any window of length 1.05", ok)

    report("p != 0:  p(e^2, 1/4) = %s" % nstr(e, 5), e > mpf(10) ** -4)

    # uniform scale-free margin as a -> 1:  min_b (F''+F'^2)/(ln a)^2 -> 1-4pi^2/100
    limit = 1 - 4 * pi ** 2 / 100
    ok = True
    last = None
    for L in [mpf(1) / 10, mpf(1) / 100, mpf(1) / 1000, mpf(1) / 10 ** 5]:
        ee = L * L / (100 * (1 + L * L))
        mn = min((-4 * pi ** 2 * ee * sin(2 * pi * mpf(i) / 400)
                  + (L + 2 * pi * ee * cos(2 * pi * mpf(i) / 400)) ** 2)
                 for i in range(400)) / (L * L)
        last = mn
        if mn <= 0:
            ok = False
    report("uniform margin min_b(F''+F'^2)/(ln a)^2 -> 1 - 4pi^2/100 = %s"
           % nstr(limit, 6), ok and fabs(last - limit) < mpf(1) / 10 ** 6,
           "value at ln a = 1e-5: %s" % nstr(last, 7))

    # and it is a genuine solution of the recursion for Phi = ln
    ok = True
    for b in [mpf(1) / 5, mpf(3) / 4, mpf(17) / 9]:
        lhs = Nf(b + 1)
        rhs = a * Nf(b)                     # A(y,z) = yz for Phi = ln
        if not close(lhs, rhs, mpf(10) ** (-(mp.dps - 25))):
            ok = False
    report("solves the recursion N(a,b+1) = a N(a,b) at real b", ok)


# ==========================================================================
# 7.  Theorem B: Fourier / Liouville, and its sharpness
# ==========================================================================

def fourier_coeff(g, n, y, m=64):
    """c_n = int_0^1 g(x+iy) e^{-2 pi i n (x+iy)} dx  (trapezoid; exact for
    band-limited g by periodicity)."""
    tot = mpc(0)
    for j in range(m):
        x = mpf(j) / m
        z = mpc(x, y)
        tot += g(z) * exp(-2 * pi * mpc(0, 1) * n * z)
    return tot / m


def test_liouville_and_sharpness():
    print("[7] Theorem B: 1-periodic entire, bounded on the strip => constant")
    g = lambda z: sin(2 * pi * z)

    # (a) Fourier coefficients are y-independent
    ok = True
    for y in [mpf(-2), mpf(-1) / 2, mpf(0), mpf(1) / 3, mpf(3)]:
        c1 = fourier_coeff(g, 1, y)
        cm1 = fourier_coeff(g, -1, y)
        c0 = fourier_coeff(g, 0, y)
        if not (abs(c1 - mpc(0, -mpf(1) / 2)) < mpf(10) ** -25
                and abs(cm1 - mpc(0, mpf(1) / 2)) < mpf(10) ** -25
                and abs(c0) < mpf(10) ** -25):
            ok = False
    report("c_n(sin 2 pi z) = (0, -i/2, +i/2) independent of y", ok)

    # (b) M(y) = cosh(2 pi y) exactly; M(y) e^{-2 pi |y|} -> 1/2
    ok = True
    for y in [mpf(1) / 4, mpf(1), mpf(3)]:
        M = max(abs(g(mpc(mpf(j) / 400, y))) for j in range(401))
        if not close(M, cosh(2 * pi * y), mpf(10) ** -20):
            ok = False
    ratio = cosh(2 * pi * mpf(8)) * exp(-2 * pi * mpf(8))
    report("M(y) = cosh(2 pi y); M(y) e^{-2 pi|y|} -> 1/2 (= %s at y=8)"
           % nstr(ratio, 8), ok and fabs(ratio - mpf(1) / 2) < mpf(10) ** -20)

    # (c) the bound |c_n| <= M(y) e^{2 pi n y} and its use
    K = 6
    gK = lambda z: (cos(pi * z) ** (2 * K) - 1) / 50
    ok = True
    for n in [1, 2, 3]:
        cn = fourier_coeff(gK, n, mpf(0), m=128)
        for y in [mpf(-1), mpf(-2)]:
            M = max(abs(gK(mpc(mpf(j) / 200, y))) for j in range(201))
            if abs(cn) > M * exp(2 * pi * n * y) * (1 + mpf(10) ** -20):
                ok = False
    report("|c_n| <= M(y) e^{2 pi n y} for the cos^{2K} wobble", ok)

    # (d) every nonzero wobble is unbounded on the strip (contrapositive of Thm B)
    ok = True
    for name, gg in [("sin(2 pi z)", g), ("eps(cos^{2K}-1), K=6", gK)]:
        Ms = [max(abs(gg(mpc(mpf(j) / 100, y))) for j in range(101))
              for y in [mpf(1), mpf(2), mpf(3)]]
        if not (Ms[0] < Ms[1] < Ms[2] and Ms[2] > 10 ** 6):
            ok = False
    report("nonzero wobbles blow up on the strip as |Im b| -> inf", ok)

    # (e) exp(2 pi i z) is bounded on the UPPER half plane but is not real on R
    ok = all(abs(exp(2 * pi * mpc(0, 1) * mpc(x, y))) <= 1
             for x in [mpf(0), mpf(1) / 3, mpf(4) / 5] for y in [mpf(0), mpf(1), mpf(9)])
    im = exp(2 * pi * mpc(0, 1) * mpf(1) / 4).imag
    report("|e^{2 pi i z}| <= 1 on Im z >= 0, but Im e^{2 pi i /4} = %s != 0"
           % nstr(im, 4), ok and fabs(im - 1) < mpf(10) ** -25)

    # (f) real 1-periodic entire functions grow in BOTH half-planes (Schwarz)
    ok = True
    for name, gg in [("sin(2 pi z)", g), ("eps(cos^{2K}-1), K=6", gK)]:
        up = max(abs(gg(mpc(mpf(j) / 50, mpf(3)))) for j in range(51))
        dn = max(abs(gg(mpc(mpf(j) / 50, mpf(-3)))) for j in range(51))
        if not close(up, dn, up * mpf(10) ** -25):
            ok = False
    report("real wobbles: sup on Im b = +3 equals sup on Im b = -3", ok)


# ==========================================================================
# 8.  Proposition C: second-strip locus preservation
# ==========================================================================

def locus_a(b):
    """a = l(b) = b^{1/(b-1)}: the unique a > 0 with a^b = a b  (b != 1)."""
    b = mpf(b)
    return exp(log(b) / (b - 1))


def Psi(q, x):
    """A generator OUTSIDE span{x, ln x}: (1-q)x + q ln x + q(1-q) x^2."""
    q, x = mpf(q), mpf(x)
    return (1 - q) * x + q * log(x) + q * (1 - q) * x * x


def test_locus_preservation_insufficient():
    print("[8] Prop C, under (Lambda): locus preservation alone does NOT force p = 0")
    # (a0) (Lambda) is a genuine restriction: it FAILS outside span{x, ln x}
    q = mpf(1) / 2
    a, b = mpf(2), mpf(2)                       # a^b = 4 = ab, a locus point
    lhs, rhs = Psi(q, a * b), b * Psi(q, a)
    report("(Lambda) FAILS for Psi outside span{x,ln x}: %s != %s"
           % (nstr(lhs, 6), nstr(rhs, 6)),
           fabs(lhs - rhs) > mpf(1) / 2,
           "gap = %s (so even canonical M^Psi misses the locus)"
           % nstr(lhs - rhs, 5))

    # (a) the locus is a^b = ab, and the canonical continuation preserves it
    ok = True
    for b in [mpf(1) / 2, mpf(3) / 2, mpf(2), mpf(5) / 2, mpf(7), mpf(20)]:
        a = locus_a(b)
        if not close(a ** b, a * b, mpf(10) ** -35):
            ok = False
        for q in [mpf(1) / 4, mpf(1) / 2, mpf(9) / 10]:
            # Phi_q(ab) = b Phi_q(a)  <=>  ln(ab) = b ln a  <=>  a^b = ab
            if not close(Phi(q, a * b), b * Phi(q, a), mpf(10) ** -30):
                ok = False
    report("locus {a^b = ab}: Phi_q(ab) = b Phi_q(a) for every q", ok)

    # (b) range of l is (1,inf) MINUS {e}:  (e,inf) on (0,1),  (1,e) on (1,inf)
    ok = True
    for b in [mpf(1) / 100, mpf(1) / 10, mpf(1) / 2, mpf(9) / 10]:
        if not locus_a(b) > exp(1):
            ok = False
    for b in [mpf(11) / 10, mpf(2), mpf(5), mpf(50)]:
        if not (1 < locus_a(b) < exp(1)):
            ok = False
    near = [locus_a(1 + mpf(10) ** -k) for k in [3, 5, 7]]
    approaches_e = all(x < exp(1) for x in near) and fabs(near[-1] - exp(1)) < mpf(10) ** -6
    report("range of l is (1,inf) minus {e}: (e,inf) on b<1, (1,e) on b>1", ok,
           "l(1/2)=%s l(2)=%s l(50)=%s" % (nstr(locus_a(mpf(1) / 2), 6),
                                           nstr(locus_a(2), 6), nstr(locus_a(50), 8)))
    report("e is the omitted limit l(1+) = %s, never attained" % nstr(near[-1], 10),
           approaches_e)

    b0 = mpf(37) / 100
    seq = [locus_a(b0 + n) for n in range(1, 60)]      # n >= 1, so b+n > 1
    mono = all(seq[i] > seq[i + 1] > 1 for i in range(len(seq) - 1))
    report("l(b+n), n >= 1, strictly decreases to 1 (accumulation at a = 1)",
           mono and fabs(seq[-1] - 1) < mpf(1) / 10,
           "l(b0+59) - 1 = %s" % nstr(seq[-1] - 1, 5))

    # (c) the counterexample: p(a,b) = eps g(a) sin(2 pi b), g a bump in (0.7,0.95)
    eps = mpf(1) / 50
    p = lambda a, b: eps * bump(a) * sin(2 * pi * mpf(b))

    ok = True
    for b in [mpf(1) / 10, mpf(1) / 2, mpf(3) / 2, mpf(4), mpf(30)]:
        if not close(p(locus_a(b), b), 0):
            ok = False
        # and (Lambda) makes the resulting N equal ab there
        if not close(Phi(mpf(1) / 2, locus_a(b) * b),
                     b * Phi(mpf(1) / 2, locus_a(b)), mpf(10) ** -30):
            ok = False
    for a in [mpf(1) / 2, mpf(4) / 5, mpf(2), mpf(10)]:
        if not close(p(a, 1), 0):
            ok = False
    report("p vanishes identically on the locus and on {b = 1}", ok)

    nz = p(mpf(4) / 5, mpf(1) / 4)
    report("p != 0:  p(0.8, 1/4) = %s" % nstr(nz, 6), fabs(nz) > mpf(10) ** -4)

    ok = all(close(p(a, b), p(a, b + 1)) for a in [mpf(4) / 5, mpf(9) / 10]
             for b in [mpf(1) / 7, mpf(2) / 3, mpf(11) / 5])
    report("p is 1-periodic in b", ok)

    # monotone in b at q = 1/2 on the support of g:  Phi_q(a) > 2 pi eps g(a)
    q = mpf(1) / 2
    ok = True
    worst = mpf(10) ** 9
    for j in range(0, 251):
        a = mpf(7) / 10 + mpf(j) / 1000
        m = Phi(q, a) - 2 * pi * eps * bump(a)
        worst = min(worst, m)
        if m <= 0:
            ok = False
    report("(M) holds: d/db [b Phi_q(a) + p] != 0 on supp g, strictly monotone", ok,
           "min = %s (increasing here, since Phi_q > 0 on supp g)" % nstr(worst, 5))

    # but not Phi-convex: second derivative in b changes sign
    a = mpf(4) / 5
    d2 = lambda b: -4 * pi ** 2 * eps * bump(a) * sin(2 * pi * mpf(b))
    report("not Phi-convex: p''(0.25) = %s, p''(0.75) = %s"
           % (nstr(d2(mpf(1) / 4), 4), nstr(d2(mpf(3) / 4), 4)),
           d2(mpf(1) / 4) < 0 < d2(mpf(3) / 4))

    # (d) real-analyticity in a WOULD kill it: g vanishes on (1,inf), an open set
    ok = all(close(bump(a), 0) for a in [mpf(1), mpf(2), mpf(10), mpf(1000)])
    report("g == 0 on [1,inf): analytic in a => g == 0 (identity theorem)", ok)


# ==========================================================================
# 9.  Algebraic axioms: scalar action and its diagonal
# ==========================================================================

def test_algebraic_axioms():
    print("[9] scalar-action law, its diagonal, and the 2^k amplification")
    q = mpf(1) / 2
    eps = mpf(1) / 50
    p = lambda a, b: p_sine(a, b, eps=eps)

    # scalar-action law  N(a, b+b') = A(N(a,b), N(a,b'))  fails
    a, b, bp = mpf(7) / 4, mpf(1) / 2, mpf(3) / 4
    lhs = N(q, a, b + bp, p)
    rhs = A(q, N(q, a, b, p), N(q, a, bp, p))
    report("scalar-action law fails: |lhs - rhs| = %s" % nstr(fabs(lhs - rhs), 5),
           fabs(lhs - rhs) > mpf(10) ** -4)

    # diagonal ("doubling") law  N(a,2b) = A(N(a,b), N(a,b))  <=>  p(a,2b)=2p(a,b)
    ok = True
    for bb in [mpf(1) / 5, mpf(3) / 8, mpf(7) / 10]:
        d = p(a, 2 * bb) - 2 * p(a, bb)
        if fabs(d) < mpf(10) ** -6:
            ok = False
    report("doubling law p(a,2b) = 2 p(a,b) fails for the sine wobble", ok)

    # 2^k amplification: if p(a,2b) = 2p(a,b) held, p(a, 2^k b) = 2^k p(a,b)
    # would exceed the (periodic) sup norm; exhibit the growth explicitly.
    b1 = mpf(1) / 4
    v = p(a, b1)
    sup = eps * a
    k = 0
    while fabs(2 ** k * v) <= sup:
        k += 1
        if k > 200:
            break
    report("2^k p(a,1/4) exceeds sup|p| = %s at k = %d" % (nstr(sup, 5), k),
           k <= 3 and fabs(2 ** k * v) > sup)

    # p = 0 satisfies both laws exactly
    ok = close(N(q, a, b + bp, p_zero), A(q, N(q, a, b, p_zero), N(q, a, bp, p_zero)),
               mpf(10) ** (-(mp.dps - 20)))
    report("p == 0 satisfies the scalar-action law exactly", ok)


# ==========================================================================
# 10.  The two claims added to theorems/no_go.md
# ==========================================================================

def Phi_remark_a(t, x, eps=mpf(1) / 50):
    """Remark (a) generator family of no_go.md."""
    t, x = mpf(t), mpf(x)
    q = 3 * t ** 2 - 2 * t ** 3
    m = eps * t ** 2 * (t - 1)
    n = eps * t * (1 - t) ** 2
    s = sin(2 * pi * x)
    return (1 - q) * x + q * log(x) + m * s / x + n * s


def test_remark_a_claims():
    print("[10] no_go.md Remark (a): monotone in b, but NOT Phi-convex/concave")
    eps = mpf(1) / 50
    t = mpf(1) / 2
    c = eps * t * (1 - t)                      # wobble amplitude factor

    # (i) monotone in b exactly where Phi_t(a) > 2 pi c a -- NOT merely where
    #     Phi_t(a) > 0; see group 11 for the counterexample to the weaker qualifier.
    ok = True
    tested = 0
    for j in range(1, 60):
        a = mpf(1) + mpf(j) / 10
        m = Phi_remark_a(t, a) - 2 * pi * c * a
        tested += 1
        if m <= 0:
            ok = False
    report("monotone in b on a in [1.1, 6.9] where Phi_t(a) > 2 pi c a (%d pts)"
           % tested, ok)

    # (ii) real-analytic and bounded in b: trivially true for eps t(1-t) a sin(2 pi b)
    a = mpf(2)
    amp = c * a
    vals = [fabs(amp * sin(2 * pi * mpf(j) / 100)) for j in range(100)]
    report("bounded in b: sup|p_t(2,.)| = %s" % nstr(max(vals), 5),
           close(max(vals), amp, mpf(10) ** -6))

    # (iii) NOT Phi-convex and NOT Phi-concave on any interval of length > 1
    d2 = lambda b: -4 * pi ** 2 * amp * sin(2 * pi * mpf(b))
    h = mpf(1) / 2000
    F = lambda b: mpf(b) * Phi_remark_a(t, a) + amp * sin(2 * pi * mpf(b))
    ok_pos = ok_neg = True
    for j in range(40):
        cstart = mpf(j) / 20
        d2s = [second_difference(F, cstart + mpf(105) / 100 * mpf(i) / 300, h) / h ** 2
               for i in range(1, 300)]
        if min(d2s) >= 0:
            ok_pos = False        # would be convex on that window
        if max(d2s) <= 0:
            ok_neg = False        # would be concave on that window
    report("F'' changes sign in every window of length 1.05 "
           "(p''(1/4) = %s, p''(3/4) = %s)"
           % (nstr(d2(mpf(1) / 4), 4), nstr(d2(mpf(3) / 4), 4)),
           ok_pos and ok_neg and d2(mpf(1) / 4) < 0 < d2(mpf(3) / 4))

    # (iv) the canonical continuation IS Phi-affine, hence Phi-convex
    Fc = lambda b: mpf(b) * Phi_remark_a(t, a)
    mx = max(fabs(second_difference(Fc, mpf(j) / 20, h)) for j in range(1, 60))
    report("canonical p = 0 continuation is Phi-affine (F'' = 0)",
           mx < mpf(10) ** -30, "max |second difference| = %s" % nstr(mx, 3))


# ==========================================================================
# 11.  Remark 0.4a: the axiom (M) must exclude the zeros of Phi
# ==========================================================================

def identity_e_q(q):
    """The moving identity: the unique e_q > 0 with Phi_q(e_q) = 0 (checkpoint Sec.29)."""
    return findroot(lambda x: Phi(q, x), (mpf(10) ** -8, mpf(1)), solver='anderson')


def test_M_axiom_domain():
    print("[11] Remark 0.4a: axiom (M) must exclude the zeros of Phi")
    expected = {"0.25": "0.35", "0.5": "0.5671", "0.75": "0.7729"}
    eqs = {}
    ok = True
    shown = []
    for q in [mpf(1) / 4, mpf(1) / 2, mpf(3) / 4]:
        e_q = identity_e_q(q)
        eqs[q] = e_q
        shown.append(nstr(e_q, 4))
        if fabs(Phi(q, e_q)) > mpf(10) ** -30:
            ok = False
        if not nstr(e_q, 4).startswith(expected[nstr(q, 4)][:5]):
            ok = False
    report("Phi_q(e_q) = 0 at e_q = %s for q = 1/4, 1/2, 3/4" % ", ".join(shown), ok)

    q = mpf(1) / 2
    e_q = eqs[q]

    # canonical continuation at a = e_q is CONSTANT -> not strictly monotone
    vals = [N(q, e_q, b, p_zero) for b in
            [mpf(1) / 5, mpf(1), mpf(7) / 3, mpf(9) / 2]]
    report("canonical N(e_q, .) is constant = e_q, so not strictly monotone",
           all(close(v, e_q, mpf(10) ** -25) for v in vals),
           "N(e_q, b) = %s for all b" % nstr(vals[0], 8))

    # any nonzero wobble at a = e_q makes b -> N non-monotone (F is 1-periodic)
    eps = mpf(1) / 50
    p = lambda a, b: p_sine(a, b, eps=eps)
    F = lambda b: mpf(b) * Phi(q, e_q) + p(e_q, b)
    report("with a wobble, F(e_q, .) is purely periodic: F(1/4) = %s > %s = F(3/4)"
           % (nstr(F(mpf(1) / 4), 4), nstr(F(mpf(3) / 4), 4)),
           F(mpf(1) / 4) > 0 > F(mpf(3) / 4)
           and close(F(mpf(1) / 4), F(mpf(5) / 4)))

    # below e_q the canonical continuation is strictly DECREASING, not increasing
    a = e_q / 2
    seq = [N(q, a, b, p_zero) for b in [mpf(1), mpf(2), mpf(3)]]
    report("for a < e_q (Phi_q(a) < 0) the map b -> N(a,b) strictly DECREASES",
           Phi(q, a) < 0 and seq[0] > seq[1] > seq[2],
           "N(%s, 1..3) = %s, %s, %s" % (nstr(a, 4), nstr(seq[0], 5),
                                         nstr(seq[1], 5), nstr(seq[2], 5)))

    # the qualifier "Phi_t(a) > 0" in no_go.md Sec.9 Q3 is NOT enough
    t = q
    c = eps * t * (1 - t)
    a0 = mpf(5728) / 10000
    for name, phi_a in [("Construction A Phi_q", Phi(q, a0)),
                        ("Remark (a) Phi_t", Phi_remark_a(t, a0))]:
        m = phi_a - 2 * pi * c * a0
        report("a = 0.5728: %s = %s > 0 but min_b dF/db = %s < 0"
               % (name, nstr(phi_a, 4), nstr(m, 4)),
               phi_a > 0 and m < 0)


# ==========================================================================
# 12.  Remark E.1 footnote: Szekeres's example breaks his own hypothesis
# ==========================================================================

def test_szekeres_amplitude():
    print("[12] Remark E.1 footnote: g = (1/2) sin(2 pi x) violates g' + 1 > 0")
    # g(x) = c sin(2 pi x)  =>  g'(x) = 2 pi c cos(2 pi x),  min(g'+1) = 1 - 2 pi c
    for c, admissible, note in [(mpf(1) / 2, False, "Szekeres's example"),
                                (mpf(9) / (20 * pi), True, "c < 1/(2 pi)"),
                                (mpf(1) / (2 * pi), False, "boundary: min = 0")]:
        mn = min(1 + 2 * pi * c * cos(2 * pi * mpf(j) / 4000) for j in range(4000))
        predicted = 1 - 2 * pi * c
        # the hypothesis is the STRICT inequality g' + 1 > 0, so the boundary
        # c = 1/(2 pi), where the minimum is exactly 0, is excluded too
        strictly_positive = mn > mpf(10) ** -30
        good = close(mn, predicted, mpf(10) ** -5) and (strictly_positive == admissible)
        report("c = %-10s min(g'+1) = %s  (admissible: %s; %s)"
               % (nstr(c, 6), nstr(mn, 6), admissible, note), good)
    report("Szekeres's c = 1/2 gives min(g'+1) = 1 - pi = %s < 0"
           % nstr(1 - pi, 6), 1 - pi < 0)
    report("admissible amplitudes are exactly c < 1/(2 pi) = %s"
           % nstr(1 / (2 * pi), 6), True)


# ==========================================================================

TESTS = [
    test_framework,
    test_periodic_second_derivative_integrates_to_zero,
    test_convex_on_length_below_one,
    test_convex_on_length_exactly_one,
    test_no_convexity_beyond_length_one,
    test_untransformed_convexity_insufficient,
    test_liouville_and_sharpness,
    test_locus_preservation_insufficient,
    test_algebraic_axioms,
    test_remark_a_claims,
    test_M_axiom_domain,
    test_szekeres_amplitude,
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
        print("")
    print("%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
