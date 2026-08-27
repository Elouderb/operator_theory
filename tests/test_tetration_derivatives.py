#!/usr/bin/env python
"""Numerical/symbolic support for theorems/tetration_derivatives.md (card d5b36f1a).

Part A  t_n(x)=x^^n: recursion (A1), the Bell form (A2) for (x^x)^(n) and the
        Lehmer-Comtet values, the structure theorem A.3 (t_n^(m)=t_n P_{n,m},
        deg_{ln x} P_{n,m}=m(n-1), leading coeff (t_2...t_{n-1})^m), and the
        deformed integer-height recursion (A4) for d/da T_q(a,n).
Part B  the flow formula dT_q/dh = V_a(T_q) (cited; checked here at >=6 heights).
Part C  the fourth strip: g_a=T_q(a,.) extended one step left, its two fixed
        points p_0 (repelling) / p_1 (attracting), lam_5=g_a'(p_1)=V_a(p_1),
        psi_5 by the Koenigs harness of tests/test_third_strip.py one level up,
        T4(y)=psi_5^{-1}(lam_5^y psi_5(1)) with T4(1)=a, T4(y+1)=g_a(T4(y)).
Groups: 1 tower recursion | 2 x^x nth derivative | 3 structure theorem |
        4 deformed a-recursion | 5 flow formula | 6 pentation fixed points |
        7 the fourth strip | 8 referee round-1 fixes (C-1, C-2).
Statement numbers refer to theorems/tetration_derivatives.md (revised 2026-08-27 after
referee round 1, theorems/tetration_derivatives_REFEREE.md).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp
from mpmath import mp, mpf, log, diff, findroot

import test_third_strip as TS

mp.dps = 40
TOL = mpf(10) ** (-25)

X = sp.symbols('x', positive=True)


def ok(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ------------------------------------------------------------------ Part A helpers
def tower(n, x):
    """t_n(x) = x^^n, numerically."""
    y = mpf(1)
    for _ in range(n):
        y = x ** y
    return y


def sym_tower(n):
    t = sp.Integer(1)
    for _ in range(n):
        t = X ** t
    return t


def complete_bell(n, args):
    if n == 0:
        return sp.Integer(1)
    return sum(sp.bell(n, k, args[:n - k + 1]) for k in range(1, n + 1))


LSY, USY = sp.symbols('l'), sp.symbols('u')
TSY = sp.symbols('T2:8')                       # T2[k] stands for t_{k+2}


def P_ring(n, m):
    """P_{n,m} in Z[l,u,t_1..t_{n-1}] via (A3), with t_k -> TSY[k-2] for k>=2."""
    def d(P):
        P = sp.expand(P)
        out = sp.diff(P, LSY) * USY + sp.diff(P, USY) * (-USY ** 2)
        for k in range(2, n):
            out += sp.diff(P, TSY[k - 2]) * TSY[k - 2] * P_ring(k, 1)
        return sp.expand(out)
    if n == 2:
        P1 = LSY + 1
    else:
        P1 = sp.expand(TSY[n - 3] * (LSY * P_ring(n - 1, 1) + USY))
    P = P1
    for _ in range(m - 1):
        P = sp.expand(d(P) + P1 * P)
    return P


def ring_eval(P, n, xv):
    """Evaluate a polynomial of R_n in mpmath at x = xv."""
    vals = {LSY: log(xv), USY: 1 / xv}
    for k in range(2, n):
        vals[TSY[k - 2]] = tower(k, xv)
    gens = [LSY, USY] + list(TSY[:max(0, n - 2)])
    pol = sp.Poly(sp.expand(P), *gens)
    tot = mpf(0)
    for exps, c in zip(pol.monoms(), pol.coeffs()):
        term = mpf(int(c))
        for g, e in zip(gens, exps):
            term *= vals[g] ** e
        tot += term
    return tot


def ring_subs(n):
    s = {LSY: sp.log(X), USY: 1 / X}
    for k in range(2, n):
        s[TSY[k - 2]] = sym_tower(k)
    return s


# ------------------------------------------------------------------ Part B/C helpers
def strip(q, a):
    """All third-strip data at (q,a) in regime (A), plus the extended height map g_a."""
    if q == 1:
        K = TS.regular_tetration(a)
        Phi = lambda y: log(y)
        eq = mpf(1)
        f = lambda y: a ** y
    else:
        K = TS.K_of(q, a)
        Phi = lambda y: TS.Phi(q, y)
        eq = TS.e_q(q)
        f = lambda y: TS.f(q, a, y)
    lam, L, psi1 = K.lm, K.L, K.psi(1)
    hmin = log(K.psi(eq) / psi1) / log(lam) - 1

    def g(x):                                   # Def. C.1 + Lem. C.1
        return K.T(x) if x > hmin else Phi(g(x + 1)) / Phi(a)

    def ginv(z):
        return log(K.psi(z) / psi1) / log(lam) if z > 0 else ginv(f(z)) - 1

    def psip(y):                                # psi'(y), by tracking (f^n)'
        z, n, dd = y, 0, mpf(1)
        while abs(z - K.L) > K.tol and n < 4000:
            dd *= diff(f, z); z = f(z); n += 1
        s = sum(k * K.c[k] * (z - K.L) ** (k - 1) for k in range(1, K.N + 1))
        return s * dd / lam ** n

    V = lambda y: log(lam) * K.psi(y) / psip(y)
    return dict(K=K, L=L, lam=lam, hmin=hmin, g=g, ginv=ginv, V=V, f=f, Phi=Phi, eq=eq)


def fixed_points(S, a):
    p1 = findroot(lambda x: S['g'](x) - x, (S['L'] + a) / 2)
    lo, hi = S['hmin'] - mpf('0.999'), S['hmin'] - mpf('1e-9')
    for _ in range(140):                        # phi<0 at lo, >0 at hi
        mid = (lo + hi) / 2
        if S['g'](mid) - mid < 0:
            lo = mid
        else:
            hi = mid
    return p1, (lo + hi) / 2


def fourth_strip(S, a):
    p1, p0 = fixed_points(S, a)
    K5 = TS.Koenigs(S['g'], S['ginv'], p1, N=8, tol=mpf(10) ** (-4))
    T4 = lambda y: K5.psiinv(K5.lm ** y * K5.psi(1))
    return p0, p1, K5, T4


PAIRS = [(mpf('0.5'), mpf('1.10')), (mpf('0.5'), mpf('1.15')),
         (mpf('0.75'), mpf('1.2')), (mpf(1), mpf('1.2')), (mpf(1), mpf('1.3'))]


# --------------------------------------------------------------------- test groups
def t01_tower_recursion():
    """Prop. A.1: t_n' = t_n (t_{n-1}' ln x + t_{n-1}/x) against mpmath.diff, n<=5."""
    for xs in ['0.7', '1.05', '1.3', '2.0']:
        x = mpf(xs)
        dprev = mpf(0)                                   # t_0' = 0
        for n in range(1, 6):
            pred = tower(n, x) * (dprev * log(x) + tower(n - 1, x) / x)
            num = diff(lambda z: tower(n, z), x)
            ok(abs(pred - num) < mpf(10) ** (-22) * max(1, abs(num)),
               "(A1) at n=%d, x=%s: %s vs %s" % (n, xs, pred, num))
            dprev = pred
        ok(abs(diff(lambda z: tower(2, z), x) - x ** x * (log(x) + 1)) < TOL, "t_2'")
        ok(abs(diff(lambda z: tower(3, z), x)
               - tower(3, x) * tower(2, x) * (log(x) ** 2 + log(x) + 1 / x)) < TOL, "t_3'")


def t02_xx_nth_derivative():
    """Prop. A.2 / Cor. A.2.1: Bell form for (x^x)^(n), n<=8, and A005727 for n<=11."""
    g = X * sp.log(X)
    gs = [sp.diff(g, X, j) for j in range(1, 12)]
    for j in range(2, 12):                               # (A2a)
        ok(sp.simplify(gs[j - 1] - (-1) ** j * sp.factorial(j - 2) * X ** (-(j - 1))) == 0,
           "(A2a) at j=%d" % j)
    for n in range(1, 9):                                # (A2)
        ok(sp.simplify(sp.diff(X ** X, X, n) - X ** X * complete_bell(n, gs)) == 0,
           "(A2) at n=%d" % n)
    c = {0: sp.Integer(1), 1: sp.Integer(0), 2: 1 / X, 3: -X ** -2,
         4: 3 * X ** -2 + 2 * X ** -3, 5: -(10 * X ** -3 + 6 * X ** -4)}
    for n in range(1, 6):                                # (A2b), partition form
        rhs = sum(sp.binomial(n, k) * (sp.log(X) + 1) ** k * c[n - k] for k in range(n + 1))
        ok(sp.simplify(sp.diff(X ** X, X, n) - X ** X * rhs) == 0, "(A2b) at n=%d" % n)
    lc = [1, 1, 2, 3, 8, 10, 54, -42, 944, -5112, 47160, -419760]
    got = [sp.simplify(sp.diff(X ** X, X, n).subs(X, 1)) for n in range(12)]
    ok([int(v) for v in got] == lc, "Lehmer-Comtet / A005727 values: %s" % got)


def t03_structure_theorem():
    """Thm. A.3(1)-(5): t_n^(m)=t_n P_{n,m}, deg_l=m(n-1), lead, deg_{t_k}<=m, no x^{+}."""
    for n in range(2, 5):
        sub = ring_subs(n)
        for m in range(1, 5):
            P = P_ring(n, m)
            if m <= 3:                                   # sympy.diff at m=4, n=4 is slow
                ok(sp.simplify(sp.diff(sym_tower(n), X, m) - sym_tower(n) * P.subs(sub)) == 0,
                   "t_%d^(%d) = t_%d P" % (n, m, n))
            pol = sp.Poly(P, LSY)
            ok(pol.degree() == m * (n - 1), "deg_l P_{%d,%d}=%d" % (n, m, pol.degree()))
            lead = sp.prod([TSY[k - 2] for k in range(2, n)]) ** m
            ok(sp.simplify(pol.LC() - lead) == 0, "leading coeff P_{%d,%d}" % (n, m))
            # A.3(1): the ring is Z[l,u,t_2..t_{n-1}] -- u=1/x only, no positive power of x
            ok(P.free_symbols <= ({LSY, USY} | set(TSY[:max(0, n - 2)])),
               "P_{%d,%d} generators: %s" % (n, m, P.free_symbols))
            # A.3(4): deg_{t_k} P_{n,m} <= m, per generator
            for k in range(2, n):
                dk = sp.Poly(P, TSY[k - 2]).degree()
                ok(dk <= m, "deg_{t_%d} P_{%d,%d} = %d > %d" % (k, n, m, dk, m))
    # A.3(4): the referee's suggested strengthening is FALSE -- t_2*l_x in P_{3,1} has deg_{t_2}=1=m
    tail = sp.expand(P_ring(3, 1) - TSY[0] * LSY ** 2)
    ok(any(sp.Poly(mono, TSY[0]).degree() == 1 for mono in sp.Add.make_args(tail)),
       "deg_{t_k}=m does occur off the l-leading monomial (n=3,m=1)")
    pi = LSY ** 2 + LSY + USY                            # Sec. A.4, closed forms
    ok(sp.expand(P_ring(3, 1) - TSY[0] * pi) == 0, "P_{3,1}")
    ok(sp.expand(P_ring(3, 2) - TSY[0] * (TSY[0] * pi ** 2 + (LSY + 1) * pi
                                          + 2 * LSY * USY + USY - USY ** 2)) == 0, "P_{3,2}")
    ok(sp.expand(sp.Poly(P_ring(3, 3), LSY).LC() - TSY[0] ** 3) == 0, "P_{3,3} lead")
    # A.3(5): |P/Lambda - 1| <= C/ln x for x >= e, with C the 1-norm of the non-leading part
    for n in range(2, 5):
        sub = ring_subs(n)
        for m in range(1, 4):
            P = P_ring(n, m)
            lam_ = sp.prod([TSY[k - 2] for k in range(2, n)]) ** m * LSY ** (m * (n - 1))
            C = sum(abs(c) for c in sp.Poly(sp.expand(P - lam_), LSY, USY,
                                            *TSY[:max(0, n - 2)]).coeffs())
            for xs in ['3', '10', '100']:
                xv = mpf(xs)
                num, den = ring_eval(P, n, xv), ring_eval(lam_, n, xv)
                ok(abs(num / den - 1) <= mpf(int(C)) / log(xv) * (1 + mpf(10) ** (-25)),
                   "A.3(5) bound at n=%d m=%d x=%s" % (n, m, xs))


def t04_deformed_a_recursion():
    """Prop. A.5: (A4) vs central differences of the Koenigs T_q(a,n); limit = d_a L."""
    for q, a in PAIRS:
        S = strip(q, a)
        Phip = (lambda y: 1 / y) if q == 1 else (lambda y: (1 - q) + q / y)
        eps = mpf(10) ** (-12)
        A, y = mpf(0), mpf(1)                            # A_0 = 0, y_0 = 1
        for n in range(0, 6):
            ynext = S['f'](y)
            A = (y * Phip(a) + S['Phi'](a) * A) / Phip(ynext)
            y = ynext
            num = (strip(q, a + eps)['g'](mpf(n + 1)) - strip(q, a - eps)['g'](mpf(n + 1))) / (2 * eps)
            ok(abs(A - num) < mpf(10) ** (-16) * max(1, abs(A)),
               "(A4) at q=%s a=%s n=%d: %s vs %s" % (q, a, n + 1, A, num))
            ok(A > 0, "(A4) positivity at n=%d" % (n + 1))
        ok(abs(mpf(1) - ((mpf(1) * Phip(a) + S['Phi'](a) * mpf(0)) / Phip(a))) < TOL, "A_1 = 1")
        for _ in range(400):                             # A_n -> d_a L
            ynext = S['f'](y)
            A = (y * Phip(a) + S['Phi'](a) * A) / Phip(ynext); y = ynext
        dL = S['L'] * Phip(a) / ((1 - S['lam']) * Phip(S['L']))
        ok(abs(A - dL) < mpf(10) ** (-20) * dL, "A_n -> d_a L: %s vs %s" % (A, dL))


def t05_flow_formula():
    """B.1.1: d/dh T_q(a,h) = V_a(T_q(a,h)) at 7 heights per pair (cited, checked)."""
    for q, a in PAIRS:
        S = strip(q, a)
        for hs in ['-0.5', '0', '0.25', '0.5', '1', '1.7', '3']:
            h = mpf(hs)
            lhs = diff(S['g'], h)
            rhs = S['V'](S['g'](h))
            ok(abs(lhs - rhs) < mpf(10) ** (-28) * max(1, abs(rhs)),
               "flow at q=%s a=%s h=%s: %s vs %s" % (q, a, hs, lhs, rhs))


def t06_pentation_fixed_points():
    """Thm. C.2 + Cor. C.2.1: a<p_1<L, h_min-1<p_0<h_min, 0<lam_5<1, lam_5=V_a(p_1)."""
    for q, a in PAIRS:
        S = strip(q, a)
        p1, p0 = fixed_points(S, a)
        ok(abs(S['g'](p1) - p1) < TOL and abs(S['g'](p0) - p0) < mpf(10) ** (-20),
           "fixed points at q=%s a=%s" % (q, a))
        ok(a < p1 < S['L'], "p_1 in (a,L): %s" % p1)
        ok(S['hmin'] - 1 < p0 < S['hmin'], "p_0 in (h_min-1,h_min): %s" % p0)
        if q == 1:
            ok(-2 < p0 < -1 and abs(S['hmin'] + 1) < TOL, "classical p_0 in (-2,-1)")
        l5, l5d = S['V'](p1), diff(S['g'], p1)
        ok(0 < l5 < 1, "0 < lam_5 < 1: %s" % l5)
        ok(abs(l5 - l5d) < mpf(10) ** (-25), "lam_5 = V_a(p_1): %s vs %s" % (l5, l5d))
        ok(diff(S['g'], p0) > 1, "p_0 repelling: g'(p_0)=%s" % diff(S['g'], p0))
        ok(abs(S['g'](S['hmin'])) < mpf(10) ** (-20), "g_a(h_min)=0")


def t07_fourth_strip():
    """Def. C.4 / Props. C.4, C.5: T4(0)=1, T4(1)=a, T4(y+1)=g(T4(y)), flow, T4''<0."""
    for q, a in PAIRS:
        S = strip(q, a)
        p0, p1, K5, T4 = fourth_strip(S, a)
        ok(abs(T4(mpf(0)) - 1) < mpf(10) ** (-30), "T4(a,0)=1")
        ok(abs(T4(mpf(1)) - a) < mpf(10) ** (-30), "T4(a,1)=a at q=%s a=%s" % (q, a))
        ok(abs(T4(mpf(2)) - S['g'](a)) < mpf(10) ** (-30), "T4(a,2)=g_a(a)=T_q(a,a)")
        prev = None
        for ys in ['0.5', '1', '1.5', '2', '3']:
            y = mpf(ys)
            t = T4(y)
            ok(abs(T4(y + 1) - S['g'](t)) < mpf(10) ** (-30),
               "recurrence at q=%s a=%s y=%s" % (q, a, ys))
            d1 = diff(T4, y)
            pred = log(K5.lm) * K5.psi(t) / diff(K5.psi, t)
            ok(abs(d1 - pred) < mpf(10) ** (-28), "Prop. C.5 at y=%s: %s vs %s" % (ys, d1, pred))
            ok(d1 > 0 and p0 < t < p1, "T4 increasing with range in (p_0,p_1) at y=%s" % ys)
            ok(diff(T4, y, 2) < 0, "[NUMERICAL] T4''<0 at q=%s a=%s y=%s" % (q, a, ys))
            if prev is not None:
                ok(t > prev, "T4 strictly increasing in y")
            prev = t


def t08_round1_fixes():
    """Round 1: C-1 (h_min<=-1, = iff q=1) and C-2 (f_{q,a}: R->X bijective, recursion on D_a)."""
    for q, a in PAIRS:
        S = strip(q, a)
        # C-1: h_min = h_e - 1 <= -1, with equality exactly at q = 1
        ok(S['hmin'] <= -1 + TOL, "h_min <= -1 at q=%s a=%s: %s" % (q, a, S['hmin']))
        if q == 1:
            ok(abs(S['hmin'] + 1) < TOL, "h_min = -1 at q=1")
            ok(abs(S['eq'] - 1) < TOL, "e_1 = 1")
        else:
            ok(S['hmin'] < -1 - mpf('0.5'), "h_min < -1 strictly at q<1: %s" % S['hmin'])
            ok(S['eq'] < 1, "e_q < 1 strictly at q<1")
        # C-2: f_{q,a} maps ALL of R into X, and Phi_q/Phi_q(a) inverts it on all of X
        for ys in ['-3.5', '-1', '-0.2', '0', '0.5', '2.5']:
            y = mpf(ys)
            z = S['f'](y)
            ok(z > 0, "f_{q,a}(%s) in X: %s" % (ys, z))
            ok(abs(S['Phi'](z) / S['Phi'](a) - y) < mpf(10) ** (-25),
               "Phi_q/Phi_q(a) inverts f_{q,a} at y=%s (q=%s)" % (ys, q))
        # C-2 bonus: g_a(x+1) = f_{q,a}(g_a(x)) on ALL of D_a, including where g_a <= 0
        for off in ['0.9', '0.5', '0.1', '0.01']:
            x = S['hmin'] - mpf(off)
            ok(S['g'](x) <= 0, "g_a <= 0 below h_min at x=%s" % mp.nstr(x, 8))
            ok(abs(S['g'](x + 1) - S['f'](S['g'](x))) < mpf(10) ** (-25),
               "recursion holds below h_min at q=%s a=%s x=%s" % (q, a, mp.nstr(x, 8)))
        # the C.6 lambda_5 digit corrected in round 1
        if q == mpf('0.75') and a == mpf('1.2'):
            p1, _ = fixed_points(S, a)
            ok(abs(S['V'](p1) - mpf('0.120021676722192577')) < mpf(10) ** (-18),
               "lam_5 at (0.75,1.20) = 0.12002167672...: %s" % S['V'](p1))


TESTS = [t01_tower_recursion, t02_xx_nth_derivative, t03_structure_theorem,
         t04_deformed_a_recursion, t05_flow_formula, t06_pentation_fixed_points,
         t07_fourth_strip, t08_round1_fixes]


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
