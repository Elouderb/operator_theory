#!/usr/bin/env python
"""Numerical support for theorems/pentation_concavity.md (card 87e2dad6).

The fourth strip T4(y) = psi5^{-1}(lam5^y psi5(1)) is NOT concave on R: it is an S-curve,
convex near the repelling end p_0 (y -> -inf) and concave near the attracting end p_1.
Groups: 1 sqrt sanity case (closed form) | 2 psi5 concave (Thm 4.1) | 3 eta5' scan and the
sign change | 4 T4'' sign at both ends + flow formula | 5 propagation (1.3)/(1.4).
Statement numbers refer to theorems/pentation_concavity.md.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, log, exp, diff

mp.dps = 40
import test_tetration_derivatives as TD                                    # noqa: E402

FAILS = []
T0 = time.time()


def ok(cond, msg):
    if not cond:
        FAILS.append(msg)
        print("  FAIL: " + msg)


PAIRS = [(mpf('0.5'), mpf('1.10')), (mpf('0.5'), mpf('1.19')),
         (mpf('0.75'), mpf('1.2')), (mpf('0.75'), mpf('1.30')),
         (mpf(1), mpf('1.2')), (mpf(1), mpf('1.3')), (mpf(1), mpf('1.44'))]


def tracker(K5, g):
    """psi, psi', psi'' at x by the exact chain rule through the g-iterates."""
    c, N, L, lm, tol = K5.c, K5.N, K5.L, K5.lm, K5.tol
    s0 = lambda w: sum(c[k] * w ** k for k in range(1, N + 1))
    s1 = lambda w: sum(k * c[k] * w ** (k - 1) for k in range(1, N + 1))
    s2 = lambda w: sum(k * (k - 1) * c[k] * w ** (k - 2) for k in range(2, N + 1))

    def f(x):
        z, D1, D2, n = x, mpf(1), mpf(0), 0
        while abs(z - L) > tol and n < 4000:
            gp, gpp = diff(g, z), diff(g, z, 2)
            D2 = gpp * D1 ** 2 + gp * D2
            D1 = gp * D1
            z = g(z)
            n += 1
        w, d = z - L, lm ** n
        return s0(w) / d, s1(w) * D1 / d, (s2(w) * D1 ** 2 + s1(w) * D2) / d
    return f


def setup(q, a):
    S = TD.strip(q, a)
    p0, p1, K5, T4 = TD.fourth_strip(S, a)
    P = tracker(K5, S['g'])

    def eta(x):
        y0, y1, _ = P(x)
        return y0 / y1

    def etap(x):
        y0, y1, y2 = P(x)
        return 1 - y0 * y2 / y1 ** 2
    return S, p0, p1, K5, T4, P, eta, etap


# --------------------------------------------------------------------- groups
def t01_sqrt_sanity():
    """Sec. 5: g = sqrt, psi = ln, T(y) = x0^(2^-y); T'' = ln^2(2) lnT (1+lnT) T."""
    for x0s in ['0.5', '0.1', '0.9']:
        x0 = mpf(x0s)
        T = lambda y: x0 ** (2 ** (-y))
        ys = log(abs(log(x0))) / log(2)                       # y* = log2|ln x0|
        ok(abs(T(ys) - exp(-1)) < mpf(10) ** (-30), "sqrt: T(y*) = 1/e at x0=%s" % x0s)
        for yv in ['-6', '-3', '-1', '0', '2', '5']:
            y = mpf(yv)
            t = T(y)
            closed = log(2) ** 2 * log(t) * (1 + log(t)) * t
            ok(abs(diff(T, y, 2) - closed) < mpf(10) ** (-25) * max(1, abs(closed)),
               "sqrt: closed form for T'' at x0=%s y=%s" % (x0s, yv))
            if y < ys - mpf('0.05'):
                ok(closed > 0, "sqrt: T''>0 below the inflection (x0=%s, y=%s)" % (x0s, yv))
            if y > ys + mpf('0.05'):
                ok(closed < 0, "sqrt: T''<0 above the inflection (x0=%s, y=%s)" % (x0s, yv))
        # eta' = 1 + ln x changes sign exactly at 1/e; eta'(p1) = 1
        etap = lambda x: 1 + log(x)
        ok(abs(etap(mpf(1)) - 1) < mpf(10) ** (-30), "sqrt: eta'(p_1) = 1")
        ok(etap(exp(-1)) == 0 or abs(etap(exp(-1))) < mpf(10) ** (-30), "sqrt: eta'(1/e) = 0")
        ok(etap(mpf('0.001')) < 0 and etap(mpf('0.9')) > 0, "sqrt: eta' sign change")
    import sympy as sp                                        # the symbolic identity itself
    yy, xx = sp.symbols('y x0', positive=True)
    Ts = xx ** (2 ** (-yy))
    ok(sp.simplify(sp.diff(Ts, yy, 2) - sp.log(2) ** 2 * sp.log(Ts) * (1 + sp.log(Ts)) * Ts) == 0,
       "sqrt: sympy verifies T'' = ln^2(2) lnT (1+lnT) T identically")
    print("  t01 sqrt sanity case: closed form (sympy), inflection at T=1/e -- OK")


def t02_psi_concave():
    """Thm. 4.1: psi5 is concave on J5 (psi'' < 0), and psi5(x) <= x - p1."""
    for q, a in PAIRS[:3] + PAIRS[4:6]:
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        for yv in ['-3', '-1', '0', '1', '3', 'above p1']:
            x = (p1 + (S['L'] + p1) / 2) / 2 if yv == 'above p1' else T4(mpf(yv))
            y0, y1, y2 = P(x)
            ok(y1 > 0, "psi' > 0 at q=%s a=%s y=%s" % (q, a, yv))
            ok(y2 < 0, "[NUMERICAL] Thm. 4.1: psi5'' < 0 at q=%s a=%s y=%s" % (q, a, yv))
            ok(y0 <= x - p1, "tangent bound psi(x) <= x - p1 at q=%s a=%s y=%s" % (q, a, yv))
    print("  t02 Thm. 4.1: psi5 concave, psi5(x) <= x - p_1 -- OK")


def t03_eta_prime_scan():
    """Sec. 3/6: eta5' < 0 deep down (Prop. 3.3), eta5' in (0,1) up top (Prop. 3.2, Rem. C.5a)."""
    for q, a in PAIRS:
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        deep, top = etap(T4(mpf(-6))), etap(T4(mpf(3)))
        ok(deep < 0, "[NUMERICAL] Prop. 3.3: eta5'(T4(-6)) < 0 at q=%s a=%s (got %s)" % (q, a, deep))
        ok(0 < top < 1, "Prop. 3.2 / Rem. C.5a: 0 < eta5'(T4(3)) < 1 at q=%s a=%s" % (q, a))
        for yv in ['-6', '-2', '0', '1', '3']:
            ok(etap(T4(mpf(yv))) < 1,
               "Rem. C.5a: eta5' < 1 on (p_0,p_1) at q=%s a=%s y=%s" % (q, a, yv))
            ok(eta(T4(mpf(yv))) < 0, "eta5 < 0 on (p_0,p_1) at q=%s a=%s y=%s" % (q, a, yv))
        print("    q=%s a=%s: eta5'(T4(-6))=%+.8f  eta5'(T4(3))=%+.8f  ln(mu)/ln(lam5)=%+.8f"
              % (q, a, deep, top, log(diff(S['g'], p0)) / log(K5.lm)))
    print("  t03 eta5' scan: negative at the p_0 end, in (0,1) at the p_1 end -- OK")


def t04_inflection():
    """Thm. 2.1 / Cor. 3.4: T4'' > 0 low, < 0 high, with a sign change at y* in between."""
    for q, a in PAIRS:
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        l2 = log(K5.lm) ** 2
        d2 = lambda y: l2 * eta(T4(y)) * etap(T4(y))          # (1.1)
        ok(d2(mpf(-2)) > 0, "[NUMERICAL] T4'' > 0 at y=-2, q=%s a=%s" % (q, a))
        ok(d2(mpf(0)) < 0, "T4'' < 0 at y=0, q=%s a=%s" % (q, a))
        lo, hi = mpf(-2), mpf(0)
        for _ in range(28):
            m = (lo + hi) / 2
            if d2(m) > 0:
                lo = m
            else:
                hi = m
        ys = (lo + hi) / 2
        ok(d2(ys - mpf('0.3')) > 0 > d2(ys + mpf('0.3')),
           "inflection brackets at q=%s a=%s y*=%s" % (q, a, ys))
        if (q, a) in PAIRS[:1] + PAIRS[4:6]:
            # exactly one sign change on a grid of step 0.5 over [-5, 1]
            sgn = [d2(mpf(-5) + mpf(j) / 2) > 0 for j in range(13)]
            flips = sum(1 for j in range(12) if sgn[j] != sgn[j + 1])
            ok(flips == 1 and sgn[0] and not sgn[-1],
               "[NUMERICAL] one sign change of T4'' on [-5,1] at q=%s a=%s (got %d)" % (q, a, flips))
        # the flow formula (1.1) against a direct second difference of T4
        for yv in [ys - 1, mpf(2)]:
            ok(abs(diff(T4, yv, 2) - l2 * eta(T4(yv)) * etap(T4(yv))) < mpf(10) ** (-20),
               "(1.1) T4'' = ln^2(lam5) eta eta' at q=%s a=%s y=%s" % (q, a, yv))
        print("    q=%-4s a=%-5s y* = %.8f  T4(y*) = %+.8f  pos = %.4f  (bracket %.1e)"
              % (q, a, ys, T4(ys), (T4(ys) - p0) / (p1 - p0), hi - lo))
    print("  t04 inflection point located; T4 convex below it, concave above -- OK")


def t05_propagation():
    """(1.3)/(1.4): T4''(y+1) = g''(T4)T4'^2 + g'(T4)T4''; concave forward, convex backward."""
    for q, a in PAIRS:
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        g = S['g']
        for yv in (['-3', '-1', '0.5', '2'] if (q, a) in PAIRS[:1] + PAIRS[4:5] else ['-1', '0.5']):
            y = mpf(yv)
            t, d1, d2 = T4(y), diff(T4, y), diff(T4, y, 2)
            rhs = diff(g, t, 2) * d1 ** 2 + diff(g, t) * d2
            ok(abs(diff(T4, y + 1, 2) - rhs) < mpf(10) ** (-18),
               "(1.3) at q=%s a=%s y=%s" % (q, a, yv))
            ok(diff(g, t, 2) < 0 < diff(g, t), "g concave increasing at q=%s a=%s y=%s" % (q, a, yv))
            if d2 <= 0:
                ok(diff(T4, y + 1, 2) < 0, "(1.4) concavity propagates forward, y=%s" % yv)
            if d2 >= 0:
                ok(diff(T4, y - 1, 2) > 0, "(1.4) convexity propagates backward, y=%s" % yv)
    print("  t05 propagation (1.3)/(1.4) -- OK")


YGRID = ['-8', '-5', '-3.5', '-2.5', '-2', '-1.5', '-1', '-0.5', '0', '1', '2', '4']
# (q, a) -> (window y0, tolerance for the drift against the window at y0 - 6).  At mu ~ 80 the y0 = -6
# window is already asymptotic to ~1e-6 and y0 = -18 would underflow (T4 - p_0 ~ mu^y); at mu ~ 5-8 the
# y0 = -6 window is still transient-dominated, so the deeper pair of windows is used.
WINDOW = {('0.5', '1.1'): (-6, mpf(10) ** (-5)), ('0.75', '1.2'): (-12, mpf(10) ** (-6)),
          ('1.0', '1.2'): (-12, mpf(10) ** (-6)), ('1.0', '1.44'): (-12, mpf(10) ** (-6))}


def t06_second_derivative_table():
    """Sec. 6 table 2: the 84 entries of d^2/dy^2 T4 across (p_0,p_1), all seven pairs."""
    for q, a in PAIRS:
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        l2 = log(K5.lm) ** 2
        row = []
        for yv in YGRID:
            y = mpf(yv)
            d2 = l2 * eta(T4(y)) * etap(T4(y))
            row.append(d2)
            if mpf(yv) <= mpf(-2):
                ok(d2 > 0, "[NUMERICAL] T4'' > 0 at q=%s a=%s y=%s" % (q, a, yv))
            if mpf(yv) >= mpf('-0.5'):
                ok(d2 < 0, "[NUMERICAL] T4'' < 0 at q=%s a=%s y=%s" % (q, a, yv))
        print("    q=%-4s a=%-5s " % (q, a) + " ".join("%+.4f" % v for v in row))
    print("  t06 the T4'' table: >0 for y<=-2, <0 for y>=-0.5, all 7 pairs -- OK")


def t07_wobble():
    """Rem. 5.1 / Q. 7.3: eta5' is 1-periodic in y near p_0, about ln(mu)/ln(lam5), never 0."""
    for q, a in PAIRS:
        key = (str(q), str(a))
        if key not in WINDOW:
            continue
        S, p0, p1, K5, T4, P, eta, etap = setup(q, a)
        y0, tol = mpf(WINDOW[key][0]), WINDOW[key][1]
        w1 = [etap(T4(y0 + mpf(j) / 5)) for j in range(5)]
        w2 = [etap(T4(y0 - 6 + mpf(j) / 5)) for j in range(5)]
        pred = log(diff(S['g'], p0)) / log(K5.lm)
        amp = (max(w1) - min(w1)) / abs(sum(w1) / 5)
        drift = max(abs(u - v) for u, v in zip(w1, w2))
        ok(all(v < 0 for v in w1 + w2), "wobble stays negative at q=%s a=%s" % (q, a))
        ok(drift < tol, "[NUMERICAL] 1-periodicity: windows y0=%s and y0=%s agree to %s at q=%s a=%s "
           "(drift %.2e)" % (y0, y0 - 6, tol, q, a, drift))
        ok(amp > 0, "the wobble is genuinely non-zero at q=%s a=%s" % (q, a))
        ok(abs(sum(w1) / 5 - pred) < 2 * (max(w1) - min(w1)) + mpf(10) ** (-6),
           "wobble mean vs ln(mu)/ln(lam5) at q=%s a=%s" % (q, a))
        print("    q=%-4s a=%-5s y0=%s: rel.amp=%.3e  drift vs y0-6=%.1e  mean=%+.9f  ln(mu)/ln(lam5)=%+.9f"
              % (q, a, y0, amp, drift, sum(w1) / 5, pred))
    print("  t07 wobble: 1-periodic, non-zero, centred on ln(mu)/ln(lam5) -- OK")


TESTS = [t01_sqrt_sanity, t02_psi_concave, t03_eta_prime_scan, t04_inflection, t05_propagation,
         t06_second_derivative_table, t07_wobble]


def main():
    for t in TESTS:
        print("== %s: %s" % (t.__name__, (t.__doc__ or '').splitlines()[0]))
        t()
    print("\n%d checks failed" % len(FAILS) if FAILS else
          "\nALL GROUPS PASS (7 groups; groups 3,4,5,6 on all 7 pairs (q,a); mp.dps=%d; %.0f s)"
          % (mp.dps, time.time() - T0))
    return 1 if FAILS else 0


if __name__ == '__main__':
    sys.exit(main())
