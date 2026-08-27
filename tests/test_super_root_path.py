#!/usr/bin/env python
"""Numerical support for theorems/super_root_path.md (card 271aca42).

The super-root path: sroot_h^{(q)}(y) = the base a in the attracting window (e_q, a_+(q))
with T_q(a,h) = y, for real height h in (0, oo].  Endpoints: h=1 identity, h=2 the
second-strip self-root rho_{2+q} (self_root.md Thm 2.3), h=oo the fixed point inverted as
M_q(y,1/y).  Log coordinates: sroot_h = exp o W_{h-1} o ln with N_n(t)=t e^{N_{n-1}(t)},
deformed to N_n^{(q)}(g) = g * Phi_q^{-1}(N_{n-1}^{(q)}(g)).

Groups: 1 framework | 2 base-monotonicity scans | 3 generator ordering D>0 on the forward
orbit (both halves of the window) | 3b Rem 2.6a: D changes sign BELOW the orbit | 4 sroot
recovery | 5 h->oo limit | 6 h=2 vs the self-root equation | 7 classical checks |
8 deformed nesting | 9 h<0 failure | 10 the table.

Revised after referee round 1 (theorems/super_root_path_REFEREE.md): group 3 extended to the
e_q < a < 1 half (F5) and group 3b added for the negative result of Rem 2.6a (B1).

Reuses the Koenigs harness of tests/test_third_strip.py.  q=1 (classical tetration) is
handled by the same code with Phi_1 = ln, M_1(a,b) = a^b.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, lambertw, log, exp, findroot, diff, e as E
from test_third_strip import Koenigs, f, finv, Phi, PhiInv, e_q, a_plus, Lfix, al

mp.dps = 25
TOL = mpf(10) ** (-15)
QS = [mpf('0.5'), mpf('0.9'), mpf(1)]


def eq_(q):     return mpf(1) if q == 1 else e_q(q)
def ap_(q):     return exp(1 / E) if q == 1 else a_plus(q)
def Ph(q, x):   return log(x) if q == 1 else Phi(q, x)
def Phinv(q, s):return exp(s) if q == 1 else PhiInv(q, s)
def fq(q, a, y):    return a ** y if q == 1 else f(q, a, y)
def fiq(q, a, z):   return log(z) / log(a) if q == 1 else finv(q, a, z)
def Lq(q, a):   return mp.re(exp(-lambertw(-log(a)))) if q == 1 else Lfix(q, a)
def Mq(q, a, b):return a ** b if q == 1 else Phinv(q, b * Ph(q, a))

_KC = {}
def K(q, a):
    """Koenigs object for f_{q,a}, cached (construction is the expensive step)."""
    key = (str(q), mp.nstr(a, 22))
    if key not in _KC: _KC[key] = Koenigs(lambda y: fq(q, a, y),
                                          lambda z: fiq(q, a, z), Lq(q, a), N=20)
    return _KC[key]
def T(q, a, h):  return Lq(q, a) if h == 'inf' else K(q, a).T(mpf(h))
def V(q, a, y):  k = K(q, a); return log(k.lm) * k.psi(y) / diff(k.psi, y)

def window(q, lopad=mpf('1.02'), hipad=mpf('0.98')):
    lo = eq_(q) * lopad if q < 1 else eq_(q) + (ap_(q) - eq_(q)) * (lopad - 1)
    return lo, ap_(q) * hipad

def sroot(q, h, y):
    """invert a -> T_q(a,h) = y on the admissible window (bracket, then Anderson)."""
    lo, hi = window(q, mpf('1.0000001'), mpf('0.9999999'))
    g = lambda a: T(q, a, h) - y
    glo, ghi = g(lo), g(hi)
    if glo * ghi > 0: return None
    for _ in range(34):                      # coarse bisection to a tight bracket
        mid = (lo + hi) / 2; gm = g(mid)
        if gm == 0: return mid
        if glo * gm < 0: hi, ghi = mid, gm
        else:            lo, glo = mid, gm
    x0, f0, x1, f1 = lo, glo, hi, ghi        # then secant polish (superlinear)
    for _ in range(6):
        if f1 == f0: break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        if not (lo <= x2 <= hi): break
        f2 = g(x2)
        x0, f0, x1, f1 = x1, f1, x2, f2
        if abs(f2) < mpf(10) ** (-2 * mp.dps + 8): break
    return x1

def N_def(q, n, gam):
    """N_n^{(q)}(gam): gam*Phi_q^{-1}( N_{n-1} ), N_0 = gam."""
    u = gam
    for _ in range(n): u = gam * Phinv(q, u)
    return u

def S_q(q, a):   return a * Ph(q, a)          # self_root.md Def 2.1
def ok(c, m):
    if not c: raise AssertionError(m)


# --------------------------------------------------------------------- test groups
def t1_framework():
    """T(0)=1, T(1)=a, T(2)=M_q(a,a); the window; L>e_q; classical tetration at q=1."""
    for q in QS:
        lo, hi = window(q)
        ok(eq_(q) < lo < hi < ap_(q), "window")
        for a in [lo, (lo + hi) / 2, hi]:
            ok(abs(T(q, a, 0) - 1) < TOL, "T(0)=1")
            ok(abs(T(q, a, 1) - a) < TOL * max(1, a), "T(1)=a")
            ok(abs(T(q, a, 2) - Mq(q, a, a)) < TOL * max(1, a), "T(2)=M_q(a,a)")
            ok(Lq(q, a) > eq_(q), "L > e_q")
    a = mpf('1.3')                                    # classical: ^2 a, ^3 a
    ok(abs(T(mpf(1), a, 2) - a ** a) < TOL, "^2a")
    ok(abs(T(mpf(1), a, 3) - a ** (a ** a)) < TOL, "^3a")
    print("  1  framework: T(0)=1, T(1)=a, T(2)=M_q(a,a), L>e_q, ^2a, ^3a  OK")


def t2_base_monotonicity():
    """(A) a -> T_q(a,h) strictly increasing, 3 q x 6 h x 41-point grids."""
    worst = None
    for q in QS:
        lo, hi = window(q)
        for h in ['0.25', '0.5', '1.5', '2.5', '3', '7']:
            h = mpf(h); vals = [T(q, lo + (hi - lo) * mpf(i) / 40, h) for i in range(41)]
            d = min(vals[i + 1] - vals[i] for i in range(40))
            ok(d > 0, "base-monotonicity q=%s h=%s" % (q, h))
            if worst is None or d < worst[0]: worst = (d, q, h)
    print("  2  base-monotonicity: 3 q x 6 h x 41 pts all increasing; "
          "min increment %s at q=%s h=%s" % (mp.nstr(worst[0], 4), worst[1], mp.nstr(worst[2], 3)))


def Dgen(q, a, y, da=mpf(10) ** (-10)):
    """D(y) = d/da V_a(y), the generator's base derivative (Prop 2.6)."""
    return (V(q, a + da, y) - V(q, a - da, y)) / (2 * da)


def t3_generator_ordering():
    """(A, mechanism) D(y) > 0 on the FORWARD orbit, on both halves of the window.

    a > 1: the orbit runs up from 1 to L > 1.  e_q < a < 1: it runs down from 1 to L < 1.
    Referee round 1 (F5): the a < 1 half was previously untested.
    """
    worst_hi = worst_lo = None
    for q in QS:                                             # a > 1 half
        for a in [mpf('1.05'), mpf('1.10')]:
            if not (eq_(q) < a < ap_(q)): continue
            for y in ['1.0', '1.05', '1.15', '1.25']:
                y = mpf(y); D = Dgen(q, a, y)
                ok(D > 0, "D>0 at q=%s a=%s y=%s" % (q, a, y))
                if worst_hi is None or D < worst_hi[0]: worst_hi = (D, q, a, y)
    n_lo = 0
    for q in QS:                                             # e_q < a < 1 half
        if q == 1: continue                                  # e_1 = 1: this half is empty
        for a in [eq_(q) * mpf('1.02'), (eq_(q) + 1) / 2, mpf(1) - (1 - eq_(q)) / 4]:
            L = Lq(q, a); ok(L < 1, "a<1 gives L<1")
            for i in range(7):
                y = L + (1 - L) * mpf(i) / 6; D = Dgen(q, a, y)
                ok(D > 0, "D>0 (a<1) at q=%s a=%s y=%s" % (q, a, y)); n_lo += 1
                if worst_lo is None or D < worst_lo[0]: worst_lo = (D, q, a, y)
    print("  3  generator ordering D>0 on the forward orbit, BOTH halves: 24 pts with a>1 "
          "(min D = %s at q=%s a=%s y=%s); %d pts with e_q<a<1 (min D = %s at q=%s a=%s)"
          % (mp.nstr(worst_hi[0], 6), worst_hi[1], mp.nstr(worst_hi[2], 4), mp.nstr(worst_hi[3], 4),
             n_lo, mp.nstr(worst_lo[0], 6), worst_lo[1], mp.nstr(worst_lo[2], 6)))


def t3b_generator_sign_change():
    """(Rem 2.6a) D is NOT positive on the whole basin: it changes sign below the orbit.

    At q=1, T_1(a,-1) = 0 for every a, so R(-1) = 0 = R(0); with E > 0 the integral formula
    of Prop 2.6 then forces D o T to change sign on tau in (-1,0).  Verified directly.
    """
    rows = []
    for q, a, lo in [(mpf(1), mpf('1.05'), mpf('0.5')), (mpf(1), mpf('1.10'), mpf('0.5')),
                     (mpf(1), mpf('1.30'), mpf('0.5')), (mpf('0.9'), mpf('1.05'), mpf('0.5')),
                     (mpf('0.5'), mpf('1.05'), mpf('0.25'))]:
        hi = mpf('0.999'); flo, fhi = Dgen(q, a, lo), Dgen(q, a, hi)
        ok(flo < 0 < fhi, "D changes sign below the orbit at q=%s a=%s" % (q, a))
        for _ in range(80):
            mid = (lo + hi) / 2; fm = Dgen(q, a, mid)
            if flo * fm < 0: hi = mid
            else:            lo, flo = mid, fm
        z = (lo + hi) / 2
        ok(z < 1 and z < Lq(q, a), "the zero lies strictly below the forward orbit")
        rows.append((q, a, z))
    q, worst = mpf(1), mpf(0)          # at q=1, a -> T_1(a,-1) is the CONSTANT 0, so R(-1)=0
    for a in ['1.05', '1.15', '1.30']:
        v = abs(T(q, mpf(a), -1)); worst = max(worst, v)
        ok(v < mpf(10) ** (-20), "T_1(a,-1) = 0 (Prop 2.5), so R(-1) = 0")
    print("  3b Rem 2.6a: D changes sign below the orbit at %s; zeros y = %s; "
          "and T_1(a,-1) = 0 to %s for 3 a (=> R(-1) = 0, which forces the sign change)"
          % (", ".join("q=%s,a=%s" % (mp.nstr(r[0], 3), mp.nstr(r[1], 4)) for r in rows),
             ", ".join(mp.nstr(r[2], 10) for r in rows), mp.nstr(worst, 3)))


def t4_sroot_recovery():
    """(B) T_q(sroot_h(y), h) = y at 27 (q,h,y) points across the path."""
    n, worst = 0, mpf(0)
    for q in QS:
        lo, hi = window(q)
        for h in ['1', '1.5', '2', '3', '5', '10', 'inf']:
            hh = h if h == 'inf' else mpf(h)
            span = [T(q, lo, hh), T(q, hi, hh)]
            for th in ['0.3', '0.7']:
                y = span[0] + (span[1] - span[0]) * mpf(th)
                a = sroot(q, hh, y); ok(a is not None, "bracket")
                err = abs(T(q, a, hh) - y) / y; worst = max(worst, err); n += 1
                ok(err < mpf(10) ** (-18), "sroot recovery q=%s h=%s" % (q, h))
                ok(eq_(q) < a < ap_(q), "sroot in window")
    print("  4  sroot recovery at %d (q,h,y) points; worst relative error %s"
          % (n, mp.nstr(worst, 4)))


def t5_h_to_infinity():
    """(C) sroot_inf = M_q(y,1/y) exactly, and sroot_h -> it as h grows."""
    worst_id, worst_lim = mpf(0), mpf(0)
    for q in QS:
        lo, hi = window(q)
        for th in ['0.25', '0.5', '0.75']:
            y = Lq(q, lo) + (Lq(q, hi) - Lq(q, lo)) * mpf(th)
            a_inf = Mq(q, y, 1 / y)                       # Theorem 4.3
            worst_id = max(worst_id, abs(Lq(q, a_inf) - y) / y)
            ok(abs(Lq(q, a_inf) - y) / y < mpf(10) ** (-20), "L(M_q(y,1/y)) = y")
            ok(abs(sroot(q, 'inf', y) - a_inf) / a_inf < mpf(10) ** (-18), "sroot_inf")
            prev = None
            for h in ['5', '20', '150']:
                if y <= T(q, lo, mpf(h)) or y >= T(q, hi, mpf(h)): continue
                d = abs(sroot(q, mpf(h), y) - a_inf)
                if prev is not None: ok(d < prev, "monotone approach to a_inf")
                prev = d
            worst_lim = max(worst_lim, prev)
            ok(prev < mpf(10) ** (-8), "|sroot_150(y) - M_q(y,1/y)| < 1e-8")
    print("  5  h->inf: L(M_q(y,1/y))=y to %s; |sroot_150 - M_q(y,1/y)| <= %s (9 y's)"
          % (mp.nstr(worst_id, 3), mp.nstr(worst_lim, 3)))


def t6_h2_self_root():
    """(C) sroot_2 = rho_{2+q}: S_q(a) = Phi_q(y), and a lies right of the fold a*_q."""
    worst = mpf(0)
    for q in QS:
        lo, hi = window(q)
        for th in ['0.2', '0.5', '0.8']:
            y = T(q, lo, 2) + (T(q, hi, 2) - T(q, lo, 2)) * mpf(th)
            a = sroot(q, 2, y)
            err = abs(S_q(q, a) - Ph(q, y)) / max(1, abs(Ph(q, y))); worst = max(worst, err)
            ok(err < mpf(10) ** (-18), "S_q(sroot_2(y)) = Phi_q(y)")
            if q < 1:                                   # fold a*_q = W(2al/e)/(2al) < e_q
                astar = mp.re(lambertw(2 * al(q) / E) / (2 * al(q)))
                ok(a > astar and astar < eq_(q), "principal branch (a > a*_q)")
    print("  6  h=2 vs self_root.md (2.4): |S_q(a) - Phi_q(y)| <= %s, principal branch"
          % mp.nstr(worst, 4))


def t7_classical():
    """(D) q=1: sroot_2 = exp(W(ln y)) = ln y / W(ln y); sroot_inf = y^(1/y)."""
    q, worst = mpf(1), mpf(0)
    lo, hi = window(q)
    for th in ['0.2', '0.5', '0.8']:
        y = T(q, lo, 2) + (T(q, hi, 2) - T(q, lo, 2)) * mpf(th)
        cl = exp(mp.re(lambertw(log(y))))
        ok(abs(cl - log(y) / mp.re(lambertw(log(y)))) < TOL, "e^W(z) = z/W(z)")
        e2 = abs(sroot(q, 2, y) - cl) / cl; worst = max(worst, e2)
        ok(e2 < mpf(10) ** (-18), "sroot_2 = exp(W(ln y))")
    for th in ['0.2', '0.5', '0.8']:
        y = Lq(q, lo) + (Lq(q, hi) - Lq(q, lo)) * mpf(th)
        ei = abs(sroot(q, 'inf', y) - y ** (1 / y)) / y ** (1 / y); worst = max(worst, ei)
        ok(ei < mpf(10) ** (-18), "sroot_inf = y^(1/y)")
        ok(abs(Mq(q, y, 1 / y) - y ** (1 / y)) < TOL, "M_1(y,1/y) = y^(1/y)")
    print("  7  classical q=1: sroot_2 = exp(W(ln y)), sroot_inf = y^(1/y); worst %s"
          % mp.nstr(worst, 4))


def t8_deformed_nesting():
    """(C) Phi_q(T_q(a,n)) = N_{n-1}^{(q)}(Phi_q(a)); W_inf^{(q)}(U) = U/Phi_q^{-1}(U)."""
    worst = mpf(0)
    for q in QS:
        lo, hi = window(q)
        for a in [lo, (lo + hi) / 2, hi]:
            gam = Ph(q, a)
            for n in range(1, 6):
                err = abs(Ph(q, T(q, a, n)) - N_def(q, n - 1, gam))
                worst = max(worst, err / max(1, abs(gam)))
                ok(err < mpf(10) ** (-18) * max(1, abs(gam)), "nesting q=%s n=%d" % (q, n))
            U = Ph(q, Lq(q, a))                       # the fixed point of the nesting
            ok(abs(U / Phinv(q, U) - gam) < TOL * max(1, abs(gam)), "W_inf^{(q)}(U) = gam")
    t = log(mpf('1.3'))                                # q=1: N_1 = t e^t, N_2 = t e^{t e^t}
    ok(abs(N_def(mpf(1), 1, t) - t * exp(t)) < TOL, "N_1 = t e^t")
    ok(abs(N_def(mpf(1), 2, t) - t * exp(t * exp(t))) < TOL, "N_2 = t e^{t e^t}")
    print("  8  deformed nesting: Phi_q(T_q(a,n)) = N_{n-1}^{(q)}(Phi_q(a)), n<=5, "
          "worst %s; W_inf^{(q)}(U)=U/Phi_q^{-1}(U)" % mp.nstr(worst, 4))


def t9_negative_height():
    """(A) base-monotonicity FAILS for h<0: T_q(a,-1) = (1-q)/Phi_q(a) decreases."""
    for q in QS:
        lo, hi = window(q)
        if q == 1: continue                            # ^{-1}a = 0, constant
        prev = None
        for i in range(21):
            a = lo + (hi - lo) * mpf(i) / 20
            v = T(q, a, -1)
            ok(abs(v - (1 - q) / Ph(q, a)) < mpf(10) ** (-18), "T_q(a,-1) = (1-q)/Phi_q(a)")
            if prev is not None: ok(v < prev, "T_q(.,-1) strictly decreasing")
            prev = v
        ok(T(q, lo, 1) < T(q, hi, 1) and T(q, lo, -1) > T(q, hi, -1), "sign flip at h=0")
    print("  9  h=-1: T_q(a,-1) = (1-q)/Phi_q(a), strictly DECREASING in a (2 q, 21 pts)")


def t10_table():
    """(E) the super-root path table: sroot_h^{(q)}(y), h in {1,1.5,2,3,5,10,inf}."""
    HS = ['1', '1.5', '2', '3', '5', '10', 'inf']
    for q in QS:
        lo, hi = window(q)
        ys = [Lq(q, lo) + (Lq(q, hi) - Lq(q, lo)) * mpf(t) for t in ['0.3', '0.6']]
        print("      q = %s   window (e_q, a_+) = (%s, %s)"
              % (mp.nstr(q, 3), mp.nstr(eq_(q), 9), mp.nstr(ap_(q), 9)))
        for y in ys:
            row = []
            for h in HS:
                hh = h if h == 'inf' else mpf(h)
                a = sroot(q, hh, y)
                row.append("   ---   " if a is None else mp.nstr(a, 9))
            print("        y=%s : %s" % (mp.nstr(y, 8), "  ".join(row)))
    print("  10 table for h in {1,1.5,2,3,5,10,inf} at q in {0.5,0.9,1}; "
          "'---' = y outside the range of T_q(.,h)")


if __name__ == '__main__':
    print("test_super_root_path.py  (card 271aca42, theorems/super_root_path.md), dps=%d" % mp.dps)
    for g in [t1_framework, t2_base_monotonicity, t3_generator_ordering,
              t3b_generator_sign_change, t4_sroot_recovery, t5_h_to_infinity, t6_h2_self_root,
              t7_classical, t8_deformed_nesting, t9_negative_height, t10_table]:
        g()
    print("ALL GROUPS PASSED (11 groups)")
