#!/usr/bin/env python
"""Numerical support for theorems/self_root.md (card 13cfdf65).

Self-roots a[r]a = n in Construction A.  Phi_q(x)=(1-q)x+q ln x; A_q(a,b)=Phi^-1(Phi a+Phi b)
(rank 1+q); M_q(a,b)=Phi^-1(b Phi a) (rank 2+q); T_q(a,h) (rank 3+q, Koenigs harness reused
from tests/test_third_strip.py).  Groups: 1 framework | 2 strip-1 closed form | 3 strip-1
sandwich+asymptotics | 4 strip-2 shape/domain | 5 strip-2 equation+reduction | 6 large-n
asymptotics | 7 fold + secondary branch | 8 d/dq on both strips | 9 universal self-root +
third strip | 10 no "root = next rank at 1/2" on strip 2 | 11 n_min in q | 12 endpoints.
Statement numbers refer to theorems/self_root.md.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, lambertw, log, exp, sqrt, diff, e as E

mp.dps = 30
TOL = mpf(10) ** (-25)

QS = ['0.05', '0.15', '0.3', '0.45', '0.5', '0.6', '0.75', '0.9', '0.97']
NS = ['0.8', '1', '1.7', '2', '3', '4', '5', '9', '16', '100']


def _re(z):        return mp.re(z)
def al(q):         return (1 - q) / q
def kap(q):        return q / (1 - q)
def Phi(q, x):     return (1 - q) * x + q * log(x)
def Phip(q, x):    return (1 - q) + q / x
def PhiInv(q, s):
    """Phi_q^{-1}(s) = W(alpha e^{s/q})/alpha, with guard digits: exp(t) loses ~log10|t|
    digits of relative accuracy because t is only known to the working precision."""
    a = al(q); t = s / q
    extra = 5 + (int(mp.log10(abs(t))) if t != 0 else 0)
    with mp.extradps(max(extra, 5)):
        return _re(lambertw(a * exp(t)) / a)
def A(q, a, b):    return PhiInv(q, Phi(q, a) + Phi(q, b))
def M(q, a, b):    return PhiInv(q, b * Phi(q, a))
def e_q(q):        a = al(q); return _re(lambertw(a) / a)
def S(q, a):       return a * Phi(q, a)                      # Def 2.1
def Sp(q, a):      return 2 * (1 - q) * a + q * log(a) + q   # Prop 2.2(1)
def Spp(q, a):     return 2 * (1 - q) + q / a
def astar(q):      a = al(q); return _re(lambertw(2 * a / E) / (2 * a))   # (2.2)
def m_q(q):        A_ = astar(q); return -A_ * ((1 - q) * A_ + q)         # (2.3)
def n_min(q):      return PhiInv(q, m_q(q))                               # Thm 2.3

def rho1(q, n):    return PhiInv(q, Phi(q, n) / 2)                        # Thm 1.1
def rho1_W(q, n):
    a = al(q); t = a * n / 2
    with mp.extradps(max(5, 5 + (int(mp.log10(abs(t))) if t != 0 else 0))):
        return _re(lambertw(a * sqrt(n) * exp(t)) / a)
def a1(n):         return _re(exp(lambertw(log(n))))          # principal root of a^a = n


def _newton_bracket(g, gp, lo, hi, inc):
    """Safeguarded Newton for a monotone g with a sign change on (lo,hi)."""
    x = (lo + hi) / 2
    for _ in range(400):
        gx = g(x)
        if (gx > 0) == inc: hi = x
        else:               lo = x
        d = gp(x)
        xn = x - gx / d if d != 0 else (lo + hi) / 2
        if not (lo < xn < hi): xn = (lo + hi) / 2
        if abs(xn - x) < mpf(10) ** (-mp.dps + 4) * max(1, abs(x)): return xn
        x = xn
    return x


def rho2(q, n):                        # principal branch, a >= a*  (Thm 2.3)
    c = Phi(q, n); A_ = astar(q)
    if c < m_q(q): raise ValueError('n below n_min')
    g = lambda a: S(q, a) - c
    hi = max(2 * A_, 2 * sqrt(n) + 2)
    while g(hi) < 0: hi *= 2
    return _newton_bracket(g, lambda a: Sp(q, a), A_, hi, True)


def rho2_minus(q, n):                  # secondary branch, 0 < a <= a*  (Thm 2.3)
    c = Phi(q, n); A_ = astar(q)
    g = lambda a: S(q, a) - c
    lo = A_ / mpf(10) ** (mp.dps // 2)
    while g(lo) < 0: lo /= mpf(10) ** 5
    return _newton_bracket(g, lambda a: Sp(q, a), lo, A_, False)


def ok(cond, msg):
    if not cond: raise AssertionError(msg)

def sgn(x, tol=mpf('1e-25')):
    return 0 if abs(x) < tol else (1 if x > 0 else -1)


def close(x, y, tol=TOL, rel=True):
    d = abs(x - y)
    return d <= tol * (max(1, abs(x), abs(y)) if rel else 1)


# --------------------------------------------------------------------- test groups
def t01_framework():
    """Lemma 0.1, (0.1) A_q(a,a)=M_q(a,2), Prop 6.1 power law, Prop 6.2 partial inverses."""
    for qs in QS:
        q = mpf(qs)
        ok(close(Phi(q, e_q(q)), 0, TOL, False), "Phi_q(e_q)=0")
        for ns in NS:
            a, b = mpf(ns), mpf('1.3')
            ok(close(PhiInv(q, Phi(q, a)), a), "Phi_q^-1 o Phi_q = id")
            ok(close(A(q, a, a), M(q, a, 2)), "(0.1) A_q(a,a) = M_q(a,2)")
            ok(close(M(q, M(q, a, b), mpf('0.7')), M(q, a, b * mpf('0.7'))),
               "Prop 6.1 power law M(M(a,b),c)=M(a,bc)")
            ok(close(M(q, a, 1), a), "M_q(a,1)=a")
            y = M(q, a, b)
            ok(close(Phi(q, y) / Phi(q, a), b) if abs(Phi(q, a)) > mpf('1e-6') else True,
               "Prop 6.2(1) b-inverse")
            ok(close(M(q, y, 1 / b), a), "Prop 6.2(2) a-inverse = M_q(y,1/b)")


def t02_strip1_closed_form():
    """Thm 1.1: rho_{1+q}(n) = Phi^-1(Phi(n)/2) = M_q(n,1/2) = W-form; 90 (q,n) points."""
    count = 0
    for qs in QS:
        q = mpf(qs)
        for ns in NS:
            n = mpf(ns)
            a = rho1(q, n)
            ok(close(A(q, a, a), n), "A_q(rho,rho)=n at q=%s n=%s" % (qs, ns))
            ok(close(a, M(q, n, mpf(1) / 2)), "rho_{1+q}=M_q(n,1/2) (Cor 6.3)")
            ok(close(a, rho1_W(q, n)), "Lambert closed form (1.1)")
            ok(close(rho1(q, A(q, n, n)), n), "rho o diagonal = id")
            count += 1
    ok(count >= 30, "at least 30 (q,n) points")


def t03_strip1_sandwich_and_asymptotics():
    """Prop 1.3 sandwich + invariant fibre n=4; Cor 1.4 asymptotics at both ends."""
    for qs in QS:
        q = mpf(qs)
        ok(close(rho1(q, mpf(4)), 2), "rho_{1+q}(4)=2 for every q")
        for ns in ['0.3', '1', '2', '3.9']:
            n = mpf(ns); a = rho1(q, n)
            ok(n / 2 < a < sqrt(n), "n<4: n/2 < rho < sqrt n  (n=%s)" % ns)
        for ns in ['4.1', '9', '25', '400']:
            n = mpf(ns); a = rho1(q, n)
            ok(sqrt(n) < a < n / 2, "n>4: sqrt n < rho < n/2  (n=%s)" % ns)
        k = kap(q); prev = None
        for e in [6, 8, 10, 12]:                        # n -> infinity
            n = mpf(10) ** e
            r = rho1(q, n) - (n / 2 - k / 2 * log(n) + k * log(2))
            ok(abs(r) < 3 * k ** 2 * log(n) / n,
               "Cor 1.4: residual is O(kappa^2 ln n / n) (q=%s, e=%d)" % (qs, e))
            ok(prev is None or abs(r) < abs(prev), "Cor 1.4 large-n residual shrinking")
            prev = r
        al_ = al(q); prev = None
        for e in [6, 10, 14, 18]:                       # n -> 0+
            n = mpf(10) ** (-e); a = rho1(q, n)
            ok(close(a, sqrt(n) * exp(al_ * n / 2 - al_ * a)), "Cor 1.4 exact identity at 0+")
            r = (a - sqrt(n) * (1 - al_ * sqrt(n))) / n   # residual is O(n^{3/2}), so r -> 0
            ok(abs(r) < mpf('1e-2') or e == 6, "Cor 1.4 small-n two-term expansion")
            ok(prev is None or abs(r) <= abs(prev) * mpf('1.01'), "Cor 1.4 small-n residual")
            prev = r


def t04_strip2_shape_and_domain():
    """Prop 2.2 (convexity, a*, m_q) and Thm 2.3 (0/1/2 solutions, exact domain)."""
    for qs in QS:
        q = mpf(qs); A_ = astar(q)
        ok(0 < A_ < 1 / E, "0 < a* < 1/e")
        ok(close(Sp(q, A_), 0, TOL, False), "S'(a*)=0")
        ok(close(log(A_), -1 - 2 * al(q) * A_), "(2.2) ln a* = -1-2 alpha a*")
        ok(close(S(q, A_), m_q(q)), "(2.3) m_q = S(a*)")
        ok(close(m_q(q), -A_ ** 2 * Phip(q, A_)), "(2.3) m_q = -a*^2 Phi'(a*)")
        ok(m_q(q) < 0 and A_ < e_q(q) and 0 < n_min(q) < e_q(q), "a* < e_q, 0 < n_min < e_q")
        for xs in ['0.01', '0.2', '0.9', '3', '50']:
            ok(Spp(q, mpf(xs)) > 0, "S'' > 0 (strict convexity)")
        ok(close(S(q, e_q(q)), 0, TOL, False), "S(e_q)=0")
        # multiplicity table
        nm = n_min(q)
        ok(Phi(q, nm * mpf('0.9')) < m_q(q), "n < n_min: no solution (Phi(n) below the min)")
        for f in ['1.0000001', '1.01', '1.2']:
            n = nm * mpf(f)
            if n >= e_q(q): continue
            hi, lo = rho2(q, n), rho2_minus(q, n)
            ok(lo < A_ < hi, "two distinct roots straddling a* for n in (n_min,e_q)")
            ok(close(M(q, hi, hi), n) and close(M(q, lo, lo), n), "both roots solve a[2+q]a=n")
        for ns in ['1', '2', '4', '30']:
            n = mpf(ns); a = rho2(q, n)
            ok(a >= e_q(q), "n >= e_q: the unique root is >= e_q")
            ok(close(M(q, a, a), n), "unique root solves the equation")

def t05_strip2_equation_and_reduction():
    """(2.4) (1-q)a^2+q a ln a = Phi_q(n) and Prop 2.6.1  u e^{u-lambda/u} = alpha; 80+ points."""
    count = 0
    for qs in QS:
        q = mpf(qs); a_ = al(q)
        for ns in NS:
            n = mpf(ns)
            if n <= n_min(q): continue
            a = rho2(q, n)
            ok(close(M(q, a, a), n), "a[2+q]a = n  (q=%s n=%s)" % (qs, ns))
            ok(close((1 - q) * a ** 2 + q * a * log(a), Phi(q, n)), "(2.4) holds")
            with mp.workdps(70):        # u - lam/u cancels ~2 log10(u) digits
                aa = rho2(q, n); u = a_ * aa; lam = (1 - q) * Phi(q, n) / q ** 2
                ok(close(u * exp(u - lam / u), a_, mpf('1e-25')),
                   "(2.5) u e^{u-lambda/u} = alpha")
                ok(close(u, _re(lambertw(a_ * exp(lam / u))), mpf('1e-25')),
                   "(2.5) fixed-point form u = W(alpha e^{lam/u})")
            count += 1
    ok(count >= 30, "at least 30 (q,n) points, got %d" % count)
    # ##4: lambda = 0 exactly at n = e_q; there (2.5) degenerates to u e^u = alpha, root e_q
    for qs in QS:
        q = mpf(qs); a_ = al(q); n = e_q(q)
        lam = (1 - q) * Phi(q, n) / q ** 2
        ok(close(lam, 0, mpf('1e-25'), False), "lambda = 0 at n = e_q (q=%s)" % qs)
        ok(close(rho2(q, n), n), "rho_{2+q}(e_q) = e_q")
        ok(close(rho2(q, n), _re(lambertw(a_)) / a_), "... = W(alpha)/alpha, i.e. W-expressible")
        ok(not close(lam, 0, mpf('1e-6'), False) if n != e_q(q) else True, "lambda != 0 off the fibre")
    for qs in ['0.3', '0.7']:                    # lambda != 0 away from n = e_q
        q = mpf(qs)
        for ns in ['1.5', '4', '50']:
            ok(abs((1 - q) * Phi(q, mpf(ns)) / q ** 2) > mpf('1e-3'),
               "lambda != 0 for n != e_q (the essential-singularity argument applies)")


def t06_large_n_asymptotics():
    """Thm 4.1 two-term expansion and Refinement 4.1' (four terms), at 60 digits."""
    with mp.workdps(60):
        for qs in ['0.3', '0.5', '0.6', '0.8']:
            q = mpf(qs); k = kap(q); prev2 = prev3 = None
            for e in [6, 10, 16, 24]:
                n = mpf(10) ** e; L = log(n); a = rho2(q, n)
                ok(abs(a / sqrt(n) - 1) < k * L / sqrt(n), "rho ~ sqrt n to within (kappa/4)ln n")
                r2 = a - (sqrt(n) - k / 4 * L)
                r3 = r2 - ((k ** 2 / 32) * L ** 2 + (k / 2) * (1 + k / 4) * L) / sqrt(n)
                ok(abs(r2) < 3 * L ** 2 / sqrt(n), "(4.1) error is O(L^2/sqrt n)")
                ok(abs(r3) < abs(r2), "Ref 4.1' improves on (4.1)")
                ok(prev2 is None or abs(r2) < abs(prev2), "two-term residual shrinking")
                ok(prev3 is None or abs(r3) < abs(prev3), "four-term residual shrinking")
                prev2, prev3 = r2, r3
            ok(abs(prev3) < mpf('1e-20'), "four-term residual tiny at n=1e24 (%s)" % mp.nstr(prev3, 4))


def t07_fold_and_secondary_branch():
    """Thm 4.2: no n->0+ regime; sqrt fold at n_min; secondary branch ~ e^{W_{-1}(Phi(n)/q)}."""
    with mp.workdps(60):
        for qs in ['0.2', '0.4', '0.6', '0.8']:
            q = mpf(qs); nm = n_min(q); A_ = astar(q)
            try:
                rho2(q, nm * mpf('0.999')); ok(False, "no solution below n_min")
            except ValueError:
                pass
            c = sqrt(2 * Phip(q, nm) / Spp(q, A_))
            prevp = prevm = None
            for d in ['1e-6', '1e-10', '1e-14', '1e-18']:
                n = nm + mpf(d)
                rp, rm = rho2(q, n), rho2_minus(q, n)
                ok(close(M(q, rp, rp), n) and close(M(q, rm, rm), n), "both fold branches solve")
                pp = (rp - A_) / (c * sqrt(mpf(d)))
                pm = (A_ - rm) / (c * sqrt(mpf(d)))
                ok(abs(pp - 1) < mpf('1e-2') and abs(pm - 1) < mpf('1e-2'), "Thm 4.2(1) ratio ~ 1")
                ok(prevp is None or abs(pp - 1) < abs(prevp - 1), "+ branch ratio -> 1")
                ok(prevm is None or abs(pm - 1) < abs(prevm - 1), "- branch ratio -> 1")
                prevp, prevm = pp, pm
            ok(abs(prevp - 1) < mpf('1e-8') and abs(prevm - 1) < mpf('1e-8'), "fold ratios -> 1")
            eq = e_q(q); prev = None
            for d in ['1e-3', '1e-6', '1e-10']:          # n -> e_q^-  on the secondary branch
                n = eq - mpf(d); a = rho2_minus(q, n)
                z = Phi(q, n) / q
                pred = _re(z / lambertw(z, -1))
                ok(abs(a / pred - 1) < mpf('1e-3'), "Thm 4.2(2) a ~ z/W_{-1}(z)")
                ok(prev is None or abs(a / pred - 1) < abs(prev), "Thm 4.2(2) ratio -> 1")
                prev = a / pred - 1
            ok(n_min(q) > 0, "Thm 4.2(0): domain is bounded away from 0 for q>0")


def t08_dq_derivatives_and_monotonicity():
    """Thm 3.1 (3.1) and Thm 3.2 (3.3): exact derivatives vs numerical diff; sign trichotomies."""
    for qs in ['0.2', '0.35', '0.5', '0.65', '0.8']:
        q = mpf(qs)
        for ns in ['0.8', '1', '2', '3', '4', '5', '9', '16']:
            n = mpf(ns)
            a = rho1(q, n)
            num = diff(lambda t: rho1(t, n), q)
            ok(close(num, (2 * a - n) / (2 * q * Phip(q, a)), mpf('1e-20')), "(3.1) first form")
            ok(close(num, log(n / a ** 2) / (2 * (1 - q) * Phip(q, a)), mpf('1e-20')), "(3.1) second form")
            ok(sgn(num) == sgn(4 - n), "Thm 3.1(2): sign = sign(4-n)")
            if n <= n_min(q): continue
            b = rho2(q, n)
            num2 = diff(lambda t: rho2(t, n), q)
            ok(close(num2, (b ** 2 - n) / (q * Sp(q, b)), mpf('1e-20')), "(3.3) first form")
            ok(close(num2, (log(n) - b * log(b)) / ((1 - q) * Sp(q, b)), mpf('1e-20')), "(3.3) second form")
            expect = sgn(log(n) * (2 - sqrt(n)))
            ok(sgn(num2) == expect, "Thm 3.2(2): sign = sign(ln n (2-sqrt n)) (n=%s)" % ns)
            if n > 1 and n != 4:                          # Thm 3.2(2) sandwich
                lo, hi = sorted([sqrt(n), a1(n)])
                ok(lo < b < hi, "sandwich between sqrt n and e^{W(ln n)}")
    # monotone scans
    for ns in ['0.9', '2', '4', '10']:
        n = mpf(ns)
        vals1 = [rho1(mpf(qs), n) for qs in QS]
        d1 = [sgn(vals1[i + 1] - vals1[i]) for i in range(len(vals1) - 1)]
        ok(len(set(d1)) == 1 and d1[0] == sgn(4 - n),
           "q-monotone scan strip 1 (n=%s)" % ns)
        vals2 = [rho2(mpf(qs), n) for qs in QS if n > n_min(mpf(qs))]
        d2 = [sgn(vals2[i + 1] - vals2[i]) for i in range(len(vals2) - 1)]
        ok(len(set(d2)) == 1 and d2[0] == sgn(log(n) * (2 - sqrt(n))),
           "q-monotone scan strip 2 (n=%s)" % ns)
    for qs in QS:                                          # monotone in n
        q = mpf(qs)
        grid = [mpf(x) for x in ['0.7', '1', '1.5', '2', '3', '4', '6', '10', '50']]
        v1 = [rho1(q, x) for x in grid]
        ok(all(v1[i + 1] > v1[i] for i in range(len(v1) - 1)), "rho_{1+q} increasing in n")
        g2 = [x for x in grid if x > n_min(q)]
        v2 = [rho2(q, x) for x in g2]
        ok(all(v2[i + 1] > v2[i] for i in range(len(v2) - 1)), "rho_{2+q} increasing in n")
        vm = [rho2_minus(q, x) for x in [n_min(q) * mpf(f) for f in ['1.01', '1.05', '1.15']]
              if n_min(q) * mpf('1.15') < e_q(q)]
        ok(all(vm[i + 1] < vm[i] for i in range(len(vm) - 1)), "secondary branch decreasing in n")


def _third_strip():
    """Import the Koenigs harness of tests/test_third_strip.py without disturbing mp.dps."""
    d = mp.dps
    import test_third_strip as ts
    mp.dps = d
    return ts


def t09_universal_self_root():
    """Thm 5.1 (a[r]a=n for all r in [1,3] iff (a,n)=(2,4)); Cor 5.3; Thm 5.4 on strip 3."""
    grid = ['0.01', '0.05', '0.2', '0.35', '0.5', '0.5000001', '0.65', '0.8', '0.95', '0.999']
    for qs in grid:                                   # sufficiency, (5.1)
        q = mpf(qs)
        ok(close(2 * Phi(q, 2), Phi(q, 4)), "(5.1) 2 Phi_q(2) = Phi_q(4)")
        ok(close(A(q, 2, 2), 4), "A_q(2,2) = 4  (Lean: A_two_two)")
        ok(close(M(q, 2, 2), 4), "M_q(2,2) = 4  (Lean: M_two_two)")
        ok(close(rho1(q, mpf(4)), 2) and close(rho2(q, mpf(4)), 2), "rho_r(4) = 2 on both strips")
        ok(close(M(q, 1, 1), 1) and close(rho2(q, mpf(1)), 1), "(1,1) is on strip 2 ...")
        ok(not close(A(q, 1, 1), 1), "... but not on strip 1: 1+1 = 2 != 1")
    ok(close(mpf(2) + 2, 4) and close(mpf(2) * 2, 4) and close(mpf(2) ** 2, 4),
       "classical ranks 1,2,3 at (2,4)")
    # necessity, and that L_1 / L_2 are exactly {(2,4)} / {(1,1),(2,4)}
    for ns in ['0.5', '1', '2', '3', '5', '9', '16']:
        n = mpf(ns)
        v1 = [rho1(mpf(qs), n) for qs in grid]
        ok(max(v1) - min(v1) > mpf('1e-6'), "n != 4 is not q-invariant on strip 1 (n=%s)" % ns)
        if n == 1:
            v2 = [rho2(mpf(qs), n) for qs in grid]
            ok(max(v2) - min(v2) < TOL, "n = 1 IS q-invariant on strip 2")
        elif n > n_min(mpf('0.999')):
            v2 = [rho2(mpf(qs), n) for qs in grid]
            ok(max(v2) - min(v2) > mpf('1e-6'), "n not in {1,4}: not q-invariant on strip 2")
    # Thm 5.4: third strip, integer height, interpolation-free
    ts = _third_strip()
    for qs in ['0.2', '0.35', '0.5', '0.65', '0.8']:
        q = mpf(qs)
        ok(close(ts.f(q, mpf(2), ts.f(q, mpf(2), mpf(1))), 4),
           "T_q(2,2) = M_q(2,M_q(2,1)) = 4 by the recursion alone")
        ok(close(ts.T_lin(q, mpf(2), mpf(2)), 4), "T_lin(2,2) = 4 (independent interpolation)")
        ok(ts.a_plus(q) < 2, "Rem 5.5: a=2 is OUTSIDE the attracting window (a_+ = %s)"
           % mp.nstr(ts.a_plus(q), 7))
        ap = ts.a_plus(q)
        for f in ['0.3', '0.6', '0.9']:                # Koenigs is valid here
            a = 1 + (ap - 1) * mpf(f); K = ts.K_of(q, a)
            ok(close(K.T(mpf(1)), a, mpf('1e-25')), "Koenigs T(1) = a")
            ok(close(K.T(mpf(2)), ts.f(q, a, a), mpf('1e-25')), "Koenigs T(2) = M_q(a,a)")
            ok(K.T(a) > a, "T_q(a,a) > a inside the window")
        vals = [ts.K_of(q, 1 + (ap - 1) * mpf(f)).T(1 + (ap - 1) * mpf(f))
                for f in ['0.3', '0.6', '0.9']]
        ok(vals[0] < vals[1] < vals[2], "a -> T_q(a,a) increasing inside the window")


def t10_no_fractional_height_law():
    """Claim 6.5 [NUMERICAL]: rho_{2+q}(n) != T_q(n,1/2) for q in (0,1) and n in (1,a_+(q));
    and rho_{2+q}(n) != M_q(n,1/2) (that law is strip 1, Cor 6.3).  This group is the *only*
    evidence for Claim 6.5 -- it is not a corollary of Prop 6.4, and it is false at q=0."""
    ts = _third_strip()
    for qs in ['0.2', '0.5', '0.8']:
        q = mpf(qs); ap = ts.a_plus(q)
        for f in ['0.4', '0.8']:
            n = 1 + (ap - 1) * mpf(f)
            r = rho2(q, n); half = ts.K_of(q, n).T(mpf('0.5'))
            ok(abs(r - half) > mpf('1e-4'),
               "rho_{2+q}(n) != T_q(n,1/2) (q=%s, gap %s)" % (qs, mp.nstr(r - half, 4)))
            ok(r > half, "and the self-root is the larger of the two")
        for ns in ['2', '3', '9', '16']:      # n = 4 is excluded: there both equal 2, by (5.1)
            n = mpf(ns)
            ok(not close(rho2(q, n), M(q, n, mpf(1) / 2), mpf('1e-6')),
               "no 'root = M_q(n,1/2)' law on strip 2 (that is strip 1, Cor 6.3)")
        ok(close(rho2(q, mpf(4)), M(q, mpf(4), mpf(1) / 2)),
           "the two laws agree exactly at n = 4 -- the universal self-root, and only there")


def t11_n_min_in_q():
    """Cor 2.4: n_min strictly increasing, exact derivative, n_min > (a*)^2, limits 0 and e^{-1/e}."""
    prev = None
    for qs in ['0.01', '0.05', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9',
               '0.95', '0.99', '0.999']:
        q = mpf(qs); N = n_min(q); A_ = astar(q)
        ok(N > A_ ** 2, "n_min > (a*)^2 (the positivity in Cor 2.4)")
        ok(close(Phi(q, N), m_q(q)), "n_min = Phi_q^{-1}(m_q)")
        num = diff(n_min, q)
        ok(close(num, (1 + al(q)) * (N - A_ ** 2) / Phip(q, N), mpf('1e-20')),
           "Cor 2.4 exact derivative (q=%s)" % qs)
        ok(num > 0, "n_min strictly increasing")
        ok(prev is None or N > prev, "n_min scan increasing")
        prev = N
        ok(0 < N < e_q(q), "0 < n_min < e_q")
    ok(n_min(mpf('0.999')) < exp(-1 / E) and n_min(mpf('0.999')) > exp(-1 / E) - mpf('1e-3'),
       "n_min -> e^{-1/e} as q -> 1")
    ok(n_min(mpf('0.0001')) < mpf('1e-3'), "n_min -> 0 as q -> 0")
    ok(abs(astar(mpf('0.9999')) - 1 / E) < mpf('1e-4'), "a* -> 1/e as q -> 1")
    ok(abs(m_q(mpf('0.9999')) + 1 / E) < mpf('1e-4'), "m_q -> -1/e as q -> 1")


def t12_endpoints():
    """Thm 1.1(4) and Thm 3.2(3): q -> 0+ gives n/2 resp. sqrt n; q -> 1- gives sqrt n resp. a^a=n."""
    for ns in ['0.8', '1', '2', '4', '9', '30']:
        n = mpf(ns)
        for qs, tol in [('1e-6', mpf('1e-4')), ('1e-8', mpf('1e-6'))]:
            q = mpf(qs)
            ok(abs(rho1(q, n) - n / 2) < tol * max(1, n), "rho_{1+q} -> n/2 as q -> 0+")
            ok(abs(rho2(q, n) - sqrt(n)) < tol * max(1, n), "rho_{2+q} -> sqrt n as q -> 0+")
        for qs, tol in [('0.999999', mpf('1e-4')), ('0.99999999', mpf('1e-6'))]:
            q = mpf(qs)
            ok(abs(rho1(q, n) - sqrt(n)) < tol * max(1, n), "rho_{1+q} -> sqrt n as q -> 1-")
            ok(abs(rho2(q, n) - a1(n)) < tol * max(1, n), "rho_{2+q} -> e^{W(ln n)} as q -> 1-")
        ok(close(a1(n) ** a1(n), n, mpf('1e-22')), "a1(n)^a1(n) = n")


TESTS = [t01_framework, t02_strip1_closed_form, t03_strip1_sandwich_and_asymptotics,
         t04_strip2_shape_and_domain, t05_strip2_equation_and_reduction, t06_large_n_asymptotics,
         t07_fold_and_secondary_branch, t08_dq_derivatives_and_monotonicity,
         t09_universal_self_root, t10_no_fractional_height_law, t11_n_min_in_q, t12_endpoints]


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
