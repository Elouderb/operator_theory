#!/usr/bin/env python
"""Numerical support for theorems/inverse_structure.md (card be34ac36).

Construction A: Phi_q(x)=(1-q)x+q ln x, A_q=Phi^-1(Phi a+Phi b) (rank 1+q),
M_q(a,b)=Phi^-1(b Phi a) (rank 2+q), T_q(a,h)=psi^-1(lam^h psi(1)) (rank 3+q).
S_q(a,b)=Phi^-1(Phi a - Phi b), iota_q(b)=M_q(b,-1), e_q=Phi^-1(0).

Groups: 1 group law + deformed subtraction (Thm 1.1-1.4) | 2 cancellation + scalar
action (Thm 2.1, Cor 2.2, Prop 2.3) | 3 the pattern at n=1+q (Thm 2.4) | 4 the pattern
at n=2+q: T_q(b,-1)=(1-q)/Phi_q(b) and P_q = M_q(1, a/_R b) (Thm 2.5, 2.6, 2.7) |
5 non-commutation of base maps (Thm 4.1) | 6 no exponent law (Lemma 4.4, Thm 4.5,
Cor 4.6) | 7 W as a rank-(2+q) operation (Thm 5.1, Cor 5.2) | 8 the rank inverse is
rational (Rem 5.6) | 9 the identity profile (Thm 3.2) | 10 W as a rank-(1+q) operation
(Thm 5.2, the referee's Vieta construction settling defect M2).

Revised after referee round 1 (theorems/inverse_structure_REFEREE.md, 2026-08-26).

The Koenigs harness is reused verbatim from tests/test_third_strip.py.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mpmath import mp, mpf, log, exp, sqrt, nstr, fabs, lambertw, findroot, e as E
from test_third_strip import (Phi, PhiInv, e_q, a_plus, al, K_of, Lfix, mult, f,
                              finv, _re)

mp.dps = 30
TOL = mpf(10) ** -20

# --- the operations -------------------------------------------------------
def A(q, a, b):     return PhiInv(q, Phi(q, a) + Phi(q, b))
def M(q, a, b):     return PhiInv(q, b * Phi(q, a))
def S(q, a, b):     return PhiInv(q, Phi(q, a) - Phi(q, b))
def iota(q, b):     return M(q, b, -1)
def osl(q, y, b):   return M(q, y, 1 / mpf(b))          # y (/_L) b : first slot
def osr(q, y, a):   return Phi(q, y) / Phi(q, a)        # y (/_R) a : second slot
def Tm1(q, b):      return (1 - q) / Phi(q, b)          # Thm 2.5 closed form

# 24 (q, a, b) points, spanning q in (0,1) and a, b on both sides of 1 and of e_q
GRID = [(mpf(q), mpf(a), mpf(b))
        for q in ('0.05', '0.2', '0.4', '0.6', '0.8', '0.95')
        for (a, b) in (('1.7', '1.15'), ('0.4', '2.9'), ('3.3', '0.75'), ('1.02', '1.02'))]


def rel_err(x, y):
    x, y = mpf(x), mpf(y)
    return fabs(x - y) / max(fabs(x), fabs(y), mpf(1))


def check(label, got, want, tol=TOL):
    e = rel_err(got, want)
    ok = e < tol
    print("    {:<44s} got {:>24s}  want {:>24s}  relerr {:.2e}  {}".format(
        label, nstr(got, 18), nstr(want, 18), float(e), "OK" if ok else "FAIL"))
    assert ok, (label, nstr(got, 25), nstr(want, 25), float(e))


def check_ne(label, x, y, gap=mpf(10) ** -8):
    d = rel_err(x, y)
    print("    {:<44s} {:>24s} vs {:>24s}  relerr {:.2e}  {}".format(
        label, nstr(x, 18), nstr(y, 18), float(d), "DIFFER-OK" if d > gap else "FAIL"))
    assert d > gap, (label, float(d))


# ------------------------------------------------------------------ group 1
def test_group_law():
    """Thm 1.1, 1.2, 1.4: abelian group, iota = M(.,-1), endpoint limits."""
    print("\n[1] (X, A_q) is an abelian group with neutral e_q = e^{-W(alpha)}")
    for (q, a, b) in GRID[:12]:
        check("A(a,e_q) = a           q=%s" % nstr(q, 3), A(q, a, e_q(q)), a)
        check("A(a,iota a) = e_q", A(q, a, iota(q, a)), e_q(q))
        check("A assoc", A(q, A(q, a, b), mpf('1.3')), A(q, a, A(q, b, mpf('1.3'))))
    for q in ('0.05', '0.5', '0.95'):
        q = mpf(q)
        check("e_q = e^{-W(alpha)}   q=%s" % nstr(q, 3), e_q(q), exp(-_re(lambertw(al(q)))))
    print("    endpoints of S_q (Thm 1.4):")
    a, b = mpf('3.5'), mpf('1.25')                        # a > b
    for q in ('0.5', '0.1', '0.01', '0.001'):
        print("      q=%-7s S_q(3.5,1.25) = %s   (a-b = 2.25)"
              % (q, nstr(S(mpf(q), a, b), 12)))
    assert rel_err(S(mpf('1e-6'), a, b), a - b) < mpf(10) ** -4
    print("      q=1e-6   -> a-b   OK")
    for q in ('0.5', '0.1', '0.01', '0.001'):
        print("      q=%-7s S_q(1.25,3.5) = %s   (a<b: -> 0)"
              % (q, nstr(S(mpf(q), b, a), 12)))
    assert S(mpf('1e-3'), b, a) < mpf(10) ** -20
    print("      q=1e-3   -> 0+ (truncated subtraction)   OK")
    check("S_1(a,b) = a/b", S(mpf(1) - mpf(10) ** -18, a, b), a / b, mpf(10) ** -12)


# ------------------------------------------------------------------ group 2
def test_cancellation():
    """Thm 2.1 (four laws), Cor 2.2 (scalar monoid), Prop 2.3 (both inverses)."""
    print("\n[2] cancellation laws, scalar action, the two rank-(2+q) inverses")
    s, t = mpf('1.7'), mpf('-0.6')
    for (q, a, b) in GRID:
        check("S(A(a,b),b) = a       q=%s" % nstr(q, 3), S(q, A(q, a, b), b), a)
        check("A(S(a,b),b) = a", A(q, S(q, a, b), b), a)
        check("M(M(a,b),1/b) = a", M(q, M(q, a, b), 1 / b), a)
        check("Phi(M(a,b))/Phi(a) = b", Phi(q, M(q, a, b)) / Phi(q, a), b)
        check("M(M(a,s),t) = M(a,st)", M(q, M(q, a, s), t), M(q, a, s * t))
        check("M(a,1) = a", M(q, a, 1), a)
        check("(a /_L b) solves M(x,b)=a", M(q, osl(q, a, b), b), a)
        check("(a /_R b) solves M(b,x)=a", M(q, b, osr(q, a, b)), a)
    q = mpf('0.4')
    check("m_0 = const e_q", M(q, mpf('7.3'), 0), e_q(q))
    check_ne("/_L differs from /_R", osl(q, mpf('1.7'), mpf('1.15')),
             osr(q, mpf('1.7'), mpf('1.15')))


# ------------------------------------------------------------------ group 3
def test_pattern_rank1():
    """Thm 2.4: a[-(1+q)]b = a[1+q](b[2+q](-1)) exactly, on the whole grid."""
    print("\n[3] the user's pattern at n = 1+q  (PROVED)")
    for (q, a, b) in GRID:
        check("S(a,b) = A(a, M(b,-1))  q=%s" % nstr(q, 3), S(q, a, b), A(q, a, M(q, b, -1)))
        check("iota(b) = Phi^-1(-Phi b)", iota(q, b), PhiInv(q, -Phi(q, b)))


def _regime_pts(q):
    """two bases in the attracting regime (e_q, a_+(q)) \\ {1}: one below 1, one above."""
    return [(e_q(q) + 1) / 2, (1 + a_plus(q)) / 2]


# ------------------------------------------------------------------ group 4
def test_pattern_rank2():
    """Thm 2.5, 2.6, 2.7: the pattern at n = 2+q, and its exact defect."""
    print("\n[4] the pattern at n = 2+q  (FAILS, exactly)")
    for q in ('0.2', '0.4', '0.6', '0.8'):
        q = mpf(q)
        for b in _regime_pts(q):
            K = K_of(q, b)
            check("T_q(b,-1) = (1-q)/Phi_q(b)  q=%s" % nstr(q, 3), K.T(-1), Tm1(q, b),
                  mpf(10) ** -18)
            for a in (mpf('1.7'), mpf('0.45')):
                P = M(q, a, Tm1(q, b))                    # what the pattern proposes
                check("P = M(1, a /_R b)", P, M(q, 1, osr(q, a, b)))
                check_ne("P != a /_R b (second-slot inverse)", P, osr(q, a, b))
                check_ne("P != a /_L b (first-slot inverse)", P, osl(q, a, b))
    print("    endpoint behaviour of the correction T_q(b,-1) = (1-q)/Phi_q(b):")
    b = mpf('1.4')
    for q in ('1e-6', '0.25', '0.5', '0.75', '0.999999'):
        q = mpf(q)
        print("      q=%-9s T_q(b,-1) = %-22s  1/b = %s"
              % (nstr(q, 3), nstr(Tm1(q, b), 14), nstr(1 / b, 14)))
    check("q->0: T_q(b,-1) -> 1/b", Tm1(mpf('1e-12'), b), 1 / b, mpf(10) ** -11)
    assert Tm1(mpf(1) - mpf(10) ** -12, b) < mpf(10) ** -11
    print("      q->1: T_q(b,-1) -> 0   (classical b^^(-1) = 0)   OK")
    q1 = mpf(1) - mpf(10) ** -14
    check("q->1: P -> 1 (classical a[-3]b = 1)", M(q1, mpf('1.7'), Tm1(q1, b)), 1,
          mpf(10) ** -12)
    check("T_q(b,-1) = 1/b only at b = 1", Tm1(mpf('0.4'), 1), 1)
    print("    Thm 2.7: M_q(a,beta) stays bounded as a -> e_q while a /_R b blows up:")
    q, b = mpf('0.4'), mpf('1.4')
    for d in ('1e-2', '1e-4', '1e-6'):
        a = e_q(q) + mpf(d)
        print("      a-e_q=%-6s  M(a,beta=3.0) = %-20s  b /_R a = %s"
              % (d, nstr(M(q, a, 3), 14), nstr(osr(q, b, a), 14)))
    a = e_q(q) + mpf('1e-6')
    assert fabs(M(q, a, 3) - e_q(q)) < mpf('1e-5') and fabs(osr(q, b, a)) > mpf('1e5')
    print("      bounded vs unbounded   OK")


# ------------------------------------------------------------------ group 5
def test_noncommutation():
    """Thm 4.1: f_a o f_b != f_b o f_a for every a != b; the y->0+ limits."""
    print("\n[5] base maps f_a(y) = M_q(a,y) never commute  (PROVED)")
    for q in ('0.2', '0.4', '0.7'):
        q = mpf(q)
        for (a, b) in ((mpf('1.7'), mpf('1.6')), (mpf('0.5'), mpf('2.2'))):
            for y in (mpf('1.3'), mpf('0.7')):
                lhs, rhs = f(q, a, f(q, b, y)), f(q, b, f(q, a, y))
                check_ne("f_a f_b != f_b f_a  q=%s y=%s" % (nstr(q, 3), nstr(y, 3)), lhs, rhs)
            check("lim_{y->0+} f_a f_b = M(a,e_q)", f(q, a, f(q, b, mpf(10) ** -25)),
                  M(q, a, e_q(q)), mpf(10) ** -18)
            check("lim_{y->0+} f_b f_a = M(b,e_q)", f(q, b, f(q, a, mpf(10) ** -25)),
                  M(q, b, e_q(q)), mpf(10) ** -18)
    q, a, b, y = mpf('0.4'), mpf('1.7'), mpf('1.6'), mpf('1.3')
    print("    quoted witness: q=0.4 a=1.7 b=1.6 y=1.3, defect = %s"
          % nstr(f(q, a, f(q, b, y)) - f(q, b, f(q, a, y)), 18))


# ------------------------------------------------------------------ group 6
def test_no_exponent_law():
    """Lemma 4.4 (L_a strictly increasing), Thm 4.5 (no g), Cor 4.6 (a-dependence)."""
    print("\n[6] no exponent law at rank 3+q  (PROVED)")
    q = mpf('0.4')
    print("    Lemma 4.4: a -> L_a strictly increasing on (1, a_+(q)),  a_+ = %s"
          % nstr(a_plus(q), 12))
    prev = mpf(1)
    for x in ('1.01', '1.03', '1.06', '1.09', '1.12', '1.15'):
        L = Lfix(q, mpf(x))
        print("      a=%-6s L_a = %-22s  Xi(L_a) = %-20s  Phi_q(a) = %s"
              % (x, nstr(L, 14), nstr(Phi(q, L) / L, 14), nstr(Phi(q, mpf(x)), 14)))
        assert L > prev, ("L not increasing", x)
        assert rel_err(Phi(q, L) / L, Phi(q, mpf(x))) < TOL
        prev = L
    print("      monotone, and Xi(L_a) = Phi_q(a) to 30 dps   OK")
    for a in (mpf('1.02'), mpf('1.05')):
        K = K_of(q, a)
        ab = K.T(2)                                   # a_b = T_q(a,2), b = 2 > 1
        assert a < ab < a_plus(q), (nstr(ab, 12),)
        La, Lab = Lfix(q, a), Lfix(q, ab)
        assert Lab > La
        Kb = K_of(q, ab)
        c, val = mpf(1), Kb.T(1)
        while val <= La and c < 200:                  # Thm 4.5: some c escapes (0, L_a)
            c += 1
            val = Kb.T(c)
        print("      a=%s: a_b=%s  L_a=%s  L_{a_b}=%s  first c with T(a_b,c) > L_a: %s"
              % (nstr(a, 5), nstr(ab, 10), nstr(La, 10), nstr(Lab, 10), nstr(c, 4)))
        assert val > La, "no escaping c found"
    print("      T_q(a_b, c) leaves (0, L_a) = range T_q(a,.) -> no g exists   OK")
    print("    Cor 4.6 [NUMERICAL]: the value of g(2,2) forced by the identity is"
          " a-dependent:")
    gs = []
    for a in (mpf('1.02'), mpf('1.05')):
        K = K_of(q, a)
        ab = K.T(2)
        v = K_of(q, ab).T(2)                          # (a[3+q]2)[3+q]2
        g22 = log(K.psi(v) / K.psi(1)) / log(mult(q, a))   # forced height in base a
        gs.append(g22)
        print("      a=%s:  (a[3+q]2)[3+q]2 = %-20s  forced g(2,2) = %s"
              % (nstr(a, 5), nstr(v, 14), nstr(g22, 14)))
    check_ne("g(2,2) differs between the two bases", gs[0], gs[1], mpf(10) ** -4)


# ------------------------------------------------------------------ group 7
def test_W_is_rank_2q():
    """Thm 5.1 / Cor 5.2: W(z) = alpha * M_q(a, q ln(z/alpha)/Phi_q(a))."""
    print("\n[7] W is a single rank-(2+q) operation on elementary operands  (PROVED)")
    for q in ('0.1', '0.35', '0.5', '0.75', '0.9'):
        q = mpf(q)
        for a in (mpf('1.7'), mpf('0.45'), mpf('3.3')):
            for z in (mpf('0.3'), mpf(1), mpf('12.5'), mpf('900')):
                s = q * log(z / al(q)) / Phi(q, a)
                check("W(z) = alpha M_q(a,s)  q=%s z=%s" % (nstr(q, 3), nstr(z, 4)),
                      al(q) * M(q, a, s), _re(lambertw(z)))
    print("    Cor 5.2: y e^y = x solved at rank 2+q with elementary operands:")
    x = mpf('12.5')
    for q in ('0.1', '0.5', '0.9'):
        q = mpf(q)
        y = al(q) * M(q, mpf('1.7'), q * log(x / al(q)) / Phi(q, mpf('1.7')))
        check("  y e^y = x at q=%s" % nstr(q, 3), y * exp(y), x)


# ------------------------------------------------------------------ group 8
def test_rank_inverse():
    """Rem 5.5: the rank inverse of the two strips is rational in the data."""
    print("\n[8] the rank inverse q = P/(P-Q) is elementary  (PROVED)")
    for (q, a, b) in GRID[:12]:
        y1 = A(q, a, b)
        P, Q = a + b - y1, log(a * b / y1)
        check("strip 1: recovered q  (true %s)" % nstr(q, 4), P / (P - Q), q)
        y2 = M(q, a, b)
        P, Q = b * a - y2, b * log(a) - log(y2)
        check("strip 2: recovered q  (true %s)" % nstr(q, 4), P / (P - Q), q)


# ------------------------------------------------------------------ group 9
def test_identity_profile():
    """Thm 3.2: the profile is e_q on strip 1 and constant 1 on strips 2, 3."""
    print("\n[9] the identity profile  (PROVED)")
    print("    rank 1+q:  2[-(1+q)]2 = S_q(2,2) = e_q, strictly increasing 0 -> 1")
    prev = mpf(0)
    for x in ('1e-6', '0.05', '0.2', '0.4', '0.6', '0.8', '0.95', '0.999999'):
        q = mpf(x)
        v = e_q(q)
        check("S_q(2,2) = e_q   q=%-9s" % x, S(q, 2, 2), v)
        assert v > prev, ("e_q not increasing", x)
        prev = v
    assert e_q(mpf('1e-6')) < mpf('1e-4') and e_q(mpf(1) - mpf('1e-9')) > mpf('0.9999')
    print("      e_q(1e-6) = %s -> 0 ,  e_q(1-1e-9) = %s -> 1   OK"
          % (nstr(e_q(mpf('1e-6')), 8), nstr(e_q(mpf(1) - mpf('1e-9')), 12)))
    print("    rank 2+q and 3+q:  the self-quotient is identically 1")
    for q in ('0.2', '0.5', '0.8'):
        q = mpf(q)
        for a in (mpf('1.7'), mpf('0.45')):
            check("M_q(a,1) = a  and a /_R a = 1", osr(q, a, a), 1)
            check("M_q(a,1) = a", M(q, a, 1), a)
        for b in _regime_pts(q):
            check("T_q(b,1) = b", K_of(q, b).T(1), b, mpf(10) ** -18)


def first_strip_ab(q, z):
    """Thm 5.2: elementary a(z), b(z) > 0 with alpha * A_q(a,b) = W(z)."""
    A_ = al(q)
    c = 2 * sqrt(z / A_) + 1
    P = (z / A_) * exp(-A_ * c)
    D = sqrt(c * c - 4 * P)
    a = (c + D) / 2
    return a, P / a          # b = P/a = (c-D)/2, computed stably (c-D) cancels badly


# ----------------------------------------------------------------- group 10
def test_W_first_strip():
    """Thm 5.2: W(z) = alpha * A_q(a(z), b(z)) with a, b elementary and positive."""
    print("\n[10] W is a single rank-(1+q) operation too  (PROVED; referee construction)")
    # b(z) = P/a is exponentially small (P carries e^{-alpha c}), so Phi_q a + Phi_q b is a
    # cancelling sum: the identity is exact, but evaluating it needs guard digits.
    old_dps, mp.dps = mp.dps, 70
    for q in ('0.05', '0.2', '0.5', '0.8', '0.95'):
        q = mpf(q)
        for z in ('1e-3', '0.1', '1', '2.5', '12.5', '900', '1e5'):
            z = mpf(z)
            a, b = first_strip_ab(q, z)
            assert a > 0 and b > 0, ("a,b must be positive", nstr(a, 10), nstr(b, 10))
            check("W(z) = alpha A_q(a,b)  q=%s z=%s" % (nstr(q, 3), nstr(z, 4)),
                  al(q) * A(q, a, b), _re(lambertw(z)))
            # Vieta: a+b = c and ab = P, and the c-terms cancel identically
            check("  Phi(a)+Phi(b) = q ln(z/alpha)", Phi(q, a) + Phi(q, b),
                  q * log(z / al(q)))
    q, z = mpf('0.5'), mpf(1)
    a, b = first_strip_ab(q, z)
    print("    quoted witness: q=0.5 z=1: a = %s  b = %s  alpha*A_q(a,b) = %s"
          % (nstr(a, 11), nstr(b, 11), nstr(al(q) * A(q, a, b), 15)))
    print("    -> so r in (1,2) also expresses W: defect M2 of the referee report, settled.")
    mp.dps = old_dps


TESTS = [test_group_law, test_cancellation, test_pattern_rank1, test_pattern_rank2,
         test_noncommutation, test_no_exponent_law, test_W_is_rank_2q,
         test_rank_inverse, test_identity_profile, test_W_first_strip]


def main():
    failed = 0
    for t in TESTS:
        try:
            t()
        except AssertionError as ex:
            failed += 1
            print("  *** FAILED %s: %s" % (t.__name__, ex))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
