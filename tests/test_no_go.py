#!/usr/bin/env python
"""
Numerical support for  theorems/no_go.md  (card 84b33479).

Everything here is arbitrary-precision (mpmath).  Nothing below is used in the
proofs; it is an independent check that the *formulas* the proofs manipulate
are the correct one-sided rank-derivatives.

What is verified
----------------
 1.  Generator-strip machinery for Construction A,  Phi_q(x) = (1-q)x + q ln x:
     endpoints  A_0 = a+b, A_1 = ab, M_0 = ab, M_1 = a^b, and the adjacent-rank
     recursion  M_q(a,b+1) = A_q(a, M_q(a,b)).

 2.  Lemma 1 of no_go.md, the one-sided tangent formulas, for a *general* C^1
     generator family:
         L(a,b) = d/dt A_t(a,b) |_{t=1}  =  ab [ u1(a) + u1(b) - u1(ab) ]
         R(a,b) = d/dt M_t(a,b) |_{t=0}  =  b u0(a) - u0(ab)
     checked by high-precision one-sided finite differences against the closed
     forms, for TWO different generator families:
         family A (Construction A):  Phi_t(x) = (1-t)x + t ln x
         family B (a genuinely different path, not in span{x, ln x}):
                                     Psi_t(x) = (1-t)x + t ln x + t(1-t) x^2

 3.  For Construction A the closed forms collapse to
         L(a,b) = ab (ab - a - b)          [vanishes iff (a-1)(b-1) = 1]
         R(a,b) = (b-1) ln a - ln b        [vanishes iff a^b = ab]
     i.e. the one-sided tangents vanish exactly on the two invariant loci of
     checkpoint Sec.22 / review Sec.2.  Also: L != R generically -> the Sec.26 kink.

 4.  Gauge invariance (Lemma 2 of no_go.md): replacing Phi_t by rho(t) Phi_t with
     rho > 0 changes neither the operations A_t, M_t nor L, R.

 5.  The smooth rank clock q(t) = sin^2(pi t / 2) of checkpoint Sec.28 kills both
     one-sided tangents: the one-sided difference quotients in t tend to 0
     (linearly in the step), while in the raw q clock they tend to L and R.

 6.  H_3 != H_2:  2^3 = 8 != 6 = 2*3   (the one-line input to Theorem 2), plus
     Example 1.7 of no_go.md: on K = [1.9,3.1]^2 the matching condition L_u = R_v
     holds with the common value ab, nowhere zero -- so a C(K)-based statement of
     Theorem 1 is FALSE.  The proof needs the slices a=1 and b=1, which is why
     no_go.md section 5 uses a weighted sup norm on all of (0,inf)^2.

 7.  Remark (a) of no_go.md: an explicit counterexample showing Theorem 1 genuinely
     FAILS when the second strip is continued by something other than Phi^-1(b Phi(a)).
     One generator family, identity clock, a 1-periodic wobble p_t(a,b) that vanishes
     at every integer b; both one-sided tangents exist and are EQUAL, yet nonzero
     (T(1/2,1/2) = -eps).  The wobble breaks only the scalar-action law.

Run:  /home/ethos/Math/operator_theory/.venv/bin/python tests/test_no_go.py
"""

from __future__ import annotations

import sys

from mpmath import mp, mpf, log, exp, sin, cos, pi, findroot, fabs, nstr

mp.dps = 80

# --------------------------------------------------------------------------
# Generator families.  Each is  (Phi(t, x), dPhi/dx(t, x), u(t, x) = dPhi/dt)
# on x > 0, t in [0, 1], with Phi(0, .) = id and Phi(1, .) = ln.
# --------------------------------------------------------------------------


class Family:
    name = "?"

    def phi(self, t, x):
        raise NotImplementedError

    def dphi_dx(self, t, x):
        raise NotImplementedError

    def u(self, t, x):
        """dPhi_t(x)/dt, used only to build the *predicted* closed forms."""
        raise NotImplementedError

    # ---- induced operations -------------------------------------------------
    def _solve(self, t, target, x0):
        """Solve Phi_t(x) = target for x > 0 by Newton, started at x0."""
        f = lambda x: self.phi(t, x) - target
        df = lambda x: self.dphi_dx(t, x)
        return findroot(f, mpf(x0), df=df, tol=mpf(10) ** (-(mp.dps - 8)))

    def A(self, t, a, b):
        """First strip (rank 1+t):  A_t(a,b) = Phi_t^{-1}(Phi_t(a) + Phi_t(b))."""
        a, b = mpf(a), mpf(b)
        if t == 0:
            return a + b
        if t == 1:
            return a * b
        target = self.phi(t, a) + self.phi(t, b)
        # start from the endpoint that the strip is nearest to
        x0 = a * b if t > mpf(1) / 2 else a + b
        return self._solve(t, target, x0)

    def M(self, t, a, b):
        """Second strip (rank 2+t):  M_t(a,b) = Phi_t^{-1}(b Phi_t(a))."""
        a, b = mpf(a), mpf(b)
        if t == 0:
            return a * b
        if t == 1:
            return a ** b
        target = b * self.phi(t, a)
        x0 = a ** b if t > mpf(1) / 2 else a * b
        return self._solve(t, target, x0)

    # ---- predicted one-sided tangents ---------------------------------------
    def L_closed(self, a, b):
        a, b = mpf(a), mpf(b)
        u1 = lambda x: self.u(mpf(1), x)
        return a * b * (u1(a) + u1(b) - u1(a * b))

    def R_closed(self, a, b):
        a, b = mpf(a), mpf(b)
        u0 = lambda x: self.u(mpf(0), x)
        return b * u0(a) - u0(a * b)


class FamilyA(Family):
    """Construction A:  Phi_t(x) = (1-t)x + t ln x."""

    name = "A  : (1-t)x + t ln x"

    def phi(self, t, x):
        return (1 - t) * x + t * log(x)

    def dphi_dx(self, t, x):
        return (1 - t) + t / x

    def u(self, t, x):
        return -x + log(x)


class FamilyB(Family):
    """A second, structurally different path:  (1-t)x + t ln x + t(1-t) x^2.

    Strictly increasing on (0, inf) for every t in [0,1]
    (Phi' = (1-t) + t/x + 2t(1-t)x > 0), onto R for t in (0,1], onto (0,inf)
    at t = 0.  Its t-derivative is NOT in span{x, ln x}, so it is a genuine
    test of the general Lemma-1 formulas rather than of Construction A.
    """

    name = "B  : (1-t)x + t ln x + t(1-t) x^2"

    def phi(self, t, x):
        return (1 - t) * x + t * log(x) + t * (1 - t) * x ** 2

    def dphi_dx(self, t, x):
        return (1 - t) + t / x + 2 * t * (1 - t) * x

    def u(self, t, x):
        return -x + log(x) + (1 - 2 * t) * x ** 2


class Gauged(Family):
    """rho(t) * Phi_t(x) for a positive C^1 rho -- the generator-rescaling gauge."""

    def __init__(self, base: Family, rho, drho):
        self.base = base
        self.rho = rho
        self.drho = drho
        self.name = "gauge(" + base.name + ")"

    def phi(self, t, x):
        return self.rho(t) * self.base.phi(t, x)

    def dphi_dx(self, t, x):
        return self.rho(t) * self.base.dphi_dx(t, x)

    def u(self, t, x):
        return self.rho(t) * self.base.u(t, x) + self.drho(t) * self.base.phi(t, x)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

PAIRS = [(2, 3), (mpf(3) / 2, 5), (mpf(1) / 2, mpf(7) / 3), (4, mpf(1) / 3), (5, 5)]


def rel_err(x, y):
    x, y = mpf(x), mpf(y)
    d = fabs(x - y)
    s = max(fabs(x), fabs(y), mpf(1))
    return d / s


def check(label, got, want, tol=mpf(10) ** -20):
    e = rel_err(got, want)
    ok = e < tol
    print(
        "    {:<46s} got {:>26s}  want {:>26s}  relerr {:.2e}  {}".format(
            label, nstr(got, 18), nstr(want, 18), float(e), "OK" if ok else "FAIL"
        )
    )
    assert ok, (label, nstr(got, 25), nstr(want, 25), float(e))


# --------------------------------------------------------------------------
# 1. strip machinery
# --------------------------------------------------------------------------


def test_strip_machinery():
    print("\n[1] generator-strip machinery (Construction A)")
    F = FamilyA()
    for a, b in PAIRS:
        check("A_0(%s,%s) = a+b" % (a, b), F.A(mpf(0), a, b), mpf(a) + mpf(b))
        check("A_1(%s,%s) = ab" % (a, b), F.A(mpf(1), a, b), mpf(a) * mpf(b))
        check("M_0(%s,%s) = ab" % (a, b), F.M(mpf(0), a, b), mpf(a) * mpf(b))
        check("M_1(%s,%s) = a^b" % (a, b), F.M(mpf(1), a, b), mpf(a) ** mpf(b))
    # adjacent-rank recursion  M_q(a,b+1) = A_q(a, M_q(a,b))
    for q in [mpf(1) / 4, mpf(1) / 2, mpf(3) / 4]:
        for a, b in [(2, 3), (mpf(3) / 2, mpf(5) / 2)]:
            lhs = F.M(q, a, mpf(b) + 1)
            rhs = F.A(q, a, F.M(q, a, b))
            check("M_q(a,b+1)=A_q(a,M_q(a,b)) q=%s a=%s b=%s" % (q, a, b), lhs, rhs)
    # interior consistency: the solver really inverts Phi_q
    for q in [mpf(1) / 10, mpf(1) / 2, mpf(9) / 10]:
        x = mpf(7) / 3
        check("Phi^-1(Phi(x)) q=%s" % q, F._solve(q, F.phi(q, x), mpf(2)), x)


# --------------------------------------------------------------------------
# 2/3. one-sided tangents, finite differences vs closed forms
# --------------------------------------------------------------------------


def left_tangent_numeric(F: Family, a, b, h):
    """(d/dt) A_t(a,b) at t = 1, from the left, step h."""
    t = mpf(1) - h
    return (mpf(a) * mpf(b) - F.A(t, a, b)) / h


def right_tangent_numeric(F: Family, a, b, h):
    """(d/dt) M_t(a,b) at t = 0, from the right, step h."""
    t = h
    return (F.M(t, a, b) - mpf(a) * mpf(b)) / h


def test_tangent_formulas():
    print("\n[2] Lemma 1: one-sided tangent formulas (finite difference vs closed form)")
    h = mpf(10) ** -30
    for F in (FamilyA(), FamilyB()):
        print("  family %s" % F.name)
        for a, b in PAIRS:
            check(
                "L(%s,%s) = ab[u1(a)+u1(b)-u1(ab)]" % (a, b),
                left_tangent_numeric(F, a, b, h),
                F.L_closed(a, b),
                tol=mpf(10) ** -20,
            )
            check(
                "R(%s,%s) = b u0(a) - u0(ab)" % (a, b),
                right_tangent_numeric(F, a, b, h),
                F.R_closed(a, b),
                tol=mpf(10) ** -20,
            )


def test_construction_A_closed_forms_and_kink():
    print("\n[3] Construction A: L(a,b) = ab(ab-a-b),  R(a,b) = (b-1)ln a - ln b")
    F = FamilyA()
    print("      a        b            L (rank 2-)             R (rank 2+)        L - R")
    any_unequal = False
    for a, b in PAIRS:
        a, b = mpf(a), mpf(b)
        L = F.L_closed(a, b)
        R = F.R_closed(a, b)
        check("  L closed vs ab(ab-a-b) a=%s b=%s" % (a, b), L, a * b * (a * b - a - b))
        check("  R closed vs (b-1)ln a - ln b a=%s b=%s" % (a, b), R, (b - 1) * log(a) - log(b))
        print(
            "    {:>7s} {:>8s} {:>24s} {:>24s} {:>16s}".format(
                nstr(a, 6), nstr(b, 6), nstr(L, 16), nstr(R, 16), nstr(L - R, 10)
            )
        )
        if rel_err(L, R) > mpf(10) ** -10:
            any_unequal = True
    assert any_unequal, "expected generically unequal one-sided tangents (the Sec.26 kink)"

    print("\n    L vanishes exactly on (a-1)(b-1) = 1 :")
    for a in [mpf(3), mpf(3) / 2, mpf(5)]:
        b = 1 + 1 / (a - 1)          # (a-1)(b-1) = 1
        check("      L(%s,%s) = 0" % (nstr(a, 6), nstr(b, 6)), F.L_closed(a, b), mpf(0))
        check("      A_q(a,b) = ab = a+b (q=1/3)", F.A(mpf(1) / 3, a, b), a * b)
    print("    R vanishes exactly on a^b = ab  (a = b^{1/(b-1)}) :")
    for b in [mpf(4), mpf(3), mpf(5) / 2]:
        a = b ** (1 / (b - 1))       # a^{b-1} = b, i.e. a^b = ab
        check("      R(%s,%s) = 0" % (nstr(a, 6), nstr(b, 6)), F.R_closed(a, b), mpf(0))
        check("      M_q(a,b) = ab = a^b (q=1/3)", F.M(mpf(1) / 3, a, b), a * b)


# --------------------------------------------------------------------------
# 4. gauge invariance
# --------------------------------------------------------------------------


def test_gauge_invariance():
    print("\n[4] Lemma 2: gauge invariance under Phi_t -> rho(t) Phi_t")
    base = FamilyA()
    # rho(1) = rho(0) = 1 but rho' != 0 at both ends -> pure infinitesimal gauge
    # rho(t) = 1 + t(1-t)(2+t) > 0 on [0,1];  rho(0)=rho(1)=1, rho'(0)=2, rho'(1)=-3
    rho = lambda t: 1 + t * (1 - t) * (2 + t)
    drho = lambda t: 2 - 2 * t - 3 * t ** 2
    G = Gauged(base, rho, drho)
    check("rho(0) = 1", rho(mpf(0)), mpf(1))
    check("rho(1) = 1", rho(mpf(1)), mpf(1))
    assert fabs(drho(mpf(0))) > mpf(1) / 2 and fabs(drho(mpf(1))) > mpf(1) / 2
    for q in [mpf(1) / 4, mpf(1) / 2, mpf(4) / 5]:
        for a, b in [(2, 3), (mpf(3) / 2, 5)]:
            check("A gauged = A  q=%s a=%s b=%s" % (q, a, b), G.A(q, a, b), base.A(q, a, b))
            check("M gauged = M  q=%s a=%s b=%s" % (q, a, b), G.M(q, a, b), base.M(q, a, b))
    for a, b in PAIRS:
        # u1 and u0 DO change ...
        assert rel_err(G.u(mpf(1), mpf(a)), base.u(mpf(1), mpf(a))) > mpf(10) ** -6
        # ... but L and R do not.
        check("L gauged = L  a=%s b=%s" % (a, b), G.L_closed(a, b), base.L_closed(a, b))
        check("R gauged = R  a=%s b=%s" % (a, b), G.R_closed(a, b), base.R_closed(a, b))


# --------------------------------------------------------------------------
# 5. the sin^2 rank clock kills both tangents
# --------------------------------------------------------------------------


def clock(t):
    """q(t) = sin^2(pi t / 2) : q(0)=0, q(1)=1, q'(0)=q'(1)=0."""
    return sin(pi * t / 2) ** 2


def test_smooth_clock_kills_tangents():
    print("\n[5] Sec.28 clock q(t) = sin^2(pi t/2): both one-sided tangents -> 0")
    F = FamilyA()
    a, b = mpf(2), mpf(3)
    L = F.L_closed(a, b)
    R = F.R_closed(a, b)
    print("      raw q clock:   L = %s   R = %s   (unequal -> kink)" % (nstr(L, 14), nstr(R, 14)))
    print("      sin^2 clock:   step h      left DQ at r=2-        right DQ at r=2+")
    prev_l = prev_r = None
    for k in (6, 8, 10, 12):
        h = mpf(10) ** -k
        # left: rank r = 1 + t, t -> 1^-, operation is A_{q(t)}
        dl = (a * b - F.A(clock(mpf(1) - h), a, b)) / h
        # right: rank r = 2 + t, t -> 0^+, operation is M_{q(t)}
        dr = (F.M(clock(h), a, b) - a * b) / h
        print("                  1e-%-3d %24s %24s" % (k, nstr(dl, 14), nstr(dr, 14)))
        if prev_l is not None:
            # difference quotient decays linearly in h: ratio ~ 1e-2 per two decades
            assert fabs(dl) < fabs(prev_l), "left DQ must decrease"
            assert fabs(dr) < fabs(prev_r), "right DQ must decrease"
        prev_l, prev_r = dl, dr
    assert fabs(prev_l) < mpf(10) ** -9, "left tangent should vanish under the sin^2 clock"
    assert fabs(prev_r) < mpf(10) ** -9, "right tangent should vanish under the sin^2 clock"
    # and the leading behaviour is the predicted  L * pi^2 h / 4  /  R * pi^2 h / 4
    h = mpf(10) ** -12
    dl = (a * b - F.A(clock(mpf(1) - h), a, b)) / h
    dr = (F.M(clock(h), a, b) - a * b) / h
    check("left DQ ~ L pi^2 h/4", dl, L * pi ** 2 * h / 4, tol=mpf(10) ** -8)
    check("right DQ ~ R pi^2 h/4", dr, R * pi ** 2 * h / 4, tol=mpf(10) ** -8)


# --------------------------------------------------------------------------
# 6. H_3 != H_2
# --------------------------------------------------------------------------


def test_H3_neq_H2():
    print("\n[6] H_3 != H_2")
    a, b = mpf(2), mpf(3)
    print("      H_2(2,3) = %s ,  H_3(2,3) = %s" % (nstr(a * b, 10), nstr(a ** b, 10)))
    assert a ** b != a * b
    # coincidence set {a^b = ab} = {b=1} u {a = b^{1/(b-1)}} has empty interior:
    # on any open box, pick b != 1 and two distinct a's; at most one can satisfy it.
    b = mpf(3)
    a_star = b ** (1 / (b - 1))
    check("a* solves a^b = ab for b=3", a_star ** b, a_star * b)
    for da in (mpf(1) / 10, -mpf(1) / 10):
        a = a_star + da
        assert fabs(a ** b - a * b) > mpf(10) ** -6

    # Example 1.7 of no_go.md: on K = [1.9,3.1]^2 the matching condition carries
    # NO information, because K*K = [3.61,9.61] misses K and the slices a=1, b=1.
    # u == 1 and v(x) = x for x<=3.2, 0 for x>=3.6 give L_u = R_v = ab on K,
    # nowhere zero.  This is why section 5 uses a weighted norm on all of X x X
    # and never C(K).
    print("\n    Example 1.7: C(K) is not enough, K = [1.9,3.1]^2")
    assert mpf('1.9') ** 2 > mpf('3.1'), "K*K must be disjoint from K"
    u17 = lambda x: mpf(1)
    def v17(x):
        x = mpf(x)
        if x <= mpf('3.2'):
            return x
        if x >= mpf('3.6'):
            return mpf(0)
        return x * (mpf('3.6') - x) / mpf('0.4')
    L17 = lambda a, b: a * b * (u17(a) + u17(b) - u17(a * b))
    R17 = lambda a, b: b * v17(a) - v17(a * b)
    for a, b in [('1.9', '1.9'), ('2', '3'), ('3.1', '3.1'), ('2.5', '2.5')]:
        a, b = mpf(a), mpf(b)
        check("      on K: L_u = R_v = ab  (%s,%s)" % (nstr(a, 4), nstr(b, 4)), L17(a, b), R17(a, b))
        assert fabs(L17(a, b)) > mpf(1), "the common value is nowhere zero on K"
    print("      off K: L_u(2,1) = %s  but  R_v(2,1) = %s  -> the obstruction lives on b=1"
          % (nstr(L17(mpf(2), mpf(1)), 6), nstr(R17(mpf(2), mpf(1)), 6)))
    assert L17(mpf(2), mpf(1)) != R17(mpf(2), mpf(1))


# --------------------------------------------------------------------------
# 7. Remark (a) counterexample: a non-scalar-action continuation for which
#    Theorem 1 genuinely FAILS.
#
#    ONE generator family is used for both strips (so this is not an artefact
#    of allowing Phi != Psi), the clock is the identity (lambda = mu = 1), and
#    the second strip is continued by
#        Phi_t(N_t(a,b)) = b Phi_t(a) + p_t(a,b),
#        p_t(a,b) = eps t(1-t) a sin(2 pi b),
#    which is 1-periodic in b and vanishes at integer b, hence agrees with the
#    hyperoperation recursion at every integer height and has the right
#    endpoints N_0 = ab, N_1 = a^b.  It breaks only the scalar-action law
#        N(a, b+b') = A(N(a,b), N(a,b')).
#
#    With   q(t) = 3t^2 - 2t^3,  m(t) = eps t^2 (t-1),  n(t) = eps t(1-t)^2,
#        Phi_t(x) = (1-q)x + q ln x + m sin(2 pi x)/x + n sin(2 pi x)
#    one gets u1 = eps s(x)/x and v0 = eps s(x), and BOTH one-sided tangents
#    equal
#        T(a,b) = eps [ b s(a) + a s(b) - s(ab) ],
#    so the rank curve IS C^1 at r=2, yet T(1/2,1/2) = -eps != 0.
# --------------------------------------------------------------------------

EPS_W = mpf(1) / 50          # must be < 1/(4 pi) = 0.0795... for monotonicity


def _s(x):
    return sin(2 * pi * x)


def _ds(x):
    return 2 * pi * cos(2 * pi * x)


def _q(t):
    return 3 * t ** 2 - 2 * t ** 3


def _m(t):
    return EPS_W * t ** 2 * (t - 1)


def _n(t):
    return EPS_W * t * (1 - t) ** 2


def _wphi(t, x):
    return (1 - _q(t)) * x + _q(t) * log(x) + _m(t) * _s(x) / x + _n(t) * _s(x)


def _wdphi(t, x):
    return ((1 - _q(t)) + _q(t) / x
            + _m(t) * (_ds(x) / x - _s(x) / x ** 2)
            + _n(t) * _ds(x))


def _wsolve(t, target, x0):
    f = lambda x: _wphi(t, x) - target
    df = lambda x: _wdphi(t, x)
    return findroot(f, mpf(x0), df=df, tol=mpf(10) ** (-(mp.dps - 8)))


def _wp(t, a, b):
    """the 1-periodic wobble; p_t(a,n) = 0 for integer n, p_0 = p_1 = 0"""
    return EPS_W * t * (1 - t) * a * _s(b)


def _wA(t, a, b):
    """first strip"""
    a, b = mpf(a), mpf(b)
    if t == 0:
        return a + b
    if t == 1:
        return a * b
    return _wsolve(t, _wphi(t, a) + _wphi(t, b), a * b)


def _wN(t, a, b):
    """second strip, wobbled continuation"""
    a, b = mpf(a), mpf(b)
    if t == 0:
        return a * b
    if t == 1:
        return a ** b
    return _wsolve(t, b * _wphi(t, a) + _wp(t, a, b), a * b)


def _wT(a, b):
    """predicted common one-sided tangent"""
    a, b = mpf(a), mpf(b)
    return EPS_W * (b * _s(a) + a * _s(b) - _s(a * b))


WPAIRS = [(mpf(1) / 2, mpf(1) / 2), (mpf(3) / 10, mpf(7) / 10),
          (mpf(3) / 2, mpf(5) / 2), (mpf(1) / 4, mpf(3)), (mpf(4) / 5, mpf(9) / 5)]


def test_periodic_wobble_counterexample():
    print("\n[7] Remark (a): Theorem 1 FAILS for a non-scalar-action continuation")
    print("    eps = %s ; single generator family, identity clock (lambda = mu = 1)" % nstr(EPS_W, 6))

    # (i) it really is a generator family: Phi_0 = id, Phi_1 = ln, Phi_t' > 0
    for x in [mpf(1) / 10, mpf(1) / 2, mpf(1), mpf(7) / 3, mpf(10)]:
        check("  Phi_0(x) = x           x=%s" % nstr(x, 6), _wphi(mpf(0), x), x)
        check("  Phi_1(x) = ln x        x=%s" % nstr(x, 6), _wphi(mpf(1), x), log(x))
    worst = None
    for k in range(1, 20):
        t = mpf(k) / 20
        for j in range(1, 60):
            x = mpf(j) / 10
            d = _wdphi(t, x)
            if worst is None or d < worst:
                worst = d
            assert d > 0, ("Phi_t not strictly increasing", nstr(t, 6), nstr(x, 6), nstr(d, 8))
    print("    min Phi_t'(x) over the (t,x) grid = %s  > 0  (strictly monotone)" % nstr(worst, 8))

    # (ii) endpoint / recursion compatibility of the wobbled continuation
    for a, b in [(mpf(2), mpf(3)), (mpf(3) / 2, mpf(5) / 2)]:
        check("  N_0(a,b) = ab", _wN(mpf(0), a, b), a * b)
        check("  N_1(a,b) = a^b", _wN(mpf(1), a, b), a ** b)
    for t in [mpf(1) / 4, mpf(1) / 2, mpf(3) / 4]:
        a = mpf(7) / 4
        check("  N_t(a,1) = a               t=%s" % t, _wN(t, a, mpf(1)), a)
        for nn in (1, 2, 3, 4):
            # agrees with the recursion at every integer height
            check("  N_t(a,%d) = Phi^-1(%d Phi(a)) t=%s" % (nn, nn, t),
                  _wN(t, a, mpf(nn)), _wsolve(t, nn * _wphi(t, a), a ** nn if nn > 1 else a))

    # (iii) it BREAKS the scalar-action law  N(a,b+b') = A(N(a,b), N(a,b'))
    t, a, b, b2 = mpf(1) / 2, mpf(7) / 4, mpf(1) / 2, mpf(3) / 4
    lhs = _wN(t, a, b + b2)
    rhs = _wsolve(t, _wphi(t, _wN(t, a, b)) + _wphi(t, _wN(t, a, b2)), a)
    gap = fabs(lhs - rhs)
    print("    scalar-action law: N(a,b+b') = %s vs A(N(a,b),N(a,b')) = %s   gap = %s"
          % (nstr(lhs, 14), nstr(rhs, 14), nstr(gap, 6)))
    assert gap > mpf(10) ** -6, "the counterexample must break the scalar-action law"

    # (iv) THE POINT: both one-sided tangents exist, are EQUAL, and are NONZERO
    h = mpf(10) ** -30
    print("      a        b        left tangent (r=2-)      right tangent (r=2+)     predicted T")
    nonzero = False
    for a, b in WPAIRS:
        dl = (a * b - _wA(mpf(1) - h, a, b)) / h        # d/dt A_t at t=1
        dr = (_wN(h, a, b) - a * b) / h                 # d/dt N_t at t=0
        T = _wT(a, b)
        print("    {:>7s} {:>8s} {:>24s} {:>24s} {:>16s}".format(
            nstr(a, 6), nstr(b, 6), nstr(dl, 16), nstr(dr, 16), nstr(T, 12)))
        check("  left tangent = T   a=%s b=%s" % (nstr(a, 6), nstr(b, 6)), dl, T)
        check("  right tangent = T  a=%s b=%s" % (nstr(a, 6), nstr(b, 6)), dr, T)
        check("  left = right (C^1) a=%s b=%s" % (nstr(a, 6), nstr(b, 6)), dl, dr)
        if fabs(T) > mpf(10) ** -6:
            nonzero = True
    assert nonzero, "the tangent must be nonzero somewhere"
    check("  T(1/2,1/2) = -eps", _wT(mpf(1) / 2, mpf(1) / 2), -EPS_W)

    # (v) Steps 1 and 2 of Theorem 1 still hold (they survive the wobble);
    #     it is Step 3 that fails, because v0 = eps*s is not linear.
    for a in [mpf(3) / 4, mpf(7) / 4, mpf(5) / 2]:
        check("  T(a,1) = 0 (Step 1 survives)  a=%s" % nstr(a, 6), _wT(a, mpf(1)), mpf(0))
        check("  T(1,a) = 0 (Step 2 survives)  a=%s" % nstr(a, 6), _wT(mpf(1), a), mpf(0))
    v0 = lambda x: EPS_W * _s(x)
    assert fabs(v0(mpf(1) / 4) - mpf(1) / 4 * v0(mpf(1))) > mpf(10) ** -6, \
        "v0 must NOT be linear -- that is exactly how Theorem 1 fails here"
    print("    v0(x) = eps*sin(2 pi x) is not of the form Dx: v0(1/4)=%s but (1/4)v0(1)=0"
          % nstr(v0(mpf(1) / 4), 10))

# --------------------------------------------------------------------------

TESTS = [
    test_strip_machinery,
    test_tangent_formulas,
    test_construction_A_closed_forms_and_kink,
    test_gauge_invariance,
    test_smooth_clock_kills_tangents,
    test_H3_neq_H2,
    test_periodic_wobble_counterexample,
]


def main():
    print("mpmath precision: %d decimal digits" % mp.dps)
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
