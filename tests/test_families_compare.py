"""Comparison suite for deformed-arithmetic families (card c88e0d9b).

Checks, for each family in ``deformed_arithmetic_families``:

  1. endpoints        -- does the family actually reach the claimed operations?
  2. associativity    -- |op(op(a,b),c) - op(a,op(b,c))|
  3. identity         -- solve op(t, a, e) = a and compare with the closed form
  4. locus            -- does A(2,2) = 4 and A(3, 1.5) = 4.5 hold across the
                         whole parameter range?  ((a-1)(b-1) = 1 locus.)

Run directly:   .venv/bin/python tests/test_families_compare.py
Also exposes ``test_*`` functions for pytest, if pytest is ever installed.
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mpmath import mp, mpf, nstr, fabs, isnan, isinf, log, exp, lambertw

import deformed_arithmetic_families as F

mp.dps = 30

TOL = mpf(10) ** -18
LOOSE = mpf(10) ** -8          # for the exp-iteration families (root finding)

FAIL = []


def _fmt(x, n=14):
    if x is None:
        return "undefined"
    try:
        if isnan(x) or isinf(x):
            return str(x)
    except TypeError:
        pass
    return nstr(x, n)


def check(label, ok, detail=""):
    mark = "PASS" if ok else "FAIL"
    if not ok:
        FAIL.append(label)
    print("  [%s] %s %s" % (mark, label, detail))
    return ok


def close(x, y, tol=TOL):
    if x is None or y is None:
        return False
    try:
        if isnan(x) or isnan(y) or isinf(x) or isinf(y):
            return False
    except TypeError:
        return False
    return fabs(x - y) <= tol * max(mpf(1), fabs(y))


# --------------------------------------------------------------------------
# 1. endpoints
# --------------------------------------------------------------------------

def test_endpoints():
    print("\n=== 1. endpoints ===")
    a, b = mpf(3), mpf('1.7')
    eps = mpf('1e-9')
    for fam in F.ALL_FAMILIES:
        if isinstance(fam, F.CrespoMontansH32):
            continue                     # single operation, endpoints by fiat
        lo = fam.op(fam.t_lo + eps, a, b)
        hi = fam.op(fam.t_hi - eps, a, b)
        want_lo, want_hi = fam.end_lo(a, b), fam.end_hi(a, b)
        check("%-42s low end -> %s" % (fam.name, fam.end_lo_name),
              close(lo, want_lo, mpf('1e-7')),
              "got %s want %s" % (_fmt(lo), _fmt(want_lo)))
        check("%-42s high end -> %s" % (fam.name, fam.end_hi_name),
              close(hi, want_hi, mpf('1e-7')),
              "got %s want %s" % (_fmt(hi), _fmt(want_hi)))


# --------------------------------------------------------------------------
# 2. associativity
# --------------------------------------------------------------------------

def test_associativity():
    print("\n=== 2. associativity  |op(op(a,b),c) - op(a,op(b,c))| ===")
    a, b, c = mpf(2), mpf(3), mpf('1.5')
    for fam in F.ALL_FAMILIES:
        ts = [mpf('0.3'), mpf('0.6')]
        if isinstance(fam, F.CrespoMontansH32):
            ts = [mpf('1.5')]
        worst = mpf(0)
        for t in ts:
            try:
                l = fam.op(t, fam.op(t, a, b), c)
                r = fam.op(t, a, fam.op(t, b, c))
                worst = max(worst, fabs(l - r))
            except Exception as e:                       # domain problems
                worst = mpf('nan')
                break
        tol = LOOSE if isinstance(fam, (F.UrbanAddiplication, F.BennettFamily)) else TOL
        is_assoc = (not isnan(worst)) and worst <= tol
        expect = fam.associative
        check("%-42s assoc=%s (expected %s)" % (fam.name, is_assoc, expect),
              is_assoc == expect, " err=%s" % _fmt(worst, 6))


def test_commutativity():
    print("\n=== 2b. commutativity ===")
    a, b = mpf(2), mpf('3.4')
    for fam in F.ALL_FAMILIES:
        t = mpf('1.5') if isinstance(fam, F.CrespoMontansH32) else mpf('0.4')
        try:
            d = fabs(fam.op(t, a, b) - fam.op(t, b, a))
        except Exception:
            d = mpf('nan')
        is_comm = (not isnan(d)) and d <= LOOSE
        check("%-42s comm=%s (expected %s)" % (fam.name, is_comm, fam.commutative),
              is_comm == fam.commutative, " err=%s" % _fmt(d, 6))


# --------------------------------------------------------------------------
# 3. identity
# --------------------------------------------------------------------------

def test_identity():
    print("\n=== 3. neutral element: numeric solve of op(t, 3, e) = 3 ===")
    a = mpf(3)
    for fam in F.ALL_FAMILIES:
        ts = [mpf('0.25'), mpf('0.5'), mpf('0.75')]
        if isinstance(fam, F.CrespoMontansH32):
            ts = [mpf('1.5')]
        for t in ts:
            claimed = fam.identity(t)
            solved = None
            for guess in fam.identity_guesses:
                try:
                    from mpmath import findroot
                    cand = findroot(lambda e: fam.op(t, a, e) - a, guess)
                    if close(fam.op(t, a, cand), a, mpf('1e-12')):
                        solved = cand
                        break
                except Exception:
                    continue
            ok = claimed is not None and solved is not None and close(
                claimed, solved, mpf('1e-10'))
            check("%-42s t=%-5s e=%s" % (fam.name, _fmt(t, 4), _fmt(solved)),
                  ok, "closed form %s" % _fmt(claimed))

    print("\n  Construction A identity path (moving 0 -> Omega -> 1):")
    for q in ('0.0001', '0.25', '0.5', '0.75', '0.9999'):
        print("    q=%-8s e_q=%s" % (q, _fmt(F.e_q(mpf(q)))))
    print("    Omega = W(1) =", _fmt(lambertw(1)))
    print("  Crespo-Montans eps_{3/2} =", _fmt(F.crespo_montans_eps()),
          "(published 0.70305193814261)")
    check("Crespo-Montans eps matches published value",
          close(F.crespo_montans_eps(), mpf('0.70305193814261'), mpf('1e-13')))
    check("Construction A e_{1/2} = Omega",
          close(F.e_q(mpf('0.5')), lambertw(1)))
    check("Construction A midpoint identity differs from Crespo-Montans",
          fabs(F.e_q(mpf('0.5')) - F.crespo_montans_eps()) > mpf('0.1'),
          "|Omega - eps_{3/2}| = %s" % _fmt(
              fabs(F.e_q(mpf('0.5')) - F.crespo_montans_eps()), 8))


# --------------------------------------------------------------------------
# 4. the (a-1)(b-1) = 1 locus
# --------------------------------------------------------------------------

LOCUS_PAIRS = [(mpf(2), mpf(2), mpf(4)),
               (mpf(3), mpf('1.5'), mpf('4.5')),
               (mpf(5), mpf('1.25'), mpf('6.25'))]


def test_locus_construction_A():
    print("\n=== 4a. Construction A on the locus (a-1)(b-1)=1 ===")
    for a, b, c in LOCUS_PAIRS:
        worst = mpf(0)
        for q in ('0.001', '0.1', '0.25', '0.5', '0.75', '0.9', '0.999'):
            worst = max(worst, fabs(F.A_q(mpf(q), a, b) - c))
        check("A_q(%s, %s) = %s for all q" % (_fmt(a, 4), _fmt(b, 4), _fmt(c, 4)),
              worst <= TOL, "max dev %s" % _fmt(worst, 6))
    # second strip too
    worst = mpf(0)
    for q in ('0.001', '0.25', '0.5', '0.75', '0.999'):
        worst = max(worst, fabs(F.M_q(mpf(q), mpf(2), mpf(2)) - mpf(4)))
    check("M_q(2, 2) = 4 for all q (second strip)", worst <= TOL,
          "max dev %s" % _fmt(worst, 6))


def test_locus_other_families():
    print("\n=== 4b. do the other families preserve it? ===")
    print("    (value of the operation at the parameter midpoint; the whole")
    print("     range is scanned for the max deviation from the target)")

    def scan(fam, a, b, target, ts):
        vals, worst = [], mpf(0)
        for t in ts:
            try:
                v = fam.op(t, a, b)
            except Exception:
                v = None
            vals.append((t, v))
            if v is not None and not isnan(v) and not isinf(v):
                worst = max(worst, fabs(v - target))
            else:
                worst = mpf('inf')
        return vals, worst

    ts_unit = [mpf(x) for x in ('0.001', '0.25', '0.5', '0.75', '0.999')]

    cases = [
        (F.ConstructionA(), ts_unit),
        (F.NaudtsNormalisedLinear(), ts_unit),
        (F.TsallisQProduct(), ts_unit),
        (F.KaniadakisKappaProduct(), [mpf(x) for x in ('0.001', '0.25', '0.5', '0.75', '0.999')]),
        (F.UrbanAddiplication(), [mpf(x) for x in ('0.001', '0.25', '0.5', '0.75', '0.999')]),
        (F.BennettFamily(), [mpf(x) for x in ('0.001', '0.25', '0.5', '0.75', '0.999')]),
        (F.CrespoMontansH32(), [mpf('1.5')]),
    ]

    for a, b, target in [(mpf(2), mpf(2), mpf(4)), (mpf(3), mpf('1.5'), mpf('4.5'))]:
        print("\n  --- target: op(%s, %s) = %s ---" % (_fmt(a, 3), _fmt(b, 3), _fmt(target, 4)))
        for fam, ts in cases:
            vals, worst = scan(fam, a, b, target, ts)
            mid = vals[len(vals) // 2][1]
            preserved = worst <= (LOOSE if isinstance(
                fam, (F.UrbanAddiplication, F.BennettFamily)) else TOL)
            print("    %-42s mid=%-18s maxdev=%-14s preserved=%s"
                  % (fam.name, _fmt(mid, 12), _fmt(worst, 6), preserved))

    # explicit assertions: A preserves, the nonextensive families do not
    A = F.ConstructionA()
    check("Construction A preserves (2,2;4)",
          all(close(A.op(mpf(q), 2, 2), mpf(4))
              for q in ('0.001', '0.25', '0.5', '0.75', '0.999')))
    check("Construction A preserves (3,1.5;4.5)",
          all(close(A.op(mpf(q), 3, mpf('1.5')), mpf('4.5'))
              for q in ('0.001', '0.25', '0.5', '0.75', '0.999')))

    T = F.TsallisQProduct()
    check("Tsallis q-product does NOT preserve (2,2;4)",
          not close(T.op(mpf('0.5'), 2, 2), mpf(4), mpf('1e-6')),
          "q=0.5 gives %s" % _fmt(T.op(mpf('0.5'), 2, 2)))
    N = F.NaudtsNormalisedLinear()
    check("normalised linear path does NOT preserve (2,2;4)",
          not close(N.op(mpf('0.5'), 2, 2), mpf(4), mpf('1e-6')),
          "q=0.5 gives %s" % _fmt(N.op(mpf('0.5'), 2, 2)))
    K = F.KaniadakisKappaProduct()
    check("Kaniadakis kappa-product does NOT preserve (2,2;4)",
          not close(K.op(mpf('0.5'), 2, 2), mpf(4), mpf('1e-6')),
          "kappa=0.5 gives %s" % _fmt(K.op(mpf('0.5'), 2, 2)))

    print("\n  The endpoint obstruction: any family whose ends are (a+b-1, a b)")
    print("  can only have a+b-1 = a b, i.e. (a-1)(b-1) = 0 -- the trivial locus.")
    for a, b in [(mpf(2), mpf(2)), (mpf(3), mpf('1.5'))]:
        print("    (a,b)=(%s,%s):  a+b-1=%s  a*b=%s  ->  endpoints disagree"
              % (_fmt(a, 3), _fmt(b, 3), _fmt(a + b - 1, 6), _fmt(a * b, 6)))


def test_locus_mechanism():
    print("\n=== 4c. why: locus preservation <=> Phi_t(4) = 2 Phi_t(2) ===")
    for q in ('0.25', '0.5', '0.75'):
        q = mpf(q)
        lhs, rhs = F.phi(q, 4), 2 * F.phi(q, 2)
        check("Construction A: Phi_q(4) = 2 Phi_q(2), q=%s" % _fmt(q, 4),
              close(lhs, rhs), "%s vs %s" % (_fmt(lhs, 12), _fmt(rhs, 12)))
    print("    (holds because both basis functions do: 4 = 2*2 and ln4 = 2 ln2)")
    for n in ('0.25', '0.5', '0.75'):
        n = mpf(n)
        lhs = F.exp_iter(-n, 4)
        rhs = 2 * F.exp_iter(-n, 2)
        print("    Urban: exp^{o -n}(4)=%s   2 exp^{o -n}(2)=%s   n=%s  ratio=%s"
              % (_fmt(lhs, 12), _fmt(rhs, 12), _fmt(n, 4), _fmt(lhs / rhs, 10)))
    check("Urban path fails Phi_n(4) = 2 Phi_n(2) at n = 0.5",
          not close(F.exp_iter(mpf('-0.5'), 4), 2 * F.exp_iter(mpf('-0.5'), 2),
                    mpf('1e-6')))


def test_urban_scheme_dependence():
    print("\n=== 4d. Urban addiplication is scheme dependent ===")
    a, b, n = mpf(2), mpf(2), mpf('0.5')
    v1 = F.urban_addiplication(n, a, b, base="linear")
    v2 = F.urban_addiplication(n, a, b, base="smooth")
    print("    linear-base sexp : 2 (+_0.5) 2 = %s" % _fmt(v1))
    print("    alternative base : 2 (+_0.5) 2 = %s" % _fmt(v2))
    check("the two schemes disagree (no canonical value)",
          fabs(v1 - v2) > mpf('1e-6'), "difference %s" % _fmt(fabs(v1 - v2), 8))
    check("neither equals 4", (not close(v1, 4, mpf('1e-6')))
          and (not close(v2, 4, mpf('1e-6'))))


# --------------------------------------------------------------------------
# 5. Borges q-power vs Construction A's M_q (the "second strip")
# --------------------------------------------------------------------------

def test_second_strip_analogue():
    print("\n=== 5. second strip: Borges q-power vs Construction A M_q ===")
    a = mpf(3)
    for q in ('0.25', '0.5', '0.75'):
        q = mpf(q)
        # Borges: ln_q(x^{(x)n}) = n ln_q(x); Construction A: Phi(M) = b Phi(a)
        bq = F.q_power(q, a, mpf(2))
        check("Borges q-power satisfies ln_q(x^(x)n) = n ln_q(x), q=%s" % _fmt(q, 4),
              close(F.ln_q(q, bq), 2 * F.ln_q(q, a), mpf('1e-15')))
        mq = F.M_q(q, a, mpf(2))
        check("Construction A M_q satisfies Phi(M) = b Phi(a), q=%s" % _fmt(q, 4),
              close(F.phi(q, mq), 2 * F.phi(q, a), mpf('1e-15')))
    print("    Both strips exist in both frameworks; the endpoints differ:")
    print("      Borges  q-power:  q=0 -> n x - (n-1),  q=1 -> x^n")
    print("      Constr. A M_q  :  q=0 -> a b,          q=1 -> a^b")
    check("Borges q-power at q=0 is n x - (n-1), not a*b",
          close(F.q_power(mpf('1e-12'), mpf(3), mpf(2)), 2 * mpf(3) - 1, mpf('1e-6')),
          "got %s (a*b would be 6)" % _fmt(F.q_power(mpf('1e-12'), mpf(3), mpf(2))))
    check("Construction A M_q at q->0 is a*b",
          close(F.M_q(mpf('1e-9'), mpf(3), mpf(2)), mpf(6), mpf('1e-6')))


# --------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("Deformed-arithmetic family comparison  (card c88e0d9b)")
    print("mpmath dps =", mp.dps)
    print("=" * 78)
    test_endpoints()
    test_associativity()
    test_commutativity()
    test_identity()
    test_locus_construction_A()
    test_locus_other_families()
    test_locus_mechanism()
    test_urban_scheme_dependence()
    test_second_strip_analogue()
    print("\n" + "=" * 78)
    if FAIL:
        print("FAILURES (%d):" % len(FAIL))
        for f in FAIL:
            print("  -", f)
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
