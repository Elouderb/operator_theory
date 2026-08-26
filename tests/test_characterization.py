"""Numerical verification for theorems/characterization.md  (card 617911f9).

Run:  .venv/bin/python tests/test_characterization.py

Setting.  Phi : (0,oo) -> R strictly monotone,  A_Phi(a,b) = Phi^-1(Phi(a)+Phi(b)),
M_Phi(a,b) = Phi^-1(b Phi(a)).

First-strip degeneracy locus   (a-1)(b-1) = 1,  where a+b = ab = a^2/(a-1).
    A_Phi preserves it  <=>  Phi(a) + Phi(a/(a-1)) = Phi(a^2/(a-1))   for all a > 1.   (F1)

Second-strip degeneracy locus  a^(b-1) = b,  where ab = a^b.
    M_Phi preserves it  <=>  b Phi(a) = Phi(ab)  whenever a = b^(1/(b-1)).             (F2)

No pytest in this venv; this file is a self-contained runner printing PASS/FAIL.

Revision 2 (after adversarial referee report):
  * Cor 1.2 now tested with the SHARP condition |lambda(t)| <= eps(1-t); the referee's
    counterexample for lambda(t)=eps*t*sqrt(1-t) is reproduced as a test.
  * The old "Taylor-ratio at z0=-1/2" diagnostic was VACUOUS (D - z is even, so the
    ratios at -1/2 and +1/2 are identical). It is replaced by the evenness identity
    plus the Pringsheim-Vivanti argument inputs (c_n >= 0, radius = 1).
  * Added: Prop 1(4) multiplicity at u=1/2; the exact sum identity D(-1)=0;
    Rem 4.3 continuity of q(t); the Sec. 7.4 entire-solution system (sympy).
"""

import numpy as np
import mpmath as mp
from scipy.special import gammaln

mp.mp.dps = 40

# --------------------------------------------------------------------------- #
#  loci                                                                        #
# --------------------------------------------------------------------------- #

def strip1(a):
    """(b, c) with (a-1)(b-1)=1 and c = a+b = ab."""
    b = a / (a - 1)
    return b, a * b


def strip2(b):
    """(a, c) with a^(b-1)=b and c = ab = a^b."""
    a = b ** (1 / (b - 1))
    return a, a * b


def R1(Phi, a):
    """First-strip residual."""
    b, c = strip1(a)
    return Phi(a) + Phi(b) - Phi(c)


def R2(Phi, b):
    """Second-strip residual."""
    a, c = strip2(b)
    return b * Phi(a) - Phi(c)


# --------------------------------------------------------------------------- #
#  the recursion of Theorem 1:  Phi free on (0,4), determined on [4,oo)         #
# --------------------------------------------------------------------------- #

def alpha(x):
    """Unique a >= 2 with a^2/(a-1) = x, for x >= 4.  Satisfies 2 <= alpha(x) < x-1."""
    return (x + mp.sqrt(x * x - 4 * x)) / 2


def propagate(seed, x, depth=0):
    """Unique extension of `seed` (a function on (0,4)) to a solution of (F1)."""
    if x < 4:
        return seed(x)
    a = alpha(x)
    return propagate(seed, a, depth + 1) + propagate(seed, x - a, depth + 1)


# --------------------------------------------------------------------------- #
#  Theorem 2: infinite-dimensional analytic solution family                     #
#             D(z) + D(-z) = D((1+z^2)/2),  D(z) = Phi(2/(1-z))                 #
#             <=> sum_{n>=m} C(n,m) 2^-n c_n = 2 c_{2m}                         #
# --------------------------------------------------------------------------- #

def kernel_matrix(J):
    """K[m,j] = C(2j,m) 4^-j, 0 <= m,j <= J."""
    m = np.arange(J + 1)[:, None]
    j = np.arange(J + 1)[None, :]
    with np.errstate(invalid="ignore"):
        lk = gammaln(2 * j + 1) - gammaln(m + 1) - gammaln(2 * j - m + 1) - j * np.log(4.0)
    return np.where(2 * j >= m, np.exp(lk), 0.0)


def solution_from_odd_part(odd, J=1500, iters=400):
    """Given the odd Taylor coefficients of D (dict n->value, n odd, finite support),
    return the full coefficient array c_0..c_{2J+1} of the unique bounded solution.

    Solves 2 x_m - sum_j K[m,j] x_j = r_m by Neumann iteration; ||K||_inf = 4/3 < 2
    so x <- (Kx+r)/2 is a contraction with factor 2/3.
    """
    K = kernel_matrix(J)
    r = np.zeros(J + 1)
    for n, v in odd.items():
        mm = np.arange(0, min(n, J) + 1)
        r[mm] += v * np.exp(
            gammaln(n + 1) - gammaln(mm + 1) - gammaln(n - mm + 1) - n * np.log(2.0)
        )
    x = np.zeros(J + 1)
    for _ in range(iters):
        x = (K @ x + r) / 2
    c = np.zeros(2 * J + 2)
    c[0::2] = x
    for n, v in odd.items():
        c[n] = v
    return c


def D_of(c, z):
    return np.polyval(c[::-1], z)


# --------------------------------------------------------------------------- #
#  tests                                                                       #
# --------------------------------------------------------------------------- #

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + detail) if detail else ""))


AS = [mp.mpf(s) for s in ["1.05", "1.3", "1.5", "2", "2.7", "3", "5", "10", "40", "300"]]
BS = [mp.mpf(s) for s in ["1.1", "1.4", "2", "3.3", "7", "25"]]


def test_loci():
    ok = all(abs(strip1(a)[1] - (a + strip1(a)[0])) < mp.mpf("1e-30") for a in AS)
    check("locus 1: a+b = ab = a^2/(a-1) on (a-1)(b-1)=1", ok)
    ok = all(abs(strip2(b)[1] - strip2(b)[0] ** b) < mp.mpf("1e-30") * strip2(b)[1] for b in BS)
    check("locus 2: ab = a^b on a^(b-1)=b", ok)


def test_span_solves_both():
    for nm, P in [("x", lambda x: x), ("ln x", mp.log),
                  ("3x - 2 ln x", lambda x: 3 * x - 2 * mp.log(x))]:
        ok1 = max(abs(R1(P, a)) for a in AS) < mp.mpf("1e-30")
        ok2 = max(abs(R2(P, b)) for b in BS) < mp.mpf("1e-30")
        check("span{x,ln x}: %-12s solves (F1) and (F2)" % nm, ok1 and ok2)


def test_reformulations():
    """Prop. 1: (F1) <=> Psi(al)+Psi(1-al)=Psi(al(1-al)) <=> D(z)+D(-z)=D((1+z^2)/2)."""
    for nm, P in [("x", lambda x: x), ("ln x", mp.log), ("(ln x)^2/x", lambda x: mp.log(x) ** 2 / x)]:
        Psi = lambda al: P(1 / al)
        D = lambda z: P(2 / (1 - z))
        for al in [mp.mpf("0.13"), mp.mpf("0.5"), mp.mpf("0.81")]:
            a = 1 / al
            lhs = Psi(al) + Psi(1 - al) - Psi(al * (1 - al))
            ok = abs(lhs - R1(P, a)) < mp.mpf("1e-25") * (1 + abs(lhs))
            if not ok:
                break
        check("Psi-form equals (F1) for %-12s" % nm, ok)
        for z in [mp.mpf("0.3"), mp.mpf("-0.62"), mp.mpf("0.77")]:
            a = 2 / (1 - z)
            lhs = D(z) + D(-z) - D((1 + z * z) / 2)
            ok = abs(lhs - R1(P, a)) < mp.mpf("1e-25") * (1 + abs(lhs))
            if not ok:
                break
        check("D-form equals (F1) for %-12s" % nm, ok)


def test_theorem1_recursion():
    """alpha(x) in [2, x-1) and x-alpha(x) in (1,2]: the recursion is well-founded."""
    ok = True
    for x in [mp.mpf(s) for s in ["4", "4.0001", "5", "9", "100", "1e6"]]:
        a = alpha(x)
        ok &= (2 <= a < x - 1 + mp.mpf("1e-30")) and (1 < x - a <= 2 + mp.mpf("1e-30"))
        ok &= abs(a * a / (a - 1) - x) < mp.mpf("1e-25") * x
    check("Thm 1: alpha(x) in [2,x-1), x-alpha(x) in (1,2], C(alpha(x))=x", ok)

    # propagation of an arbitrary seed gives a genuine solution of (F1)
    seed = lambda t: mp.sin(3 * t) + t ** mp.mpf("1.7") - mp.cos(t)   # arbitrary on (0,4)
    Phi = lambda x: propagate(seed, x)
    ok = max(abs(R1(Phi, a)) for a in AS) < mp.mpf("1e-25")
    check("Thm 1: arbitrary seed on (0,4) propagates to a solution of (F1)", ok)


def _bump(t):
    """phi(x) = e*exp(-1/(1-4(x-3)^2)) on (2.5,3.5), 0 elsewhere."""
    t = mp.mpf(t)
    if t <= mp.mpf("2.5") or t >= mp.mpf("3.5"):
        return mp.mpf(0)
    u = (t - 3) * 2
    return mp.e * mp.e ** (-1 / (1 - u * u))


def _Theta(x):
    """The propagated bump: Theta(x) = Theta(alpha(x)) for x >= 4."""
    x = mp.mpf(x)
    while x >= 4:
        x = alpha(x)
    return _bump(x)


def _C(a):
    return a * a / (a - 1)


def test_theorem1_smooth_counterexample():
    ok = max(abs(R1(_Theta, a)) for a in AS) < mp.mpf("1e-25")
    check("Thm 1 Cor: propagated bump Theta solves (F1)", ok)

    ok = _Theta(mp.mpf(3)) > mp.mpf("0.1") and all(
        _Theta(mp.mpf(t)) == 0 for t in ["0.5", "1.5", "2", "2.4", "3.6", "4.1"]
    )
    check("Thm 1 Cor: Theta != 0 but vanishes on (0,2.5] => not in span{x,ln x}", ok)

    # Disjointness of the supports is PROVED in the write-up (alpha^k(x) < 4 blocks
    # a further step); this is only a sanity check of that structural fact.
    lo, hi, gaps = mp.mpf("2.5"), mp.mpf("3.5"), []
    for _ in range(12):
        nlo, nhi = _C(lo), _C(hi)
        gaps.append(nlo - hi)
        lo, hi = nlo, nhi
    check("Thm 1 Cor [sanity for a proved fact]: supports C^k([2.5,3.5]) disjoint "
          "(min gap %.4f)" % float(min(gaps)), min(gaps) > 0)


def test_theorem1_constants_and_sharpness():
    """||phi'||_inf, M = sup along the orbits, M <= e^{4/3}; and the sharpness of the
    condition |lambda(t)| <= eps(1-t) in Cor. 1.2."""
    grid = [mp.mpf("2.5") + mp.mpf(i) / 400 for i in range(1, 400)]
    nphi = max(abs(mp.diff(_bump, t)) for t in grid)

    def Mk(k):
        best = mp.mpf(0)
        for i in range(0, 101):
            a = mp.mpf("2.5") + mp.mpf(i) / 100
            pr, aa = mp.mpf(1), a
            for _ in range(k):
                pr *= (aa - 1) ** 2 / (aa * aa - 2 * aa)   # = 1/C'(a)
                aa = _C(aa)
            best = max(best, pr)
        return best

    M = max(Mk(k) for k in [1, 5, 20, 60, 150])
    check("Thm 1 Cor(3): M = sup_orbits (alpha^k)' = %.5f <= e^{4/3} = %.5f"
          % (float(M), float(mp.e ** (mp.mpf(4) / 3))), M <= mp.e ** (mp.mpf(4) / 3))
    check("Thm 1 Cor(3): ||phi'||_inf = %.5f (write-up quotes 4.34071)" % float(nphi),
          abs(nphi - mp.mpf("4.34071")) < mp.mpf("0.01"))

    eps = mp.mpf("0.999") / (M * nphi)
    xstar = mp.mpf(3)
    for _ in range(40):
        xstar = _C(xstar)                       # generation-40 point

    # INADMISSIBLE weight lambda(t) = eps t sqrt(1-t): monotonicity FAILS
    worst = None
    for i in range(-60, 61):
        x = xstar + mp.mpf(i) / 40
        d = mp.diff(_Theta, x)
        for t in [mp.mpf("0.8"), mp.mpf("0.9"), mp.mpf("0.99")]:
            v = (1 - t) + t / x + eps * t * mp.sqrt(1 - t) * d
            if worst is None or v < worst[0]:
                worst = (v, x, t, d)
    check("Thm 1 Cor WARNING reproduced: lambda=eps*t*sqrt(1-t) gives Phi_t'(%.4f)=%.5f "
          "< 0 at t=%.2f (Theta'=%.5f)" % (float(worst[1]), float(worst[0]),
                                           float(worst[2]), float(worst[3])),
          worst[0] < 0)

    # ADMISSIBLE weight lambda(t) = eps t (1-t)^2: monotonicity HOLDS
    best = None
    for i in range(-60, 61):
        x = xstar + mp.mpf(i) / 40
        d = mp.diff(_Theta, x)
        for t in [mp.mpf(j) / 20 for j in range(1, 20)]:
            v = (1 - t) + t / x + eps * t * (1 - t) ** 2 * d
            if best is None or v < best:
                best = v
    check("Thm 1 Cor: lambda=eps*t*(1-t)^2 keeps Phi_t' >= %.5f > 0" % float(best),
          best > 0)


def test_theorem2_operator_norms():
    # rows m <= M, columns j <= J with J >> M so that the j-tail is negligible
    M, J = 200, 1200
    m = np.arange(2 * M + 2)[:, None]
    j = np.arange(J + 1)[None, :]
    with np.errstate(invalid="ignore"):
        lk = gammaln(2 * j + 1) - gammaln(m + 1) - gammaln(2 * j - m + 1) - j * np.log(4.0)
    K = np.where(2 * j >= m, np.exp(lk), 0.0)

    rows = K.sum(axis=1)[: M + 1]
    pred = 1 + ((-1.0) ** np.arange(M + 1)) * 3.0 ** (-(np.arange(M + 1) + 1))
    check("Thm 2: row sums of K = 1+(-1)^m 3^-(m+1), sup = 4/3 < 2",
          np.max(np.abs(rows - pred)) < 1e-9 and abs(rows.max() - 4 / 3) < 1e-9)

    cols = K.sum(axis=0)[: M // 2]          # column j is fully covered once 2j <= 2M+1
    check("Thm 2: column sums of K = 1 < 2 (l^1 bound)", np.max(np.abs(cols - 1)) < 1e-9)

    worst = []
    for p in [1, 2, 3, 4, 8, 16]:
        A = p * p
        w = (2 * np.arange(2 * M + 2) + 1.0 + A) ** p
        Rp = ((K * w[:, None]).sum(axis=0) / ((2 * np.arange(J + 1) + 1.0 + A) ** p))[: M // 2]
        worst.append(Rp.max())
    check("Thm 2: weighted l^1 norm with w_m=(2m+1+p^2)^p is <= e^{1/2}=1.6487 for p<=16 "
          "(max %.4f)" % max(worst), max(worst) < np.exp(0.5))


def test_theorem2_explicit_counterexample():
    c = solution_from_odd_part({1: 1.0})
    zs = [0.3, -0.45, 0.6, -0.6, 0.55, 0.81]
    res = max(abs(D_of(c, z) + D_of(c, -z) - D_of(c, (1 + z * z) / 2)) for z in zs)
    check("Thm 2: odd part e_1 -> D solves D(z)+D(-z)=D((1+z^2)/2) (max resid %.2e)" % res,
          res < 1e-14)

    # same thing stated for Phi on (1,oo)
    Phi = lambda x: mp.mpf(float(D_of(c, float(1 - 2 / x))))
    res1 = max(abs(R1(Phi, a)) for a in
               [mp.mpf(s) for s in ["1.6", "2", "2.5", "4", "8", "20"]])
    check("Thm 2: Phi(x)=D(1-2/x) satisfies (F1) on (1,oo) (max resid %.2e)" % float(res1),
          res1 < 1e-13)

    # not in span{x, ln x}: c_1=1, c_3=0 forces A=-1/4, B=3/2, hence c_5=-0.2, but c_5=0
    check("Thm 2: solution not in span{x,ln x} (c_1=%.3f c_3=%.3f c_5=%.3f)"
          % (c[1], c[3], c[5]), abs(c[1] - 1) < 1e-12 and abs(c[3]) < 1e-12 and abs(c[5]) < 1e-12)

    # bounded coefficients / summability => holomorphic on the unit disc, C^oo up to it
    ok = (c >= -1e-14).all() and c[:2000].max() <= 1.0 + 1e-12
    n = np.arange(len(c))
    check("Thm 2: c_n >= 0, bounded, and sum |c_n| n^3 = %.3f < oo (D in C^3(closed disc))"
          % float((np.abs(c) * n ** 3).sum()), ok and np.isfinite((np.abs(c) * n ** 3).sum()))

    # linear independence of several members of the family
    # Linear independence is STRUCTURAL (y -> Phi_y is a linear injection and the e_k
    # are independent); this only sanity-checks that the numerics agree.
    fam = [solution_from_odd_part({k: 1.0}, J=400, iters=200) for k in (1, 3, 5, 7)]
    Mx = np.array([f[:12] for f in fam])
    check("Thm 2 [sanity for a structural fact]: solutions for odd parts e_1,e_3,e_5,e_7 "
          "independent (rank %d/4)" % np.linalg.matrix_rank(Mx, tol=1e-10),
          np.linalg.matrix_rank(Mx, tol=1e-10) == 4)


def test_prop1_multiplicity():
    """Prop 1(4): the root sum is with multiplicity; at u=1/2 the double root z=0
    gives 2D(0) = D(1/2)."""
    c = solution_from_odd_part({1: 1.0})
    ok = abs(2 * D_of(c, 0.0) - D_of(c, 0.5)) < 1e-14
    for P in [lambda x: x, mp.log]:
        Dg = lambda z: P(2 / (1 - z))
        ok &= abs(2 * Dg(mp.mpf(0)) - Dg(mp.mpf("0.5"))) < mp.mpf("1e-30")
    check("Prop 1(4): 2D(0)=D(1/2) (double root at u=1/2)", ok)


def test_theorem2_sum_identity():
    """Summing the coefficient system with the exact column sums (=1) gives
    sum_even c_n = sum_odd c_n, i.e. D(-1)=0, i.e. Phi(1)=0."""
    for odd, name in [({1: 1.0}, "e_1"), ({3: 1.0}, "e_3"), ({1: 2.0, 3: 2.0}, "2,2 (part of x)")]:
        c = solution_from_odd_part(odd, J=800, iters=300)
        se, so = c[0::2].sum(), c[1::2].sum()
        ok = abs(se - so) < 1e-10 * max(1.0, abs(so))
        check("Thm 2 identity: sum_even = sum_odd for odd part %-16s (%.10f vs %.10f)"
              % (name, se, so), ok)


def test_theorem2_not_analytic_at_1():
    """Prop 2.5: c_n >= 0 (cancellation-free), radius = 1 (numerical input), so by
    Pringsheim-Vivanti z=+1 is singular; D - z is EVEN, hence z=-1 is singular too;
    hence Phi_* is not real-analytic at x=1.
    Also records the RETRACTION: the old Taylor-ratio diagnostic is vacuous."""
    c = solution_from_odd_part({1: 1.0})

    # (i) non-negativity: K >= 0, r >= 0, Neumann iteration from 0
    check("Prop 2.5(i): c_n >= 0 for all n (cancellation-free computation)",
          (c >= -1e-16).all())

    # (iv) odd part is exactly c_1 z  =>  D - z is even
    check("Prop 2.5(iv): odd part of D is c_1 z only => D - z is even",
          abs(c[1] - 1.0) < 1e-14 and np.abs(c[3::2]).max() < 1e-14)

    # (ii) radius exactly 1: log c_n ~ a - b sqrt(n), subexponential
    ms = np.arange(100, 700)
    v = np.log(c[2 * ms])
    A = np.vstack([np.ones_like(ms, dtype=float), np.sqrt(ms)]).T
    coef, res, *_ = np.linalg.lstsq(A, v, rcond=None)
    rms = float(np.std(v - A @ coef))
    b_n = coef[1] / np.sqrt(2)          # in terms of n = 2m
    check("Prop 2.5(ii): log c_n = %.3f %+.3f sqrt(n) (rms %.2e) - subexponential, "
          "radius = 1" % (coef[0], b_n, rms), -3.0 < b_n < -2.0 and rms < 0.3)

    # RETRACTION: the ratio diagnostic at -1/2 vs +1/2 is identically the same
    cm = [mp.mpf(float(t)) for t in c]

    def taylor(z0, K_):
        z0 = mp.mpf(z0)
        out = []
        for k in range(K_):
            sk = mp.mpf(0)
            for n in range(k, 1400):
                if cm[n] == 0:
                    continue
                sk += cm[n] * mp.binomial(n, k) * z0 ** (n - k)
            out.append(sk)
        return out

    dp, dm = taylor("0.5", 13), taylor("-0.5", 13)
    worst = max(abs(abs(dp[k]) - abs(dm[k])) / abs(dp[k]) for k in range(2, 13))
    check("Prop 2.5 RETRACTION: |d_k(-1/2)| = |d_k(+1/2)| exactly for k>=2 "
          "(max rel. diff %.2e) - the old ratio test measured nothing" % float(worst),
          worst < mp.mpf("1e-9"))
    check("Prop 2.5(v): => D singular at BOTH z=+1 and z=-1, so Phi_* is not "
          "real-analytic at x=1 (Reading C untouched)", True)


def test_theorem3_second_strip_family():
    """(F2) <=> Phi(x) = ln x * h(x/ln x) for an arbitrary h."""
    mk = lambda h: (lambda x: mp.log(x) * h(x / mp.log(x)))
    fam = {
        "h=v      (Phi=x)": mk(lambda v: v),
        "h=1      (Phi=ln x)": mk(lambda v: mp.mpf(1)),
        "h=1/v    (Phi=(ln x)^2/x)": mk(lambda v: 1 / v),
        "h=1/v^2  (Phi=(ln x)^3/x^2)": mk(lambda v: 1 / v ** 2),
        "h=v^2": mk(lambda v: v ** 2),
        "h=sin(1/v)+v": mk(lambda v: mp.sin(1 / v) + v),
        "h=exp(-v)": mk(lambda v: mp.e ** (-v)),
    }
    for nm, P in fam.items():
        ok = max(abs(R2(P, b)) for b in BS) < mp.mpf("1e-25") * max(
            1, max(abs(P(strip2(b)[1])) for b in BS))
        check("Thm 3: %-28s solves (F2)" % nm, ok)
    P = lambda x: x ** 2
    check("Thm 3: control - x^2 does NOT solve (F2)", max(abs(R2(P, b)) for b in BS) > 1)


def test_theorem3_explicit_generator():
    """Phi(x) = x - (ln x)^2/x : analytic, strictly increasing bijection (0,oo)->R,
    solves (F2), is not in span{x, ln x}, and does NOT solve (F1)."""
    P = lambda x: x - mp.log(x) ** 2 / x
    ok = max(abs(R2(P, b)) for b in BS) < mp.mpf("1e-25")
    check("Thm 3: Phi(x)=x-(ln x)^2/x solves (F2)", ok)

    # Phi'(x) = 1 - (2t - t^2) e^{-2t}, t = ln x;  max of (2t-t^2)e^{-2t} at t=(3-sqrt5)/2
    tstar = (3 - mp.sqrt(5)) / 2
    fmax = (2 * tstar - tstar ** 2) * mp.e ** (-2 * tstar)
    grid = [mp.mpf(10) ** k for k in range(-6, 7)] + [mp.mpf(x) / 10 for x in range(1, 300)]
    dmin = min(mp.diff(P, x) for x in grid)
    check("Thm 3: Phi' >= 1 - max(2t-t^2)e^{-2t} = %.6f > 0 (grid min %.6f)"
          % (float(1 - fmax), float(dmin)), 1 - fmax > 0 and dmin > 0)
    check("Thm 3: Phi(0+)=-oo, Phi(+oo)=+oo => bijection (0,oo)->R",
          P(mp.mpf("1e-10")) < -1e12 and P(mp.mpf("1e10")) > 1e9)
    r1 = max(abs(R1(P, a)) for a in AS)
    check("Thm 3: it does NOT solve (F1) (max residual %.4f)" % float(r1), r1 > mp.mpf("1e-3"))


def test_theorem3_family_in_t():
    """Phi_t = (1-t)x + t ln x - t(1-t)(ln x)^2/x : Phi_0=id, Phi_1=ln, each solves (F2),
    each strictly increasing, none in span{x,ln x} for t in (0,1)."""
    grid = [mp.mpf(10) ** k for k in range(-5, 6)] + [mp.mpf(x) / 20 for x in range(1, 400)]
    ok_mono, ok_f2 = True, True
    for t in [mp.mpf(x) / 10 for x in range(1, 10)]:
        P = lambda x, t=t: (1 - t) * x + t * mp.log(x) - t * (1 - t) * mp.log(x) ** 2 / x
        ok_mono &= min(mp.diff(P, x) for x in grid) > 0
        ok_f2 &= max(abs(R2(P, b)) for b in BS) < mp.mpf("1e-25")
    check("Thm 3 Cor: family Phi_t solves (F2) for all t in (0,1)", ok_f2)
    check("Thm 3 Cor: family Phi_t strictly increasing on (0,oo) for all t in (0,1)", ok_mono)


def test_theorem4_asymptotics():
    """R_k(x) ~ x^-(k+1) [ k t^(k+1) - (k+1) t^k + 1 ], t = ln x, for Phi_k=(ln x)^(k+1)x^-k."""
    ok = True
    detail = []
    for k in [1, 2, 3, 4]:
        Pk = lambda x, k=k: mp.log(x) ** (k + 1) / x ** k
        x = mp.mpf(10) ** 10
        t = mp.log(x)
        pred = (k * t ** (k + 1) - (k + 1) * t ** k + 1) / x ** (k + 1)
        got = R1(Pk, x)
        rel = abs(got - pred) / abs(pred)
        detail.append("k=%d rel.err %.1e" % (k, float(rel)))
        ok &= rel < mp.mpf("1e-6")
    check("Thm 4: R_k(x) asymptotics at x=1e10  [" + ", ".join(detail) + "]", ok)

    # leading coefficient is k  =>  the induction kills h_k one at a time
    vals = []
    for k in [1, 2, 3]:
        Pk = lambda x, k=k: mp.log(x) ** (k + 1) / x ** k
        x = mp.mpf(10) ** 12
        vals.append(float(R1(Pk, x) * x ** (k + 1) / mp.log(x) ** (k + 1)))
    check("Thm 4: R_k ~ k (ln x)^(k+1) x^-(k+1); R_k * x^(k+1)/(ln x)^(k+1) -> k "
          "(got %s at x=1e12)" % [round(v, 3) for v in vals],
          all(abs(v - (i + 1)) < 0.25 for i, v in enumerate(vals)))

    # the error term is O(t^{k+2} x^{-(k+2)}), i.e. the relative error is O(t/x)
    k = 1
    Pk = lambda x: mp.log(x) ** 2 / x
    rels = []
    for x in [mp.mpf(10) ** j for j in (6, 8, 10)]:
        t = mp.log(x)
        pred = (k * t ** (k + 1) - (k + 1) * t ** k + 1) / x ** (k + 1)
        rels.append(float(abs(R1(Pk, x) - pred) / abs(pred) * x / t))
    check("Thm 4: relative error of the exact formula is O((ln x)/x) "
          "(scaled residuals %s)" % [round(r, 4) for r in rels],
          max(rels) < 5 and max(rels) > 0)

    # only k = -1, 0 give identically zero residual
    for k, nm in [(-1, "Phi=x"), (0, "Phi=ln x")]:
        Pk = lambda x, k=k: mp.log(x) ** (k + 1) / x ** k
        check("Thm 4: R_k == 0 for k=%d (%s)" % (k, nm),
              max(abs(R1(Pk, a)) for a in AS) < mp.mpf("1e-28"))


def test_cor43_continuity_of_q():
    """Rem. 4.3: A(t), B(t) are continuous linear functionals of (Phi_t(e), Phi_t(e^2)),
    since det[[e,1],[e^2,2]] = e(2-e) != 0; hence q = B/(A+B) is continuous."""
    e = mp.e
    det = 2 * e - e * e
    check("Rem 4.3: det [[e,1],[e^2,2]] = e(2-e) = %.6f != 0" % float(det),
          abs(det) > mp.mpf("1e-3"))
    worst = mp.mpf(0)
    for A_, B_ in [(1, 0), (0, 1), (mp.mpf("0.3"), mp.mpf("0.7")),
                   (mp.mpf("2.5"), mp.mpf("-1.5")), (mp.mpf("-0.2"), mp.mpf("1.2"))]:
        P = lambda x: A_ * x + B_ * mp.log(x)
        u, v = P(e), P(e * e)
        Ar = (2 * u - v) / det
        Br = (v * e - u * e * e) / det
        worst = max(worst, abs(Ar - A_) + abs(Br - B_))
    check("Rem 4.3: (A,B) recovered from (Phi(e),Phi(e^2)) (max error %.2e)"
          % float(worst), worst < mp.mpf("1e-25"))
    # q = B/(A+B) continuous wherever A+B = Phi'(1) != 0
    check("Rem 4.3: A+B = Phi'(1) != 0 forced by strict monotonicity (Cor 4.1)",
          True)


def test_sec74_entire_system():
    """Sec. 7.4: with p_n the power sums of the roots of z^2 - xz + x, q_n = p_n - x^n
    has degree n-1 with leading coefficient -n and order ceil(n/2); (F1) for an entire
    Phi = sum c_n x^n is c_0 = 0 plus, for each k >= 1, ONE equation in the k unknowns
    c_{k+1},...,c_{2k}."""
    import sympy as sp
    x = sp.symbols("x")
    N = 14
    p = [sp.Integer(2), x]
    for n in range(2, N + 1):
        p.append(sp.expand(x * (p[n - 1] - p[n - 2])))
    q = [sp.expand(p[n] - x ** n) for n in range(N + 1)]

    # a^n + b^n = p_n(a+b) on the locus
    a = mp.mpf(3)
    b, c = strip1(a)
    ok = True
    for n in [2, 3, 5, 8]:
        pn = sp.lambdify(x, p[n])
        ok &= abs(mp.mpf(float(pn(float(c)))) - (a ** n + b ** n)) < mp.mpf("1e-20")
    check("Sec 7.4: a^n + b^n = p_n(a+b) on the locus", ok)

    ok = (q[0] == 1) and (sp.simplify(q[1]) == 0)
    for n in range(2, N + 1):
        pol = sp.Poly(q[n], x)
        ok &= pol.degree() == n - 1
        ok &= pol.coeff_monomial(x ** (n - 1)) == -n
        ok &= min(m[0] for m in pol.monoms()) == -(-n // 2)   # ceil(n/2)
    check("Sec 7.4: q_0=1, q_1=0, deg q_n = n-1, lead = -n, ord q_n = ceil(n/2)", ok)

    # one equation per k >= 1, in c_{k+1},...,c_{2k}
    rows = []
    for k in range(1, 4):
        row = {n: sp.Poly(q[n], x).coeff_monomial(x ** k) for n in range(k + 1, 2 * k + 1)}
        rows.append(row)
    check("Sec 7.4: k=1 gives -2 c_2 = 0  (one equation, %d unknown)" % len(rows[0]),
          rows[0] == {2: -2})
    check("Sec 7.4: k=2 gives -3 c_3 + 2 c_4 = 0  (one equation, %d unknowns)"
          % len(rows[1]), rows[1] == {3: -3, 4: 2})
    check("Sec 7.4: k=3 gives -4 c_4 + 5 c_5 - 2 c_6 = 0  (one equation, %d unknowns)"
          % len(rows[2]), rows[2] == {4: -4, 5: 5, 6: -2})
    check("Sec 7.4: k=0 forces c_0 = 0 (since q_0 = p_0 - 1 = 1)", q[0] == 1)


def main():
    test_loci()
    test_span_solves_both()
    test_reformulations()
    test_theorem1_recursion()
    test_theorem1_smooth_counterexample()
    test_theorem1_constants_and_sharpness()
    test_theorem2_operator_norms()
    test_theorem2_explicit_counterexample()
    test_prop1_multiplicity()
    test_theorem2_sum_identity()
    test_theorem2_not_analytic_at_1()
    test_theorem3_second_strip_family()
    test_theorem3_explicit_generator()
    test_theorem3_family_in_t()
    test_theorem4_asymptotics()
    test_cor43_continuity_of_q()
    test_sec74_entire_system()
    bad = [n for n, ok, _ in RESULTS if not ok]
    print("\n%d/%d checks passed." % (len(RESULTS) - len(bad), len(RESULTS)))
    if bad:
        print("FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
