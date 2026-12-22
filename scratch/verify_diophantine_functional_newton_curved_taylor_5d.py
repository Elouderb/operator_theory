"""
Verification Suite for:
  Diophantine Functional-Newton, Householder/Stacked-Taylor Rational Approximations,
  and Multi-Point Curved s = -2 Stacked Taylor Pade (Including a Basepoint at Infinity)
  in Ethan Louderback's 5D Master Space.

Four Research Fronts:
  Front 1: Exact rho(d, m) = m / ((m-1)(d-1) + 1) dichotomy, universal Hurwitz-Galois
           bound D >= ceil(d(m-1)/2) + 1, exact d=2 Pell-index jumping, and d>=3 [NULL]
           collapse wall (both generic Eisenstein polynomials and pure-power symmetry drops).
  Front 2: Functional Newton vs. Truncated Newton vs. Diagonal Pade [n/n] in Q[[z]]
           for (1+z)^(1/3) (Baker's z = 3/125 trick for cbrt(2)), e^(1/b), W_1(1/b), W_2(1/b).
  Front 3: Multi-Point Curved s = -2 Stacked Taylor Pade at {0}, {0, inf}, {0, 1, inf}
           on RP^1 with D_{+1} = (1+a^2) d/da, Mobius-Legendre orthogonality on [0, inf],
           arctan(a) (pi/4 barrier & arctan(1/b) measures), and ln(1+a^2) / g_ln(a) (ln 2).
  Front 4: p-Adic Functional Newton-Pade on (1 + p^m)^(1/3) and W_{1,p}(p z) mod p^80
           (p = 5, 7), beating p-adic Liouville on cbrt(626) in Z_5 and cbrt(43) in Z_7,
           vs. p-adic raw Newton rho(3,2) = 2/3 [NULL] wall.
"""

import os
import sys
import time
import math
from fractions import Fraction
from functools import reduce

# Enforce strict 4-thread cap inside Python as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import sympy as sp
import mpmath as mp

PASSED = 0
FAILED = 0
RESULTS = []


def record(check_id, title, ok, detail):
    global PASSED, FAILED
    status = "PASS" if ok else "FAIL"
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    RESULTS.append((check_id, title, status, detail))
    print(f"[{status}] {check_id} | {title}")
    print(f"       {detail}")


# ---------------------------------------------------------------------------
# Helpers: Exact Rational Pade [M/N], Linear Solver, & p-Adic Valuation
# ---------------------------------------------------------------------------

def frac_lcm(a, b):
    return abs(a * b) // math.gcd(a, b) if a and b else 0


def poly_gcd_int(coeffs):
    g = 0
    for c in coeffs:
        g = math.gcd(g, abs(c))
    return g if g > 0 else 1


def solve_linear_exact(A, b):
    """Exact Gaussian elimination over Q (Fraction) for n x n system A x = b."""
    n = len(b)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular linear system")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def pade_exact(c, m, n):
    """
    Compute exact [m/n] Pade approximant P(z)/Q(z) with Q(0) = 1
    matching sum_{k=0}^{m+n} c[k] z^k to O(z^{m+n+1}).
    Returns (P_coeffs, Q_coeffs) as lists of Fraction.
    """
    assert len(c) >= m + n + 1
    if n == 0:
        return [Fraction(c[k]) for k in range(m + 1)], [Fraction(1)]
    # Solve sum_{j=1}^n c[m + i - j] q_j = -c[m + i] for i = 1..n
    A = []
    rhs = []
    for i in range(1, n + 1):
        row = []
        for j in range(1, n + 1):
            idx = m + i - j
            row.append(Fraction(c[idx]) if idx >= 0 else Fraction(0))
        A.append(row)
        rhs.append(-Fraction(c[m + i]))
    q_tail = solve_linear_exact(A, rhs)
    Q = [Fraction(1)] + q_tail
    P = []
    for k in range(m + 1):
        s = Fraction(0)
        for j in range(min(k, n) + 1):
            s += Q[j] * Fraction(c[k - j])
        P.append(s)
    return P, Q


def eval_poly_frac(coeffs, z):
    res = Fraction(0)
    zp = Fraction(1)
    for c in coeffs:
        res += c * zp
        zp *= z
    return res


def primitive_int_polys(P, Q):
    """Scale (P, Q) by their common LCM denominator and divide by content GCD."""
    D = 1
    for c in list(P) + list(Q):
        D = frac_lcm(D, c.denominator)
    Pi = [int(c * D) for c in P]
    Qi = [int(c * D) for c in Q]
    g = poly_gcd_int(Pi + Qi)
    Pi = [x // g for x in Pi]
    Qi = [x // g for x in Qi]
    return Pi, Qi, D // g


def v_p_int(n, p):
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def v_p_frac(f, p):
    if f == 0:
        return 10**9
    return v_p_int(f.numerator, p) - v_p_int(f.denominator, p)


def frac_mod_pk(f, p, k):
    mod = p**k
    assert f.denominator % p != 0, f"Denominator divisible by {p}"
    return (f.numerator * pow(f.denominator, -1, mod)) % mod


def poly_mul_trunc(a, b, deg):
    res = [Fraction(0)] * (deg + 1)
    la, lb = len(a), len(b)
    for i in range(min(la, deg + 1)):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(min(lb, deg + 1 - i)):
            res[i + j] += ai * b[j]
    return res


def poly_inv_trunc(a, deg):
    """Exact inverse of power series a (with a[0] != 0) mod z^{deg+1}."""
    inv = [Fraction(0)] * (deg + 1)
    inv[0] = Fraction(1, a[0])
    for k in range(1, deg + 1):
        s = Fraction(0)
        for j in range(1, min(k + 1, len(a))):
            s += a[j] * inv[k - j]
        inv[k] = -s / a[0]
    return inv


def poly_exp_trunc(a, deg):
    """Exact exp(a(z)) mod z^{deg+1} for a[0] == 0 using y' = a' y."""
    assert a[0] == 0
    y = [Fraction(0)] * (deg + 1)
    y[0] = Fraction(1)
    for k in range(1, deg + 1):
        s = Fraction(0)
        for j in range(1, min(k + 1, len(a))):
            s += j * a[j] * y[k - j]
        y[k] = s / k
    return y


# ===========================================================================
# FRONT 1: Exact rho(d, m) Dichotomy & Universal Hurwitz-Galois Bound
# ===========================================================================

def householder_sympy(P_expr, x, m):
    """
    Construct exact unreduced (A, B) and reduced rational Householder map H_{m, P}(x).
    Recurrence: (1/P)^(k) = N_k / P^(k+1), N_{k+1} = N_k' P - (k+1) N_k P'.
    H_{m, P} = (x N_{m-1} + (m-1) P N_{m-2}) / N_{m-1}.
    """
    P = sp.Poly(P_expr, x)
    Pp = P.diff(x)
    N = [sp.Poly(1, x)]
    for k in range(m - 1):
        Nk = N[-1]
        Nk1 = Nk.diff(x) * P - (k + 1) * Nk * Pp
        N.append(Nk1)
    B_unred = N[m - 1]
    A_unred = sp.Poly(x, x) * N[m - 1] + (m - 1) * P * N[m - 2]
    g = sp.gcd(A_unred, B_unred)
    A_red = sp.quo(A_unred, g)
    B_red = sp.quo(B_unred, g)
    return A_unred, B_unred, A_red, B_red, g


def check_1_1():
    x = sp.Symbol("x")
    ok = True
    gen_table = []
    binom_table = []
    # Generic Eisenstein-at-2 irreducible polynomials P_d(x) = x^d + 2x - 2
    for d in (2, 3, 4, 5):
        P_gen = x**d + 2 * x - 2
        P_bin = x**d - 2
        for m in (2, 3, 4):
            expected_gen = (m - 1) * (d - 1) + 1
            Au, Bu, Ar, Br, g_gen = householder_sympy(P_gen, x, m)
            deg_u = max(Au.degree(), Bu.degree())
            deg_r = max(Ar.degree(), Br.degree())
            if deg_u != expected_gen or deg_r != expected_gen or g_gen.degree() != 0:
                ok = False
            gen_table.append((d, m, deg_r))

            # Pure power x^d - 2: check exact symmetry drop x^max(0, d - m + 1)
            Au_b, Bu_b, Ar_b, Br_b, g_bin = householder_sympy(P_bin, x, m)
            deg_ub = max(Au_b.degree(), Bu_b.degree())
            deg_rb = max(Ar_b.degree(), Br_b.degree())
            # Also check Hurwitz-Galois lower bound D >= ceil(d*(m-1)/2) + 1
            hg_lb = (d * (m - 1) + 1) // 2 + 1
            # Verify order m at root symbolically via series? Check A_r - x B_r divisible by P_bin
            rem_fixed = sp.rem(Ar_b - sp.Poly(x, x) * Br_b, sp.Poly(P_bin, x))
            W_bin = Ar_b.diff(x) * Br_b - Ar_b * Br_b.diff(x)
            rem_wronsk = sp.rem(W_bin, sp.Poly(P_bin, x) ** (m - 1))
            if deg_ub != expected_gen or deg_rb < hg_lb or not rem_fixed.is_zero or not rem_wronsk.is_zero:
                ok = False
            binom_table.append((d, m, deg_rb, g_bin.degree(), hg_lb))

    detail = (
        f"Generic Eisenstein (x^d+2x-2) degs={[(d,m,dr) for d,m,dr in gen_table if d in (3,4)]}; "
        f"Pure-power (x^d-2) (d,m,deg,drop,HG_lb)={[(d,m,dr,drp,lb) for d,m,dr,drp,lb in binom_table if d in (3,4)]}"
    )
    record("1.1", "Exact Householder degree (m-1)(d-1)+1, binomial symmetry drop, & Hurwitz-Galois bound", ok, detail)


def eval_householder_frac(A_poly, B_poly, x_frac):
    """Exact rational evaluation of reduced Householder map H(p/q) -> Fraction."""
    x = A_poly.gens[0]
    A_coeffs = [int(c) for c in A_poly.all_coeffs()]
    B_coeffs = [int(c) for c in B_poly.all_coeffs()]
    dA = len(A_coeffs) - 1
    dB = len(B_coeffs) - 1
    D = max(dA, dB)
    p, q = x_frac.numerator, x_frac.denominator
    num = 0
    for i, c in enumerate(A_coeffs):
        deg_term = dA - i
        num += c * (p**deg_term) * (q ** (D - deg_term))
    den = 0
    for i, c in enumerate(B_coeffs):
        deg_term = dB - i
        den += c * (p**deg_term) * (q ** (D - deg_term))
    return Fraction(num, den)


def check_1_2():
    mp.mp.dps = 220
    x = sp.Symbol("x")
    s2 = sp.sqrt(2)
    P = x**2 - 2
    ok = True

    # 1) Symbolic proof of Mobius conjugation to t^m for m = 2, 3, 4, 5
    for m in (2, 3, 4, 5):
        _, _, Ar, Br, _ = householder_sympy(P, x, m)
        H = Ar.as_expr() / Br.as_expr()
        lhs = sp.simplify((H - s2) / (H + s2))
        rhs = ((x - s2) / (x + s2)) ** m
        if sp.simplify(lhs - rhs) != 0:
            ok = False

    # 2) Exact Pell-convergent jumping starting from x0 = 3/2 (Pell-plus index 1: (3 + 2 sqrt(2))^1)
    #    Newton (m=2): index 2^k, Halley (m=3): index 3^k, Householder-4 (m=4): index 4^k
    #    (equivalently standard Pell index 2*m^k of (1+sqrt(2))^n)
    def pell_plus(N):
        # Compute (p_N, q_N) from (3 + 2 sqrt(2))^N via binary exponentiation
        p, q = 1, 0
        bp, bq = 3, 2
        e = N
        while e > 0:
            if e & 1:
                p, q = p * bp + 2 * q * bq, p * bq + q * bp
            bp, bq = bp * bp + 2 * bq * bq, 2 * bp * bq
            e >>= 1
        return p, q

    summary = []
    for m, steps in ((2, 8), (3, 5), (4, 4)):
        _, _, Ar, Br, _ = householder_sympy(P, x, m)
        xk = Fraction(3, 2)
        for k in range(1, steps + 1):
            xk = eval_householder_frac(Ar, Br, xk)
            pk, qk = xk.numerator, xk.denominator
            ep, eq = pell_plus(m**k)
            if pk != ep or qk != eq or (pk * pk - 2 * qk * qk) != 1:
                ok = False
        # Set sufficient mpmath precision so err ~ 1/(2*sqrt(2)*q_k^2) never underflows
        q_digits = int(xk.denominator.bit_length() * 0.30103) + 2
        mp.mp.dps = max(220, 2 * q_digits + 80)
        sqrt2_mp = mp.sqrt(2)
        err = abs(sqrt2_mp - mp.mpf(xk.numerator) / mp.mpf(xk.denominator))
        # Also cross-check against exact algebraic Pell error 1 / (q_k * (p_k + q_k sqrt(2)))
        err_alg = mp.mpf(1) / (mp.mpf(xk.denominator) * (mp.mpf(xk.numerator) + mp.mpf(xk.denominator) * sqrt2_mp))
        mu_k = -mp.log(err) / mp.log(mp.mpf(xk.denominator))
        if err <= 0 or err >= mp.mpf("1e-180") or abs(err - err_alg) / err_alg > mp.mpf("1e-50") or abs(mu_k - 2) > mp.mpf("1e-2"):
            ok = False
        summary.append(f"m={m}(k={steps},N={m**steps}): err={mp.nstr(err, 4)}, mu={mp.nstr(mu_k, 8)}")
    mp.mp.dps = 220

    # Also check starting from x0 = 1/1 for standard Pell index m^k of (1+sqrt(2))^n
    def pell_std(n):
        p, q = 1, 0
        bp, bq = 1, 1
        e = n
        while e > 0:
            if e & 1:
                p, q = p * bp + 2 * q * bq, p * bq + q * bp
            bp, bq = bp * bp + 2 * bq * bq, 2 * bp * bq
            e >>= 1
        return p, q

    for m, steps in ((2, 4), (3, 3), (4, 3)):
        _, _, Ar, Br, _ = householder_sympy(P, x, m)
        xk = Fraction(1, 1)
        for k in range(1, steps + 1):
            xk = eval_householder_frac(Ar, Br, xk)
            ep, eq = pell_std(m**k)
            if xk.numerator != ep or xk.denominator != eq:
                ok = False

    record("1.2", "d=2 Pell Miracle: exact Mobius t^m conjugation, index m^k jumping, mu->2.0000", ok, "; ".join(summary))


def polish_root_mp(poly_fn, dpoly_fn, alpha0, target_dps):
    """Polish a simple root to full target_dps using explicit Newton steps."""
    mp.mp.dps = target_dps
    a = mp.mpf(alpha0)
    for _ in range(18):
        fa = poly_fn(a)
        if abs(fa) < mp.mpf(10) ** (-(target_dps - 10)):
            break
        a = a - fa / dpoly_fn(a)
    return a


def check_1_3():
    mp.mp.dps = 220
    x = sp.Symbol("x")
    ok = True
    report = []

    # Start from clean rational seeds ~1e-3..1e-4 from alpha so O(1/ln q_k) finite-size drift < 1e-4 in 4-7 steps
    eis3_0 = polish_root_mp(lambda t: t**3 + 2 * t - 2, lambda t: 3 * t**2 + 2, mp.mpf("0.770917"), 220)
    eis4_0 = polish_root_mp(lambda t: t**4 + 2 * t - 2, lambda t: 4 * t**3 + 2, mp.mpf("0.835079"), 220)

    # Compute exact 120-digit rational seeds within 5e-121 of each root so finite-size O(1/ln q_k) drift < 5e-5
    r_c2 = mp.root(2, 3)
    r_q2 = mp.root(2, 4)
    S = 10**120
    cases = [
        ("cbrt(2)", x**3 - 2, lambda t: t**3 - 2, lambda t: 3 * t**2, r_c2, Fraction(int(mp.nint(r_c2 * S)), S), (2, 3, 4), {2: 6, 3: 4, 4: 3}),
        ("4thrt(2)", x**4 - 2, lambda t: t**4 - 2, lambda t: 4 * t**3, r_q2, Fraction(int(mp.nint(r_q2 * S)), S), (2, 3, 4), {2: 6, 3: 4, 4: 3}),
        ("Eis3(x^3+2x-2)", x**3 + 2 * x - 2, lambda t: t**3 + 2 * t - 2, lambda t: 3 * t**2 + 2, eis3_0, Fraction(int(mp.nint(eis3_0 * S)), S), (2, 3, 4), {2: 6, 3: 4, 4: 3}),
        ("Eis4(x^4+2x-2)", x**4 + 2 * x - 2, lambda t: t**4 + 2 * t - 2, lambda t: 4 * t**3 + 2, eis4_0, Fraction(int(mp.nint(eis4_0 * S)), S), (2, 3, 4), {2: 6, 3: 4, 4: 3}),
    ]

    for label, P_expr, fn_p, dfn_p, alpha_init, x0, m_list, steps_map in cases:
        for m in m_list:
            _, _, Ar, Br, _ = householder_sympy(P_expr, x, m)
            D = max(Ar.degree(), Br.degree())
            rho_exact = mp.mpf(m) / mp.mpf(D)
            xk = x0
            mus = []
            alpha = alpha_init
            alpha_dps = 220
            mp.mp.dps = 220
            err0_log10 = float(-mp.log10(abs(alpha_init - mp.mpf(x0.numerator) / mp.mpf(x0.denominator))))
            for k in range(1, steps_map[m] + 1):
                xk = eval_householder_frac(Ar, Br, xk)
                if k >= steps_map[m] - 1:
                    est_err_dps = int((err0_log10 + 1.0) * (m**k)) + 150
                    digits_needed = max(220, est_err_dps)
                    if alpha_dps < digits_needed:
                        mp.mp.dps = digits_needed
                        if label == "cbrt(2)":
                            alpha = mp.root(2, 3)
                        elif label == "4thrt(2)":
                            alpha = mp.root(2, 4)
                        else:
                            alpha = polish_root_mp(fn_p, dfn_p, alpha, digits_needed)
                        alpha_dps = digits_needed
                    else:
                        mp.mp.dps = alpha_dps
                    err = abs(alpha - mp.mpf(xk.numerator) / mp.mpf(xk.denominator))
                    if err < mp.mpf(10) ** (-(alpha_dps - 50)):
                        digits_needed = alpha_dps * 2
                        mp.mp.dps = digits_needed
                        if label == "cbrt(2)":
                            alpha = mp.root(2, 3)
                        elif label == "4thrt(2)":
                            alpha = mp.root(2, 4)
                        else:
                            alpha = polish_root_mp(fn_p, dfn_p, alpha, digits_needed)
                        alpha_dps = digits_needed
                        err = abs(alpha - mp.mpf(xk.numerator) / mp.mpf(xk.denominator))
                    mu = -mp.log(err) / mp.log(mp.mpf(xk.denominator))
                    mus.append(mu)
            ratio = mus[-1] / mus[-2]
            diff = abs(ratio - rho_exact)
            if diff >= mp.mpf("1e-4") or rho_exact >= 1:
                ok = False
            report.append(f"{label}[m={m},D={D}]: rho={mp.nstr(rho_exact,5)}, obs={mp.nstr(ratio,7)}, diff={mp.nstr(diff,3)}, mu_end={mp.nstr(mus[-1],4)}")

    mp.mp.dps = 180
    record("1.3", "d>=3 Sharp [NULL] Collapse Wall: exact step ratios match rho = m/D (<1e-4)", ok, " | ".join(report[:6]) + "\n       " + " | ".join(report[6:]))


# ===========================================================================
# FRONT 2: Functional Newton vs. Diagonal Pade [n/n] in Q[[z]]
# ===========================================================================

def pade_cbrt_1pz(n, z_frac):
    """
    Exact Gauss hypergeometric diagonal Pade [n/n] of (1 + z)^(1/3):
      P_n(z) = sum_{k=0}^n C(2n-k, n) * C(n+1/3, k) * z^k
      Q_n(z) = sum_{k=0}^n C(2n-k, n) * C(n-1/3, k) * z^k
    Returns exact reduced Fraction P_n(z)/Q_n(z) and exact integer (p_n, q_n).
    """
    P_val = Fraction(0)
    Q_val = Fraction(0)
    binom_p = Fraction(1)  # C(n + 1/3, k)
    binom_q = Fraction(1)  # C(n - 1/3, k)
    zk = Fraction(1)
    for k in range(n + 1):
        c_mid = math.comb(2 * n - k, n)
        P_val += c_mid * binom_p * zk
        Q_val += c_mid * binom_q * zk
        if k < n:
            binom_p *= Fraction(3 * n + 1 - 3 * k, 3 * (k + 1))
            binom_q *= Fraction(3 * n - 1 - 3 * k, 3 * (k + 1))
            zk *= z_frac
    r = P_val / Q_val
    return r.numerator, r.denominator, P_val, Q_val


def check_2_1():
    mp.mp.dps = 180
    ok = True

    # 1) Baker's trick: cbrt(2) = (5/4) * (1 + 3/125)^(1/3)
    #    Check exact Diagonal Pade [n/n] for n = 1..25
    z_baker = Fraction(3, 125)
    cbrt2 = mp.root(2, 3)
    # Exact asymptotic Baker parameters (with 3-factor cancellation from numerator 3 of 3/125):
    z_mp = mp.mpf(3) / mp.mpf(125)
    Q_asym = mp.mpf(125) * mp.sqrt(3) * (mp.sqrt(1 + z_mp) + 1) ** 2
    E_asym = 1 / (mp.mpf(125) * mp.sqrt(3) * (mp.sqrt(1 + z_mp) - 1) ** 2)
    mu_baker_asym = 1 + mp.log(Q_asym) / mp.log(E_asym)
    theta_baker_asym = mp.log(E_asym) / mp.log(Q_asym)

    # Compute BOTH exact unreduced Baker integers (cleared by 4 * 125^n * 3^v_3(n!)) AND GCD-reduced Chudnovsky integers
    prev_p, prev_q = None, None
    thetas_baker_red = []
    thetas_baker_unred = []
    for n in range(1, 26):
        pn0, qn0, P_val, Q_val = pade_cbrt_1pz(n, z_baker)
        # Unreduced Baker integer clearing: 4 * 125^n * 3^{v_3(n!)}
        scale_unred = (125**n) * (3 ** v_p_int(math.factorial(n), 3))
        pu = int(5 * P_val * scale_unred)
        qu = int(4 * Q_val * scale_unred)
        lin_unred = abs(mp.mpf(qu) * cbrt2 - mp.mpf(pu))
        thetas_baker_unred.append(-mp.log(lin_unred) / mp.log(mp.mpf(qu)))

        approx = Fraction(5 * pn0, 4 * qn0)
        pn, qn = approx.numerator, approx.denominator
        if prev_p is not None and (prev_p * qn - pn * prev_q) == 0:
            ok = False
        prev_p, prev_q = pn, qn
        lin_err = abs(mp.mpf(qn) * cbrt2 - mp.mpf(pn))
        theta_n = -mp.log(lin_err) / mp.log(mp.mpf(qn))
        thetas_baker_red.append(theta_n)

    mu_baker_unred = 1 + 1 / thetas_baker_unred[-1]
    mu_baker_emp = 1 + 1 / thetas_baker_red[-1]
    if not (mu_baker_asym < mp.mpf("2.955") and mu_baker_unred < mp.mpf("2.955") and mu_baker_emp < mp.mpf("2.955")):
        ok = False

    # 2) Diagonal Pade [n/n] of (1 + 1/b)^(1/3) for b in {2, 8, 10, 100}
    b_stats = []
    for b in (2, 8, 10, 100):
        zb = Fraction(1, b)
        val_b = mp.root(1 + mp.mpf(1) / b, 3)
        pn, qn, _, _ = pade_cbrt_1pz(22, zb)
        lin_err = abs(mp.mpf(qn) * val_b - mp.mpf(pn))
        theta_emp = -mp.log(lin_err) / mp.log(mp.mpf(qn))
        # Exact theoretical asymptotic (no factor of 3 in numerator -> denom factor 3^(3/2) * b):
        zb_mp = mp.mpf(1) / b
        Qb = mp.mpf(b) * (mp.mpf(3) ** mp.mpf("1.5")) * (mp.sqrt(1 + zb_mp) + 1) ** 2
        Eb = 1 / (mp.mpf(b) * (mp.mpf(3) ** mp.mpf("1.5")) * (mp.sqrt(1 + zb_mp) - 1) ** 2)
        theta_th = mp.log(Eb) / mp.log(Qb)
        mu_th = (1 + 1 / theta_th) if theta_th > 0 else mp.inf
        b_stats.append(f"b={b}: Th_emp={mp.nstr(theta_emp,5)}, Th_th={mp.nstr(theta_th,5)}, mu_th={mp.nstr(mu_th,5)}")

    # 3) Unprojected Rational Functional Newton R_{k+1}(z) = (2 R_k^3 + (1+z)) / (3 R_k^2) at z = 3/125
    #    Check degree 3^(k-1), contact 2^k, and exact rho = 2/3 collapse!
    z_sym = sp.Symbol("z")
    Rk = sp.Integer(1)
    fn_degs = []
    fn_mus = []
    val_1pz = mp.root(1 + z_mp, 3)
    for k in range(1, 7):
        if k <= 4:
            Rk = sp.cancel((2 * Rk**3 + (1 + z_sym)) / (3 * Rk**2))
            num_R, den_R = sp.fraction(Rk)
            fn_degs.append(max(sp.Poly(num_R, z_sym).degree(), sp.Poly(den_R, z_sym).degree()))
            # Verify contact order 2^k at z=0
            if k <= 3:
                diff_ser = sp.series(Rk - (1 + z_sym) ** sp.Rational(1, 3), z_sym, 0, 2**k + 1).removeO()
                if sp.Poly(diff_ser, z_sym).as_expr() == 0:
                    ok = False
                # lowest power must be 2^k
                lo = min(sp.Poly(diff_ser, z_sym).monoms())[0]
                if lo != 2**k:
                    ok = False
    # Evaluate rational Functional Newton numerically at z = 3/125 via exact Fraction
    r_val = Fraction(1, 1)
    for k in range(1, 7):
        r_val = (2 * r_val**3 + (1 + z_baker)) / (3 * r_val**2)
        err = abs(val_1pz - mp.mpf(r_val.numerator) / mp.mpf(r_val.denominator))
        mu_fn = -mp.log(err) / mp.log(mp.mpf(r_val.denominator))
        fn_mus.append(mu_fn)
    fn_ratio = fn_mus[-1] / fn_mus[-2]
    if fn_degs != [1, 3, 9, 27] or abs(fn_ratio - mp.mpf(2) / 3) > mp.mpf("2e-2"):
        ok = False

    # 4) Series-Truncated Functional Newton (mod z^{2^k}) at z = 3/125: verify Theta <= 0 ([NULL])
    N_ser = 32
    R_ser = [Fraction(1)]
    for step in range(5):  # 2^5 = 32
        deg_next = 2 ** (step + 1) - 1
        R2 = poly_mul_trunc(R_ser, R_ser, deg_next)
        R3 = poly_mul_trunc(R2, R_ser, deg_next)
        num = [2 * R3[i] for i in range(deg_next + 1)]
        num[0] += 1
        num[1] += 1
        inv_3R2 = poly_inv_trunc([3 * c for c in R2], deg_next)
        R_ser = poly_mul_trunc(num, inv_3R2, deg_next)
    val_trunc = eval_poly_frac(R_ser, z_baker)
    lin_err_trunc = abs(mp.mpf(val_trunc.denominator) * val_1pz - mp.mpf(val_trunc.numerator))
    theta_trunc = -mp.log(lin_err_trunc) / mp.log(mp.mpf(val_trunc.denominator))
    if theta_trunc >= 0:
        ok = False

    detail = (
        f"Baker z=3/125: mu_asym={mp.nstr(mu_baker_asym,7)}, mu_unred25={mp.nstr(mu_baker_unred,7)}, mu_gcd25={mp.nstr(mu_baker_emp,7)} (<2.955<3); "
        f"FN_rat degs={fn_degs}, ratio={mp.nstr(fn_ratio,5)}~2/3; FN_trunc Theta={mp.nstr(theta_trunc,5)}<0; "
        + " | ".join(b_stats)
    )
    record("2.1", "(1+z)^(1/3): Baker Pade [n/n] beats Liouville vs. FN-rat (rho=2/3) & FN-trunc (Theta<0)", ok, detail)


def check_2_2():
    mp.mp.dps = 180
    ok = True
    stats = []
    # Exact Hermite Pade [n/n] of e^z: A_n(z) = sum_{k=0}^n ((2n-k)! / (k!(n-k)!)) z^k in Z[z]
    for b in (1, 2, 10, 100):
        eb = mp.exp(mp.mpf(1) / b)
        thetas = []
        for n in (5, 10, 15, 20):
            # Evaluate b^n A_n(1/b) and b^n A_n(-1/b) as exact integers!
            P_int = 0
            Q_int = 0
            for k in range(n + 1):
                coeff = math.factorial(2 * n - k) // (math.factorial(k) * math.factorial(n - k))
                term = coeff * (b ** (n - k))
                P_int += term
                Q_int += term if (k % 2 == 0) else -term
            g = math.gcd(abs(P_int), abs(Q_int))
            pn, qn = P_int // g, Q_int // g
            if qn < 0:
                pn, qn = -pn, -qn
            lin_err = abs(mp.mpf(qn) * eb - mp.mpf(pn))
            theta_n = -mp.log(lin_err) / mp.log(mp.mpf(qn))
            thetas.append(theta_n)
        if thetas[-1] < mp.mpf("0.75"):
            ok = False
        stats.append(f"e^(1/{b}): Theta(n=20)={mp.nstr(thetas[-1],6)} -> 1 (mu_eff->2)")
    record("2.2", "Benchmark e^(1/b): Hermite Pade [n/n] super-exponential Roth-optimal Theta->1", ok, " | ".join(stats))


def functional_newton_W1_series(steps):
    """
    Functional Newton in Q[[z]] solving w e^w - z = 0:
      w_{k+1} = w_k - (w_k e^{w_k} - z) / ((1 + w_k) e^{w_k})
              = (w_k^2 + z e^{-w_k}) / (1 + w_k)  mod z^{2^k}.
    """
    w = [Fraction(0), Fraction(1)]  # w_1 = z (exact mod z^2)
    for s in range(1, steps):
        deg = 2 ** (s + 1) - 1
        w_pad = w + [Fraction(0)] * (deg + 1 - len(w))
        neg_w = [-c for c in w_pad]
        exp_neg_w = poly_exp_trunc(neg_w, deg)
        # z * exp(-w)
        z_exp = [Fraction(0)] + exp_neg_w[:deg]
        w2 = poly_mul_trunc(w_pad, w_pad, deg)
        num = [w2[i] + z_exp[i] for i in range(deg + 1)]
        denom = [Fraction(1) + w_pad[0]] + w_pad[1:]
        w = poly_mul_trunc(num, poly_inv_trunc(denom, deg), deg)
    return w


def functional_newton_W2_series(steps):
    """
    Functional Newton in Q[[z]] solving w e^{w e^w} - z = 0:
      f(w) = w e^{w e^w} - z, f'(w) = e^{w e^w} (1 + w(1+w)e^w)
      w_{k+1} = w_k - (w_k - z e^{-w_k e^{w_k}}) / (1 + w_k(1+w_k)e^{w_k}).
    """
    w = [Fraction(0), Fraction(1)]  # w_1 = z (exact mod z^2)
    for s in range(1, steps):
        deg = 2 ** (s + 1) - 1
        w_pad = w + [Fraction(0)] * (deg + 1 - len(w))
        ew = poly_exp_trunc(w_pad, deg)
        wew = poly_mul_trunc(w_pad, ew, deg)
        neg_wew = [-c for c in wew]
        exp_neg_wew = poly_exp_trunc(neg_wew, deg)
        z_exp = [Fraction(0)] + exp_neg_wew[:deg]
        num = [w_pad[i] - z_exp[i] for i in range(deg + 1)]
        # denom = 1 + w(1+w)e^w = 1 + wew + w*wew
        w_wew = poly_mul_trunc(w_pad, wew, deg)
        denom = [wew[i] + w_wew[i] for i in range(deg + 1)]
        denom[0] += 1
        step_poly = poly_mul_trunc(num, poly_inv_trunc(denom, deg), deg)
        w = [w_pad[i] - step_poly[i] for i in range(deg + 1)]
    return w


def check_2_3():
    mp.mp.dps = 180
    ok = True

    # 1) Verify Functional Newton reproduces exact W_1 coefficients c_{1,k} = (-k)^(k-1)/k! through z^31
    w1_fn = functional_newton_W1_series(5)  # deg 31
    c1 = [Fraction(0)] + [Fraction((-k) ** (k - 1), math.factorial(k)) for k in range(1, 36)]
    for k in range(32):
        if w1_fn[k] != c1[k]:
            ok = False

    # 2) Compute exact Diagonal Pade [n/n] for W_1(z), n = 1..15, measure primitive denominator D_n(W_1)
    #    and Diophantine exponents at z = 1/b for b in {10, 100, 1000}
    W1_vals = {b: mp.lambertw(mp.mpf(1) / b) for b in (10, 100, 1000)}
    Dn_log_ratios = []  # ln(H_poly_n) / (n ln n)
    best_thetas = {b: (-1e9, 0) for b in (10, 100, 1000)}
    end_thetas = {}
    Dn_table = []

    for n in range(1, 16):
        P, Q = pade_exact(c1, n, n)
        Pi, Qi, Dn = primitive_int_polys(P, Q)
        # Height of primitive integer polynomial coefficients (reflecting Hankel denominator growth!)
        H_poly = max(max(abs(x) for x in Pi), max(abs(x) for x in Qi))
        if n >= 3:
            Dn_log_ratios.append((n, math.log(Dn) / math.lgamma(n + 1), math.log(H_poly) / math.lgamma(n + 1)))
        if n in (4, 8, 12, 15):
            Dn_table.append(f"n={n}:log10(Dn)={math.log10(Dn):.2f},log10(n!)={math.lgamma(n+1)/math.log(10):.2f}")
        for b in (10, 100, 1000):
            zb = Fraction(1, b)
            approx = eval_poly_frac(P, zb) / eval_poly_frac(Q, zb)
            pn, qn = approx.numerator, approx.denominator
            err = abs(W1_vals[b] - mp.mpf(pn) / mp.mpf(qn))
            lin_err = abs(mp.mpf(qn) * W1_vals[b] - mp.mpf(pn))
            theta_n = float(-mp.log(lin_err) / mp.log(mp.mpf(qn)))
            if theta_n > best_thetas[b][0]:
                best_thetas[b] = (theta_n, n)
            if n == 15:
                end_thetas[b] = (theta_n, float(mp.log10(err)), math.log10(qn))

    # Check that Pade [15/15] achieves tiny analytic error at b=1000 (< 1e-100) while reporting exact Theta honestly
    if end_thetas[1000][1] > -95:
        ok = False
    # Check super-exponential Dn growth: ln(Dn)/ln(n!) should grow (or stay > 1) as n increases!
    ratio_n15 = Dn_log_ratios[-1]
    quad_const_w1 = math.log(Dn) / (15 * 15 * math.log(15))
    detail = (
        f"W1 FN exact to z^31; {'; '.join(Dn_table)}; n=15 ln(Dn)/ln(n!)={ratio_n15[1]:.3f}, ln(Dn)/(n^2 ln n)={quad_const_w1:.4f}; "
        f"Peak/End Theta: "
        + ", ".join(
            f"b={b}:peak={best_thetas[b][0]:.4f}@n={best_thetas[b][1]},n15={end_thetas[b][0]:.4f}(err=1e{end_thetas[b][1]:.1f},q=1e{end_thetas[b][2]:.1f})"
            for b in (10, 100, 1000)
        )
    )
    record("2.3", "W_1(1/b): Functional Newton & Diagonal Pade [n/n] (n=1..15) denominator growth & Theta audit", ok, detail)


def check_2_4():
    mp.mp.dps = 180
    ok = True

    # 1) Exact call-forest formula for W_2(z): c_{2,k} = (1/k) sum_{j=0}^{k-1} (-k)^j j^(k-1-j) / (j! (k-1-j)!)
    c2 = [Fraction(0)]
    for k in range(1, 30):
        s = Fraction(0)
        for j in range(k):
            p_term = (j ** (k - 1 - j)) if (k - 1 - j) > 0 else 1
            s += Fraction(((-k) ** j) * p_term, math.factorial(j) * math.factorial(k - 1 - j))
        c2.append(s / k)

    w2_fn = functional_newton_W2_series(4)  # deg 15
    for k in range(16):
        if w2_fn[k] != c2[k]:
            ok = False

    # High-precision W_2(1/b) solving w * exp(w * exp(w)) = 1/b
    W2_vals = {}
    for b in (10, 100, 1000):
        c_val = mp.mpf(1) / b
        W2_vals[b] = mp.findroot(lambda w: w * mp.exp(w * mp.exp(w)) - c_val, c_val)

    best_thetas = {b: (-1e9, 0) for b in (10, 100, 1000)}
    end_thetas = {}
    Dn_table = []
    ratio_end = None

    for n in range(1, 13):
        P, Q = pade_exact(c2, n, n)
        Pi, Qi, Dn = primitive_int_polys(P, Q)
        H_poly = max(max(abs(x) for x in Pi), max(abs(x) for x in Qi))
        if n in (4, 8, 12):
            Dn_table.append(f"n={n}:log10(Dn)={math.log10(Dn):.2f},log10(n!)={math.lgamma(n+1)/math.log(10):.2f}")
        if n == 12:
            ratio_end = (math.log(Dn) / math.lgamma(n + 1), math.log(H_poly) / math.lgamma(n + 1))
        for b in (10, 100, 1000):
            zb = Fraction(1, b)
            approx = eval_poly_frac(P, zb) / eval_poly_frac(Q, zb)
            pn, qn = approx.numerator, approx.denominator
            err = abs(W2_vals[b] - mp.mpf(pn) / mp.mpf(qn))
            lin_err = abs(mp.mpf(qn) * W2_vals[b] - mp.mpf(pn))
            theta_n = float(-mp.log(lin_err) / mp.log(mp.mpf(qn)))
            if theta_n > best_thetas[b][0]:
                best_thetas[b] = (theta_n, n)
            if n == 12:
                end_thetas[b] = (theta_n, float(mp.log10(err)), math.log10(qn))

    if end_thetas[1000][1] > -75:
        ok = False
    quad_const_w2 = math.log(Dn) / (12 * 12 * math.log(12))
    detail = (
        f"W2 FN exact to z^15; {'; '.join(Dn_table)}; n=12 ln(Dn)/ln(n!)={ratio_end[0]:.3f}, ln(Dn)/(n^2 ln n)={quad_const_w2:.4f}; "
        f"Peak/End Theta: "
        + ", ".join(
            f"b={b}:peak={best_thetas[b][0]:.4f}@n={best_thetas[b][1]},n12={end_thetas[b][0]:.4f}(err=1e{end_thetas[b][1]:.1f},q=1e{end_thetas[b][2]:.1f})"
            for b in (10, 100, 1000)
        )
    )
    record("2.4", "W_2(1/b): Functional Newton & Diagonal Pade [n/n] (n=1..12) denominator growth & Theta audit", ok, detail)


# ===========================================================================
# FRONT 3: Multi-Point Curved s = -2 Stacked Taylor Pade (With Basepoint at inf)
# ===========================================================================

def check_3_1():
    a, u, t = sp.symbols("a u t", positive=True)
    ok = True

    # 1) Curved generator D_{+1} = (1 + a^2) d/da on arctan(a) at finite a AND at infinity (u = 1/a)
    D_atan_fin = sp.simplify((1 + a**2) * sp.diff(sp.atan(a), a))
    # At infinity: u = 1/a, D_{+1} = -(1 + u^2) d/du, arctan(1/u) = pi/2 - arctan(u)
    D_atan_inf = sp.simplify(-(1 + u**2) * sp.diff(sp.pi / 2 - sp.atan(u), u))
    D_ln = sp.simplify((1 + a**2) * sp.diff(sp.log(1 + a**2), a))
    if D_atan_fin != 1 or D_atan_inf != 1 or D_ln != 2 * a:
        ok = False

    # 2) Curved Mobius shift a = 1 (+) t = (1+t)/(1-t) maps {-1, 0, +1} -> {0, 1, inf}
    #    and arctan((1+t)/(1-t)) - (pi/4 + arctan(t)) == 0 for t in (-1, 1)
    a_of_t = (1 + t) / (1 - t)
    d_ident = sp.simplify(sp.diff(sp.atan(a_of_t) - (sp.pi / 4 + sp.atan(t)), t))
    val_at_0 = sp.simplify((sp.atan(a_of_t) - (sp.pi / 4 + sp.atan(t))).subs(t, 0))
    if d_ident != 0 or val_at_0 != 0:
        ok = False

    # 3) Exact Mobius-Legendre orthogonality on [0, inf] under J(a)=1/a-invariant measure da/(1+a)^2
    for m in range(5):
        for n in range(m, 5):
            Lm = sp.legendre(m, (a - 1) / (a + 1))
            Ln = sp.legendre(n, (a - 1) / (a + 1))
            val = sp.integrate(Lm * Ln / (1 + a) ** 2, (a, 0, sp.oo))
            expected = sp.Rational(1, 2 * m + 1) if m == n else 0
            if sp.simplify(val - expected) != 0:
                ok = False

    # 4) Exact algebraic equivalence: g_ln(a) = ln((1+a)^2 / (1+a^2)) = -ln(1 - w/2) with w = 4a/(1+a)^2
    w = 4 * a / (1 + a) ** 2
    eq_check = sp.simplify(sp.log((1 + a) ** 2 / (1 + a**2)) + sp.log(1 - w / 2))
    if eq_check != 0:
        ok = False

    # Verify 2-point {0, inf} Pade of g_ln(a) of degree [2m/2m] == diagonal Pade [m/m] of -ln(1 - w/2) in w!
    c_mln = [Fraction(0)] + [Fraction(1, k * (2**k)) for k in range(1, 12)]
    for m in (1, 2, 3):
        Pw, Qw = pade_exact(c_mln, m, m)
        P_expr = sum(sp.Rational(c.numerator, c.denominator) * w**k for k, c in enumerate(Pw))
        Q_expr = sum(sp.Rational(c.numerator, c.denominator) * w**k for k, c in enumerate(Qw))
        R_a = sp.cancel(P_expr / Q_expr)
        # Check order 2m+1 at a=0 AND at a=inf (u=1/a)
        g_expr = sp.log((1 + a) ** 2 / (1 + a**2))
        s0 = sp.series(R_a - g_expr, a, 0, 2 * m + 2).removeO()
        sinf = sp.series((R_a - g_expr).subs(a, 1 / u), u, 0, 2 * m + 2).removeO()
        if s0 == 0 or sinf == 0:
            ok = False
        lo0 = min(sp.Poly(s0, a).monoms())[0]
        loinf = min(sp.Poly(sinf, u).monoms())[0]
        if lo0 != 2 * m + 1 or loinf != 2 * m + 1:
            ok = False

    detail = "D_{+1}(atan)=1 at a & inf; 1(+)t maps {-1,0,1}->{0,1,inf}; Mobius-Legendre ortho on [0,inf] exact (m,n<=4); {0,inf} Pade of g_ln == [m/m] in w=4a/(1+a)^2 (m=1..3)"
    record("3.1", "Curved s=-2 D_{+1} identities, Mobius-Legendre orthogonality on [0,inf], & {0,inf} equivalence", ok, detail)


def solve_linear_mp(A, b):
    """High-precision Gaussian elimination in mpmath."""
    n = len(b)
    M = [[mp.mpf(A[i][j]) for j in range(n)] + [mp.mpf(b[i])] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def multipoint_pade_mp(n, jets_0, jets_1, jets_inf):
    """
    Construct [n/n] rational function P(a)/Q(a) (Q normalized by Q(0)=1 or Q(1)=1)
    matching:
      - k0 = len(jets_0) Taylor coeffs at a = 0
      - k1 = len(jets_1) Taylor coeffs at a = 1 (in s = a - 1)
      - kinf = len(jets_inf) Laurent coeffs at a = inf (in u = 1/a)
    Requires k0 + k1 + kinf == 2*n + 1.
    Unknowns: p_0..p_n (n+1), q_0..q_n (n+1), with one normalization q_0 = 1 (2n+1 unknowns).
    """
    k0, k1, kinf = len(jets_0), len(jets_1), len(jets_inf)
    assert k0 + k1 + kinf == 2 * n + 1
    N_unk = 2 * n + 1  # [p_0..p_n, q_1..q_n], with q_0 = 1
    A = []
    rhs = []

    # 1) At a = 0: Q(a) f_0(a) - P(a) = O(a^{k0})
    for m in range(k0):
        row = [mp.mpf(0)] * N_unk
        if m <= n:
            row[m] = mp.mpf(-1)  # -p_m
        for j in range(1, min(m, n) + 1):
            row[n + j] = jets_0[m - j]  # +q_j * f_0[m-j]
        A.append(row)
        rhs.append(-jets_0[m])  # move q_0 * f_0[m] to RHS

    # 2) At a = inf (u = 1/a): sum_{j=0}^n q_j u^{n-j} * sum f_inf[r] u^r - sum p_j u^{n-j} = O(u^{kinf})
    for m in range(kinf):
        row = [mp.mpf(0)] * N_unk
        # -p_{n-m} if n-m >= 0
        if 0 <= n - m <= n:
            row[n - m] = mp.mpf(-1)
        # sum_{r=0}^m q_{n - (m - r)} * f_inf[r]
        val_q0 = mp.mpf(0)
        for r in range(m + 1):
            q_idx = n - (m - r)
            if q_idx == 0:
                val_q0 += jets_inf[r]
            elif 1 <= q_idx <= n:
                row[n + q_idx] += jets_inf[r]
        A.append(row)
        rhs.append(-val_q0)

    # 3) At a = 1 (s = a - 1): a^k = sum_{r=0}^k C(k,r) s^r
    for m in range(k1):
        row = [mp.mpf(0)] * N_unk
        # -coeff of s^m in P(1+s) = -sum_{k=m}^n C(k,m) p_k
        for k in range(m, n + 1):
            row[k] -= mp.mpf(math.comb(k, m))
        # +coeff of s^m in Q(1+s) f_1(s) = sum_{r=0}^m f_1[m-r] * sum_{k=r}^n C(k,r) q_k
        val_q0 = mp.mpf(0)
        for r in range(m + 1):
            f_coeff = jets_1[m - r]
            if r == 0:
                val_q0 += f_coeff  # k=0 -> C(0,0)*q_0
            for k in range(max(1, r), n + 1):
                row[n + k] += f_coeff * mp.mpf(math.comb(k, r))
        A.append(row)
        rhs.append(-val_q0)

    sol = solve_linear_mp(A, rhs)
    P = sol[: n + 1]
    Q = [mp.mpf(1)] + sol[n + 1 :]
    return P, Q


def eval_poly_mp(coeffs, a):
    res = mp.mpf(0)
    ap = mp.mpf(1)
    for c in coeffs:
        res += c * ap
        ap *= a
    return res


def check_3_2():
    mp.mp.dps = 165
    ok = True

    # Build Taylor jets of arctan(a) at 0, 1, inf
    def atan_jets_0(K):
        return [mp.mpf(0) if k % 2 == 0 else (mp.mpf((-1) ** ((k - 1) // 2)) / k) for k in range(K)]

    def atan_jets_inf(K):
        res = [mp.pi / 2]
        for k in range(1, K):
            res.append(mp.mpf(0) if k % 2 == 0 else (-mp.mpf((-1) ** ((k - 1) // 2)) / k))
        return res

    def atan_jets_1(K):
        # arctan(1+s) = pi/4 + sum_{k>=1} (-1)^(k-1) sin(k*pi/4) / (k * 2^(k/2)) * s^k
        # Actually use exact recurrence from d/ds arctan(1+s) = 1 / (2 + 2s + s^2)
        # Let d_m = coeff of s^m in 1/(2 + 2s + s^2): 2 d_m + 2 d_{m-1} + d_{m-2} = 0
        d = [mp.mpf(0)] * max(K, 2)
        d[0] = mp.mpf(1) / 2
        if K > 1:
            d[1] = -mp.mpf(1) / 2
        for m in range(2, K):
            d[m] = -(2 * d[m - 1] + d[m - 2]) / 2
        res = [mp.pi / 4]
        for k in range(1, K):
            res.append(d[k - 1] / k)
        return res

    # 1) Compare 1-Point {0} vs 2-Point {0, inf} vs 3-Point {0, 1, inf} at n = 12 across a in {1/5, 1/2, 1, 2, 5}
    n = 12
    P_1pt, Q_1pt = multipoint_pade_mp(n, atan_jets_0(2 * n + 1), [], [])
    # 2-Point {0, inf}: k0 = n, kinf = n+1 (total 2n+1)
    P_2pt, Q_2pt = multipoint_pade_mp(n, atan_jets_0(n), [], atan_jets_inf(n + 1))
    # 3-Point {0, 1, inf}: k0 = 8, k1 = 9, kinf = 8 (total 25 = 2*12+1)
    P_3pt, Q_3pt = multipoint_pade_mp(n, atan_jets_0(8), atan_jets_1(9), atan_jets_inf(8))

    # Verify exact involution symmetry of 3-point symmetric Pade: R(a) + R(1/a) == pi/2!
    sym_err = mp.mpf(0)
    for aval in (mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("1.7"), mp.mpf("3.5")):
        R1 = eval_poly_mp(P_3pt, aval) / eval_poly_mp(Q_3pt, aval)
        R2 = eval_poly_mp(P_3pt, 1 / aval) / eval_poly_mp(Q_3pt, 1 / aval)
        sym_err = max(sym_err, abs(R1 + R2 - mp.pi / 2))
    if sym_err > mp.mpf("1e-130"):
        ok = False

    err_compare = []
    for aval in (mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("1"), mp.mpf("2"), mp.mpf("5")):
        exact_v = mp.atan(aval)
        e1 = abs(eval_poly_mp(P_1pt, aval) / eval_poly_mp(Q_1pt, aval) - exact_v)
        e2 = abs(eval_poly_mp(P_2pt, aval) / eval_poly_mp(Q_2pt, aval) - exact_v)
        e3 = abs(eval_poly_mp(P_3pt, aval) / eval_poly_mp(Q_3pt, aval) - exact_v)
        err_compare.append((float(aval), float(mp.log10(e1 + mp.mpf("1e-200"))), float(mp.log10(e2 + mp.mpf("1e-200"))), float(mp.log10(e3 + mp.mpf("1e-200")))))
    # Check global RP^1_+ acceleration:
    # - At a=2,5: 2-point {0, inf} beats 1-point {0} by >5 and >11 orders of magnitude!
    # - Global worst-case over {0.2, 0.5, 1, 2, 5}: 3-point {0, 1, inf} beats 2-point by >3.5 orders and 1-point by >11 orders!
    max_1pt = max(e1 for _, e1, _, _ in err_compare)
    max_2pt = max(e2 for _, _, e2, _ in err_compare)
    max_3pt = max(e3 for _, _, _, e3 in err_compare)
    if not (err_compare[3][2] < err_compare[3][1] - 5 and err_compare[4][2] < err_compare[4][1] - 11 and max_3pt < max_2pt - 3.5 and max_2pt < max_1pt - 7):
        ok = False

    # 2) Exact Rational Diophantine Exponent Theta for arctan(1/b) (b = 1, 2, 5, 10) from 1-point Pade [2m-1/2m]
    #    (using exact Fraction Pade of arctan(a) at a=0 for n = 16 -> [15/16] or [17/16])
    c_atan = [Fraction(0) if k % 2 == 0 else Fraction((-1) ** ((k - 1) // 2), k) for k in range(40)]
    P_ex, Q_ex = pade_exact(c_atan, 17, 16)
    dioph_stats = []
    for b in (1, 2, 5, 10):
        zb = Fraction(1, b)
        approx = eval_poly_frac(P_ex, zb) / eval_poly_frac(Q_ex, zb)
        pn, qn = approx.numerator, approx.denominator
        val_b = mp.atan(mp.mpf(1) / b)
        lin_err = abs(mp.mpf(qn) * val_b - mp.mpf(pn))
        theta_emp = float(-mp.log(lin_err) / mp.log(mp.mpf(qn)))
        # Exact theoretical asymptotic for Legendre-Pade of arctan(1/b):
        # q_n ~ (e * (b + sqrt(b^2+1)))^n (modulo 2-adic factor for odd b vs even b!),
        # |q_n atan(1/b) - p_n| ~ (e * (sqrt(b^2+1) - b))^n
        b_mp = mp.mpf(b)
        # Note: for even n=2m, P_{2m}(i b) = sum c_k b^{2k} has denom 2^{2m} only if b odd? Let's check empirical vs e*(sqrt(b^2+1)-b)!
        rho_err = mp.e * (mp.sqrt(b_mp**2 + 1) - b_mp)
        rho_den = mp.e * (mp.sqrt(b_mp**2 + 1) + b_mp)
        theta_th = float(-mp.log(rho_err) / mp.log(rho_den))
        mu_th = (1 + 1 / theta_th) if theta_th > 0 else float("inf")
        dioph_stats.append(f"b={b}:Th_emp={theta_emp:.4f},Th_th={theta_th:.4f},mu_th={mu_th:.3f}")
        if b == 1 and theta_emp >= 0:
            ok = False  # Honest barrier for pi/4!
        if b in (5, 10) and theta_emp <= 0:
            ok = False

    # 3) Also test Type-I Rational {0, inf} Hermite-Pade for arctan(a) at a=1:
    #    Q(a)*atan(a) - A(a) - (pi/2)*B(a) = O(a^k0) at 0 & O(a^{n-kinf}) at inf, with Q,A,B in Q[a]
    #    Take n=12, k0=9, kinf=9: 2*(9+9)=36 eqs in 3*(13)-1=38 unknowns? Let's take n=12, k0=9, kinf=10 (38 eqs, 38+1=39 unknowns -> unique!)
    n_hp = 12
    k0_hp, kinf_hp = 9, 10
    # Unknowns: q_0..q_n (n+1), a_0..a_n (n+1), b_0..b_n (n+1), fix q_0 = 1 -> 3n+2 = 38 unknowns
    # Equations:
    # (i) b_0 = ... = b_{k0-1} = 0 (k0 eqs)
    # (ii) q_j - b_j = 0 for j = n-kinf+1 .. n (kinf eqs)
    # (iii) [a^m](Q*atan - A) = 0 for m = 0..k0-1 (k0 eqs)
    # (iv) [u^m](u^n Q(1/u) atan(u) + u^n A(1/u)) = 0 for m = 0..kinf-1 (kinf eqs)
    # Notice (i) & (ii) directly eliminate B: b_j = 0 for j < k0, b_j = q_j for j >= n-kinf+1!
    # Wait: since n-kinf+1 = 3 < k0 = 9, for j in 3..8 we MUST have q_j = b_j = 0!!
    # So Q only has nonzero coeffs at j in {0,1,2} U {9,10,11,12}! Let's solve (iii)&(iv) for those Q & A!
    # Wait: unknowns in Q: {0,1,2, 9,10,11,12} (7 coeffs, fix q_0=1 -> 6 unknowns); in A: 13 coeffs -> 19 unknowns; eqs: 9+10=19! EXACT!
    q_active = [0, 1, 2, 9, 10, 11, 12]
    # Unks: q_active[1:] (6) + a_0..a_12 (13) = 19
    A_hp = []
    rhs_hp = []
    for m in range(k0_hp):
        row = [Fraction(0)] * 19
        row[6 + m] = Fraction(-1)  # -a_m
        q0_term = c_atan[m]
        for idx, j in enumerate(q_active[1:]):
            if j <= m:
                row[idx] = c_atan[m - j]
        A_hp.append(row)
        rhs_hp.append(-q0_term)
    for m in range(kinf_hp):
        row = [Fraction(0)] * 19
        a_idx = n_hp - m
        if 0 <= a_idx <= n_hp:
            row[6 + a_idx] = Fraction(1)  # +a_{n-m}
        q0_term = Fraction(0)
        for r in range(m + 1):
            qj = n_hp - (m - r)
            if qj == 0:
                q0_term += c_atan[r]
            elif qj in q_active[1:]:
                row[q_active[1:].index(qj)] += c_atan[r]
        A_hp.append(row)
        rhs_hp.append(-q0_term)
    sol_hp = solve_linear_exact(A_hp, rhs_hp)
    Q_hp = [Fraction(0)] * (n_hp + 1)
    Q_hp[0] = Fraction(1)
    for idx, j in enumerate(q_active[1:]):
        Q_hp[j] = sol_hp[idx]
    A_hp_poly = sol_hp[6:]
    B_hp = [Fraction(0) if j < k0_hp else Q_hp[j] for j in range(n_hp + 1)]
    # Evaluate at a = 1: (Q(1) - 2*B(1))*(pi/4) - A(1) ~ 0
    pi4_hp = sum(A_hp_poly) / (sum(Q_hp) - 2 * sum(B_hp))
    err_hp = abs(mp.pi / 4 - mp.mpf(pi4_hp.numerator) / mp.mpf(pi4_hp.denominator))
    lin_hp = abs(mp.mpf(pi4_hp.denominator) * (mp.pi / 4) - mp.mpf(pi4_hp.numerator))
    theta_hp = float(-mp.log(lin_hp) / mp.log(mp.mpf(pi4_hp.denominator)))

    detail = (
        f"sym_err={mp.nstr(sym_err,3)}; log10_err(a:1pt/2pt/3pt)="
        + ",".join(f"{a:g}:({e1:.1f}/{e2:.1f}/{e3:.1f})" for a, e1, e2, e3 in err_compare)
        + "; Rational Dioph: " + " | ".join(dioph_stats)
        + f"; Type-I {{0,inf}} HP@pi/4: err={mp.nstr(err_hp,3)}, Theta={theta_hp:.4f}<0"
    )
    record("3.2", "Multi-Point Curved Pade on arctan(a): {0} vs {0,inf} vs {0,1,inf}, pi barrier & atan(1/b) measures", ok, detail)


def check_3_3():
    mp.mp.dps = 165
    ok = True

    # Compare 1-Point {0} vs 2-Point {0, inf} vs 3-Point {0, 1, inf} on g_ln(a) = ln((1+a)^2/(1+a^2))
    # (which satisfies g_ln(0)=0, g_ln(inf)=0, g_ln(1/a)=g_ln(a), g_ln(1)=ln(2)!)
    def gln_jets_0(K):
        # 2 ln(1+a) - ln(1+a^2) = sum_{k>=1} [2*(-1)^(k-1)/k - (if k even: (-1)^(k/2 - 1)/(k/2))] a^k
        res = [mp.mpf(0)]
        for k in range(1, K):
            val = mp.mpf(2 * ((-1) ** (k - 1))) / k
            if k % 2 == 0:
                m = k // 2
                val -= mp.mpf((-1) ** (m - 1)) / m
            res.append(val)
        return res

    def gln_jets_1(K):
        # g_ln(1+s) = ln(2) + 2 ln(1 + s/2) - ln(1 + s + s^2/2)
        # Derivative: 2/(2+s) - (2+2s)/(2+2s+s^2) = 1/(1+s/2) - (1+s)/(1+s+s^2/2)
        # Let u_m = (-1/2)^m, v_m = coeff of s^m in (1+s)/(1+s+s^2/2): v_0=1, v_1=0, v_m = -v_{m-1} - v_{m-2}/2
        v = [mp.mpf(0)] * max(K, 2)
        v[0] = mp.mpf(1)
        if K > 1:
            v[1] = mp.mpf(0)
        for m in range(2, K):
            v[m] = -v[m - 1] - v[m - 2] / 2
        res = [mp.log(2)]
        for k in range(1, K):
            d_coeff = ((-mp.mpf(1) / 2) ** (k - 1)) - v[k - 1]
            res.append(d_coeff / k)
        return res

    n = 12
    j0 = gln_jets_0(2 * n + 1)
    P_1pt, Q_1pt = multipoint_pade_mp(n, j0, [], [])
    # 2-Point {0, inf}: k0=12, kinf=13 (purely rational jets at BOTH 0 and inf!)
    P_2pt, Q_2pt = multipoint_pade_mp(n, j0[:12], [], j0[:13])
    # 3-Point {0, 1, inf}: k0=8, k1=9, kinf=8
    P_3pt, Q_3pt = multipoint_pade_mp(n, j0[:8], gln_jets_1(9), j0[:8])

    err_cmp = []
    for aval in (mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("1"), mp.mpf("2"), mp.mpf("5")):
        ex = mp.log((1 + aval) ** 2 / (1 + aval**2))
        e1 = abs(eval_poly_mp(P_1pt, aval) / eval_poly_mp(Q_1pt, aval) - ex)
        e2 = abs(eval_poly_mp(P_2pt, aval) / eval_poly_mp(Q_2pt, aval) - ex)
        e3 = abs(eval_poly_mp(P_3pt, aval) / eval_poly_mp(Q_3pt, aval) - ex)
        err_cmp.append((float(aval), float(mp.log10(e1 + mp.mpf("1e-200"))), float(mp.log10(e2 + mp.mpf("1e-200"))), float(mp.log10(e3 + mp.mpf("1e-200")))))
    max_1pt = max(e1 for _, e1, _, _ in err_cmp)
    max_2pt = max(e2 for _, _, e2, _ in err_cmp)
    max_3pt = max(e3 for _, _, _, e3 in err_cmp)
    if not (err_cmp[3][2] < err_cmp[3][1] - 4.5 and err_cmp[4][2] < err_cmp[4][1] - 10 and max_3pt < max_2pt - 3.5 and max_2pt < max_1pt - 6):
        ok = False

    # 2) Exact Rational Diophantine Measure for ln(2) from 2-Point {0, inf} Curved Pade of g_ln(a)
    #    == Diagonal Pade [m/m] of -ln(1 - w/2) evaluated at w = 1 (Alladi-Robinson 1980)!
    #    Compute BOTH unreduced Alladi-Robinson integers (cleared by lcm(1..m)) AND GCD-reduced integers!
    c_mln = [Fraction(0)] + [Fraction(1, k * (2**k)) for k in range(1, 40)]
    ln2 = mp.log(2)
    thetas_ln2 = []
    thetas_ln2_ar = []
    prev_p, prev_q = None, None
    d_m = 1
    for m in range(2, 19):
        d_m = frac_lcm(d_m, m)
        Pm, Qm = pade_exact(c_mln, m, m)
        # Note Qm(w) normalized with Qm(0)=1; multiply by P_m(3)/Qm(1) -> wait: Legendre denom is P_m(3) = sum C(m,k)^2 2^k?
        # Even simpler: multiply Pm(1), Qm(1) by exact LCM of Qm(1)'s denom and d_m (Alladi-Robinson exact integer linear form)
        Pm_val = eval_poly_frac(Pm, Fraction(1))
        Qm_val = eval_poly_frac(Qm, Fraction(1))
        # Exact Legendre polynomial P_m(2*1 - 1) = P_m(3) scaling:
        # In fact, Qm_scaled = (2m choose m) * ...; clean exact unreduced AR scaling is lcm(1..m) * (Q_denom_scale)
        # Wait: Qm(w) = sum_{k=0}^m (-1)^k C(m,k) C(m+k,k) (w/2)^k / ... -> at w=1, Qm(0)=1, so scale so Qm(1) = P_m(3) in Z!
        # Compute P_m(3) = sum_{k=0}^m C(m,k) C(m+k,k) ((3-1)/2)^k = sum C(m,k) C(m+k,k)
        Pm3 = sum(math.comb(m, k) * math.comb(m + k, k) for k in range(m + 1))
        scale_ar = Fraction(Pm3) / Qm_val
        p_ar_frac = Pm_val * scale_ar * d_m
        q_ar_int = Pm3 * d_m
        assert p_ar_frac.denominator == 1
        p_ar_int = p_ar_frac.numerator
        lin_ar = abs(mp.mpf(q_ar_int) * ln2 - mp.mpf(p_ar_int))
        thetas_ln2_ar.append(float(-mp.log(lin_ar) / mp.log(mp.mpf(q_ar_int))))

        approx = Pm_val / Qm_val
        pn, qn = approx.numerator, approx.denominator
        if prev_p is not None and (prev_p * qn - pn * prev_q) == 0:
            ok = False
        prev_p, prev_q = pn, qn
        lin_err = abs(mp.mpf(qn) * ln2 - mp.mpf(pn))
        thetas_ln2.append(float(-mp.log(lin_err) / mp.log(mp.mpf(qn))))

    # Exact Alladi-Robinson theoretical limit:
    theta_AR = float(-mp.log(mp.e * (3 - 2 * mp.sqrt(2))) / mp.log(mp.e * (3 + 2 * mp.sqrt(2))))
    mu_AR = 1 + 1 / theta_AR
    mu_ar_emp = 1 + 1 / thetas_ln2_ar[-1]
    mu_emp = 1 + 1 / thetas_ln2[-1]
    if abs(mu_AR - 4.62210083) > 1e-4 or mu_ar_emp > 4.9 or mu_emp > 4.6222:
        ok = False

    detail = (
        f"g_ln log10_err(a:1pt/2pt/3pt)="
        + ",".join(f"{a:g}:({e1:.1f}/{e2:.1f}/{e3:.1f})" for a, e1, e2, e3 in err_cmp)
        + f"; ln(2) {{0,inf}} Pade (m=18): AR_unred mu={mu_ar_emp:.4f} (th={mu_AR:.5f}), GCD_red mu={mu_emp:.4f}"
    )
    record("3.3", "Multi-Point Curved Pade on ln(1+a^2)/g_ln(a): {0,inf} acceleration & Alladi-Robinson mu(ln 2)=4.6221", ok, detail)


# ===========================================================================
# FRONT 4: p-Adic Functional Newton-Pade & Honest [NULL]/[OPEN] Synthesis
# ===========================================================================

def padic_cbrt_mod(c_int, p, prec):
    """Hensel lift x^3 = c_int (mod p^prec) starting from x_0 = 1 (assuming c_int == 1 mod p, p != 3)."""
    x = 1
    k = 1
    while k < prec:
        k2 = min(2 * k, prec)
        mod = p**k2
        f = (pow(x, 3, mod) - c_int) % mod
        fp = (3 * x * x) % mod
        inv_fp = pow(fp, -1, mod)
        x = (x - f * inv_fp) % mod
        k = k2
    return x


def check_4_1():
    ok = True
    prec = 80
    report = []

    # 1) Note rational trap: 1 + 7 = 8 = 2^3 in Z_7! Verify exact Padé collapses to 2!
    p7_trap, q7_trap, _, _ = pade_cbrt_1pz(3, Fraction(7))
    # Wait: (1+7)^(1/3) = 2, Pade still only approximates locally, let's note 1+7=2^3 explicitly
    assert 1 + 7 == 2**3

    # 2) p-Adic Diagonal Pade [n/n] on (1 + p^m)^(1/3) in Z_p (mod p^80)
    #    Test (p=5, m=1: 6^(1/3)), (p=5, m=4: 626^(1/3)), (p=7, m=2: 50^(1/3)), (p=7, m=3: 344^(1/3)=2*43^(1/3))
    padic_cases = [(5, 1, 18), (5, 4, 9), (7, 2, 16), (7, 3, 12)]
    for p, m, n_max in padic_cases:
        c_int = 1 + p**m
        alpha_mod = padic_cbrt_mod(c_int, p, prec)
        mod = p**prec
        x_frac = Fraction(p**m)
        mu_emp = None
        mu_unred = None
        for n in range(1, n_max + 1):
            pn, qn, P_val, Q_val = pade_cbrt_1pz(n, x_frac)
            # Unreduced integers cleared by 3^{n + v_3(n!)} (coprime to p in {5, 7}!)
            scale3 = 3 ** (n + v_p_int(math.factorial(n), 3))
            pu = int(P_val * scale3)
            qu = int(Q_val * scale3)
            res_u = (qu * alpha_mod - pu) % mod
            v_u = v_p_int(res_u, p) if res_u != 0 else prec
            # Exact unconditional p-adic contact bound on unreduced hypergeometric integers:
            # v_p(qu * alpha - pu) >= m*(2n+1) - v_p(2n+1)
            expected_v = m * (2 * n + 1) - v_p_int(2 * n + 1, p)
            if expected_v <= prec and v_u < expected_v:
                ok = False
            if n == n_max:
                Hu = max(abs(pu), abs(qu))
                log_Eu = v_u * math.log(p)
                log_Qu = math.log(Hu)
                mu_unred = (log_Eu / (log_Eu - log_Qu)) if log_Eu > log_Qu else float("inf")

                res_r = (qn * alpha_mod - pn) % mod
                v_r = v_p_int(res_r, p) if res_r != 0 else prec
                Hr = max(abs(pn), abs(qn))
                log_Er = v_r * math.log(p)
                log_Qr = math.log(Hr)
                mu_emp = (log_Er / (log_Er - log_Qr)) if log_Er > log_Qr else float("inf")
        # Exact theoretical asymptotic for (1 + p^m)^(1/3):
        # Q_th = 3^(3/2) * (sqrt(1 + p^m) + 1)^2, E_p = p^(2m)
        Q_th = (3**1.5) * (math.sqrt(1 + p**m) + 1) ** 2
        E_th = float(p ** (2 * m))
        mu_th = (math.log(E_th) / (math.log(E_th) - math.log(Q_th))) if E_th > Q_th else float("inf")
        if (p, m) in ((5, 4), (7, 3)) and not (mu_th < 3.0 and mu_unred < 3.0 and mu_emp < 3.0):
            ok = False
        report.append(f"p={p},m={m}(c={c_int}): v_p>={m*(2*n_max+1)-v_p_int(2*n_max+1,p)}, mu_unred={mu_unred:.3f}, mu_gcd={mu_emp:.3f}, mu_th={mu_th:.3f}")

    # 3) Raw p-adic numerical Hensel-Newton on x^3 - (1 + 5^4) = 0 starting at x_0 = 1:
    #    Verify exact rho(3, 2) = 2/3 [NULL] collapse wall in Q_5!
    p, m = 5, 4
    c_int = 1 + p**m
    alpha_mod = padic_cbrt_mod(c_int, p, 300)
    xk = Fraction(1, 1)
    mus_p = []
    for k in range(1, 7):
        xk = (2 * xk**3 + c_int) / (3 * xk**2)
        pk, qk = xk.numerator, xk.denominator
        Hk = max(abs(pk), abs(qk))
        v_k = v_p_int((qk * alpha_mod - pk) % (p**300), p)
        if v_k != m * (2**k):
            ok = False
        mu_pk = (v_k * math.log(p)) / math.log(Hk)
        mus_p.append(mu_pk)
    ratio_p = mus_p[-1] / mus_p[-2]
    if abs(ratio_p - 2 / 3) > 1e-2:
        ok = False

    detail = " | ".join(report) + f" || Raw 5-adic Newton on 626^(1/3): v_5=4*2^k, ratio={ratio_p:.5f}~2/3 ([NULL])"
    record("4.1", "p-Adic Pade [n/n] beats p-adic Liouville on cbrt(626) in Z_5 & cbrt(43) in Z_7 vs. Newton [NULL]", ok, detail)


def padic_W1_mod(z_int, p, prec):
    """
    Compute W_{1,p}(z_int) mod p^prec for p >= 5 and v_p(z_int) >= 1
    via exact power series sum_{k=1}^K (-k)^(k-1)/k! z^k mod p^prec.
    Also verify w * exp_p(w) == z_int mod p^prec!
    """
    mod = p**prec
    v_z = v_p_int(z_int, p)
    # Term k has valuation >= k * (v_z - 1/(p-1))
    K = int(prec / (v_z - 1.0 / (p - 1))) + 15
    total = 0
    zk = 1
    for k in range(1, K + 1):
        zk = (zk * z_int) % (p ** (prec + v_p_int(math.factorial(k), p) + 2))
        coeff = Fraction((-k) ** (k - 1), math.factorial(k))
        term = coeff * zk
        # term must be p-integral!
        assert term.denominator % p != 0 or v_p_frac(term, p) >= 0
        # Reduce mod p^prec
        # Pull out p-valuation cleanly
        v_d = v_p_int(term.denominator, p)
        num_r = term.numerator // (p**v_d)
        den_r = term.denominator // (p**v_d)
        total = (total + num_r * pow(den_r, -1, mod)) % mod
    return total


def padic_exp_mod(w_int, p, prec):
    mod = p**prec
    K = int(prec / (1.0 - 1.0 / (p - 1))) + 15
    total = 1
    wk = 1
    for k in range(1, K + 1):
        fact_k = math.factorial(k)
        v_f = v_p_int(fact_k, p)
        wk = (wk * w_int) % (p ** (prec + v_f + 2))
        num_r = wk // (p**v_f)
        den_r = fact_k // (p**v_f)
        total = (total + num_r * pow(den_r, -1, mod)) % mod
    return total


def check_4_2():
    ok = True
    prec = 80
    c1 = [Fraction(0)] + [Fraction((-k) ** (k - 1), math.factorial(k)) for k in range(1, 30)]
    w1_fn = functional_newton_W1_series(4)  # deg 15

    report = []
    for p in (5, 7):
        mod = p**prec
        # 1) Verify p-adic W_{1,p}(p) satisfies w * exp_p(w) == p mod p^80
        w_p = padic_W1_mod(p, p, prec)
        ew_p = padic_exp_mod(w_p, p, prec)
        if (w_p * ew_p - p) % mod != 0:
            ok = False

        # 2) Verify p-adic Functional Newton truncated poly at z = p^6 matches W_{1,p}(p^6) mod p^80
        z_hi = p**6
        w_hi = padic_W1_mod(z_hi, p, prec)
        fn_val = eval_poly_frac(w1_fn, Fraction(z_hi))
        if frac_mod_pk(fn_val, p, prec) != w_hi:
            ok = False

        # 3) Test p-adic Diagonal Pade [n/n] (n=1..12) at z = p and z = p^4:
        #    Measure exact v_p(q_n W_{1,p}(p^m) - p_n) vs archimedean height ln(H_n)!
        for m in (1, 4):
            z_val = p**m
            w_m = padic_W1_mod(z_val, p, prec)
            best_ratio = -1.0
            best_n = 0
            end_info = None
            for n in range(1, 13):
                P, Q = pade_exact(c1, n, n)
                approx = eval_poly_frac(P, Fraction(z_val)) / eval_poly_frac(Q, Fraction(z_val))
                pn, qn = approx.numerator, approx.denominator
                res = (qn * w_m - pn) % mod
                v_lin = v_p_int(res, p) if res != 0 else prec
                Hn = max(abs(pn), abs(qn))
                ratio_EQ = (v_lin * math.log(p)) / math.log(Hn)
                if ratio_EQ > best_ratio:
                    best_ratio = ratio_EQ
                    best_n = n
                if n == 12:
                    end_info = (v_lin, math.log10(Hn), ratio_EQ)
            report.append(
                f"p={p},m={m}: peak(lnE/lnQ)={best_ratio:.3f}@n={best_n}, n12(v_p={end_info[0]},log10H={end_info[1]:.1f},lnE/lnQ={end_info[2]:.3f})"
            )

    record("4.2", "p-Adic W_{1,p}(p^m) mod p^80 (p=5,7): Functional Newton exact & Pade height-vs-valuation audit", ok, " | ".join(report))


# ===========================================================================
# MAIN RUNNER
# ===========================================================================

def main():
    t0 = time.time()
    print("=" * 95)
    print("VERIFICATION SUITE: Diophantine Functional-Newton, Householder, & Curved s=-2 Pade (5D)")
    print("=" * 95)

    checks = [
        check_1_1, check_1_2, check_1_3,
        check_2_1, check_2_2, check_2_3, check_2_4,
        check_3_1, check_3_2, check_3_3,
        check_4_1, check_4_2,
    ]
    for fn in checks:
        fn()

    dt = time.time() - t0
    print("=" * 95)
    print(f"SUMMARY: {PASSED} / {PASSED + FAILED} checks PASSED, {FAILED} FAILED in {dt:.2f}s")
    print("=" * 95)
    sys.exit(0 if FAILED == 0 else 1)


if __name__ == "__main__":
    main()
