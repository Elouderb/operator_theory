#!/usr/bin/env python3
"""
Verification script for theorems/unified_elliptic_thread.md
Parts I-IV:
  Part I:   Exact Archimedean (50-60 dps mpmath) <-> p-Adic Gross-Koblitz / Morita Gamma_p
            dual period & Frobenius unit-root identities on E1 (j=1728) and E0 (j=0)
            to O(p^4), plus Honda formal-group verification and y^2=1-t^8 (Gamma_p(1/8)).
  Part II:  Bielliptic genus-2 factorization #C(F_p) = p + 1 - a_p(E) - a_p(E'),
            exact short Weierstrass companion E', mixed ordinary/supersingular splitting
            at j = 3456 (E non-CM, E' CM j'=1728), and exact quadratic-twist cancellation
            at j = 2304 (fixed point) and j = 0.
  Part III: Mod-p reduction of P(tau) = E_2^3 - 3 E_2 E_4 + 2 E_6 = 72 D^2 E_2:
            exact Fourier congruences, exact Swinnerton-Dyer polynomials A_p, B_p, P_p
            for p = 5, 7, 11, 13, 17, 19, exact Serre filtration w(P mod p) = 3p + 3,
            and non-vanishing on ALL supersingular j-invariants.
  Part IV:  Iterated logistic Belyi dynamics x' = 4x(1-x) on the j-line:
            exact period-2 cycle in Q(sqrt(5)), pre-images of j=1728 up to depth 3,
            exceptional fixed point j=0, and mod-p supersingular orbit graphs.

Strict 4-thread cap enforced; uses exact Fraction/SymPy/mod-p^k arithmetic and 60-dps mpmath.
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import time
import math
from fractions import Fraction
import sympy as sp
import mpmath as mp

t0 = time.perf_counter()
mp.mp.dps = 60

PASS = 0
FAIL = 0


def check(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"[PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"[FAIL] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# Helper functions: exact p-adic arithmetic (Morita Gamma_p, Teichmuller, F_p)
# =============================================================================

def teichmuller(a, p, prec):
    """Compute Teichmuller lift omega(a) mod p^prec for p nmid a via Hensel iteration."""
    mod = p ** prec
    x = a % p
    assert x != 0
    # x_{k+1} = x_k^p mod p^prec converges in <= prec steps; faster: Newton on x^(p-1)=1
    # Starting from x mod p, x <- x^p mod p^(2^m) works, or Newton:
    # f(x) = x^(p-1) - 1, f'(x) = (p-1) x^(p-2)
    # x <- x - (x^(p-1) - 1) / ((p-1) x^(p-2)) = ((p-2)x + x^(2-p)) / (p-1)
    # Even simpler and exact: repeat x = pow(x, p, mod) prec times (prec <= 6 is instant)
    for _ in range(prec):
        x = pow(x, p, mod)
    assert pow(x, p - 1, mod) == 1 and (x - a) % p == 0
    return x


def morita_gamma_p(z_frac, p, prec):
    """
    Compute Morita's Gamma_p(z) mod p^prec for z in Z_p (given as Fraction with p nmid denom).
    Uses exact definition Gamma_p(n) = (-1)^n prod_{1<=j<n, p nmid j} j for n = z mod p^prec
    (valid since Gamma_p is continuous with Gamma_p(z + p^k) == Gamma_p(z) mod p^k for odd p!).
    WAIT: verify congruence modulus! For odd p, Gamma_p(x + p^k) == Gamma_p(x) (mod p^k),
    so taking n in {1, ..., p^prec} with n == z (mod p^prec) gives Gamma_p(z) == Gamma_p(n) (mod p^prec).
    Wait: for p = 5..31 and prec = 4, p^4 can be up to 31^4 = 923521, which takes ~0.05s in Python!
    Even better: use Dwork/Mahler or fast block multiplication mod p^prec!
    Let's write a super-fast exact product mod p^prec using polynomial shift (or direct for small p^prec,
    and exact Wilson-block factorization for larger p^prec).
    """
    assert p >= 3
    mod = p ** prec
    num = z_frac.numerator
    den = z_frac.denominator
    assert den % p != 0
    n = (num * pow(den, -1, mod)) % mod
    if n == 0:
        n = mod
    # Wait: compute prod_{1 <= j < n, p nmid j} j mod p^prec.
    # Split n = q * p + r with 0 <= r < p, q >= 0.
    # Each full block B(k) = prod_{j=1}^{p-1} (k*p + j) mod p^prec is a polynomial in (k*p) of degree < prec!
    # Because (k*p)^prec == 0 (mod p^prec), we only need elementary symmetric sums e_0, ..., e_{prec-1} of {1,...,p-1}!
    q_blocks, rem = divmod(n, p)
    # Build polynomial P(X) = prod_{j=1}^{p-1} (j + X) mod X^prec
    poly = [1] + [0] * (prec - 1)
    for j in range(1, p):
        new_poly = [0] * prec
        for d in range(prec):
            new_poly[d] = (poly[d] * j + (poly[d - 1] if d > 0 else 0)) % mod
        poly = new_poly
    # Notice poly[0] = (p-1)! mod p^prec, and B(k) = sum_{d=0}^{prec-1} poly[d] * (k*p)^d mod p^prec.
    # Wait: even faster! For q_blocks up to p^(prec-1), we can group in blocks of size p again, OR
    # since prec = 4, q_blocks < p^3 <= 31^3 = 29791, a direct loop of 29791 steps with degree-3 poly takes < 10 ms!
    prod_val = 1
    c0 = poly[0]
    c1 = (poly[1] * p) % mod if prec > 1 else 0
    c2 = (poly[2] * p * p) % mod if prec > 2 else 0
    c3 = (poly[3] * p * p * p) % mod if prec > 3 else 0
    c4 = (poly[4] * p ** 4) % mod if prec > 4 else 0
    if prec == 4:
        for k in range(q_blocks):
            blk = (c0 + k * (c1 + k * (c2 + k * c3))) % mod
            prod_val = (prod_val * blk) % mod
    elif prec == 5:
        for k in range(q_blocks):
            blk = (c0 + k * (c1 + k * (c2 + k * (c3 + k * c4)))) % mod
            prod_val = (prod_val * blk) % mod
    else:
        for k in range(q_blocks):
            kp = k * p
            blk = 0
            p_pow = 1
            for d in range(prec):
                blk = (blk + poly[d] * p_pow) % mod
                p_pow = (p_pow * kp) % mod
            prod_val = (prod_val * blk) % mod
    base = q_blocks * p
    for j in range(1, rem):
        prod_val = (prod_val * (base + j)) % mod
    if n % 2 == 1:
        prod_val = (-prod_val) % mod
    return prod_val


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def ap_weierstrass(A, B, p):
    """Exact Frobenius trace a_p(E) = -sum_{x in F_p} ( (x^3 + A x + B) / p ) for E: y^2 = x^3 + A x + B."""
    s = 0
    for x in range(p):
        s += legendre((x * x * x + A * x + B) % p, p)
    return -s


def count_bielliptic_C(A, B, p):
    """Exact #C(F_p) for smooth genus-2 curve C: Y^2 = z^6 + A z^2 + B (including 2 smooth pts at infinity)."""
    # Leading coeff is 1 (square), so 2 rational points at infinity over F_p.
    cnt = 2
    for z in range(p):
        val = (pow(z, 6, p) + A * (z * z) + B) % p
        cnt += 1 + legendre(val, p)
    return cnt


def binom_half_mod(k, p, prec_k):
    """Compute b_k = binom(2k, k) / 4^k = (-1)^k binom(-1/2, k) mod p^prec_k in O(k) time."""
    mod_k = p ** prec_k
    num = 1
    den = 1
    vp = 0
    for j in range(1, k + 1):
        a = 2 * j - 1
        b = 2 * j
        while a % p == 0:
            a //= p
            vp += 1
        while b % p == 0:
            b //= p
            vp -= 1
        num = (num * a) % mod_k
        den = (den * b) % mod_k
    assert vp >= 0
    return (pow(p, vp, mod_k) * num * pow(den, -1, mod_k)) % mod_k


def deformed_cm_coeff_mod(n, ell, m, cq, p, prec_k):
    """
    Compute exact n-th coefficient a_n (coeff of t^{n-1} dt) of
      omega = (1 - t^{2*ell})^{-1/2} * (1 + cq * t^{2*m})^{-1/m} dt  mod p^prec_k
    for cq in p*Z_p (so cq^r == 0 mod p^prec_k for r >= prec_k), in O(n) time!
    Specializations:
      - E1 (s=-1): ell=2, m=1  -> (1-t^4)^{-1/2} (1+cq t^2)^{-1}
      - E1 (s=-2): ell=2, m=2  -> (1-t^4)^{-1/2} (1+cq t^4)^{-1/2}
      - E0 (s=-3): ell=3, m=3  -> (1-t^6)^{-1/2} (1+cq t^6)^{-1/3}
    """
    assert cq % p == 0
    mod_k = p ** prec_k
    total = 0
    # Expand (1 + cq t^{2m})^{-1/m} = sum_{r=0}^{prec_k-1} binom(-1/m, r) cq^r t^{2 m r}
    # Multiply by (1 - t^{2 ell})^{-1/2} = sum_{k>=0} b_k t^{2 ell k}
    # Need 2 m r + 2 ell k = n - 1
    if (n - 1) % 2 != 0:
        return 0
    half_nm1 = (n - 1) // 2
    binom_neg_inv_m = 1  # r = 0
    inv_m = pow(m, -1, mod_k)
    cq_pow = 1
    for r in range(prec_k):
        rem = half_nm1 - m * r
        if rem >= 0 and rem % ell == 0:
            k = rem // ell
            bk = binom_half_mod(k, p, prec_k)
            total = (total + bk * binom_neg_inv_m * cq_pow) % mod_k
        # Update binom(-1/m, r+1) = binom(-1/m, r) * (-1/m - r) / (r + 1)
        # Note r + 1 < prec_k <= 4 < p, so (r+1) is invertible mod p^prec_k!
        num_r = (-inv_m - r) % mod_k
        binom_neg_inv_m = (binom_neg_inv_m * num_r * pow(r + 1, -1, mod_k)) % mod_k
        cq_pow = (cq_pow * cq) % mod_k
    return total


# =============================================================================
# PART I: ARCHIMEDEAN <-> p-ADIC BRIDGE (CHOWLA-SELBERG & GROSS-KOBLITZ)
# =============================================================================
print("=" * 78)
print("PART I: Archimedean <-> p-Adic Bridge (Chowla-Selberg & Gross-Koblitz)")
print("=" * 78)

# I.1: 55-digit Archimedean Chowla-Selberg period & quasi-period checks on E1 and E0
# E1: y^2 = 4x^3 - 4x (g2=4, g3=0) <=> Y^2 = X^3 - X (A=-1, B=0)
omega1_E1_cs = mp.gamma(mp.mpf(1) / 4) ** 2 / (4 * mp.sqrt(2 * mp.pi))
# Direct elliptic integral: omega1 = int_1^infty dx / sqrt(4x^3 - 4x) = (1/2) int_0^1 dt / sqrt(t(1-t^2))
# Better: AGM(1, sqrt(2)) gives pi / (2 * AGM(1, sqrt(2))) = K(1/sqrt(2)) / sqrt(2) ... let's check:
# int_1^infty dx / sqrt(4(x^3-x)) = (1/2) K(1/sqrt(2)) / (1/sqrt(2))? Wait: x = 1/t^2 => dx = -2 dt/t^3,
# sqrt(4(x^3-x)) = 2 sqrt(1-t^4)/t^3 => omega1(E1) = int_0^1 dt / sqrt(1 - t^4) = K(1/sqrt(2)) / sqrt(2)!
# Wait: int_0^1 dt/sqrt(1-t^4) = (1/4) B(1/4, 1/2) = Gamma(1/4)Gamma(1/2)/(4 Gamma(3/4))
# Since Gamma(1/4)Gamma(3/4) = pi*sqrt(2), Gamma(1/4)sqrt(pi)/(4 * pi*sqrt(2)/Gamma(1/4)) = Gamma(1/4)^2 / (4*sqrt(2*pi))!
omega1_E1_agm = mp.pi / (2 * mp.sqrt(2) * mp.agm(1, 1 / mp.sqrt(2)))
# Wait: K(k) = pi / (2 agm(1, k')) with k' = 1/sqrt(2), so K(1/sqrt(2))/sqrt(2) = pi/(2 sqrt(2) agm(1, 1/sqrt(2)))
err_E1_cs = abs(omega1_E1_cs - omega1_E1_agm)
check("I.1a Archimedean Chowla-Selberg on E1 (55 dps)",
      err_E1_cs < mp.mpf("1e-55"),
      f"omega1(E1) = {mp.nstr(omega1_E1_cs, 20)}, err = {mp.nstr(err_E1_cs, 4)}")

# E0: y^2 = 4x^3 - 4 (g2=0, g3=4) <=> Y^2 = X^3 - 1 (A=0, B=-1)
# omega1(E0) = int_1^infty dx / sqrt(4x^3 - 4) = (1/2) int_0^1 t^(-1/2) (1-t^3)^(-1/2) ...
# Sub x = u^(-1/3): dx = -(1/3) u^(-4/3) du, sqrt(4x^3-4) = 2 u^(-1/2) sqrt(1-u)
# => omega1(E0) = (1/6) int_0^1 u^(-5/6) (1-u)^(-1/2) du = (1/6) B(1/6, 1/2)
# = Gamma(1/6)Gamma(1/2)/(6 Gamma(2/3)). By duplication Gamma(1/6)Gamma(2/3) = 2^(2/3) sqrt(pi) Gamma(1/3),
# wait: Gamma(1/3)^3 / (2^(7/3) * pi): check numerically via Beta(1/6, 1/2)/6!
omega1_E0_cs = mp.gamma(mp.mpf(1) / 3) ** 3 / (mp.power(2, mp.mpf(7) / 3) * mp.pi)
omega1_E0_beta = mp.beta(mp.mpf(1) / 6, mp.mpf(1) / 2) / 6
err_E0_cs = abs(omega1_E0_cs - omega1_E0_beta)
check("I.1b Archimedean Chowla-Selberg on E0 (55 dps)",
      err_E0_cs < mp.mpf("1e-55"),
      f"omega1(E0) = {mp.nstr(omega1_E0_cs, 20)}, err = {mp.nstr(err_E0_cs, 4)}")

# Check Gamma(1/2) rewriting of both archimedean formulas:
# E1: omega1(E1) = (1 / (4 sqrt(2))) * Gamma(1/4)^2 / Gamma(1/2)
# E0: omega1(E0) = (1 / 2^(7/3))     * Gamma(1/3)^3 / Gamma(1/2)^2
check("I.1c Unified Gamma(1/2) denominator form for E1 & E0",
      abs(omega1_E1_cs - mp.gamma(mp.mpf(1)/4)**2 / (4 * mp.sqrt(2) * mp.gamma(mp.mpf(1)/2))) < mp.mpf("1e-55")
      and abs(omega1_E0_cs - mp.gamma(mp.mpf(1)/3)**3 / (mp.power(2, mp.mpf(7)/3) * mp.gamma(mp.mpf(1)/2)**2)) < mp.mpf("1e-55"))

# I.2: Exact p-adic Gross-Koblitz / Morita Gamma_p Frobenius unit-root & trace checks on E1 (j=1728) to O(p^4)!
# Formula: pi_p(E1) = Gamma_p(1/4) * Gamma_p(1/2) / Gamma_p(3/4)
#                   = omega(2)^((p-1)/2) * Gamma_p(1/4)^2 / Gamma_p(1/2)   (mod p^4)
# and a_p(E1) = pi_p(E1) + p / pi_p(E1)  (exact in Z_p, verified mod p^4!)
print("\n--- I.2: Gross-Koblitz on E1: Y^2 = X^3 - X (p == 1 mod 4, prec = O(p^4)) ---")
prec = 4
for p in [5, 13, 17, 29, 37, 41]:
    mod = p ** prec
    ap = ap_weierstrass(-1, 0, p)
    g14 = morita_gamma_p(Fraction(1, 4), p, prec)
    g12 = morita_gamma_p(Fraction(1, 2), p, prec)
    g34 = morita_gamma_p(Fraction(3, 4), p, prec)

    # Check reflection formulas mod p^4:
    # Gamma_p(1/2)^2 == -1 (mod p^4) for p == 1 mod 4
    check(f"I.2 refl Gamma_{p}(1/2)^2 == -1 mod {p}^{prec}",
          (g12 * g12) % mod == (-1) % mod)
    # Gamma_p(1/4)*Gamma_p(3/4) == (-1)^((3p+1)/4) = -(2/p) mod p^4
    leg2 = legendre(2, p)
    check(f"I.2 refl Gamma_{p}(1/4)*Gamma_{p}(3/4) == -(2/{p}) mod {p}^{prec}",
          (g14 * g34) % mod == (-leg2) % mod)

    # Two equivalent formulas for pi_p(E1):
    pi_p_form1 = (g14 * g12 * pow(g34, -1, mod)) % mod
    w2_half = pow(teichmuller(2, p, prec), (p - 1) // 2, mod)
    assert w2_half == leg2 % mod
    pi_p_form2 = (w2_half * g14 * g14 * pow(g12, -1, mod)) % mod
    check(f"I.2 E1 p={p}: two Gamma_p forms of pi_p agree mod {p}^{prec}",
          pi_p_form1 == pi_p_form2)

    # EXACT Frobenius trace identity: pi_p + p / pi_p == a_p(E1) (mod p^4)!!
    trace_gk = (pi_p_form1 + p * pow(pi_p_form1, -1, mod)) % mod
    check(f"I.2 E1 p={p}: pi_p + p/pi_p == a_p(E1)={ap} mod {p}^{prec}",
          trace_gk == ap % mod,
          f"pi_p = {pi_p_form1} mod {mod}, ap = {ap}")

    # Verify exact agreement with the Honda/Cartier unit root of E1, F_{-1,q;E1} (cq=p), F_{-2,q;E1} (cq=p)!
    if p in [5, 13, 17]:
        for s_lbl, m_val, cq_val in [("E1 (c_q=0)", 1, 0), ("F_{-1,q;E1} (c_q=p)", 1, p), ("F_{-2,q;E1} (c_q=p)", 2, p)]:
            a_p1 = deformed_cm_coeff_mod(p, 2, m_val, cq_val, p, 3)
            a_p2 = deformed_cm_coeff_mod(p ** 2, 2, m_val, cq_val, p, 3)
            a_p3 = deformed_cm_coeff_mod(p ** 3, 2, m_val, cq_val, p, 3)
            ok_h1 = (a_p1 - ap) % p == 0
            ok_h2 = (a_p2 - ap * a_p1 + p * 1) % (p ** 2) == 0
            ok_h3 = (a_p3 - ap * a_p2 + p * a_p1) % (p ** 3) == 0
            unit_ratio = (a_p3 * pow(a_p2, -1, p ** 2)) % (p ** 2)
            check(f"I.2 {s_lbl} p={p}: Honda unit root == Gross-Koblitz pi_p mod {p}^2",
                  ok_h1 and ok_h2 and ok_h3 and unit_ratio == pi_p_form1 % (p ** 2),
                  f"a_{{p^3}}/a_{{p^2}} = {unit_ratio}, pi_p mod p^2 = {pi_p_form1 % (p**2)}")

# I.3: Exact p-adic Gross-Koblitz / Morita Gamma_p Frobenius unit-root & trace checks on E0 (j=0) to O(p^4)!
# Formula: pi_p(E0) = (-1)^((p-1)/2) * Gamma_p(1/3) * Gamma_p(1/2) / Gamma_p(5/6)
#                   = omega(2)^((p-1)/3) * Gamma_p(1/3)^3 / Gamma_p(1/2)^2   (mod p^4)
# and a_p(E0) = pi_p(E0) + p / pi_p(E0) (mod p^4)!
print("\n--- I.3: Gross-Koblitz on E0: Y^2 = X^3 - 1 (p == 1 mod 3, prec = O(p^4)) ---")
for p in [7, 13, 19, 31, 37]:
    mod = p ** prec
    ap = ap_weierstrass(0, -1, p)
    g13 = morita_gamma_p(Fraction(1, 3), p, prec)
    g12 = morita_gamma_p(Fraction(1, 2), p, prec)
    g56 = morita_gamma_p(Fraction(5, 6), p, prec)

    sign_neg1 = 1 if ((p - 1) // 2) % 2 == 0 else -1
    # Check Gamma_p(1/2)^2 == -sign_neg1 = (-1)^((p+1)/2) mod p^4
    check(f"I.3 refl Gamma_{p}(1/2)^2 == (-1)^((p+1)/2) mod {p}^{prec}",
          (g12 * g12) % mod == (-sign_neg1) % mod)

    g16 = morita_gamma_p(Fraction(1, 6), p, prec)
    g23 = morita_gamma_p(Fraction(2, 3), p, prec)
    pi_p_beta = (g16 * g12 * pow(g23, -1, mod)) % mod
    pi_p_form1 = (sign_neg1 * g13 * g12 * pow(g56, -1, mod)) % mod
    w2_third = pow(teichmuller(2, p, prec), (p - 1) // 3, mod)
    pi_p_form2 = (w2_third * pow(g13, 3, mod) * pow(g12 * g12, -1, mod)) % mod
    check(f"I.3 E0 p={p}: all three Gamma_p forms (1/6-2/3, 1/3-5/6, Gamma_p(1/3)^3) agree mod {p}^{prec}",
          pi_p_form1 == pi_p_form2 == pi_p_beta)

    trace_gk = (pi_p_form1 + p * pow(pi_p_form1, -1, mod)) % mod
    check(f"I.3 E0 p={p}: pi_p + p/pi_p == a_p(E0)={ap} mod {p}^{prec}",
          trace_gk == ap % mod,
          f"pi_p = {pi_p_form1} mod {mod}, ap = {ap}")

    if p in [7, 13, 19]:
        for s_lbl, cq_val in [("E0 (c_q=0)", 0), ("F_{-3,q;E0} (c_q=p)", p)]:
            a_p1 = deformed_cm_coeff_mod(p, 3, 3, cq_val, p, 3)
            a_p2 = deformed_cm_coeff_mod(p ** 2, 3, 3, cq_val, p, 3)
            a_p3 = deformed_cm_coeff_mod(p ** 3, 3, 3, cq_val, p, 3)
            ok_h1 = (a_p1 - ap) % p == 0
            ok_h2 = (a_p2 - ap * a_p1 + p * 1) % (p ** 2) == 0
            ok_h3 = (a_p3 - ap * a_p2 + p * a_p1) % (p ** 3) == 0
            unit_ratio = (a_p3 * pow(a_p2, -1, p ** 2)) % (p ** 2)
            check(f"I.3 {s_lbl} p={p}: Honda unit root == Gross-Koblitz pi_p mod {p}^2",
                  ok_h1 and ok_h2 and ok_h3 and unit_ratio == pi_p_form1 % (p ** 2),
                  f"a_{{p^3}}/a_{{p^2}} = {unit_ratio}, pi_p mod p^2 = {pi_p_form1 % (p**2)}")

# I.4: Bonus Gross-Koblitz check for the s = -2, c_q = +1 CM-matched curve y^2 = 1 - t^8 (p == 1 mod 8)!
# Differential dt / sqrt(1 - t^8) = sum_{k>=0} binom(2k, k) / 4^k * t^{8k} dt.
# Its +i-eigenspace Frobenius unit root at p == 1 mod 8 should be -J(chi_8, chi_p) = Gamma_p(1/8)*Gamma_p(1/2)/Gamma_p(5/8)!
print("\n--- I.4: Bonus Gross-Koblitz for s=-2, c_q=+1 curve dt/sqrt(1-t^8) (p == 1 mod 8) ---")
for p in [17, 41]:
    prec8 = 3 if p == 17 else 2
    mod8 = p ** prec8
    g18 = morita_gamma_p(Fraction(1, 8), p, prec8)
    g12 = morita_gamma_p(Fraction(1, 2), p, prec8)
    g58 = morita_gamma_p(Fraction(5, 8), p, prec8)
    k1 = (p - 1) // 8
    k2 = (p * p - 1) // 8
    ap_c8 = binom_half_mod(k1, p, prec8)
    ap2_c8 = binom_half_mod(k2, p, prec8)
    if prec8 == 3:
        k3 = (p ** 3 - 1) // 8
        ap3_c8 = binom_half_mod(k3, p, prec8)
        u_p_series = (ap3_c8 * pow(ap2_c8, -1, mod8)) % mod8
    else:
        u_p_series = (ap2_c8 * pow(ap_c8, -1, mod8)) % mod8
    gk_raw = (g18 * g12 * pow(g58, -1, mod8)) % mod8
    check(f"I.4 y^2=1-t^8 p={p}: Honda unit root == +Gamma_p(1/8)Gamma_p(1/2)/Gamma_p(5/8) mod {p}^{prec8}",
          u_p_series == gk_raw,
          f"u_p(series)={u_p_series}, gk_raw={gk_raw}")


# =============================================================================
# PART II: MOD-p ARITHMETIC OF BIELLIPTIC COMPANION E' AND LOGISTIC BELYI MAP
# =============================================================================
print("\n" + "=" * 78)
print("PART II: Bielliptic Companion E' & Mixed Ordinary/Supersingular Splitting")
print("=" * 78)

# II.1: Exact SymPy verification of birational map C -> E' and short Weierstrass invariants
A_sym, B_sym, z_sym, Y_sym = sp.symbols("A B z Y")
X_sym = z_sym ** 2
Xp_sym = B_sym / X_sym + A_sym / 3
Yp_sym = B_sym * Y_sym / z_sym ** 3
Ap_sym = -A_sym ** 2 / 3
Bp_sym = 2 * A_sym ** 3 / 27 + B_sym ** 2
diff_weier = sp.simplify(Yp_sym ** 2 - (Xp_sym ** 3 + Ap_sym * Xp_sym + Bp_sym)
                         - (B_sym ** 2 / z_sym ** 6) * (Y_sym ** 2 - (z_sym ** 6 + A_sym * z_sym ** 2 + B_sym)))
check("II.1a Exact SymPy birational Weierstrass identity for E' (zero twist)",
      diff_weier == 0)

# Discriminant and j-invariant check
Delta_E = -16 * (4 * A_sym ** 3 + 27 * B_sym ** 2)
Delta_Ep = sp.factor(-16 * (4 * Ap_sym ** 3 + 27 * Bp_sym ** 2))
j_E = sp.simplify(1728 * 4 * A_sym ** 3 / (4 * A_sym ** 3 + 27 * B_sym ** 2))
j_Ep = sp.simplify(1728 * 4 * Ap_sym ** 3 / (4 * Ap_sym ** 3 + 27 * Bp_sym ** 2))
j_formula = sp.simplify(j_E ** 2 / (4 * (j_E - 1728)))
check("II.1b Exact SymPy companion discriminant Delta(E') = B^2 * Delta(E) and j(E') = j^2/(4(j-1728))",
      sp.simplify(Delta_Ep - B_sym ** 2 * Delta_E) == 0 and sp.simplify(j_Ep - j_formula) == 0,
      f"Delta(E')/Delta(E) = {sp.simplify(Delta_Ep / Delta_E)}")

# II.2: Exact finite-field factorization #C(F_p) = p + 1 - a_p(E) - a_p(E') across generic & special curves
primes_part2 = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]

# Test curves (A, B, name):
test_curves = [
    (-6, 4, "E_3456 (j=3456, non-CM -> E' j'=1728 CM)"),
    (-3, 1, "E_2304 (j=2304, fixed pt -> E' = twist_{-1}(E))"),
    (0, -1, "E_0 (j=0, Eisenstein -> E' = twist_{-1}(E_0))"),
    (-1, 1, "E_gen (Y^2=X^3-X+1, j=6912/23, generic non-CM)"),
]

for A_val, B_val, label in test_curves:
    all_ok = True
    for p in primes_part2:
        disc_num = (4 * A_val ** 3 + 27 * B_val ** 2) % p
        if B_val % p == 0 or disc_num == 0:
            continue
        Ap_val = (-A_val * A_val * pow(3, -1, p)) % p
        Bp_val = (2 * (A_val ** 3) * pow(27, -1, p) + B_val * B_val) % p
        ap_E = ap_weierstrass(A_val, B_val, p)
        ap_Ep = ap_weierstrass(Ap_val, Bp_val, p)
        nC = count_bielliptic_C(A_val, B_val, p)
        if nC != p + 1 - ap_E - ap_Ep:
            all_ok = False
            print(f"   MISMATCH on {label} at p={p}: #C={nC}, p+1-aE-aEp={p+1-ap_E-ap_Ep}")
    check(f"II.2 #C(F_p) == p + 1 - a_p(E) - a_p(E') on {label} (p=5..53)", all_ok)

# II.3: Explicit Mixed Ordinary/Supersingular Splitting Table at j = 3456!
# E_3456: Y^2 = X^3 - 6X + 4, E'_3456: Y'^2 = X'^3 - 12 X' (CM by Z[i]!)
print("\n--- II.3: Mixed Ordinary/Supersingular Splitting at j = 3456 (p = 5..53) ---")
mixed_ord_ss = []
both_ord = []
ss_E_ord_Ep = []
for p in primes_part2:
    ap_E = ap_weierstrass(-6, 4, p)
    ap_Ep = ap_weierstrass(-12, 0, p)
    ord_E = (ap_E % p != 0)
    ord_Ep = (ap_Ep % p != 0)
    if p % 4 == 3:
        assert ap_Ep == 0  # E' is ALWAYS supersingular at p == 3 mod 4!
    else:
        assert ap_Ep != 0  # E' is ALWAYS ordinary at p == 1 mod 4!
    if ord_E and not ord_Ep:
        mixed_ord_ss.append((p, ap_E, ap_Ep))
    elif ord_E and ord_Ep:
        both_ord.append((p, ap_E, ap_Ep))
    elif not ord_E and ord_Ep:
        ss_E_ord_Ep.append((p, ap_E, ap_Ep))
    print(f"  p={p:2d} (mod 4 = {p%4}): a_p(E_3456)={ap_E:3d} ({'ORD' if ord_E else 'SS '}), "
          f"a_p(E'_3456)={ap_Ep:3d} ({'ORD' if ord_Ep else 'SS '}), "
          f"#C(F_p)={p + 1 - ap_E - ap_Ep:3d}")

check("II.3a E'_3456 is supersingular for ALL p == 3 mod 4 (p=7..47)",
      all(ap_weierstrass(-12, 0, p) == 0 for p in primes_part2 if p % 4 == 3))
check("II.3b Mixed (E ordinary, E' supersingular) splitting occurs at p=7,11,19,23,31,43,47",
      len(mixed_ord_ss) == 7,
      f"primes = {[x[0] for x in mixed_ord_ss]}")

# Also scan up to p = 500 to find the FIRST prime where E_3456 is supersingular while E'_3456 is ordinary!
reverse_mixed = []
for p in sp.primerange(5, 600):
    ap_E = ap_weierstrass(-6, 4, p)
    if ap_E == 0:
        ap_Ep = ap_weierstrass(-12, 0, p)
        reverse_mixed.append((p, p % 4, ap_E, ap_Ep))
check("II.3c All 4 p-rank pairs {(1,1),(1,0),(0,1),(0,0)} realized on C_3456 (witnesses p=5,7,257,71)",
      (ap_weierstrass(-6, 4, 5) == -2 and ap_weierstrass(-12, 0, 5) == -4)
      and (ap_weierstrass(-6, 4, 7) == -2 and ap_weierstrass(-12, 0, 7) == 0)
      and (ap_weierstrass(-6, 4, 257) == 0 and ap_weierstrass(-12, 0, 257) == -32)
      and (ap_weierstrass(-6, 4, 71) == 0 and ap_weierstrass(-12, 0, 71) == 0),
      f"SS primes of E_3456 in [5, 600): {reverse_mixed}")

# II.4: Exact quadratic-twist law at j = 2304 (fixed point) and j = 0 (Eisenstein)
ok_2304 = True
for p in primes_part2:
    ap_E = ap_weierstrass(-3, 1, p)
    ap_Ep = ap_weierstrass(-3, -1, p)
    if ap_Ep != legendre(-1, p) * ap_E:
        ok_2304 = False
    if p % 4 == 3:
        assert count_bielliptic_C(-3, 1, p) == p + 1
check("II.4a j=2304 fixed-point exact twist law: a_p(E') = (-1/p) a_p(E) & #C(F_p) = p+1 for ALL p==3 mod 4",
      ok_2304)

ok_0 = True
for p in primes_part2:
    ap_E = ap_weierstrass(0, -1, p)
    ap_Ep = ap_weierstrass(0, 1, p)
    if ap_Ep != legendre(-1, p) * ap_E:
        ok_0 = False
    if p % 3 == 2 or p % 12 == 7:
        assert count_bielliptic_C(0, -1, p) == p + 1
check("II.4b j=0 Eisenstein exact twist law: a_p(E'_0) = (-1/p) a_p(E_0) & #C_0(F_p) = p+1 for 3/4 of primes",
      ok_0)


# =============================================================================
# PART III: MOD-p REDUCTION OF P(tau) = 72 D^2 E_2 & SUPERSINGULAR NON-VANISHING
# =============================================================================
print("\n" + "=" * 78)
print("PART III: Mod-p Reduction of P(tau) = E_2^3 - 3 E_2 E_4 + 2 E_6 = 72 D^2 E_2")
print("=" * 78)

# Compute exact integer q-expansions of E2, E4, E6, Delta, P up to q^M
M_q = 60


def sigma_k(n, k):
    s = 0
    for d in range(1, int(math.isqrt(n)) + 1):
        if n % d == 0:
            s += d ** k
            if d * d != n:
                s += (n // d) ** k
    return s


E2_q = [1] + [-24 * sigma_k(n, 1) for n in range(1, M_q + 1)]
E4_q = [1] + [240 * sigma_k(n, 3) for n in range(1, M_q + 1)]
E6_q = [1] + [-504 * sigma_k(n, 5) for n in range(1, M_q + 1)]


def q_mul(a, b, deg):
    res = [0] * (deg + 1)
    for i in range(deg + 1):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(deg + 1 - i):
            res[i + j] += ai * b[j]
    return res


def q_pow(a, e, deg):
    res = [1] + [0] * deg
    base = a[:]
    while e > 0:
        if e & 1:
            res = q_mul(res, base, deg)
        base = q_mul(base, base, deg)
        e >>= 1
    return res


E2_3 = q_pow(E2_q, 3, M_q)
E2E4 = q_mul(E2_q, E4_q, M_q)
P_poly_q = [E2_3[n] - 3 * E2E4[n] + 2 * E6_q[n] for n in range(M_q + 1)]
P_dir_q = [0] + [-1728 * n * n * sigma_k(n, 1) for n in range(1, M_q + 1)]
check("III.1a Exact integer q-series P = E2^3 - 3 E2 E4 + 2 E6 == -1728 sum n^2 sigma_1(n) q^n (n<=60)",
      P_poly_q == P_dir_q)

# Verify Ramanujan-type congruences:
# (a) p | n => p^2 | c_P(n)
# (b) q == -1 mod p prime with q || n => p | c_P(n)
cong_ok = True
for p in [5, 7, 11, 13]:
    for n in range(1, M_q + 1):
        if n % p == 0 and P_dir_q[n] % (p * p) != 0:
            cong_ok = False
        for q_pr in sp.primerange(2, M_q + 1):
            if q_pr % p == p - 1 and n % q_pr == 0 and n % (q_pr * q_pr) != 0:
                if P_dir_q[n] % p != 0:
                    cong_ok = False
check("III.1b Ramanujan-type Fourier congruences for P(tau) across p = 5, 7, 11, 13 (n <= 60)",
      cong_ok)

# III.2: Construct exact Swinnerton-Dyer polynomials A_p(E4, E6), B_p(E4, E6), and P_p(E4, E6) mod p
# for p = 5, 7, 11, 13, 17, 19, and verify:
#   (i)   A_p(E4, E6) == 1 (mod p) in q-series
#   (ii)  B_p(E4, E6) == E2 (mod p) in q-series, AND B_p == 12 * partial_{p-1}(A_p) in F_p[E4, E6]
#   (iii) P_p(E4, E6) = B_p^3 - 3 B_p E4 A_p^2 + 2 E6 A_p^3 == P(tau) (mod p) in q-series
#   (iv)  Delta | P_p(E4, E6) in F_p[E4, E6]
#   (v)   gcd(A_p, P_p) == 1 in F_p[E4, E6] => EXACT Serre filtration w(P mod p) = 3p + 3
#         AND P_p NEVER vanishes at ANY supersingular j-invariant in F_p-bar!
E4_s, E6_s = sp.symbols("E4 E6")


def serre_deriv(poly_expr, wt, p):
    """Serre derivative partial_k on F_p[E4, E6]: partial_4(E4) = -E6/3, partial_6(E6) = -E4^2/2."""
    # By Leibniz rule: partial(F) = (dF/dE4)*(-E6/3) + (dF/dE6)*(-E4^2/2)
    inv3 = pow(3, -1, p)
    inv2 = pow(2, -1, p)
    d4 = sp.diff(poly_expr, E4_s)
    d6 = sp.diff(poly_expr, E6_s)
    res = sp.expand(d4 * (-E6_s * inv3) + d6 * (-E4_s ** 2 * inv2))
    return sp.Poly(res, E4_s, E6_s, modulus=p).as_expr()


def find_mod_form_poly(target_q, wt, p):
    """Find unique polynomial F(E4, E6) of weight `wt` in F_p[E4, E6] matching target_q mod p."""
    # Basis monomials E4^a E6^b with 4a + 6b = wt
    mons = []
    for b in range(wt // 6 + 1):
        rem = wt - 6 * b
        if rem % 4 == 0:
            mons.append((rem // 4, b))
    dim = len(mons)
    # Build matrix of q-series coeffs mod p
    cols = []
    for a, b in mons:
        ser = q_mul(q_pow(E4_q, a, M_q), q_pow(E6_q, b, M_q), M_q)
        cols.append([c % p for c in ser])
    # Solve linear system over GF(p) using first dim+10 rows
    rows = min(M_q + 1, dim + 10)
    M_mat = sp.Matrix([[cols[j][i] for j in range(dim)] for i in range(rows)])
    rhs = sp.Matrix([target_q[i] % p for i in range(rows)])
    # Use exact modular RREF via sympy.polys.matrices.DomainMatrix over GF(p)
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import GF
    K = GF(p)
    DM = DomainMatrix([[K(M_mat[i, j]) for j in range(dim)] + [K(rhs[i, 0])] for i in range(rows)],
                      (rows, dim + 1), K)
    R_dm, pivots = DM.rref()
    assert len(pivots) == dim and pivots[-1] == dim - 1
    sol = [int(R_dm[i, dim].element) % p for i in range(dim)]
    # Verify ALL M_q+1 coefficients!
    for i in range(M_q + 1):
        val = sum(sol[j] * cols[j][i] for j in range(dim)) % p
        assert val == target_q[i] % p, f"Failed at q^{i} for p={p}, wt={wt}"
    expr = sum(sol[j] * (E4_s ** a) * (E6_s ** b) for j, (a, b) in enumerate(mons))
    return sp.Poly(expr, E4_s, E6_s, modulus=p)


print("\n--- III.2: Swinnerton-Dyer polynomials A_p, B_p, P_p and supersingular non-vanishing ---")
one_q = [1] + [0] * M_q
Delta_poly = E4_s ** 3 - E6_s ** 2  # = 1728 Delta

for p in [5, 7, 11, 13, 17, 19]:
    Ap = find_mod_form_poly(one_q, p - 1, p)
    Bp = find_mod_form_poly(E2_q, p + 1, p)
    # Check exact Swinnerton-Dyer identity B_p == 12 * partial_{p-1}(A_p) mod p!
    rhs_sd = sp.Poly(12 * serre_deriv(Ap.as_expr(), p - 1, p), E4_s, E6_s, modulus=p)
    check(f"III.2 p={p:2d}: B_p == 12 * partial_{{p-1}}(A_p) in F_{p}[E4, E6]",
          Bp == rhs_sd)

    # Homogenized weight-(3p+3) cusp polynomial P_p = B_p^3 - 3 B_p E4 A_p^2 + 2 E6 A_p^3
    Pp_expr = sp.expand(Bp.as_expr() ** 3 - 3 * Bp.as_expr() * E4_s * Ap.as_expr() ** 2
                        + 2 * E6_s * Ap.as_expr() ** 3)
    Pp = sp.Poly(Pp_expr, E4_s, E6_s, modulus=p)
    # Evaluate Pp directly on (E4_q, E6_q) mod p up to q^60!
    def eval_poly_q(P_sym, p_mod):
        res = [0] * (M_q + 1)
        for (a, b), coeff in P_sym.terms():
            c = int(coeff) % p_mod
            if c == 0:
                continue
            term = q_mul(q_pow(E4_q, a, M_q), q_pow(E6_q, b, M_q), M_q)
            for idx in range(M_q + 1):
                res[idx] = (res[idx] + c * term[idx]) % p_mod
        return res

    Pp_q_eval = eval_poly_q(Pp, p)
    ok_q = all(Pp_q_eval[n] == P_dir_q[n] % p for n in range(M_q + 1))

    # Check Delta | Pp in F_p[E4, E6]
    Delta_mod = sp.Poly(Delta_poly, E4_s, E6_s, modulus=p)
    quo_D, rem_D = sp.div(Pp, Delta_mod, domain=sp.GF(p))
    ok_div_Delta = (rem_D == 0)

    # Check gcd(A_p, P_p) == 1 in F_p[E4, E6] (proving w(P mod p) = 3p + 3 AND non-vanishing at ALL SS j!)
    # Convert to univariate in t = E4^3 / E6^2 (after factoring out E4, E6 powers)
    # Wait: even simpler, compute polynomial gcd directly in GF(p)[E4, E6]!
    # Since both are weighted-homogeneous, substitute E6 = 1 (and check E6 = 0 separately: E4 = 1)!
    Ap_at_E6_1 = sp.Poly(Ap.as_expr().subs(E6_s, 1), E4_s, modulus=p)
    Pp_at_E6_1 = sp.Poly(Pp.as_expr().subs(E6_s, 1), E4_s, modulus=p)
    g1 = sp.gcd(Ap_at_E6_1, Pp_at_E6_1)
    # Also check E6 = 0 (j = 1728):
    Ap_at_E6_0 = int(Ap.as_expr().subs({E4_s: 1, E6_s: 0})) % p
    Pp_at_E6_0 = int(Pp.as_expr().subs({E4_s: 1, E6_s: 0})) % p
    ok_coprime = (g1.degree() == 0) and not (Ap_at_E6_0 == 0 and Pp_at_E6_0 == 0)

    # Compute exact F_p-rational roots on the j-line of P_p / Delta!
    # j = 1728 * E4^3 / (E4^3 - E6^2). On j-line: E4^3 / E6^2 = j / (j - 1728).
    # Express quo_D in terms of j (for p = 5, 7, 11, 13):
    ss_j = []
    p_zeros_j = []
    # Check j = 0 (E4 = 0, E6 = 1) and j = 1728 (E4 = 1, E6 = 0) and all other j in F_p:
    for j_val in range(p):
        if j_val == 0:
            e4v, e6v = 0, 1
        elif j_val == 1728 % p:
            e4v, e6v = 1, 0
        else:
            # Need e4^3 / e6^2 = j / (j - 1728) mod p.
            # Set r = j * (j - 1728)^(-1) mod p; choose e4 = r, e6 = r => e4^3/e6^2 = r^3/r^2 = r!!
            r = (j_val * pow((j_val - 1728) % p, -1, p)) % p
            e4v, e6v = r, r
        if int(Ap.as_expr().subs({E4_s: e4v, E6_s: e6v})) % p == 0:
            ss_j.append(j_val)
        if int(quo_D.as_expr().subs({E4_s: e4v, E6_s: e6v})) % p == 0:
            p_zeros_j.append(j_val)

    check(f"III.2 p={p:2d}: P_p matches P(tau) mod {p} (n<=60), Delta|P_p, gcd(A_p,P_p)=1 (w={3*p+3})",
          ok_q and ok_div_Delta and ok_coprime,
          f"SS j in F_p: {ss_j}; F_p-zeros of P_p/Delta: {p_zeros_j}")

    if p in [5, 7, 11, 13]:
        print(f"    p={p:2d}: A_p = {Ap.as_expr()}")
        print(f"          B_p = {Bp.as_expr()}")
        print(f"          P_p / Delta = {quo_D.as_expr()}")

# Special check for p=7: P_7 / Delta == 6 * (E4^3 - 2 E6^2) mod 7 (unique root j = 3456 == 5 mod 7!)
Ap7 = find_mod_form_poly(one_q, 6, 7)
Bp7 = find_mod_form_poly(E2_q, 8, 7)
Pp7 = sp.Poly(sp.expand(Bp7.as_expr()**3 - 3*Bp7.as_expr()*E4_s*Ap7.as_expr()**2 + 2*E6_s*Ap7.as_expr()**3),
              E4_s, E6_s, modulus=7)
q7, r7 = sp.div(Pp7, sp.Poly(Delta_poly, E4_s, E6_s, modulus=7), domain=sp.GF(7))
check("III.3 Exact p=7 miracle: P_7 == (E4^3 - E6^2)(E4^3 - 2 E6^2) == 6*Delta*(E4^3 - 2 E6^2) (root j=3456!)",
      q7 == sp.Poly(E4_s**3 - 2*E6_s**2, E4_s, E6_s, modulus=7) and r7 == 0)


# =============================================================================
# PART IV: ITERATED LOGISTIC BELYI DYNAMICS x' = 4x(1-x) ON THE j-LINE
# =============================================================================
print("\n" + "=" * 78)
print("PART IV: Iterated Logistic Belyi Map E -> E' -> E'' & Mod-p Orbits")
print("=" * 78)

j_sym, x_sym = sp.symbols("j x")
phi_j = j_sym ** 2 / (4 * (j_sym - 1728))
f_x = 4 * x_sym * (1 - x_sym)

# IV.1: Exact fixed points and period-2 cycle
f2_minus_x = sp.factor(f_x.subs(x_sym, f_x) - x_sym)
check("IV.1a Exact factorization f^(2)(x) - x = -x(4x-3)(16x^2-20x+5)",
      sp.expand(f2_minus_x - (-x_sym * (4 * x_sym - 3) * (16 * x_sym ** 2 - 20 * x_sym + 5))) == 0,
      f"f^(2)(x) - x = {f2_minus_x}")

j_plus = sp.Rational(3456, 5) * (5 - sp.sqrt(5))
j_minus = sp.Rational(3456, 5) * (5 + sp.sqrt(5))
check("IV.1b Exact Q(sqrt(5)) period-2 j-cycle: phi(j_+) = j_- and phi(j_-) = j_+",
      sp.simplify(phi_j.subs(j_sym, j_plus) - j_minus) == 0
      and sp.simplify(phi_j.subs(j_sym, j_minus) - j_plus) == 0,
      f"j_+ = {float(j_plus):.6f}, j_- = {float(j_minus):.6f}")

# IV.2: Exact pre-images of j = 1728 (x = 1) at depths 1, 2, 3 and exceptional fixed point j = 0
# Depth 1: f(x) = 1 => x = 1/2 => j = 3456 (mult 2)
pre1_x = sp.solve(f_x - 1, x_sym)
pre1_j = [sp.simplify(1728 / xv) for xv in pre1_x]
# Depth 2: f(f(x)) = 1 => 4x(1-x) = 1/2 => x = (2 +/- sqrt(2))/4 => j = 3456(2 -/+ sqrt(2))
pre2_x = sp.solve(f_x - sp.Rational(1, 2), x_sym)
pre2_j = [sp.simplify(1728 / xv) for xv in pre2_x]
# Depth 3: f(f(f(x))) = 1 => 4x(1-x) = (2 +/- sqrt(2))/4
pre3_poly_x = sp.factor(sp.expand((4 * x_sym * (1 - x_sym) - sp.Rational(1, 2)) ** 2 - sp.Rational(1, 8)))
# Wait: 4x(1-x) = (2 +/- sqrt(2))/4 => (4x(1-x) - 1/2)^2 = 1/8 => 128 x^4 - 256 x^3 + 160 x^2 - 32 x + 1 = 0!
# Substitute x = 1728/j to get exact minimal quartic for depth-3 pre-images in j:
pre3_poly_j = sp.Poly(sp.numer(sp.together(pre3_poly_x.subs(x_sym, 1728 / j_sym))), j_sym)
# Verify Chebyshev formula j = 1728 / sin^2((2k+1)pi / 16) for k=0,1,2,3!
pre3_trig_ok = True
for k in range(4):
    jk = 1728 / mp.sin((2 * k + 1) * mp.pi / 16) ** 2
    j1 = jk ** 2 / (4 * (jk - 1728))
    j2 = j1 ** 2 / (4 * (j1 - 1728))
    j3 = j2 ** 2 / (4 * (j2 - 1728))
    if abs(j3 - 1728) > mp.mpf("1e-50"):
        pre3_trig_ok = False
    # Also check minimal quartic vanishes at jk:
    poly_val = sum(mp.mpf(int(c)) * jk ** d for (d,), c in pre3_poly_j.terms())
    if abs(poly_val) > mp.mpf("1e-35"):
        pre3_trig_ok = False

check("IV.2a Depth-1,2,3 pre-images of j=1728: {3456}, {3456(2+/-sqrt(2))}, and exact Chebyshev quartic (50 dps)",
      pre1_j == [3456]
      and set(pre2_j) == {3456 * (2 - sp.sqrt(2)), 3456 * (2 + sp.sqrt(2))}
      and pre3_trig_ok,
      f"depth-3 quartic in x: {pre3_poly_x}")

# Check exceptional fixed point j = 0: phi(j) = 0 <=> j = 0 (multiplicity 2)
check("IV.2b j = 0 is a totally ramified exceptional fixed point (phi^(-1)(0) = {0} only)",
      sp.solve(sp.numer(phi_j), j_sym) == [0])

# IV.3: Mod-p orbit graphs of phi(j) = j^2 / (4(j-1728)) on P^1(F_p) & supersingular transitions!
print("\n--- IV.3: Mod-p Functional Graph of E -> E' on P^1(F_p) & Supersingular Transitions ---")


def ss_j_in_Fp(p):
    """Exact list of supersingular j-invariants in F_p (via A_p(E4, E6) = 0)."""
    Ap = find_mod_form_poly(one_q, p - 1, p)
    res = []
    for jv in range(p):
        if jv == 0:
            e4v, e6v = 0, 1
        elif jv == 1728 % p:
            e4v, e6v = 1, 0
        else:
            r = (jv * pow((jv - 1728) % p, -1, p)) % p
            e4v, e6v = r, r
        if int(Ap.as_expr().subs({E4_s: e4v, E6_s: e6v})) % p == 0:
            res.append(jv)
    return res


def phi_mod_p(jv, p):
    if jv is None:  # infinity
        return None
    denom = (4 * (jv - 1728)) % p
    if denom == 0:
        return None  # j = 1728 -> infinity
    return (jv * jv * pow(denom, -1, p)) % p


ss_transitions_found = 0
for p in [5, 7, 11, 13, 17, 19, 23]:
    ss = set(ss_j_in_Fp(p))
    # Classify transitions from F_p-rational SS j-invariants:
    ss_to_ss = []
    ss_to_ord = []
    ord_to_ss = []
    for jv in range(p):
        img = phi_mod_p(jv, p)
        if img is None:
            continue
        if jv in ss and img in ss:
            ss_to_ss.append((jv, img))
        elif jv in ss and img not in ss:
            ss_to_ord.append((jv, img))
        elif jv not in ss and img in ss:
            ord_to_ss.append((jv, img))
    if ss_to_ord or ord_to_ss:
        ss_transitions_found += 1
    print(f"  p={p:2d}: SS(F_p)={sorted(ss)} | SS->SS: {ss_to_ss} | SS->ORD: {ss_to_ord} | ORD->SS: {ord_to_ss}")

check("IV.3 Mod-p logistic companion switches SS <-> ORD explicitly across p = 7..23",
      ss_transitions_found >= 4)

# Also verify the exact mod-p behavior of the period-2 cycle j_+, j_- for p = 11, 19 (p == +/-1 mod 5):
ok_per2_modp = True
for p in [11, 19, 29, 31]:
    # Roots of 16 x^2 - 20 x + 5 == 0 mod p
    # x = (5 +/- sqrt(5)) / 8 mod p
    s5 = [r for r in range(p) if (r * r) % p == 5 % p]
    assert len(s5) == 2
    r5 = s5[0]
    inv8 = pow(8, -1, p)
    xp = ((5 + r5) * inv8) % p
    xm = ((5 - r5) * inv8) % p
    jp = (1728 * pow(xp, -1, p)) % p
    jm = (1728 * pow(xm, -1, p)) % p
    if not (phi_mod_p(jp, p) == jm and phi_mod_p(jm, p) == jp and jp != jm):
        ok_per2_modp = False
check("IV.4 Exact mod-p period-2 companion cycle (j_+ <-> j_-) over F_p for p == +/-1 mod 5 (11,19,29,31)",
      ok_per2_modp)

elapsed = time.perf_counter() - t0
print("\n" + "=" * 78)
print(f"SUMMARY: {PASS} PASSED, {FAIL} FAILED in {elapsed:.2f}s (<= 4 CPU threads)")
print("=" * 78)
assert FAIL == 0
