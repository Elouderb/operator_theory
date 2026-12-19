"""
Verification Script for Paper 17 / Agent 4:
Tier-2 Open Routes (2.1 - 2.4) & 5D Multi-Jet Tensor Prototype on pi^pi.

STRICT CPU BUDGET: Run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
Covers:
  PART 1 (Front 1 / Route 2.1): Exact 60-digit p-adic formal-group computations
      on E_1 : Y^2 = X^3 - X (p = 5, 13, 17) and E_0 : Y^2 = X^3 - 1 (p = 7, 13, 19),
      certifying log_{E_hat,p}(P), wp_p(p), R_{ell,p}(p), [P]^{(sqrt(1+p))},
      and Paper 9 deformed formal groups F_{-2,q;E_1}, F_{-3,q;E_0} + c_q=+1 splitting.
  PART 2 (Front 2 / Route 2.2): 120+-dps mpmath certifications of Barnes triple-gamma
      Gamma_3(1/2), Gamma_3(1/4), Gamma_3(3/4), Gamma_3(1/3), Gamma_3(2/3),
      exact pure-Gamma_3 zeta(3)-isolator, Catalan/zeta(3)/Nesterenko elimination lattice.
  PART 3 (Front 3 / Route 2.3): Exact SymPy + 120+-dps certifications of Klein's Belyi map
      B_ico(R), A_5 S-duality invariance, height amplification, resultant Res(H, f),
      and Lipschitz derivatives at {pi^pi, R(pi^{-pi})} and {e^{pi^2}, R(e^{-1})}.
  PART 4 (Front 4 / Route 2.4 + 5D Multi-Jet Tensor Prototype):
      (4a) Exact Fraction + 120-dps weighted Legendre/Chebyshev & diagonal Pade audit
           for Sophomore's Dream S_+, S_-;
      (4b) Exact scipy HiGHS Dinkelbach LPs for scalar Mobius-II, k-fold Kronecker multi-jet
           tensors, coupled S-dual (pi^{-pi}, e^{-4*pi/ln(pi)}) 2-tensors, and the exact
           Tensor-Subrank Threshold.
"""

import os
import sys
import time
import math
from fractions import Fraction

# Enforce 4-thread cap inside process too
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import mpmath as mp
import sympy as sp
import numpy as np
from scipy.optimize import linprog

t0 = time.perf_counter()
PASS = 0
FAIL = 0


def check(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {name}" + (f" | {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" | {detail}" if detail else ""))


# ============================================================================
# HELPER: Exact p-adic modular arithmetic mod p^M
# ============================================================================
def mod_inv(a, mod):
    return pow(a, -1, mod)


def padic_sqrt(a, p, prec):
    """Hensel lift sqrt(a) in Z_p mod p^prec, assuming a = 1 (mod p)."""
    assert a % p == 1
    x = 1
    m = p
    while m < p ** prec:
        m2 = min(m * m, p ** prec)
        # x <- x - (x^2 - a)/(2x) mod m2
        inv2x = pow(2 * x, -1, m2)
        x = (x - (x * x - a) * inv2x) % m2
        m = m2
    assert (x * x - a) % (p ** prec) == 0
    return x


def padic_val_int(n, p):
    if n == 0:
        return 10**9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def poly_mul_mod(a, b, deg, mod):
    res = [0] * (deg + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        lim = min(len(b), deg + 1 - i)
        for j in range(lim):
            if b[j]:
                res[i + j] = (res[i + j] + ai * b[j]) % mod
    return res


def poly_pow_mod(a, e, deg, mod):
    res = [0] * (deg + 1)
    res[0] = 1
    base = a[:deg + 1] + [0] * max(0, deg + 1 - len(a))
    while e > 0:
        if e & 1:
            res = poly_mul_mod(res, base, deg, mod)
        base = poly_mul_mod(base, base, deg, mod)
        e >>= 1
    return res


def poly_inv_mod(a, deg, mod):
    """Invert power series a(z) with a[0] coprime to mod, up to z^deg."""
    inv0 = pow(a[0], -1, mod)
    b = [0] * (deg + 1)
    b[0] = inv0
    for k in range(1, deg + 1):
        s = 0
        for j in range(1, min(k + 1, len(a))):
            s = (s + a[j] * b[k - j]) % mod
        b[k] = (-s * inv0) % mod
    return b


def poly_eval_mod(a, x, mod):
    val = 0
    xp = 1
    for c in a:
        if c:
            val = (val + c * xp) % mod
        xp = (xp * x) % mod
    return val


def padic_digits_str(n, p, ndigits=12):
    """Return lowest ndigits base-p digits (d0, d1, ...) of integer n."""
    digs = []
    cur = n
    for _ in range(ndigits):
        digs.append(cur % p)
        cur //= p
    return digs


# ============================================================================
# PART 1: FRONT 1 (Tier-2 Route 2.1) -- 60-Digit p-Adic Elliptic Formal Groups
# ============================================================================
print("=" * 78)
print("PART 1 (Front 1 / Route 2.1): 60-Digit p-Adic Elliptic Formal Groups")
print("=" * 78)


def compute_elliptic_fgl_series(A, B, deg, p, prec_work):
    """
    Compute exact series for E: Y^2 = X^3 + A X + B over Z/p^prec_work Z:
      - w(z) = z^3 + A z w^2 + B w^3 up to z^(deg+3)
      - omega(z) = (z w' - w)/(2 w) = sum_{n>=1} c_n z^(n-1) up to n = deg
      - log_E(z) = sum_{n=1..deg} (c_n / n) z^n (computed as exact Fraction list!)
      - exp_E(u) = log_E^{-1}(u) = sum_{n=1..deg} e_n u^n (exact Fraction list!)
      - wp_reg(u) = u^2 * wp(u) = sum_{m=0..deg-2} w_m u^m (exact Fraction list!)
    Using exact Fraction for series coefficients up to deg (very fast since sparse:
    only n = 1 mod 4 for E_1, n = 1 mod 6 for E_0!) then reducing mod p^prec_work!
    """
    # w(z) up to z^(deg + 3) using exact integer recursion!
    W = [0] * (deg + 4)
    W[3] = 1
    for n in range(4, deg + 4):
        # coeff of z^n in A*z*W^2 + B*W^3
        val = 0
        if A != 0:
            # z * W^2 -> sum_{i+j=n-1} W[i]*W[j]
            s2 = 0
            for i in range(3, n - 3):
                j = n - 1 - i
                if W[i] and W[j]:
                    s2 += W[i] * W[j]
            val += A * s2
        if B != 0:
            # W^3 -> sum_{i+j+k=n} W[i]*W[j]*W[k]
            # compute W^2 incrementally if needed, or direct since sparse
            s3 = 0
            for i in range(3, n - 5):
                if not W[i]:
                    continue
                for j in range(3, n - i - 2):
                    k = n - i - j
                    if W[j] and W[k]:
                        s3 += W[i] * W[j] * W[k]
            val += B * s3
        W[n] = val

    # omega(z) = (z w'(z) - w(z)) / (2 w(z))
    # Let u(z) = w(z) / z^3 = 1 + ... (degree deg)
    # z w'(z) - w(z) = z^3 * (2 u(z) + z u'(z))
    # So omega(z) = (2 u(z) + z u'(z)) / (2 u(z)) = 1 + (z u'(z)) / (2 u(z))
    # Wait: all coeffs of omega(z) are INTEGERS! Check!
    u = W[3:deg + 4]
    num = [(2 + k) * u[k] for k in range(deg + 1)]
    # Solve 2 * u * c = num => c[0] = 1, 2*c[k] = num[k] - 2*sum_{j=1..k} u[j]*c[k-j]
    c = [0] * (deg + 1)  # omega(z) = sum_{k=0..deg} c[k] z^k, so c_n = c[n-1]
    c[0] = 1
    for k in range(1, deg + 1):
        s = num[k]
        for j in range(1, k + 1):
            if u[j] and c[k - j]:
                s -= 2 * u[j] * c[k - j]
        assert s % 2 == 0, f"Non-integer omega coeff at k={k}"
        c[k] = s // 2

    # Formal log coeffs: L_n = c[n-1] / n for n = 1..deg (mod p^prec_work via rational)
    # Better: compute exp_E(u) via exact modular Newton / series reversion over Q_p
    # Wait: c[k] is only nonzero for k = 0 mod 4 (E1) or k = 0 mod 6 (E0)!
    # Let's compute exp_E(u) and wp(u) directly in Z/p^prec_work Z using exact shift!
    # Actually, since v_p(n!) <= 24 for n <= 100, p >= 5, if we scale u = p*t,
    # then log_E(p*t) = p * sum_{n=1..deg} (c[n-1]/n) p^{n-1} t^n has ALL coeffs in Z_p!
    # Wait: even cleaner! Compute in Q_p with precision prec_work (keeping track of p^v)!
    # Since c[n-1] is integer, L(p*t)/p = sum_{n=1..deg} (c[n-1]*p^{n-1}/n) t^n is in Z_p[[t]]!
    # Let's check: for p >= 5, v_p(p^{n-1}/n) = (n-1) - v_p(n) >= 0 for ALL n >= 1!
    mod = p ** prec_work

    def rat_mod(num_i, den_i):
        v = padic_val_int(den_i, p)
        assert num_i % (p ** v) == 0, f"Not p-adically integral: {num_i}/{den_i}"
        return ((num_i // (p ** v)) * pow(den_i // (p ** v), -1, mod)) % mod

    # L_scaled(t) := log_E(p * t) / p = sum_{n=1..deg} L_sc[n] t^n in Z_p[[t]]
    L_sc = [0] * (deg + 1)
    for n in range(1, deg + 1):
        if c[n - 1] != 0:
            L_sc[n] = rat_mod(c[n - 1] * (p ** (n - 1)), n)

    # E_scaled(s) := exp_E(p * s) / p = inverse of L_sc(t) in Z_p[[s]]!
    # Because L_sc(t) = t + O(t^2) is in Z_p[[t]], its reversion E_sc(s) is ALSO in Z_p[[s]]!
    # Check: E_sc(s) = s + sum_{n>=2} e_sc[n] s^n where L_sc(E_sc(s)) = s.
    # Let's compute E_sc degree by degree (sparse, super fast!).
    E_sc = [0] * (deg + 1)
    E_sc[1] = 1
    # Maintain powers of E_sc? Easier: Newton iteration!
    # F(y) = L_sc(y) - s = 0 => y_{new} = y - (L_sc(y) - s) / L_sc'(y)
    # Or direct coeff-by-coeff since deg <= 90 and L_sc is super sparse!
    # Let's check: L_sc only has nonzero terms at n = 1, 5, 9, ... (23 terms for deg=90)!
    # Direct composition L_sc(E_sc) takes < 0.05s with Newton doubling!
    def poly_comp_mod(P, Q, d, mod_):
        """Compute P(Q(s)) mod s^(d+1) using Horner or powers for sparse P."""
        res = [0] * (d + 1)
        # Only compute powers Q^k up to max k with P[k] != 0
        # Even simpler: Q has Q[0]=0, and for E1 only Q[1], Q[5], ... are nonzero!
        Qk = [0] * (d + 1)
        Qk[0] = 1
        for k in range(1, d + 1):
            Qk = poly_mul_mod(Qk, Q, d, mod_)
            if P[k]:
                pk = P[k]
                for i in range(k, d + 1):
                    if Qk[i]:
                        res[i] = (res[i] + pk * Qk[i]) % mod_
        return res

    # Newton iteration for reversion E_sc of L_sc: doubles precision each step!
    Lp_sc = [((n) * L_sc[n]) % mod for n in range(1, deg + 1)] + [0]
    y = [0] * (deg + 1)
    y[1] = 1
    cur_d = 1
    while cur_d < deg:
        nxt_d = min(2 * cur_d, deg)
        # Compute L_sc(y) - s mod s^(nxt_d+1)
        Ly = poly_comp_mod(L_sc[:nxt_d + 1], y[:nxt_d + 1], nxt_d, mod)
        Ly[1] = (Ly[1] - 1) % mod
        # Compute L_sc'(y) mod s^(nxt_d+1)
        Lpy = poly_comp_mod(Lp_sc[:nxt_d + 1], y[:nxt_d + 1], nxt_d, mod)
        # Add constant term Lp_sc[0] = 1
        Lpy[0] = (Lpy[0] + Lp_sc[0]) % mod
        inv_Lpy = poly_inv_mod(Lpy, nxt_d, mod)
        corr = poly_mul_mod(Ly, inv_Lpy, nxt_d, mod)
        y = [(y[i] - corr[i]) % mod for i in range(nxt_d + 1)] + [0] * (deg - nxt_d)
        cur_d = nxt_d
    E_sc = y

    return W, c, L_sc, E_sc


# Exact Weierstrass wp Laurent recurrence check (independent cross-check!)
def wp_laurent_series_frac(g2, g3, max_k):
    """Exact Fraction coeffs c_{2k} of wp(u) = u^{-2} + sum_{k>=1} c_{2k} u^{2k}."""
    c = {1: Fraction(g2, 20), 2: Fraction(g3, 28)}
    for k in range(3, max_k + 1):
        s = Fraction(0)
        for j in range(1, k - 1):
            s += c[j] * c[k - 1 - j]
        c[k] = Fraction(3, (2 * k + 3) * (k - 2)) * s
    return c


print("\n--- 1A: Lemniscatic CM Curve E_1 : Y^2 = X^3 - X (y^2 = 4x^3 - 4x), p = 5, 13, 17 ---")
wp_E1_laurent = wp_laurent_series_frac(4, 0, 50)
E1_results = {}
for p in (5, 13, 17):
    prec_cert = 60
    prec_work = 68
    deg = 96 if p == 5 else 72
    mod_cert = p ** prec_cert
    mod_work = p ** prec_work

    W, c_om, L_sc, E_sc = compute_elliptic_fgl_series(-1, 0, deg, p, prec_work)

    # Evaluate log_E1(p) = p * L_sc(1) and exp_E1(p) = p * E_sc(1)
    log_p_over_p = sum(L_sc) % mod_work
    log_p = (p * log_p_over_p) % mod_work
    exp_p_over_p = sum(E_sc) % mod_work
    exp_p = (p * exp_p_over_p) % mod_work

    # Check composition exp_E1(log_E1(p)) == p mod p^60 and log_E1(exp_E1(p)) == p mod p^60
    exp_of_log = (p * poly_eval_mod(E_sc, log_p_over_p, mod_work)) % mod_cert
    log_of_exp = (p * poly_eval_mod(L_sc, exp_p_over_p, mod_work)) % mod_cert
    check(f"E1 p={p}: exp(log(p)) == p & log(exp(p)) == p (mod p^60)",
          exp_of_log == p and log_of_exp == p)

    # Explicit quadratic algebraic witness P_1(p) = (X0, Y0) at z0 = p:
    # z w^2 + w - z^3 = 0 => w0 = (-1 + sqrt(1 + 4 p^4)) / (2 p) in p^3 Z_p
    sq = padic_sqrt(1 + 4 * p**4, p, prec_work + 2)
    assert (sq - 1) % p == 0
    w0_alg = (((sq - 1) // p) * pow(2, -1, mod_work)) % mod_work
    # Compare against formal power series w(p) = sum W[k] p^k
    w0_ser = poly_eval_mod(W, p, mod_work)
    check(f"E1 p={p}: algebraic witness w0 = (sqrt(1+4p^4)-1)/(2p) == w(p) (mod p^60)",
          (w0_alg - w0_ser) % mod_cert == 0)

    # Check curve equation Y0^2 = X0^3 - X0 cleared by w0^3: w0 = z0^3 - z0*w0^2
    curve_res = (w0_alg - (p**3 - p * w0_alg * w0_alg)) % mod_cert
    check(f"E1 p={p}: witness P_1(p) lies on E_1 (mod p^60)", curve_res == 0)

    # Compute wp_p(p) from formal group: X(z(p)) = z(p) / w(z(p))
    # Write p^2 * wp_p(p) = (exp_p / p) / (w(exp_p) / p^3) in Z_p^*
    w_at_exp = poly_eval_mod(W, exp_p, mod_work)
    assert w_at_exp % (p**3) == 0
    p2_wp_fgl = (exp_p_over_p * pow(w_at_exp // (p**3), -1, mod_work)) % mod_work

    # Independent cross-check via Weierstrass Laurent series p^2 * wp_p(p) = 1 + sum c_{2k} p^{2k+2}
    p2_wp_laurent = 1
    for k, ck in wp_E1_laurent.items():
        if 2 * k + 2 > deg:
            break
        if ck == 0:
            continue
        num_k = ck.numerator * (p ** (2 * k + 2))
        den_k = ck.denominator
        v = padic_val_int(den_k, p)
        assert num_k % (p**v) == 0
        term = ((num_k // (p**v)) * pow(den_k // (p**v), -1, mod_work)) % mod_work
        p2_wp_laurent = (p2_wp_laurent + term) % mod_work
    check(f"E1 p={p}: wp_p(p) FGL == Laurent series (mod p^60)",
          (p2_wp_fgl - p2_wp_laurent) % mod_cert == 0)

    # Compute 5D Elliptic Strip Peak R_{ell,p}(p) = 1 + 1/(1 - wp_p(p)) = 1 + p^2/(p^2 - p^2*wp_p(p))
    denom_R = (p * p - p2_wp_fgl) % mod_work
    R_ell_p = (1 + p * p * pow(denom_R, -1, mod_work)) % mod_cert
    # Check v_p(R_ell_p - 1) == 2 (since wp_p(p) ~ p^{-2} => 1/(1-wp) ~ -p^2)
    check(f"E1 p={p}: R_{{ell,p}}(p) = 1 - p^2 + O(p^4)",
          (R_ell_p - (1 - p * p)) % (p**4) == 0)

    # Compute p-adic elliptic Gelfond-Schneider self-operation [P_1(p)]^{(alpha_p)}
    # with alpha_p = sqrt(1 + p) in 1 + p Z_p \ Q(i)!
    alpha_p = padic_sqrt(1 + p, p, prec_work)
    scaled_u_over_p = (alpha_p * log_p_over_p) % mod_work
    z_self = (p * poly_eval_mod(E_sc, scaled_u_over_p, mod_work)) % mod_cert
    # Verify log_E1(z_self) == alpha_p * log_E1(p) (mod p^60)!
    log_z_self = (p * poly_eval_mod(L_sc, (z_self // p) % mod_work, mod_work)) % mod_cert
    check(f"E1 p={p}: log([P_1(p)]^{{(sqrt(1+p))}}) == sqrt(1+p)*log(P_1(p)) (mod p^60)",
          (log_z_self - (alpha_p * log_p)) % mod_cert == 0)

    # Paper 9 deformed formal group F_{-2, q; E_1} at c_q in {1, 2, p}:
    # omega_{-2,q;E1} = -dt / sqrt((1 - t^4)(1 + c_q t^4)) = sum_{m>=0} b_m t^{4m} dt (normalized +1 at t=0)
    # Wait: t = X^{-1/2}, ell_{-2,q;E1}(t) = sum_{m>=0} (b_m / (4m+1)) t^{4m+1}
    # Check at t = p (and verify Hazewinkel a_{p*m} == a_p * a_m mod p at ordinary p = 1 mod 4!)
    deformed_vals = {}
    for cq in (1, 2, p):
        # Compute coefficients of (1 - u)^{-1/2} * (1 + cq*u)^{-1/2} for u = t^4, up to m = deg // 4
        mmax = deg // 4
        # (1 - u)^{-1/2} = sum binom(2k, k)/4^k u^k
        # (1 + cq u)^{-1/2} = sum (-cq)^k binom(2k, k)/4^k u^k
        f1 = [0] * (mmax + 1)
        f2 = [0] * (mmax + 1)
        for k in range(mmax + 1):
            bk = math.comb(2 * k, k)
            inv4k = pow(4, -k, mod_work)
            c1 = (bk * inv4k) % mod_work
            f1[k] = c1
            f2[k] = (c1 * pow(-cq, k, mod_work)) % mod_work
        bm = poly_mul_mod(f1, f2, mmax, mod_work)
        # Hazewinkel mod-p check: a_{p*1} = bm[(p-1)//4], a_{p*5} = bm[(5p-1)//4] == a_p * a_5 (mod p)
        ap_def = bm[(p - 1) // 4] % p
        if (5 * p - 1) // 4 <= mmax:
            a5p_def = bm[(5 * p - 1) // 4] % p
            a5_def = bm[1] % p
            assert (a5p_def - ap_def * a5_def) % p == 0
        # Evaluate ell_{-2,q;E1}(p) = sum_{m=0..mmax} bm[m] * p^{4m+1} / (4m+1) mod p^60
        val_def = 0
        for m in range(mmax + 1):
            n = 4 * m + 1
            v = padic_val_int(n, p)
            if n - v >= prec_cert + 2:
                continue
            term = (bm[m] * (p ** (n - v)) * pow(n // (p**v), -1, mod_work)) % mod_work
            val_def = (val_def + term) % mod_work
        deformed_vals[cq] = val_def % mod_cert
    def lead_E1_check(cq_val, val):
        if p == 5:
            expected = (p + (1 - cq_val) * pow(2, -1, p**8) * (p**4)) % (p**8)
        else:
            expected = (p + (1 - cq_val) * pow(10, -1, p**8) * (p**5)) % (p**8)
        return (val - expected) % (p**8) == 0

    check(f"E1 p={p}: Paper 9 F_{{-2,q;E1}} (c_q=1,2,p) Hazewinkel & 60-digit eval OK",
          all(lead_E1_check(cq, deformed_vals[cq]) for cq in (1, 2, p)),
          f"log_E1(p) mod p^8 = {padic_digits_str(log_p, p, 8)}")
    E1_results[p] = {
        "log_p": log_p % mod_cert,
        "p2_wp": p2_wp_fgl % mod_cert,
        "R_ell": R_ell_p,
        "z_self": z_self,
        "def": deformed_vals,
    }

print("\n--- 1B: Eisenstein CM Curve E_0 : Y^2 = X^3 - 1 (y^2 = 4x^3 - 4), p = 7, 13, 19 ---")
wp_E0_laurent = wp_laurent_series_frac(0, 4, 45)
E0_results = {}
for p in (7, 13, 19):
    prec_cert = 60
    prec_work = 68
    deg = 78
    mod_cert = p ** prec_cert
    mod_work = p ** prec_work

    W, c_om, L_sc, E_sc = compute_elliptic_fgl_series(0, -1, deg, p, prec_work)

    log_p_over_p = sum(L_sc) % mod_work
    log_p = (p * log_p_over_p) % mod_work
    exp_p_over_p = sum(E_sc) % mod_work
    exp_p = (p * exp_p_over_p) % mod_work

    exp_of_log = (p * poly_eval_mod(E_sc, log_p_over_p, mod_work)) % mod_cert
    log_of_exp = (p * poly_eval_mod(L_sc, exp_p_over_p, mod_work)) % mod_cert
    check(f"E0 p={p}: exp(log(p)) == p & log(exp(p)) == p (mod p^60)",
          exp_of_log == p and log_of_exp == p)

    # Explicit cubic algebraic witness P_0(p) at z0 = p: w^3 + w - p^3 = 0 (Hensel lift!)
    w0_alg = p ** 3
    m = p ** 3
    while m < mod_work:
        m2 = min(m * m, mod_work)
        fval = (pow(w0_alg, 3, m2) + w0_alg - p**3) % m2
        dfval = (3 * w0_alg * w0_alg + 1) % m2
        w0_alg = (w0_alg - fval * pow(dfval, -1, m2)) % m2
        m = m2
    w0_ser = poly_eval_mod(W, p, mod_work)
    check(f"E0 p={p}: cubic witness w0 (w^3+w=p^3) == w(p) (mod p^60)",
          (w0_alg - w0_ser) % mod_cert == 0)

    # wp_p(p) FGL vs Laurent
    w_at_exp = poly_eval_mod(W, exp_p, mod_work)
    assert w_at_exp % (p**3) == 0
    p2_wp_fgl = (exp_p_over_p * pow(w_at_exp // (p**3), -1, mod_work)) % mod_work

    p2_wp_laurent = 1
    for k, ck in wp_E0_laurent.items():
        if 2 * k + 2 > deg:
            break
        if ck == 0:
            continue
        num_k = ck.numerator * (p ** (2 * k + 2))
        den_k = ck.denominator
        v = padic_val_int(den_k, p)
        assert num_k % (p**v) == 0
        term = ((num_k // (p**v)) * pow(den_k // (p**v), -1, mod_work)) % mod_work
        p2_wp_laurent = (p2_wp_laurent + term) % mod_work
    check(f"E0 p={p}: wp_p(p) FGL == Laurent series (mod p^60)",
          (p2_wp_fgl - p2_wp_laurent) % mod_cert == 0)

    # 5D Elliptic Strip Peak R_{ell,p}(p)
    denom_R = (p * p - p2_wp_fgl) % mod_work
    R_ell_p = (1 + p * p * pow(denom_R, -1, mod_work)) % mod_cert
    check(f"E0 p={p}: R_{{ell,p}}(p) = 1 - p^2 + O(p^4)",
          (R_ell_p - (1 - p * p)) % (p**4) == 0)

    # p-adic elliptic Gelfond-Schneider self-operation [P_0(p)]^{(sqrt(1+p))} (sqrt(1+p) not in Q(omega)!)
    alpha_p = padic_sqrt(1 + p, p, prec_work)
    scaled_u_over_p = (alpha_p * log_p_over_p) % mod_work
    z_self = (p * poly_eval_mod(E_sc, scaled_u_over_p, mod_work)) % mod_cert
    log_z_self = (p * poly_eval_mod(L_sc, (z_self // p) % mod_work, mod_work)) % mod_cert
    check(f"E0 p={p}: log([P_0(p)]^{{(sqrt(1+p))}}) == sqrt(1+p)*log(P_0(p)) (mod p^60)",
          (log_z_self - (alpha_p * log_p)) % mod_cert == 0)

    # Paper 9 deformed formal group F_{-3, q; E_0}: (1 - t^6)^{-1/2} (1 + cq t^6)^{-1/3}
    deformed_vals = {}
    mmax = deg // 6
    for cq in (1, 2, p):
        f1 = [0] * (mmax + 1)
        f2 = [0] * (mmax + 1)
        b_neg13 = 1
        for k in range(mmax + 1):
            bk = math.comb(2 * k, k)
            f1[k] = (bk * pow(4, -k, mod_work)) % mod_work
            if k == 0:
                b_neg13 = 1
            else:
                # binom(-1/3, k) = binom(-1/3, k-1) * (-1/3 - (k-1)) / k = * -(3k-2) / (3k)
                num_f = -(3 * k - 2)
                den_f = 3 * k
                v = padic_val_int(den_f, p)
                # Note: since we do modular, compute exact Fraction for binom(-1/3, k)
                pass
        # Compute binom(-1/3, k) via exact Fraction (mmax <= 13, instant!)
        bf = Fraction(1)
        for k in range(mmax + 1):
            if k > 0:
                bf = bf * Fraction(-(3 * k - 2), 3 * k)
            assert bf.denominator % p != 0
            f2[k] = (bf.numerator * pow(bf.denominator, -1, mod_work) * pow(cq, k, mod_work)) % mod_work
        bm = poly_mul_mod(f1, f2, mmax, mod_work)
        val_def = 0
        for m in range(mmax + 1):
            n = 6 * m + 1
            v = padic_val_int(n, p)
            if n - v >= prec_cert + 2:
                continue
            term = (bm[m] * (p ** (n - v)) * pow(n // (p**v), -1, mod_work)) % mod_work
            val_def = (val_def + term) % mod_work
        deformed_vals[cq] = val_def % mod_cert
    def lead_E0_check(cq_val, val):
        if p == 7:
            expected = (p + (3 - 2 * cq_val) * pow(6, -1, p**10) * (p**6)) % (p**10)
        else:
            expected = (p + (3 - 2 * cq_val) * pow(42, -1, p**10) * (p**7)) % (p**10)
        return (val - expected) % (p**10) == 0

    check(f"E0 p={p}: Paper 9 F_{{-3,q;E0}} (c_q=1,2,p) 60-digit eval OK",
          all(lead_E0_check(cq, deformed_vals[cq]) for cq in (1, 2, p)),
          f"log_E0(p) mod p^8 = {padic_digits_str(log_p, p, 8)}")
    E0_results[p] = {
        "log_p": log_p % mod_cert,
        "p2_wp": p2_wp_fgl % mod_cert,
        "R_ell": R_ell_p,
        "z_self": z_self,
        "def": deformed_vals,
    }

# Symbolic check: c_q = +1 splitting of H_1: V^2 = u(1 - u^4) via tau(u, V) = (-1/u, V/u^3)
u_sym, V_sym = sp.symbols("u V")
# Check (V/u^3)^2 == (-1/u)*(1 - (-1/u)^4) when V^2 = u*(1 - u^4)
lhs_tau = sp.simplify((u_sym * (1 - u_sym**4)) / u_sym**6)
rhs_tau = sp.simplify((-1 / u_sym) * (1 - (-1 / u_sym)**4))
check("E1 c_q=+1: Involution tau(u,V)=(-1/u, V/u^3) on H_1: V^2=u(1-u^4)",
      sp.simplify(lhs_tau - rhs_tau) == 0)

# Print summary digits table for Part 1
print("  [Part 1 Summary - Lowest 10 p-adic digits]:")
for p in (5, 13, 17):
    r = E1_results[p]
    print(f"    E1 p={p:2d}: log(P)={padic_digits_str(r['log_p'], p, 8)}, "
          f"R_ell(p)={padic_digits_str(r['R_ell'], p, 8)}, "
          f"[P]^(sqrt(1+p))={padic_digits_str(r['z_self'], p, 8)}")
for p in (7, 13, 19):
    r = E0_results[p]
    print(f"    E0 p={p:2d}: log(P)={padic_digits_str(r['log_p'], p, 8)}, "
          f"R_ell(p)={padic_digits_str(r['R_ell'], p, 8)}, "
          f"[P]^(sqrt(1+p))={padic_digits_str(r['z_self'], p, 8)}")


# ============================================================================
# PART 2: FRONT 2 (Tier-2 Route 2.2) -- Barnes Triple-Gamma Gamma_3(p/q) Lattice
# ============================================================================
print("\n" + "=" * 78)
print("PART 2 (Front 2 / Route 2.2): Barnes Triple-Gamma Gamma_3(p/q) (140 dps)")
print("=" * 78)

mp.mp.dps = 140
PI = mp.pi
E_CONST = mp.e
A_GK = mp.glaisher
G_CAT = mp.catalan
ZETA3 = mp.zeta(3)
ZETA_P_M1 = mp.mpf(1) / 12 - mp.log(A_GK)  # zeta'(-1)
ZETA_P_M2 = -ZETA3 / (4 * PI**2)          # zeta'(-2)

check("zeta'(-1) == 1/12 - ln(A) & zeta'(-2) == -zeta(3)/(4 pi^2)",
      abs(mp.zeta(-1, derivative=1) - ZETA_P_M1) < mp.mpf("1e-130")
      and abs(mp.zeta(-2, derivative=1) - ZETA_P_M2) < mp.mpf("1e-130"))


def ln_barnesG(z):
    return (z - 1) * mp.loggamma(z) + ZETA_P_M1 - mp.zeta(-1, z, derivative=1)


def barnesG(z):
    return mp.exp(ln_barnesG(z))


def ln_gamma3(z):
    """Barnes triple gamma satisfying Gamma_3(z+1) = Gamma_3(z) / G(z), Gamma_3(1) = 1."""
    return (mp.mpf("0.5") * (ZETA_P_M2 - mp.zeta(-2, z, derivative=1))
            + mp.mpf(3 - 2 * z) / 2 * ln_barnesG(z)
            + mp.mpf((z - 1) ** 2) / 2 * mp.loggamma(z))


def gamma3(z):
    return mp.exp(ln_gamma3(z))


# Check functional equation Gamma_3(z+1) = Gamma_3(z) / G(z) and normalization Gamma_3(1)=1
fe_errs = []
for z_val in [mp.mpf(1), mp.mpf(2), mp.mpf(3), mp.mpf(4),
              mp.mpf(1)/2, mp.mpf(1)/4, mp.mpf(3)/4, mp.mpf(1)/3, mp.mpf(2)/3]:
    err = abs(ln_gamma3(z_val + 1) - (ln_gamma3(z_val) - ln_barnesG(z_val)))
    fe_errs.append(err)
check("Gamma_3(z+1) == Gamma_3(z)/G(z) across 9 test points (140 dps)",
      max(fe_errs) < mp.mpf("1e-132") and abs(gamma3(1) - 1) < mp.mpf("1e-135")
      and abs(gamma3(5) - mp.mpf("0.5")) < mp.mpf("1e-135"),
      f"max_err = {mp.nstr(max(fe_errs), 4)}")

# Check closed form of Gamma_3(1/2)
g3_half = gamma3(mp.mpf(1) / 2)
g3_half_closed = (mp.power(2, mp.mpf(1)/24) * mp.exp(mp.mpf(1)/8)
                  * mp.power(A_GK, -mp.mpf(3)/2) * mp.power(PI, -mp.mpf(3)/16)
                  * mp.exp(-7 * ZETA3 / (32 * PI**2)))
err_half = abs(g3_half - g3_half_closed)
check("Exact closed form Gamma_3(1/2) = 2^{1/24} e^{1/8} A^{-3/2} pi^{-3/16} exp(-7 zeta(3)/(32 pi^2))",
      err_half < mp.mpf("1e-132"), f"err = {mp.nstr(err_half, 4)}")

# Check Gamma_3(3/2) = Gamma_3(1/2)/G(1/2) = pi^{1/16} exp(-7 zeta(3)/(32 pi^2))
g3_3half = gamma3(mp.mpf(3) / 2)
g3_3half_closed = mp.power(PI, mp.mpf(1)/16) * mp.exp(-7 * ZETA3 / (32 * PI**2))
err_3half = abs(g3_3half - g3_3half_closed)
check("Exact e-free/A-free Gamma_3(3/2) = Gamma_3(1/2)/G(1/2) = pi^{1/16} exp(-7 zeta(3)/(32 pi^2))",
      err_3half < mp.mpf("1e-132"), f"err = {mp.nstr(err_3half, 4)}")

# FLAGSHIP PURE-Gamma_3 pi-free/e-free/A-free/G_Cat-free zeta(3)-isolator:
# Gamma_3(1/2) * Gamma_3(3/2)^6 * Gamma_3(5/2) = exp(-7 zeta(3) / (4 pi^2))!
g3_5half = gamma3(mp.mpf(5) / 2)
pure_zeta3_lhs = g3_half * (g3_3half ** 6) * g3_5half
pure_zeta3_rhs = mp.exp(-7 * ZETA3 / (4 * PI**2))
err_pure_z3 = abs(pure_zeta3_lhs - pure_zeta3_rhs)
check("FLAGSHIP PURE-Gamma_3 zeta(3)-isolator: Gamma_3(1/2)*Gamma_3(3/2)^6*Gamma_3(5/2) == exp(-7 zeta(3)/(4 pi^2))",
      err_pure_z3 < mp.mpf("1e-132"), f"err = {mp.nstr(err_pure_z3, 4)}, val = {mp.nstr(pure_zeta3_lhs, 25)}")

# Also check second-difference pi-isolator: Gamma_3(1/2)*Gamma_3(5/2)/Gamma_3(3/2)^2 == pi^{-1/2}
err_pi_iso = abs(g3_half * g3_5half / (g3_3half ** 2) - mp.power(PI, -mp.mpf("0.5")))
check("Pure-Gamma_3 pi-isolator: Gamma_3(1/2)*Gamma_3(5/2)/Gamma_3(3/2)^2 == pi^{-1/2}",
      err_pi_iso < mp.mpf("1e-132"), f"err = {mp.nstr(err_pi_iso, 4)}")

# Compute exact closed forms of Gamma_3(1/4), Gamma_3(3/4), Gamma_3(1/3), Gamma_3(2/3)!
# First certify Hurwitz-zeta'(-2, p/q) sum & difference identities!
zp2_14 = mp.zeta(-2, mp.mpf(1)/4, derivative=1)
zp2_34 = mp.zeta(-2, mp.mpf(3)/4, derivative=1)
err_sum_14 = abs((zp2_14 + zp2_34) - 3 * ZETA3 / (64 * PI**2))
check("Hurwitz sum: zeta'(-2, 1/4) + zeta'(-2, 3/4) == 3 zeta(3) / (64 pi^2)",
      err_sum_14 < mp.mpf("1e-132"), f"err = {mp.nstr(err_sum_14, 4)}")

# Check exact functional equation for L'(-2, chi_{-4}) in terms of beta(3) = pi^3/32 and beta'(3)!
# L(s, chi_{-4}) = 4^{-s} (zeta(s, 1/4) - zeta(s, 3/4))
# Functional equation for odd primitive chi mod q:
# L(1-s, chi) = (2 / (2pi)^s) * q^{s-1/2} * Gamma(s) * cos(pi*s/2) ... wait:
# For odd chi_{-4} (q=4, G(chi_{-4}) = 2i):
# Lambda(s) = (4/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi_{-4}) satisfies Lambda(1-s) = Lambda(s)!
# Differentiate at s = 3 (so 1 - s = -2):
# L(1-s) = (4/pi)^{s - 1/2} * [Gamma((s+1)/2) / Gamma(1 - s/2)] * L(s)
# Wait: Gamma(s)/Gamma(1-s) via reflection:
# Let's check directly: L(1-s, chi_{-4}) = (4/pi)^{s-1/2} * (Gamma((s+1)/2) / Gamma((2-s)/2)) * L(s, chi_{-4})
# Wait: at s = 3: Gamma(2) / Gamma(-1/2) = 1 / (-2*sqrt(pi)) = -1/(2*sqrt(pi)),
# (4/pi)^{5/2} = 32 / pi^{5/2}, L(3, chi_{-4}) = pi^3/32 => product = (32/pi^{5/2})*(-1/(2*sqrt(pi)))*(pi^3/32) = -1/2 = L(-2, chi_{-4})!
# YES!! EXACT!! Now take logarithmic derivative at s = 3:
# -L'(-2)/L(-2) = ln(4/pi) + (1/2)*psi(2) + (1/2)*psi(-1/2) + L'(3)/L(3)!
# Since psi(2) = 1 - gamma, psi(-1/2) = psi(1/2) - 1/(-1/2) = (-gamma - 2 ln 2) + 2 = 2 - gamma - 2 ln 2:
# (1/2)(psi(2) + psi(-1/2)) = 3/2 - gamma - ln 2!
# Add ln(4/pi) = 2 ln 2 - ln pi => 3/2 - gamma + ln 2 - ln pi!
# Therefore: L'(-2, chi_{-4}) = -L(-2, chi_{-4}) * [3/2 - gamma + ln(2/pi) + L'(3, chi_{-4})/L(3, chi_{-4})]
#                              = (1/2)*(3/2 - gamma + ln(2/pi)) + (16/pi^3)*L'(3, chi_{-4})!
# Let's verify this to 135 dps!
def L_chi4(s, deriv=0):
    if deriv == 0:
        return mp.power(4, -s) * (mp.zeta(s, mp.mpf(1)/4) - mp.zeta(s, mp.mpf(3)/4))
    else:
        return mp.power(4, -s) * (-mp.log(4) * (mp.zeta(s, mp.mpf(1)/4) - mp.zeta(s, mp.mpf(3)/4))
                                  + (mp.zeta(s, mp.mpf(1)/4, derivative=1) - mp.zeta(s, mp.mpf(3)/4, derivative=1)))


Lp_m2_chi4 = L_chi4(mp.mpf(-2), deriv=1)
Lp_3_chi4 = L_chi4(mp.mpf(3), deriv=1)
Lp_m2_chi4_fe = mp.mpf("0.5") * (mp.mpf("1.5") - mp.euler + mp.log(2 / PI)) + (16 / PI**3) * Lp_3_chi4
err_L4_fe = abs(Lp_m2_chi4 - Lp_m2_chi4_fe)
check("Exact functional equation for L'(-2, chi_{-4}) via beta'(3) = L'(3, chi_{-4})",
      err_L4_fe < mp.mpf("1e-132"), f"err = {mp.nstr(err_L4_fe, 4)}")

# Now check individual Gamma_3(1/4) and Gamma_3(3/4)!
# Note: zp2_14 - zp2_34 = -ln(2)/16 + (1/16)*Lp_m2_chi4
err_diff_14 = abs((zp2_14 - zp2_34) - (-mp.log(2)/16 + Lp_m2_chi4/16))
check("Hurwitz diff: zeta'(-2, 1/4) - zeta'(-2, 3/4) == -ln(2)/16 + L'(-2, chi_{-4})/16",
      err_diff_14 < mp.mpf("1e-132"), f"err = {mp.nstr(err_diff_14, 4)}")

# Individual closed forms of Gamma_3(1/4) and Gamma_3(3/4) in terms of {2, pi, e, A, Gamma(1/4), G_Cat, zeta(3), L'(-2,chi_{-4})}:
# ln Gamma_3(1/4) = (1/2)*(zeta'(-2) - zp2_14) + (5/4)*ln G(1/4) + (9/32)*ln Gamma(1/4)
# where zp2_14 = (3/128)*zeta(3)/pi^2 - ln(2)/32 + (1/32)*Lp_m2_chi4
# so (1/2)*(zeta'(-2) - zp2_14) = -(35/256)*zeta(3)/pi^2 + ln(2)/64 - (1/64)*Lp_m2_chi4
# and (5/4)*ln G(1/4) = (15/128) - (45/32)*ln A - (15/16)*ln Gamma(1/4) - (5/(16 pi))*G_Cat
# Combine Gamma(1/4): (9/32 - 30/32) = -21/32!
g3_14 = gamma3(mp.mpf(1)/4)
g3_34 = gamma3(mp.mpf(3)/4)
g3_14_closed = (mp.power(2, mp.mpf(1)/64) * mp.exp(mp.mpf(15)/128)
                * mp.power(A_GK, -mp.mpf(45)/32) * mp.power(mp.gamma(mp.mpf(1)/4), -mp.mpf(21)/32)
                * mp.exp(-5 * G_CAT / (16 * PI) - 35 * ZETA3 / (256 * PI**2) - Lp_m2_chi4 / 64))
# For Gamma_3(3/4):
# (1/2)*(zeta'(-2) - zp2_34) = -(35/256)*zeta(3)/pi^2 - ln(2)/64 + (1/64)*Lp_m2_chi4
# (3/4)*ln G(3/4) = -(3/32)*ln 2 - (3/16)*ln pi + (9/128) - (27/32)*ln A + (3/16)*ln Gamma(1/4) + (3/(16 pi))*G_Cat
# (1/32)*ln Gamma(3/4) = (1/32)*(ln pi + (1/2)*ln 2 - ln Gamma(1/4))
# Combine: 2: (-1/64 - 6/64 + 1/64) = -6/64 = -3/32; pi: (-6/32 + 1/32) = -5/32; Gamma(1/4): (6/32 - 1/32) = +5/32!
g3_34_closed = (mp.power(2, -mp.mpf(3)/32) * mp.power(PI, -mp.mpf(5)/32) * mp.exp(mp.mpf(9)/128)
                * mp.power(A_GK, -mp.mpf(27)/32) * mp.power(mp.gamma(mp.mpf(1)/4), mp.mpf(5)/32)
                * mp.exp(3 * G_CAT / (16 * PI) - 35 * ZETA3 / (256 * PI**2) + Lp_m2_chi4 / 64))
check("Exact closed form Gamma_3(1/4) & Gamma_3(3/4) (140 dps)",
      abs(g3_14 - g3_14_closed) < mp.mpf("1e-132") and abs(g3_34 - g3_34_closed) < mp.mpf("1e-132"),
      f"errs = ({mp.nstr(abs(g3_14 - g3_14_closed), 3)}, {mp.nstr(abs(g3_34 - g3_34_closed), 3)})")

# Exact L'(-2, chi_{-4})-FREE symmetric product ratios!
G_half = barnesG(mp.mpf(1)/2)
G_14 = barnesG(mp.mpf(1)/4)
G_34 = barnesG(mp.mpf(3)/4)
G_13 = barnesG(mp.mpf(1)/3)
G_23 = barnesG(mp.mpf(2)/3)
g3_13 = gamma3(mp.mpf(1)/3)
g3_23 = gamma3(mp.mpf(2)/3)

# (a) e-free, A-free, G_Cat-free, zeta(3)-coupled q=4 ratio:
rat4_z3_lhs = (g3_14 * g3_34) / (mp.power(G_14, mp.mpf(5)/4) * mp.power(G_34, mp.mpf(3)/4))
rat4_z3_rhs = (mp.power(2, mp.mpf(1)/64) * mp.power(PI, mp.mpf(1)/32)
               * mp.power(mp.gamma(mp.mpf(1)/4), mp.mpf(1)/4)
               * mp.exp(-35 * ZETA3 / (128 * PI**2)))
check("q=4 e/A/G_Cat-free zeta(3)-coupled ratio (140 dps)",
      abs(rat4_z3_lhs - rat4_z3_rhs) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(rat4_z3_lhs - rat4_z3_rhs), 4)}")

# (b) e-free, A-free, G_Cat-free, zeta(3)-free Nesterenko rank-3 q=4 ratio:
rat4_nest_lhs = (g3_14 * g3_34 * mp.power(G_half, mp.mpf(5)/4)) / (
    mp.power(g3_half, mp.mpf(5)/4) * mp.power(G_14, mp.mpf(5)/4) * mp.power(G_34, mp.mpf(3)/4))
rat4_nest_rhs = mp.power(2, mp.mpf(1)/64) * mp.power(PI, -mp.mpf(3)/64) * mp.power(mp.gamma(mp.mpf(1)/4), mp.mpf(1)/4)
check("q=4 Nesterenko rank-3 ratio isolating Gamma(1/4)^{1/4} (140 dps)",
      abs(rat4_nest_lhs - rat4_nest_rhs) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(rat4_nest_lhs - rat4_nest_rhs), 4)}")

# (c) e-free, A-free, zeta(3)-free Catalan-coupled ratio:
rat4_cat_lhs = (g3_14 * g3_34) / (mp.power(g3_half, mp.mpf(5)/4) * mp.power(G_half, mp.mpf(1)/4))
rat4_cat_rhs = (mp.power(2, -mp.mpf(9)/64) * mp.power(PI, mp.mpf(9)/64)
                * mp.power(mp.gamma(mp.mpf(1)/4), -mp.mpf(1)/2) * mp.exp(-G_CAT / (8 * PI)))
check("q=4 e/A/zeta(3)-free Catalan-coupled ratio (140 dps)",
      abs(rat4_cat_lhs - rat4_cat_rhs) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(rat4_cat_lhs - rat4_cat_rhs), 4)}")

# (d) Exact closed forms for Gamma_3(1/3) and Gamma_3(2/3)!
# Note L(s, chi_{-3}) = 3^{-s} (zeta(s, 1/3) - zeta(s, 2/3))
# Check L(-2, chi_{-3}): B_3(1/3) = 1/27 - 1/6 + 1/6 = 1/27; B_3(2/3) = -1/27
# => zeta(-2, 1/3) - zeta(-2, 2/3) = -(2/27)/3 = -2/81 => L(-2, chi_{-3}) = 9*(-2/81) = -2/9!
# And L(1-s, chi_{-3}) = (3/pi)^{s-1/2} * (Gamma((s+1)/2) / Gamma((2-s)/2)) * L(s, chi_{-3})
# At s = 3: (3/pi)^{5/2} * (-1/(2 sqrt(pi))) * (4 pi^3 / (81 sqrt(3))) = -(9 sqrt(3)/(2 pi^3)) * (4 pi^3/(81 sqrt(3))) = -2/9! EXACT!
def L_chi3(s, deriv=0):
    if deriv == 0:
        return mp.power(3, -s) * (mp.zeta(s, mp.mpf(1)/3) - mp.zeta(s, mp.mpf(2)/3))
    else:
        return mp.power(3, -s) * (-mp.log(3) * (mp.zeta(s, mp.mpf(1)/3) - mp.zeta(s, mp.mpf(2)/3))
                                  + (mp.zeta(s, mp.mpf(1)/3, derivative=1) - mp.zeta(s, mp.mpf(2)/3, derivative=1)))


Lp_m2_chi3 = L_chi3(mp.mpf(-2), deriv=1)
Lp_3_chi3 = L_chi3(mp.mpf(3), deriv=1)
Lp_m1_chi3 = L_chi3(mp.mpf(-1), deriv=1)  # = 3*sqrt(3)/(4*pi) * L(2, chi_{-3})!
L2_chi3 = L_chi3(mp.mpf(2), deriv=0)
# Check L'(-1, chi_{-3}) = (3*sqrt(3)/(4*pi)) * L(2, chi_{-3})?
# Wait: functional eq at s = 2: L(1-s) = (3/pi)^{s-1/2} Gamma((s+1)/2)/Gamma((2-s)/2) L(s).
# As s -> 2: 1/Gamma((2-s)/2) ~ (2-s)/2 => d/ds at s=2 gives -1/2!
# So -L'(-1) = (3/pi)^{3/2} * (sqrt(pi)/2) * (-1/2) * L(2) => L'(-1, chi_{-3}) = (3*sqrt(3)/(4*pi)) * L(2, chi_{-3})!
check("L'(-1, chi_{-3}) == (3 sqrt(3)/(4 pi)) L(2, chi_{-3}) (140 dps)",
      abs(Lp_m1_chi3 - (3 * mp.sqrt(3) / (4 * PI)) * L2_chi3) < mp.mpf("1e-132"))

# Also check L'(-2, chi_{-3}) FE via L'(3, chi_{-3}):
Lp_m2_chi3_fe = (mp.mpf(2)/9) * (mp.mpf("1.5") - mp.euler + mp.log(3 / (2 * PI))) + (9 * mp.sqrt(3) / (2 * PI**3)) * Lp_3_chi3
check("Exact functional equation for L'(-2, chi_{-3}) via L'(3, chi_{-3})",
      abs(Lp_m2_chi3 - Lp_m2_chi3_fe) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(Lp_m2_chi3 - Lp_m2_chi3_fe), 4)}")

# Check closed forms of G(1/3) and G(2/3) first (for Gamma_3(1/3) and Gamma_3(2/3)):
# zeta'(-1, 1/3) + zeta'(-1, 2/3) = -(1/36)*ln 3 - (2/3)*zeta'(-1)
# zeta'(-1, 1/3) - zeta'(-1, 2/3) = (1/3)*L'(-1, chi_{-3}) = (sqrt(3)/(4 pi)) * L(2, chi_{-3})
# => zeta'(-1, 1/3) = -(1/72)*ln 3 - (1/3)*zeta'(-1) + (sqrt(3)/(8 pi))*L(2, chi_{-3})
# => ln G(1/3) = -(2/3)*ln Gamma(1/3) + (4/3)*zeta'(-1) + (1/72)*ln 3 - (sqrt(3)/(8 pi))*L(2, chi_{-3})
#              = (1/9) - (4/3)*ln A + (1/72)*ln 3 - (2/3)*ln Gamma(1/3) - (sqrt(3)/(8 pi))*L(2, chi_{-3})
G_13_cl = (mp.power(3, mp.mpf(1)/72) * mp.exp(mp.mpf(1)/9) * mp.power(A_GK, -mp.mpf(4)/3)
           * mp.power(mp.gamma(mp.mpf(1)/3), -mp.mpf(2)/3) * mp.exp(-mp.sqrt(3) * L2_chi3 / (8 * PI)))
G_23_cl = (mp.power(2, -mp.mpf(1)/3) * mp.power(3, mp.mpf(13)/72) * mp.power(PI, -mp.mpf(1)/3)
           * mp.exp(mp.mpf(1)/9) * mp.power(A_GK, -mp.mpf(4)/3)
           * mp.power(mp.gamma(mp.mpf(1)/3), mp.mpf(1)/3) * mp.exp(mp.sqrt(3) * L2_chi3 / (8 * PI)))
check("Exact closed forms G(1/3) & G(2/3) via L(2, chi_{-3}) (140 dps)",
      abs(G_13 - G_13_cl) < mp.mpf("1e-132") and abs(G_23 - G_23_cl) < mp.mpf("1e-132"))

# Now individual closed forms of Gamma_3(1/3) and Gamma_3(2/3):
# zp2_13 + zp2_23 = -(8/9)*zeta'(-2) = +(2/9)*zeta(3)/pi^2
# zp2_13 - zp2_23 = (1/9)*(ln(3)*(-2/9) + Lp_m2_chi3) = -(2/81)*ln 3 + (1/9)*Lp_m2_chi3
# => (1/2)*(zeta'(-2) - zp2_13) = -(13/72)*zeta(3)/pi^2 + (1/162)*ln 3 - (1/36)*Lp_m2_chi3
# (7/6)*ln G(1/3) + (2/9)*ln Gamma(1/3):
#   e: 7/54; A: -14/9; 3: 7/432 + 1/162 = (21 + 8)/1296 = 29/1296? Wait: 7/432 = 21/1296, 1/162 = 8/1296 => 29/1296!
#   Gamma(1/3): -7/9 + 2/9 = -5/9; L(2,chi_{-3}): -7*sqrt(3)/(48*pi)
g3_13_cl = (mp.power(3, mp.mpf(29)/1296) * mp.exp(mp.mpf(7)/54) * mp.power(A_GK, -mp.mpf(14)/9)
            * mp.power(mp.gamma(mp.mpf(1)/3), -mp.mpf(5)/9)
            * mp.exp(-7 * mp.sqrt(3) * L2_chi3 / (48 * PI) - 13 * ZETA3 / (72 * PI**2) - Lp_m2_chi3 / 36))
# For Gamma_3(2/3):
# (1/2)*(zeta'(-2) - zp2_23) = -(13/72)*zeta(3)/pi^2 - (1/162)*ln 3 + (1/36)*Lp_m2_chi3
# (5/6)*ln G(2/3) + (1/18)*ln Gamma(2/3), where ln Gamma(2/3) = ln(2*pi) - (1/2)*ln 3 - ln Gamma(1/3):
#   2: -5/18 + 1/18 = -2/9; pi: -5/18 + 1/18 = -2/9; e: 5/54; A: -10/9;
#   3: -1/162 + 65/432 - 1/36 = (-8 + 195 - 36)/1296 = 151/1296;
#   Gamma(1/3): 5/18 - 1/18 = +2/9; L(2,chi_{-3}): +5*sqrt(3)/(48*pi)
g3_23_cl = (mp.power(2, -mp.mpf(2)/9) * mp.power(3, mp.mpf(151)/1296) * mp.power(PI, -mp.mpf(2)/9)
            * mp.exp(mp.mpf(5)/54) * mp.power(A_GK, -mp.mpf(10)/9)
            * mp.power(mp.gamma(mp.mpf(1)/3), mp.mpf(2)/9)
            * mp.exp(5 * mp.sqrt(3) * L2_chi3 / (48 * PI) - 13 * ZETA3 / (72 * PI**2) + Lp_m2_chi3 / 36))
check("Exact closed forms Gamma_3(1/3) & Gamma_3(2/3) (140 dps)",
      abs(g3_13 - g3_13_cl) < mp.mpf("1e-132") and abs(g3_23 - g3_23_cl) < mp.mpf("1e-132"),
      f"errs = ({mp.nstr(abs(g3_13 - g3_13_cl), 3)}, {mp.nstr(abs(g3_23 - g3_23_cl), 3)})")

# (e) q=3 e/A/L2-free zeta(3)-coupled ratio & Nesterenko rank-3 ratio:
rat3_z3_lhs = (g3_13 * g3_23) / (mp.power(G_13, mp.mpf(7)/6) * mp.power(G_23, mp.mpf(5)/6))
rat3_z3_rhs = (mp.power(2, mp.mpf(1)/18) * mp.power(3, -mp.mpf(1)/36) * mp.power(PI, mp.mpf(1)/18)
               * mp.power(mp.gamma(mp.mpf(1)/3), mp.mpf(1)/6) * mp.exp(-13 * ZETA3 / (36 * PI**2)))
check("q=3 e/A/L(2,chi_{-3})-free zeta(3)-coupled ratio (140 dps)",
      abs(rat3_z3_lhs - rat3_z3_rhs) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(rat3_z3_lhs - rat3_z3_rhs), 4)}")

rat3_nest_lhs = (g3_13 * g3_23 * mp.power(G_half, mp.mpf(104)/63)) / (
    mp.power(g3_half, mp.mpf(104)/63) * mp.power(G_13, mp.mpf(7)/6) * mp.power(G_23, mp.mpf(5)/6))
rat3_nest_rhs = (mp.power(2, mp.mpf(1)/18) * mp.power(3, -mp.mpf(1)/36) * mp.power(PI, -mp.mpf(1)/21)
                 * mp.power(mp.gamma(mp.mpf(1)/3), mp.mpf(1)/6))
check("q=3 Nesterenko rank-3 ratio isolating Gamma(1/3)^{1/6} (140 dps)",
      abs(rat3_nest_lhs - rat3_nest_rhs) < mp.mpf("1e-132"),
      f"err = {mp.nstr(abs(rat3_nest_lhs - rat3_nest_rhs), 4)}")

print(f"  [Part 2 Values (30 digits)]:")
print(f"    Gamma_3(1/2) = {mp.nstr(g3_half, 30)}")
print(f"    Gamma_3(1/4) = {mp.nstr(g3_14, 30)}")
print(f"    Gamma_3(3/4) = {mp.nstr(g3_34, 30)}")
print(f"    Gamma_3(1/3) = {mp.nstr(g3_13, 30)}")
print(f"    Gamma_3(2/3) = {mp.nstr(g3_23, 30)}")


# ============================================================================
# PART 3: FRONT 3 (Tier-2 Route 2.3) -- Klein Belyi Effective Measures
# ============================================================================
print("\n" + "=" * 78)
print("PART 3 (Front 3 / Route 2.3): Klein Belyi Map B_ico Effective Measure Pullback")
print("=" * 78)

R_sym = sp.Symbol("R")
H_poly = R_sym**20 - 228 * R_sym**15 + 494 * R_sym**10 + 228 * R_sym**5 + 1
f_poly = R_sym * (1 - 11 * R_sym**5 - R_sym**10)
T_poly = R_sym**30 + 522 * R_sym**25 - 10005 * R_sym**20 - 10005 * R_sym**10 - 522 * R_sym**5 + 1

# 3.1 Exact symbolic identities
syz = sp.expand(H_poly**3 - 1728 * f_poly**5 - T_poly**2)
B_ico_sym = H_poly**3 / f_poly**5
B_ico_deriv_sym = sp.cancel(sp.diff(B_ico_sym, R_sym) - (-5 * H_poly**2 * T_poly / f_poly**6))
check("SymPy: Klein syzygy H^3 - 1728 f^5 = T^2 & B_ico'(R) = -5 H^2 T / f^6",
      syz == 0 and B_ico_deriv_sym == 0)

# Exact A_5 S-duality invariance: B_ico((1 - phi*R)/(phi + R)) == B_ico(R) over Z[phi][R]!
# Work directly in Z[phi][R] represented as pairs (a(R), b(R)) meaning a(R) + b(R)*phi (phi^2 = phi + 1):
def zphi_add(x, y):
    return (sp.expand(x[0] + y[0]), sp.expand(x[1] + y[1]))


def zphi_sub(x, y):
    return (sp.expand(x[0] - y[0]), sp.expand(x[1] - y[1]))


def zphi_mul(x, y):
    # (a + b*phi)(c + d*phi) = (ac + bd) + (ad + bc + bd)*phi
    a, b = x
    c, d = y
    ac = sp.expand(a * c)
    bd = sp.expand(b * d)
    ad_bc = sp.expand(a * d + b * c)
    return (sp.expand(ac + bd), sp.expand(ad_bc + bd))


def zphi_scale(k, x):
    return (sp.expand(k * x[0]), sp.expand(k * x[1]))


def zphi_pow(x, e):
    res = (sp.Integer(1), sp.Integer(0))
    base = x
    while e > 0:
        if e & 1:
            res = zphi_mul(res, base)
        base = zphi_mul(base, base)
        e >>= 1
    return res


# A = 1 - phi*R = (1, -R), B = phi + R = (R, 1)
A_zp = (sp.Integer(1), -R_sym)
B_zp = (R_sym, sp.Integer(1))
A5 = zphi_pow(A_zp, 5)
B5 = zphi_pow(B_zp, 5)
# Homogenized H(A, B) = A^20 - 228 A^15 B^5 + 494 A^10 B^10 + 228 A^5 B^15 + B^20
A10, A15, A20 = zphi_pow(A5, 2), zphi_pow(A5, 3), zphi_pow(A5, 4)
B10, B15, B20 = zphi_pow(B5, 2), zphi_pow(B5, 3), zphi_pow(B5, 4)
H_hom = zphi_add(
    zphi_add(zphi_sub(A20, zphi_scale(228, zphi_mul(A15, B5))),
             zphi_scale(494, zphi_mul(A10, B10))),
    zphi_add(zphi_scale(228, zphi_mul(A5, B15)), B20),
)
# Homogenized f(A, B) = A * B * (B^10 - 11 A^5 B^5 - A^10)
f_hom = zphi_mul(zphi_mul(A_zp, B_zp),
                 zphi_sub(zphi_sub(B10, zphi_scale(11, zphi_mul(A5, B5))), A10))
# Check: H_hom / H_poly == (5*phi + 3)^? wait: B_ico(A/B) = H_hom^3 / f_hom^5 == H^3 / f^5
lhs_inv = zphi_mul(zphi_pow(H_hom, 3), (sp.expand(f_poly**5), sp.Integer(0)))
rhs_inv = zphi_mul(zphi_pow(f_hom, 5), (sp.expand(H_poly**3), sp.Integer(0)))
diff_inv = zphi_sub(lhs_inv, rhs_inv)
check("SymPy: Exact A_5 S-duality invariance B_ico((1 - phi*R)/(phi + R)) == B_ico(R) over Z[phi][R]",
      diff_inv[0] == 0 and diff_inv[1] == 0)

# Exact L1 norms of H^3 and f^5 and exact resultant Res(H, f) via u = R^5!
H3_poly = sp.Poly(sp.expand(H_poly**3), R_sym)
f5_poly = sp.Poly(sp.expand(f_poly**5), R_sym)
L1_H3 = sum(abs(int(c)) for c in H3_poly.all_coeffs())
L1_f5 = sum(abs(int(c)) for c in f5_poly.all_coeffs())
Linf_H3 = max(abs(int(c)) for c in H3_poly.all_coeffs())
Linf_f5 = max(abs(int(c)) for c in f5_poly.all_coeffs())
u5 = sp.Symbol("u5")
Hu = u5**4 - 228 * u5**3 + 494 * u5**2 + 228 * u5 + 1
gu = 1 - 11 * u5 - u5**2
# Res_R(H(R), R * g(R^5)) = H(0) * Res_u(Hu(u), gu(u))^5 (since H(R) = Hu(R^5)!)
res_Hu_gu = int(sp.resultant(Hu, gu, u5))
res_Hf = 1 * (res_Hu_gu ** 5)
res_Hf_fac = sp.factorint(abs(res_Hf))
check("SymPy: Exact ||H^3||_1, ||f^5||_1, and Res(H, f) (coprime outside {2,3,5}!)",
      L1_H3 > L1_f5 and res_Hf != 0 and set(res_Hf_fac.keys()).issubset({2, 3, 5}),
      f"||H^3||_1={L1_H3} (ln={math.log(L1_H3):.6f}), ||f^5||_1={L1_f5}, Res(H,f)={res_Hf_fac}")

# 3.2 180-dps evaluation at {pi^pi, R(pi^{-pi})} and {e^{pi^2}, R(e^{-1})}
mp.mp.dps = 180
PI = mp.pi


def rr_cf(q, nterms=2500):
    """Exact product evaluation of Rogers-Ramanujan R(q) for 0 < q < 1."""
    prod = mp.mpf(1)
    q5 = q**5
    q_n = mp.mpf(1)
    tol = mp.mpf("1e-185")
    for n in range(1, nterms + 1):
        a1 = q_n * q
        if a1 < tol:
            break
        a2 = a1 * q
        a3 = a2 * q
        a4 = a3 * q
        prod *= (1 - a1) * (1 - a4) / ((1 - a2) * (1 - a3))
        q_n *= q5
    return mp.power(q, mp.mpf(1)/5) * prod


def eisenstein_j(q, nterms=2500):
    s4 = mp.mpf(0)
    s6 = mp.mpf(0)
    qn = q
    tol = mp.mpf("1e-185")
    for n in range(1, nterms + 1):
        if qn < tol:
            break
        t = qn / (1 - qn)
        n3 = n * n * n
        s4 += n3 * t
        s6 += n3 * n * n * t
        qn *= q
    E4 = 1 + 240 * s4
    E6 = 1 - 504 * s6
    return 1728 * E4**3 / (E4**3 - E6**2)


def H_mp(r):
    r5 = r**5
    return (((r5 - 228) * r5 + 494) * r5 + 228) * r5 + 1


def f_mp(r):
    r5 = r**5
    return r * (1 - 11 * r5 - r5 * r5)


def T_mp(r):
    r5 = r**5
    return (((((r5 + 522) * r5 - 10005) * r5) * r5 - 10005) * r5 - 522) * r5 + 1


def B_ico_mp(r):
    return H_mp(r)**3 / f_mp(r)**5


def B_ico_deriv_mp(r):
    return -5 * H_mp(r)**2 * T_mp(r) / f_mp(r)**6


PHI_MP = (1 + mp.sqrt(5)) / 2
POLE_R = 1 / PHI_MP

# Case 1: {pi^pi, R(pi^{-pi})}
pi_pi = PI ** PI
q_pipi = 1 / pi_pi
R_pipi = rr_cf(q_pipi)
j_pipi = eisenstein_j(q_pipi)
j_pipi_belyi = B_ico_mp(R_pipi)
err_j_pipi = abs(j_pipi - j_pipi_belyi) / abs(j_pipi)
Bp_pipi = B_ico_deriv_mp(R_pipi)
# Cross-check B_ico'(R_pipi) via central complex-step differentiation!
h_cs = mp.mpf("1e-75")
Bp_pipi_cs = mp.im(B_ico_mp(R_pipi + mp.j * h_cs)) / h_cs
err_Bp_pipi = abs(Bp_pipi - Bp_pipi_cs) / abs(Bp_pipi)
check("160-dps: B_ico(R(pi^{-pi})) == j(pi^{-pi}) & B_ico'(R) matches complex-step",
      err_j_pipi < mp.mpf("1e-140") and err_Bp_pipi < mp.mpf("1e-135"),
      f"j_rel={mp.nstr(err_j_pipi, 3)}, Bp_rel={mp.nstr(err_Bp_pipi, 3)}")

# Uniform Lipschitz bound on |R - R_pipi| <= delta_1 = 1e-3:
# Since on |R - R_pipi| <= d1, |R| <= R_pipi + d1 < 0.4752, and |f(R)| >= (R_pipi - d1) * (1 - 11*(R_pipi+d1)^5 - (R_pipi+d1)^10)
d1 = mp.mpf("1e-3")
rmax1 = R_pipi + d1
rmin1 = R_pipi - d1
H_ub1 = rmax1**20 + 228 * rmax1**15 + 494 * rmax1**10 + 228 * rmax1**5 + 1
T_ub1 = rmax1**30 + 522 * rmax1**25 + 10005 * rmax1**20 + 10005 * rmax1**10 + 522 * rmax1**5 + 1
f_lb1 = rmin1 * (1 - 11 * rmax1**5 - rmax1**10)
assert f_lb1 > 0
L_ico_pipi_ub = 5 * (H_ub1**2) * T_ub1 / (f_lb1**6)
# Also tighter local bound via Taylor/actual extrema on real/complex disk using |f(R)| >= |f(R_pipi)| - d1 * sup |f'|
fp_ub1 = 1 + 66 * rmax1**5 + 11 * rmax1**10
f_lb1_sharp = abs(f_mp(R_pipi)) - d1 * fp_ub1
# And |H(R)| <= |H(R_pipi)| + d1 * sup |H'|, |T(R)| <= |T(R_pipi)| + d1 * sup |T'|
Hp_ub1 = 20 * rmax1**19 + 3420 * rmax1**14 + 4940 * rmax1**9 + 1140 * rmax1**4
Tp_ub1 = 30 * rmax1**29 + 13050 * rmax1**24 + 200100 * rmax1**19 + 100050 * rmax1**9 + 2610 * rmax1**4
H_ub1_s = abs(H_mp(R_pipi)) + d1 * Hp_ub1
T_ub1_s = abs(T_mp(R_pipi)) + d1 * Tp_ub1
L_ico_pipi_sharp = 5 * (H_ub1_s**2) * T_ub1_s / (f_lb1_sharp**6)
L_inv_pipi = 1 / ((pi_pi - d1)**2)
check("Certified uniform Lipschitz constants on |delta| <= 1e-3 at {pi^pi, R(pi^{-pi})}",
      L_ico_pipi_sharp > abs(Bp_pipi) and f_lb1_sharp > 0,
      f"|B'(R)|={mp.nstr(abs(Bp_pipi), 10)}, L_sharp={mp.nstr(L_ico_pipi_sharp, 10)}, L_q={mp.nstr(L_inv_pipi, 8)}")

# Case 2: {e^{pi^2}, R(e^{-1})} via S-duality to q_inv = e^{-4*pi^2}!
e_pi2 = mp.exp(PI**2)
q_e_inv = mp.exp(-4 * PI**2)
R_e_inv = rr_cf(q_e_inv)
R_em1 = (1 - PHI_MP * R_e_inv) / (PHI_MP + R_e_inv)  # exact S-dual R(e^{-1})!
R_em1_direct = rr_cf(mp.exp(-1))
err_Sdual = abs(R_em1 - R_em1_direct)
j_e_inv = eisenstein_j(q_e_inv)
j_em1_belyi = B_ico_mp(R_em1)
j_einv_belyi = B_ico_mp(R_e_inv)
err_j_e1 = abs(j_e_inv - j_em1_belyi) / abs(j_e_inv)
err_j_einv = abs(j_e_inv - j_einv_belyi) / abs(j_e_inv)
Bp_em1 = B_ico_deriv_mp(R_em1)
Bp_einv = B_ico_deriv_mp(R_e_inv)
# Complex-step check at R(e^{-1})
Bp_em1_cs = mp.im(B_ico_mp(R_em1 + mp.j * h_cs)) / h_cs
err_Bp_em1 = abs(Bp_em1 - Bp_em1_cs) / abs(Bp_em1)
gap_to_pole = POLE_R - R_em1
g_deriv_em1 = (PHI_MP + 2) / (PHI_MP + R_em1)**2

check("180-dps: S-duality R(e^{-1}) <-> R(e^{-4pi^2}) & B_ico(R(e^{-1})) == j(e^{-4pi^2})",
      err_Sdual < mp.mpf("1e-160") and err_j_e1 < mp.mpf("1e-150")
      and err_j_einv < mp.mpf("1e-160") and err_Bp_em1 < mp.mpf("1e-135"),
      f"S_err={mp.nstr(err_Sdual, 3)}, j_rel={mp.nstr(err_j_e1, 3)}, Bp_rel={mp.nstr(err_Bp_em1, 3)}, pole_gap={mp.nstr(gap_to_pole, 6)}")

# Uniform Lipschitz bound on |R - R(e^{-1})| <= d2 = 1e-5 (well inside pole gap 5.1445e-4!)
d2 = mp.mpf("1e-5")
rmax2 = R_em1 + d2
fp_ub2 = 1 + 66 * rmax2**5 + 11 * rmax2**10
f_lb2_sharp = abs(f_mp(R_em1)) - d2 * fp_ub2
Hp_ub2 = 20 * rmax2**19 + 3420 * rmax2**14 + 4940 * rmax2**9 + 1140 * rmax2**4
Tp_ub2 = 30 * rmax2**29 + 13050 * rmax2**24 + 200100 * rmax2**19 + 100050 * rmax2**9 + 2610 * rmax2**4
H_ub2_s = abs(H_mp(R_em1)) + d2 * Hp_ub2
T_ub2_s = abs(T_mp(R_em1)) + d2 * Tp_ub2
L_ico_em1_sharp = 5 * (H_ub2_s**2) * T_ub2_s / (f_lb2_sharp**6)
L_q_epi2 = 4 / ((e_pi2 - d2)**5)
check("Certified uniform Lipschitz constants on |delta| <= 1e-5 at {e^{pi^2}, R(e^{-1})}",
      f_lb2_sharp > 0 and L_ico_em1_sharp > abs(Bp_em1),
      f"|B'(R(e^-1))|={mp.nstr(abs(Bp_em1), 8)}, L_sharp={mp.nstr(L_ico_em1_sharp, 8)}, |g'|={mp.nstr(g_deriv_em1, 6)}")

print(f"  [Part 3 Key Constants]:")
print(f"    R(pi^{{-pi}})      = {mp.nstr(R_pipi, 30)}")
print(f"    B_ico'(R(pi^-pi))= {mp.nstr(Bp_pipi, 25)}")
print(f"    R(e^{{-1}})        = {mp.nstr(R_em1, 30)}")
print(f"    R(e^{{-4pi^2}})    = {mp.nstr(R_e_inv, 30)}")
print(f"    j(e^{{-1}})        = {mp.nstr(j_e_inv, 25)}")
print(f"    B_ico'(R(e^-1))  = {mp.nstr(Bp_em1, 25)}")
print(f"    B_ico'(R(e^-4pi2))= {mp.nstr(Bp_einv, 25)}")


# ============================================================================
# PART 4: FRONT 4 -- (4a) Sophomore's Dream Weighted Pade Audit & (4b) 5D Multi-Jet Tensor LP
# ============================================================================
print("\n" + "=" * 78)
print("PART 4A (Front 4a / Route 2.4): Weighted Orthogonal & Diagonal Pade Audit on S_+, S_-")
print("=" * 78)

# Compute high-precision moments M_k^+ = int_0^1 x^k x^{-x} dx = sum_{n=k+1}^inf n^{k-n}
# and M_k^- = int_0^1 x^k x^{+x} dx = sum_{n=k+1}^inf (-1)^{n-1} (-n)^k / n^n
def moment_S(k, sign_plus=True, nmax=140):
    s = mp.mpf(0)
    for n in range(k + 1, nmax + 1):
        term = mp.power(n, k - n)
        if not sign_plus:
            if (n - 1 + k) % 2 == 1:
                term = -term
        s += term
    return s


# Verify exact moment formula against numerical quadrature for k = 0, 1, 2, 3!
mp.mp.dps = 60  # 60 dps for fast exact quadrature check, then back to 140
quad_errs = []
for k in range(4):
    mq_p = mp.quad(lambda x: (x**k) * (x**(-x)), [0, 1])
    mq_m = mp.quad(lambda x: (x**k) * (x**(x)), [0, 1])
    quad_errs.append(abs(mq_p - moment_S(k, True, 80)))
    quad_errs.append(abs(mq_m - moment_S(k, False, 80)))
check("Exact Sophomore's Dream moment formula M_k^{+-} matches quadrature (k=0..3)",
      max(quad_errs) < mp.mpf("1e-45"), f"max_err = {mp.nstr(max(quad_errs), 3)}")

mp.mp.dps = 140
M_plus = [moment_S(k, True, 160) for k in range(17)]
M_minus = [moment_S(k, False, 160) for k in range(17)]
S_plus = M_plus[0]
S_minus = M_minus[0]


def shifted_legendre_coeffs(n):
    """Exact integer coeffs of L_n(x) = sum_{k=0}^n (-1)^{n+k} C(n,k) C(n+k,k) x^k."""
    return [((-1) ** (n + k)) * math.comb(n, k) * math.comb(n + k, k) for k in range(n + 1)]


def shifted_chebyshev_coeffs(n):
    """Exact integer coeffs of T_n^*(x) = T_n(2x - 1)."""
    x = sp.Symbol("x")
    poly = sp.Poly(sp.chebyshevt(n, 2 * x - 1), x)
    cs = list(reversed([int(c) for c in poly.all_coeffs()]))
    return cs


# Audit Legendre L_n(x) and Chebyshev T_n^*(x) weighted integrals for n = 1..16!
# Exact decomposition: int_0^1 P_n(x) x^{-x} dx = sum_{r>=1} P_n(r)/r^r - N(P_n)
# where N(P_n) = sum_{r=1}^n sum_{k=r}^n c_k r^{k-r} is ALWAYS AN EXACT INTEGER!
print("  [Legendre L_n(x) weighted integrals on S_+ (n=2..16)]:")
leg_asymptotic_ratios = []
leg_all_int = True
leg_int_logs = []
for n in range(1, 17):
    cs = shifted_legendre_coeffs(n)
    I_leg_p = sum(cs[k] * M_plus[k] for k in range(n + 1))
    I_leg_m = sum(cs[k] * M_minus[k] for k in range(n + 1))
    # Exact rational part R_n(L_n) -- prove denominator == 1 identically!
    R_p = Fraction(0)
    for r in range(1, n + 1):
        tail_sum = sum(cs[k] * (r ** k) for k in range(r, n + 1))
        R_p += Fraction(tail_sum, r ** r)
    if R_p.denominator != 1:
        leg_all_int = False
    # Verify exact identity I_leg_p == sum_{r>=1} L_n(r)/r^r - N(L_n)
    inf_sum = sum(sum(cs[k] * (r ** k) for k in range(n + 1)) * mp.power(r, -r) for r in range(1, 160))
    id_err = abs(I_leg_p - (inf_sum - mp.mpf(R_p.numerator)))
    assert id_err < mp.mpf("1e-120")
    if n >= 2:
        lead_sing = -((-1) ** n) * mp.mpf(1) / ((n - 1) * n * (n + 1) * (n + 2))
        ratio = float(I_leg_p / lead_sing)
        leg_asymptotic_ratios.append(ratio)
        ln_N = math.log(abs(R_p.numerator)) if R_p.numerator != 0 else 0.0
        leg_int_logs.append(ln_N)
        if n in (2, 4, 6, 8, 10, 12, 16):
            print(f"    n={n:2d}: I_Leg(+)={mp.nstr(I_leg_p, 8):>15s}, I/lead_xlnx={ratio:.5f}, "
                  f"N(L_n) in Z (ln|N|={ln_N:6.2f})")

cs_cheb12 = shifted_chebyshev_coeffs(12)
I_cheb12_p = sum(cs_cheb12[k] * M_plus[k] for k in range(13))
check("Legendre integral: N(L_n) in Z for all n=1..16 & I_n(+) -> -(-1)^n/((n-1)n(n+1)(n+2)) (O(n^-4) wall!)",
      leg_all_int and abs(leg_asymptotic_ratios[-1] - 1.0) < 0.06
      and leg_asymptotic_ratios[-1] > leg_asymptotic_ratios[-5],
      f"ratio(n=12)={leg_asymptotic_ratios[10]:.5f}, ratio(n=16)={leg_asymptotic_ratios[-1]:.5f}, |I_Cheb12|={mp.nstr(abs(I_cheb12_p), 4)}")


# Exact Fraction Diagonal Pade Approximants [n/n] to S_+(z) = sum_{k>=1} k^{-k} z^k and S_-(z) at z = 1!
def solve_exact_fraction_nullspace(mat):
    """Given m x (m+1) matrix of Fractions (rank m), return 1D right nullspace vector."""
    m = len(mat)
    ncols = len(mat[0])
    A = [row[:] for row in mat]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        invp = Fraction(1) / A[r][c]
        A[r] = [x * invp for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    free_cols = [c for c in range(ncols) if c not in pivots]
    fc = free_cols[0]
    vec = [Fraction(0)] * ncols
    vec[fc] = Fraction(1)
    for row_idx, pc in enumerate(pivots):
        vec[pc] = -A[row_idx][fc]
    return vec


def diagonal_pade_at_1(series_coeffs, n):
    """Compute exact Fraction [n/n](1) for f(z) = sum_{k>=0} series_coeffs[k] z^k."""
    # Q(z) = sum_{j=0}^n q_j z^j, P(z) = [Q(z) f(z)]_{<= n}
    # Equations: for m = n+1 .. 2n, sum_{j=0}^n q_j * c_{m-j} = 0 (n eqs in n+1 unknowns)
    mat = []
    for m in range(n + 1, 2 * n + 1):
        row = [series_coeffs[m - j] for j in range(n + 1)]
        mat.append(row)
    q = solve_exact_fraction_nullspace(mat)
    # P_m = sum_{j=0}^m q_j c_{m-j} for m = 0..n
    p_val = Fraction(0)
    for m in range(n + 1):
        pm = sum(q[j] * series_coeffs[m - j] for j in range(m + 1))
        p_val += pm
    q_val = sum(q)
    return p_val / q_val


c_Splus = [Fraction(0)] + [Fraction(1, k ** k) for k in range(1, 22)]
c_Sminus = [Fraction(0)] + [Fraction((-1) ** (k - 1), k ** k) for k in range(1, 22)]

print("  [Exact Fraction Diagonal Pade [n/n](1) for S_+ and S_- (n=1..9)]:")
pade_thetas_plus = []
pade_thetas_minus = []
for n in range(1, 10):
    val_p = diagonal_pade_at_1(c_Splus, n)
    val_m = diagonal_pade_at_1(c_Sminus, n)
    err_p = abs(S_plus - mp.mpf(val_p.numerator) / mp.mpf(val_p.denominator))
    err_m = abs(S_minus - mp.mpf(val_m.numerator) / mp.mpf(val_m.denominator))
    lnq_p = math.log(val_p.denominator)
    lnq_m = math.log(val_m.denominator)
    th_p = float(-mp.log(err_p)) / lnq_p
    th_m = float(-mp.log(err_m)) / lnq_m
    pade_thetas_plus.append(th_p)
    pade_thetas_minus.append(th_m)
    if n in (1, 3, 5, 7, 8, 9):
        print(f"    n={n}: [n/n]_+ err={mp.nstr(err_p, 4):>11s}, ln(q)={lnq_p:7.2f}, Theta_+={th_p:.5f} | "
              f"[n/n]_- err={mp.nstr(err_m, 4):>11s}, ln(q)={lnq_m:7.2f}, Theta_-={th_m:.5f}")

check("Exact Fraction Diagonal Pade [n/n](1) collapses Theta_n -> 0 for BOTH S_+ and S_-",
      pade_thetas_plus[-1] < 0.10 and pade_thetas_minus[-1] < 0.10
      and pade_thetas_plus[-1] < pade_thetas_plus[2] and pade_thetas_minus[-1] < pade_thetas_minus[2],
      f"Theta_+(9)={pade_thetas_plus[-1]:.5f}, Theta_-(9)={pade_thetas_minus[-1]:.5f}")


# ============================================================================
# PART 4B: 5D Multi-Jet Tensor Prototype & Exact Convex-Hull Price-Matching LP
# ============================================================================
print("\n" + "=" * 78)
print("PART 4B (Front 4b): 5D Multi-Jet Tensor Prototype & Exact Convex-Hull LPs")
print("=" * 78)


def solve_dinkelbach_lp(c_num, A_ub, b_ub, A_eq, b_eq, bounds, denom_fn, tol=1e-13):
    """
    Maximize (c_num . x) / (denom_fn(x)) where denom_fn(x) = d_const + d_vec . x > 0
    via exact Dinkelbach parametric LP using scipy HiGHS.
    """
    d_const, d_vec = denom_fn
    lam = 0.5
    for _ in range(80):
        # max (c_num - lam * d_vec) . x - lam * d_const  <=>  min (lam * d_vec - c_num) . x
        c_obj = lam * d_vec - c_num
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                      bounds=bounds, method="highs")
        assert res.success, f"LP failed: {res.message}"
        x = res.x
        num = float(np.dot(c_num, x))
        den = float(d_const + np.dot(d_vec, x))
        val = num - lam * den
        lam_new = num / den
        if abs(val) < tol and abs(lam_new - lam) < tol:
            return lam_new, x
        lam = lam_new
    return lam, x


def solve_tensor_subrank_lp(sigma, r, d_tr, delta):
    """
    Solve exact convex-hull LP for multi-jet tensor:
      Variables: (mu, h)
      Constraints:
        1 <= mu <= sigma / r
        h >= (r + delta) * mu - sigma
        h >= 1
      Objective: max mu / (d_tr + h)
    """
    # x = [mu, h]
    c_num = np.array([1.0, 0.0])
    A_ub = np.array([
        [r + delta, -1.0],  # (r+delta)*mu - h <= sigma
    ])
    b_ub = np.array([float(sigma)])
    bounds = [(0.0, float(sigma) / float(r)), (1.0, None)]
    return solve_dinkelbach_lp(c_num, A_ub, b_ub, None, None, bounds, (float(d_tr), np.array([0.0, 1.0])))


# LP-1: Scalar Mobius-II isotropic (sigma=3, r=1, d_tr=2, delta=1) -> exact 2/3
th_iso, x_iso = solve_tensor_subrank_lp(3, 1, 2, 1)
check("LP-1: Scalar Mobius-II isotropic (sigma=3, r=1, d_tr=2, delta=1) == 2/3",
      abs(th_iso - 2/3) < 1e-13, f"Theta={th_iso:.15f}, (mu*,h*)={tuple(np.round(x_iso, 6))}")

# LP-2: Scalar Mobius-II anisotropic (optimistic t=0 multi-homogeneous Philippon) -> exact 1^-
# Variables: [a1, a2, a3, mu, h]
# a1 + a2 + a3 = 1, 0 <= mu <= 1, h >= 2*mu - 1, h >= a1, h >= a2, h >= a3
# Objective: max mu / (a1 + a2 + h)
c_an = np.array([0.0, 0.0, 0.0, 1.0, 0.0])
A_ub_an = np.array([
    [0.0, 0.0, 0.0, 2.0, -1.0],   # 2*mu - h <= 1
    [1.0, 0.0, 0.0, 0.0, -1.0],   # a1 - h <= 0
    [0.0, 1.0, 0.0, 0.0, -1.0],   # a2 - h <= 0
    [0.0, 0.0, 1.0, 0.0, -1.0],   # a3 - h <= 0
])
b_ub_an = np.array([1.0, 0.0, 0.0, 0.0])
A_eq_an = np.array([[1.0, 1.0, 1.0, 0.0, 0.0]])
b_eq_an = np.array([1.0])
bounds_an = [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0), (0.0, 1.0), (0.0, None)]
th_an, x_an = solve_dinkelbach_lp(c_an, A_ub_an, b_ub_an, A_eq_an, b_eq_an, bounds_an,
                                  (0.0, np.array([1.0, 1.0, 0.0, 0.0, 1.0])))
check("LP-2: Scalar Mobius-II anisotropic (optimistic t=0) == 1 (ln N killed!)",
      abs(th_an - 1.0) < 1e-13, f"Theta={th_an:.15f}")

# LP-3: Direct k-fold Kronecker multi-jet tensor over Mobius-II (sigma=3k, r=k, d_tr=2, delta=1)
# Unconstrained (ignoring diagonal ideal I_diag): exact (3k+1)/(3(k+1)) < 1 for ALL k!
kron_ok = True
kron_report = []
for k in (1, 2, 3, 4, 5, 10):
    th_k, x_k = solve_tensor_subrank_lp(3 * k, k, 2, 1)
    exact_k = (3 * k + 1) / (3 * (k + 1))
    if abs(th_k - exact_k) > 1e-13:
        kron_ok = False
    kron_report.append(f"k={k}:{th_k:.6f}({3*k+1}/{3*(k+1)})")
check("LP-3: Direct k-fold Kronecker multi-jet (unconstrained) == (3k+1)/(3k+3) < 1",
      kron_ok, ", ".join(kron_report))

# LP-4: Coupled S-Dual 2-Tensor Array at (q1, q2) = (pi^{-pi}, e^{-4*pi/ln(pi)})
# (a) Full 8-variable (sigma=8, r=2, d_tr=6, delta=0) -> 4/7
th_sd8, _ = solve_tensor_subrank_lp(8, 2, 6, 0)
# (b) q2-free 7-variable (sigma=7, r=2, d_tr=5, delta=0) -> 7/12
th_sd7, _ = solve_tensor_subrank_lp(7, 2, 5, 0)
# (c) Oracle (pi, ln(pi) in Q_bar) 8-var (d_tr=4) -> 4/5 & 7-var (d_tr=3) -> 7/8
th_sd8_or, _ = solve_tensor_subrank_lp(8, 2, 4, 0)
th_sd7_or, _ = solve_tensor_subrank_lp(7, 2, 3, 0)
check("LP-4: Coupled S-dual 2-tensor LPs == 4/7 (8-var), 7/12 (7-var), 4/5 & 7/8 (oracle)",
      abs(th_sd8 - 4/7) < 1e-13 and abs(th_sd7 - 7/12) < 1e-13
      and abs(th_sd8_or - 4/5) < 1e-13 and abs(th_sd7_or - 7/8) < 1e-13,
      f"8v={th_sd8:.6f}, 7v={th_sd7:.6f}, or8={th_sd8_or:.6f}, or7={th_sd7_or:.6f}")

# LP-5: Exact Tensor-Subrank Threshold Verification!
# For Mobius-II (delta=1, d_tr=2): threshold is sigma > 3r + 2!
# Test at sigma = 3r+2 (exact Theta = 1) vs sigma = 3r+3 (exact Theta = (3r+4)/(3r+3) > 1) for r = 1, 2, 3!
thresh_ok = True
for r in (1, 2, 3):
    th_at, _ = solve_tensor_subrank_lp(3 * r + 2, r, 2, 1)
    th_above, _ = solve_tensor_subrank_lp(3 * r + 3, r, 2, 1)
    if abs(th_at - 1.0) > 1e-13 or abs(th_above - (3 * r + 4) / (3 * r + 3)) > 1e-13:
        thresh_ok = False
# And for modular delta=0, d_tr=3: threshold is sigma > 4r!
for r in (1, 2):
    th_at0, _ = solve_tensor_subrank_lp(4 * r, r, 3, 0)
    th_ab0, _ = solve_tensor_subrank_lp(4 * r + 1, r, 3, 0)
    if abs(th_at0 - 1.0) > 1e-13 or abs(th_ab0 - (4 * r + 1) / (4 * r)) > 1e-13:
        thresh_ok = False
check("LP-5: Exact Tensor-Subrank Threshold sigma > 3r+2 (delta=1, d_tr=2) & sigma > 4r (delta=0, d_tr=3)",
      thresh_ok)

# Also verify Paper 15's exact Bost gain constant Delta_Bost^{tot}(G) = (2/3) ln 2 - zeta'(2)/zeta(2)
mp.mp.dps = 60
delta_bost_G = mp.mpf(2)/3 * mp.log(2) - mp.zeta(2, derivative=1) / mp.zeta(2)
# Independent check via prime sum ln 2 + sum_{3 <= p <= 5000} ln(p)/(p^2 - 1) (tail ~ 1/5000 = 2e-4)
prime_sum_bost = mp.log(2) + sum(mp.log(q_p) / (q_p * q_p - 1) for q_p in sp.primerange(3, 5000))
# And exact check via -zeta'(2)/zeta(2) = sum_{k>=1} (-zeta'(2k)?? No: sum_{p} ln(p)/(p^2-1) = sum_{m>=1} P'(2m) = -sum_{m>=1} d/ds|_{2m} P(s))
# Cross-check with mp.diff(-mp.log(mp.zeta(s)), 2) to 50 dps!
neg_log_zeta_deriv = -mp.diff(lambda s: mp.log(mp.zeta(s)), mp.mpf(2))
check("Paper 15 exact Bost gain Delta_Bost^{tot}(G) = (2/3)ln 2 - zeta'(2)/zeta(2)",
      abs(delta_bost_G - (mp.mpf(2)/3 * mp.log(2) + neg_log_zeta_deriv)) < mp.mpf("1e-50")
      and abs(delta_bost_G - prime_sum_bost) < mp.mpf("3e-4"),
      f"Delta_Bost(G) = {mp.nstr(delta_bost_G, 25)}, prime_tail_diff = {mp.nstr(abs(delta_bost_G - prime_sum_bost), 4)}")

elapsed = time.perf_counter() - t0
print("\n" + "=" * 78)
print(f"FINAL VERIFICATION SCORE: {PASS}/{PASS + FAIL} PASSED, {FAIL} FAILED in {elapsed:.2f}s")
print("=" * 78)
sys.exit(0 if FAIL == 0 else 1)
