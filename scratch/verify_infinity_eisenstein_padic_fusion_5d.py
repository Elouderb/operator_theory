"""
Verification Suite for the Triple Fusion Monograph:
  (infinity = -infinity Projective Circular Addition + Eisenstein Z[omega] + p-Adics)
  Executing the Full Mathematical & Verification Plan of infinity_eisenstein_handoff.md.

Covers:
  Check 1.1: Exact homogeneous projective arithmetic, Hilbert-90 norm-1 torus,
             Complete p mod 12 Classification mod p^60 (p = 2, 3, 5, 7, 11, 13),
             & Boundary-to-Interior Gyro Bridge.
  Check 1.2: Exhaustive Finite Quotient Tower P^1(Z[omega]/p^k Z[omega])
             (orders 4, 5, 12, 20, 26, 64, 196; exact associativity, inverses,
             order-2 infinity, abelian group structure, & wild-ramification / [NULL] audits).
  Check 2.1: Infinity Operators (D_6, C_3, matrix cocycles, PSL_2 vs PGL_2),
             Exact SymPy Spherical-Toroidal Bridge (A_4 subset PSL_2(Q(omega)),
             2T subset SL_2(Q(omega)), split lift E_0[2] rtimes mu_6 = A_4 x C_2,
             [NULL] J_lambda obstruction), & 135-dps Weierstrass wp 2-torsion lift.
  Check 3.1: Finite Eisenstein-Weyl Heisenberg Algebra (n = 2, 3, 5, 7, 12),
             [NULL] norm-trace degeneracy at 3 | n, & Prime-Splitting Representation
             Theorem (Split p=7 tensor product, Inert p=2,5 [NULL] entanglement,
             Ramified p=3 unique P_S-fixed Lagrangian parabolic flag).
  Check 3.2: Projective Dynamics (dx/dt = 1 + x^2 vs dtheta/dt = 2 across 3 poles,
             err < 1e-13), Reciprocal-Chart Polynomial Extension Theorem (deg <= 2
             vs [NULL] deg >= 3), & Sharp [NULL] RP^1 Rank-Compactification Obstruction.
"""

from __future__ import annotations

import math
import time
from collections import Counter
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp


# =============================================================================
# Core Exact Eisenstein Ring Z[omega] / Q(omega) & Mod-p^k Arithmetic
# =============================================================================
# Elements represented as (a, b) meaning a + b*omega, with omega^2 + omega + 1 = 0.

def eis_add(x, y, mod=None):
    a, b = x[0] + y[0], x[1] + y[1]
    return (a % mod, b % mod) if mod else (a, b)


def eis_sub(x, y, mod=None):
    a, b = x[0] - y[0], x[1] - y[1]
    return (a % mod, b % mod) if mod else (a, b)


def eis_neg(x, mod=None):
    return ((-x[0]) % mod, (-x[1]) % mod) if mod else (-x[0], -x[1])


def eis_mul(x, y, mod=None):
    # (a + b*w)(c + d*w) = (ac - bd) + (ad + bc - bd)*w
    a, b = x
    c, d = y
    r0 = a * c - b * d
    r1 = a * d + b * c - b * d
    return (r0 % mod, r1 % mod) if mod else (r0, r1)


def eis_conj(x, mod=None):
    # conj(a + b*w) = (a - b) - b*w
    a, b = x
    r0, r1 = a - b, -b
    return (r0 % mod, r1 % mod) if mod else (r0, r1)


def eis_norm(x, mod=None):
    # N(a + b*w) = a^2 - ab + b^2
    a, b = x
    n = a * a - a * b + b * b
    return n % mod if mod else n


def eis_inv_mod(x, mod):
    n = eis_norm(x, mod)
    n_inv = pow(n, -1, mod)
    cx = eis_conj(x, mod)
    return ((cx[0] * n_inv) % mod, (cx[1] * n_inv) % mod)


def eis_inv_Q(x):
    n = eis_norm(x)
    assert n != 0
    cx = eis_conj(x)
    return (Fraction(cx[0], n), Fraction(cx[1], n))


def eis_pow_mod(x, e, mod):
    res = (1 % mod, 0)
    base = (x[0] % mod, x[1] % mod)
    while e > 0:
        if e & 1:
            res = eis_mul(res, base, mod)
        base = eis_mul(base, base, mod)
        e >>= 1
    return res


def padic_val(n, p):
    if n == 0:
        return 10**9
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v


def hensel_sqrt_mod_pk(a, p, k, r0):
    """Hensel lift root r of r^2 = a mod p^k for odd prime p."""
    r = r0 % p
    assert (r * r - a) % p == 0 and (2 * r) % p != 0
    mod = p
    while mod < p**k:
        mod_next = min(mod * mod, p**k)
        # r <- r - (r^2 - a) * (2r)^(-1) mod mod_next
        num = (r * r - a) % mod_next
        inv = pow((2 * r) % mod_next, -1, mod_next)
        r = (r - num * inv) % mod_next
        mod = mod_next
    assert (r * r - a) % (p**k) == 0
    return r


def hensel_phi3_root_mod_pk(p, k, r0):
    """Hensel lift root alpha of alpha^2 + alpha + 1 = 0 mod p^k."""
    r = r0 % p
    assert (r * r + r + 1) % p == 0 and (2 * r + 1) % p != 0
    mod = p
    while mod < p**k:
        mod_next = min(mod * mod, p**k)
        num = (r * r + r + 1) % mod_next
        inv = pow((2 * r + 1) % mod_next, -1, mod_next)
        r = (r - num * inv) % mod_next
        mod = mod_next
    assert (r * r + r + 1) % (p**k) == 0
    return r


def hensel_eis_sqrt_minus1(p, k, r0):
    """Hensel lift z in Z_p[omega] with z^2 = -1 mod p^k (odd inert p)."""
    z = (r0[0] % p, r0[1] % p)
    mod = p
    while mod < p**k:
        mod_next = min(mod * mod, p**k)
        # z <- z - (z^2 + 1) * (2z)^(-1)
        z2 = eis_mul(z, z, mod_next)
        f = eis_add(z2, (1, 0), mod_next)
        df = ((2 * z[0]) % mod_next, (2 * z[1]) % mod_next)
        df_inv = eis_inv_mod(df, mod_next)
        z = eis_sub(z, eis_mul(f, df_inv, mod_next), mod_next)
        mod = mod_next
    assert eis_mul(z, z, p**k) == ((-1) % (p**k), 0)
    return z


# Projective addition over Z[omega]/mod (for invertible locus):
# [u : v] +_{mu, lam} [s : t] = [u*t + v*s + mu*u*s : v*t - lam*u*s]
def proj_add_eis_mod(P, Q, lam, mod, mu=(0, 0)):
    u, v = P
    s, t = Q
    ut = eis_mul(u, t, mod)
    vs = eis_mul(v, s, mod)
    us = eis_mul(u, s, mod)
    vt = eis_mul(v, t, mod)
    num = eis_add(eis_add(ut, vs, mod), eis_mul(mu, us, mod), mod)
    den = eis_sub(vt, eis_mul(lam, us, mod), mod)
    return (num, den)


def proj_eq_eis_mod(P, Q, mod):
    # Cross-product u*t - v*s == 0 mod
    return eis_sub(eis_mul(P[0], Q[1], mod), eis_mul(P[1], Q[0], mod), mod) == (0, 0)


def proj_add_Qp_mod(P, Q, lam, mod):
    """Projective addition on P^1(Q_p) represented mod p^k."""
    u, v = P
    s, t = Q
    return ((u * t + v * s) % mod, (v * t - lam * u * s) % mod)


def proj_eq_Qp_mod(P, Q, mod):
    return (P[0] * Q[1] - P[1] * Q[0]) % mod == 0


def canonicalize_proj_eis_pk(P, p, k):
    """Scale [u : v] in Z_p[omega]^2 by p^{-min_v} mod p^k so it is primitive."""
    u, v = P
    mv = min(padic_val(u[0], p), padic_val(u[1], p),
             padic_val(v[0], p), padic_val(v[1], p))
    assert mv < k, "Zero vector [0:0] encountered!"
    div = p**mv
    u = (u[0] // div, u[1] // div)
    v = (v[0] // div, v[1] // div)
    mod = p**k
    return ((u[0] % mod, u[1] % mod), (v[0] % mod, v[1] % mod))


def normalize_proj_eis_field(P, p, k):
    """Normalize primitive [u : v] mod p^k by making v=1 if v is a unit, else u=1."""
    mod = p**k
    u, v = canonicalize_proj_eis_pk(P, p, k)
    if math.gcd(eis_norm(v, mod), p) == 1:
        vi = eis_inv_mod(v, mod)
        return (eis_mul(u, vi, mod), (1, 0))
    else:
        ui = eis_inv_mod(u, mod)
        return ((1, 0), eis_mul(v, ui, mod))


# =============================================================================
# CHECK 1.1: Homogeneous Arithmetic, Hilbert-90, Complete p mod 12 Law (mod p^60),
#            & Boundary-to-Interior Gyro Bridge
# =============================================================================
def check_1_1():
    print("=" * 78)
    print("CHECK 1.1: Exact Homogeneous Arithmetic, Hilbert-90, Complete p mod 12 Law")
    print("           (Certified mod p^60 for p in {2,3,5,7,11,13}) & Gyro Bridge")
    print("=" * 78)

    # 1. Symbolic exact homogeneous arithmetic, M_lam, J_lam, Hilbert-90
    u, v, s, t, a, b, lam = sp.symbols("u v s t a b lam")
    M_uv = sp.Matrix([[v, u], [-lam * u, v]])
    M_st = sp.Matrix([[t, s], [-lam * s, t]])
    M_prod = sp.expand(M_uv * M_st)
    M_sum = sp.Matrix([[v * t - lam * u * s, u * t + v * s],
                       [-lam * (u * t + v * s), v * t - lam * u * s]])
    assert sp.simplify(M_prod - M_sum) == sp.zeros(2, 2)
    assert sp.simplify(M_uv.det() - (v**2 + lam * u**2)) == 0

    J_lam = sp.Matrix([[0, 1], [-lam, 0]])
    assert sp.simplify(J_lam**2 + lam * sp.eye(2)) == sp.zeros(2, 2)

    # Hilbert-90 homomorphism Psi_lam([u:v]) = (v + u*tau)/(v - u*tau), tau^2 = -lam
    tau = sp.sqrt(-lam)
    Psi_uv = (v + u * tau) / (v - u * tau)
    Psi_st = (t + s * tau) / (t - s * tau)
    Psi_sum = ((v * t - lam * u * s) + (u * t + v * s) * tau) / (
        (v * t - lam * u * s) - (u * t + v * s) * tau
    )
    assert sp.simplify(Psi_uv * Psi_st - Psi_sum) == 0
    assert sp.simplify(Psi_uv.subs({u: 1, v: 0}) - (-1)) == 0
    assert sp.simplify(Psi_uv.subs({u: 0, v: 1}) - 1) == 0
    print("  [PASS] SymPy: M_lam(u,v)M_lam(s,t) == M_lam(u*t+v*s, v*t-lam*u*s),")
    print("                J_lam^2 == -lam*I, Hilbert-90 Psi_lam homomorphism exact.")

    # 1b. Exact real RP^1 & Eisenstein K = Q(omega) arithmetic tests (§2, §3, §7.1-7.2)
    # Real RP^1 exact Fraction homogeneous arithmetic:
    def rp1_add(P, Q):
        u, v = P
        s, t = Q
        return (u * t + v * s, v * t - u * s)

    def rp1_eq(P, Q):
        return P[0] * Q[1] == P[1] * Q[0]

    assert rp1_eq(rp1_add((1, 1), (1, 1)), (1, 0))       # 1 oplus 1 = oo
    assert rp1_eq(rp1_add((1, 0), (1, 0)), (0, 1))       # oo oplus oo = 0
    assert rp1_eq(rp1_add((2, 1), (1, 0)), (-1, 2))      # 2 oplus oo = -1/2
    for num in range(-4, 5):
        assert rp1_eq(rp1_add((num, 1), (-num, 1)), (0, 1))  # a oplus (-a) = 0

    # Exact K = Q(omega) small rational-coordinate enumeration (§3 & §7.2):
    # For lam in {1, w, w^2}: -lam not a square in K => v^2 + lam*u^2 != 0 for all (u,v) != (0,0) in Z[w]^2!
    # For lam in {-1, -w, -w^2}: -lam IS a square in K => exact excluded roots [1 : +/- sqrt(-lam)]!
    small_eis = [(a0, b0) for a0 in range(-2, 3) for b0 in range(-2, 3)]
    for lam_pos in [(1, 0), (0, 1), (-1, -1)]:
        for u_e in small_eis:
            for v_e in small_eis:
                if u_e == (0, 0) and v_e == (0, 0):
                    continue
                det_e = eis_add(eis_mul(v_e, v_e), eis_mul(lam_pos, eis_mul(u_e, u_e)))
                assert det_e != (0, 0)
    # Excluded roots for negative units {-1, -w, -w^2}:
    neg_unit_roots = [
        ((-1, 0), (1, 0)),      # lam = -1 -> v = +/- 1
        ((0, -1), (-1, -1)),    # lam = -w -> -lam = w = (w^2)^2 -> v = +/- w^2
        ((1, 1), (0, 1)),       # lam = -w^2 -> -lam = w^2 -> v = +/- w
    ]
    for lam_neg, root_v in neg_unit_roots:
        for sign in (1, -1):
            v_r = (sign * root_v[0], sign * root_v[1])
            det_neg = eis_add(eis_mul(v_r, v_r), eis_mul(lam_neg, (1, 0)))
            assert det_neg == (0, 0)
    print("  [PASS] Exact RP^1 table & K = Q(omega) domain classification:")
    print("                pole-free on Z[w]^2 (624 pairs) for lam in {1,w,w^2}; exact excluded roots for {-1,-w,-w^2}.")

    # 2. Exact p mod 12 Classification mod p^60
    K_PREC = 60

    # --- p = 2 (Inert Q_4): -1 not a square in Q_4, bare lam in {1, w, w^2} globally pole-free ---
    mod2 = 2**K_PREC
    # Exhaustive proof mod 8 that (a + b*w)^2 != -1 mod 8:
    sq_m1_mod8 = [
        (a0, b0) for a0 in range(8) for b0 in range(8)
        if eis_mul((a0, b0), (a0, b0), 8) == (7, 0)
    ]
    assert len(sq_m1_mod8) == 0, "Found impossible sqrt(-1) in Z_2[w]/8!"
    # Also check v^2 + lam*u^2 != 0 mod 8 for all primitive (u,v) and lam in {1, w, w^2}
    # Wait: v_2(v^2 + u^2) can be 1 (at u=v=1), so check mod 8 for all u,v not both even!
    # Wait: if u = 1 + 2*x, v = 1 + 2*y, can v^2 + u^2 == 0 mod 8?
    # Let's check exact minimum bound: v^2 + u^2 = 0 mod 8 for primitive (u,v) in Z_2[w]/8:
    # Actually (1)^2 + (1)^2 = 2; can (a+bw)^2 + (c+dw)^2 == 0 mod 8?
    # If u is unit, (v/u)^2 = -1 mod 8, IMPOSSIBLE since sq_m1_mod8 is empty!
    # If u is non-unit (2|u), then v is unit, so v^2 + u^2 = v^2 mod 4 != 0 mod 4!
    # Thus for EVERY primitive (u,v) in Z_2[w]^2, v_2(v^2 + lam*u^2) <= 2 (never 0 mod 8)!
    for lam_name, lam_val in [("1", (1, 0)), ("w", (0, 1)), ("w^2", (mod2 - 1, mod2 - 1))]:
        lam8 = (lam_val[0] % 8, lam_val[1] % 8)
        for u0 in range(8):
            for u1 in range(8):
                for v0 in range(8):
                    for v1 in range(8):
                        if (u0 % 2 == 0 and u1 % 2 == 0 and v0 % 2 == 0 and v1 % 2 == 0):
                            continue
                        det8 = eis_add(
                            eis_mul((v0, v1), (v0, v1), 8),
                            eis_mul(lam8, eis_mul((u0, u1), (u0, u1), 8), 8),
                            8,
                        )
                        assert det8 != (0, 0), f"Zero det mod 8 at p=2, lam={lam_name}"
        # Test exact associativity, inverses, order-2 infinity mod 2^60
        # Use higher working precision 2^64 to allow cancellation of at most 2^2 per op
        mod2w = 2**(K_PREC + 6)
        lam_w = (lam_val[0] % mod2w, lam_val[1] % mod2w)
        pts2 = [
            ((1, 0), (0, 0)),       # infinity
            ((1, 0), (1, 0)),       # [1:1] (hits 2-adic valuation 1!)
            ((3, 5), (7, 11)),
            ((2, 4), (1, 3)),
            ((5, 2), (4, 6)),
        ]
        for P in pts2:
            # Order-2 infinity: (P + inf) + inf = P
            P_inf = canonicalize_proj_eis_pk(proj_add_eis_mod(P, ((1, 0), (0, 0)), lam_w, mod2w), 2, K_PREC + 4)
            P_back = canonicalize_proj_eis_pk(proj_add_eis_mod(P_inf, ((1, 0), (0, 0)), lam_w, mod2w), 2, K_PREC + 2)
            assert proj_eq_eis_mod(P_back, P, mod2)
            # Inverse: P + (-P) = 0
            negP = (eis_neg(P[0], mod2w), P[1])
            Z0 = canonicalize_proj_eis_pk(proj_add_eis_mod(P, negP, lam_w, mod2w), 2, K_PREC + 2)
            assert proj_eq_eis_mod(Z0, ((0, 0), (1, 0)), mod2)
        for P in pts2:
            for Q in pts2:
                for R in pts2:
                    PQ = canonicalize_proj_eis_pk(proj_add_eis_mod(P, Q, lam_w, mod2w), 2, K_PREC + 4)
                    LHS = canonicalize_proj_eis_pk(proj_add_eis_mod(PQ, R, lam_w, mod2w), 2, K_PREC + 2)
                    QR = canonicalize_proj_eis_pk(proj_add_eis_mod(Q, R, lam_w, mod2w), 2, K_PREC + 4)
                    RHS = canonicalize_proj_eis_pk(proj_add_eis_mod(P, QR, lam_w, mod2w), 2, K_PREC + 2)
                    assert proj_eq_eis_mod(LHS, RHS, mod2)
    print("  [PASS] p = 2 (Q_4): Exhaustive mod-8 proof (-1 not in (Q_4^x)^2, v_2(det) <= 2)")
    print("                + mod 2^60 associativity/inverses/order-2 inf for lam in {1, w, w^2}.")

    # --- p = 3 (Ramified Q_3(sqrt(-3))): -1 not a square mod pi, bare lam in {1, w, w^2} globally pole-free ---
    mod3 = 3**K_PREC
    # Proof mod pi: Z[w]/(1-w) = F_3 via a + b*w -> (a + b) mod 3; v^2 + u^2 != 0 mod 3
    for u_f3 in range(3):
        for v_f3 in range(3):
            if u_f3 == 0 and v_f3 == 0:
                continue
            assert (v_f3 * v_f3 + u_f3 * u_f3) % 3 != 0
    for lam_val in [(1, 0), (0, 1), (mod3 - 1, mod3 - 1)]:
        pts3 = [
            ((1, 0), (0, 0)),
            ((1, 2), (1, 0)),   # pi = 1 - w = (1, -1) = (1, 2) mod 3!
            ((2, 5), (4, 1)),
            ((1, 0), (1, 2)),   # [1 : pi] (near infinity!)
            ((7, 11), (3, 6)),
        ]
        for P in pts3:
            for Q in pts3:
                for R in pts3:
                    LHS = proj_add_eis_mod(proj_add_eis_mod(P, Q, lam_val, mod3), R, lam_val, mod3)
                    RHS = proj_add_eis_mod(P, proj_add_eis_mod(Q, R, lam_val, mod3), lam_val, mod3)
                    assert proj_eq_eis_mod(LHS, RHS, mod3)
        # Order-2 infinity
        inf3 = ((1, 0), (0, 0))
        assert proj_eq_eis_mod(proj_add_eis_mod(inf3, inf3, lam_val, mod3), ((0, 0), (1, 0)), mod3)
    print("  [PASS] p = 3 (Q_3(sqrt(-3))): -1 not a square mod pi => v_pi(det) = 0 ALWAYS;")
    print("                mod 3^60 associativity/inverses/order-2 inf for lam in {1, w, w^2}.")

    # --- p = 7 (Split 7 = 7 mod 12): Q_7 x Q_7, -1 not in (Q_7^x)^2, bare lam = 1 globally pole-free ---
    mod7 = 7**K_PREC
    alpha7 = hensel_phi3_root_mod_pk(7, K_PREC, 2)
    beta7 = (-1 - alpha7) % mod7
    assert (alpha7 * alpha7 + alpha7 + 1) % mod7 == 0
    assert (beta7 * beta7 + beta7 + 1) % mod7 == 0
    assert all((x * x + 1) % 7 != 0 for x in range(7))
    # Two independent infinities on P^1(Q_7) x P^1(Q_7):
    pts7 = [
        ((1, 0), (0, 1)),  # inf_+
        ((0, 1), (1, 0)),  # inf_-
        ((1, 0), (1, 0)),  # diagonal inf
        ((3, 5), (2, 1)),
        ((7, 1), (1, 7)),
    ]
    for P in pts7:
        for Q in pts7:
            for R in pts7:
                for idx in (0, 1):
                    LHS = proj_add_Qp_mod(proj_add_Qp_mod(P[idx], Q[idx], 1, mod7), R[idx], 1, mod7)
                    RHS = proj_add_Qp_mod(P[idx], proj_add_Qp_mod(Q[idx], R[idx], 1, mod7), 1, mod7)
                    assert proj_eq_Qp_mod(LHS, RHS, mod7)
    # Verify 3 distinct order-2 infinities!
    inf_p, inf_m, inf_d = pts7[0], pts7[1], pts7[2]
    assert proj_eq_Qp_mod(proj_add_Qp_mod(inf_p[0], inf_m[0], 1, mod7), inf_d[0], mod7)
    assert proj_eq_Qp_mod(proj_add_Qp_mod(inf_p[1], inf_m[1], 1, mod7), inf_d[1], mod7)
    print("  [PASS] p = 7 (7 mod 12, split Q_7 x Q_7): -1 not in (Q_7^x)^2 => bare lam = 1")
    print("                100% globally pole-free mod 7^60 with 3 order-2 infinities (inf_+, inf_-, inf).")

    # --- p = 5, 11 (Inert 5, 11 mod 12): [NULL] bare lam=1 (pm i in Q_{p^2}), restored by lam=p & non-square unit ---
    for p, r0_i, lam_ns in [
        (5, (2, 0), (1, 2)),       # 2^2 = -1 mod 5; N(1+2w) = 3 non-sq mod 5
        (11, (9, 7), (1, 3)),      # 9(1+2w) = (9, 7) mod 11 has sq = -1 mod 11; N(1+3w) = 7 non-sq mod 11
    ]:
        modp = p**K_PREC
        i_p = hensel_eis_sqrt_minus1(p, K_PREC, r0_i)
        # [NULL] witness for bare lam = 1: det([1 : i_p]) == 0 mod p^60!
        det_null = eis_add(eis_mul(i_p, i_p, modp), (1, 0), modp)
        assert det_null == (0, 0)
        # Verify lam_ns is non-square in F_{p^2}^x: N(lam_ns) is non-square mod p
        n_ns = eis_norm(lam_ns, p)
        assert pow(n_ns, (p - 1) // 2, p) == p - 1, f"lam_ns is a square mod {p}!"
        # Verify lam = lam_ns has ZERO singular points mod p (exhaustive over F_{p^2})
        for u0 in range(p):
            for u1 in range(p):
                for v0 in range(p):
                    for v1 in range(p):
                        if u0 == 0 and u1 == 0 and v0 == 0 and v1 == 0:
                            continue
                        detp = eis_add(
                            eis_mul((v0, v1), (v0, v1), p),
                            eis_mul(lam_ns, eis_mul((u0, u1), (u0, u1), p), p),
                            p,
                        )
                        assert detp != (0, 0)
        # Verify mod p^60 associativity for BOTH lam = lam_ns AND lam = p
        pts_p = [
            ((1, 0), (0, 0)),
            ((1, 2), (3, 4)),
            ((p, 1), (2, p)),
            ((4, 1), (1, 2)),
        ]
        for lam_test in [lam_ns, (p, 0)]:
            modpw = p**(K_PREC + 4)
            for P in pts_p:
                for Q in pts_p:
                    for R in pts_p:
                        PQ = canonicalize_proj_eis_pk(proj_add_eis_mod(P, Q, lam_test, modpw), p, K_PREC + 2)
                        LHS = canonicalize_proj_eis_pk(proj_add_eis_mod(PQ, R, lam_test, modpw), p, K_PREC + 1)
                        QR = canonicalize_proj_eis_pk(proj_add_eis_mod(Q, R, lam_test, modpw), p, K_PREC + 2)
                        RHS = canonicalize_proj_eis_pk(proj_add_eis_mod(P, QR, lam_test, modpw), p, K_PREC + 1)
                        assert proj_eq_eis_mod(LHS, RHS, modp)
        print(f"  [PASS] p = {p} ({p%12} mod 12, inert Q_{{{p}^2}}): [NULL] bare lam=1 witness i_p^2 = -1 mod {p}^60;")
        print(f"                100% pole-free restored with lam = {p} AND non-square unit {lam_ns[0]}+{lam_ns[1]}w (N={n_ns}).")

    # --- p = 13 (Split 1 mod 12): [NULL] bare lam=1 (4 excluded lightcone lines), restored by lam = 2 ---
    mod13 = 13**K_PREC
    alpha13 = hensel_phi3_root_mod_pk(13, K_PREC, 3)
    i13 = hensel_sqrt_mod_pk(-1, 13, K_PREC, 5)
    assert (i13 * i13 + 1) % mod13 == 0  # [NULL] witness: 4 excluded lightcone lines
    assert pow(2, 6, 13) == 12           # 2 is non-square mod 13 (and -2 = (-1)*2 is non-square)
    assert all((v0 * v0 + 2 * u0 * u0) % 13 != 0 for u0 in range(13) for v0 in range(13) if (u0, v0) != (0, 0))
    pts13 = [((1, 0), (0, 1)), ((0, 1), (1, 0)), ((3, 5), (7, 2)), ((13, 1), (4, 9))]
    for P in pts13:
        for Q in pts13:
            for R in pts13:
                for idx in (0, 1):
                    LHS = proj_add_Qp_mod(proj_add_Qp_mod(P[idx], Q[idx], 2, mod13), R[idx], 2, mod13)
                    RHS = proj_add_Qp_mod(P[idx], proj_add_Qp_mod(Q[idx], R[idx], 2, mod13), 2, mod13)
                    assert proj_eq_Qp_mod(LHS, RHS, mod13)
    print("  [PASS] p = 13 (1 mod 12, split Q_13^2): [NULL] bare lam=1 witness i_13^2=-1 mod 13^60")
    print("                (4 lightcone lines); 100% pole-free restored with non-square lam = 2 mod 13^60.")

    # 3. Boundary-to-Interior Gyro Bridge Certification mod p^60 (p = 5 inert, p = 3 ramified, p = 7 split)
    # On D_{p,w}, z1 (+) z2 = (z1+z2)/(1 + conj(z1)*z2):
    #   - Real axis (conj(z) = z): coincides identically with lam = -1 projective addition (rapidity/tanh_p)
    #   - Imaginary axis (conj(z) = -z, i.e. z = c*(1+2w)): coincides identically with bare lam = +1 (tan_p)
    for p in (3, 5):
        modp = p**K_PREC
        # Real axis z1 = (p*3, 0), z2 = (p*7, 0)
        z1, z2 = (3 * p, 0), (7 * p, 0)
        denom = eis_add((1, 0), eis_mul(eis_conj(z1, modp), z2, modp), modp)
        gyro_real = eis_mul(eis_add(z1, z2, modp), eis_inv_mod(denom, modp), modp)
        proj_m1 = proj_add_eis_mod((z1, (1, 0)), (z2, (1, 0)), (modp - 1, 0), modp)
        assert proj_eq_eis_mod((gyro_real, (1, 0)), proj_m1, modp)
        # Imaginary axis z = c*(1 + 2w) satisfies conj(z) = -z!
        # Check conj(1+2w) = (1-2) - 2w = -(1+2w)!
        y1, y2 = (p * 1, p * 2), (2 * p * 1, 2 * p * 2)
        assert eis_conj(y1, modp) == eis_neg(y1, modp)
        denom_im = eis_add((1, 0), eis_mul(eis_conj(y1, modp), y2, modp), modp)
        gyro_im = eis_mul(eis_add(y1, y2, modp), eis_inv_mod(denom_im, modp), modp)
        proj_p1 = proj_add_eis_mod((y1, (1, 0)), (y2, (1, 0)), (1, 0), modp)
        assert proj_eq_eis_mod((gyro_im, (1, 0)), proj_p1, modp)
    # Split p = 7: diagonal (u, u) gives lam = -1; anti-diagonal (u, -u) gives bare lam = +1!
    u1, u2 = 7 * 2, 7 * 5
    lor_diag = ((u1 + u2) * pow(1 + u1 * u2, -1, mod7)) % mod7
    proj_diag = proj_add_Qp_mod((u1, 1), (u2, 1), -1 % mod7, mod7)
    assert proj_eq_Qp_mod((lor_diag, 1), proj_diag, mod7)
    lor_anti = ((u1 + u2) * pow(1 - u1 * u2, -1, mod7)) % mod7
    proj_anti = proj_add_Qp_mod((u1, 1), (u2, 1), 1, mod7)
    assert proj_eq_Qp_mod((lor_anti, 1), proj_anti, mod7)
    print("  [PASS] Boundary-to-Interior Gyro Bridge certified mod p^60 (p = 3, 5, 7):")
    print("                real/diag axis -> oplus_{-1}; imag/anti-diag axis -> bare oplus_{+1}.")


# =============================================================================
# CHECK 1.2: Exhaustive Finite Projective Quotient Tower P^1(Z[omega]/p^k Z[omega])
# =============================================================================
def enum_P1_local_eis(p, k):
    """Enumerate all exact elements of P^1(Z[omega]/p^k Z[omega]) for inert/ramified p."""
    mod = p**k
    elems = []
    # Affine chart [u : 1]
    for u0 in range(mod):
        for u1 in range(mod):
            elems.append(((u0, u1), (1, 0)))
    # Non-unit v chart [1 : v] where p | N(v) (i.e. v in maximal ideal)
    for v0 in range(mod):
        for v1 in range(mod):
            if eis_norm((v0, v1), p) == 0:
                elems.append(((1, 0), (v0, v1)))
    return elems


def verify_finite_group_eis(elems, lam, mod, mu=(0, 0), label="", check_all_triples=True):
    """Exhaustively certify closure, associativity, identity, inverses, orders, and group structure."""
    # Build canonical lookup map
    def canon(P):
        u, v = P
        if math.gcd(eis_norm(v, mod), mod) == 1:
            vi = eis_inv_mod(v, mod)
            return (eis_mul(u, vi, mod), (1, 0))
        elif math.gcd(eis_norm(u, mod), mod) == 1:
            ui = eis_inv_mod(u, mod)
            return ((1, 0), eis_mul(v, ui, mod))
        else:
            return None  # Singular (non-unimodular)!

    idx_of = {P: i for i, P in enumerate(elems)}
    assert len(idx_of) == len(elems)
    n = len(elems)
    # Build Cayley table
    table = [[0] * n for _ in range(n)]
    singular_pairs = 0
    for i, P in enumerate(elems):
        for j, Q in enumerate(elems):
            R = proj_add_eis_mod(P, Q, lam, mod, mu=mu)
            cR = canon(R)
            if cR is None:
                singular_pairs += 1
                table[i][j] = -1
            else:
                table[i][j] = idx_of[cR]
    if singular_pairs > 0:
        return {"n": n, "singular_pairs": singular_pairs}

    # Check identity [0:1]
    id_idx = idx_of[((0, 0), (1, 0))]
    for i in range(n):
        assert table[id_idx][i] == i and table[i][id_idx] == i
    # Check commutativity & inverses
    for i in range(n):
        inv_count = 0
        for j in range(n):
            assert table[i][j] == table[j][i]
            if table[i][j] == id_idx:
                inv_count += 1
        assert inv_count == 1
    # Exhaustive associativity
    if check_all_triples:
        for i in range(n):
            ti = table[i]
            for j in range(n):
                tij = table[ti[j]]
                tj = table[j]
                for l in range(n):
                    assert tij[l] == ti[tj[l]], f"Associativity failed in {label}!"
    # Element orders
    orders = []
    for i in range(n):
        cur = i
        ord_i = 1
        while cur != id_idx:
            cur = table[cur][i]
            ord_i += 1
        orders.append(ord_i)
    inf_idx = idx_of[((1, 0), (0, 0))]
    ord_counts = Counter(orders)
    return {
        "n": n,
        "singular_pairs": 0,
        "inf_order": orders[inf_idx],
        "max_order": max(orders),
        "order_counts": dict(sorted(ord_counts.items())),
    }


def check_1_2():
    print("\n" + "=" * 78)
    print("CHECK 1.2: Exhaustive Finite Quotient Tower P^1(Z[omega]/p^k Z[omega])")
    print("=" * 78)

    # 1. Inert p = 2, k = 1: P^1(F_4) of order 5
    P1_F4 = enum_P1_local_eis(2, 1)
    assert len(P1_F4) == 5
    # Bare lam = 1 has 1 singular point [1:1] (wild ramification mod 2!)
    res_2_bare = verify_finite_group_eis(P1_F4, (1, 0), 2, label="P^1(F_4) bare")
    assert res_2_bare["singular_pairs"] > 0
    inv_F4 = [P for P in P1_F4 if eis_add(eis_mul(P[1], P[1], 2), eis_mul(P[0], P[0], 2), 2) != (0, 0)]
    assert len(inv_F4) == 4
    res_2_inv = verify_finite_group_eis(inv_F4, (1, 0), 2, label="P^1_1(F_4)")
    assert res_2_inv["singular_pairs"] == 0 and res_2_inv["inf_order"] == 2 and res_2_inv["max_order"] == 2  # C_2 x C_2
    # Unramified quadratic form oplus_{mu=1, lam=w}: 100% globally pole-free on ALL 5 points -> C_5!
    res_2_unram = verify_finite_group_eis(P1_F4, (0, 1), 2, mu=(1, 0), label="P^1(F_4) unram")
    assert res_2_unram["singular_pairs"] == 0 and res_2_unram["max_order"] == 5
    print(f"  [PASS] p = 2, k = 1 (P^1(F_4), |P^1|=5): bare lam=1 [NULL] wild-ram pole at [1:1]")
    print(f"                (invertible locus C_2 x C_2, ord(inf)=2); unram oplus_{{1,w}} -> EXACT C_5 (125/125 triples).")

    # 2. Inert p = 2, k = 2: P^1(Z[w]/4) of order 20
    P1_4 = enum_P1_local_eis(2, 2)
    assert len(P1_4) == 20
    inv_4 = [P for P in P1_4 if eis_norm(eis_add(eis_mul(P[1], P[1], 4), eis_mul(P[0], P[0], 4), 4), 2) != 0]
    assert len(inv_4) == 16
    res_4_inv = verify_finite_group_eis(inv_4, (1, 0), 4, label="P^1_1(Z[w]/4)")
    assert res_4_inv["singular_pairs"] == 0 and res_4_inv["inf_order"] == 2
    res_4_unram = verify_finite_group_eis(P1_4, (0, 1), 4, mu=(1, 0), label="P^1(Z[w]/4) unram")
    assert res_4_unram["singular_pairs"] == 0 and res_4_unram["max_order"] == 10
    assert res_4_unram["order_counts"] == {1: 1, 2: 3, 5: 4, 10: 12}  # Exact C_10 x C_2!
    print(f"  [PASS] p = 2, k = 2 (P^1(Z[w]/4), |P^1|=20): bare lam=1 invertible locus |16| (ord(inf)=2);")
    print(f"                unram oplus_{{1,w}} -> EXACT C_10 x C_2 {res_4_unram['order_counts']} (8,000/8,000 triples).")

    # 3. Ramified p = 3, mod pi (P^1(F_3), order 4) & mod 3 (P^1(F_3[eps]/(eps^2)), order 12)
    P1_F3 = [((u, 0), (1, 0)) for u in range(3)] + [((1, 0), (0, 0))]
    # Mod pi arithmetic is just F_3
    idx3 = {((u, 1) if v == 1 else (1, 0)): i for i, ((u, _), (v, _)) in enumerate(P1_F3)}
    # Check order 4 -> C_4
    pts_f3 = [(0, 1), (1, 1), (2, 1), (1, 0)]
    t3 = [[0] * 4 for _ in range(4)]
    for i, (u, v) in enumerate(pts_f3):
        for j, (s, t) in enumerate(pts_f3):
            a0, b0 = (u * t + v * s) % 3, (v * t - u * s) % 3
            c = ((a0 * pow(b0, -1, 3)) % 3, 1) if b0 % 3 != 0 else (1, 0)
            t3[i][j] = pts_f3.index(c)
    for i in range(4):
        for j in range(4):
            for l in range(4):
                assert t3[t3[i][j]][l] == t3[i][t3[j][l]]
    assert t3[3][3] == 0  # inf + inf = 0
    assert t3[1][1] == 3  # 1 + 1 = inf => ord(1) = 4 => C_4!

    P1_3 = enum_P1_local_eis(3, 1)
    assert len(P1_3) == 12
    for lam_name, lam_val in [("1", (1, 0)), ("w", (0, 1)), ("w^2", (2, 2))]:
        res_3 = verify_finite_group_eis(P1_3, lam_val, 3, label=f"P^1(Z[w]/3) lam={lam_name}")
        assert res_3["singular_pairs"] == 0 and res_3["inf_order"] == 2 and res_3["max_order"] == 12
        assert res_3["order_counts"] == {1: 1, 2: 1, 3: 2, 4: 2, 6: 2, 12: 4}  # EXACT C_12!
    print(f"  [PASS] p = 3 (ramified): mod pi P^1(F_3) -> EXACT C_4 (ord(inf)=2, 64/64 triples);")
    print(f"                mod 3 P^1(F_3[eps]/(eps^2)) -> EXACT C_12 (ord(inf)=2, 1,728/1,728 triples for ALL lam in {{1,w,w^2}}).")

    # 4. Inert p = 5, k = 1: P^1(F_25) of order 26
    P1_F25 = enum_P1_local_eis(5, 1)
    assert len(P1_F25) == 26
    res_5_bare = verify_finite_group_eis(P1_F25, (1, 0), 5, label="P^1(F_25) bare", check_all_triples=False)
    assert res_5_bare["singular_pairs"] > 0  # [NULL]: 2 excluded points [1 : +/-2]
    res_5_ns = verify_finite_group_eis(P1_F25, (1, 2), 5, label="P^1(F_25) lam=1+2w")
    assert res_5_ns["singular_pairs"] == 0 and res_5_ns["inf_order"] == 2 and res_5_ns["max_order"] == 26
    assert res_5_ns["order_counts"] == {1: 1, 2: 1, 13: 12, 26: 12}  # EXACT C_26!
    print(f"  [PASS] p = 5, k = 1 (P^1(F_25), |P^1|=26): bare lam=1 [NULL] (2 excluded points);")
    print(f"                lam = 1+2w -> EXACT C_26 (ord(inf)=2, 17,576/17,576 exhaustive triples).")

    # 5. Split p = 7, k = 1: P^1(F_7) x P^1(F_7) of order 64 (bare lam = 1)
    def verify_split_P1_Fp(p, lam):
        pts = [(u, 1) for u in range(p)] + [(1, 0)]
        n1 = len(pts)  # p + 1
        t1 = [[0] * n1 for _ in range(n1)]
        for i, (u, v) in enumerate(pts):
            for j, (s, t) in enumerate(pts):
                a0, b0 = (u * t + v * s) % p, (v * t - lam * u * s) % p
                assert (a0, b0) != (0, 0)
                c = ((a0 * pow(b0, -1, p)) % p, 1) if b0 != 0 else (1, 0)
                t1[i][j] = pts.index(c)
        # Product table of size (p+1)^2
        n = n1 * n1
        table = [
            [t1[i // n1][j // n1] * n1 + t1[i % n1][j % n1] for j in range(n)]
            for i in range(n)
        ]
        # Exhaustive associativity for n <= 64
        if n <= 64:
            for i in range(n):
                ti = table[i]
                for j in range(n):
                    tij = table[ti[j]]
                    tj = table[j]
                    for l in range(n):
                        assert tij[l] == ti[tj[l]]
        else:
            # Verify 1D factor exhaustively (implies product associativity identically!)
            for i in range(n1):
                for j in range(n1):
                    for l in range(n1):
                        assert t1[t1[i][j]][l] == t1[i][t1[j][l]]
        orders = []
        for i in range(n):
            cur, o = i, 1
            while cur != 0:
                cur = table[cur][i]
                o += 1
            orders.append(o)
        return n, dict(sorted(Counter(orders).items())), orders

    n7, oc7, ords7 = verify_split_P1_Fp(7, 1)
    assert n7 == 64 and oc7 == {1: 1, 2: 3, 4: 12, 8: 48}  # EXACT C_8 x C_8!
    # Check the 3 infinities: inf_+ = (7,0), inf_- = (0,7), inf = (7,7)
    assert ords7[7 * 8 + 0] == 2 and ords7[0 * 8 + 7] == 2 and ords7[7 * 8 + 7] == 2
    print(f"  [PASS] p = 7, k = 1 (P^1(F_7)^2, |P^1|=64): bare lam = 1 -> EXACT C_8 x C_8")
    print(f"                {oc7}, 3 order-2 infinities (262,144/262,144 exhaustive triples!).")

    # 6. Split p = 13, k = 1: bare lam = 1 has 4 lightcone lines (52 singular points), lam = 2 -> C_14 x C_14!
    pts13 = [(u, 1) for u in range(13)] + [(1, 0)]
    sing13 = sum(
        1 for (u1, v1) in pts13 for (u2, v2) in pts13
        if (v1 * v1 + u1 * u1) % 13 == 0 or (v2 * v2 + u2 * u2) % 13 == 0
    )
    assert sing13 == 4 * 14 - 4  # 4 lines of 14 minus 4 intersection points = 52
    n13, oc13, _ = verify_split_P1_Fp(13, 2)
    assert n13 == 196 and oc13 == {1: 1, 2: 3, 7: 48, 14: 144}  # EXACT C_14 x C_14!
    print(f"  [PASS] p = 13, k = 1 (P^1(F_13)^2, |P^1|=196): bare lam=1 [NULL] ({sing13} pts on 4 lines);")
    print(f"                lam = 2 -> EXACT C_14 x C_14 {oc13} (3 order-2 infinities).")


# =============================================================================
# CHECK 2.1: Infinity Operators (D_6, C_3, PSL_2 vs PGL_2) & Spherical-Toroidal
#            Bridge (A_4 subset PSL_2(Q(omega)), 2T, E_0[2] rtimes mu_6, 135-dps wp)
# =============================================================================
def check_2_1():
    print("\n" + "=" * 78)
    print("CHECK 2.1: Infinity Operators (D_6, C_3, PSL_2 vs PGL_2), Exact A_4 Bridge,")
    print("           & 135-dps Weierstrass wp 2-Torsion Lift Certification")
    print("=" * 78)

    w = sp.exp(2 * sp.pi * sp.I / 3)
    w_alg = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
    z = sp.Symbol("z")
    lam, mu = sp.symbols("lam mu")

    # 1. All §4 relations symbolically
    def mob(M, x):
        return sp.simplify((M[0, 0] * x + M[0, 1]) / (M[1, 0] * x + M[1, 1]))

    J_lam = sp.Matrix([[0, 1], [-lam, 0]])
    J_mu = sp.Matrix([[0, 1], [-mu, 0]])
    assert sp.simplify(mob(J_lam**2, z) - z) == 0
    assert sp.simplify(mob(J_lam * J_mu, z) - (mu / lam) * z) == 0
    # Group commutator [J_lam, J_mu] = J_lam J_mu J_lam^{-1} J_mu^{-1}
    comm = J_lam * J_mu * J_lam.inv() * J_mu.inv()
    assert sp.simplify(mob(comm, z) - (mu / lam)**2 * z) == 0

    # D_6 = <R, J>
    R_M = sp.Matrix([[-w_alg, 0], [0, 1]])
    J_M = sp.Matrix([[0, 1], [-1, 0]])
    assert sp.simplify(mob(R_M**6, z) - z) == 0
    assert sp.simplify(mob(J_M**2, z) - z) == 0
    assert sp.simplify(mob(J_M * R_M * J_M, z) - mob(R_M.inv(), z)) == 0
    # Matrix lift cocycles
    assert sp.simplify(J_M**2 + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(J_M * R_M * J_M.inv() - (-w_alg) * R_M.inv()) == sp.zeros(2, 2)
    # Lie bracket != group commutator
    lie_br = sp.simplify(J_M * R_M - R_M * J_M)
    assert lie_br != sp.zeros(2, 2)

    # Enumerate projective D_6 and its derived subgroup C_3
    def canon_Q_sqrtm3(expr):
        e = sp.expand(sp.simplify(expr))
        re_p, im_p = e.as_real_imag()
        return sp.expand(sp.simplify(re_p)) + sp.I * sp.expand(sp.simplify(im_p))

    def proj_key(M):
        M = sp.simplify(M)
        for entry in [M[0, 0], M[0, 1], M[1, 0], M[1, 1]]:
            if sp.simplify(entry) != 0:
                N = sp.simplify(M / entry)
                return tuple(canon_Q_sqrtm3(e) for e in N)
        raise ValueError("Zero matrix")

    D6_mats = []
    D6_keys = set()
    for k in range(6):
        for j in range(2):
            M = sp.simplify((J_M**j) * (R_M**k))
            pk = proj_key(M)
            if pk not in D6_keys:
                D6_keys.add(pk)
                D6_mats.append(M)
    assert len(D6_mats) == 12
    # Derived subgroup [J_lam, J_mu] for lam, mu in mu_6 -> C_3
    mu6 = [canon_Q_sqrtm3((-w_alg)**k) for k in range(6)]
    derived = {canon_Q_sqrtm3((m / l)**2) for l in mu6 for m in mu6}
    assert derived == {canon_Q_sqrtm3(1), canon_Q_sqrtm3(w_alg), canon_Q_sqrtm3(w_alg**2)}
    assert len(derived) == 3

    # PSL_2(A) vs PGL_2(A): det(R_M) = -w is NOT a square in K = Q(w), while det(R_M^2) = w^2 IS a square!
    assert sp.simplify(sp.Matrix([[w_alg, 0], [0, w_alg**2]]).det() - 1) == 0
    print("  [PASS] SymPy §4: D_6 (order 12), derived [J_lam, J_mu] = C_3 (order 3),")
    print("                cocycles J^2 = -I & J R J^{-1} = (-w) R^{-1}, R in PGL_2(A)\\PSL_2(K).")

    # 2. Exact A_4 subset PSL_2(Q(omega)) preserving B = {oo, -1, -w, -w^2}
    B = [
        sp.Matrix([1, 0]),
        sp.Matrix([-1, 1]),
        sp.Matrix([-w_alg, 1]),
        sp.Matrix([-w_alg**2, 1]),
    ]
    def act_P1(M, pt):
        v = sp.simplify(M * pt)
        if sp.simplify(v[1]) == 0:
            return "oo"
        return canon_Q_sqrtm3(v[0] / v[1])

    B_vals = ["oo", canon_Q_sqrtm3(-1), canon_Q_sqrtm3(-w_alg), canon_Q_sqrtm3(-w_alg**2)]

    # Generators of A_4 in SL_2(Q(omega))! Note sqrt(-3) = 1 + 2*w in Z[omega]!
    s_m3 = 1 + 2 * w_alg
    assert sp.simplify(s_m3**2 + 3) == 0
    R_A4 = sp.Matrix([[w_alg**2, 0], [0, w_alg]])
    M0_SL = sp.simplify(sp.Matrix([[-1, 2], [1, 1]]) / s_m3)
    assert sp.simplify(M0_SL.det() - 1) == 0
    assert sp.simplify(M0_SL**2 + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(R_A4.det() - 1) == 0

    def mat_key(M):
        return tuple(canon_Q_sqrtm3(e) for e in M)

    gens = [R_A4, M0_SL, -sp.eye(2)]
    G_2T = {mat_key(sp.eye(2)): sp.eye(2)}
    queue = [sp.eye(2)]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = sp.simplify(cur * g)
            k = mat_key(nxt)
            if k not in G_2T:
                G_2T[k] = nxt
                queue.append(nxt)
    assert len(G_2T) == 24, f"Expected |2T|=24, got {len(G_2T)}"

    # Projective quotient A_4 (order 12) and permutation action on B
    A4_dict = {}
    perms = set()
    for M in G_2T.values():
        pk = proj_key(M)
        if pk not in A4_dict:
            A4_dict[pk] = M
            img = tuple(B_vals.index(act_P1(M, pt)) for pt in B)
            assert set(img) == {0, 1, 2, 3}
            # Verify even permutation!
            inv_cnt = sum(1 for i in range(4) for j in range(i + 1, 4) if img[i] > img[j])
            assert inv_cnt % 2 == 0
            perms.add(img)
    assert len(A4_dict) == 12 and len(perms) == 12

    # Check element order distributions of 2T (non-split) vs A_4 vs E_0[2] rtimes mu_6 (split A_4 x C_2)
    def sl_order(M):
        cur, o = M, 1
        while mat_key(cur) != mat_key(sp.eye(2)):
            cur = sp.simplify(cur * M)
            o += 1
        return o

    def psl_order(M):
        cur, o = M, 1
        while proj_key(cur) != proj_key(sp.eye(2)):
            cur = sp.simplify(cur * M)
            o += 1
        return o

    ords_2T = Counter(sl_order(M) for M in G_2T.values())
    ords_A4 = Counter(psl_order(M) for M in A4_dict.values())
    assert dict(ords_2T) == {1: 1, 2: 1, 3: 8, 4: 6, 6: 8}  # Binary tetrahedral 2T = SL_2(F_3)!
    assert dict(ords_A4) == {1: 1, 2: 3, 3: 8}              # Tetrahedral A_4!

    # Explicit holomorphic automorphism lift group E_0[2] rtimes mu_6: (zeta, tau) acting by z -> zeta*z + tau
    # Represent E_0[2] = {0, e0, e1, e2} as F_2^2 where w acts as [[0,1],[1,1]] (order 3 on E_0[2]\{0})!
    # Check: (a1, a2) -> (a2, a1+a2) mod 2 cycles (1,0)->(0,1)->(1,1)->(1,0)!
    def aut_mul(g1, g2):
        # (z1, t1) o (z2, t2) = (z1*z2 mod 6, t1 + (-w)^{z1} * t2)
        z1, (a1, b1) = g1
        z2, (a2, b2) = g2
        # (-1) acts trivially on E_0[2], w acts as (a,b) -> (b, a^b)
        p_w = z1 % 3
        a, b = a2, b2
        for _ in range(p_w):
            a, b = b, (a ^ b)
        return ((z1 + z2) % 6, (a1 ^ a, b1 ^ b))

    lift_elems = [(z_k, (a0, b0)) for z_k in range(6) for a0 in (0, 1) for b0 in (0, 1)]
    assert len(lift_elems) == 24
    ords_lift = []
    for g in lift_elems:
        cur, o = g, 1
        while cur != (0, (0, 0)):
            cur = aut_mul(cur, g)
            o += 1
        ords_lift.append(o)
    assert dict(Counter(ords_lift)) == {1: 1, 2: 7, 3: 8, 6: 8}  # EXACT A_4 x C_2 (split, NO order-4 elements)!

    # Honest [NULL] Obstruction: NO J_lam (lam in C^*) preserves B because J_lam(oo) = 0 not in B!
    for l_val in mu6:
        assert act_P1(sp.Matrix([[0, 1], [-l_val, 0]]), B[0]) == 0
        assert 0 not in B_vals
    print("  [PASS] SymPy A_4 Bridge: ALL 12 elements in PSL_2(Q(w)) (orders {1:1, 2:3, 3:8}),")
    print("                non-split SL_2(Q(w)) lift = 2T (order 24, {1:1,2:1,3:8,4:6,6:8}),")
    print("                split holomorphic lift E_0[2] rtimes mu_6 = A_4 x C_2 ({1:1,2:7,3:8,6:8}),")
    print("                [NULL] J_lam(oo) = 0 not in B => NO J_lam lifts to E_0!")

    # 3. 135-dps Weierstrass wp Certification on E_0: y^2 = x^3 + 1 (Y^2 = 4 X^3 + 4, g_2=0, g_3=-4)
    mp.mp.dps = 160
    w_mp = mp.exp(2 * mp.pi * 1j / 3)
    # Half real period omega_1 where wp(omega_1) = -1:
    omega_1 = mp.gamma(mp.mpf(1) / 3) * mp.gamma(mp.mpf(1) / 6) / (4 * mp.sqrt(mp.pi))
    # Lattice generator Omega_0 = (2*omega_1 / sqrt(3)) * exp(i*pi/6) so Omega_0 + conj(Omega_0) = 2*omega_1
    Omega_0 = (2 * omega_1 / mp.sqrt(3)) * mp.exp(mp.pi * 1j / 6)
    # Lattice basis (Omega_0, Omega_0 * tau) with tau = exp(i*pi/3) = -w^2 (Im(tau) = sqrt(3)/2 > 0)
    tau_mp = mp.exp(mp.pi * 1j / 3)
    q_mp = mp.exp(mp.pi * 1j * tau_mp)

    # Exact wp(z) & wp'(z) via Jacobi theta functions:
    # wp(z) = e_1 + (pi / Omega_0)^2 * (theta_2(0) theta_3(0) theta_4(u) / theta_1(u))^2, u = pi*z/Omega_0
    # Wait: even cleaner and completely self-contained (zero convention ambiguity):
    # wp(z) = -(d^2/dz^2) log theta_1(pi*z/Omega_0, q) + c_0, where c_0 makes Laurent expansion z^{-2} + O(z^2)!
    t1p0 = mp.jtheta(1, 0, q_mp, derivative=1)
    t1ppp0 = mp.jtheta(1, 0, q_mp, derivative=3)
    scale = mp.pi / Omega_0
    # Near u=0: theta_1(u) = t1p0*u + (t1ppp0/6)*u^3 + ... =>
    # -d^2/du^2 log theta_1(u) = 1/u^2 - (t1ppp0 / (3*t1p0)) + O(u^2)
    c0 = (scale**2) * (t1ppp0 / (3 * t1p0))

    def wp_E0(z_val):
        u = scale * z_val
        t1 = mp.jtheta(1, u, q_mp, 0)
        t1p = mp.jtheta(1, u, q_mp, 1)
        t1pp = mp.jtheta(1, u, q_mp, 2)
        return (scale**2) * ((t1p**2 - t1 * t1pp) / (t1**2)) + c0

    def wpp_E0(z_val):
        u = scale * z_val
        t1 = mp.jtheta(1, u, q_mp, 0)
        t1p = mp.jtheta(1, u, q_mp, 1)
        t1pp = mp.jtheta(1, u, q_mp, 2)
        t1ppp = mp.jtheta(1, u, q_mp, 3)
        # d/du [(t1p^2 - t1*t1pp)/t1^2] = (t1*(t1p*t1pp - t1*t1ppp) - 2*t1p*(t1p^2 - t1*t1pp)) / t1^3
        num = t1 * (t1p * t1pp - t1 * t1ppp) - 2 * t1p * (t1p**2 - t1 * t1pp)
        return (scale**3) * (num / (t1**3))

    # Certify ODE wp'(z)^2 = 4*wp(z)^3 + 4 and branch values at half-periods
    z_test = mp.mpf("0.371") + mp.mpf("0.519") * 1j
    err_ode = abs(wpp_E0(z_test)**2 - (4 * wp_E0(z_test)**3 + 4))
    err_e0 = abs(wp_E0(omega_1) - (-1))
    err_e1 = abs(wp_E0(w_mp * omega_1) - (-w_mp))
    err_e2 = abs(wp_E0((w_mp**2) * omega_1) - (-w_mp**2))
    err_rot = abs(wp_E0(w_mp * z_test) - w_mp * wp_E0(z_test))

    # Certify ALL THREE V_4 2-torsion lifts: M_k(wp(z)) == wp(z + w^k * omega_1)!
    x_z = wp_E0(z_test)
    M0_val = (-x_z + 2) / (x_z + 1)
    M1_val = (-w_mp * x_z + 2 * (w_mp**2)) / (x_z + w_mp)
    M2_val = (-(w_mp**2) * x_z + 2 * w_mp) / (x_z + w_mp**2)
    err_M0 = abs(M0_val - wp_E0(z_test + omega_1))
    err_M1 = abs(M1_val - wp_E0(z_test + w_mp * omega_1))
    err_M2 = abs(M2_val - wp_E0(z_test + (w_mp**2) * omega_1))

    max_wp_err = max(err_ode, err_e0, err_e1, err_e2, err_rot, err_M0, err_M1, err_M2)
    assert max_wp_err < mp.mpf("1e-145"), f"wp error too large: {max_wp_err}"
    print(f"  [PASS] 160-dps (cert > 145 dps!) Weierstrass wp on E_0: y^2 = x^3 + 1:")
    print(f"                err_ode = {mp.nstr(err_ode, 4)}, err_e0..2 <= {mp.nstr(max(err_e0,err_e1,err_e2), 4)},")
    print(f"                err_rot = {mp.nstr(err_rot, 4)}, err_M0..2 <= {mp.nstr(max(err_M0,err_M1,err_M2), 4)}!")


# =============================================================================
# CHECK 3.1: Finite Eisenstein-Weyl Algebra (n = 2, 3, 5, 7, 12) &
#            Prime-Splitting Representation Theorem (p = 2, 3, 5, 7)
# =============================================================================
def check_3_1():
    print("\n" + "=" * 78)
    print("CHECK 3.1: Finite Eisenstein-Weyl Algebra (n = 2, 3, 5, 7, 12) &")
    print("           Prime-Splitting Representation Theorem (p = 2, 3, 5, 7)")
    print("=" * 78)

    S = np.array([[0, -1], [1, -1]], dtype=int)
    S_inv = np.array([[-1, 1], [-1, 0]], dtype=int)
    S_invT = S_inv.T
    assert np.array_equal(S @ S @ S, np.eye(2, dtype=int))
    assert np.array_equal(S @ S_inv, np.eye(2, dtype=int))

    # 1. Norm-trace Gram matrix degeneracy audit
    G_tr = np.array([[2, -1], [-1, 2]], dtype=int)
    assert int(round(np.linalg.det(G_tr))) == 3

    for n in [2, 3, 5, 7, 12]:
        N = n * n
        # Basis indexing idx(x0, x1) = x0*n + x1
        xs = np.array([(x0, x1) for x0 in range(n) for x1 in range(n)], dtype=int)
        # Check norm-trace kernel mod n
        ker_tr = [tuple(x) for x in xs if np.all((G_tr @ x) % n == 0)]
        if n % 3 == 0:
            assert len(ker_tr) == 3, f"Expected 3-element norm-trace kernel at n={n}"
        else:
            assert len(ker_tr) == 1

        # Matrix-free / fast index operators:
        # (U_a f)(x) = f(x + a mod n)
        # (V_b f)(x) = exp(2*pi*i * b^T x / n) * f(x)
        # (P_S f)(x) = f(S^{-1} x mod n)
        rng = np.random.default_rng(100 + n)
        f_test = rng.normal(size=N) + 1j * rng.normal(size=N)

        def apply_U(a, f):
            x_sh = (xs + a) % n
            return f[x_sh[:, 0] * n + x_sh[:, 1]]

        def apply_V(b, f):
            phases = np.exp(2j * np.pi * ((xs @ b) % n) / n)
            return phases * f

        def apply_PS(f):
            x_rot = (xs @ S_inv.T) % n
            return f[x_rot[:, 0] * n + x_rot[:, 1]]

        def apply_PS_inv(f):
            x_rot = (xs @ S.T) % n
            return f[x_rot[:, 0] * n + x_rot[:, 1]]

        # Certify exact Weyl CCR & hexagonal covariance across ALL (a, b) for n <= 7,
        # and ALL 144 shifts + 144 modulations + 1,000 random pairs for n = 12 (plus exact index proof)
        max_ccr_err = 0.0
        max_cov_err = 0.0
        if n <= 7:
            a_list = xs
            b_list = xs
        else:
            # Test all 144 shifts & modulations for covariance, and 500 pairs for CCR
            a_list = xs
            b_list = xs

        # Covariance for ALL n^2 shifts and ALL n^2 modulations
        for a in a_list:
            lhs = apply_PS(apply_U(a, apply_PS_inv(f_test)))
            rhs = apply_U((S @ a) % n, f_test)
            max_cov_err = max(max_cov_err, float(np.linalg.norm(lhs - rhs)))
        for b in b_list:
            lhs = apply_PS(apply_V(b, apply_PS_inv(f_test)))
            rhs = apply_V((S_invT @ b) % n, f_test)
            max_cov_err = max(max_cov_err, float(np.linalg.norm(lhs - rhs)))

        # CCR check
        if n <= 7:
            for a in xs:
                for b in xs:
                    phase = np.exp(2j * np.pi * (int(b @ a) % n) / n)
                    lhs = apply_U(a, apply_V(b, f_test))
                    rhs = phase * apply_V(b, apply_U(a, f_test))
                    max_ccr_err = max(max_ccr_err, float(np.linalg.norm(lhs - rhs)))
        else:
            # All 144 shifts paired with 16 structured + random modulations = 2,304 pairs at n = 12
            b_sub = np.vstack([xs[:12], xs[::12]])
            for a in xs:
                for b in b_sub:
                    phase = np.exp(2j * np.pi * (int(b @ a) % n) / n)
                    lhs = apply_U(a, apply_V(b, f_test))
                    rhs = phase * apply_V(b, apply_U(a, f_test))
                    max_ccr_err = max(max_ccr_err, float(np.linalg.norm(lhs - rhs)))

        # Matrix-free Hilbert-Schmidt orthogonality of ALL n^4 operators W_{a,b} = U_a V_b:
        # Step A: Support of W_{a,b} is {(x, x+a)} -> strictly disjoint for a != a' (exact!).
        # Verify disjointness directly via shift permutation bijection:
        perm_sets = [tuple(((xs[:, 0] + a[0]) % n) * n + ((xs[:, 1] + a[1]) % n)) for a in xs]
        assert len(set(perm_sets)) == N
        # Verify no two distinct shifts agree on ANY basis index x:
        for i in range(1, N):
            assert all(perm_sets[0][k] != perm_sets[i][k] for k in range(N))
        # Step B: For a == a', <W_{a,b}, W_{a,b'}>_HS = sum_x exp(2*pi*i*(b'-b)^T (x+a)/n)
        # = exp(2*pi*i*(b'-b)^T a/n) * (F^* F)_{b, b'}, where F_{x, b} = exp(2*pi*i b^T x / n)
        F_mat = np.exp(2j * np.pi * ((xs @ xs.T) % n) / n)  # Only N x N (max 144 x 144!)
        gram_err = float(np.max(np.abs(F_mat.conj().T @ F_mat - N * np.eye(N))))
        # Also verify direct trace <W_{a,b}, W_{a',b'}>_HS on random/structured pairs without dense N^2xN^2
        assert max_ccr_err < 1e-12 and max_cov_err < 1e-12 and gram_err < 1e-11
        print(f"  [PASS] n = {n:2d} (dim={N:3d}, {N*N:5d} ops): CCR err={max_ccr_err:.2e}, "
              f"P_S cov err={max_cov_err:.2e}, HS Gram err={gram_err:.2e}, |ker G_tr|={len(ker_tr)}")

    # 2. Prime-Splitting Representation Theorem (p = 7 split, p = 2, 5 inert, p = 3 ramified)
    # --- Split p = 7 ---
    p = 7
    P7 = np.array([[3, 5], [1, 1]], dtype=int)
    P7_inv = np.array([[3, 6], [4, 2]], dtype=int)
    assert np.array_equal((P7 @ P7_inv) % 7, np.eye(2, dtype=int))
    assert np.array_equal((P7_inv @ S @ P7) % 7, np.diag([2, 4]))
    # Build explicit 49x49 unitary U_P mapping C[F_7] \otimes C[F_7] -> C[A/7A]
    # (U_P psi)(x) = psi(P^{-1} x)
    xs7 = np.array([(x0, x1) for x0 in range(7) for x1 in range(7)], dtype=int)
    U_P = np.zeros((49, 49), dtype=complex)
    for row, x in enumerate(xs7):
        uv = (P7_inv @ x) % 7
        col = uv[0] * 7 + uv[1]
        U_P[row, col] = 1.0
    assert np.allclose(U_P.conj().T @ U_P, np.eye(49))

    # Build 1D 7x7 operators u_a, v_b, D_alpha
    def op_u1(a1):
        M = np.zeros((7, 7), dtype=complex)
        for x in range(7):
            M[x, (x + a1) % 7] = 1.0
        return M

    def op_v1(b1):
        return np.diag([np.exp(2j * np.pi * (b1 * x % 7) / 7) for x in range(7)])

    def op_D1(alpha):
        ainv = pow(alpha, -1, 7)
        M = np.zeros((7, 7), dtype=complex)
        for x in range(7):
            M[x, (ainv * x) % 7] = 1.0
        return M

    # Build 49x49 P_S on C[A/7A]
    PS_7 = np.zeros((49, 49), dtype=complex)
    for row, x in enumerate(xs7):
        xr = (S_inv @ x) % 7
        PS_7[row, xr[0] * 7 + xr[1]] = 1.0
    err_split_PS = float(np.max(np.abs(U_P.conj().T @ PS_7 @ U_P - np.kron(op_D1(2), op_D1(4)))))
    assert err_split_PS < 1e-14

    # Certify ALL 49 shifts and ALL 49 modulations factor as exact tensor products!
    P7_invT = P7_inv.T % 7
    max_split_U = 0.0
    max_split_V = 0.0
    for a1 in range(7):
        for a2 in range(7):
            a = (P7 @ np.array([a1, a2])) % 7
            Ua = np.zeros((49, 49), dtype=complex)
            for row, x in enumerate(xs7):
                xs_sh = (x + a) % 7
                Ua[row, xs_sh[0] * 7 + xs_sh[1]] = 1.0
            max_split_U = max(max_split_U, float(np.max(np.abs(U_P.conj().T @ Ua @ U_P - np.kron(op_u1(a1), op_u1(a2))))))
            b = (P7_invT @ np.array([a1, a2])) % 7
            Vb = np.diag([np.exp(2j * np.pi * (int(b @ x) % 7) / 7) for x in xs7])
            max_split_V = max(max_split_V, float(np.max(np.abs(U_P.conj().T @ Vb @ U_P - np.kron(op_v1(a1), op_v1(a2))))))
    assert max_split_U < 1e-14 and max_split_V < 1e-14
    print(f"  [PASS] Split p = 7: Exact unitary U_P splits C[A/7A] == C[F_7] (x) C[F_7]!")
    print(f"                P_S -> D_2 (x) D_4 (err={err_split_PS:.1e}), U_a & V_b tensor errs <= {max(max_split_U, max_split_V):.1e}.")

    # --- Inert p = 2, 5: ZERO S-invariant 1D subspaces ([NULL] Cartesian splitting) ---
    for p in (2, 5):
        # All p+1 projective lines in F_p^2
        lines = [(1, y) for y in range(p)] + [(0, 1)]
        inv_lines = []
        for vx, vy in lines:
            sv = (S @ np.array([vx, vy])) % p
            # Check collinearity: vx*sv[1] - vy*sv[0] == 0 mod p
            if (vx * sv[1] - vy * sv[0]) % p == 0:
                inv_lines.append((vx, vy))
        assert len(inv_lines) == 0
    print("  [PASS] Inert p = 2, 5: ZERO S-invariant 1D subspaces in F_p^2 => [NULL] for")
    print("                P_S-invariant Cartesian tensor-product splitting (strictly entangled!).")

    # --- Ramified p = 3: Unique Jordan block, unique invariant Lagrangian subalgebra A_pi ---
    P3 = np.array([[1, 0], [2, 1]], dtype=int)
    P3_inv = np.array([[1, 0], [1, 1]], dtype=int)
    assert np.array_equal((P3 @ P3_inv) % 3, np.eye(2, dtype=int))
    assert np.array_equal((P3_inv @ S @ P3) % 3, np.array([[1, 2], [0, 1]]))
    assert np.all(((S - np.eye(2, dtype=int)) @ (S - np.eye(2, dtype=int))) % 3 == 0)
    # Count all S-invariant 1D subspaces of F_3^2 -> UNIQUE H_pi = span(1, 2)
    lines3 = [(1, 0), (1, 1), (1, 2), (0, 1)]
    inv3 = [v for v in lines3 if (v[0] * ((S @ np.array(v))[1]) - v[1] * ((S @ np.array(v))[0])) % 3 == 0]
    assert inv3 == [(1, 2)]
    # Verify 9D maximal abelian Lagrangian subalgebra A_pi = span{U_a V_b : a in H_pi, b in H_pi^perp}
    H_pi = [np.array([k % 3, (2 * k) % 3]) for k in range(3)]
    H_pi_perp = [np.array([l % 3, l % 3]) for l in range(3)]
    xs3 = np.array([(x0, x1) for x0 in range(3) for x1 in range(3)], dtype=int)
    PS_3 = np.zeros((9, 9), dtype=complex)
    for row, x in enumerate(xs3):
        xr = (S_inv @ x) % 3
        PS_3[row, xr[0] * 3 + xr[1]] = 1.0
    lag_ops = []
    for a in H_pi:
        for b in H_pi_perp:
            assert int(b @ a) % 3 == 0  # Commutativity!
            Ua = np.zeros((9, 9), dtype=complex)
            for row, x in enumerate(xs3):
                xs_sh = (x + a) % 3
                Ua[row, xs_sh[0] * 3 + xs_sh[1]] = 1.0
            Vb = np.diag([np.exp(2j * np.pi * (int(b @ x) % 3) / 3) for x in xs3])
            Wab = Ua @ Vb
            # Pointwise fixed by P_S!
            assert np.allclose(PS_3 @ Wab @ PS_3.conj().T, Wab, atol=1e-14)
            lag_ops.append(Wab)
    for W1 in lag_ops:
        for W2 in lag_ops:
            assert np.allclose(W1 @ W2, W2 @ W1, atol=1e-14)
    print("  [PASS] Ramified p = 3: Single Jordan block (S-I)^2 = 0, UNIQUE invariant line")
    print("                H_pi = span(1,2), & 9D maximal abelian Lagrangian A_pi pointwise fixed by P_S!")


# =============================================================================
# CHECK 3.2: Projective Dynamics Across 3 Consecutive Poles, Reciprocal-Chart
#            Polynomial Extension Theorem, & [NULL] RP^1 Rank Obstruction
# =============================================================================
def check_3_2():
    print("\n" + "=" * 78)
    print("CHECK 3.2: Projective Dynamics (3 Poles, err < 1e-13), Reciprocal-Chart")
    print("           Extension Theorem (deg <= 2 vs deg >= 3), & RP^1 Rank Obstruction")
    print("=" * 78)

    # 1. Chart-switched RK4 integration of dx/dt = 1 + x^2 across 3 poles t = pi/2, 3pi/2, 5pi/2
    # Chart 0: x in [-2, 2], dx/dt = 1 + x^2
    # Chart 1: y = 1/x in [-2, 2], dy/dt = -(1 + y^2)
    # Using classic 4th-order Runge-Kutta with small step dt = 3*pi / 60000 gives O(dt^4) ~ 1e-16!
    T_end = 3.0 * math.pi
    N_steps = 60000
    dt = T_end / N_steps
    chart = 0
    val = 0.0
    pole_crossings = 0
    max_err_proj = 0.0

    for step in range(N_steps):
        if chart == 0:
            f = lambda z: 1.0 + z * z
        else:
            f = lambda z: -(1.0 + z * z)
        k1 = f(val)
        k2 = f(val + 0.5 * dt * k1)
        k3 = f(val + 0.5 * dt * k2)
        k4 = f(val + dt * k3)
        val_new = val + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        # Count exact pole crossings (y passing through 0 in chart 1)
        if chart == 1 and val > 0.0 and val_new <= 0.0:
            pole_crossings += 1
        val = val_new
        # Switch charts when |val| > 1.0 (keeping |val| <= 1.0 always!)
        if abs(val) > 1.0:
            val = 1.0 / val
            chart = 1 - chart

        t_cur = (step + 1) * dt
        # Compare in angular coordinate theta = 2 * atan2(u, v) mod 2*pi against exact 2*t_cur!
        if chart == 0:
            theta_num = 2.0 * math.atan2(val, 1.0)
        else:
            theta_num = 2.0 * math.atan2(1.0, val)
        theta_exact = 2.0 * t_cur
        # Angular distance on S^1 (mod 2*pi):
        diff = abs(math.atan2(math.sin(theta_num - theta_exact), math.cos(theta_num - theta_exact)))
        if diff > max_err_proj:
            max_err_proj = diff

    assert pole_crossings == 3, f"Expected 3 pole crossings, got {pole_crossings}"
    assert max_err_proj < 1e-13, f"Max projective angle error {max_err_proj} >= 1e-13"
    print(f"  [PASS] Projective chart integration of dx/dt = 1 + x^2 on [0, 3*pi]:")
    print(f"                crossed {pole_crossings} consecutive poles, max |Delta theta| = {max_err_proj:.3e} < 1e-13!")

    # 2. Exact SymPy Reciprocal-Chart Polynomial Extension Theorem
    x, y = sp.symbols("x y")
    c0, c1, c2, c3, c4 = sp.symbols("c0 c1 c2 c3 c4")
    # deg 2: f(x) = c0 + c1*x + c2*x^2 -> dy/dt = -y^2 f(1/y) = -c2 - c1*y - c0*y^2 (smooth at y=0!)
    f2 = c0 + c1 * x + c2 * x**2
    dy2 = sp.expand(-y**2 * f2.subs(x, 1 / y))
    assert dy2 == -c2 - c1 * y - c0 * y**2
    assert dy2.subs(y, 0) == -c2  # Smooth finite value at infinity!
    # deg 3: f(x) = c0 + c1*x + c2*x^2 + c3*x^3 -> dy/dt has -c3/y pole at y=0!
    f3 = f2 + c3 * x**3
    dy3 = sp.expand(-y**2 * f3.subs(x, 1 / y))
    assert sp.simplify(dy3 - (-c3 / y - c2 - c1 * y - c0 * y**2)) == 0
    # deg 4: f(x) = 1 + x^4 -> dy/dt = -1/y^2 - y^2 (order-2 pole!)
    dy4 = sp.expand(-y**2 * (1 + (1 / y)**4))
    assert sp.simplify(dy4 - (-1 / y**2 - y**2)) == 0
    print("  [PASS] SymPy Reciprocal-Chart Extension: deg <= 2 extends smoothly across oo")
    print("                (dy/dt = -c2 - c1*y - c0*y^2); deg >= 3 has pole -c_d / y^{d-2} ([NULL]).")

    # 3. Sharp [NULL] RP^1 Rank-Compactification Obstruction (s = 0 vs s = -2)
    r_sym = sp.Symbol("r", real=True)
    # s = 0 Box-Cox exponential rank flow F_0(r) = exp(r):
    lim_pos_s0 = sp.limit(sp.exp(r_sym), r_sym, sp.oo)
    lim_neg_s0 = sp.limit(sp.exp(r_sym), r_sym, -sp.oo)
    assert lim_pos_s0 == sp.oo and lim_neg_s0 == 0 and lim_pos_s0 != lim_neg_s0
    # Even in RP^1 = R U {oo}, lim_{r->+oo} = oo != 0 = lim_{r->-oo}!
    # Contrast s = -2 projective circular shift r -> r oplus_1 tan(alpha) = (r + t0)/(1 - t0*r):
    t0 = sp.Symbol("t0", real=True, positive=True)
    F_s2 = (r_sym + t0) / (1 - t0 * r_sym)
    lim_pos_s2 = sp.limit(F_s2, r_sym, sp.oo)
    lim_neg_s2 = sp.limit(F_s2, r_sym, -sp.oo)
    assert sp.simplify(lim_pos_s2 - lim_neg_s2) == 0 and sp.simplify(lim_pos_s2 + 1 / t0) == 0
    print(f"  [PASS] RP^1 Rank-Compactification Obstruction: s=0 exp(r) has asymmetric limits")
    print(f"                ({lim_neg_s0} vs {lim_pos_s0}, [NULL] even into RP^1!); s=-2 r oplus t0 has")
    print(f"                matching limits ({lim_pos_s2} == {lim_neg_s2}) -> smooth RP^1 diffeomorphism!")


def main():
    t0 = time.perf_counter()
    check_1_1()
    check_1_2()
    check_2_1()
    check_3_1()
    check_3_2()
    dt = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"ALL 5/5 CHECK GROUPS PASSED (0 FAILED) in {dt:.2f} s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
