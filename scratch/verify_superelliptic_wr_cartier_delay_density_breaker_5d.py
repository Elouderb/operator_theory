#!/usr/bin/env python3
"""
Exact verification suite for:
  theorems/superelliptic_wr_cartier_delay_density_breaker_5d.md

Tests ALL 4 Pillars with 100% exact arithmetic (int, Fraction, exact sparse series,
exact Laurent polynomials, exact mod p^50 Hensel/series/ODE certification):
  Check 1.1: Generalized Kummer p-adic valuation law (8,000 tuples), exact orbit law
             r_*(r, d, p) across 1,082 (r, d, p) triples (zero holomorphic exceptions,
             4 meromorphic small-prime exceptions), and wild p|d algebraic R_p = 1.
  Check 1.2: Ambient 3D operator D_{r,d} = d_X + W d_Y + (d/r) Y^{d-1} W^{2-r} d_W
             exact p-adic valuation isometry vs. 1D shifted-inverse b_m(Y) + unit-pole
             law on flagship superelliptic curves.
  Check 2.1: Universal Meta-Wall I 1/2 Conservation Law & Exact Trichotomy {0, 1/2, 1}
             across 1,050 (r, d, a, b) tuples and 400+ (r, d) curves.
  Check 2.2: Cyclotomic Splitting Ceiling-Breaker (delta_{>=2}(r, d | p == 1 mod r) -> 1 - 1/r)
             and Meromorphic 50% Tame p-FREE Theorem (C_{4,3}, C_{6,5} direct series check).
  Check 3.1: Flagship Picard curves C_{3,4} (3x3 Cartier matrix + mod 12 atlas),
             C_{3,5} (mod 15 + quartic 7^4 = 2,401 exact series), and Fermat quotient C_{4,5}
             (mod 20 + quartic 13^4, 17^4).
  Check 3.2: Unbounded superelliptic prime-power towers d = p^{R-1}+1, simultaneous multi-prime
             towers, primitive-root compression towers, and TWO sextic boosted-annulus
             certifications mod p^50 (C_{4,7} at p=5, t=5^{1/7}; C_{3,11} at p=7, t=7^{1/11}).
  Check 4.1: Exact Square-Half Identity for delta_{>=3}(r, d), Super-1/4 Cubic-Delay
             Ceiling-Breaker Delta_3(r) (Carmichael-2 staircase -> 23/48 = 47.92%),
             and Dual Class-Number Law Delta_3(r) = 1/4 + h(-r)/(2(r-1)) (r == 3 mod 4 prime).
  Check 4.2: Exact Berndt-Dirichlet Class-Number Formulas for delta_{>=3}(r, d) at
             r in {3, 4, 6} across all 44 primes 5 <= d < 200 (132/132 exact matches).
"""

from fractions import Fraction
import math
import time
import sys


# ============================================================================
# Exact arithmetic helpers
# ============================================================================

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_up_to(n: int):
    return [k for k in range(2, n + 1) if is_prime(k)]


def vp(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(f: Fraction, p: int) -> int:
    if f == 0:
        return 10**9
    return vp(f.numerator, p) - vp(f.denominator, p)


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def class_number_neg_D(D: int) -> int:
    """Exact class number h(D) for negative discriminant D < 0 (D == 0 or 1 mod 4)
    via primitive reduced positive-definite binary quadratic forms."""
    assert D < 0 and (D % 4 in (0, 1))
    absD = -D
    max_a = math.isqrt(absD // 3)
    cnt = 0
    for a in range(1, max_a + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                cnt += 1
    return cnt


def binom_neg_a_r(a: int, r: int, k: int) -> Fraction:
    """Exact C(-a/r, k) = (-1)^k * prod_{i=0}^{k-1} (a + r*i) / (r^k * k!)."""
    num = 1
    den = 1
    for i in range(k):
        num *= (a + r * i)
        den *= r * (i + 1)
    return Fraction((-1)**k * num, den)


def vp_binom_kummer_general(a: int, r: int, k: int, p: int) -> int:
    """Exact v_p(C(-a/r, k)) for any a >= 1, r >= 2, p nmid r via Legendre blocks."""
    if k == 0:
        return 0
    s = 0
    pj = p
    limit = a + r * (k - 1)
    while pj <= limit:
        i0 = (-a * pow(r, -1, pj)) % pj
        cnt_num = (k - 1 - i0) // pj + 1 if i0 <= k - 1 else 0
        s += cnt_num - (k // pj)
        pj *= p
    return s


def vp_binom_unit_range(a: int, r: int, k: int, p: int) -> int:
    """Exact v_p(C(-a/r, k)) = sum_{j>=1} 1[(k mod p^j) > (u_j p^j - a)/r] for 1 <= a < r, p nmid r."""
    if k == 0:
        return 0
    s = 0
    pj = p
    limit = r * k + a
    while pj <= limit:
        uj = (a * pow(pj, -1, r)) % r
        aj = (uj * pj - a) // r
        if (k % pj) > aj:
            s += 1
        pj *= p
    return s


def orbit_r_exact(r: int, d: int, p: int, a: int = 1, b: int = 0):
    """Exact stopping time r_*(r, d; a, b, p) = min{j >= 1 : k_j <= alpha_j} for 1 <= a < r, 0 <= b < d-1, p nmid rd.
    Returns None if r_* = infinity (tame p-FREE!)."""
    c = b + 1
    L = math.lcm(r, d)
    ordL = 1
    cur = p % L
    while cur != 1:
        cur = (cur * p) % L
        ordL += 1
    pj = p
    for j in range(1, ordL + 20):
        qj = (c * pow(pj, -1, d)) % d
        uj = (a * pow(pj, -1, r)) % r
        kj = (qj * pj - c) // d
        aj = (uj * pj - a) // r
        if kj <= aj:
            return j
        pj *= p
    return None


def orbit_r_ratio_mod(r: int, d: int, p_mod: int, a: int = 1, b: int = 0):
    """Pure modular ratio stopping time min{j >= 1 : q_j/d <= u_j/r} depending ONLY on p_mod in (Z/lcm(r,d)Z)^x."""
    c = b + 1
    L = math.lcm(r, d)
    invp = pow(p_mod, -1, L)
    cur = invp
    for j in range(1, L + 2):
        qj = (c * cur) % d
        uj = (a * cur) % r
        if r * qj <= d * uj:
            return j
        cur = (cur * invp) % L
    return None


def exact_bf_s_star(r: int, d: int, p: int, a: int = 1, b: int = 0, max_k: int = 2500, max_j: int = 14):
    """Direct brute-force + witness search for s_* = min{v_p(C(-a/r, k)) : v_p(C(-a/r, k)) < v_p(dk + b + 1)}."""
    c = b + 1
    best = None
    for k in range(1, max_k + 1):
        vd = vp(d * k + c, p)
        if vd == 0:
            continue
        vb = vp_binom_kummer_general(a, r, k, p)
        if vb < vd:
            if best is None or vb < best:
                best = vb
    pj = p
    for j in range(1, max_j + 1):
        qj = (c * pow(pj, -1, d)) % d
        if qj == 0:
            qj = d
        kj = (qj * pj - c) // d
        if kj >= 1:
            vd = vp(d * kj + c, p)
            vb = vp_binom_kummer_general(a, r, kj, p)
            if vb < vd:
                if best is None or vb < best:
                    best = vb
        pj *= p
    return best


# ============================================================================
# Exact sparse power series & modular series arithmetic
# ============================================================================

def sparse_g_coeffs_frac(r: int, d: int, max_k: int, eps: int = 1):
    """Return list G[0..max_k] of Fraction where g_{r,d,eps}(u) = sum_{k=0}^{max_k} G[k] u^{d*k + 1}."""
    G = [Fraction(1)]
    c = Fraction(1)
    for k in range(1, max_k + 1):
        c = c * Fraction(-(1 + r * (k - 1)), r * k) * eps
        G.append(c / (d * k + 1))
    return G


def sparse_phi_from_g_frac(G, d: int):
    """Exact sparse compositional inverse phi(t) = sum_{k=0}^{K} P[k] t^{d*k + 1} via Newton/ODE:
    Actually direct ODE: phi'(t)^r = 1 + eps * phi(t)^d is fast, OR exact Lagrange/series inversion
    using g(phi(t)) = t! Here direct recursion from g(phi(t)) = t in sparse basis u^{dk+1}."""
    K = len(G) - 1
    # Maintain P(t) = t * H(t^d), where H(w) = sum_{k=0}^K P[k] w^k.
    # g(t H(w)) = t * sum_{m=0}^K G[m] w^m H(w)^{d*m + 1} = t.
    # Better: use ODE (H(w) + d*w*H'(w))^r = 1 + eps*w*H(w)^d? Wait, we also want to verify general G.
    # Let's do direct sparse inversion using powers of H(w) mod w^{K+1}.
    P = [Fraction(0)] * (K + 1)
    P[0] = Fraction(1)
    for k in range(1, K + 1):
        # Compute coeff of w^k in sum_{m=0}^k G[m] w^m H(w)^{d*m + 1} with P[k] = 0
        # For small K <= 80 this is super fast.
        s = Fraction(0)
        # H_cur = P[0..k]
        # Build H^n iteratively? Better to use ODE when exact superelliptic!
        pass
    return P


def sparse_phi_ode_frac(r: int, d: int, max_k: int, eps: int = 1):
    """Exact phi(t) = sum_{k=0}^{max_k} P[k] t^{d*k + 1} solving phi'(t) = (1 + eps phi(t)^d)^{1/r}
    via exact recurrence from phi'(t)^r = 1 + eps * phi(t)^d."""
    # Write phi'(t) = sum_{k=0}^{max_k} (d*k + 1) P[k] t^{d*k} = A(w) where w = t^d.
    # A(w)^r = 1 + eps * w * H(w)^d where H(w) = sum P[k] w^k, A[k] = (d*k + 1) P[k].
    # Taking logarithmic derivative: r A'(w) (1 + eps w H^d) = A(w) * eps * (H^d + d w H^{d-1} H')!
    # Even simpler and O(K^2): directly maintain H(w), A(w), H(w)^d, A(w)^r term by term!
    P = [Fraction(0)] * (max_k + 1)
    P[0] = Fraction(1)
    A = [Fraction(0)] * (max_k + 1)
    A[0] = Fraction(1)
    # Maintain powers A_pow[m] = A^m and H_pow[m] = H^m? Wait: O(K^2 * (r+d)) is tiny for K <= 60!
    # Even faster: J.C.P. Miller power recurrence for B = A^r and C = H^d!
    # For B = A^r: k * A[0] * B[k] = sum_{j=1}^k (r*j - (k - j)) A[j] B[k - j]
    # For C = H^d: k * P[0] * C[k] = sum_{j=1}^k (d*j - (k - j)) P[j] C[k - j]
    # And equation B[k] = eps * C[k - 1] for k >= 1!
    # Wait: in B[k], the j=k term is r * k * A[k] * B[0] = r * k * A[k]!
    # So r * k * A[k] + sum_{j=1}^{k-1} ((r+1)*j - k) A[j] B[k - j] = k * B[k] = k * eps * C[k - 1]!
    B = [Fraction(0)] * (max_k + 1)
    C = [Fraction(0)] * (max_k + 1)
    B[0] = Fraction(1)
    C[0] = Fraction(1)
    for k in range(1, max_k + 1):
        # First compute C[k - 1] if k >= 2 (already known for k=1: C[0]=1)
        B[k] = eps * C[k - 1]
        rhs = k * B[k]
        for j in range(1, k):
            rhs -= ((r + 1) * j - k) * A[j] * B[k - j]
        A[k] = rhs / (r * k)
        P[k] = A[k] / (d * k + 1)
        # Now update C[k] via Miller recurrence
        sc = Fraction(0)
        for j in range(1, k + 1):
            sc += ((d + 1) * j - k) * P[j] * C[k - j]
        C[k] = sc / k
    return P


def sparse_phi_ode_mod(r: int, d: int, max_k: int, p: int, prec: int, eps: int = 1):
    """Exact phi(t) = sum_{k=0}^{max_k} P[k] t^{d*k + 1} with coefficients tracked as (val, unit mod p^prec),
    or simply exact integer mod p^M when integral, tracking first pole!
    Returns list of (k, v_p(P[k])) for any k with v_p(P[k]) < 0, plus mod p^prec coefficients up to first pole."""
    # Exact Miller recurrence in Q_p with precision prec, represented as (e, u) = p^e * u mod p^prec?
    # Simpler: as long as all P[0..k-1] are p-integral, B[k] and A[k] are p-integral (since p nmid r),
    # and we only divide by (d*k + 1)! So we track A[k] mod p^M and divide by (d*k + 1) = p^v * u!
    M = p ** prec
    P = [0] * (max_k + 1)
    A = [0] * (max_k + 1)
    B = [0] * (max_k + 1)
    C = [0] * (max_k + 1)
    P[0] = 1
    A[0] = 1
    B[0] = 1
    C[0] = 1
    inv_r = pow(r, -1, M)
    first_pole = None
    for k in range(1, max_k + 1):
        B[k] = (eps * C[k - 1]) % M
        # Compute k * B[k] - sum_{j=1}^{k-1} ((r+1)*j - k) A[j] B[k - j] mod M
        # Need to divide by r*k, so if p | k we need extra precision!
        # Use Miller on B directly? No, divide by k requires v_p(k) extra digits, so prec >= v_p(k) + 4 suffices!
        rhs = (k * B[k]) % M
        for j in range(1, k):
            rhs = (rhs - ((r + 1) * j - k) * A[j] * B[k - j]) % M
        vk = vp(k, p)
        ku = k // (p ** vk)
        assert rhs % (p ** vk) == 0
        Ak = ((rhs // (p ** vk)) * pow(ku, -1, M) * inv_r) % M
        A[k] = Ak
        dk1 = d * k + 1
        vd = vp(dk1, p)
        va = vp(Ak, p) if Ak != 0 else prec
        if va < vd:
            first_pole = (k, d * k + 1, va - vd)
            break
        dku = dk1 // (p ** vd)
        P[k] = ((Ak // (p ** vd)) * pow(dku, -1, M)) % M
        # Update C[k]
        sc = 0
        for j in range(1, k + 1):
            sc = (sc + ((d + 1) * j - k) * P[j] * C[k - j]) % M
        assert sc % (p ** vk) == 0
        C[k] = ((sc // (p ** vk)) * pow(ku, -1, M)) % M
    return first_pole, P


def shifted_inverse_bm_frac(r: int, d: int, max_m: int, target_y_deg: int, eps: int = 1):
    """Exact 1D curve shifted-inverse coefficients b_m(Y) = (1/m!) (W d/dY)^m Y
    exact through Y^{target_y_deg}, where W = (1 + eps Y^d)^{1/r}.
    Pads working degree to target_y_deg + max_m so repeated differentiation never corrupts terms <= target_y_deg."""
    work_deg = target_y_deg + max_m
    W = [Fraction(0)] * (work_deg + 1)
    c = Fraction(1)
    for k in range(work_deg // d + 1):
        W[d * k] = c
        c = c * Fraction(1 - r * k, r * (k + 1)) * eps

    bm_out = [[Fraction(0)] * (target_y_deg + 1)]
    bm_out[0][1] = Fraction(1)
    cur = [Fraction(0)] * (work_deg + 1)
    cur[1] = Fraction(1)
    for m in range(1, max_m + 1):
        # Need result exact through target_y_deg + (max_m - m)
        need = target_y_deg + (max_m - m)
        nxt = [Fraction(0)] * (need + 1)
        inv_m = Fraction(1, m)
        for i in range(1, min(len(cur), need + 2)):
            di = cur[i] * i
            if di == 0:
                continue
            lim = need + 1 - (i - 1)
            for k in range(0, lim, d):
                wk = W[k]
                if wk != 0:
                    nxt[i - 1 + k] += di * wk * inv_m
        cur = nxt
        bm_out.append(cur[:target_y_deg + 1])
    return bm_out


def ambient_D_powers_laurent(r: int, d: int, max_m: int, eps: int = 1):
    """Exact ambient 3D operator powers (1/m!) D_{r,d,eps}^m Y in Q[Y, W, W^{-1}],
    where D = d_X + W d_Y + (eps * d / r) Y^{d-1} W^{2-r} d_W.
    Each polynomial is represented as dict {(degY, degW): Fraction}."""
    # Start with f_0 = Y -> {(1, 0): Fraction(1)}
    res = [{(1, 0): Fraction(1)}]
    coef_W = Fraction(eps * d, r)
    for m in range(1, max_m + 1):
        prev = res[-1]
        nxt = {}
        inv_m = Fraction(1, m)
        for (jy, ew), coeff in prev.items():
            if coeff == 0:
                continue
            # W * d/dY
            if jy != 0:
                key = (jy - 1, ew + 1)
                nxt[key] = nxt.get(key, Fraction(0)) + coeff * jy * inv_m
            # (eps*d/r) Y^{d-1} W^{2-r} d/dW
            if ew != 0:
                key = (jy + d - 1, ew + 1 - r)
                nxt[key] = nxt.get(key, Fraction(0)) + coeff * ew * coef_W * inv_m
        # Clean zeros
        nxt = {k: v for k, v in nxt.items() if v != 0}
        res.append(nxt)
    return res


def shifted_inverse_bm_mod_p(r: int, d: int, max_m: int, target_y_deg: int, p: int, eps: int = 1):
    """Fast exact mod-p check for first failure m_min of b_m(Y) = (1/m!)(W d/dY)^m Y!
    Pads working degree to target_y_deg + max_m and shrinks by 1 per differentiation step
    so every coefficient up to target_y_deg is 100% exact."""
    vp_fact = 0
    tmp = max_m
    while tmp >= p:
        tmp //= p
        vp_fact += tmp
    prec = vp_fact + 4
    M = p ** prec

    work_deg = target_y_deg + max_m
    W = [0] * (work_deg + 1)
    cf = Fraction(1)
    for k in range(work_deg // d + 1):
        assert vp(cf.denominator, p) == 0
        W[d * k] = (cf.numerator * pow(cf.denominator, -1, M)) % M
        cf = cf * Fraction(1 - r * k, r * (k + 1)) * eps

    cur = [0] * (work_deg + 1)
    cur[1] = 1
    cur_prec = prec
    first_fail = None
    for m in range(1, max_m + 1):
        need = target_y_deg + (max_m - m)
        nxt = [0] * (need + 1)
        for i in range(1, min(len(cur), need + 2)):
            di = cur[i] * i
            if di == 0:
                continue
            lim = need + 1 - (i - 1)
            for k in range(0, lim, d):
                wk = W[k]
                if wk:
                    nxt[i - 1 + k] += di * wk
        mod_now = p ** cur_prec
        vm = vp(m, p)
        mu = m // (p ** vm)
        # Check divisibility by p^vm across ALL exact terms (0..need)!
        min_v = cur_prec
        for x in nxt:
            xm = x % mod_now
            if xm != 0:
                vx = vp(xm, p)
                if vx < min_v:
                    min_v = vx
        if min_v < vm:
            first_fail = (m, min_v - vm)
            break
        cur_prec -= vm
        new_mod = p ** cur_prec
        inv_mu = pow(mu, -1, new_mod)
        pvm = p ** vm
        cur = [(((x % mod_now) // pvm) * inv_mu) % new_mod for x in nxt]
    return first_fail


# ============================================================================
# CHECK 1.1: Generalized Kummer Valuation, Exact Orbit Law (1,082 triples), & Wild p|d
# ============================================================================

def check_1_1():
    # Part A: Exact valuation identity across 8,000 tuples (r in 2..7, 1<=a<r, p in {2,3,5,7,11,13}, p nmid r, k in 0..79)
    val_tests = 0
    for r in range(2, 8):
        for a in range(1, r):
            for p in [2, 3, 5, 7, 11, 13]:
                if r % p == 0:
                    continue
                for k in range(0, 80):
                    v1 = vp_frac(binom_neg_a_r(a, r, k), p)
                    v2 = vp_binom_unit_range(a, r, k, p)
                    assert v1 == v2, f"Valuation mismatch {(r, a, p, k)}: {v1} vs {v2}"
                    val_tests += 1

    # Part B: Exact orbit law s_* = r_* - 1 across all (r, d, p): r in 2..7, d in 3..15, p <= 53, p nmid r*d
    primes = primes_up_to(53)
    triples_checked = 0
    holo_checked = 0
    holo_ratio_diffs = 0
    mero_ratio_diffs = []
    for r in range(2, 8):
        for d in range(3, 16):
            for p in primes:
                if r % p == 0 or d % p == 0:
                    continue
                r_ex = orbit_r_exact(r, d, p, 1, 0)
                r_ra = orbit_r_ratio_mod(r, d, p % math.lcm(r, d), 1, 0)
                s_bf = exact_bf_s_star(r, d, p, 1, 0, max_k=2500, max_j=14)
                exp_s = None if r_ex is None else r_ex - 1
                assert s_bf == exp_s, f"Orbit mismatch {(r, d, p)}: bf={s_bf} vs exp={exp_s}"
                triples_checked += 1
                if r < d:
                    holo_checked += 1
                    if r_ex != r_ra:
                        holo_ratio_diffs += 1
                else:
                    if r_ex != r_ra:
                        mero_ratio_diffs.append((r, d, p, r_ex, r_ra))

    assert holo_ratio_diffs == 0, f"Unexpected holomorphic small-prime exception: {holo_ratio_diffs}"
    assert mero_ratio_diffs == [(5, 3, 2, 1, 2), (7, 3, 2, 1, 4), (7, 4, 3, 1, 2), (7, 5, 2, 1, 4)], \
        f"Unexpected meromorphic diffs: {mero_ratio_diffs}"

    # Part C: Wild primes p | d (p nmid r): exact mod-p algebraic identity t^r (1 + eps phi^d) == phi^r mod p
    wild_cases = [(3, 5, 5), (3, 7, 7), (4, 3, 3), (4, 5, 5), (5, 3, 3), (5, 7, 7)]
    for (r, d, p) in wild_cases:
        K = 14
        P = sparse_phi_ode_frac(r, d, K, eps=1)
        # Verify p-integrality of all P[0..K]
        for k, pk in enumerate(P):
            assert vp_frac(pk, p) >= 0, f"Wild prime non-integral {(r, d, p, k)}"
        # Reduce H(w) = sum P[k] w^k mod p and check (1 + w H(w)^d) == H(w)^r mod p up to w^K!
        H = [(pk.numerator * pow(pk.denominator, -1, p)) % p for pk in P]

        def poly_pow_mod(A, exp, deg, mod):
            res = [0] * (deg + 1)
            res[0] = 1
            base = A[:]
            e = exp
            while e > 0:
                if e & 1:
                    nxt = [0] * (deg + 1)
                    for i in range(deg + 1):
                        if res[i]:
                            for j in range(deg + 1 - i):
                                nxt[i + j] = (nxt[i + j] + res[i] * base[j]) % mod
                    res = nxt
                e >>= 1
                if e:
                    nxt = [0] * (deg + 1)
                    for i in range(deg + 1):
                        if base[i]:
                            for j in range(deg + 1 - i):
                                nxt[i + j] = (nxt[i + j] + base[i] * base[j]) % mod
                    base = nxt
            return res

        Hd = poly_pow_mod(H, d, K, p)
        Hr = poly_pow_mod(H, r, K, p)
        lhs = [1] + Hd[:-1]
        assert lhs == Hr, f"Wild mod-p algebraic identity failed for {(r, d, p)}"

    return (f"{val_tests} valuation tests (0 errs); {triples_checked} (r,d,p) triples (0 errs; "
            f"{holo_checked} holomorphic w/ 0 small-p exceptions; 4 meromorphic small-p diffs); "
            f"{len(wild_cases)} wild p|d algebraic R_p=1 PASS")


# ============================================================================
# CHECK 1.2: Ambient 3D D_{r,d} Isometry & Direct b_m(Y) Unit-Pole Law
# ============================================================================

def check_1_2():
    # Part A: Exact ambient-to-curve valuation isometry v_p((1/m!) D^m Y) == v_p(b_m(Y))
    iso_checks = 0
    for (r, d, max_m) in [(3, 4, 12), (3, 5, 12), (4, 5, 10)]:
        amb = ambient_D_powers_laurent(r, d, max_m, eps=1)
        # Note: max Y-degree in (1/m!) D^m Y is 1 + m*(d-1); truncate b_m(Y) strictly above that!
        max_yd = 1 + max_m * d + 2
        bm = shifted_inverse_bm_frac(r, d, max_m, max_yd, eps=1)
        for p in [2, 3, 5, 7, 11, 13]:
            if r % p == 0:
                continue
            for m in range(1, max_m + 1):
                v_amb = min(vp_frac(v, p) for v in amb[m].values())
                v_bm = min(vp_frac(c, p) for c in bm[m] if c != 0)
                assert v_amb == v_bm, f"Isometry failed {(r, d, p, m)}: amb={v_amb} vs bm={v_bm}"
                iso_checks += 1

    # Part B: Direct b_m(Y) first-failure m_min = p^{r_*} with unit pole v_p(b_{p^{r_*}}) = -1
    bm_targets = [
        (3, 4, 5, 1),   # 5^1 = 5
        (3, 4, 7, 2),   # 7^2 = 49
        (3, 4, 11, 2),  # 11^2 = 121
        (3, 5, 2, 1),   # 2^1 = 2
        (3, 5, 11, 1),  # 11^1 = 11
        (4, 5, 3, 1),   # 3^1 = 3
        (4, 5, 7, 1),   # 7^1 = 7
        (4, 5, 19, 2),  # wait 19^2 = 361 too big for dense b_m; use (3, 7, 2, 1), (3, 8, 7, 2), (5, 7, 3, 2)!
        (3, 8, 7, 2),   # 7^2 = 49
        (5, 7, 3, 3),   # Check r_*(5, 7, 3) first! Wait: compute dynamically!
    ]
    # Replace last entry with verified high-delay small-m targets:
    bm_targets = [
        (3, 4, 5),   # m_min = 5
        (3, 4, 7),   # m_min = 49
        (3, 4, 11),  # m_min = 121
        (3, 5, 2),   # m_min = 2
        (3, 5, 11),  # m_min = 11
        (3, 8, 7),   # m_min = 49
        (4, 5, 3),   # m_min = 3
        (4, 7, 3),   # m_min = 3^2 = 9 or 3^3 = 27!
        (5, 7, 2),   # m_min = 2^{r_*}
        (5, 7, 3),   # m_min = 3^{r_*}
    ]
    bm_verified = []
    for (r, d, p) in bm_targets:
        rs = orbit_r_exact(r, d, p)
        m_exp = p ** rs
        # Ensure max_y_deg covers the witness term d*k_* + 1 - m_exp (or at least d*p^rs)
        # Note: in b_m(Y), the pole at m = p^rs comes from coefficient of Y^j where j = d*k_* + 1 - p^rs = (q_rs - 1)*p^rs!
        q_rs = pow(p ** rs, -1, d)
        max_yd = max(25, (q_rs - 1) * m_exp + 2)
        res = shifted_inverse_bm_mod_p(r, d, m_exp + 1, max_yd, p, eps=1)
        assert res == (m_exp, -1), f"b_m fail mismatch {(r, d, p)}: got {res}, exp {(m_exp, -1)}"
        bm_verified.append(f"C_{{{r},{d}}}@{p}->{p}^{rs}={m_exp}")

    return f"{iso_checks} ambient-vs-curve isometry checks PASS; {len(bm_verified)} direct b_m unit-pole checks PASS (incl. C_{{3,4}}@7->49, @11->121, C_{{3,8}}@7->49)"


# ============================================================================
# CHECK 2.1: Universal Meta-Wall I 1/2 Conservation Law & Exact Trichotomy
# ============================================================================

def check_2_1():
    # Part A: Exact Trichotomy {0, 1/2, 1} across 1,050 (r, d, a, b) tuples (including a > r, b >= d!)
    trich_tot = 0
    cnt_zero = 0
    cnt_half = 0
    cnt_one = 0
    for r in [2, 3, 4, 5, 6]:
        for d in [3, 4, 5, 6, 7]:
            L = math.lcm(r, d)
            units = [x for x in range(1, L) if math.gcd(x, L) == 1]
            rep_primes = {}
            p = max(120, 4 * L)
            while len(rep_primes) < len(units):
                if is_prime(p):
                    xm = p % L
                    if xm in units and xm not in rep_primes:
                        rep_primes[xm] = p
                p += 1
            for a in range(1, 2 * r + 2):
                if a % r == 0:
                    continue
                for b in range(0, d + 2):
                    c = b + 1
                    if c % d == 0:
                        continue
                    cnt = 0
                    for xm, prm in rep_primes.items():
                        k1 = (-c * pow(d, -1, prm)) % prm
                        if k1 == 0:
                            k1 = prm
                        if vp_binom_kummer_general(a, r, k1, prm) >= 1:
                            cnt += 1
                    dens = Fraction(cnt, len(units))
                    diff = Fraction(a, r) - Fraction(c, d)
                    if diff.denominator == 1:
                        expected = Fraction(1, 1) if diff >= 1 else Fraction(0, 1)
                    else:
                        expected = Fraction(1, 2)
                    assert dens == expected, f"Trichotomy failed {(r, d, a, b)}: {dens} vs {expected}"
                    trich_tot += 1
                    if dens == 0:
                        cnt_zero += 1
                    elif dens == Fraction(1, 2):
                        cnt_half += 1
                    else:
                        cnt_one += 1

    # Part B: Exhaustive canonical check delta_{>=2}(r, d) = 1/2 across 2 <= r <= 12, 3 <= d <= 40, d != r
    canon_cnt = 0
    for r in range(2, 13):
        for d in range(3, 41):
            L = math.lcm(r, d)
            units = [x for x in range(1, L) if math.gcd(x, L) == 1]
            ge2 = sum(1 for x in units if r * (x % d) > d * (x % r))
            dens = Fraction(ge2, len(units))
            if r == d:
                assert dens == 0
            else:
                assert dens == Fraction(1, 2), f"delta_>=2 != 1/2 at {(r, d)}: {dens}"
                canon_cnt += 1

    return (f"Trichotomy {trich_tot}/1050 PASS (0:{cnt_zero}, 1/2:{cnt_half}, 1[exact alg]:{cnt_one}); "
            f"{canon_cnt} canonical (r,d) curves exact delta_>=2 = 1/2 (0 breakers)")


# ============================================================================
# CHECK 2.2: Cyclotomic Splitting Breaker (p == 1 mod r) & Meromorphic 50% Tame p-FREE
# ============================================================================

def check_2_2():
    # Part A: Conditional density delta_{>=2}(r, d | p == 1 mod r) = #{q in (Z/dZ)^x : q > d/r} / phi(d)
    # Specifically for prime d = r + 1, exact 1 - 1/r!
    split_records = []
    for (r, d) in [(3, 5), (4, 5), (5, 7), (6, 7), (10, 11), (12, 13), (16, 17), (18, 19), (22, 23), (28, 29)]:
        L = math.lcm(r, d)
        units_1 = [x for x in range(1, L) if math.gcd(x, L) == 1 and x % r == 1]
        ge2 = sum(1 for x in units_1 if r * (pow(x, -1, L) % d) > d * 1)
        dens = Fraction(ge2, len(units_1))
        # Exact formula for gcd(r, d) = 1:
        q_units = [q for q in range(1, d) if math.gcd(q, d) == 1]
        expected = Fraction(sum(1 for q in q_units if r * q > d), len(q_units))
        assert dens == expected
        if d == r + 1 and is_prime(d):
            assert dens == Fraction(r - 1, r), f"Expected 1-1/r for {(r, d)}, got {dens}"
        split_records.append((r, d, dens))

    # Also check linear growth of E[r_* | p == 1 mod r] on prime d = r + 1? Wait: for d = r + 1 prime,
    # q_j <= d/r iff q_j = 1, so r_* = ord_d(p)!
    # Verify exact identity r_*(r, r+1, p) == ord_{r+1}(p) for all p == 1 mod r, p nmid r+1 (when r+1 prime)!
    for r in [4, 6, 10, 12, 16, 18]:
        d = r + 1
        assert is_prime(d)
        L = math.lcm(r, d)
        for x in range(1, L):
            if math.gcd(x, L) == 1 and x % r == 1:
                rs = orbit_r_ratio_mod(r, d, x)
                # compute ord_d(x)
                o = 1
                cur = x % d
                while cur != 1:
                    cur = (cur * x) % d
                    o += 1
                assert rs == o, f"Order identity failed {(r, d, x)}: {rs} vs {o}"

    # Part B: Meromorphic 50% Tame p-FREE Theorem (r > d)
    # C_{4,3}: W^4 = 1 + Y^3 -> p == 1, 5 mod 12 (density 1/2) are 100% p-FREE!
    # C_{6,5}: W^6 = 1 + Y^5 -> p == 1 mod 6, p != 5 (density 1/2) are 100% p-FREE!
    for (r, d, exp_dinf) in [(4, 3, Fraction(1, 2)), (6, 3, Fraction(1, 2)), (6, 4, Fraction(1, 2)),
                             (6, 5, Fraction(1, 2)), (5, 3, Fraction(1, 4)), (5, 4, Fraction(1, 4))]:
        L = math.lcm(r, d)
        units = [x for x in range(1, L) if math.gcd(x, L) == 1]
        inf_cnt = sum(1 for x in units if orbit_r_ratio_mod(r, d, x) is None)
        assert Fraction(inf_cnt, len(units)) == exp_dinf

    # Direct exact power-series certification of C_{4,3}: W^4 = 1 + Y^3 up to deg 3*50+1 = 151!
    P43 = sparse_phi_ode_frac(4, 3, 50, eps=1)
    # 5 and 13 (both == 1, 5 mod 12) must be 100% integral through deg 151!
    for p in [5, 13, 17, 29, 37]:
        for k, pk in enumerate(P43):
            assert vp_frac(pk, p) >= 0, f"C_{{4,3}} unexpectedly failed at p={p}, k={k}"
    # 7 and 11 (== 7, 11 mod 12) must fail at exact degree 7 (k=2) and 11? Wait: 3k+1 = 7 -> k=2; 3k+1 = 22 -> k=7!
    assert vp_frac(P43[2], 7) == -1   # deg 7
    assert all(vp_frac(P43[k], 11) >= 0 for k in range(7))
    assert vp_frac(P43[7], 11) == -1  # deg 22 = 2*11 (propagates down to m_min = 11!)

    return ("Splitting breaker PASS (C_{3,5}:3/4, C_{6,7}:5/6, C_{12,13}:11/12, C_{28,29}:27/28; "
            "r_*=ord_{r+1}(p) exact); Meromorphic 50% p-FREE C_{4,3} & C_{6,5} PASS (phi_{4,3} integral deg<=151 at p=5,13,17,29,37)")


# ============================================================================
# CHECK 3.1: Flagship Picard C_{3,4}, C_{3,5} & Fermat Quotient C_{4,5} Atlases
# ============================================================================

def check_3_1():
    # Part A: Complete 3x3 Cartier / Hasse-Witt matrix on Picard C_{3,4}: W^3 = 1 + Y^4 (genus 3)
    # Basis: w1 = dY/W (a=1,b=0), w2 = dY/W^2 (a=2,b=0), w3 = Y dY/W^2 (a=2,b=1).
    # For p nmid 12, C(w_j) = sum_{i=1}^3 M_{i,j} w_i where:
    # Writing w_j = Y^{b_j} W^{3-a_j} dY / W^3 ... more directly on power series in Y:
    # W^{-a} = (1 + Y^4)^{-a/3} == (1 + Y^4)^{(u_1 p - a)/3} (mod p), wait:
    # Since (1 + Y^4)^{-a/3} = sum_{k>=0} C(-a/3, k) Y^{4k},
    # C(Y^b (1+Y^4)^{-a/3} dY) = sum_{m>=1} C(-a/3, (pm - 1 - b)/4) Y^{m-1} dY (mod p).
    # Wait: let's express C(w_j) directly in the basis {w1, w2, w3} mod p!
    # In F_p[[Y]], W^p = (1 + Y^4)^{p/3}:
    # Write a_j in {1, 2}. Choose a'_j in {1, 2} with p * a'_j == a_j (mod 3), i.e., a'_j = (a_j * p^{-1}) mod 3 = u_1(a_j)!
    # Then (1 + Y^4)^{-a_j/3} = (1 + Y^4)^{-p a'_j / 3} * (1 + Y^4)^{(p a'_j - a_j)/3}!
    # The first factor is a p-th power (pulls out of Cartier as W^{-a'_j}!), so:
    # C(Y^{b_j} dY / W^{a_j}) = (1 / W^{a'_j}) * C(Y^{b_j} (1 + Y^4)^{(p a'_j - a_j)/3} dY)
    # = sum_{i} [Y^{p*(b_i + 1) - (b_j + 1)}] (1 + Y^4)^{(p a'_j - a_j)/3} * (Y^{b_i} dY / W^{a'_j})!
    # CHECK THAT! Exponent N = (p a'_j - a_j)/3 is a NON-NEGATIVE INTEGER < p!
    # And the coefficient of Y^{p*(b_i+1) - (b_j+1)} in (1+Y^4)^N is C(N, (p(b_i+1) - (b_j+1))/4) mod p!
    # Let's verify this exact 3x3 Cartier matrix M_p on C_{3,4} for ALL primes 5 <= p <= 53!
    basis_34 = [(1, 0), (2, 0), (2, 1)]  # (a, b)
    c34_primes = [p for p in primes_up_to(53) if p >= 5]
    c34_atlas = {}
    for p in c34_primes:
        M = [[0] * 3 for _ in range(3)]
        for j, (aj, bj) in enumerate(basis_34):
            a_prime = (aj * pow(p, -1, 3)) % 3
            N = (p * a_prime - aj) // 3
            for i, (ai, bi) in enumerate(basis_34):
                if ai != a_prime:
                    continue
                diff = p * (bi + 1) - (bj + 1)
                if diff >= 0 and diff % 4 == 0:
                    k = diff // 4
                    if 0 <= k <= N:
                        # C(N, k) mod p
                        val = (math.comb(N, k)) % p
                        M[i][j] = val
        # Check C(w1) == 0 iff r_*(3, 4, p) >= 2!
        cw1_zero = all(M[i][0] == 0 for i in range(3))
        rs = orbit_r_exact(3, 4, p)
        assert cw1_zero == (rs >= 2), f"C_{{3,4}} Cartier mismatch at p={p}"
        # Check rank of M (Hasse-Witt / a-number = 3 - rank(M)) and p-rank = rank(M^3) (since 3x3)!
        # Wait: M is semilinear over F_p (linear over F_p!), so p-rank = rank(M^3 mod p)!
        def mat_mul_mod(A, B, mod):
            return [[sum(A[i][k] * B[k][j] for k in range(3)) % mod for j in range(3)] for i in range(3)]
        M3 = mat_mul_mod(mat_mul_mod(M, M, p), M, p)
        nz_entries = [(i + 1, j + 1) for i in range(3) for j in range(3) if M[i][j] != 0]
        # Rank of M (since each row/col has at most 1 nonzero entry here? Check!)
        p_rank = sum(1 for i in range(3) if any(M3[i][j] != 0 for j in range(3)))
        a_num = 3 - sum(1 for i in range(3) if any(M[i][j] != 0 for j in range(3)))
        c34_atlas[p % 12] = (rs, nz_entries, p_rank, a_num)

    # Verify exact mod-12 invariants of Picard C_{3,4} (ALL 4 p-ranks {0,1,2,3} and ALL 4 a-numbers {0,1,2,3}!):
    assert c34_atlas[1] == (1, [(1, 1), (2, 2), (3, 3)], 3, 0), f"p=1(12): {c34_atlas[1]}"
    assert c34_atlas[5] == (1, [(1, 2), (2, 1)], 2, 1), f"p=5(12): {c34_atlas[5]}"
    assert c34_atlas[7] == (2, [(3, 3)], 1, 2), f"p=7(12): {c34_atlas[7]}"
    assert c34_atlas[11] == (2, [], 0, 3), f"p=11(12): {c34_atlas[11]}"

    # Part B: Direct exact sparse series certification of C_{3,4} at p = 7 (m_min = 49) & p = 11 (m_min = 121)
    pole_34_7, _ = sparse_phi_ode_mod(3, 4, 20, 7, prec=6, eps=1)
    assert pole_34_7 == (12, 49, -1), f"C_{{3,4}}@7 pole mismatch: {pole_34_7}"
    pole_34_11, _ = sparse_phi_ode_mod(3, 4, 35, 11, prec=6, eps=1)
    assert pole_34_11 == (30, 121, -1), f"C_{{3,4}}@11 pole mismatch: {pole_34_11}"

    # Part C: Flagship Picard C_{3,5}: W^3 = 1 + Y^5 (quartic 7^4 = 2,401!)
    # Check ALL primes <= 53, p nmid 15, AND exact sparse series phi_{3,5}(t) at p = 7 through deg 2,406 (k = 481)!
    for p in primes_up_to(53):
        if p in (3, 5):
            continue
        rs = orbit_r_exact(3, 5, p)
        s_bf = exact_bf_s_star(3, 5, p, max_k=3000, max_j=10)
        assert s_bf == rs - 1
    pole_35_7, _ = sparse_phi_ode_mod(3, 5, 485, 7, prec=7, eps=1)
    # Witness: 5*480 + 1 = 2401 = 7^4!
    assert pole_35_7 == (480, 2401, -1), f"C_{{3,5}}@7 quartic pole mismatch: {pole_35_7}"

    # Part D: Flagship Fermat quotient C_{4,5}: W^4 = 1 + Y^5 (quartic 13^4 = 28,561 and 17^4 = 83,521!)
    for p in primes_up_to(53):
        if p in (2, 5):
            continue
        rs = orbit_r_exact(4, 5, p)
        s_bf = exact_bf_s_star(4, 5, p, max_k=3000, max_j=10)
        assert s_bf == rs - 1
    # Direct sparse series of C_{4,5} at p = 19 (19 == 19 mod 20 -> r_* = 2, m_min = 361, k_* = 72)
    pole_45_19, _ = sparse_phi_ode_mod(4, 5, 80, 19, prec=6, eps=1)
    assert pole_45_19 == (72, 361, -1), f"C_{{4,5}}@19 pole mismatch: {pole_45_19}"

    return ("C_{3,4} 3x3 Cartier atlas PASS (1:ord p-rk=3, 5:p-rk=2 a=1, 7:p-rk=1 a=2 p^2, 11:sspec p-rk=0 p^2); "
            "direct series C_{3,4}@7->49, @11->121, C_{3,5}@7->7^4=2401 (QUARTIC!), C_{4,5}@19->361 PASS")


# ============================================================================
# CHECK 3.2: Unbounded Superelliptic Towers & Sextic Boosted-Annulus mod p^50
# ============================================================================

def certify_boosted_annulus_mod_p50(r: int, d: int, p: int, prec: int = 50, eps: int = 1):
    """Triple-independent exact certification of H(p) mod p^prec where phi_{r,d,eps}(t) = t * H(t^d)
    at t = p^{1/d} (w = t^d = p in Q_p), strictly inside the boosted annulus p^{-1/(p-1)} < p^{-1/d} < R_p!
    Method 1: Hensel lifting on F(H) := sum_{k>=0} C(-1/r, k) eps^k p^k H^{dk+1} / (dk+1) - 1 = 0 mod p^prec.
    Method 2: Direct shifted series H(p) = sum_{k>=0} P[k] p^k mod p^prec via sparse Miller ODE.
    Method 3: Exact ODE check (H(p) + d*p*H'(p))^r == 1 + eps * p * H(p)^d mod p^prec!"""
    M = p ** prec
    # Need enough terms so that v_p(P[k] * p^k) >= prec (since R_p > p^{-1/d}, v_p(P[k] p^k) >= k - k*(...) -> +inf).
    # For C_{4,7}@5 (r_*=6) and C_{3,11}@7 (r_*=6), phi_{r,d} is p-integral through k > 2000 >> prec=50,
    # so for k <= prec + 5, EVERY P[k] is p-integral and p^k vanishes mod p^prec for k >= prec!
    K = prec + 2
    pole, P = sparse_phi_ode_mod(r, d, K, p, prec=prec + 6, eps=eps)
    assert pole is None, f"Unexpected early pole before k={K}: {pole}"

    # Method 2: Direct series evaluation H(p) and H'(p) mod M
    H_series = 0
    Hp_series = 0
    pk = 1
    for k in range(prec):
        H_series = (H_series + P[k] * pk) % M
        if k >= 1:
            Hp_series = (Hp_series + k * P[k] * (pk // p)) % M
        pk *= p

    # Method 3: Exact ODE check (H(p) + d*p*H'(p))^r == 1 + eps * p * H(p)^d mod M
    lhs_ode = pow((H_series + d * p * Hp_series) % M, r, M)
    rhs_ode = (1 + eps * p * pow(H_series, d, M)) % M
    assert lhs_ode == rhs_ode, f"ODE check failed for C_{{{r},{d}}}@{p} mod {p}^{prec}"

    # Method 1: Independent Hensel lifting on g(t H)/t = 1, i.e. sum_{k=0}^{prec+2} G[k] p^k H^{dk+1} == 1 mod M
    # Precompute G[k] * p^k mod M (since v_p(G[k] p^k) = k + v_p(C(-1/r, k)) - v_p(dk+1) >= 0 for all k <= K!)
    Gp = []
    ck = Fraction(1)
    for k in range(K + 1):
        if k > 0:
            ck = ck * Fraction(-(1 + r * (k - 1)), r * k) * eps
        term = ck * Fraction(p ** k, d * k + 1)
        assert vp_frac(term, p) >= 0, f"Non-integral g-term at k={k}"
        Gp.append((term.numerator * pow(term.denominator, -1, M)) % M)

    def eval_F_and_Fp(h_val, mod):
        # F(h) = sum Gp[k] * h^{dk+1} - 1; F'(h) = sum Gp[k] * (dk+1) * h^{dk}
        hd = pow(h_val, d, mod)
        hp = 1
        fval = -1
        fpval = 0
        for k in range(K + 1):
            gpk = Gp[k] % mod
            if gpk != 0:
                fval = (fval + gpk * hp * h_val) % mod
                fpval = (fpval + gpk * (d * k + 1) * hp) % mod
            hp = (hp * hd) % mod
        return fval % mod, fpval % mod

    h = 1
    cur_e = 1
    while cur_e < prec:
        nxt_e = min(prec, cur_e * 2)
        mod = p ** nxt_e
        fv, fpv = eval_F_and_Fp(h, mod)
        h = (h - fv * pow(fpv, -1, mod)) % mod
        cur_e = nxt_e

    assert h == H_series, f"Hensel vs Series mismatch for C_{{{r},{d}}}@{p} mod {p}^{prec}"
    return h


def check_3_2():
    # Part A: Explicit superelliptic tower d = p^{R-1} + 1 for r in {3, 4, 5}, p > r, R in {2..6}
    tower_cnt = 0
    for r, plist in [(3, [5, 7, 11]), (4, [5, 7, 11]), (5, [7, 11, 13])]:
        for p in plist:
            for R in range(2, 7):
                d = p ** (R - 1) + 1
                # Direct orbit check (fast since p^{R-1} == -1 mod d -> ord_d(p) = 2R - 2!)
                invp = pow(p, -1, d)
                invpr = pow(p, -1, r)
                q = invp
                u = invpr
                rs = None
                for j in range(1, 2 * R + 2):
                    if r * q <= d * u:
                        rs = j
                        break
                    q = (q * invp) % d
                    u = (u * invpr) % r
                assert rs == R, f"Tower failed {(r, p, R)}: got {rs}"
                tower_cnt += 1

    # Part B: Simultaneous multi-prime tower d_S(R) = 1 + prod p_i^{R-1} (min(S) > r)
    for (r, S, R) in [(3, [5, 7, 11], 4), (4, [5, 7, 11], 4), (5, [7, 11, 13], 3)]:
        N = 1
        for p in S:
            N *= p ** (R - 1)
        d = N + 1
        for p in S:
            invp = pow(p, -1, d)
            invpr = pow(p, -1, r)
            q = invp
            u = invpr
            for j in range(1, R):
                assert r * q > d * u, f"Simultaneous tower failed {(r, S, R, p, j)}"
                q = (q * invp) % d
                u = (u * invpr) % r

    # Part C: Primitive-root splitting compression towers (r < d < 2r prime, p == 1 mod r primitive root mod d -> r_* = d-1!)
    prim_towers = [
        (3, 5, 7, 4),    # 7^4 = 2,401
        (4, 7, 5, 6),    # 5^6 = 15,625
        (6, 7, 19, 6),   # 19^6 = 47,045,881
        (6, 11, 7, 10),  # 7^10 = 282,475,249!
    ]
    for (r, d, p, exp_r) in prim_towers:
        assert orbit_r_exact(r, d, p) == exp_r

    # Part D: TWO sextic boosted-annulus certifications mod p^50!
    # 1) Fermat quotient C_{4,7}: W^4 = 1 + Y^7 at p = 5, t = 5^{1/7} (|t|_5 = 5^{-1/7} > 5^{-1/4} = R_5(exp_5))
    h_47_5 = certify_boosted_annulus_mod_p50(4, 7, 5, prec=50, eps=1)
    # 2) Picard curve C_{3,11}: W^3 = 1 + Y^{11} at p = 7, t = 7^{1/11} (|t|_7 = 7^{-1/11} > 7^{-1/6} = R_7(exp_7))
    h_311_7 = certify_boosted_annulus_mod_p50(3, 11, 7, prec=50, eps=1)

    return (f"{tower_cnt} explicit tower pairs PASS; 3 simultaneous multi-prime towers PASS; "
            f"primitive-root compression PASS (C_{{6,11}}@7->7^10); "
            f"C_{{4,7}}@5 H(5)={h_47_5 % 5**6} (mod 5^6) & C_{{3,11}}@7 H(7)={h_311_7 % 7**5} (mod 7^5) "
            f"Hensel==Series==ODE mod p^50 PASS")


# ============================================================================
# CHECK 4.1: Exact Square-Half Identity, Super-1/4 Delta_3(r), & Dual Class-Number Law
# ============================================================================

def check_4_1():
    # Part A: Exact Square-Half Identity delta_{>=3}(r, d) = (1/2) P[(x^2 mod d)/d > (x^2 mod r)/r]
    # across ALL 2 <= r <= 12, 3 <= d <= 40, d != r (with r < d so no p-free infinite orbits, or exact comparison)
    sq_checks = 0
    for r in range(2, 13):
        for d in range(r + 1, 41):
            L = math.lcm(r, d)
            units = [x for x in range(1, L) if math.gcd(x, L) == 1]
            # Direct count of r_* >= 3: BOTH (x%d)/d > (x%r)/r AND (x^2%d)/d > (x^2%r)/r
            cnt_ge3 = sum(1 for x in units if r * (x % d) > d * (x % r) and r * ((x * x) % d) > d * ((x * x) % r))
            cnt_sq = sum(1 for x in units if r * ((x * x) % d) > d * ((x * x) % r))
            assert 2 * cnt_ge3 == cnt_sq, f"Square-half failed at {(r, d)}"
            sq_checks += 1

    # Part B: Carmichael-2 staircase Delta_3(r) = (1/2)(1 - 1/r) for r in {2, 3, 4, 6, 8, 12, 24}
    for r in [2, 3, 4, 6, 8, 12, 24]:
        units = [u for u in range(1, r) if math.gcd(u, r) == 1]
        assert all((u * u) % r == 1 for u in units)
        mean_sq = Fraction(sum((u * u) % r for u in units), r * len(units))
        D3 = Fraction(1, 2) * (1 - mean_sq)
        assert D3 == Fraction(1, 2) * (1 - Fraction(1, r))

    # Part C: Exact Delta_3(r) = 1/4 for ALL primes r == 1 mod 4 (< 200)
    # AND exact finite delta_{>=3}(r, d) = 1/4 for ALL prime pairs r == d == 1 mod 4 (r < d < 80)!
    p1_cnt = 0
    for r in primes_up_to(200):
        if r % 4 == 1:
            mean_sq = Fraction(sum((u * u) % r for u in range(1, r)), r * (r - 1))
            assert Fraction(1, 2) * (1 - mean_sq) == Fraction(1, 4)
            p1_cnt += 1

    pair1_cnt = 0
    primes_1mod4 = [p for p in primes_up_to(80) if p % 4 == 1]
    for i, r in enumerate(primes_1mod4):
        for d in primes_1mod4[i + 1:]:
            L = r * d
            # Use square-half independence: (1/2) * (1/(r-1)) * (1/(d-1)) sum_{u, q} 1[(q^2%d)/d > (u^2%r)/r]
            qr_r = [(u * u) % r for u in range(1, r)]
            qr_d = [(q * q) % d for q in range(1, d)]
            # Count pairs with r*y > d*z
            cnt = sum(1 for z in qr_r for y in qr_d if r * y > d * z)
            d3 = Fraction(cnt, 2 * (r - 1) * (d - 1))
            assert d3 == Fraction(1, 4), f"Prime 1mod4 pair failed {(r, d)}: {d3}"
            pair1_cnt += 1

    # Part D: Dual Class-Number Law Delta_3(r) = 1/4 + h(-r)/(2(r-1)) for ALL primes r == 3 mod 4 (5 < r < 200)
    p3_cnt = 0
    for r in primes_up_to(200):
        if r > 3 and r % 4 == 3:
            mean_sq = Fraction(sum((u * u) % r for u in range(1, r)), r * (r - 1))
            D3 = Fraction(1, 2) * (1 - mean_sq)
            hr = class_number_neg_D(-r)
            assert D3 == Fraction(1, 4) + Fraction(hr, 2 * (r - 1)), f"Dual h(-r) law failed at r={r}"
            p3_cnt += 1

    return (f"{sq_checks} Square-Half checks PASS; Carmichael-2 staircase 1/4..23/48 PASS; "
            f"{p1_cnt} primes r==1(4) Delta_3=1/4 & {pair1_cnt} finite (r,d) pairs ==1/4 PASS; "
            f"{p3_cnt} primes r==3(4) Dual Class-Number Law Delta_3(r)=1/4+h(-r)/(2(r-1)) PASS")


# ============================================================================
# CHECK 4.2: Exact Berndt-Dirichlet Class-Number Laws for delta_{>=3}(r, d) (r = 3, 4, 6)
# ============================================================================

def check_4_2():
    primes = [d for d in primes_up_to(200) if d >= 5]
    assert len(primes) == 44
    matches = 0
    zero_corr_4 = 0
    zero_corr_6 = 0
    for d in primes:
        l2 = legendre(2, d)
        l3 = legendre(3, d)
        # Direct exact delta_{>=3}(r, d) via square-half formula for r in {3, 4, 6} (where u^2 == 1 mod r!)
        # For prime d >= 5 (gcd(r, d) = 1):
        # delta_{>=3}(r, d) = (1 / (2*(d-1))) * #{q in 1..d-1 : (q^2 mod d) > d/r}
        qrs = [(q * q) % d for q in range(1, d)]

        for r in (3, 4, 6):
            d3_exact = Fraction(sum(1 for y in qrs if r * y > d), 2 * (d - 1))
            # Predicted Berndt-Dirichlet class-number formula:
            # delta_{>=3}(r, d) = (d - 1 - floor(d/r)) / (2*(d-1)) - S(r, d) / (2*(d-1))
            if r == 3:
                if d % 4 == 1:
                    S_pred = Fraction(class_number_neg_D(-3 * d), 2)
                else:
                    S_pred = Fraction((3 - l3) * class_number_neg_D(-d), 2)
            elif r == 4:
                if d % 4 == 1:
                    S_pred = Fraction(class_number_neg_D(-4 * d), 2)
                else:
                    S_pred = Fraction((1 + l2) * class_number_neg_D(-d), 2)
                    if d % 8 == 3:
                        assert S_pred == 0
                        zero_corr_4 += 1
            elif r == 6:
                if d % 4 == 1:
                    S_pred = Fraction((1 + l2) * class_number_neg_D(-3 * d), 2)
                    if d % 8 == 5:
                        assert S_pred == 0
                        zero_corr_6 += 1
                else:
                    S_pred = Fraction((1 + l2 + l3 - l2 * l3) * class_number_neg_D(-d), 2)

            d3_pred = Fraction(d - 1 - (d // r), 2 * (d - 1)) - S_pred / (2 * (d - 1))
            assert d3_exact == d3_pred, f"Berndt-Dirichlet mismatch r={r}, d={d}: {d3_exact} vs {d3_pred}"
            matches += 1

    return (f"{matches}/132 exact Berndt-Dirichlet class-number matches PASS across all 44 primes 5<=d<200 "
            f"(r=3,4,6; incl. {zero_corr_4} exact zero-correction d==3(8) at r=4 & {zero_corr_6} d==5(8) at r=6)")


# ============================================================================
# Runner
# ============================================================================

def main():
    t0 = time.perf_counter()
    checks = [
        ("1.1", "Generalized Kummer Valuation, 1,082-Triple Orbit Law, & Wild p|d", check_1_1),
        ("1.2", "Ambient 3D D_{r,d} Isometry & Direct b_m(Y) Unit-Pole Law", check_1_2),
        ("2.1", "Universal Meta-Wall I 1/2 Conservation & Exact Trichotomy", check_2_1),
        ("2.2", "Cyclotomic Splitting Breaker (p==1 mod r) & Meromorphic 50% p-FREE", check_2_2),
        ("3.1", "Flagship Picard C_{3,4}, C_{3,5} & Fermat Quotient C_{4,5} Atlases", check_3_1),
        ("3.2", "Unbounded Superelliptic Towers & Sextic Boosted Annuli mod p^50", check_3_2),
        ("4.1", "Square-Half Identity, Super-1/4 Delta_3(r), & Dual Class-Number Law", check_4_1),
        ("4.2", "Exact Berndt-Dirichlet Class-Number Laws for r=3,4,6 (44 Primes)", check_4_2),
    ]
    passed = 0
    failed = 0
    print("=" * 84)
    print("SUPERELLIPTIC W^r = 1 + eps Y^d CARTIER-DELAY DENSITY VERIFICATION SUITE")
    print("=" * 84)
    for cid, title, fn in checks:
        tc = time.perf_counter()
        try:
            summary = fn()
            dt = time.perf_counter() - tc
            print(f"[PASS] Check {cid} ({dt:.2f}s) | {title}")
            print(f"       -> {summary}")
            passed += 1
        except Exception as e:
            dt = time.perf_counter() - tc
            print(f"[FAIL] Check {cid} ({dt:.2f}s) | {title}")
            print(f"       -> {type(e).__name__}: {e}")
            failed += 1
    total_dt = time.perf_counter() - t0
    print("=" * 84)
    print(f"RESULT: {passed} / {len(checks)} PASSED, {failed} FAILED in {total_dt:.2f}s")
    print("=" * 84)
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
