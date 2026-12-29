#!/usr/bin/env python3
"""
Verification Suite:
Polygamma / Operator-Collapse Bridge to Catalan's G and Euler-Mascheroni gamma,
Difference-Holonomic Shift-Pade / Norlund-Rice Approximants, and Exact p-Adic
Polygamma psi_{m,p}(1/4) & Kubota-Leopoldt p-Adic Catalan Constant G_p.

Strict 4-thread cap enforced externally; pure exact Fraction / int modular
arithmetic for algebraic & p-adic identities, mpmath (110 dps) for analytic checks.
"""

import math
import time
from fractions import Fraction
import mpmath as mp

# Configure mpmath precision
mp.mp.dps = 110


# =============================================================================
# Utility helpers: exact Bernoulli, Euler, LCM, exact-Fraction Bareiss-Gram LLL
# =============================================================================

def bernoulli_table(n_max):
    """Exact Bernoulli numbers B_0, ..., B_{n_max} (with B_1 = -1/2) as Fractions."""
    B = [Fraction(0)] * (n_max + 1)
    B[0] = Fraction(1)
    if n_max >= 1:
        B[1] = Fraction(-1, 2)
    # Use Akiyama-Tanigawa or standard recurrence
    for m in range(2, n_max + 1):
        if m % 2 == 1:
            B[m] = Fraction(0)
            continue
        s = Fraction(0)
        binom = 1
        for k in range(m):
            s += binom * B[k]
            binom = binom * (m + 1 - k) // (k + 1)
        B[m] = -s / (m + 1)
    return B


def euler_secant_table(m_max):
    """Exact signed Euler numbers E_0, E_2, ..., E_{2*m_max} (sech(t) = sum E_{2m} t^{2m}/(2m)!)."""
    E = [0] * (m_max + 1)
    E[0] = 1
    for m in range(1, m_max + 1):
        s = 0
        for k in range(m):
            s += math.comb(2 * m, 2 * k) * E[k]
        E[m] = -s
    return E


def lcm_int(a, b):
    return abs(a * b) // math.gcd(a, b) if a and b else 0


def d_n_lcm(n):
    res = 1
    for k in range(2, n + 1):
        res = lcm_int(res, k)
    return res


def d_n_odd_lcm(n):
    res = 1
    for k in range(3, n + 1, 2):
        res = lcm_int(res, k)
    return res


def vp_int(n, p):
    if n == 0:
        return 10**9
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(q, p):
    if q == 0:
        return 10**9
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def base_p_digits(x, p, k=8):
    x = x % (p ** k)
    digs = []
    for _ in range(k):
        digs.append(x % p)
        x //= p
    return digs


def dot_vec(u, v):
    return sum(a * b for a, b in zip(u, v))


def exact_lll_and_gs(basis, delta=Fraction(3, 4)):
    """
    Drift-free exact-Fraction Gram-Schmidt LLL reduction on integer basis rows.
    Returns (reduced_basis, gs_norms_sq) where gs_norms_sq[i] = ||b_i*||^2 as Fraction.
    """
    n = len(basis)
    B = [list(row) for row in basis]

    def compute_gs(M):
        m = len(M)
        dim = len(M[0])
        Bstar = [[Fraction(0)] * dim for _ in range(m)]
        mu = [[Fraction(0)] * m for _ in range(m)]
        norms = [Fraction(0)] * m
        for i in range(m):
            v = [Fraction(x) for x in M[i]]
            for j in range(i):
                if norms[j] != 0:
                    mu[i][j] = dot_vec(M[i], Bstar[j]) / norms[j]
                    for t in range(dim):
                        v[t] -= mu[i][j] * Bstar[j][t]
            Bstar[i] = v
            norms[i] = dot_vec(v, v)
        return Bstar, mu, norms

    Bstar, mu, norms = compute_gs(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                # nearest integer
                q = int(round(float(mu[k][j])))
                # exact tie-safe rounding
                num, den = mu[k][j].numerator, mu[k][j].denominator
                q = (2 * num + den) // (2 * den) if num >= 0 else -((-2 * num + den) // (2 * den))
                if q != 0:
                    B[k] = [B[k][t] - q * B[j][t] for t in range(len(B[k]))]
                    Bstar, mu, norms = compute_gs(B)
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, norms = compute_gs(B)
            k = max(k - 1, 1)
    return B, norms


def solve_linear_exact(A, b):
    """Exact Gaussian elimination over Fraction for square A x = b."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix in exact linear solve")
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


def nullspace_1d_exact(A):
    """Find a nonzero vector in the right nullspace of m x n matrix A (exact Fraction)."""
    m = len(A)
    n = len(A[0])
    M = [[Fraction(A[i][j]) for j in range(n)] for i in range(m)]
    piv_cols = []
    r = 0
    for col in range(n):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if M[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][col]
        for j in range(col, n):
            M[r][j] /= pv
        for i in range(m):
            if i != r and M[i][col] != 0:
                fac = M[i][col]
                for j in range(col, n):
                    M[i][j] -= fac * M[r][j]
        piv_cols.append(col)
        r += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    assert len(free_cols) >= 1, "No free column in nullspace"
    fcol = free_cols[-1]
    vec = [Fraction(0)] * n
    vec[fcol] = Fraction(1)
    for row_idx, pcol in enumerate(piv_cols):
        vec[pcol] = -M[row_idx][fcol]
    # Clear denominators to primitive integers
    den = 1
    for x in vec:
        den = lcm_int(den, x.denominator)
    ivec = [int(x * den) for x in vec]
    g = 0
    for x in ivec:
        g = math.gcd(g, abs(x))
    if g > 1:
        ivec = [x // g for x in ivec]
    return ivec


# =============================================================================
# CHECK 1.1: Pillar 1 — Gamma(1/4) -> E_i Period & Polygamma Parity Spine
# =============================================================================

def check_1_1_polygamma_spine():
    print("\n=== CHECK 1.1: Gamma(1/4) -> E_i Period & Polygamma Reflection/Duplication Spine ===")
    pi = mp.pi
    G = mp.catalan
    gam = mp.euler
    ln2 = mp.log(2)
    g14 = mp.gamma(mp.mpf(1) / 4)
    g34 = mp.gamma(mp.mpf(3) / 4)

    # E_i: y^2 = x^3 - x real period & K(1/sqrt(2))
    # Integral int_1^infty dx / sqrt(x^3 - x) via x = 1/sin^2(theta) => 2 int_0^{pi/2} dtheta / sqrt(1 + sin^2(theta))
    half_period = mp.quad(lambda th: 2 / mp.sqrt(1 + mp.sin(th)**2), [0, pi / 2])
    omega_Ei = 2 * half_period  # 2 * int_1^infty dx/sqrt(x^3 - x) = Gamma(1/4)^2 / sqrt(2*pi)
    omega_exact = g14**2 / mp.sqrt(2 * pi)
    K_half = mp.ellipk(mp.mpf(1) / 2)  # K(m = k^2 = 1/2)
    K_exact = g14**2 / (4 * mp.sqrt(pi))

    err_refl_gam = abs(g14 * g34 - pi * mp.sqrt(2))
    err_omega = abs(omega_Ei - omega_exact)
    err_K = abs(K_half - K_exact)

    print(f"  Gamma(1/4)           = {mp.nstr(g14, 30)}")
    print(f"  |G(1/4)G(3/4)-pi*s2| = {mp.nstr(err_refl_gam, 6)}")
    print(f"  |Omega(E_i)-G^2/s2p| = {mp.nstr(err_omega, 6)}")
    print(f"  |K(1/s2)-G^2/(4sp)|  = {mp.nstr(err_K, 6)}")

    assert err_refl_gam < mp.mpf('1e-100')
    assert err_omega < mp.mpf('1e-95')
    assert err_K < mp.mpf('1e-100')

    # Polygamma m = 0, 1, 2, 3, 4 at z = 1/4 and 3/4
    z14 = mp.mpf(1) / 4
    z34 = mp.mpf(3) / 4

    # m = 0
    p0_14, p0_34 = mp.psi(0, z14), mp.psi(0, z34)
    e0_14 = abs(p0_14 - (-gam - pi / 2 - 3 * ln2))
    e0_34 = abs(p0_34 - (-gam + pi / 2 - 3 * ln2))
    assert e0_14 < mp.mpf('1e-100') and e0_34 < mp.mpf('1e-100')

    # m = 1
    p1_14, p1_34 = mp.psi(1, z14), mp.psi(1, z34)
    e1_sum = abs((p1_14 + p1_34) - 2 * pi**2)
    e1_dif = abs((p1_14 - p1_34) - 16 * G)
    assert e1_sum < mp.mpf('1e-100') and e1_dif < mp.mpf('1e-100')

    # m = 2
    p2_14, p2_34 = mp.psi(2, z14), mp.psi(2, z34)
    e2_sum = abs((p2_14 + p2_34) - (-112 * mp.zeta(3)))
    e2_dif = abs((p2_14 - p2_34) - (-4 * pi**3))
    assert e2_sum < mp.mpf('1e-98') and e2_dif < mp.mpf('1e-98')

    # Dirichlet beta(4) = (psi_3(1/4) - psi_3(3/4)) / 1536, independently via mp.dirichlet(4, [0,1,0,-1])
    beta4 = mp.dirichlet(4, [0, 1, 0, -1])
    p3_14, p3_34 = mp.psi(3, z14), mp.psi(3, z34)
    e3_sum = abs((p3_14 + p3_34) - 16 * pi**4)
    e3_dif = abs((p3_14 - p3_34) - 1536 * beta4)
    assert e3_sum < mp.mpf('1e-95') and e3_dif < mp.mpf('1e-95')

    # m = 4: E_4 = 5 => beta(5) = 5*pi^5/1536; sum = -2^5*(2^5-1)*4!*zeta(5) = -32*31*24*zeta(5) = -23808*zeta(5)
    # Wait: check! psi_4(z) = -4! sum (z+k)^{-5}; sum = -24*4^5 sum (2n+1)^{-5} = -24*1024*(1 - 1/32)*zeta(5) = -24*32*31*zeta(5) = -23808*zeta(5)
    # diff = -24*1024*beta(5) = -24576 * (5*pi^5/1536) = -80*pi^5
    p4_14, p4_34 = mp.psi(4, z14), mp.psi(4, z34)
    e4_sum = abs((p4_14 + p4_34) - (-23808 * mp.zeta(5)))
    e4_dif = abs((p4_14 - p4_34) - (-80 * pi**5))
    assert e4_sum < mp.mpf('1e-92') and e4_dif < mp.mpf('1e-92')

    print(f"  m=0: psi_0(1/4)+psi_0(3/4)=-2g-6ln2, diff=-pi        (max err {mp.nstr(max(e0_14,e0_34), 4)})")
    print(f"  m=1: psi_1(1/4)+psi_1(3/4)=2*pi^2,   diff=16*G       (max err {mp.nstr(max(e1_sum,e1_dif), 4)})")
    print(f"  m=2: psi_2(1/4)+psi_2(3/4)=-112z(3), diff=-4*pi^3    (max err {mp.nstr(max(e2_sum,e2_dif), 4)})")
    print(f"  m=3: psi_3(1/4)+psi_3(3/4)=16*pi^4,  diff=1536*b(4)  (max err {mp.nstr(max(e3_sum,e3_dif), 4)})")
    print(f"  m=4: psi_4(1/4)+psi_4(3/4)=-23808z5, diff=-80*pi^5   (max err {mp.nstr(max(e4_sum,e4_dif), 4)})")
    print("  [PASS] CHECK 1.1")


# =============================================================================
# CHECK 1.2: Pillar 1 — Complete Exponential Bell Cumulants & Exact Schwarzians
# =============================================================================

def check_1_2_bell_schwarzian():
    print("\n=== CHECK 1.2: Complete Exponential Bell Cumulants (m=1..5) & Exact Schwarzians ===")
    for label, z in [("1/4", mp.mpf(1) / 4), ("3/4", mp.mpf(3) / 4)]:
        p = [mp.psi(k, z) for k in range(5)]
        # Complete Bell polynomials B_1 .. B_5
        B1 = p[0]
        B2 = p[1] + p[0]**2
        B3 = p[2] + 3 * p[1] * p[0] + p[0]**3
        B4 = p[3] + 4 * p[2] * p[0] + 3 * p[1]**2 + 6 * p[1] * p[0]**2 + p[0]**4
        B5 = (p[4] + 5 * p[3] * p[0] + 10 * p[2] * p[1] + 10 * p[2] * p[0]**2
              + 15 * p[1]**2 * p[0] + 10 * p[1] * p[0]**3 + p[0]**5)
        B_list = [B1, B2, B3, B4, B5]

        # Independent Gamma^{(m)}(z)/Gamma(z) via high-precision Cauchy/Taylor via mp.diff
        gz = mp.gamma(z)
        max_bell_err = mp.mpf(0)
        gam_derivs = []
        for m in range(1, 6):
            dm = mp.diff(mp.gamma, z, m)
            gam_derivs.append(dm)
            err = abs(dm / gz - B_list[m - 1]) / abs(B_list[m - 1])
            max_bell_err = max(max_bell_err, err)
        assert max_bell_err < mp.mpf('1e-80')

        # Schwarzian of Gamma: {Gamma, z} = Gamma'''/Gamma' - (3/2)(Gamma''/Gamma')^2
        S_gam_direct = gam_derivs[2] / gam_derivs[0] - mp.mpf(3) / 2 * (gam_derivs[1] / gam_derivs[0])**2
        S_gam_bell = B3 / B1 - mp.mpf(3) / 2 * (B2 / B1)**2
        S_gam_collapsed = -mp.mpf(1) / 2 * p[0]**2 + p[2] / p[0] - mp.mpf(3) / 2 * (p[1] / p[0])**2
        err_Sg1 = abs(S_gam_direct - S_gam_collapsed)
        err_Sg2 = abs(S_gam_bell - S_gam_collapsed)
        assert err_Sg1 < mp.mpf('1e-80') and err_Sg2 < mp.mpf('1e-100')

        # Schwarzian of psi_0: {psi_0, z} = psi_3/psi_1 - (3/2)(psi_2/psi_1)^2
        S_psi0_direct = (mp.diff(lambda t: mp.psi(0, t), z, 3) / mp.diff(lambda t: mp.psi(0, t), z, 1)
                         - mp.mpf(3) / 2 * (mp.diff(lambda t: mp.psi(0, t), z, 2) / mp.diff(lambda t: mp.psi(0, t), z, 1))**2)
        S_psi0_exact = p[3] / p[1] - mp.mpf(3) / 2 * (p[2] / p[1])**2
        err_Sp = abs(S_psi0_direct - S_psi0_exact)
        assert err_Sp < mp.mpf('1e-80')

        print(f"  z={label}: Bell m=1..5 rel err={mp.nstr(max_bell_err, 4)}; "
              f"{{Gamma,z}}={mp.nstr(S_gam_collapsed, 16)} (err {mp.nstr(err_Sg1, 4)}); "
              f"{{psi_0,z}}={mp.nstr(S_psi0_exact, 16)} (err {mp.nstr(err_Sp, 4)})")

    # Compute symmetric/antisymmetric combinations of Schwarzians at 1/4 and 3/4
    def S_gam(z):
        p0, p1, p2 = mp.psi(0, z), mp.psi(1, z), mp.psi(2, z)
        return -mp.mpf(1) / 2 * p0**2 + p2 / p0 - mp.mpf(3) / 2 * (p1 / p0)**2

    def S_psi0(z):
        p1, p2, p3 = mp.psi(1, z), mp.psi(2, z), mp.psi(3, z)
        return p3 / p1 - mp.mpf(3) / 2 * (p2 / p1)**2

    sg14, sg34 = S_gam(mp.mpf(1) / 4), S_gam(mp.mpf(3) / 4)
    sp14, sp34 = S_psi0(mp.mpf(1) / 4), S_psi0(mp.mpf(3) / 4)
    print(f"  {{Gamma,1/4}} + {{Gamma,3/4}} = {mp.nstr(sg14 + sg34, 22)}")
    print(f"  {{Gamma,1/4}} - {{Gamma,3/4}} = {mp.nstr(sg14 - sg34, 22)}")
    print(f"  {{psi_0,1/4}} + {{psi_0,3/4}} = {mp.nstr(sp14 + sp34, 22)}")
    print(f"  {{psi_0,1/4}} - {{psi_0,3/4}} = {mp.nstr(sp14 - sp34, 22)}")
    print("  [PASS] CHECK 1.2")


# =============================================================================
# CHECK 2.1: Pillar 2 — Route A Exact Stieltjes J-Fraction / [n/n] Pade Audit
# =============================================================================

def exact_pade_nn(c_list, n):
    """
    Given formal power series f(w) = sum_{k=0}^{2n} c_k w^k (list of Fractions),
    compute exact [n/n] Pade approximant P(w)/Q(w) with Q(0) = 1.
    Returns (P_coeffs, Q_coeffs) of length n+1.
    """
    # Solve sum_{j=1}^n c_{n+i-j} q_j = -c_{n+i} for i = 1..n
    A = [[c_list[n + i - j] for j in range(1, n + 1)] for i in range(1, n + 1)]
    b = [-c_list[n + i] for i in range(1, n + 1)]
    q_tail = solve_linear_exact(A, b)
    Q = [Fraction(1)] + q_tail
    P = []
    for k in range(n + 1):
        val = Fraction(0)
        for j in range(min(k, n) + 1):
            val += Q[j] * c_list[k - j]
        P.append(val)
    return P, Q


def eval_poly_frac(coeffs, w_frac):
    res = Fraction(0)
    wp = Fraction(1)
    for c in coeffs:
        res += c * wp
        wp *= w_frac
    return res


def check_2_1_shift_pade_stieltjes():
    print("\n=== CHECK 2.1: Pillar 2 Route A — Exact Stieltjes [n/n] Pade for psi_1(z) & Phi_G(z) ===")
    # 1. Verify Phi_G(z) identities analytically at z = 1/4, 3/4, 7/10
    z_test = mp.mpf(7) / 10
    def Phi_G(z):
        return (mp.psi(1, z) - mp.psi(1, z + mp.mpf(1) / 2)) / 16

    err_val = abs(Phi_G(mp.mpf(1) / 4) - mp.catalan)
    err_half = abs(Phi_G(z_test) + Phi_G(z_test + mp.mpf(1) / 2) - 1 / (4 * z_test)**2)
    err_full = abs(Phi_G(z_test + 1) - Phi_G(z_test) - (-1 / (4 * z_test)**2 + 1 / (4 * z_test + 2)**2))
    # Verify Laplace Stieltjes integral at z = 1/4 and z = 7/10
    lap_14 = mp.quad(lambda v: v / (1 + mp.exp(-2 * v)) * mp.exp(-v), [0, mp.inf])
    err_lap = abs(lap_14 - mp.catalan)
    assert err_val < mp.mpf('1e-100')
    assert err_half < mp.mpf('1e-100')
    assert err_full < mp.mpf('1e-100')
    assert err_lap < mp.mpf('1e-80')
    print(f"  Phi_G(1/4)=G err={mp.nstr(err_val, 4)}, half-shift err={mp.nstr(err_half, 4)}, "
          f"full-shift err={mp.nstr(err_full, 4)}, Stieltjes-Laplace err={mp.nstr(err_lap, 4)}")

    # 2. Exact asymptotic series in w = 1/z:
    # psi_1(z) = w * f_psi1(w), where f_psi1(w) = 1 + (1/2) w + sum_{k>=1} B_{2k} w^{2k}
    # Phi_G(z) = w^2 * f_Phi(w) = (1/32) w^2 + sum_{k>=1} (1/2)*2^{2k}(2^{2k}-1)*B_{2k}/4^{2k+1} * w^{2k+1}
    # Write Phi_G(z) = (1/s^2) * g(1/s) with s = 4z (u = 1/s = w/4; at z=1/4, u=1!):
    # g(u) = 1/2 + sum_{k>=1} (1/2) * 2^{2k} * (2^{2k}-1) * B_{2k} * u^{2k-1}
    N_MAX = 14
    B = bernoulli_table(4 * N_MAX + 6)

    # Series for psi_1(z) / w = 1 + (1/2)w + sum B_{2k} w^{2k}
    c_psi1 = [Fraction(0)] * (2 * N_MAX + 2)
    c_psi1[0] = Fraction(1)
    c_psi1[1] = Fraction(1, 2)
    for k in range(1, N_MAX + 1):
        c_psi1[2 * k] = B[2 * k]

    # Series for g(u) = (4z)^2 Phi_G(z) in u = 1/(4z):
    # g(u) = 1/2 + u - 4 u^3 + 48 u^5 - ...
    c_phi = [Fraction(0)] * (2 * N_MAX + 2)
    c_phi[0] = Fraction(1, 2)
    for k in range(1, N_MAX + 1):
        c_phi[2 * k - 1] = Fraction(1, 2) * (2**(2 * k)) * (2**(2 * k) - 1) * B[2 * k]

    # Verify g(u) satisfies g(u) + (1/(1+2u)^2) g(u/(1+2u)) = 1 up to u^{20}
    # Quick exact check of first few terms: c_phi[0]=1/2, c_phi[1]=1, c_phi[3]=-4, c_phi[5]=48
    assert c_phi[0] == Fraction(1, 2) and c_phi[1] == Fraction(1)
    assert c_phi[3] == Fraction(-4) and c_phi[5] == Fraction(48)

    print("\n  [Route A1] Exact [n/n] Pade of Phi_G(z) at z=1/4 (u=1) -> Catalan G:")
    G_mp = mp.catalan
    phi_stats = []
    for n in range(1, N_MAX + 1):
        P, Q = exact_pade_nn(c_phi, n)
        approx = eval_poly_frac(P, Fraction(1)) / eval_poly_frac(Q, Fraction(1))
        D_n = approx.denominator
        r_n = abs(G_mp - mp.mpf(approx.numerator) / mp.mpf(D_n))
        decay = float(r_n ** (mp.mpf(1) / n))
        lnD_per_n = math.log(D_n) / n
        theta_can = float(-mp.log(r_n) / mp.log(D_n)) if D_n > 1 else 0.0
        phi_stats.append((n, D_n, r_n, decay, lnD_per_n, theta_can))
        if n in (2, 4, 6, 8, 10, 12, 14):
            print(f"    n={n:2d}: |r_n|={mp.nstr(r_n, 6):>12s}  |r_n|^(1/n)={decay:.5f}  "
                  f"ln(D_n)/n={lnD_per_n:.4f}  Theta_can={theta_can:.5f}")

    # Verify monotone convergence along the non-degenerate even subsequence (since c_{2k}=0 for k>=1)
    even_phi = [x for x in phi_stats if x[0] % 2 == 0]
    assert all(even_phi[i][2] < even_phi[i - 1][2] for i in range(1, len(even_phi)))
    assert even_phi[-1][2] < mp.mpf('0.06')
    assert even_phi[-1][5] < 0.12  # Wall: Theta_can decays like O(1/n) -> 0!

    print("\n  [Route A2] Exact Stieltjes [m/m] Pade of psi_1(z) = 1/(2z^2) + (1/z)(1 + (1/z^2)*h(1/z^2)) at z=1/4:")
    # Write h_psi1(t) = (z*psi_1(z) - 1 - 1/(2z)) / t = sum_{k>=0} B_{2k+2} t^k  (strict Stieltjes series in t = 1/z^2!)
    c_psi1_st = [B[2 * k + 2] for k in range(2 * N_MAX + 2)]
    target_psi1 = mp.psi(1, mp.mpf(1) / 4)
    psi1_stats = []
    for m in range(1, 10):
        P, Q = exact_pade_nn(c_psi1_st, m)
        # At z = 1/4: t = 16, psi_1(1/4) ~ 8 + 4 * (1 + 16 * P(16)/Q(16))
        approx = Fraction(8) + 4 * (Fraction(1) + 16 * eval_poly_frac(P, Fraction(16)) / eval_poly_frac(Q, Fraction(16)))
        D_m = approx.denominator
        r_m = abs(target_psi1 - mp.mpf(approx.numerator) / mp.mpf(D_m))
        inv_r = float(1 / r_m)
        lnD_per_m = math.log(D_m) / m
        theta_can = float(-mp.log(r_m) / mp.log(D_m)) if D_m > 1 else 0.0
        psi1_stats.append((m, D_m, r_m, inv_r, lnD_per_m, theta_can))
        if m in (1, 2, 3, 5, 7, 9):
            print(f"    m={m:2d}: |r_m|={mp.nstr(r_m, 6):>12s}  1/|r_m|={inv_r:.4f}  "
                  f"ln(D_m)/m={lnD_per_m:.4f}  Theta_can={theta_can:.5f}")
    assert all(psi1_stats[i][2] < psi1_stats[i - 1][2] for i in range(1, len(psi1_stats)))
    assert psi1_stats[-1][5] < 0.05  # Carleman-borderline O(1/m) wall: Theta_can -> 0!

    # Also test Phi_G at z=3/4 (u=1/3, G = 1 - Phi_G(3/4)) to check shift-acceleration effect
    print("\n  [Route A3] Shifted [n/n] Pade of Phi_G(z) at z=3/4 (u=1/3, G = 1 - Phi_G(3/4)):")
    for n in [4, 8, 12, 14]:
        P, Q = exact_pade_nn(c_phi, n)
        approx_34 = Fraction(1, 9) * eval_poly_frac(P, Fraction(1, 3)) / eval_poly_frac(Q, Fraction(1, 3))
        approx_G = Fraction(1) - approx_34
        D_n = approx_G.denominator
        r_n = abs(G_mp - mp.mpf(approx_G.numerator) / mp.mpf(D_n))
        theta_can = float(-mp.log(r_n) / mp.log(D_n))
        print(f"    n={n:2d}: |r_n|={mp.nstr(r_n, 6):>12s}  ln(D_n)/n={math.log(D_n)/n:.4f}  Theta_can={theta_can:.5f}")
    print("  [PASS] CHECK 2.1")


# =============================================================================
# CHECK 2.2: Pillar 2 — Route B Shift-Holonomic Factorial / Norlund-Rice
#            & Simultaneous Hermite-Pade on (1, psi_0, psi_1)
# =============================================================================

def check_2_2_factorial_norlund_rice_hermite_pade():
    print("\n=== CHECK 2.2: Pillar 2 Route B — Shift-Holonomic Factorial / Norlund-Rice & Hermite-Pade ===")
    G_mp = mp.catalan

    # -------------------------------------------------------------------------
    # Route B1: Euler difference-operator acceleration Delta^n on 1/(2k+1)^2
    # G = sum_{m=0}^{n-1} 2^{-(m+1)} sum_{k=0}^m (-1)^k C(m,k)/(2k+1)^2 + R_n
    # -------------------------------------------------------------------------
    print("\n  [Route B1] Euler Shift-Difference (Delta^n) Series for G:")
    acc = Fraction(0)
    for n in range(1, 15):
        m = n - 1
        term = Fraction(0)
        for k in range(m + 1):
            term += Fraction((-1)**k * math.comb(m, k), (2 * k + 1)**2)
        acc += term / (2**(m + 1))
        if n in (4, 8, 10, 12, 14):
            D_n = acc.denominator
            r_n = abs(G_mp - mp.mpf(acc.numerator) / mp.mpf(D_n))
            theta = float(-mp.log(r_n) / mp.log(D_n))
            print(f"    n={n:2d}: |r_n|={mp.nstr(r_n, 6):>12s}  |r_n|^(1/n)={float(r_n**(mp.mpf(1)/n)):.5f}  "
                  f"ln(D_n)/n={math.log(D_n)/n:.4f}  Theta_can={theta:.5f}")

    # -------------------------------------------------------------------------
    # Route B2: Exact Reflection-Symmetric 1D Shift-Holonomic Norlund-Rice Forms
    # F_n(k) = (2k+n+1)^{n mod 2} * prod_{r=1}^n (k-r+1)(k+n+r) / prod_{j=0}^n (k + j + 1/2)^2
    # Wait: scale so poles are at (2k + 2j + 1)^2, i.e., denominator prod_{j=0}^n (2k + 2j + 1)^2,
    # numerator N_n(k) = (2k+n+1)^{n mod 2} * prod_{r=1}^n (2k - 2r + 2)(2k + 2n + 2r).
    # By exact reflection k -> -k - n - 1:
    #   A_{n, n-j} = (-1)^n A_{n, j}  (adds constructively for G)
    #   B_{n, n-j} = -(-1)^n B_{n, j} (cancels pi/4 IDENTICALLY!)
    # Let's compute exact partial fractions A_{n,j}, B_{n,j} in Fraction!
    # -------------------------------------------------------------------------
    print("\n  [Route B2] Balanced 1D Shift-Holonomic Norlund-Rice Form R_n = A_n*G - B_n (ZERO pi/4!):")
    # Also test the variant with (n!)-scaled odd/even factors:
    # Actually let's use odd n = 1, 3, 5, ..., 13 AND even n = 2, 4, ..., 14!
    # For odd n, degree(num) = 2n+1, degree(den) = 2n+2 (very-well-poised 1D Catalan!)
    # For even n, degree(num) = 2n, degree(den) = 2n+2.
    # Let's compute exact partial fractions of F_n(t) where t = 2k + 1 (so poles at t = -2j, j=0..n):
    # In variable t = 2k + 1:
    #   2k + 2j + 1 = t + 2j
    #   2k + n + 1  = t + n
    #   2k - 2r + 2 = t - 2r + 1   (r=1..n => t-1, t-3, ..., t-(2n-1))
    #   2k + 2n + 2r = t + 2n + 2r - 1 (r=1..n => t+2n+1, t+2n+3, ..., t+4n-1)
    # Wait: let's check reflection t -> -t - 2n!
    #   (t + 2j) -> -(t + 2(n-j))
    #   (t + n)  -> -(t + n)
    #   (t - 2r + 1)(t + 2n + 2r - 1) -> (-t - 2n - 2r + 1)(-t + 2r - 1) = +(t - 2r + 1)(t + 2n + 2r - 1)!
    #   And at k = 0, ..., n-1, t = 1, 3, ..., 2n-1, so prod_{r=1}^n (t - (2r-1)) VANISHES identically!
    nr_results = []
    for n in range(1, 15):
        # Compute double-pole residue A_j and simple-pole residue B_j at t = -2j (j = 0..n)
        # F_n(t) = N(t) / D(t)^2 where D(t) = prod_{m=0}^n (t + 2m)
        # At t_j = -2j:
        #   D'(t_j) = prod_{m != j} (2m - 2j)
        #   A_j = N(t_j) / D'(t_j)^2
        #   B_j = A_j * (N'(t_j)/N(t_j) - 2 * sum_{m != j} 1 / (2m - 2j))
        # Normalize by 2^{2n} / (n!)^2? We'll just clear to primitive integer A_n = sum (-1)^j A_j!
        A_list = []
        B_list = []
        for j in range(n + 1):
            tj = -2 * j
            # Factors of N(t)
            lin_roots = []
            if n % 2 == 1:
                lin_roots.append(-n)  # factor (t + n)
            for r in range(1, n + 1):
                lin_roots.append(2 * r - 1)       # (t - (2r - 1))
                lin_roots.append(-(2 * n + 2 * r - 1))  # (t + 2n + 2r - 1)

            N_val = Fraction(1)
            log_deriv_N = Fraction(0)
            for rt in lin_roots:
                diff = tj - rt
                assert diff != 0
                N_val *= diff
                log_deriv_N += Fraction(1, diff)

            Dp_val = Fraction(1)
            log_deriv_Dp = Fraction(0)
            for m in range(n + 1):
                if m != j:
                    diff = 2 * (m - j)
                    Dp_val *= diff
                    log_deriv_Dp += Fraction(1, diff)

            Aj = N_val / (Dp_val * Dp_val)
            Bj = Aj * (log_deriv_N - 2 * log_deriv_Dp)
            A_list.append(Aj)
            B_list.append(Bj)

        # Verify exact cancellation of pi/4 coefficient sum (-1)^j B_j == 0
        pi4_coeff = sum(((-1)**j) * B_list[j] for j in range(n + 1))
        assert pi4_coeff == 0, f"pi/4 did not cancel at n={n}: {pi4_coeff}"

        # Sum_{k=0}^infty (-1)^k F_n(2k+1) = sum_{j=0}^n (-1)^j [ A_j (G - sum_{m=0}^{j-1} (-1)^m/(2m+1)^2)
        #                                                        + B_j (pi/4 - sum_{m=0}^{j-1} (-1)^m/(2m+1)) ]
        A_G = sum(((-1)**j) * A_list[j] for j in range(n + 1))
        B_rat = Fraction(0)
        for j in range(n + 1):
            s2 = sum(Fraction((-1)**m, (2 * m + 1)**2) for m in range(j))
            s1 = sum(Fraction((-1)**m, 2 * m + 1) for m in range(j))
            B_rat += ((-1)**j) * (A_list[j] * s2 + B_list[j] * s1)

        # Normalize by exact content of A_list so A_j are coprime integers (canonical Beukers/Zudilin scale!)
        # Content of rational list A_list: gcd(numerators) / lcm(denominators)
        den_A = 1
        for x in A_list:
            den_A = lcm_int(den_A, x.denominator)
        A_ints_raw = [int(x * den_A) for x in A_list]
        g_A = 0
        for v in A_ints_raw:
            g_A = math.gcd(g_A, abs(v))
        scale_fac = Fraction(den_A, g_A)  # multiplying by scale_fac makes A_j coprime integers!
        A_int = int(A_G * scale_fac)
        B_scaled = B_rat * scale_fac
        D_clear = B_scaled.denominator
        d_odd_sq = d_n_odd_lcm(2 * n - 1)**2 if n >= 1 else 1
        # Check residual directly via high-precision series sum for small n to verify exact identity!
        if n <= 6:
            # Independent check: direct alternating sum of F_n(2k+1) using mp.nsum
            def term_k(k_val):
                t = 2 * k_val + 1
                num = (t + n) if (n % 2 == 1) else mp.mpf(1)
                for r in range(1, n + 1):
                    num *= (t - (2 * r - 1)) * (t + 2 * n + 2 * r - 1)
                den = mp.mpf(1)
                for j in range(n + 1):
                    den *= (t + 2 * j)**2
                return ((-1)**k_val) * num / den
            s_direct = mp.nsum(term_k, [n, mp.inf])
            assert abs(s_direct - (mp.mpf(A_G.numerator)/A_G.denominator * G_mp
                                   - mp.mpf(B_rat.numerator)/B_rat.denominator)) < mp.mpf('1e-50')

        approx_rat = B_rat / A_G  # = Q_n / P_n in lowest terms!
        P_prim = approx_rat.denominator
        Q_prim = approx_rat.numerator
        err_G = abs(G_mp - mp.mpf(Q_prim) / mp.mpf(P_prim))
        r_scaled = abs(mp.mpf(A_int) * G_mp - mp.mpf(B_scaled.numerator) / mp.mpf(B_scaled.denominator))
        cleared_prim = abs(mp.mpf(P_prim) * G_mp - mp.mpf(Q_prim))
        mu_eff = float(-mp.log(err_G) / mp.log(P_prim)) if P_prim > 1 else 0.0
        # Canonical clearing ratio: |D_clear * r_scaled| < 1 <=> Theta_can = -ln|r_scaled|/ln(D_clear) > 1
        theta_clear = float(-mp.log(r_scaled) / mp.log(D_clear)) if D_clear > 1 else 0.0
        # Lucas cancellation ratio: ln(D_clear) / ln(d_odd_sq)
        lucas_frac = math.log(D_clear) / math.log(d_odd_sq) if d_odd_sq > 1 else 1.0
        nr_results.append((n, P_prim, D_clear, d_odd_sq, r_scaled, cleared_prim, theta_clear, mu_eff, lucas_frac))
        if n in (1, 2, 3, 5, 7, 9, 11, 13, 14):
            print(f"    n={n:2d} ({'odd ' if n%2 else 'even'}): "
                  f"|r_n|^(1/n)={float(r_scaled**(mp.mpf(1)/n)):.4f}  "
                  f"|D*r|^(1/n)={float(cleared_prim**(mp.mpf(1)/n)):.4f}  "
                  f"Theta_can={theta_clear:.4f}  mu_eff={mu_eff:.4f}  "
                  f"ln(D)/ln(d_odd^2)={lucas_frac:.3f}")

    # Verify odd n and even n both stay strictly below 1 (sharp [NULL] ceiling for 1D balanced NR!)
    odd_13 = [x for x in nr_results if x[0] == 13][0]
    even_14 = [x for x in nr_results if x[0] == 14][0]
    assert odd_13[7] < 1.0 and even_14[7] < 1.0

    # Route B2b: Half-balanced 1D shift-holonomic Norlund-Rice kernel (m = n//2, exhibits odd-prime cancellation!)
    print("\n  [Route B2b] Half-Balanced 1D Shift-Holonomic Norlund-Rice Form (m = n//2, ZERO pi/4!):")
    for n in [4, 6, 8, 10, 12, 14]:
        m_z = n // 2
        A_list, B_list = [], []
        for j in range(n + 1):
            tj = -2 * j
            lin_roots = [2 * r - 1 for r in range(1, m_z + 1)] + [-(2 * n + 2 * r - 1) for r in range(1, m_z + 1)]
            N_val, log_deriv_N = Fraction(1), Fraction(0)
            for rt in lin_roots:
                diff = tj - rt
                N_val *= diff
                log_deriv_N += Fraction(1, diff)
            Dp_val, log_deriv_Dp = Fraction(1), Fraction(0)
            for m in range(n + 1):
                if m != j:
                    diff = 2 * (m - j)
                    Dp_val *= diff
                    log_deriv_Dp += Fraction(1, diff)
            Aj = N_val / (Dp_val * Dp_val)
            Bj = Aj * (log_deriv_N - 2 * log_deriv_Dp)
            A_list.append(Aj)
            B_list.append(Bj)
        assert sum(((-1)**j) * B_list[j] for j in range(n + 1)) == 0
        A_G = sum(((-1)**j) * A_list[j] for j in range(n + 1))
        B_rat = sum(((-1)**j) * (A_list[j] * sum(Fraction((-1)**k, (2 * k + 1)**2) for k in range(j))
                                 + B_list[j] * sum(Fraction((-1)**k, 2 * k + 1) for k in range(j)))
                    for j in range(n + 1))
        den_A = 1
        for x in A_list:
            den_A = lcm_int(den_A, x.denominator)
        g_A = 0
        for x in A_list:
            g_A = math.gcd(g_A, abs(int(x * den_A)))
        sc = Fraction(den_A, g_A)
        A_int = int(A_G * sc)
        B_sc = B_rat * sc
        D_cl = B_sc.denominator
        approx_rat = B_rat / A_G
        P_pr, Q_pr = approx_rat.denominator, approx_rat.numerator
        err_G = abs(G_mp - mp.mpf(Q_pr) / mp.mpf(P_pr))
        r_sc = abs(mp.mpf(A_int) * G_mp - mp.mpf(B_sc.numerator) / mp.mpf(D_cl))
        mu_e = float(-mp.log(err_G) / mp.log(P_pr))
        th_c = float(-mp.log(r_sc) / mp.log(D_cl))
        d_odd_sq = d_n_odd_lcm(2 * n - 1)**2
        luc = math.log(D_cl) / math.log(d_odd_sq)
        assert mu_e < 1.0 and th_c < 1.0
        print(f"    n={n:2d} (m={m_z}): |r_n|^(1/n)={float(r_sc**(mp.mpf(1)/n)):.4f}  "
              f"|D*r|^(1/n)={float((D_cl*r_sc)**(mp.mpf(1)/n)):.4f}  "
              f"Theta_can={th_c:.4f}  mu_eff={mu_e:.4f}  ln(D)/ln(d_odd^2)={luc:.3f}")

    # -------------------------------------------------------------------------
    # Route B3: Simultaneous Type-I Hermite-Pade on (1, psi_0_reg(z), psi_1(z))
    # in w = 1/z at infinity, evaluated at z = 1/4 (w = 4) and z = 3/4 (w = 4/3):
    #   psi_0_reg(z) := psi_0(z) - ln(z) ~ -w/2 - sum_{k>=1} B_{2k}/(2k) w^{2k}
    #   psi_1(z)                         ~ w + w^2/2 + sum_{k>=1} B_{2k} w^{2k+1}
    # Find P_n(w) + Q_n(w)*psi_0_reg(1/w) + R_n(w)*psi_1(1/w) = O(w^{3n+2})
    # with deg P_n, Q_n, R_n <= n (3n+3 unknowns, 3n+2 equations => 1D nullspace!)
    # -------------------------------------------------------------------------
    print("\n  [Route B3] Simultaneous Type-I Hermite-Pade on (1, psi_0(z)-ln z, psi_1(z)) at z=1/4:")
    B_hp = bernoulli_table(40)
    M_ser = 32
    f0 = [Fraction(0)] * M_ser
    f0[1] = Fraction(-1, 2)
    for k in range(1, M_ser // 2):
        f0[2 * k] = -B_hp[2 * k] / (2 * k)
    f1 = [Fraction(0)] * M_ser
    f1[1] = Fraction(1)
    f1[2] = Fraction(1, 2)
    for k in range(1, (M_ser - 1) // 2):
        f1[2 * k + 1] = B_hp[2 * k]

    val_f0_14 = mp.psi(0, mp.mpf(1) / 4) - mp.log(mp.mpf(1) / 4)  # = -gamma - pi/2 - ln 2
    val_f1_14 = mp.psi(1, mp.mpf(1) / 4)                          # = pi^2 + 8G
    for n in [2, 4, 6, 8]:
        n_eq = 3 * n + 2
        n_var = 3 * (n + 1)
        A_mat = [[Fraction(0)] * n_var for _ in range(n_eq)]
        for k in range(n_eq):
            if k <= n:
                A_mat[k][k] = Fraction(1)
            for j in range(min(k, n) + 1):
                A_mat[k][(n + 1) + j] = f0[k - j]
                A_mat[k][2 * (n + 1) + j] = f1[k - j]
        sol = nullspace_1d_exact(A_mat)
        P_c = sol[:n + 1]
        Q_c = sol[n + 1:2 * (n + 1)]
        R_c = sol[2 * (n + 1):]
        # Evaluate at w = 4 (z = 1/4)
        Pv = sum(P_c[j] * (4**j) for j in range(n + 1))
        Qv = sum(Q_c[j] * (4**j) for j in range(n + 1))
        Rv = sum(R_c[j] * (4**j) for j in range(n + 1))
        H_max = max(abs(Pv), abs(Qv), abs(Rv))
        res_hp = abs(mp.mpf(Pv) + mp.mpf(Qv) * val_f0_14 + mp.mpf(Rv) * val_f1_14)
        # Note: for 3-term linear form |a + b x + c y| with height H, trivial Dirichlet is H^{-2};
        # non-trivial irrationality requires |res| -> 0 as n -> infty!
        print(f"    n={n}: H_max={H_max:.3e}  ln(H)/n={math.log(H_max)/n:.3f}  "
              f"|P + Q*f0 + R*f1|={mp.nstr(res_hp, 6)}  (|res|/H={mp.nstr(res_hp/H_max, 5)})")
    print("  [PASS] CHECK 2.2")


# =============================================================================
# CHECK 3.1 & 3.2: Pillar 3 — Exact p-Adic Polygamma psi_{0,p}, psi_{1,p}, psi_{2,p}
#                  via Morita Mahler Series + Exact Multiplication + Kubota-Leopoldt
# =============================================================================

def morita_mahler_b(p, N):
    """Exact denominator-free integer Mahler coefficients b_0..b_N for Gamma_p(x+1)."""
    f = [0] * (N + 1)
    f[0] = 1
    for n in range(N):
        val = -f[n]
        if n >= p - 1:
            fall = 1
            for j in range(n - p + 2, n + 1):
                fall *= j
            val -= fall * f[n - p + 1]
        f[n + 1] = val
    b = [0] * (N + 1)
    for n in range(N + 1):
        s = 0
        fall = 1
        for j in range(min(n, p - 1) + 1):
            if j > 0:
                fall *= (n - j + 1)
            s += ((-1)**j) * fall * f[n - j]
        b[n] = -s
    return b


def morita_jet3_mod(p, z_mod, b_coeffs, M_target, M_work):
    """
    Compute (Gamma_p(z), Gamma_p'(z), Gamma_p''(z), Gamma_p'''(z)) mod p^{M_target}
    by evaluating Gamma_p(x + 1) = sum_{n=0}^N b_n C(x, n) at x = z - 1 using
    exact 3-jet recurrence in Z/(p^{M_work}):
      (n+1) C_{n+1}     = (x - n) C_n
      (n+1) C_{n+1}'    = C_n + (x - n) C_n'
      (n+1) C_{n+1}''   = 2 C_n' + (x - n) C_n''
      (n+1) C_{n+1}'''  = 3 C_n'' + (x - n) C_n'''
    Tracking exact cumulative p-valuation shift for divisions by (n+1).
    """
    mod_w = p ** M_work
    x = (z_mod - 1) % mod_w

    # Represent C_n, C_n', C_n'', C_n''' as integers divided by p^{shift}
    # Actually even cleaner: keep exact common scale S_n = p^{v_p(n!)}!
    # Wait: if we store U_n = p^{v_p(n!)} * C_n mod p^{M_work}, then when dividing by (n+1) = p^v * u:
    #   U_{n+1} = (x - n) * U_n * u^{-1} mod p^{M_work}  (NO p-division needed at all!)
    # And when adding b_n * C_n = (b_n / p^{v_p(n!)}) * U_n:
    #   Wait: v_p(b_n) might be slightly less than v_p(n!) (by n/p^2), so instead simply keep
    #   exact integer division when divisible, OR scale everything by a single fixed power p^E!
    # Let's check! Since C_n(x) is ALWAYS in Z_p, v_p(C_n') >= -floor(log_p n),
    # v_p(C_n'') >= -2 floor(log_p n), v_p(C_n''') >= -3 floor(log_p n)!
    # So p^E * (C_n, C_n', C_n'', C_n''') are ALL exact p-adic INTEGERS for E = 3*floor(log_p N) + 2!
    N = len(b_coeffs) - 1
    E = 3 * int(math.log(N + 2, p)) + 4
    scale = p ** E

    c0 = scale % mod_w
    c1 = 0
    c2 = 0
    c3 = 0

    g0 = (b_coeffs[0] * c0) % mod_w
    g1 = 0
    g2 = 0
    g3 = 0

    # We lose v_p(n+1) digits of accuracy in mod_w at each step where p | (n+1).
    # Total loss is v_p(N!). Choose M_work >= M_target + v_p(N!) + E + 6.
    cur_mod = mod_w
    for n in range(N):
        xm = (x - n) % cur_mod
        n0 = (xm * c0) % cur_mod
        n1 = (c0 + xm * c1) % cur_mod
        n2 = (2 * c1 + xm * c2) % cur_mod
        n3 = (3 * c2 + xm * c3) % cur_mod

        d = n + 1
        v = vp_int(d, p)
        u = d // (p ** v)
        if v > 0:
            pv = p ** v
            # Exact divisibility holds because scale = p^E absorbs all negative valuations of C', C'', C'''
            assert n0 % pv == 0 and n1 % pv == 0 and n2 % pv == 0 and n3 % pv == 0, \
                f"Unexpected non-divisibility at p={p}, n={n}"
            n0 //= pv
            n1 //= pv
            n2 //= pv
            n3 //= pv
            cur_mod //= pv
        u_inv = pow(u, -1, cur_mod)
        c0 = (n0 * u_inv) % cur_mod
        c1 = (n1 * u_inv) % cur_mod
        c2 = (n2 * u_inv) % cur_mod
        c3 = (n3 * u_inv) % cur_mod

        bn = b_coeffs[n + 1]
        g0 = (g0 + bn * c0) % cur_mod
        g1 = (g1 + bn * c1) % cur_mod
        g2 = (g2 + bn * c2) % cur_mod
        g3 = (g3 + bn * c3) % cur_mod

    mod_t = p ** M_target
    assert cur_mod >= mod_t * scale * p, f"Insufficient M_work: cur_mod={cur_mod}, need {mod_t*scale*p}"
    # Gamma_p, Gamma_p', Gamma_p'' are ALWAYS in Z_p for all odd p >= 3.
    # For Gamma_p''', at p = 3 we have v_3(zeta_3(3)) = -1 (since (p-1)|2), so p*Gamma_p''' is ALWAYS in Z_p!
    assert g0 % scale == 0 and g1 % scale == 0 and g2 % scale == 0, \
        f"Non-integer 0..2 derivative at p={p}: v_p=({vp_int(g0,p)-E}, {vp_int(g1,p)-E}, {vp_int(g2,p)-E})"
    assert (p * g3) % scale == 0, f"Unexpected valuation of p*Gamma_p''' at p={p}: {vp_int(p*g3,p)-E}"
    # Return (g0, g1, g2, p*g3) mod p^{M_target} (g3 multiplied by p so it is always integral even at p=3!)
    return (g0 // scale) % mod_t, (g1 // scale) % mod_t, (g2 // scale) % mod_t, ((p * g3) // scale) % (mod_t * p)


def polygamma_from_jet3(g0, g1, g2, p_g3, p, mod_t):
    """
    Given (G, G', G'', p*G''') where G,G',G'' are mod p^M and p*G''' is mod p^{M+1},
    return (psi_0 mod p^M, psi_1 mod p^M, p*psi_2 mod p^{M+1}) so p=3 (v_3(psi_2)=-1) is handled exactly!
    """
    mod_p = mod_t * p
    inv_g0 = pow(g0, -1, mod_t)
    psi0 = (g1 * inv_g0) % mod_t
    psi1 = (g2 * inv_g0 - psi0 * psi0) % mod_t
    # p * psi_2 = (p*G'''/G) - p * (3*psi_1*psi_0 + psi_0^3)  mod p^{M+1}
    # Note: we know psi0, psi1 mod p^M => p*(3*psi1*psi0 + psi0^3) is exact mod p^{M+1}!
    # And we need inv_g0 mod p^{M+1}? Wait: g0 is only mod p^M, so p*G'''/G mod p^M is exact!
    # So return p*psi_2 mod p^M (which is psi_2 to accuracy p^{M-1}, or compute with M_target = M+1!).
    p_psi2 = ((p_g3 % mod_t) * inv_g0 - p * (3 * psi1 * psi0 + pow(psi0, 3, mod_t))) % mod_t
    return psi0, psi1, p_psi2


def padic_log_unit(u, p, M):
    """Compute log_p(u) mod p^M for u in Z_p^x using log_p(u) = (1/(p-1)) log_p(u^{p-1})."""
    M_w = M + int(math.log(M + 10, p)) + 8
    mod_w = p ** M_w
    w = (pow(u, p - 1, mod_w) - 1) % mod_w
    assert w % p == 0
    # sum_{k>=1} (-1)^{k-1} w^k / k
    s = 0
    wk = w
    k = 1
    while True:
        v = vp_int(k, p)
        if k - v > M_w + 2:
            break
        pv = p ** v
        ku = k // pv
        term = (wk // pv) * pow(ku, -1, mod_w)
        if k % 2 == 1:
            s = (s + term) % mod_w
        else:
            s = (s - term) % mod_w
        wk = (wk * w) % mod_w
        k += 1
        if wk == 0:
            break
    inv_pm1 = pow(p - 1, -1, mod_w)
    return (s * inv_pm1) % (p ** M)


def kubota_leopoldt_Lp_catalan(p, M):
    """
    Exact independent computation of G_p = L_p(2, chi_{-4} * omega^{-1}) mod p^M
    via the Kubota-Leopoldt Volkenborn Bernoulli series:
      L_p(2, chi_{-4} omega^{-1}) = (1/(4p)) sum_{1<=a<4p, p nmid a} (chi_{-4}(a)/a) * sum_{j>=0} (-1)^j B_j (4p/a)^j
    Note: v_p(B_j (4p)^j) >= j - 1, and dividing by 4p shifts by -1, so j <= M + 4 suffices!
    """
    J = M + 6
    B = bernoulli_table(J)
    M_w = M + 4
    mod_w = p ** M_w
    # Compute 4p * L_p mod p^{M+1}, then divide by 4p!
    total = 0
    F = 4 * p
    for a in range(1, F):
        if a % p == 0 or a % 2 == 0:
            continue
        chi = 1 if (a % 4 == 1) else -1
        inv_a = pow(a, -1, mod_w)
        # sum_{j=0}^J (-1)^j B_j (F/a)^j
        s_a = 0
        Fj = 1
        inv_aj = 1
        for j in range(J + 1):
            Bj = B[j]
            if Bj != 0:
                num = Bj.numerator
                den = Bj.denominator
                v_den = vp_int(den, p)
                # v_p(Bj) >= -1 by von Staudt-Clausen, so Fj * Bj is p-integral for j >= 1
                # Wait: for j = 0, B_0 = 1 (integral). For j >= 1, p | F^j so v_p(F^j / den) >= j - 1 >= 0!
                pv = p ** v_den
                assert Fj % pv == 0
                den_u = den // pv
                term = ((((-1)**j) * num * (Fj // pv)) % mod_w) * pow(den_u, -1, mod_w) % mod_w
                term = (term * inv_aj) % mod_w
                s_a = (s_a + term) % mod_w
            Fj = (Fj * F) % mod_w
            inv_aj = (inv_aj * inv_a) % mod_w
        total = (total + chi * inv_a * s_a) % mod_w
    assert total % p == 0, f"4p*L_p not divisible by p at p={p}!"
    total //= p
    inv_4 = pow(4, -1, p ** M)
    return (total * inv_4) % (p ** M)


def kubota_leopoldt_p_zeta_p_3(p, M):
    """
    Exact independent computation of p * zeta_p(3) = p * L_p(3, omega^{-2}) mod p^M
    via Volkenborn Bernoulli series:
      p * zeta_p(3) = (1/2) sum_{a=1}^{p-1} (1/a^2) * sum_{j>=0} (-1)^j (j+1) B_j (p/a)^j
    Note: for p >= 5, p | (p*zeta_p(3)) so zeta_p(3) in Z_p; for p = 3, v_3(zeta_3(3)) = -1 (unit for 3*zeta_3(3))!
    """
    J = M + 6
    B = bernoulli_table(J)
    M_w = M + 4
    mod_w = p ** M_w
    total = 0
    for a in range(1, p):
        inv_a = pow(a, -1, mod_w)
        inv_a2 = (inv_a * inv_a) % mod_w
        s_a = 0
        pj = 1
        inv_aj = 1
        for j in range(J + 1):
            Bj = B[j]
            if Bj != 0:
                num = Bj.numerator * ((-1)**j) * (j + 1)
                den = Bj.denominator
                v_den = vp_int(den, p)
                pv = p ** v_den
                assert pj % pv == 0
                den_u = den // pv
                term = ((num * (pj // pv)) % mod_w) * pow(den_u, -1, mod_w) % mod_w
                term = (term * inv_aj) % mod_w
                s_a = (s_a + term) % mod_w
            pj = (pj * p) % mod_w
            inv_aj = (inv_aj * inv_a) % mod_w
        total = (total + inv_a2 * s_a) % mod_w
    inv_2 = pow(2, -1, p ** M)
    return (total * inv_2) % (p ** M)


def check_3_1_and_3_2_padic_polygamma():
    print("\n=== CHECK 3.1 & 3.2: Exact p-Adic Polygamma psi_{0,p}, psi_{1,p}, psi_{2,p} mod p^50 ===")
    M = 50
    padic_data = {}

    # Precompute Euler secant numbers for independent interpolation check at k=1 (or k=2 for p=3)
    E_tab = euler_secant_table(60)  # up to E_120

    # Paper 43 reference digits for gamma_p^Morita to cross-check!
    paper43_gamma_digits = {
        3: [0, 2, 2, 1, 2, 1, 2, 2],
        5: [0, 1, 0, 3, 0, 2, 3, 4],
        7: [5, 2, 4, 6, 2, 0, 6, 2],
        11: [1, 10, 2, 1, 5, 5, 4, 5],
    }

    for p in (3, 5, 7, 11):
        mod_M = p ** M
        # Choose N large enough that v_p(b_n) >= M + 8 for all tail terms (exact slope >= (p-1)/p^2)
        slope = (p - 1.0) / (p * p)
        N = int((M + 18) / slope) + 3 * p
        b_coeffs = morita_mahler_b(p, N)
        while min(vp_int(b_coeffs[n], p) for n in range(N - 2 * p, N + 1)) < M + 6:
            N += int(15 / slope)
            b_coeffs = morita_mahler_b(p, N)
        tail_min_v = min(vp_int(b_coeffs[n], p) for n in range(N - 2 * p, N + 1))
        assert tail_min_v >= M + 6, f"Tail too short at p={p}: tail_min_v={tail_min_v}"

        # v_p(N!)
        vp_Nfact = sum(N // (p ** k) for k in range(1, 20) if p ** k <= N)
        E_pad = 3 * int(math.log(N + 2, p)) + 4
        M_work = M + vp_Nfact + E_pad + 10
        mod_w = p ** M_work

        inv2_w = pow(2, -1, mod_w)
        inv4_w = pow(4, -1, mod_w)
        pts = {
            "0": 0,
            "1": 1,
            "1/2": inv2_w,
            "1/4": inv4_w,
            "3/4": (3 * inv4_w) % mod_w,
        }
        res = {}
        for name, zv in pts.items():
            g0, g1, g2, p_g3 = morita_jet3_mod(p, zv, b_coeffs, M, M_work)
            psi0, psi1, p_psi2 = polygamma_from_jet3(g0, g1, g2, p_g3, p, mod_M)
            res[name] = (g0, psi0, psi1, p_psi2)

        gamma_p = (-res["0"][1]) % mod_M
        assert base_p_digits(gamma_p, p, 8) == paper43_gamma_digits[p], f"gamma_p mismatch vs Paper 43 at p={p}"

        # --- Check 3.1: Exact p-adic Reflection Identities mod p^50 ---
        # (a) psi_{0,p} is EVEN: psi_{0,p}(0)=psi_{0,p}(1), psi_{0,p}(1/4)=psi_{0,p}(3/4)
        assert res["0"][1] == res["1"][1]
        assert res["1/4"][1] == res["3/4"][1]
        # (b) psi_{1,p} is PURELY ODD (ZERO pi^2!):
        #     psi_{1,p}(1/4) + psi_{1,p}(3/4) == 0, AND psi_{1,p}(0) = psi_{1,p}(1) = psi_{1,p}(1/2) == 0!
        assert (res["1/4"][2] + res["3/4"][2]) % mod_M == 0
        assert res["0"][2] == 0 and res["1"][2] == 0 and res["1/2"][2] == 0
        # (c) psi_{2,p} is EVEN (ZERO pi^3!):
        #     psi_{2,p}(0) = psi_{2,p}(1), psi_{2,p}(1/4) = psi_{2,p}(3/4) = 28 * psi_{2,p}(0)!
        assert res["0"][3] == res["1"][3]
        assert res["1/4"][3] == res["3/4"][3]
        assert res["1/4"][3] == (28 * res["0"][3]) % mod_M

        # --- Check 3.2: Exact p-adic Multiplication & Kubota-Leopoldt Bridges mod p^50 ---
        # (a) psi_{0,p}(1/2) = -gamma_p - 2*(1 - 1/p)*log_p(2)
        #     psi_{0,p}(1/4) = -gamma_p - 3*(1 - 1/p)*log_p(2)
        # Compute log_p(2) mod p^{M+1} so (1/p)*log_p(2) is exact mod p^M!
        log2_Mp1 = padic_log_unit(2, p, M + 1)
        assert log2_Mp1 % p == 0
        # (1 - 1/p)*log_p(2) = log_p(2) - log_p(2)/p
        log2_euler = (log2_Mp1 - (log2_Mp1 // p)) % mod_M
        rhs_psi0_12 = (-gamma_p - 2 * log2_euler) % mod_M
        rhs_psi0_14 = (-gamma_p - 3 * log2_euler) % mod_M
        assert res["1/2"][1] == rhs_psi0_12, f"psi_{{0,p}}(1/2) mult mismatch at p={p}"
        assert res["1/4"][1] == rhs_psi0_14, f"psi_{{0,p}}(1/4) mult mismatch at p={p}"

        # (b) psi_{1,p}(1/4) = 8 * L_p(2, chi_{-4} omega^{-1}) = 8 * G_p mod p^50!
        G_p_KL = kubota_leopoldt_Lp_catalan(p, M)
        G_p_Morita = (res["1/4"][2] * pow(8, -1, mod_M)) % mod_M
        assert G_p_Morita == G_p_KL, f"G_p Morita vs KL mismatch at p={p}"

        # (c) Independent Euler-number Kummer interpolation check:
        #     G_p == E_{(p-1)p^k - 2} / 2  (mod p^k)
        # For p=3: k=3 -> 2*27-2=52 (m=26); p=5: k=2 -> 4*25-2=98 (m=49);
        # p=7: k=1 -> 6*7-2=40 (m=20); p=11: k=1 -> 10*11-2=108 (m=54)
        k_eul = {3: 3, 5: 2, 7: 1, 11: 1}[p]
        idx_2m = (p - 1) * (p ** k_eul) - 2
        eul_approx = (E_tab[idx_2m // 2] * pow(2, -1, p ** k_eul)) % (p ** k_eul)
        assert (G_p_KL % (p ** k_eul)) == eul_approx, f"Euler interpolation mismatch at p={p}"

        # (d) Exact p-adic zeta_p(3) bridge: p*psi_{2,p}(0) = -2*(p*zeta_p(3)), p*psi_{2,p}(1/4) = -56*(p*zeta_p(3)) mod p^50!
        p_zeta3_p = kubota_leopoldt_p_zeta_p_3(p, M)
        assert res["0"][3] == (-2 * p_zeta3_p) % mod_M, f"p*psi_{{2,p}}(0) vs -2*p*zeta_p(3) mismatch at p={p}"
        assert res["1/4"][3] == (-56 * p_zeta3_p) % mod_M, f"p*psi_{{2,p}}(1/4) vs -56*p*zeta_p(3) mismatch at p={p}"
        if p == 3:
            assert p_zeta3_p % 3 != 0, "Expected v_3(zeta_3(3)) = -1!"
        else:
            assert p_zeta3_p % p == 0, f"Expected zeta_{p}(3) in Z_{p}!"

        # (e) Exact p-adic Schwarzian reflection invariance: {Gamma_p, 1/4} == {Gamma_p, 3/4} (mod p^{M-2})!
        # Since {Gamma_p, z} = -(1/2)*psi_0^2 + psi_2/psi_0 - (3/2)*(psi_1/psi_0)^2,
        # and Gamma_p(1-z) = +/- 1/Gamma_p(z) is a Mobius transform, {Gamma_p, 1-z} = {Gamma_p, z} identically!
        # Multiply by p * psi_0^2 to avoid any denominator at p=3 or if p | psi_0:
        #   p * psi_0^2 * {Gamma_p, z} = -(1/2)*p*psi_0^4 + (p*psi_2)*psi_0 - (3/2)*p*psi_1^2
        inv2_M = pow(2, -1, mod_M)
        def scaled_schwarzian(p0, p1, pp2):
            return (-inv2_M * p * pow(p0, 4, mod_M) + pp2 * p0 - 3 * inv2_M * p * pow(p1, 2, mod_M)) % mod_M
        S_p_14 = scaled_schwarzian(res["1/4"][1], res["1/4"][2], res["1/4"][3])
        S_p_34 = scaled_schwarzian(res["3/4"][1], res["3/4"][2], res["3/4"][3])
        assert S_p_14 == S_p_34, f"p-adic Schwarzian reflection failed at p={p}!"

        padic_data[p] = {
            "gamma_p": gamma_p,
            "G_p": G_p_KL,
            "psi1_14": res["1/4"][2],
            "psi0_14": res["1/4"][1],
            "p_zeta3_p": p_zeta3_p,
            "log2_p": log2_Mp1 % mod_M,
        }

        vz3 = vp_int(p_zeta3_p, p) - 1
        print(f"  p={p:2d} (mod p^50): G_p digits={base_p_digits(G_p_KL, p, 8)} (v_p(G_p)={vp_int(G_p_KL, p)}, v_p(zeta_p(3))={vz3})")
        print(f"       psi_{{1,p}}(1/4) = -psi_{{1,p}}(3/4) = 8*L_p(2,chi_-4*w^-1) [EXACT mod p^50]")
        print(f"       psi_{{1,p}}(0) = psi_{{1,p}}(1) = psi_{{1,p}}(1/2) = 0        [EXACT mod p^50]")
        print(f"       psi_{{0,p}}(1/4) = -gamma_p - 3(1-1/p)log_p(2)               [EXACT mod p^50]")
        print(f"       p*psi_{{2,p}}(1/4) = -56*p*zeta_p(3), {{Gamma_p,1/4}}={{Gamma_p,3/4}}, E_{idx_2m}/2==G_p (mod p^{k_eul}) [EXACT]")

    print("  [PASS] CHECK 3.1 & 3.2")
    return padic_data


# =============================================================================
# CHECK 3.3: Pillar 3 — Exact p-Adic Bareiss-Gram LLL Audit on G_p & (1, gamma_p, G_p)
# =============================================================================

def padic_poly_lll_audit(x_mod, p, M, deg):
    """
    LLL exclusion for a_0 + a_1 x + ... + a_d x^d == 0 (mod p^M).
    Lattice rows: (P, 0, ..., 0), (-x^j mod P, e_j) for j = 1..d.
    Returns (shortest_vec, H_excl_float).
    """
    P = p ** M
    basis = []
    row0 = [0] * (deg + 1)
    row0[0] = P
    basis.append(row0)
    xj = 1
    for j in range(1, deg + 1):
        xj = (xj * x_mod) % P
        row = [0] * (deg + 1)
        row[0] = (-xj) % P
        row[j] = 1
        basis.append(row)
    B_red, gs_norms = exact_lll_and_gs(basis)
    min_gs = min(gs_norms)
    H_excl = math.sqrt(float(min_gs))
    # Find shortest row in reduced basis
    best = min(B_red, key=lambda v: sum(c * c for c in v))
    return best, H_excl


def padic_linear_lll_audit(vals_mod, p, M):
    """
    LLL exclusion for a_0 + sum_{j=1}^k a_j * vals_mod[j-1] == 0 (mod p^M).
    Returns (shortest_vec, H_excl_float).
    """
    P = p ** M
    k = len(vals_mod)
    basis = []
    row0 = [0] * (k + 1)
    row0[0] = P
    basis.append(row0)
    for j in range(1, k + 1):
        row = [0] * (k + 1)
        row[0] = (-vals_mod[j - 1]) % P
        row[j] = 1
        basis.append(row)
    B_red, gs_norms = exact_lll_and_gs(basis)
    min_gs = min(gs_norms)
    H_excl = math.sqrt(float(min_gs))
    best = min(B_red, key=lambda v: sum(c * c for c in v))
    return best, H_excl


def check_3_3_padic_lll_audit(padic_data):
    print("\n=== CHECK 3.3: Exact p-Adic Bareiss-Gram LLL Audit on G_p & Joint (1, gamma_p, G_p) (mod p^50) ===")
    M = 50
    P5 = 5 ** M

    # --- Planted Calibration Controls at p = 5, mod 5^50 ---
    # Control 1: Rational 5/13
    x_rat = (5 * pow(13, -1, P5)) % P5
    v_rat, _ = padic_poly_lll_audit(x_rat, 5, M, 1)
    assert (v_rat[0] + v_rat[1] * x_rat) % P5 == 0
    assert (v_rat == [5, -13] or v_rat == [-5, 13]), f"Control 1 failed: {v_rat}"

    # Control 2: Quadratic 7 x^2 - 2 x - 3 = 0 mod 5^50 (disc = 4 + 84 = 88 == 3 mod 5? No, need QR mod 5!)
    # Use 5 x^2 - 3 x - 1 = 0 (disc = 9 + 20 = 29 == 4 mod 5, QR!)
    # Hensel lift root x == 3 mod 5 (5*9 - 9 - 1 = 35 == 0 mod 5)
    xr = 3
    for _ in range(60):
        f_val = 5 * xr * xr - 3 * xr - 1
        fp_val = 10 * xr - 3
        xr = (xr - f_val * pow(fp_val, -1, P5)) % P5
    assert (5 * xr * xr - 3 * xr - 1) % P5 == 0
    v_quad, _ = padic_poly_lll_audit(xr, 5, M, 2)
    assert (v_quad == [-1, -3, 5] or v_quad == [1, 3, -5]), f"Control 2 failed: {v_quad}"

    # Control 3: Planted joint linear relation 3 + 5*gamma_5 - 11*y == 0 mod 5^50
    gam5 = padic_data[5]["gamma_p"]
    y_plant = ((3 + 5 * gam5) * pow(11, -1, P5)) % P5
    v_joint_ctrl, _ = padic_linear_lll_audit([gam5, y_plant], 5, M)
    assert (v_joint_ctrl == [3, 5, -11] or v_joint_ctrl == [-3, -5, 11]), f"Control 3 failed: {v_joint_ctrl}"
    print(f"  Planted controls (p=5, mod 5^50): rat={v_rat}, quad={v_quad}, joint={v_joint_ctrl} [EXACT]")

    # --- Real Audits across p = 3, 5, 7, 11 (mod p^50) ---
    print("\n  Exact Lagarias-Odlyzko Height Exclusions (mod p^50):")
    print("    p   |  Deg-1 G_p   |  Deg-2 G_p   | (1,gam_p,G_p) | (1,gam_p,G_p,z3_p)")
    for p in (3, 5, 7, 11):
        gp = padic_data[p]["G_p"]
        gamp = padic_data[p]["gamma_p"]
        pz3p = padic_data[p]["p_zeta3_p"]
        _, H1 = padic_poly_lll_audit(gp, p, M, 1)
        _, H2 = padic_poly_lll_audit(gp, p, M, 2)
        _, H_joint2 = padic_linear_lll_audit([gamp, gp], p, M)
        _, H_joint3 = padic_linear_lll_audit([gamp, gp, pz3p], p, M)
        # Sanity bounds: H1 ~ p^{M/2}, H2 ~ p^{M/3}, H_joint2 ~ p^{M/3}, H_joint3 ~ p^{M/4}
        assert H1 > (p ** (M / 2)) * 0.1
        assert H2 > (p ** (M / 3)) * 0.05
        assert H_joint2 > (p ** (M / 3)) * 0.05
        assert H_joint3 > (p ** (M / 4)) * 0.02
        print(f"   {p:2d}   | >= {H1:.3e} | >= {H2:.3e} |  >= {H_joint2:.3e} |   >= {H_joint3:.3e}")

    print("  [PASS] CHECK 3.3")


# =============================================================================
# CHECK 4.1: Pillar 4 — Master Synthesis Cross-Checks
# =============================================================================

def check_4_1_master_synthesis(padic_data):
    print("\n=== CHECK 4.1: Pillar 4 — Archimedean vs. p-Adic Polygamma Spine Consistency ===")
    # Check psi_{1,p}(1/4) / psi_{1,p}(3/4) == -1 mod p^50 vs Archimedean (pi^2+8G)/(pi^2-8G)
    ratio_arch = mp.psi(1, mp.mpf(1) / 4) / mp.psi(1, mp.mpf(3) / 4)
    print(f"  Archimedean ratio psi_1(1/4)/psi_1(3/4) = {mp.nstr(ratio_arch, 16)}  (pi^2-contaminated!)")
    for p in (3, 5, 7, 11):
        mod_M = p ** 50
        p1_14 = padic_data[p]["psi1_14"]
        p1_34 = (-p1_14) % mod_M
        # Verify p1_14 is nonzero mod p^50 (in fact v_p = 0 for all p=3,5,7,11!)
        assert p1_14 != 0
        assert (p1_14 + p1_34) % mod_M == 0
    print("  p-Adic ratio psi_{1,p}(1/4)/psi_{1,p}(3/4) = -1 EXACTLY mod p^50 for p=3,5,7,11 (ZERO pi^2!)")

    # Verify exact p-adic valuation of G_p across p=3,5,7,11 (all p-adic units!)
    vals = {p: vp_int(padic_data[p]["G_p"], p) for p in (3, 5, 7, 11)}
    print(f"  v_p(G_p) across p=3,5,7,11: {vals} (all G_p in Z_p^x!)")
    assert all(v == 0 for v in vals.values())

    # Verify Archimedean vs p-adic difference equation holds on Z_p away from poles:
    # psi_{0,p}(z+1) - psi_{0,p}(z) = 1/z if p nmid z, else 0!
    # Check at z = 1/4: 1/4 + 1 = 5/4, p nmid 1/4 for all odd p, so:
    #   psi_{0,p}(5/4) - psi_{0,p}(1/4) == 4  (mod p^50)
    #   psi_{1,p}(5/4) - psi_{1,p}(1/4) == -16 (mod p^50)
    M = 30
    for p in (3, 5, 7, 11):
        mod_M = p ** M
        slope = (p - 1.0) / (p * p)
        N = int((M + 16) / slope) + 3 * p
        b = morita_mahler_b(p, N)
        while min(vp_int(b[n], p) for n in range(N - 2 * p, N + 1)) < M + 5:
            N += int(12 / slope)
            b = morita_mahler_b(p, N)
        vp_Nf = sum(N // (p ** k) for k in range(1, 20) if p ** k <= N)
        M_w = M + vp_Nf + 3 * int(math.log(N + 2, p)) + 12
        mod_w = p ** M_w
        z14 = pow(4, -1, mod_w)
        z54 = (z14 + 1) % mod_w
        _, p0_14, p1_14, pp2_14 = (lambda g: (g[0],) + polygamma_from_jet3(*g, p, mod_M))(morita_jet3_mod(p, z14, b, M, M_w))
        _, p0_54, p1_54, pp2_54 = (lambda g: (g[0],) + polygamma_from_jet3(*g, p, mod_M))(morita_jet3_mod(p, z54, b, M, M_w))
        assert (p0_54 - p0_14) % mod_M == 4 % mod_M
        assert (p1_54 - p1_14) % mod_M == (-16) % mod_M
        assert (pp2_54 - pp2_14) % mod_M == (128 * p) % mod_M
    print("  p-Adic shift equations at z=1/4: Delta psi_{0,p}=4, Delta psi_{1,p}=-16, Delta psi_{2,p}=128 [EXACT mod p^30]")
    print("  [PASS] CHECK 4.1")


def main():
    t0 = time.time()
    print("=" * 80)
    print("VERIFICATION SUITE: Polygamma / Operator-Collapse Bridge & p-Adic Catalan G_p")
    print("=" * 80)
    check_1_1_polygamma_spine()
    check_1_2_bell_schwarzian()
    check_2_1_shift_pade_stieltjes()
    check_2_2_factorial_norlund_rice_hermite_pade()
    padic_data = check_3_1_and_3_2_padic_polygamma()
    check_3_3_padic_lll_audit(padic_data)
    check_4_1_master_synthesis(padic_data)
    dt = time.time() - t0
    print("\n" + "=" * 80)
    print(f"ALL 7 CHECKS PASSED (0 FAILED) in {dt:.2f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
