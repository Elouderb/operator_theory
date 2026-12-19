"""
Comprehensive symbolic & high-precision verification for:
    theorems/primes_5d.md

Strict CPU thread cap (<= 4 threads) enforced via environment before imports.
Verifies:
  Part I   - Riemann zeta(z), Dirichlet L(z, chi), completed xi(z) as infinite
             s = -1 Strip-1 A_{-1,q}^{zero}-folds & explicit-formula fold-log duality.
  Part II  - Exact prime-detecting criteria inside 5D:
             (II.1) Strip-2 AKS/Frobenius polynomial primality (n = 2..100) +
                    Strip-1 polynomial & group Wilson primality;
             (II.2) Negative-s Kummer prime sieve (exact FGL valuations + full census
                    across all 1,229 primes p <= 10,000);
             (II.3) Supersingular & CM prime filtration via A_p, B_p, P_p mod p
                    across ALL 44 primes 5 <= p <= 200.
  Part III - Prime counting pi(n), p_n, primorial p_n# (exact Borel-k order/type
             jump (0, 0, 1) & exact overtake of n^n), cutoff primorial e^{theta(n)},
             Mertens Genus-1 prime fold e^{M_0 - gamma}, and 5D analytic rank
             profiles r_zeta(x) & r_li(x) with exact Lambert-W pole crossings (50 dps).
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import time
import math
from fractions import Fraction
import mpmath as mp
import sympy as sp

t0_global = time.perf_counter()
mp.mp.dps = 80

PASS_COUNT = 0
def check(cond, msg):
    global PASS_COUNT
    if not cond:
        raise AssertionError(f"FAILED: {msg}")
    PASS_COUNT += 1


def sieve_primes(limit):
    is_p = bytearray(b"\x01") * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if is_p[i]]


def fold_minus1_zero(terms, q):
    """Associative s = -1 zero-centered Strip-1 fold: u (+) v = u + v + q*u*v."""
    acc = mp.mpf(0)
    for u in terms:
        acc = acc + u + q * acc * u
    return acc


def vp_int(n, p):
    if n == 0:
        return math.inf
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def vp_frac(fr, p):
    if fr == 0:
        return math.inf
    return vp_int(fr.numerator, p) - vp_int(fr.denominator, p)


def mobius_table(N):
    mu = [1] * (N + 1)
    mu[0] = 0
    is_p = [True] * (N + 1)
    for p in range(2, N + 1):
        if is_p[p]:
            for m in range(p, N + 1, p):
                is_p[m] = False
                mu[m] = -mu[m]
            p2 = p * p
            for m in range(p2, N + 1, p2):
                mu[m] = 0
    return mu


# =============================================================================
# PART I: RIEMANN ZETA, DIRICHLET L, COMPLETED XI AS s = -1 STRIP-1 FOLDS
# =============================================================================
print("=" * 78)
print("PART I: RIEMANN ZETA, DIRICHLET L, AND COMPLETED XI AS s = -1 FOLDS")
print("=" * 78)

primes_10000 = sieve_primes(10000)
primes_5000 = [p for p in primes_10000 if p <= 5000]
primes_2000 = [p for p in primes_10000 if p <= 2000]
primes_1000 = [p for p in primes_10000 if p <= 1000]
primes_100 = [p for p in primes_10000 if p <= 100]

q_test = mp.mpf("0.37")

# I.1 Exact finite-prime fold homomorphism & Strip-1 group inverse at z = 2, 3, 4
print("\n[I.1] Exact finite-prime s = -1 Strip-1 fold homomorphism & inverse law:")
for z_val in (2, 3, 4):
    z = mp.mpf(z_val)
    u_terms = [-mp.power(p, -z) / q_test for p in primes_100]
    v_terms = [1 / (q_test * (mp.power(p, z) - 1)) for p in primes_100]
    U_fin = fold_minus1_zero(u_terms, q_test)
    V_fin = fold_minus1_zero(v_terms, q_test)
    prod_inv = mp.fprod([1 - mp.power(p, -z) for p in primes_100])
    err_u = abs((1 + q_test * U_fin) - prod_inv)
    err_v = abs((1 + q_test * V_fin) - 1 / prod_inv)
    # Strip-1 group inverse: U_fin (+) V_fin = 0
    err_grp = abs(U_fin + V_fin + q_test * U_fin * V_fin)
    print(f"  z={z_val} (p<=100): err(1+qU - prod)={mp.nstr(err_u, 4)}, "
          f"err(1+qV - prod^-1)={mp.nstr(err_v, 4)}, err(U(+)V)={mp.nstr(err_grp, 4)}")
    check(err_u < mp.mpf("1e-50"), f"I.1 U-fold z={z_val}")
    check(err_v < mp.mpf("1e-50"), f"I.1 V-fold z={z_val}")
    check(err_grp < mp.mpf("1e-50"), f"I.1 group inverse z={z_val}")

# I.2 Infinite Euler prime fold convergence at z = 2, 3, 4 + 45-digit raw match at z = 12, 15, 20
print("\n[I.2] Infinite Euler fold vs zeta(z) (tail convergence at z=2,3,4 & 45-dps at z=12,15,20):")
for z_val in (2, 3, 4):
    z = mp.mpf(z_val)
    z_exact = mp.zeta(z)
    prev_rel = mp.mpf(1)
    for P_cut, plist in ((100, primes_100), (1000, primes_1000), (10000, primes_10000)):
        V_p = fold_minus1_zero([1 / (q_test * (mp.power(p, z) - 1)) for p in plist], q_test)
        approx = 1 + q_test * V_p
        rel_err = abs(approx - z_exact) / z_exact
        pnt_tail = mp.power(P_cut, 1 - z) / ((z - 1) * mp.log(P_cut))
        ratio = rel_err / pnt_tail
        if P_cut == 10000:
            print(f"  z={z_val}, P={P_cut}: rel_err={mp.nstr(rel_err, 6)}, "
                  f"PNT_tail={mp.nstr(pnt_tail, 6)}, ratio={mp.nstr(ratio, 5)}")
        check(rel_err < prev_rel, f"I.2 monotone convergence z={z_val} P={P_cut}")
        prev_rel = rel_err
    check(mp.mpf("0.7") < ratio < mp.mpf("1.3"), f"I.2 PNT tail match z={z_val}")

for z_val in (12, 15, 20):
    z = mp.mpf(z_val)
    plist = primes_5000 if z_val == 12 else primes_2000
    V_p = fold_minus1_zero([1 / (q_test * (mp.power(p, z) - 1)) for p in plist], q_test)
    U_p = fold_minus1_zero([-mp.power(p, -z) / q_test for p in plist], q_test)
    err_zeta = abs((1 + q_test * V_p) - mp.zeta(z))
    err_inv = abs((1 + q_test * U_p) - 1 / mp.zeta(z))
    print(f"  z={z_val} (raw P<={plist[-1]}): |1+qV - zeta(z)|={mp.nstr(err_zeta, 5)}, "
          f"|1+qU - 1/zeta(z)|={mp.nstr(err_inv, 5)}")
    thresh = mp.mpf("1e-42") if z_val == 12 else mp.mpf("1e-46")
    check(err_zeta < thresh and err_inv < thresh, f"I.2 high-z raw 42+ dps z={z_val}")

# I.3 Dirichlet L(z, chi_4) Euler fold (chi_4(p) = +1 if p=1 mod 4, -1 if p=3 mod 4, 0 if p=2)
print("\n[I.3] Dirichlet L(z, chi_4) Euler s = -1 fold:")
def chi4(p):
    if p == 2:
        return 0
    return 1 if p % 4 == 1 else -1

def L_chi4_exact(z):
    # L(z, chi_4) = 4^{-z} (zeta(z, 1/4) - zeta(z, 3/4))
    return mp.power(4, -z) * (mp.zeta(z, mp.mpf(1) / 4) - mp.zeta(z, mp.mpf(3) / 4))

check(abs(L_chi4_exact(2) - mp.catalan) < mp.mpf("1e-50"), "I.3 L(2, chi_4) = Catalan")
check(abs(L_chi4_exact(3) - mp.pi ** 3 / 32) < mp.mpf("1e-50"), "I.3 L(3, chi_4) = pi^3/32")

for z_val in (2, 3, 12, 15):
    z = mp.mpf(z_val)
    plist = primes_5000 if z_val >= 12 else primes_10000
    u_chi = [-chi4(p) * mp.power(p, -z) / q_test for p in plist if p != 2]
    v_chi = [chi4(p) / (q_test * (mp.power(p, z) - chi4(p))) for p in plist if p != 2]
    U_c = fold_minus1_zero(u_chi, q_test)
    V_c = fold_minus1_zero(v_chi, q_test)
    L_ex = L_chi4_exact(z)
    err_L = abs((1 + q_test * V_c) - L_ex)
    err_grp = abs(U_c + V_c + q_test * U_c * V_c)
    print(f"  L({z_val}, chi_4): exact={mp.nstr(L_ex, 16)}, |1+qV - L|={mp.nstr(err_L, 5)}, "
          f"|U(+)V|={mp.nstr(err_grp, 4)}")
    check(err_grp < mp.mpf("1e-50"), f"I.3 chi_4 group inverse z={z_val}")
    if z_val >= 12:
        check(err_L < mp.mpf("1e-42"), f"I.3 chi_4 42+ dps z={z_val}")
    else:
        check(err_L < mp.mpf("1e-4"), f"I.3 chi_4 convergence z={z_val}")

# I.4 Completed Riemann xi(z) as infinite Hadamard A_{-1,q}^{zero}-fold (first 50 zeros)
print("\n[I.4] Completed Riemann xi(z) Hadamard A_{-1,q}^{zero}-fold (first 50 zetazeros):")
def xi_exact(z):
    # xi(z) = (1/2) z (z - 1) pi^{-z/2} Gamma(z/2) zeta(z) = (z - 1) pi^{-z/2} Gamma(1 + z/2) zeta(z)
    if z == 0 or z == 1:
        return mp.mpf("0.5")
    return (z - 1) * mp.power(mp.pi, -z / 2) * mp.gamma(1 + z / 2) * mp.zeta(z)

# Exact B_0 = xi'(0)/xi(0) = -gamma/2 - 1 + (1/2) ln(4 pi)
B0_exact = -mp.euler / 2 - 1 + mp.log(4 * mp.pi) / 2
# Independent Cauchy derivative check of xi'(0)/xi(0)
r_cauchy = mp.mpf("0.2")
N_c = 64
xi_prime_0 = mp.fsum([xi_exact(r_cauchy * mp.expj(2 * mp.pi * k / N_c))
                      * mp.expj(-2 * mp.pi * k / N_c) for k in range(N_c)]) / (N_c * r_cauchy)
err_B0 = abs(xi_prime_0 / xi_exact(0) - B0_exact)
print(f"  B_0 = xi'(0)/xi(0) = {mp.nstr(B0_exact, 25)}, Cauchy err = {mp.nstr(err_B0, 5)}")
check(err_B0 < mp.mpf("1e-48"), "I.4 B_0 = xi'(0)/xi(0) to 48 dps")

# Compute first 50 nontrivial zeros rho_k = 1/2 + i * gamma_k
N_zeros = 50
zeros_50 = [mp.zetazero(k) for k in range(1, N_zeros + 1)]
rho_prod_inv_sum = mp.fsum([1 / (rho * (1 - rho)) for rho in zeros_50])
check(abs(mp.im(rho_prod_inv_sum)) < mp.mpf("1e-50"), "I.4 rho(1-rho) sum is real")
rho_prod_inv_sum = mp.re(rho_prod_inv_sum)
# Recall sum_{Im rho > 0} 1/(rho(1-rho)) = -B_0 exactly!
tail_S1 = (-B0_exact) - rho_prod_inv_sum
print(f"  First 50 zeros: gamma_1={mp.nstr(zeros_50[0].imag, 12)}, gamma_50={mp.nstr(zeros_50[-1].imag, 12)}")
print(f"  -B_0 = {mp.nstr(-B0_exact, 15)}, sum_{{k<=50}} 1/(rho(1-rho)) = {mp.nstr(rho_prod_inv_sum, 15)}, "
      f"tail S1 = {mp.nstr(tail_S1, 8)}")
check(tail_S1 > 0 and tail_S1 < mp.mpf("0.005"), "I.4 positive small Hadamard tail S1")

test_pts_xi = [
    ("1/2 (crit line)", mp.mpf("0.5")),
    ("1/2 + 2i (crit)", mp.mpc("0.5", "2.0")),
    ("1/2 + 5i (crit)", mp.mpc("0.5", "5.0")),
    ("2 (real)", mp.mpf("2.0")),
    ("3 (real)", mp.mpf("3.0")),
    ("4 (real)", mp.mpf("4.0")),
]
for label, z in test_pts_xi:
    w_terms = [-z * (1 - z) / (q_test * rho * (1 - rho)) for rho in zeros_50]
    W_50 = fold_minus1_zero(w_terms, q_test)
    prod_50 = mp.fprod([1 - z * (1 - z) / (rho * (1 - rho)) for rho in zeros_50])
    err_hom = abs((1 + q_test * W_50) - prod_50)
    check(err_hom < mp.mpf("1e-48"), f"I.4 50-zero fold homomorphism at {label}")

    xi_50_raw = mp.mpf("0.5") * (1 + q_test * W_50)
    xi_50_comp = xi_50_raw * mp.exp(-z * (1 - z) * tail_S1)
    xi_ex = xi_exact(z)
    rel_raw = abs(xi_50_raw - xi_ex) / abs(xi_ex)
    rel_comp = abs(xi_50_comp - xi_ex) / abs(xi_ex)
    print(f"  z={label:16s}: rel_raw(50)={mp.nstr(rel_raw, 5)}, "
          f"rel_tail_comp(50)={mp.nstr(rel_comp, 5)}, hom_err={mp.nstr(err_hom, 4)}")
    check(rel_comp < rel_raw * mp.mpf("0.05"), f"I.4 tail compensation sharp improvement at {label}")

# I.5 Fold-Logarithm Explicit Formula Duality
print("\n[I.5] Explicit Formula as s = -1 Fold-Logarithm Duality:")
# Exact group relation U_zero(z) = U_arch(z) (+) U_prime(z)
for z in (mp.mpf(2), mp.mpf(3), mp.mpf(4), mp.mpc(2, 1)):
    U_zero = (2 * xi_exact(z) - 1) / q_test
    U_prime = (mp.zeta(z) - 1) / q_test
    arch_fac = 2 * (z - 1) * mp.power(mp.pi, -z / 2) * mp.gamma(1 + z / 2)
    U_arch = (arch_fac - 1) / q_test
    err_bridge = abs(U_zero - (U_arch + U_prime + q_test * U_arch * U_prime))
    check(err_bridge < mp.mpf("1e-48"), f"I.5 U_zero = U_arch (+) U_prime at z={z}")

# Von Mangoldt Dirichlet series vs -zeta'(z)/zeta(z) at z = 15 (45+ dps) and explicit formula at z = 2, 3, 4
z15 = mp.mpf(15)
vm_sum_15 = mp.mpf(0)
for p in primes_2000:
    lp = mp.log(p)
    pk = mp.mpf(p)
    while pk <= 2000:
        vm_sum_15 += lp * mp.power(pk, -z15)
        pk *= p
exact_ld_15 = -mp.zeta(z15, derivative=1) / mp.zeta(z15)
err_vm_15 = abs(vm_sum_15 - exact_ld_15)
print(f"  z=15: |sum Lambda(n)n^-z - (-zeta'/zeta)| = {mp.nstr(err_vm_15, 5)}")
check(err_vm_15 < mp.mpf("1e-45"), "I.5 von Mangoldt series at z=15 to 45 dps")

for z_val in (2, 3, 4):
    z = mp.mpf(z_val)
    lhs = -mp.zeta(z, derivative=1) / mp.zeta(z)
    # Using exact 50 zeros + exact S1 tail: 1/(z-rho) + 1/(z-(1-rho)) = (2z-1)/((z-rho)(z-1+rho))
    # Note: (2z-1)/(z(z-1) + rho(1-rho)) = (2z-1)/(rho(1-rho)) * 1/(1 + z(z-1)/(rho(1-rho)))
    zero_sum_50 = mp.fsum([1 / (z - rho) + 1 / (z - (1 - rho)) for rho in zeros_50])
    zero_sum_comp = zero_sum_50 + (2 * z - 1) * tail_S1
    rhs_raw = 1 / (z - 1) - zero_sum_50 + mp.digamma(1 + z / 2) / 2 - mp.log(mp.pi) / 2
    rhs_comp = 1 / (z - 1) - zero_sum_comp + mp.digamma(1 + z / 2) / 2 - mp.log(mp.pi) / 2
    print(f"  Explicit formula z={z_val}: lhs={mp.nstr(lhs, 14)}, "
          f"|err_raw(50)|={mp.nstr(abs(lhs - rhs_raw), 5)}, "
          f"|err_comp(50)|={mp.nstr(abs(lhs - rhs_comp), 5)}")
    check(abs(lhs - rhs_comp) < mp.mpf("1e-5"), f"I.5 explicit formula z={z_val}")


# =============================================================================
# PART II: EXACT PRIME-DETECTING CRITERIA INSIDE 5D
# =============================================================================
print("\n" + "=" * 78)
print("PART II: EXACT PRIME-DETECTING CRITERIA INSIDE 5D")
print("=" * 78)

# II.1a AKS / Frobenius Strip-2 polynomial primality: M_{-1,q}^{zero}(u, n) = sum_{k=1}^n C(n,k) q^{k-1} u^k
print("\n[II.1a] Strip-2 AKS/Frobenius polynomial primality for ALL 2 <= n <= 100:")
primes_set_100 = set(primes_100)
n_primes_ok = 0
n_comp_ok = 0
for n in range(2, 101):
    # M_{-1,q}^{zero}(u, n) == q^{n-1} u^n mod n Z[q, u] iff n | C(n, k) for all 1 <= k <= n - 1
    passes_aks = all(math.comb(n, k) % n == 0 for k in range(1, n))
    is_p = (n in primes_set_100)
    check(passes_aks == is_p, f"II.1a AKS Strip-2 primality n={n}")
    if is_p:
        n_primes_ok += 1
    else:
        n_comp_ok += 1
        # Verify exact composite defect: for smallest prime factor p, v_p(C(n, p)) = v_p(n) - 1
        p_min = next(p for p in primes_100 if n % p == 0)
        check(vp_int(math.comb(n, p_min), p_min) == vp_int(n, p_min) - 1,
              f"II.1a composite defect n={n}, p={p_min}")

print(f"  Verified ALL 99 integers n in [2, 100]: {n_primes_ok} primes PASS, "
      f"{n_comp_ok} composites FAIL with exact defect v_p(C(n,p)) = v_p(n) - 1!")

# Verify exact SymPy identity M_{-1,q}^{zero}(u, n) = sum_{k=1}^n C(n, k) q^{k-1} u^k for n = 2..12
q_sym, u_sym = sp.symbols("q u")
for n in range(2, 13):
    lhs_sym = sp.expand(((1 + q_sym * u_sym) ** n - 1) / q_sym)
    rhs_sym = sum(math.comb(n, k) * q_sym ** (k - 1) * u_sym ** k for k in range(1, n + 1))
    check(sp.expand(lhs_sym - rhs_sym) == 0, f"II.1a SymPy M_{{-1,q}}^{{zero}}(u, {n})")
print("  Exact SymPy polynomial identity M_{-1,q}^{zero}(u, n) == sum C(n,k) q^{k-1} u^k verified for n = 2..12!")

# II.1b Strip-1 Polynomial Wilson & Group Wilson Primality
print("\n[II.1b] Strip-1 Polynomial Wilson (n <= 40) & Group Wilson (n <= 100):")
for n in range(2, 41):
    # Compute W_full(q) = fold_{a=1..n-1} a mod n in Z[q]
    # Note 1 + q W_full(q) = prod_{a=1}^{n-1} (1 + q a)
    coeffs = [1]  # polynomial in q mod n
    for a in range(1, n):
        new_c = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            new_c[i] = (new_c[i] + c) % n
            new_c[i + 1] = (new_c[i + 1] + c * a) % n
        coeffs = new_c
    # W_full(q) has coefficients coeffs[1:] (degree n - 2)
    # Check W_full(q) == -q^{n-2} mod n <=> coeffs[1..n-2] == 0 and coeffs[n-1] == n - 1
    passes_poly_wilson = (all(c == 0 for c in coeffs[1:-1]) and coeffs[-1] == n - 1)
    check(passes_poly_wilson == (n in primes_set_100), f"II.1b poly Wilson n={n}")

# Group Wilson over (Z/nZ) \ {-q^{-1}} for ALL n <= 100 and ALL q in (Z/nZ)^*
gw_checks = 0
for n in range(2, 101):
    is_p = (n in primes_set_100)
    for q_int in range(1, n):
        if math.gcd(q_int, n) != 1:
            continue
        q_inv = pow(q_int, -1, n)
        excl = (-q_inv) % n
        acc = 0
        for a in range(n):
            if a == excl:
                continue
            acc = (acc + a + q_int * acc * a) % n
        target = (-2 * q_inv) % n
        check((acc == target) == is_p, f"II.1b group Wilson n={n}, q={q_int}")
        gw_checks += 1
print(f"  Polynomial Wilson verified for ALL 2 <= n <= 40; "
      f"Group Wilson verified across {gw_checks} (n, q) pairs for 2 <= n <= 100!")

# II.2 Negative-s Kummer Prime Sieve (exact FGL valuation + census up to p = 10,000)
print("\n[II.2] Negative-s Kummer Prime Sieve (exact FGL valuations + census p <= 10,000):")
def fgl_kummer_is_zp_integral_deg(m, p, max_deg):
    """Exact Fraction check of F_v(X, Y) = l_v^{-1}(l_v(X) + l_v(Y)) for c_q = 1 up to max_deg."""
    # l_v(v) = sum_{k>=0, mk+1 <= max_deg} v^{mk+1} / (mk+1)
    # Check necessary & sufficient truncated Hazewinkel congruence at all n <= max_deg,
    # AND direct bivariate FGL coefficient check at degree rp when p != 1 mod m!
    # Build l_v coefficients a[n]/n
    l_coeffs = [Fraction(0)] * (max_deg + 1)
    for k in range(max_deg + 1):
        deg = m * k + 1
        if deg > max_deg:
            break
        l_coeffs[deg] = Fraction(1, deg)
    # Invert l_v(e(t)) = t via series inversion up to max_deg
    e_coeffs = [Fraction(0)] * (max_deg + 1)
    e_coeffs[1] = Fraction(1)
    # Compute powers of e incrementally
    for n in range(2, max_deg + 1):
        # Need [t^n] sum_{d=2}^n l_coeffs[d] * e(t)^d = -e_coeffs[n]
        # Only compute d with l_coeffs[d] != 0
        # Simple polynomial power truncation
        s = Fraction(0)
        for d in range(2, n + 1):
            if l_coeffs[d] == 0:
                continue
            # [t^n] e(t)^d using e[1..n-1]
            # DP for polynomial power up to n
            cur = [Fraction(0)] * (n + 1)
            cur[0] = Fraction(1)
            for _ in range(d):
                nxt = [Fraction(0)] * (n + 1)
                for i in range(n + 1):
                    if cur[i] == 0:
                        continue
                    for j in range(1, n - i + 1):
                        if e_coeffs[j] != 0:
                            nxt[i + j] += cur[i] * e_coeffs[j]
                cur = nxt
            s += l_coeffs[d] * cur[n]
        e_coeffs[n] = -s
    # Compute F_v(X, Y) = e(l_v(X) + l_v(Y)) at X = t, Y = t -> actually check ALL monomials X^i Y^j!
    # Compute bivariate polynomial U(X, Y) = l_v(X) + l_v(Y) and its powers up to total degree max_deg
    # Represented as dict (i, j) -> Fraction with i + j <= max_deg
    F = {}
    # Powers of U = l_v(X) + l_v(Y): U^k = sum_{r=0}^k C(k,r) l_v(X)^r l_v(Y)^{k-r}
    # Precompute 1D powers Lpow[r][deg] = [x^deg] l_v(x)^r
    Lpow = [[Fraction(0)] * (max_deg + 1) for _ in range(max_deg + 1)]
    Lpow[0][0] = Fraction(1)
    for r in range(1, max_deg + 1):
        for i in range(max_deg + 1):
            if Lpow[r - 1][i] == 0:
                continue
            for j in range(1, max_deg - i + 1):
                if l_coeffs[j] != 0:
                    Lpow[r][i + j] += Lpow[r - 1][i] * l_coeffs[j]
    min_vp = 0
    for k in range(1, max_deg + 1):
        ek = e_coeffs[k]
        if ek == 0:
            continue
        for r in range(k + 1):
            c_kr = ek * math.comb(k, r)
            for i in range(max_deg + 1):
                if Lpow[r][i] == 0:
                    continue
                for j in range(max_deg - i + 1):
                    if Lpow[k - r][j] == 0:
                        continue
                    key = (i, j)
                    F[key] = F.get(key, Fraction(0)) + c_kr * Lpow[r][i] * Lpow[k - r][j]
    for (i, j), val in F.items():
        v = vp_frac(val, p)
        if v < min_vp:
            min_vp = v
    return min_vp

kummer_checks = 0
for m in (2, 3, 4, 5):
    for p in (3, 5, 7, 11):
        if p % m == 0:
            continue
        if p % m == 1:
            max_deg = min(2 * p + 1, 17)
        else:
            r = pow(p, -1, m)
            max_deg = r * p
        if max_deg > 25:
            continue
        min_v = fgl_kummer_is_zp_integral_deg(m, p, max_deg)
        expected_int = (p % m == 1)
        check((min_v >= 0) == expected_int, f"II.2 exact FGL Kummer m={m}, p={p}, min_v={min_v}")
        kummer_checks += 1
print(f"  Exact Fraction bivariate FGL integrality verified for {kummer_checks} (m, p) pairs!")

# Full census across ALL 1,229 primes p <= 10,000
N_primes_10k = len(primes_10000)
check(N_primes_10k == 1229, "II.2 pi(10000) == 1229")

def totient(n):
    res = n
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            while tmp % d == 0:
                tmp //= d
            res -= res // d
        d += 1
    if tmp > 1:
        res -= res // tmp
    return res

sieve_sets = [
    ([2], "s=-2"),
    ([3], "s=-3"),
    ([4], "s=-4"),
    ([5], "s=-5"),
    ([6], "s=-6"),
    ([7], "s=-7"),
    ([8], "s=-8"),
    ([3, 4], "s in {-3,-4}"),
    ([4, 5], "s in {-4,-5}"),
    ([3, 4, 5], "s in {-3,-4,-5}"),
]
for S, label in sieve_sets:
    M = 1
    for m in S:
        M = math.lcm(M, m)
    # Simultaneous integrality across all m in S for p nmid M
    passed = [p for p in primes_10000 if all((p % m == 1) for m in S)]
    expected_set = [p for p in primes_10000 if p % M == 1]
    check(passed == expected_set, f"II.2 multi-slice sieve {label} == (p = 1 mod {M})")
    phi_M = totient(M)
    emp_dens = len(passed) / N_primes_10k
    th_dens = 1.0 / phi_M
    rel_diff = abs(emp_dens - th_dens) / th_dens
    print(f"  {label:16s} (M={M:2d}, phi={phi_M:2d}): count={len(passed):4d}/{N_primes_10k} "
          f"(emp={emp_dens:.5f} vs 1/phi={th_dens:.5f}, rel={rel_diff:.4f})")
    check(rel_diff < 0.08, f"II.2 Dirichlet density {label}")

# II.3 Supersingular & CM Prime Filtration via P(tau) mod p across ALL 44 primes 5 <= p <= 200
print("\n[II.3] Supersingular & CM Prime Filtration via A_p, B_p, P_p mod p (ALL 44 primes 5 <= p <= 200):")
primes_5_200 = [p for p in primes_1000 if 5 <= p <= 200]
check(len(primes_5_200) == 44, "II.3 exactly 44 primes in [5, 200]")

# Precompute integer q-series of E4, E6, Delta, P up to Nq = 30
Nq = 30
def sigma_k(n, k):
    s = 0
    for d in range(1, int(n ** 0.5) + 1):
        if n % d == 0:
            s += d ** k
            if d * d != n:
                s += (n // d) ** k
    return s

E4_q = [1] + [240 * sigma_k(n, 3) for n in range(1, Nq)]
E6_q = [1] + [-504 * sigma_k(n, 5) for n in range(1, Nq)]
P_q = [0] + [-1728 * (n * n) * sigma_k(n, 1) for n in range(1, Nq)]

def poly_mul_mod(a, b, p, trunc):
    res = [0] * trunc
    for i in range(min(len(a), trunc)):
        ai = a[i] % p
        if ai == 0:
            continue
        for j in range(min(len(b), trunc - i)):
            res[i + j] = (res[i + j] + ai * b[j]) % p
    return res

def poly_pow_mod(a, e, p, trunc):
    res = [0] * trunc
    res[0] = 1
    base = [x % p for x in a[:trunc]]
    while e > 0:
        if e & 1:
            res = poly_mul_mod(res, base, p, trunc)
        base = poly_mul_mod(base, base, p, trunc)
        e >>= 1
    return res

def solve_linear_mod(A, b, p):
    """Exact Gaussian elimination over F_p for square matrix A."""
    n = len(b)
    M = [row[:] + [b[i] % p] for i, row in enumerate(A)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] % p != 0), None)
        if piv is None:
            raise ValueError("Singular matrix mod p")
        M[col], M[piv] = M[piv], M[col]
        inv_p = pow(M[col][col], -1, p)
        M[col] = [(x * inv_p) % p for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][c] - fac * M[col][c]) % p for c in range(n + 1)]
    return [M[i][n] for i in range(n)]

# Polynomial arithmetic in F_p[E4, E6] represented as dict (a, b) -> coeff mod p
def mpoly_add(P1, P2, p):
    res = dict(P1)
    for k, v in P2.items():
        nv = (res.get(k, 0) + v) % p
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res

def mpoly_mul(P1, P2, p):
    res = {}
    for (a1, b1), v1 in P1.items():
        for (a2, b2), v2 in P2.items():
            key = (a1 + a2, b1 + b2)
            nv = (res.get(key, 0) + v1 * v2) % p
            if nv:
                res[key] = nv
            elif key in res:
                del res[key]
    return res

def mpoly_scale(P1, c, p):
    c %= p
    if c == 0:
        return {}
    return {k: (v * c) % p for k, v in P1.items() if (v * c) % p != 0}

def serre_deriv_mod(P1, p):
    """Serre derivative partial(E4) = -1/3 E6, partial(E6) = -1/2 E4^2."""
    inv3 = pow(3, -1, p)
    inv2 = pow(2, -1, p)
    c4 = (-inv3) % p
    c6 = (-inv2) % p
    res = {}
    for (a, b), v in P1.items():
        if a > 0:
            key = (a - 1, b + 1)
            nv = (res.get(key, 0) + v * a * c4) % p
            if nv:
                res[key] = nv
            elif key in res:
                del res[key]
        if b > 0:
            key = (a + 2, b - 1)
            nv = (res.get(key, 0) + v * b * c6) % p
            if nv:
                res[key] = nv
            elif key in res:
                del res[key]
    return res

def eval_mpoly_q(P1, p, trunc):
    res = [0] * trunc
    cache4 = {}
    cache6 = {}
    for (a, b), v in P1.items():
        if a not in cache4:
            cache4[a] = poly_pow_mod(E4_q, a, p, trunc)
        if b not in cache6:
            cache6[b] = poly_pow_mod(E6_q, b, p, trunc)
        term = poly_mul_mod(cache4[a], cache6[b], p, trunc)
        for i in range(trunc):
            res[i] = (res[i] + v * term[i]) % p
    return res

# Univariate F_p[t] helpers for t = E4^3 / E6^2 (note j = 1728 * t / (t - 1), or directly u = E4^3/Delta = j)
# Even cleaner: substitute E4^3 = j, E6^2 = j - 1728 (setting Delta = 1)!
def poly1_norm(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def poly1_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % p
    return poly1_norm(res, p)

def poly1_add(a, b, p):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] = (res[i] + a[i]) % p
    for i in range(len(b)):
        res[i] = (res[i] + b[i]) % p
    return poly1_norm(res, p)

def poly1_pow(a, e, p):
    res = [1]
    base = poly1_norm(a, p)
    while e > 0:
        if e & 1:
            res = poly1_mul(res, base, p)
        base = poly1_mul(base, base, p)
        e >>= 1
    return res

def poly1_mod(a, b, p):
    a = poly1_norm(a, p)
    b = poly1_norm(b, p)
    inv_lead = pow(b[-1], -1, p)
    db = len(b) - 1
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - 1 - db
        fac = (a[-1] * inv_lead) % p
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - fac * b[i]) % p
        a = poly1_norm(a, p)
    return a

def poly1_gcd(a, b, p):
    a = poly1_norm(a, p)
    b = poly1_norm(b, p)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, poly1_mod(a, b, p)
    if a[-1] != 0:
        inv_l = pow(a[-1], -1, p)
        a = [(x * inv_l) % p for x in a]
    return a

def poly1_deriv(a, p):
    if len(a) <= 1:
        return [0]
    return poly1_norm([(i * a[i]) % p for i in range(1, len(a))], p)

def poly1_eval(a, x, p):
    acc = 0
    for c in reversed(a):
        acc = (acc * x + c) % p
    return acc

def mpoly_to_j_poly(F, p):
    """
    Given homogeneous weight-w polynomial F(E4, E6), strip minimal powers E4^{d4} E6^{d6}
    so remaining exponents are (3r, 2s), then substitute E4^3 = j, E6^2 = j - 1728.
    Returns (d4_mod3, d6_mod2, j_poly).
    """
    # All monomials in F have same weight w = 4a + 6b => a mod 3 and b mod 2 are constant!
    # Wait: 4a + 6b = w => a = w/4 mod 3? Since 6b = 0 mod 3, 4a = a = w mod 3; 4a = 0 mod 2, so 6b = w mod 4 => b mod 2 is fixed!
    a0, b0 = next(iter(F.keys()))
    d4 = a0 % 3
    d6 = b0 % 2
    j_poly = [0]
    j_minus_1728 = [(-1728) % p, 1]
    j_var = [0, 1]
    for (a, b), v in F.items():
        check((a - d4) % 3 == 0 and (b - d6) % 2 == 0, "homogeneous parity")
        r = (a - d4) // 3
        s = (b - d6) // 2
        term = poly1_mul(poly1_pow(j_var, r, p), poly1_pow(j_minus_1728, s, p), p)
        term = [(v * c) % p for c in term]
        j_poly = poly1_add(j_poly, term, p)
    return d4, d6, poly1_norm(j_poly, p)

p3456_roots = []
p3456_ss = []
summary_ss_rows = []

for p in primes_5_200:
    w = p - 1
    # Basis of weight w = 4a + 6b: find all (a, b) >= 0 with 4a + 6b = w
    basis = []
    for b in range(0, w // 6 + 1):
        rem = w - 6 * b
        if rem % 4 == 0:
            basis.append((rem // 4, b))
    dim = len(basis)
    trunc = dim + 5
    # Build matrix of q-series columns up to q^{dim-1}
    cols = []
    for (a, b) in basis:
        qser = poly_mul_mod(poly_pow_mod(E4_q, a, p, trunc), poly_pow_mod(E6_q, b, p, trunc), p, trunc)
        cols.append(qser)
    A_mat = [[cols[c][r] for c in range(dim)] for r in range(dim)]
    rhs = [1] + [0] * (dim - 1)
    sol = solve_linear_mod(A_mat, rhs, p)
    A_p = {basis[i]: sol[i] for i in range(dim) if sol[i] != 0}

    # Verify A_p == 1 mod p up to q^{dim+4}
    Ap_q = eval_mpoly_q(A_p, p, trunc)
    check(Ap_q[0] == 1 and all(c == 0 for c in Ap_q[1:]), f"II.3 A_p == 1 mod p at p={p}")

    # Compute B_p = 12 * partial_{p-1}(A_p)
    B_p = mpoly_scale(serre_deriv_mod(A_p, p), 12, p)
    # Compute P_p = B_p^3 - 3 B_p E4 A_p^2 + 2 E6 A_p^3
    Bp2 = mpoly_mul(B_p, B_p, p)
    Bp3 = mpoly_mul(Bp2, B_p, p)
    Ap2 = mpoly_mul(A_p, A_p, p)
    Ap3 = mpoly_mul(Ap2, A_p, p)
    t2 = mpoly_scale(mpoly_mul(mpoly_mul(B_p, {(1, 0): 1}, p), Ap2, p), -3, p)
    t3 = mpoly_scale(mpoly_mul({(0, 1): 1}, Ap3, p), 2, p)
    P_p = mpoly_add(mpoly_add(Bp3, t2, p), t3, p)

    # Verify P_p == P(tau) mod p up to q^{dim+4}
    Pp_q = eval_mpoly_q(P_p, p, trunc)
    check(all(Pp_q[i] == P_q[i] % p for i in range(trunc)), f"II.3 P_p == P(tau) mod p at p={p}")

    # Convert A_p and P_p to j-polynomials!
    d4_A, d6_A, Aj = mpoly_to_j_poly(A_p, p)
    d4_P, d6_P, Pj = mpoly_to_j_poly(P_p, p)

    # Check Delta | P_p <=> P_p(E4=1, E6=1) == 0 <=> deg(Pj) < max possible (since Delta = 1728^-1(E4^3 - E6^2) = 1 in our normalization!)
    # Explicitly check P_p(1, 1) == 0 mod p!
    val_11 = sum(v for v in P_p.values()) % p
    check(val_11 == 0, f"II.3 Delta | P_p at p={p}")

    # Check CM supersingular criteria:
    # E_0 (j=0, E4=0) is SS iff E4 | A_p <=> d4_A > 0 or Aj(0) == 0
    j0_ss = (d4_A > 0) or (poly1_eval(Aj, 0, p) == 0)
    j1728_ss = (d6_A > 0) or (poly1_eval(Aj, 1728 % p, p) == 0)
    check(j0_ss == (p % 3 == 2), f"II.3 E_0 SS iff p=2 mod 3 at p={p}")
    check(j1728_ss == (p % 4 == 3), f"II.3 E_1 SS iff p=3 mod 4 at p={p}")

    # Check exact supersingular count: floor(p/12) + eps_p
    eps_p = {1: 0, 5: 1, 7: 1, 11: 2}[p % 12]
    # Note: d4_A in {0, 1}, d6_A in {0, 1} (for A_p, weight p-1 = 12k + 4*d4 + 6*d6)
    check(d4_A == (1 if p % 3 == 2 else 0), f"II.3 d4_A at p={p}")
    check(d6_A == (1 if p % 4 == 3 else 0), f"II.3 d6_A at p={p}")
    # Check separability of Aj and non-vanishing at 0, 1728
    check(poly1_eval(Aj, 0, p) != 0 and poly1_eval(Aj, 1728 % p, p) != 0, f"II.3 Aj(0), Aj(1728) != 0 at p={p}")
    g_sep = poly1_gcd(Aj, poly1_deriv(Aj, p), p)
    check(len(g_sep) == 1, f"II.3 Igusa separability of A_p at p={p}")
    ss_count = (len(Aj) - 1) + d4_A + d6_A
    check(ss_count == (p // 12) + eps_p, f"II.3 SS count == floor(p/12)+eps_p at p={p}")

    # Check universal supersingular non-vanishing of P_p:
    # 1. gcd(Aj, Pj) == 1
    g_AP = poly1_gcd(Aj, Pj, p)
    check(len(g_AP) == 1, f"II.3 gcd(Aj, Pj) == 1 at p={p}")
    # 2. If j=0 is SS (d4_A > 0), then P_p(0, E6) != 0 <=> d4_P == 0 and Pj(0) != 0
    if j0_ss:
        check(d4_P == 0 and poly1_eval(Pj, 0, p) != 0, f"II.3 P_p(j=0) != 0 when j=0 SS at p={p}")
    # 3. If j=1728 is SS (d6_A > 0), then P_p(E4, 0) != 0 <=> d6_P == 0 and Pj(1728) != 0
    if j1728_ss:
        check(d6_P == 0 and poly1_eval(Pj, 1728 % p, p) != 0, f"II.3 P_p(j=1728) != 0 when j=1728 SS at p={p}")

    # Track j = 3456 mod p
    j3456 = 3456 % p
    if poly1_eval(Aj, j3456, p) == 0:
        p3456_ss.append(p)
    if poly1_eval(Pj, j3456, p) == 0:
        p3456_roots.append(p)
    if p == 7:
        # Verify unique root of P_7 / Delta is j = 3456 = 5 mod 7!
        check(len(Pj) == 2 and d4_P == 0 and d6_P == 0 and poly1_eval(Pj, 5, 7) == 0,
              "II.3 p=7 unique root j=3456=5 mod 7")
    if p <= 37:
        summary_ss_rows.append((p, p % 12, ss_count, j1728_ss, j0_ss, len(Pj) - 1 + (1 if d4_P else 0) + (1 if d6_P else 0)))

print(f"  Verified ALL 44 primes 5 <= p <= 200: exact A_p, B_p, P_p = P(tau) mod p, "
      f"Igusa separability, #SS = floor(p/12)+eps_p, E_1/E_0 CM criteria, & gcd(A_p, P_p) = 1!")
print(f"  Primes <= 200 where j=3456 is root of P_p/Delta: {p3456_roots}")
print(f"  Primes <= 200 where j=3456 is supersingular:     {p3456_ss}")
for row in summary_ss_rows:
    print(f"    p={row[0]:2d} (mod12={row[1]:2d}): #SS={row[2]}, E1_SS={str(row[3]):5s}, E0_SS={str(row[4]):5s}")


# =============================================================================
# PART III: PRIME SEQUENCES ON 5D GROWTH RULER, PRIMORIAL BOREL-k, MERTENS, r_zeta(x)
# =============================================================================
print("\n" + "=" * 78)
print("PART III: PRIME SEQUENCES ON 5D RULER, PRIMORIAL BOREL-k, MERTENS, & r_zeta(x)")
print("=" * 78)

# III.1 Primorial p_n# vs n! and n^n: exact overtake index & Borel-k order/type
print("\n[III.1] Primorial p_n# vs n! and n^n (exact overtake & Borel-k jump (0, 0, 1)):")
primes_2000_list = sieve_primes(20000)[:2000]  # first 2000 primes
log_primorial = [mp.mpf(0)]
for p in primes_2000_list:
    log_primorial.append(log_primorial[-1] + mp.log(p))

# Find ALL n <= 2000 where p_n# <= n^n, and the exact permanent overtake index n_*
below_list = [n for n in range(1, 2001) if log_primorial[n] <= n * mp.log(n)]
overtake_n = max(below_list) + 1
print(f"  All n <= 2000 with p_n# <= n^n: {below_list}")
print(f"  Exact PERMANENT overtake index n_* (p_n# > n^n for all n >= n_*): n_* = {overtake_n} "
      f"(p_{overtake_n} = {primes_2000_list[overtake_n-1]})")
for n in (overtake_n - 1, overtake_n, overtake_n + 1):
    print(f"    n={n}: ln(p_n#) = {mp.nstr(log_primorial[n], 10)}, n*ln(n) = {mp.nstr(n*mp.log(n), 10)}")
check(below_list == list(range(4, overtake_n)), "III.1 exact below-interval [4, n_*-1]")

# Verify asymptotics of (p_n#/n!)^{1/n} / ln(n) -> 1 and (p_n#/(n!)^2)^{1/n} * n/(e ln n) -> 1
for n in (100, 500, 1000, 2000):
    ln_fact = mp.loggamma(n + 1)
    L = mp.log(n)
    LL = mp.log(L)
    r1 = mp.exp((log_primorial[n] - ln_fact) / n) / L
    r2 = mp.exp((log_primorial[n] - 2 * ln_fact) / n) * n / (mp.e * L)
    # 3-term Cipolla expansion of p_n / n = L + LL - 1 + (LL - 2)/L - (LL^2 - 6*LL + 11)/(2*L^2)
    cip3 = L * mp.exp((LL - 2) / L - (LL ** 2 - 6 * LL + 11) / (2 * L ** 2) - mp.log(2 * mp.pi * n) / (2 * n))
    r1_cip = mp.exp((log_primorial[n] - ln_fact) / n) / cip3
    print(f"  n={n:4d}: (p_n#/n!)^(1/n)/ln(n) = {mp.nstr(r1, 8)}, "
          f"3-term Cipolla ratio = {mp.nstr(r1_cip, 8)}, "
          f"(p_n#/(n!)^2)^(1/n)*n/(e ln n) = {mp.nstr(r2, 8)}")
check(abs(r1_cip - 1) < mp.mpf("0.015"), "III.1 Cipolla 3-term primorial ratio")

# Psi^{(m)}_{1,q} expansion test on F_{p#}^{(3)} (q_max^{(3)} = 1) and F_{p#}^{(2)} (q_max^{(2)} = 0)!
def compute_psi_values(q, y, M_max):
    """Exact Psi^{(m)}_{1,q}(y) for m = 0..M_max via recurrence k a_{m,k} = a_{m-1,k-1} + a_{m-1,k}."""
    p = 1 - q
    a = [mp.mpf(0), mp.mpf(1)]  # a_{0,1} = 1
    psis = []
    # m = 0
    psis.append(y)
    for m in range(1, M_max + 1):
        new_a = [mp.mpf(0)] * (m + 2)
        for k in range(1, m + 2):
            prev1 = a[k - 1] if k - 1 >= 1 else mp.mpf(0)
            prev2 = a[k] if k <= m else mp.mpf(0)
            new_a[k] = (prev1 + prev2) / k
        a = new_a
        # Psi^{(m)}_{1,q}(y) = sum_{k=1}^{m+1} a_{m,k} p^{k-1} q^{m+1-k} y^k
        val = mp.mpf(0)
        yk = y
        pk = mp.mpf(1)
        for k in range(1, m + 2):
            val += a[k] * pk * mp.power(q, m + 1 - k) * yk
            yk *= y
            pk *= p
        psis.append(val)
    return psis

def stirling1_unsigned_table(N_max, M_max):
    """Unsigned Stirling numbers of first kind |s(n, n - m)| for n = 1..N_max, m = 0..M_max."""
    # Recurrence: |s(n+1, k)| = |s(n, k-1)| + n |s(n, k)|
    # In defect coords d(n, m) = |s(n, n - m)|:
    # d(n+1, m) = d(n, m) + n * d(n, m - 1), with d(n, 0) = 1, d(1, m>0) = 0.
    d = [[0] * (M_max + 1) for _ in range(N_max + 1)]
    for n in range(1, N_max + 1):
        d[n][0] = 1
    for n in range(1, N_max):
        for m in range(1, min(M_max, n) + 1):
            d[n + 1][m] = d[n][m] + n * d[n][m - 1]
    return d

N_stirl = 140
M_stirl = 90
S1_def = stirling1_unsigned_table(N_stirl, M_stirl)

def compute_betas_from_coeffs(c_list, q, M_max):
    """beta_m(q) = (1-q)^{-m} sum_{n=m+1}^N n c_n (-1)^{n-1-m} |s(n, n-m)| rho^{n-1-m}."""
    p = 1 - q
    rho = q / p
    N = len(c_list) - 1
    betas = []
    for m in range(M_max + 1):
        s = mp.mpf(0)
        for n in range(m + 1, N + 1):
            sign = -1 if ((n - 1 - m) & 1) else 1
            s += n * c_list[n] * sign * S1_def[n][m] * mp.power(rho, n - 1 - m)
        betas.append(s / mp.power(p, m))
    return betas

# Build exact primorials p_n# up to N_stirl
primorial_int = [1]
for k in range(N_stirl):
    primorial_int.append(primorial_int[-1] * primes_2000_list[k])
fact_int = [1]
for n in range(1, N_stirl + 1):
    fact_int.append(fact_int[-1] * n)

# Test F_{p#}^{(3)}(y) at q = 0.70 (strictly inside forbidden gap (1/2, 1), confirming q_max^{(3)} = 1!)
c_p3 = [mp.mpf(0)] + [mp.mpf(primorial_int[n]) / mp.power(mp.mpf(fact_int[n]), 3)
                      for n in range(1, N_stirl + 1)]
q_high = mp.mpf("0.70")
y_test = mp.mpf("1.2")
F3_exact = mp.fsum([c_p3[n] * mp.power(y_test, n) for n in range(1, N_stirl + 1)])
betas_3 = compute_betas_from_coeffs(c_p3, q_high, M_stirl)
psis_high = compute_psi_values(q_high, y_test, M_stirl)
S3_sum = mp.fsum([betas_3[m] * psis_high[m] for m in range(M_stirl + 1)])
err_F3 = abs(S3_sum - F3_exact)
print(f"  Borel-3 F_{{p#}}^{{(3)}}(1.2) at q=0.70: |sum_{{m<=90}} beta_m Psi^m - F3| = {mp.nstr(err_F3, 5)}")
check(err_F3 < mp.mpf("1e-40"), "III.1 F_{p#}^{(3)} converges to 40+ dps at q=0.70 (q_max^{(3)} = 1)")

# Test F_{p#}^{(2)}(y) at q = 0.70 (alpha = 3/7 ~ 0.428 << ln n, confirming divergence q_max^{(2)} = 0!)
c_p2 = [mp.mpf(0)] + [mp.mpf(primorial_int[n]) / mp.power(mp.mpf(fact_int[n]), 2)
                      for n in range(1, N_stirl + 1)]
betas_2 = compute_betas_from_coeffs(c_p2, q_high, 45)
t2_10 = abs(betas_2[10] * psis_high[10])
t2_25 = abs(betas_2[25] * psis_high[25])
t2_45 = abs(betas_2[45] * psis_high[45])
print(f"  Borel-2 F_{{p#}}^{{(2)}}(1.2) at q=0.70 (diverges!): "
      f"|term_10|={mp.nstr(t2_10, 4)} -> |term_25|={mp.nstr(t2_25, 4)} -> |term_45|={mp.nstr(t2_45, 4)}")
check(t2_45 > t2_25 * mp.mpf("1e5") and t2_45 > mp.mpf("1e10"), "III.1 F_{p#}^{(2)} diverges at q=0.70")

# III.2 Cutoff primorial a_n = prod_{p<=n} p = e^{theta(n)} & lcm(1..n) = e^{psi(n)}: q_max = 1/(1+e)
print("\n[III.2] Cutoff primorial e^{theta(n)} & lcm(1..n) = e^{psi(n)}: q_max = 1/(1+e):")
q_crit_e = 1 / (1 + mp.e)
print(f"  Exact q_max = 1/(1+e) = {mp.nstr(q_crit_e, 20)}, alpha(q_max) = e = 1/q_Gamma(-1)")
primes_set_200 = set(sieve_primes(200))
cut_prim = [1]
lcm_seq = [1]
for n in range(1, N_stirl + 1):
    cut_prim.append(cut_prim[-1] * (n if n in primes_set_200 else 1))
    lcm_seq.append(math.lcm(lcm_seq[-1], n))

c_theta = [mp.mpf(0)] + [mp.mpf(cut_prim[n]) / mp.mpf(fact_int[n]) for n in range(1, N_stirl + 1)]
c_psi = [mp.mpf(0)] + [mp.mpf(lcm_seq[n]) / mp.mpf(fact_int[n]) for n in range(1, N_stirl + 1)]

q_sub = mp.mpf("0.15")   # < 1/(1+e) = 0.26894...
q_sup = mp.mpf("0.40")   # > 1/(1+e)
psis_sub = compute_psi_values(q_sub, y_test, M_stirl)
psis_sup = compute_psi_values(q_sup, y_test, M_stirl)

for name, c_arr in (("e^{theta(n)}", c_theta), ("lcm(1..n)", c_psi)):
    F_ex = mp.fsum([c_arr[n] * mp.power(y_test, n) for n in range(1, N_stirl + 1)])
    b_sub = compute_betas_from_coeffs(c_arr, q_sub, M_stirl)
    err_sub = abs(mp.fsum([b_sub[m] * psis_sub[m] for m in range(M_stirl + 1)]) - F_ex)
    b_sup = compute_betas_from_coeffs(c_arr, q_sup, M_stirl)
    t_sup_20 = abs(b_sup[20] * psis_sup[20])
    t_sup_55 = abs(b_sup[55] * psis_sup[55])
    print(f"  {name:12s}: sub(q=0.15) err={mp.nstr(err_sub, 5)}; "
          f"sup(q=0.40) |t_20|={mp.nstr(t_sup_20, 4)} -> |t_55|={mp.nstr(t_sup_55, 4)}")
    check(err_sub < mp.mpf("1e-25"), f"III.2 {name} subcritical convergence")
    check(t_sup_55 > t_sup_20 * mp.mpf("1e3"), f"III.2 {name} supercritical divergence")

# III.3 Mertens constant M_0 & Genus-1 Prime Fold e^{M_0 - gamma} = 1 + q (+) u_{q,1}(1; p)
print("\n[III.3] Mertens constant M_0 & Genus-1 Prime Fold e^{M_0 - gamma}:")
# Exact P(k) = sum_{m=1}^infty mu(m)/m * ln zeta(m*k) for k >= 2
mu_tab = mobius_table(200)
def prime_zeta(s):
    acc = mp.mpf(0)
    for m in range(1, 180):
        if mu_tab[m] == 0:
            continue
        term = mu_tab[m] * mp.log(mp.zeta(m * s)) / m
        acc += term
        if abs(term) < mp.mpf("1e-54"):
            break
    return acc

# M_0 - gamma = sum_p (ln(1 - 1/p) + 1/p) = -sum_{k=2}^infty P(k) / k
M0_minus_gamma = -mp.fsum([prime_zeta(k) / k for k in range(2, 180)])
M0_exact = mp.euler + M0_minus_gamma
exp_defect = mp.exp(M0_minus_gamma)
print(f"  M_0          = {mp.nstr(M0_exact, 45)}")
print(f"  M_0 - gamma  = {mp.nstr(M0_minus_gamma, 45)}")
print(f"  e^(M0-gamma) = {mp.nstr(exp_defect, 45)}")
# Compare with published value M_0 = 0.261497212847642783755426838608695859051566648...
check(abs(M0_exact - mp.mpf("0.261497212847642783755426838608695859051566648261")) < mp.mpf("1e-44"),
      "III.3 M_0 to 44+ digits")

# Direct Genus-1 Weierstrass A_{-1,q}^{zero}-fold over primes p <= 10000: u_{q,1}(1; p) = ((1-1/p)e^{1/p} - 1)/q
u_mert = [((1 - mp.mpf(1) / p) * mp.exp(mp.mpf(1) / p) - 1) / q_test for p in primes_10000]
W_mert = fold_minus1_zero(u_mert, q_test)
val_mert_fold = 1 + q_test * W_mert
rel_mert = abs(val_mert_fold - exp_defect) / exp_defect
# Tail of sum_{p > P} (ln(1-1/p) + 1/p) ~ -sum_{p > P} 1/(2p^2) ~ -1/(2 P ln P)
mert_tail = 1 / (2 * 10000 * mp.log(10000))
print(f"  Genus-1 prime fold (p<=10000): val={mp.nstr(val_mert_fold, 12)}, "
      f"rel_err={mp.nstr(rel_mert, 5)}, pred_tail={mp.nstr(mert_tail, 5)}, "
      f"ratio={mp.nstr(rel_mert/mert_tail, 5)}")
check(mp.mpf("0.8") < rel_mert / mert_tail < mp.mpf("1.2"), "III.3 Genus-1 prime fold Mertens tail")

# Verify elasticity of li(x) vs 1 - sum_{k>=1} I_k / (ln x)^k (SymPy indecomposable permutations I_k)
u_s = sp.Symbol("u")
ser_fact = sum(math.factorial(k) * u_s ** k for k in range(7))
inv_ser = sp.series(1 / ser_fact, u_s, 0, 7).removeO()
I_coeffs = [-int(sp.Poly(inv_ser, u_s).nth(k)) for k in range(1, 7)]
check(I_coeffs == [1, 1, 3, 13, 71, 461], f"III.3 SymPy indecomposable permutations {I_coeffs}")
x_el = mp.mpf("1e8")
E1_li = (x_el / mp.log(x_el)) / mp.li(x_el)
L_el = mp.log(x_el)
E1_li_asym = 1 - mp.fsum([I_coeffs[k - 1] / L_el ** k for k in range(1, 6)])
print(f"  SymPy li-elasticity coefficients I_k = {I_coeffs}")
print(f"  Elasticity E_1(li; 10^8) = {mp.nstr(E1_li, 14)}, 5-term asym = {mp.nstr(E1_li_asym, 14)}, "
      f"diff = {mp.nstr(abs(E1_li - E1_li_asym), 4)}")
check(abs(E1_li - E1_li_asym) < mp.mpf("5e-5"), "III.3 li(x) elasticity expansion")

# III.4 Exact 5D Analytic Rank Profile r_zeta(x) & r_li(x) (50 dps!)
print("\n[III.4] 5D Analytic Rank Profiles r_zeta(x) & r_li(x) (universal base (1/2, c_0), 50 dps):")

def A1_eval(q, a, b):
    """Construction A Strip-1 A_{1,q}(a, b) = (1/alpha) W_0(alpha a b exp(alpha(a+b)))."""
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    alpha = (1 - q) / q
    return mp.lambertw(alpha * a * b * mp.exp(alpha * (a + b)), k=0) / alpha

def r_profile(fval, a, b):
    num = a + b - fval
    den = num + mp.log(fval / (a * b))
    return 1 + num / den

def jet_taylor_r_profile(f_coeffs, a, b):
    """Exact jet arithmetic for Taylor series of r_f(x) = 1 + (a+b-f)/((a+b-f) + ln(f/(ab)))."""
    N = len(f_coeffs)
    c0 = f_coeffs[0]
    # Compute L_f = ln(f / c0) + ln(c0 / (a*b)) via L' = f'/f
    L = [mp.mpf(0)] * N
    L[0] = mp.log(c0 / (a * b))
    # f' / f = g => f * g = f'
    g = [mp.mpf(0)] * (N - 1)
    for k in range(N - 1):
        rhs = (k + 1) * f_coeffs[k + 1]
        for j in range(1, k + 1):
            rhs -= f_coeffs[j] * g[k - j]
        g[k] = rhs / c0
        L[k + 1] = g[k] / (k + 1)
    num = [-f_coeffs[k] for k in range(N)]
    num[0] += a + b
    den = [num[k] + L[k] for k in range(N)]
    # Divide num / den
    q_ser = [mp.mpf(0)] * N
    for k in range(N):
        rhs = num[k]
        for j in range(1, k + 1):
            rhs -= den[j] * q_ser[k - j]
        q_ser[k] = rhs / den[0]
    q_ser[0] += 1
    return q_ser

# --- Target 1: zeta(x) around x0 = 2 ---
a_u = mp.mpf("0.5")
c0_zeta = mp.zeta(2)
K_zeta = a_u * c0_zeta * mp.exp(-(a_u + c0_zeta))
f_minus_zeta = -mp.lambertw(-K_zeta, k=0)
f_plus_zeta = -mp.lambertw(-K_zeta, k=-1)
r0_univ = 1 + 1 / (1 + 2 * mp.log(2))
r_inf_zeta = r_profile(mp.mpf(1), a_u, c0_zeta)

# Solve zeta(x_*) = f_plus_zeta on (1, 2) to 50 digits!
x_star_zeta = mp.findroot(lambda x: mp.zeta(x) - f_plus_zeta, mp.mpf("1.32"))
res_x_star = abs(mp.zeta(x_star_zeta) - f_plus_zeta)
# Also find where r_zeta(x) crosses r = 1 (i.e. zeta(x_1) = 1/2 + zeta(2))
x_1_zeta = mp.findroot(lambda x: mp.zeta(x) - (a_u + c0_zeta), mp.mpf("1.55"))

print(f"  zeta(2)           = {mp.nstr(c0_zeta, 25)}")
print(f"  f_-(1/2, zeta(2)) = {mp.nstr(f_minus_zeta, 25)}")
print(f"  f_+(1/2, zeta(2)) = {mp.nstr(f_plus_zeta, 25)}")
print(f"  r_zeta(2)         = {mp.nstr(r_profile(c0_zeta, a_u, c0_zeta), 25)}")
print(f"  r_zeta(infty)     = {mp.nstr(r_inf_zeta, 25)}")
print(f"  x_* (zeta=f_+)    = {mp.nstr(x_star_zeta, 45)} (res={mp.nstr(res_x_star, 4)})")
print(f"  R_pole = 2 - x_*  = {mp.nstr(2 - x_star_zeta, 25)}")
print(f"  x_1 (r_zeta = 1)  = {mp.nstr(x_1_zeta, 20)}")
check(res_x_star < mp.mpf("1e-50"), "III.4 zeta(x_*) == f_+ to 50 dps")
check(abs(r_profile(c0_zeta, a_u, c0_zeta) - r0_univ) < mp.mpf("1e-50"), "III.4 universal base r_zeta(2)")

# Forward reconstruction A_{r_zeta(x)-1}(1/2, zeta(2)) == zeta(x) on Strip 1 (x > x_1 => q in (0, 1))
for xv in ("1.7", "2.0", "3.0", "5.0"):
    x = mp.mpf(xv)
    rx = r_profile(mp.zeta(x), a_u, c0_zeta)
    check(1 < rx < 2, f"III.4 r_zeta({xv}) strictly in Strip 1 (1, 2)")
    rec = A1_eval(rx - 1, a_u, c0_zeta)
    err = abs(rec - mp.zeta(x))
    check(err < mp.mpf("1e-70"), f"III.4 forward A_{{r_zeta-1}}(1/2, zeta(2)) = zeta({xv})")
# Also check exact generator identity below x_1 (x = 1.5 in (x_*, x_1), where r_zeta < 1)
x_low = mp.mpf("1.5")
q_low = r_profile(mp.zeta(x_low), a_u, c0_zeta) - 1
phi_err = abs(((1 - q_low) * mp.zeta(x_low) + q_low * mp.log(mp.zeta(x_low)))
              - ((1 - q_low) * (a_u + c0_zeta) + q_low * mp.log(a_u * c0_zeta)))
check(phi_err < mp.mpf("1e-70"), "III.4 generator identity below x_1 at x=1.5")
print("  Forward reconstruction A_{r_zeta(x)-1}(1/2, zeta(2)) == zeta(x) verified to < 1e-70 at x = 1.7, 2, 3, 5 (and Phi-identity at 1.5)!")

# Pole-boundary asymptotic as x -> 1^+: r_zeta(x) = 2 + (x-1) ln(1/(x-1)) + O(x-1)
eps_z = mp.mpf("1e-8")
r_near1 = r_profile(mp.zeta(1 + eps_z), a_u, c0_zeta)
pred_near1 = 2 + eps_z * (mp.log(1 / eps_z) - mp.log(a_u * c0_zeta))
err_near1 = abs(r_near1 - pred_near1)
print(f"  Near pole x=1+1e-8: r_zeta = {mp.nstr(r_near1, 16)}, pred = {mp.nstr(pred_near1, 16)}, "
      f"diff = {mp.nstr(err_near1, 4)}")
check(err_near1 < mp.mpf("1e-13"), "III.4 r_zeta(1+eps) -> 2^+ asymptotic")

# Jet Taylor series of r_zeta(2 + t) to degree 42 & ratio check against 2 - x_*
N_jet = 43
# Taylor coefficients of zeta(2 + t) via Cauchy integral on |t| = 0.5
M_cau = 128
r_c = mp.mpf("0.5")
zeta_pts = [mp.zeta(2 + r_c * mp.expj(2 * mp.pi * k / M_cau)) for k in range(M_cau)]
f_zeta_coeffs = [
    mp.re(mp.fsum([zeta_pts[k] * mp.expj(-2 * mp.pi * k * n / M_cau) for k in range(M_cau)])
          / (M_cau * mp.power(r_c, n)))
    for n in range(N_jet)
]
r_zeta_coeffs = jet_taylor_r_profile(f_zeta_coeffs, a_u, c0_zeta)
ratio_40 = abs(r_zeta_coeffs[40] / r_zeta_coeffs[41])
rel_ratio_zeta = abs(ratio_40 - (2 - x_star_zeta)) / (2 - x_star_zeta)
print(f"  Taylor r_zeta(2+t) leading: {mp.nstr(r_zeta_coeffs[0], 10)} + ({mp.nstr(r_zeta_coeffs[1], 10)})t "
      f"+ ({mp.nstr(r_zeta_coeffs[2], 10)})t^2 + ({mp.nstr(r_zeta_coeffs[3], 10)})t^3")
print(f"  Ratio |r_40/r_41| = {mp.nstr(ratio_40, 15)} vs exact 2 - x_* = {mp.nstr(2 - x_star_zeta, 15)} "
      f"(rel = {mp.nstr(rel_ratio_zeta, 4)})")
check(rel_ratio_zeta < mp.mpf("1e-7"), "III.4 r_zeta Taylor ratio matches exact pole 2 - x_*")

# --- Target 2: li(x) around x0 = 2 ---
c0_li = mp.li(2)
K_li = a_u * c0_li * mp.exp(-(a_u + c0_li))
f_minus_li = -mp.lambertw(-K_li, k=0)
f_plus_li = -mp.lambertw(-K_li, k=-1)
mu_soldner = mp.findroot(lambda x: mp.li(x), mp.mpf("1.451"))
x_minus_li = mp.findroot(lambda x: mp.li(x) - f_minus_li, mp.mpf("1.52"))
x_plus_li = mp.findroot(lambda x: mp.li(x) - f_plus_li, mp.mpf("5.5"))
print(f"\n  li(2)            = {mp.nstr(c0_li, 25)}")
print(f"  Soldner const mu = {mp.nstr(mu_soldner, 25)}")
print(f"  f_-(1/2, li(2))  = {mp.nstr(f_minus_li, 25)} -> x_-^li = {mp.nstr(x_minus_li, 25)}")
print(f"  f_+(1/2, li(2))  = {mp.nstr(f_plus_li, 25)} -> x_+^li = {mp.nstr(x_plus_li, 25)}")
check(mu_soldner < x_minus_li < 2 < x_plus_li, "III.4 Soldner < x_-^li < 2 < x_+^li")
check(abs(mp.li(x_minus_li) - f_minus_li) < mp.mpf("1e-50"), "III.4 li(x_-^li) == f_-")
check(abs(mp.li(x_plus_li) - f_plus_li) < mp.mpf("1e-50"), "III.4 li(x_+^li) == f_+")

# Forward reconstruction for li(x): r_li(x) in (1, 2) between x_2^li (li=c0/2) and x_1^li (li=1/2+c0)
x_1_li = mp.findroot(lambda x: mp.li(x) - (a_u + c0_li), mp.mpf("2.4"))
x_2_li = mp.findroot(lambda x: mp.li(x) - a_u * c0_li, mp.mpf("1.7"))
print(f"  Strip-1 window for li(x): x_2^li (r=2) = {mp.nstr(x_2_li, 16)}, x_1^li (r=1) = {mp.nstr(x_1_li, 16)}")
for xv in ("1.8", "2.0", "2.3"):
    x = mp.mpf(xv)
    rx = r_profile(mp.li(x), a_u, c0_li)
    check(1 < rx < 2, f"III.4 r_li({xv}) in (1, 2)")
    rec = A1_eval(rx - 1, a_u, c0_li)
    check(abs(rec - mp.li(x)) < mp.mpf("1e-70"), f"III.4 forward A_{{r_li-1}} = li({xv})")
# Also check Phi-identity at x = 3.0 (above x_1^li, where r_li < 1)
q_li3 = r_profile(mp.li(3), a_u, c0_li) - 1
phi_li3 = abs(((1 - q_li3) * mp.li(3) + q_li3 * mp.log(mp.li(3)))
              - ((1 - q_li3) * (a_u + c0_li) + q_li3 * mp.log(a_u * c0_li)))
check(phi_li3 < mp.mpf("1e-70"), "III.4 li generator identity at x=3.0")

# Jet Taylor ratio check for r_li(2 + t): nearest pole is x_-^li - 2 (~ -0.4994),
# with Soldner's constant mu just behind it at |2 - mu| ~ 0.5486!
N_jet_li = 75
M_cau_li = 256
r_c_li = mp.mpf("0.35")
li_pts = [mp.li(2 + r_c_li * mp.expj(2 * mp.pi * k / M_cau_li)) for k in range(M_cau_li)]
f_li_coeffs = [
    mp.re(mp.fsum([li_pts[k] * mp.expj(-2 * mp.pi * k * n / M_cau_li) for k in range(M_cau_li)])
          / (M_cau_li * mp.power(r_c_li, n)))
    for n in range(N_jet_li)
]
r_li_coeffs = jet_taylor_r_profile(f_li_coeffs, a_u, c0_li)
ratio_li_40 = abs(r_li_coeffs[40] / r_li_coeffs[41])
ratio_li_70 = abs(r_li_coeffs[70] / r_li_coeffs[71])
rel_ratio_li_40 = abs(ratio_li_40 - (2 - x_minus_li)) / (2 - x_minus_li)
rel_ratio_li_70 = abs(ratio_li_70 - (2 - x_minus_li)) / (2 - x_minus_li)
print(f"  Taylor r_li(2+t) leading: {mp.nstr(r_li_coeffs[0], 10)} + ({mp.nstr(r_li_coeffs[1], 10)})t "
      f"+ ({mp.nstr(r_li_coeffs[2], 10)})t^2 + ({mp.nstr(r_li_coeffs[3], 10)})t^3")
print(f"  Ratio |r_li_40/r_li_41| = {mp.nstr(ratio_li_40, 14)} (rel={mp.nstr(rel_ratio_li_40, 4)})")
print(f"  Ratio |r_li_70/r_li_71| = {mp.nstr(ratio_li_70, 14)} vs exact 2 - x_-^li = {mp.nstr(2 - x_minus_li, 14)} "
      f"(rel={mp.nstr(rel_ratio_li_70, 4)})")
check(rel_ratio_li_70 < mp.mpf("5e-6") and rel_ratio_li_70 < rel_ratio_li_40,
      "III.4 r_li Taylor ratio converges to exact pole 2 - x_-^li")

elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 78)
print(f"ALL {PASS_COUNT} CHECKS PASSED in {elapsed:.2f} s (exit code 0).")
print("=" * 78)
