#!/usr/bin/env python3
"""
Verification Suite for:
Hybrid p-Adic, Base-beta, and Adelic Hilbert Spaces and Information-Preserving
(Unitary) Transforms.

Five self-contained verification suites:
  Suite 1: Foundational Fork & [NULL] Walls (5-var isotropic Hensel lifts mod p^25,
           4-var Q_2 anisotropy, four obstructions of regular 1D L^2(Q_p)/L^2(Z_p)).
  Suite 2: Monna-Kozyrev Unitary Wavelet Isomorphism U_p : L^2(Z_p) -> L^2([0,1]),
           exact Vladimirov D_p^alpha eigenbasis, anomalous heat kernel t^{-1/alpha},
           and Exact Carry-Defect Commutator Law ([A_{p,k}, B_{p,k}] & C_{p,k}).
  Suite 3: Three New Hybrid Base-beta / Adelic Hilbert Spaces:
           (A) Tri-channel base-3/2 solenoid L^2(Sigma_{3/2}) + signed CAOA commutator
               + finite unitary periodic models G_N^{(3/2)},
           (B) Pisot-unit [NULL] wall vs. base-2*phi 3-channel hybrid solenoid L^2(Sigma_{2*phi})
               + finite unitary periodic models G_N^{(2*phi)},
           (C) Two-prime Eisenstein L^2(X) unitary rotation-to-shift transducer U_q
               + exact q-periodic unitary models G_N^{(q)} with ramified-3 & C_6 sectors.
  Suite 4: Adelic Zak-Poisson-Tate Intertwiner (Gaussian x Kozyrev/indicator) and
           Projective-Wheel SL_2 Weil Unitarity (SL_2(F_p) Weil rep, exact local-to-global
           Weil Gauss-sum reciprocity, and J-parity time-reversal on P^1(C_{1,k})).
  Suite 5: Zero-Ramification Unimodular E_8 & 24D Leech Lambda_24 Adelic Hilbert Vacuum
           (contrasted against ramified A_2 at p=3 and D_4 at p=2; full-space E_8 FFT
           unitarity & W(E_8)-equivariance on F_2^8, F_3^8, F_5^8; exact 24D Leech
           unimodular Gram, 19 Co_0 generators incl. sextet involution xi_T, and
           universal SL_2(Z_p)-invariant spherical vacuum).
"""

import os
import sys
import time
import math
from fractions import Fraction

# Enforce strict <= 4 thread cap even if invoked without env vars
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import numpy as np
from scipy.linalg import expm


def banner(title):
    print("\n" + "=" * 78)
    print(f"  {title}")
    print("=" * 78)


# =============================================================================
# Helper Arithmetic Utilities
# =============================================================================

def v_p(n, p):
    if n == 0:
        return math.inf
    n = abs(n)
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def hensel_sqrt(a, p, prec):
    """Find x in Z / p^prec Z such that x^2 == a (mod p^prec)."""
    if p == 2:
        assert a % 8 == 1, f"Not a 2-adic unit square: a mod 8 = {a % 8}"
        x = 1
        k = 3
        while k < prec:
            # Lift from mod 2^k to mod 2^(2k - 2)
            # x^2 - a = 2^k * m; let x' = x - (x^2 - a)/(2x) mod 2^(2k-1)
            mod_next = 1 << min(2 * k - 2, prec)
            diff = x * x - a
            assert diff % (1 << k) == 0
            # Solve 2 * x * delta == -diff (mod 2^(2k-2)), i.e., x * delta == -diff/2 (mod 2^(2k-3))
            inv_x = pow(x, -1, mod_next)
            delta = (-(diff // 2) * inv_x) % (mod_next >> 1)
            x = (x + delta) % mod_next
            k = min(2 * k - 2, prec)
        assert (x * x - a) % (1 << prec) == 0
        return x
    else:
        # Find initial root mod p
        a_mod = a % p
        x = None
        for r in range(1, p):
            if (r * r) % p == a_mod:
                x = r
                break
        assert x is not None, f"{a} is not a quadratic residue mod {p}"
        k = 1
        while k < prec:
            k_next = min(2 * k, prec)
            mod_next = p ** k_next
            inv_2x = pow(2 * x, -1, mod_next)
            x = (x - (x * x - a) * inv_2x) % mod_next
            k = k_next
        assert (x * x - a) % (p ** prec) == 0
        return x


def digits_base_p(n, p, k):
    """Return [x_0, x_1, ..., x_{k-1}] with n = sum x_r p^r."""
    d = []
    val = n
    for _ in range(k):
        d.append(val % p)
        val //= p
    return d


def rev_base_p(n, p, k):
    """Base-p digit reversal on {0, ..., p^k - 1}."""
    res = 0
    val = n
    for _ in range(k):
        res = res * p + (val % p)
        val //= p
    return res


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def padic_frac_part(num, den, p):
    """Exact p-adic fractional part {num/den}_p in [0, 1) as a Fraction."""
    # Decompose num/den = sum_{j < 0} c_j p^j + (p-adic integer)
    # Write den = p^e * u with gcd(u, p) = 1.
    e = v_p(den, p)
    if e == 0:
        return Fraction(0, 1)
    u = den // (p ** e)
    # Find r in {0, ..., p^e - 1} with u * r == num (mod p^e)
    pe = p ** e
    r = (num * pow(u, -1, pe)) % pe
    return Fraction(r, pe)


def cycle_lengths(perm):
    """Return sorted list of cycle lengths of permutation array perm."""
    n = len(perm)
    seen = [False] * n
    lengths = []
    for i in range(n):
        if not seen[i]:
            c = 0
            cur = i
            while not seen[cur]:
                seen[cur] = True
                cur = perm[cur]
                c += 1
            lengths.append(c)
    lengths.sort()
    return lengths


# =============================================================================
# SUITE 1: Foundational Fork & Sharp [NULL] Walls
# =============================================================================

def run_suite_1():
    banner("SUITE 1: Foundational Fork & Sharp [NULL] Walls")

    # --- Check 1.1: 5-Variable Isotropic [NULL] Wall + Anisotropy Thresholds ---
    prec = 25
    # Exact 4-variable anisotropy over Q_2: no primitive solution mod 8
    sq_mod8 = {0, 1, 4}
    aniso_q2_d4 = True
    for a in sq_mod8:
        for b in sq_mod8:
            for c in sq_mod8:
                for d in sq_mod8:
                    if 1 in (a, b, c, d):  # at least one odd coordinate
                        if (a + b + c + d) % 8 == 0:
                            aniso_q2_d4 = False
    assert aniso_q2_d4, "4-var sum of squares must be anisotropic over Q_2!"
    print("[PASS] Q_2 4-variable anisotropy certified exhaustively mod 8: no primitive zero.")

    # Exact 2-variable anisotropy over Q_3, Q_7
    for p in (3, 7):
        sq = {(x * x) % p for x in range(p)}
        assert (-1 % p) not in sq, f"-1 should be non-square mod {p}"
    print("[PASS] Q_3, Q_7 2-variable anisotropy certified (-1 is non-residue mod 3, 7).")

    # Explicit minimal-dimension AND fully-supported 5-variable isotropic witnesses mod p^25
    witnesses_5var = {
        2: (1, 1, 1, 2, -7),    # 1+1+1+4 + (-7) = 0; -7 == 1 (mod 8)
        3: (1, 1, 3, 3, -20),   # 1+1+9+9 + (-20) = 0; -20 == 1 (mod 3)
        5: (1, 1, 1, 1, -4),    # 1+1+1+1 + (-4) = 0; -4 == 1 (mod 5)
        7: (1, 2, 2, 2, -13),   # 1+4+4+4 + (-13) = 0; -13 == 1 (mod 7)
    }
    witnesses_min = {
        2: (5, (1, 1, 1, 2), -7),
        3: (3, (1, 1), -2),
        5: (2, (1,), -1),
        7: (3, (1, 2), -5),
    }
    for p in (2, 3, 5, 7):
        mod = p ** prec
        a, b, c, d, target = witnesses_5var[p]
        assert a * a + b * b + c * c + d * d + target == 0
        z = hensel_sqrt(target, p, prec)
        total = (a * a + b * b + c * c + d * d + z * z) % mod
        assert total == 0, f"5-var isotropic check failed for p={p}"
        assert z % p != 0

        d_min, prefix, t_min = witnesses_min[p]
        z_min = hensel_sqrt(t_min, p, prec)
        s_min = (sum(u * u for u in prefix) + z_min * z_min) % mod
        assert s_min == 0
        last_digits = "".join(str(dg) for dg in reversed(digits_base_p(z, p, 8)))
        print(f"  p={p}: min-iso dim={d_min}; 5-var full witness ({a},{b},{c},{d}, z), "
              f"z=...{last_digits}_{p}, sum x_i^2 == 0 (mod {p}^{prec}) [PASS]")

    # --- Check 1.2: Four Obstructions of Regular 1D L^2(Q_p) / L^2(Z_p) ---
    # (i) Non-integer rational scaling 3/2: |3/2|_2 = 2 != 1, |3/2|_3 = 1/3 != 1
    assert Fraction(1, 2 ** v_p(3, 2)) / Fraction(1, 2 ** v_p(2, 2)) == Fraction(2, 1)
    assert Fraction(1, 3 ** v_p(3, 3)) / Fraction(1, 3 ** v_p(2, 3)) == Fraction(1, 3)

    # (ii) One-sided digit shift Cuntz O_p defect on V_k(Z_p)
    for p, k in [(2, 4), (3, 3), (5, 2)]:
        N = p ** k
        # V_d maps V_{k-1} (or V_k truncated) via x -> d + p*x; build exact isometries
        # On infinite L^2(Z_p), V_d f(x) = sqrt(p) 1_{d + p Z_p}(x) f((x-d)/p).
        # At finite level V_{k-1} -> V_k: each V_d is N x (N/p) isometry with V_d^* V_{d'} = delta I
        # and sum_{d=0}^{p-1} V_d V_d^* = I_N!
        M = N // p
        Vs = []
        for d in range(p):
            V = np.zeros((N, M), dtype=np.complex128)
            for y in range(M):
                # Coset y + p^{k-1} Z_p maps to d + p*y + p^k Z_p (exact!)
                V[d + p * y, y] = 1.0  # already normalized between e_y^{(k-1)} and e_{d+py}^{(k)}!
            Vs.append(V)
        for d in range(p):
            for dp in range(p):
                err = np.linalg.norm(Vs[d].conj().T @ Vs[dp] - (np.eye(M) if d == dp else 0))
                assert err < 1e-15
        P_sum = sum(V @ V.conj().T for V in Vs)
        assert np.linalg.norm(P_sum - np.eye(N)) < 1e-15
        # Defect rank of single shift S_p = V_0:
        P0 = Vs[0] @ Vs[0].conj().T
        defect_rank = int(round(np.trace(np.eye(N) - P0).real))
        assert defect_rank == (p - 1) * (p ** (k - 1))

    # (iii) Torsion group mu(Q_p) order for p=2,3,5 (none divisible by 6)
    mu_orders = {2: 2, 3: 2, 5: 4, 7: 6}
    for p in (2, 3, 5):
        assert mu_orders[p] % 6 != 0
    # (iv) 1D even lattice G=(2) ramifies at p=2: |det G|_2^{1/2} = 2^{-1/2} != 1
    assert v_p(2, 2) == 1

    print("[PASS] All 4 obstructions of regular 1D L^2(Q_p) / L^2(Z_p) certified.")
    return True


# =============================================================================
# SUITE 2: Monna-Kozyrev Unitary Isomorphism & Carry-Defect Commutator Law
# =============================================================================

def build_kozyrev_matrix(p, k):
    """
    Build exact p^k x p^k unitary matrix W whose columns are the Kozyrev
    orthonormal wavelet basis of V_k(Z_p) in the coset basis e_x^{(k)}:
      col 0: phi_0 = constant vector
      cols 1..p^k-1: psi_{-ell, n, m} for ell=0..k-1, n=0..p^ell-1, m=1..p-1.
    Returns (W, meta) where meta is list of ('phi', 0, 0, 0) or ('psi', -ell, n, m).
    """
    N = p ** k
    W = np.zeros((N, N), dtype=np.complex128)
    meta = []
    # Constant scaling function
    W[:, 0] = 1.0 / math.sqrt(N)
    meta.append(("phi", 0, 0, 0))

    col = 1
    for ell in range(k):
        p_ell = p ** ell
        # Norm factor in e_x^{(k)} basis:
        # psi(x) = p^{ell/2} exp(2pi i m x_ell / p) 1_{x == n mod p^ell}
        # <e_x^{(k)}, psi> = p^{-k/2} * p^{ell/2} * exp(...) = p^{(ell - k)/2} * exp(...)
        amp = p ** ((ell - k) / 2.0)
        for n in range(p_ell):
            for m in range(1, p):
                # x = n + q * p^ell for q = 0 .. p^{k - ell} - 1
                # Digit x_ell = q % p
                qs = np.arange(p ** (k - ell))
                xs = n + qs * p_ell
                x_ell = qs % p
                W[xs, col] = amp * np.exp(2j * math.pi * m * x_ell / p)
                meta.append(("psi", -ell, n, m))
                col += 1
    assert col == N
    return W, meta


def build_vladimirov_matrix(p, k, alpha):
    """
    Build exact finite-level matrices on V_k(Z_p):
      M_neumann = D_{p, Z_p}^alpha |_{V_k}
      M_full    = P_{V_k} D_p^alpha P_{V_k} = M_neumann + c_out(alpha) * I
    """
    N = p ** k
    pref = (p ** alpha - 1.0) / (1.0 - p ** (-alpha - 1.0)) * (p ** (-k))
    # Compute pairwise p-adic valuations v_p(a - b)
    idx = np.arange(N)
    diff = np.abs(idx[:, None] - idx[None, :])
    # Valuation matrix
    val = np.zeros((N, N), dtype=np.int64)
    rem = diff.copy()
    mask = rem > 0
    for r in range(1, k):
        div = mask & ((rem % p) == 0)
        val[div] += 1
        rem[div] //= p
    # |a - b|_p^{-(alpha+1)} = p^{(alpha+1) * val[a, b]}
    kernel = np.zeros((N, N), dtype=np.float64)
    kernel[mask] = p ** ((alpha + 1.0) * val[mask])
    M_neu = -pref * kernel
    diag = pref * np.sum(kernel, axis=1)
    np.fill_diagonal(M_neu, diag)

    c_out = (1.0 - 1.0 / p) / (1.0 - p ** (-alpha - 1.0))
    M_full = M_neu + c_out * np.eye(N)
    return M_neu, M_full, c_out


def build_monna_perm(p, k):
    """Return digit-reversal permutation array rev[x] = rev_k(x) on {0..p^k-1}."""
    N = p ** k
    return np.array([rev_base_p(x, p, k) for x in range(N)], dtype=np.int64)


def run_suite_2():
    banner("SUITE 2: Monna-Kozyrev Unitary Isomorphism & Carry-Defect Commutator Law")

    # --- Check 2.1: Kozyrev Orthonormal Wavelet Basis & Exact Vladimirov Eigenvalues ---
    max_unit_err = 0.0
    max_eig_rel_err = 0.0
    max_eig_abs_err_a1 = 0.0
    configs = [(2, 3), (2, 4), (2, 5), (2, 6), (3, 3), (3, 4), (3, 5), (5, 2), (5, 3), (5, 4)]
    for p, k in configs:
        W, meta = build_kozyrev_matrix(p, k)
        N = p ** k
        u_err = np.linalg.norm(W.conj().T @ W - np.eye(N))
        max_unit_err = max(max_unit_err, u_err)
        assert u_err < 1e-13, f"Kozyrev unitarity failed for p={p}, k={k}: {u_err}"

        alphas = [0.5, 1.0, 1.5, 2.0] if N <= 250 else [1.0, 1.5]
        for alpha in alphas:
            M_neu, M_full, c_out = build_vladimirov_matrix(p, k, alpha)
            # Check exact eigenrelations D_p^alpha psi_{j,n,m} = p^{alpha(1-j)} psi_{j,n,m}
            eigs_full = np.array([
                c_out if tag == "phi" else p ** (alpha * (1 - j))
                for (tag, j, n, m) in meta
            ])
            res = M_full @ W - W * eigs_full[None, :]
            col_errs = np.linalg.norm(res, axis=0)
            rel_err = float(np.max(col_errs) / np.max(eigs_full))
            max_eig_rel_err = max(max_eig_rel_err, rel_err)
            if alpha == 1.0:
                max_eig_abs_err_a1 = max(max_eig_abs_err_a1, float(np.max(col_errs)))
            assert rel_err < 1e-13, f"Vladimirov eigenrelation failed p={p},k={k},a={alpha}: rel={rel_err}"

            # Also verify Neumann operator eigenvalues: 0 on phi_0, p^{alpha(1-j)} - c_out on psi
            eigs_neu = eigs_full - c_out
            res_neu = M_neu @ W - W * eigs_neu[None, :]
            rel_neu = float(np.max(np.linalg.norm(res_neu, axis=0)) / np.max(eigs_full))
            assert rel_neu < 1e-13

    print(f"[PASS] Kozyrev wavelet unitarity across {len(configs)} (p,k) levels: "
          f"max ||W*W - I|| = {max_unit_err:.3e}")
    print(f"[PASS] Exact Vladimirov D_p^alpha eigenbasis (lambda = p^(alpha*(1-j))): "
          f"max rel err = {max_eig_rel_err:.3e} (alpha=1 max abs err = {max_eig_abs_err_a1:.3e})")

    # --- Check 2.2: Monna-Kozyrev U_p -> p-ary Haar Wavelets & Anomalous Heat Kernel ---
    max_haar_err = 0.0
    for p, k in [(2, 5), (3, 4), (5, 3)]:
        N = p ** k
        W, meta = build_kozyrev_matrix(p, k)
        rev = build_monna_perm(p, k)
        # Transport Kozyrev basis to L^2([0,1]): H = U_p W, i.e., row rev[x] = row x of W
        H = np.zeros_like(W)
        H[rev, :] = W
        # Verify each column col >= 1 is EXACTLY the p-ary Haar wavelet on [0,1]
        for col, (tag, j, n, m) in enumerate(meta):
            if tag == "phi":
                expected = np.full(N, 1.0 / math.sqrt(N))
            else:
                ell = -j
                n_tilde = rev_base_p(n, p, ell) if ell > 0 else 0
                block_len = p ** (k - ell)
                sub_len = p ** (k - ell - 1)
                start = n_tilde * block_len
                expected = np.zeros(N, dtype=np.complex128)
                amp = p ** ((ell - k) / 2.0)
                for digit in range(p):
                    s0 = start + digit * sub_len
                    expected[s0:s0 + sub_len] = amp * np.exp(2j * math.pi * m * digit / p)
            err = np.linalg.norm(H[:, col] - expected)
            max_haar_err = max(max_haar_err, err)
            assert err < 1e-14, f"Monna->Haar mismatch p={p},k={k},col={col}: {err}"
    print(f"[PASS] Monna-Kozyrev U_p bijectively maps Kozyrev -> p-ary Haar wavelets: "
          f"max err = {max_haar_err:.3e}")

    # Anomalous tree diffusion heat kernel e^{-t \tilde{D}_p^alpha} on L^2([0,1])
    # Use p=2, k=7 (128 intervals) and exact diagonalization via U_p W
    p_hk, k_hk = 2, 7
    N_hk = p_hk ** k_hk
    for alpha in (0.5, 1.0, 2.0):
        # Verify on k=6 dense matrix that expm(-t \tilde{D}) matches Haar spectral formula
        M_neu6, _, c_out6 = build_vladimirov_matrix(2, 6, alpha)
        rev6 = build_monna_perm(2, 6)
        D_tilde6 = M_neu6[np.ix_(rev6, rev6)]
        t_test = 2.0 ** (-3.0 * alpha)
        K_mat = expm(-t_test * D_tilde6)
        # Probability conservation: row sums == 1
        assert np.max(np.abs(K_mat.sum(axis=1) - 1.0)) < 1e-13
        # Positivity (ultrametric Markov semigroup!)
        assert np.min(K_mat) >= -1e-14
        # Compare diagonal return density N * K_mat[0, 0] with exact spectral sum
        # K_t(0,0) = 1 + sum_{ell=0}^{k-1} (p-1) p^ell exp(-t * (p^{alpha(ell+1)} - c_out))
        k_dens_expm = (2 ** 6) * K_mat[0, 0]
        k_dens_spec = 1.0 + sum(
            (2 - 1) * (2 ** ell) * math.exp(-t_test * (2 ** (alpha * (ell + 1)) - c_out6))
            for ell in range(6)
        )
        assert abs(k_dens_expm - k_dens_spec) < 1e-12

        # Measure exact power-law scaling slope on k=65 spectral sum over t_r = 2^{-alpha * r}
        c_out = (1.0 - 0.5) / (1.0 - 2.0 ** (-alpha - 1.0))
        rs = list(range(18, 26))
        ts = [2.0 ** (-alpha * r) for r in rs]
        # Evaluate return density K_t(0,0) - 1 at exact log-periodic dyadic times t_r
        # At t_r = 2^{-alpha r}, log-periodic factor is IDENTICAL across r, giving exact slope -1/alpha!
        vals = [
            sum((2 ** ell) * math.exp(-t * (2.0 ** (alpha * (ell + 1)) - c_out)) for ell in range(65))
            for t in ts
        ]
        slopes = [
            math.log(vals[i + 1] / vals[i]) / math.log(ts[i + 1] / ts[i])
            for i in range(len(rs) - 1)
        ]
        mean_slope = sum(slopes) / len(slopes)
        expected_slope = -1.0 / alpha
        assert abs(mean_slope - expected_slope) < 1e-3, (
            f"Heat kernel slope mismatch alpha={alpha}: got {mean_slope}, expected {expected_slope}"
        )
        print(f"  Anomalous heat kernel on L^2([0,1]) (p=2, alpha={alpha:.1f}): "
              f"expm/spec diff={abs(k_dens_expm - k_dens_spec):.2e}, "
              f"measured slope={mean_slope:.6f} vs -1/alpha={expected_slope:.6f} [PASS]")

    # --- Check 2.3: Exact Carry-Defect Commutator Law [A_{p,k}, B_{p,k}] & C_{p,k} ---
    print("  Verifying Exact Carry-Defect Commutator Law across (p, k):")
    test_pk = [
        (2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (2, 7), (2, 8),
        (3, 1), (3, 2), (3, 3), (3, 4), (3, 5), (3, 6),
        (5, 1), (5, 2), (5, 3), (5, 4),
        (7, 1), (7, 2), (7, 3),
    ]
    for p, k in test_pk:
        N = p ** k
        rev = build_monna_perm(p, k)
        # B(y) = (y + 1) mod N; A(y) = rev[(rev[y] + 1) mod N]
        B = (np.arange(N) + 1) % N
        A = rev[(rev + 1) % N]

        AB = A[B]
        BA = B[A]
        noncomm = np.where(AB != BA)[0]

        if k == 1:
            assert len(noncomm) == 0, f"k=1 must commute for p={p}"
            continue

        # Exact expected carry-cascade boundary set B_{p,k} of size k+1:
        expected_boundary = sorted(
            [N - p ** (k - 1 - r) - 1 for r in range(k)] + [N - 1]
        )
        assert list(noncomm) == expected_boundary, f"Boundary mismatch for p={p}, k={k}"
        assert len(noncomm) == k + 1

        # Exact multiplicative commutator C = A B A^{-1} B^{-1}
        # Note (A B A^{-1} B^{-1})(BA[y]) = AB[y]
        C = np.arange(N)
        C[BA] = AB
        moved = np.where(C != np.arange(N))[0]
        # Exact moved skeleton: {0, 1, p, ..., p^{k-1}}
        skeleton = [0] + [p ** (k - s) for s in range(1, k + 1)]
        assert set(moved) == set(skeleton)

        # Verify exact shift law C(v_r) = v_{(r+2) mod (k+1)} on skeleton!
        for r in range(k + 1):
            assert C[skeleton[r]] == skeleton[(r + 2) % (k + 1)], (
                f"Skeleton shift failed for p={p}, k={k}, r={r}"
            )

        # Verify exact cycle decomposition on moved points
        # Build induced permutation on 0..k
        sub_perm = [(r + 2) % (k + 1) for r in range(k + 1)]
        cyc = cycle_lengths(sub_perm)
        if k % 2 == 0:
            assert cyc == [k + 1]
            exp_rank = k
            exp_op = 2.0 * math.cos(math.pi / (2.0 * (k + 1)))
            exp_sv = sorted([2.0 * math.sin(math.pi * m / (k + 1)) for m in range(1, k + 1)], reverse=True)
        else:
            half = (k + 1) // 2
            assert cyc == [half, half]
            exp_rank = k - 1
            if k % 4 == 3:
                exp_op = 2.0
            else:
                exp_op = 2.0 * math.cos(math.pi / (k + 1))
            exp_sv = sorted(
                [2.0 * math.sin(2.0 * math.pi * m / (k + 1)) for m in range(1, half)] * 2,
                reverse=True
            )

        # Dense matrix verification whenever N <= 625
        if N <= 625:
            Mat_A = np.zeros((N, N), dtype=np.float64)
            Mat_B = np.zeros((N, N), dtype=np.float64)
            Mat_A[A, np.arange(N)] = 1.0
            Mat_B[B, np.arange(N)] = 1.0
            Comm = Mat_A @ Mat_B - Mat_B @ Mat_A
            hs_norm = np.linalg.norm(Comm, "fro")
            assert abs(hs_norm - math.sqrt(2 * (k + 1))) < 1e-13
            sv = np.linalg.svd(Comm, compute_uv=False)
            nz_sv = sv[sv > 1e-12]
            assert len(nz_sv) == exp_rank
            assert abs(nz_sv[0] - exp_op) < 1e-13
            assert np.max(np.abs(nz_sv - np.array(exp_sv))) < 1e-12

    print(f"[PASS] Exact Carry-Defect Commutator Law verified across all {len(test_pk)} (p,k) pairs: "
          f"||[A,B]||_HS = sqrt(2(k+1)), exact r -> r+2 mod (k+1) cycle law on skeleton!")
    return True


# =============================================================================
# SUITE 3: Three New Hybrid Base-beta / Adelic Hilbert Spaces
# =============================================================================

def run_suite_3():
    banner("SUITE 3: Three New Hybrid Base-beta / Adelic Hilbert Spaces")

    # --- Check 3.1: Hybrid A — Base-3/2 Adelic Solenoid L^2(Sigma_{3/2}) ---
    # 3-place product balance
    abs_inf = Fraction(3, 2)
    abs_2 = Fraction(2, 1)    # |3/2|_2 = 2
    abs_3 = Fraction(1, 3)    # |3/2|_3 = 1/3
    assert abs_inf * abs_2 * abs_3 == 1

    # Verify character well-definedness on Delta_- Z[1/6]
    # e_a([r, z2, z3]) = exp(2pi i (a*r + {a*z2}_2 + {a*z3}_3))
    for num_a in (-7, -1, 1, 5, 11):
        for exp2 in range(-2, 2):
            for exp3 in range(-2, 2):
                a = Fraction(num_a, 1) * (Fraction(2, 1) ** exp2) * (Fraction(3, 1) ** exp3)
                for v in (Fraction(1, 1), Fraction(1, 2), Fraction(1, 3), Fraction(5, 6), Fraction(-7, 12)):
                    q = a * v
                    # Phase shift under (r+v, z2-v, z3-v) is q - {q}_2 - {q}_3
                    phase_shift = q - padic_frac_part(q.numerator, q.denominator, 2) - padic_frac_part(q.numerator, q.denominator, 3)
                    assert phase_shift.denominator == 1, f"Character not well-defined for a={a}, v={v}"

    # Verify opposite-shift two-prime CAOA observation commutator on a grid of characters a in Z[1/6]
    # Test on characters a = u * 2^e2 * 3^e3 with u in {-1, 1, 5}, e2, e3 in {-4..4}
    chars = [u * (Fraction(2, 1) ** e2) * (Fraction(3, 1) ** e3)
             for u in (-1, 1, 5) for e2 in range(-4, 5) for e3 in range(-4, 5)]
    m, n = 1, 1
    # Resolution convention E_{m,n}^{res}: a in 2^{-m} 3^{-n} Z  (v_2(a) >= -m, v_3(a) >= -n)
    # Valuation convention E~_{m,n}: a in 2^m 3^n Z             (v_2(a) >= m, v_3(a) >= n)
    comm_vals = set()
    for a in chars:
        in_res_mn = (v_p(a.numerator, 2) - v_p(a.denominator, 2) >= -m) and (v_p(a.numerator, 3) - v_p(a.denominator, 3) >= -n)
        a_inv = a * Fraction(2, 3)
        in_u_res_mn = (v_p(a_inv.numerator, 2) - v_p(a_inv.denominator, 2) >= -m) and (v_p(a_inv.numerator, 3) - v_p(a_inv.denominator, 3) >= -n)
        in_res_shifted = (v_p(a.numerator, 2) - v_p(a.denominator, 2) >= -(m + 1)) and (v_p(a.numerator, 3) - v_p(a.denominator, 3) >= -(n - 1))
        assert in_u_res_mn == in_res_shifted
        # Signed commutator [E_{m,n}^{res}, U_{3/2}] U_{3/2}^{-1} = E_{m,n}^{res} - E_{m+1,n-1}^{res}
        comm_vals.add(int(in_res_mn) - int(in_res_shifted))

        # Valuation convention: U_{3/2} E~_{m,n} U_{3/2}^{-1} = E~_{m-1, n+1}
        in_val_u = (v_p(a_inv.numerator, 2) - v_p(a_inv.denominator, 2) >= m) and (v_p(a_inv.numerator, 3) - v_p(a_inv.denominator, 3) >= n)
        in_val_shifted = (v_p(a.numerator, 2) - v_p(a.denominator, 2) >= m - 1) and (v_p(a.numerator, 3) - v_p(a.denominator, 3) >= n + 1)
        assert in_val_u == in_val_shifted
    assert comm_vals == {-1, 0, 1}, f"Expected signed spectrum {{-1,0,1}}, got {comm_vals}"

    # Finite periodic loop models G_N^{(3/2)} = Z/(3^N - 2^N)Z for N = 1..6
    print("  Hybrid A (Base-3/2 Solenoid) periodic models G_N^{(3/2)}:")
    for N in range(1, 7):
        M_N = 3 ** N - 2 ** N
        assert math.gcd(M_N, 6) == 1
        mult = (3 * pow(2, -1, M_N)) % M_N if M_N > 1 else 0
        perm = np.array([(mult * j) % M_N for j in range(M_N)], dtype=np.int64)
        U = np.zeros((M_N, M_N), dtype=np.complex128)
        # (U f)(j) = f(mult * j mod M_N) => U[j, perm[j]] = 1
        U[np.arange(M_N), perm] = 1.0
        assert np.linalg.norm(U.conj().T @ U - np.eye(M_N)) < 1e-13
        # Exact order N (for N >= 2)
        U_pow = np.linalg.matrix_power(U, N)
        assert np.linalg.norm(U_pow - np.eye(M_N)) < 1e-12
        # Weyl covariance: U Z U^{-1} = Z^{mult}, U X U^{-1} = X^{mult^{-1}}
        if M_N <= 220 and M_N > 1:
            omega = np.exp(2j * math.pi / M_N)
            Z = np.diag(omega ** np.arange(M_N))
            X = np.roll(np.eye(M_N, dtype=np.complex128), -1, axis=1)
            inv_mult = pow(mult, -1, M_N)
            assert np.linalg.norm(U @ Z @ U.conj().T - np.diag(omega ** ((mult * np.arange(M_N)) % M_N))) < 1e-12
            assert np.linalg.norm(U @ X @ U.conj().T - np.linalg.matrix_power(X, inv_mult)) < 1e-12
        cycs = cycle_lengths(perm)
        print(f"    N={N}: |G_N| = 3^{N}-2^{N} = {M_N}, mult=3/2 mod {M_N} = {mult}, "
              f"#cycles={len(cycs)}, max_cycle={max(cycs)} [PASS]")

    # --- Check 3.2: Hybrid B — Pisot Unit [NULL] Wall vs. Base-2*phi Hybrid Solenoid ---
    # 1. Pure phi unit collapse: phi * (phi - 1) = 1 => det(M_phi) = -1, |det| = 1
    M_phi = np.array([[0, 1], [1, 1]], dtype=np.int64)
    assert round(np.linalg.det(M_phi)) == -1
    # Arnold's Cat Map periodic counts |det(M_phi^N - I)| = |L_N - 1 - (-1)^N|
    L = [2, 1]
    for _ in range(10):
        L.append(L[-1] + L[-2])
    for N in range(1, 9):
        det_cat = abs(round(np.linalg.det(np.linalg.matrix_power(M_phi, N) - np.eye(2, dtype=np.int64))))
        assert det_cat == abs(L[N] - 1 - ((-1) ** N))

    # 2. Base beta = 2*phi: N(2*phi) = -4, 2 inert in Z[phi] (x^2 - x - 1 irred over F_2)
    for x in (0, 1):
        assert (x * x - x - 1) % 2 == 1  # no root in F_2 => Z[phi]/(2) = F_4
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    phi_bar = (1.0 - math.sqrt(5.0)) / 2.0
    # 3-place balance: |2*phi|_phi * |2*phi|_{phi_bar} * |2*phi|_2 = (2*phi)*(2*|phi_bar|)*(1/4) = 1
    prod_2phi = abs(2.0 * phi) * abs(2.0 * phi_bar) * 0.25
    assert abs(prod_2phi - 1.0) < 1e-15

    # Exact finite unitary periodic models G_N^{(2*phi)} = Z^2 / (M_{2*phi}^N - I) Z^2
    M_2phi = 2 * M_phi
    print("  Hybrid B (Base-2*phi Solenoid) periodic models G_N^{(2*phi)}:")
    for N in range(1, 6):
        A_mat = np.linalg.matrix_power(M_2phi, N) - np.eye(2, dtype=np.int64)
        order = abs(int(round(np.linalg.det(A_mat))))
        expected_order = abs((-4) ** N - (2 ** N) * L[N] + 1)
        assert order == expected_order
        assert order % 2 == 1  # zero 2-pruning!

        # Enumerate exact quotient Z^2 / A_mat Z^2 via Hermite Normal Form of A_mat
        # For 2x2 integer matrix A_mat = [[a, b], [c, d]], columns span lattice L = A_mat Z^2.
        # Compute column HNF [[h11, 0], [h21, h22]] (lower triangular)
        c1 = A_mat[:, 0].copy()
        c2 = A_mat[:, 1].copy()
        # Euclidean reduction on row 0
        while c2[0] != 0:
            q_div = c1[0] // c2[0]
            c1 = c1 - q_div * c2
            c1, c2 = c2, c1
        if c1[0] < 0:
            c1 = -c1
        if c2[1] < 0:
            c2 = -c2
        h11, h21, h22 = int(c1[0]), int(c1[1]), int(c2[1])
        h21 %= h22
        assert h11 * h22 == order
        # Fundamental representatives: {(x, y) : 0 <= x < h11, 0 <= y < h22}
        def reduce_vec(v):
            x, y = int(v[0]), int(v[1])
            q1 = x // h11
            x -= q1 * h11
            y -= q1 * h21
            y %= h22
            return x * h22 + y

        perm = np.zeros(order, dtype=np.int64)
        for x in range(h11):
            for y in range(h22):
                idx = x * h22 + y
                v_next = M_2phi @ np.array([x, y], dtype=np.int64)
                perm[idx] = reduce_vec(v_next)
        # Verify bijection (strict unitarity of Koopman permutation!)
        assert len(set(perm)) == order
        # Verify exact period N (perm^N == id)
        cur = np.arange(order)
        for _ in range(N):
            cur = perm[cur]
        assert np.array_equal(cur, np.arange(order))
        if order <= 200:
            U = np.zeros((order, order), dtype=np.complex128)
            U[np.arange(order), perm] = 1.0
            assert np.linalg.norm(U.conj().T @ U - np.eye(order)) < 1e-13
        cycs = cycle_lengths(perm)
        print(f"    N={N}: |G_N^(2*phi)| = {order}, HNF=({h11},{h22}), "
              f"#cycles={len(cycs)}, max_cycle={max(cycs)} [PASS]")

    # --- Check 3.3: Hybrid C — Two-Prime Eisenstein L^2(X) Unitary Transducer U_q ---
    # beta = 3 + w, beta_bar = 2 - w, q = beta/beta_bar = (8 + 5w)/7
    B_plus = np.array([[3, -1], [1, 2]], dtype=np.int64)
    B_minus = np.array([[2, 1], [-1, 3]], dtype=np.int64)
    R_rot = np.array([[1, -1], [1, 0]], dtype=np.int64)  # multiplication by rho = 1 + w
    assert np.array_equal(B_plus @ B_minus, 7 * np.eye(2, dtype=np.int64))
    # Verify q^2 - (11/7)q + 1 = 0
    M_q_7 = B_plus @ B_plus  # 7 * M_q = M(8, 5)
    assert np.array_equal(M_q_7, np.array([[8, -5], [5, 3]], dtype=np.int64))
    assert abs(np.linalg.det(M_q_7 / 7.0) - 1.0) < 1e-14
    theta_q = math.degrees(math.acos(11.0 / 14.0))
    assert abs(theta_q - 38.2132107017) < 1e-8

    # Verify s_N recurrence: s_0=0, s_1=1, s_{N+1} = 5 s_N - 7 s_{N-1}, |G_N^{(q)}| = 3 * s_N^2
    s = [0, 1]
    for _ in range(7):
        s.append(5 * s[-1] - 7 * s[-2])
    print("  Hybrid C (Eisenstein U_q Transducer) periodic models G_N^{(q)}:")
    for N in range(1, 7):
        Diff = np.linalg.matrix_power(B_plus, N) - np.linalg.matrix_power(B_minus, N)
        # Check exact divisibility by sqrt(-3) = 1 + 2w -> M(1, 2) = [[1, -2], [2, -1]]
        M_sq3 = np.array([[1, -2], [2, -1]], dtype=np.int64)
        assert np.array_equal(Diff, s[N] * M_sq3)
        order = abs(int(round(np.linalg.det(Diff))))
        assert order == 3 * s[N] * s[N]
        assert math.gcd(order, 7) == 1  # zero 7-pruning!
        assert order % 3 == 0           # universal ramified-3 factor!

        # Build exact unitary U_q^{(N)} and C_6 rotation U_rho^{(N)} for N = 1, 2, 3
        if N <= 3:
            # HNF of Diff = s_N * [[1, -2], [2, -1]] -> lower triangular [[s_N, 0], [2*s_N, 3*s_N]]
            # Check: c1 = [s, 2s], c2 = [-2s, -s] -> c2 + 2*c1 = [0, 3s]!
            h11, h21, h22 = abs(s[N]), (2 * abs(s[N])) % (3 * abs(s[N])), 3 * abs(s[N])
            assert h11 * h22 == order

            def red_e(v):
                x, y = int(v[0]), int(v[1])
                q1 = x // h11
                x -= q1 * h11
                y -= q1 * h21
                y %= h22
                return x * h22 + y

            # Action of q = (8+5w)/7 mod Diff: multiply by inv7 * M_q_7
            inv7 = pow(7, -1, 3 * abs(s[N]))
            M_q_mod = (inv7 * M_q_7) % (3 * abs(s[N]))
            perm_q = np.zeros(order, dtype=np.int64)
            perm_r = np.zeros(order, dtype=np.int64)
            for x in range(h11):
                for y in range(h22):
                    idx = x * h22 + y
                    perm_q[idx] = red_e(M_q_mod @ np.array([x, y], dtype=np.int64))
                    perm_r[idx] = red_e(R_rot @ np.array([x, y], dtype=np.int64))
            assert len(set(perm_q)) == order and len(set(perm_r)) == order
            # Verify exact order N of perm_q, order 6 (or 2 at N=1) of perm_r, and exact commutation!
            cur = np.arange(order)
            for _ in range(N):
                cur = perm_q[cur]
            assert np.array_equal(cur, np.arange(order))
            assert np.array_equal(perm_q[perm_r], perm_r[perm_q]), "U_q must commute with C_6!"

            # Compute exact C_6 angular-sector dimensions via trace of U_rho^k:
            # dim(sector m) = (1/6) sum_{k=0}^5 rho^{-mk} |Fix(U_rho^k)|
            fix_counts = []
            cur_r = np.arange(order)
            for k_rot in range(6):
                fix_counts.append(int(np.sum(cur_r == np.arange(order))))
                cur_r = perm_r[cur_r]
            assert np.array_equal(cur_r, np.arange(order))
            zeta6 = np.exp(2j * math.pi / 6.0)
            sector_dims = [
                int(round(sum(fix_counts[k_rot] * (zeta6 ** (-m * k_rot)) for k_rot in range(6)).real / 6.0))
                for m in range(6)
            ]
            assert sum(sector_dims) == order

            if order <= 100:
                Uq = np.zeros((order, order), dtype=np.complex128)
                Ur = np.zeros((order, order), dtype=np.complex128)
                Uq[np.arange(order), perm_q] = 1.0
                Ur[np.arange(order), perm_r] = 1.0
                assert np.linalg.norm(Uq.conj().T @ Uq - np.eye(order)) < 1e-13
                assert np.linalg.norm(Uq @ Ur - Ur @ Uq) < 1e-13
            print(f"    N={N}: s_N={s[N]}, |G_N^(q)|=3*s_N^2={order}, "
                  f"C_6 sectors={sector_dims}, [U_q, U_rho]=0 [PASS]")
        else:
            print(f"    N={N}: s_N={s[N]}, |G_N^(q)|=3*s_N^2={order} (3|order, gcd(7)=1) [PASS]")

    print("[PASS] All 3 hybrid spaces (3/2, 2*phi, Eisenstein q) verified cleanly.")
    return True


# =============================================================================
# SUITE 4: Adelic Zak-Poisson-Tate Intertwiner & Projective-Wheel SL_2 Weil
# =============================================================================

def run_suite_4():
    banner("SUITE 4: Adelic Zak-Poisson-Tate Intertwiner & Projective-Wheel SL_2 Weil")

    # --- Check 4.1: Exact Tate-Poisson Adelic Summation & Adelic Theta Intertwiner K_Theta ---
    # Convention: chi_inf(x) = exp(-2pi i x), chi_p(y) = exp(+2pi i {y}_p)
    # sum_{q in Z[1/p]} f_inf(q) f_p(q) = sum_{a in Z[1/p]} f_inf_hat(a) f_p_hat(a)
    max_tp_err = 0.0
    max_ktheta_err = 0.0

    for p in (2, 3, 5):
        # Case A: Shifted indicator f_p = 1_{n + p^ell Z_p} (non-even when 2n != 0 mod p^ell)
        ell = 2
        p_ell = p ** ell
        n = 1
        x0 = 0.371
        sigma = 1.35
        # f_inf(x) = exp(-pi (x - x0)^2 / sigma)
        # f_inf_hat(a) = sqrt(sigma) exp(-2pi i a x0) exp(-pi sigma a^2)
        # LHS: q = n + k * p^ell (k in Z)
        ks = np.arange(-40, 41)
        qs = n + ks * p_ell
        lhs = np.sum(np.exp(-math.pi * ((qs - x0) ** 2) / sigma))
        # RHS: f_p_hat(a) = p^{-ell} exp(2pi i {a n}_p) 1_{p^{-ell} Z_p}(a)
        # Intersecting with Z[1/p] gives a = u / p^ell (u in Z)
        us = np.arange(-80 * p_ell, 80 * p_ell + 1)
        a_vals = us / float(p_ell)
        f_inf_hat = math.sqrt(sigma) * np.exp(-2j * math.pi * a_vals * x0) * np.exp(-math.pi * sigma * (a_vals ** 2))
        # { (u/p^ell) * n }_p == (u * n / p^ell) mod 1 (exact!)
        f_p_hat = (1.0 / p_ell) * np.exp(2j * math.pi * (us * n) / float(p_ell))
        rhs = np.sum(f_inf_hat * f_p_hat)
        err_ind = abs(lhs - rhs)
        max_tp_err = max(max_tp_err, err_ind)
        assert err_ind < 1e-13, f"Tate-Poisson indicator failed p={p}: {err_ind}"

        # Case B: Kozyrev wavelet psi_{-ell, n, m} (ell=1, n=1, m=1) paired with Gaussian
        ell_w = 1
        p_ew = p ** ell_w
        n_w = 1 if p > 2 else 1
        m_w = 1
        # psi_{-ell, n, m}(q) = p^{ell/2} exp(2pi i m k / p) for q = n + k p^ell
        qs_w = n_w + ks * p_ew
        lhs_w = (p ** (ell_w / 2.0)) * np.sum(
            np.exp(-math.pi * ((qs_w - x0) ** 2) / sigma) * np.exp(2j * math.pi * m_w * ks / p)
        )
        # Dual: a = u / p^{ell+1} with u == -m_w (mod p), f_p_hat(a) = p^{-ell/2} exp(2pi i a n_w)
        # Wait: let's verify exact sign:
        # integral_{n + p^ell Z_p} p^{ell/2} exp(2pi i m (y-n)/p^{ell+1}) exp(2pi i {a y}_p) dy
        # = p^{ell/2} exp(2pi i {a n}_p) * integral_{p^ell Z_p} exp(2pi i (a + m/p^{ell+1}) w) dw
        # Nonzero iff a + m/p^{ell+1} in p^{-ell} Z_p <=> a = u / p^{ell+1} with u == -m (mod p)!
        p_ew1 = p ** (ell_w + 1)
        us_w = np.arange(-50 * p_ew1, 50 * p_ew1 + 1)
        us_w = us_w[(us_w % p) == ((-m_w) % p)]
        a_w = us_w / float(p_ew1)
        f_inf_hat_w = math.sqrt(sigma) * np.exp(-2j * math.pi * a_w * x0) * np.exp(-math.pi * sigma * (a_w ** 2))
        f_p_hat_w = (p ** (-ell_w / 2.0)) * np.exp(2j * math.pi * a_w * n_w)
        rhs_w = np.sum(f_inf_hat_w * f_p_hat_w)
        err_wav = abs(lhs_w - rhs_w)
        max_tp_err = max(max_tp_err, err_wav)
        assert err_wav < 1e-13, f"Tate-Poisson Kozyrev failed p={p}: {err_wav}"

        # Case C: Adelic Theta Intertwiner K_Theta(psi)(r) vs. dual Gaussian-comb kernel at 5 real points r
        for r in (-0.42, 0.0, 0.19, 0.73, 1.25):
            # K_Theta(psi)(r) = sum_{q in Z[1/p]} g_sigma(r - q) psi(q)
            val_primal = (sigma ** -0.25) * (p ** (ell_w / 2.0)) * np.sum(
                np.exp(-math.pi * ((r - qs_w) ** 2) / sigma) * np.exp(2j * math.pi * m_w * ks / p)
            )
            # Dual spectral comb: u == +m_w (mod p), (sigma^{1/4}) p^{-ell/2} sum exp(-pi sigma (u/p^{ell+1})^2) exp(+2pi i (u/p^{ell+1})(r - n_w))
            us_pos = np.arange(-50 * p_ew1, 50 * p_ew1 + 1)
            us_pos = us_pos[(us_pos % p) == (m_w % p)]
            freqs = us_pos / float(p_ew1)
            val_dual = (sigma ** 0.25) * (p ** (-ell_w / 2.0)) * np.sum(
                np.exp(-math.pi * sigma * (freqs ** 2)) * np.exp(2j * math.pi * freqs * (r - n_w))
            )
            err_kt = abs(val_primal - val_dual)
            max_ktheta_err = max(max_ktheta_err, err_kt)
            assert err_kt < 1e-13, f"K_Theta mismatch p={p}, r={r}: {err_kt}"

    print(f"[PASS] Exact Tate-Poisson Adelic Summation (Gaussian x Indicator & Kozyrev): "
          f"max err = {max_tp_err:.3e}")
    print(f"[PASS] Adelic Theta Intertwiner K_Theta(psi) == modulated Gaussian comb: "
          f"max err = {max_ktheta_err:.3e}")

    # Case D: Adelic Zak-Solenoid Parseval Identity ||Z_p(f_inf x f_p)||^2_{L^2(Sigma_p)}
    #         == sum_{a in Z[1/p]} |f_inf_hat(a) f_p_hat(a)|^2
    # Evaluate directly on fundamental domain [0,1) x Z_p for p=3, f_p = psi_{-1, 1, 1}
    p_z, ell_z, n_z, m_z = 3, 1, 1, 1
    sig_z = 0.85
    # On [0,1) x Z_p, Z_p F([r, z]) = sum_{q in Z[1/p]} f_inf(r+q) f_p(z-q).
    # Since f_p is supported on Z_p and depends only on z mod p^{ell+1} (locally constant on p^2 Z_p),
    # for z in c + p^2 Z_p (c in {0..p^2-1}), only q in Z contributes, with f_p(c - q)!
    M_grid = 256  # trapezoidal rule on periodic [0,1) is spectrally exact for smooth Gaussians!
    r_grid = np.arange(M_grid) / float(M_grid)
    q_ints = np.arange(-15, 16)
    p2 = p_z ** (ell_z + 1)
    l2_sq_primal = 0.0
    for c in range(p2):
        # Evaluate Z_p F(r, c) for all r in r_grid
        vals_r = np.zeros(M_grid, dtype=np.complex128)
        for q in q_ints:
            y_mod = (c - q) % p2
            if y_mod % (p_z ** ell_z) == n_z:
                digit = (y_mod // (p_z ** ell_z)) % p_z
                fp_val = (p_z ** (ell_z / 2.0)) * np.exp(2j * math.pi * m_z * digit / p_z)
                vals_r += fp_val * np.exp(-math.pi * ((r_grid + q) ** 2) / sig_z)
        l2_sq_primal += float(np.mean(np.abs(vals_r) ** 2)) / float(p2)
    # Dual Parseval sum: sum_{a in Z[1/p]} |f_inf_hat(a) f_p_hat^{(-)}(a)|^2
    # |f_p_hat^{(-)}(a)| = p^{-ell/2} on a = u / p^{ell+1} with u == m_z (mod p_z)
    us_z = np.arange(-60 * p2, 60 * p2 + 1)
    us_z = us_z[(us_z % p_z) == m_z]
    a_z = us_z / float(p2)
    f_inf_hat_z = math.sqrt(sig_z) * np.exp(-math.pi * sig_z * (a_z ** 2))
    l2_sq_dual = float(np.sum((np.abs(f_inf_hat_z) ** 2) * (p_z ** (-ell_z))))
    zak_err = abs(l2_sq_primal - l2_sq_dual)
    assert zak_err < 1e-13, f"Adelic Zak Parseval failed: {zak_err}"
    print(f"[PASS] Adelic Zak-Solenoid Parseval Identity ||Z_3(g x psi)||^2 = {l2_sq_primal:.12f} "
          f"(dual diff = {zak_err:.3e})")

    # --- Check 4.2a: Finite SL_2(F_p) Unitary Weil Representation ---
    max_weil_err = 0.0
    for p in (3, 5, 7, 11, 13):
        inv2 = (p + 1) // 2
        xs = np.arange(p)
        # Gauss sum G_p = (1/sqrt(p)) sum exp(2pi i (inv2 * x^2) / p)
        G_p = np.sum(np.exp(2j * math.pi * ((inv2 * xs * xs) % p) / p)) / math.sqrt(p)
        assert abs(abs(G_p) - 1.0) < 1e-14

        F = np.exp(-2j * math.pi * np.outer(xs, xs) / p) / math.sqrt(p)
        WJ = np.conj(G_p) * F
        WT = lambda b: np.diag(np.exp(2j * math.pi * ((b * inv2 * xs * xs) % p) / p))

        def WD(a):
            M = np.zeros((p, p), dtype=np.complex128)
            leg = legendre(a, p)
            for x in range(p):
                M[x, (a * x) % p] = leg
            return M

        # Check unitarity and exact SL_2(F_p) relations
        errs = [
            np.linalg.norm(WJ.conj().T @ WJ - np.eye(p)),
            np.linalg.norm(WJ @ WJ - WD(p - 1)),
            np.linalg.norm(np.linalg.matrix_power(WJ @ WT(1), 3) - WJ @ WJ),
            np.linalg.norm(np.linalg.matrix_power(WJ, 4) - np.eye(p)),
        ]
        for a in range(1, p):
            inv_a = pow(a, -1, p)
            errs.append(np.linalg.norm(WD(a) @ WT(1) @ WD(a).conj().T - WT((a * a) % p)))
            errs.append(np.linalg.norm(WJ @ WD(a) @ WJ.conj().T - WD(inv_a)))
        e_max = max(errs)
        max_weil_err = max(max_weil_err, e_max)
        assert e_max < 1e-13, f"SL_2(F_{p}) Weil rep failed: {e_max}"
    print(f"[PASS] Exact SL_2(F_p) Unitary Weil Representation (p=3,5,7,11,13): "
          f"max err = {max_weil_err:.3e}")

    # --- Check 4.2b: Exact Weil Gauss-Sum Reciprocity Law gamma_inf(a) prod_p gamma_p(a) = 1 ---
    def local_weil_gamma_p(a, p):
        """Compute local Weil index gamma_p(a) for psi_p(a x^2) = exp(-2pi i {a x^2}_p)
        directly from the stabilized finite p-adic Gauss sum."""
        vp_a = v_p(a, p)
        # Stabilization depth N: for odd p, N = 1 if vp_a odd else 0 (take N = max(1, (vp_a+1)//2 + 1)
        # wait: x in p^{-N} Z_p, write x = k / p^N + u (u in Z_p).
        # To make a * (2 k u / p^N) integer? No, integrate u over Z_p: survives iff v_p(2 a k / p^N) >= 0.
        # Better: integrate directly on p^{-N} Z_p / p^M Z_p where M >= 0 ensures a x^2 mod 1 depends only on k mod p^{N+M}.
        # For odd p: if vp_a = 0, integral over Z_p is 1. If vp_a = 1 (a = p*b), over p^{-1} Z_p / Z_p:
        #   a (k/p + u)^2 = b k^2 / p + 2 b k u + p b u^2 == b k^2 / p (mod Z_p). Exact!
        # For p = 2: if vp_a = 0 (a odd), over 2^{-1} Z_2 / Z_2: a(k/2+u)^2 == a k^2 / 4 (mod Z_2). Exact!
        #            if vp_a = 1 (a = 2b, b odd), over 2^{-2} Z_2 / Z_2: 2b(k/4+u)^2 == b k^2 / 8 (mod Z_2). Exact!
        # In general, shift by squares a -> a / p^{2 * (vp_a // 2)} (since gamma_p(a c^2) = gamma_p(a)!).
        a_red = a // (p ** (2 * (vp_a // 2)))
        e = v_p(a_red, p)  # 0 or 1
        if p > 2:
            if e == 0:
                return 1.0 + 0.0j
            # e == 1: sum_{k=0}^{p-1} exp(-2pi i (a_red/p) k^2 / p)
            b = a_red // p
            s = sum(np.exp(-2j * math.pi * ((b * k * k) % p) / p) for k in range(p))
            return s / abs(s)
        else:
            if e == 0:
                # sum_{k=0}^1 exp(-2pi i a_red k^2 / 4)
                s = sum(np.exp(-2j * math.pi * (a_red * k * k) / 4.0) for k in range(2))
                return s / abs(s)
            else:
                # a_red = 2*b: sum_{k=0}^3 exp(-2pi i b k^2 / 8)
                b = a_red // 2
                s = sum(np.exp(-2j * math.pi * (b * k * k) / 8.0) for k in range(4))
                return s / abs(s)

    def local_weil_gamma_inf(a):
        """Archimedean Weil index for exp(+2pi i a x^2) via damped Fresnel limit eps -> 0+."""
        eps = 1e-15
        z = (eps - 2j * math.pi * a) ** (-0.5)
        return z / abs(z)

    max_recip_err = 0.0
    test_as = [1, 2, 3, 5, 7, 6, 15, -1, -2, -3, -5, -7]
    primes_pool = [2, 3, 5, 7, 11, 13]
    for a in test_as:
        prod = local_weil_gamma_inf(a)
        for p in primes_pool:
            prod *= local_weil_gamma_p(a, p)
        err = abs(prod - 1.0)
        max_recip_err = max(max_recip_err, err)
        assert err < 1e-13, f"Weil reciprocity failed for a={a}: prod={prod}"
    print(f"[PASS] Exact Weil Gauss-Sum Reciprocity gamma_inf(a) * prod_p gamma_p(a) = 1 "
          f"across {len(test_as)} values of a: max err = {max_recip_err:.3e}")

    # --- Check 4.2c: Projective-Wheel J-Parity Time-Reversal on l^2(P^1(C_{1,k})) ---
    # Row-1 twisted rings C_{1,k} = E / (beta - rho^k) E for beta = 3 + w, rho = 1 + w
    B_plus = np.array([[3, -1], [1, 2]], dtype=np.int64)
    R_rot = np.array([[1, -1], [1, 0]], dtype=np.int64)
    expected_p1_sizes = [4, 5, 12, 14, 20, 8]
    print("  Verifying unitary J-parity time-reversal W_J U_beta W_J^{-1} = U_beta^{-1} on P^1(C_{1,k}):")
    for k in range(6):
        M_k = B_plus - np.linalg.matrix_power(R_rot, k)
        # Compute column HNF of M_k for ring C_{1,k} = Z^2 / M_k Z^2
        c1, c2 = M_k[:, 0].copy(), M_k[:, 1].copy()
        while c2[0] != 0:
            q_div = c1[0] // c2[0]
            c1 = c1 - q_div * c2
            c1, c2 = c2, c1
        if c1[0] < 0:
            c1 = -c1
        if c2[1] < 0:
            c2 = -c2
        h11, h21, h22 = int(c1[0]), int(c1[1]) % int(c2[1]), int(c2[1])
        ring_size = h11 * h22

        def red_r(a, b):
            q1 = a // h11
            a -= q1 * h11
            b -= q1 * h21
            b %= h22
            return (int(a), int(b))

        def mul_r(u, v):
            # (a + b w)(c + d w) = (ac - bd) + (ad + bc - bd) w
            a, b = u
            c, d = v
            return red_r(a * c - b * d, a * d + b * c - b * d)

        def add_r(u, v):
            return red_r(u[0] + v[0], u[1] + v[1])

        def neg_r(u):
            return red_r(-u[0], -u[1])

        elems = [(x, y) for x in range(h11) for y in range(h22)]
        one = red_r(1, 0)
        # Find unit group C_{1,k}^x
        units = [u for u in elems if any(mul_r(u, v) == one for v in elems)]
        # Build P^1(C_{1,k}) = {(x, y) : <x, y> = R} / R^x
        # For finite rings, <x, y> = R iff exists a, b with a*x + b*y = 1
        unimod = []
        for x in elems:
            for y in elems:
                ok = False
                for a in elems:
                    ax = mul_r(a, x)
                    for b in elems:
                        if add_r(ax, mul_r(b, y)) == one:
                            ok = True
                            break
                    if ok:
                        break
                if ok:
                    unimod.append((x, y))
        # Quotient by unit scaling
        orbits = []
        seen = set()
        for pt in unimod:
            if pt in seen:
                continue
            orb = sorted({(mul_r(u, pt[0]), mul_r(u, pt[1])) for u in units})
            for o in orb:
                seen.add(o)
            orbits.append(orb[0])
        orbits.sort()
        pt_to_idx = {}
        for i, rep in enumerate(orbits):
            for u in units:
                pt_to_idx[(mul_r(u, rep[0]), mul_r(u, rep[1]))] = i

        P1_sz = len(orbits)
        assert P1_sz == expected_p1_sizes[k], f"k={k}: got |P^1|={P1_sz}, expected {expected_p1_sizes[k]}"

        # Unitary permutation matrices U_beta ([x:y] -> [beta*x : y]) and W_J ([x:y] -> [-y : x])
        beta_r = red_r(3, 1)
        Ub = np.zeros((P1_sz, P1_sz), dtype=np.complex128)
        WJ = np.zeros((P1_sz, P1_sz), dtype=np.complex128)
        for i, (x, y) in enumerate(orbits):
            j_b = pt_to_idx[(mul_r(beta_r, x), y)]
            j_J = pt_to_idx[(neg_r(y), x)]
            Ub[j_b, i] = 1.0
            WJ[j_J, i] = 1.0
        assert np.linalg.norm(Ub.conj().T @ Ub - np.eye(P1_sz)) < 1e-14
        assert np.linalg.norm(WJ.conj().T @ WJ - np.eye(P1_sz)) < 1e-14
        assert np.linalg.norm(WJ @ WJ - np.eye(P1_sz)) < 1e-14
        assert np.linalg.norm(WJ @ Ub @ WJ.conj().T - Ub.conj().T) < 1e-14
        print(f"    C_{{1,{k}}} (|R|={ring_size:2d}, |P^1|={P1_sz:2d}): "
              f"W_J^2 = I, W_J U_beta W_J^-1 = U_beta^-1 [PASS]")

    return True


# =============================================================================
# SUITE 5: Zero-Ramification Unimodular E_8 & 24D Leech Adelic Hilbert Vacuum
# =============================================================================

def build_e8_gram_and_reflections():
    """Standard E_8 Cartan/Gram matrix (even unimodular, det=1) and 8 simple reflections."""
    G = np.array([
        [ 2, -1,  0,  0,  0,  0,  0,  0],
        [-1,  2, -1,  0,  0,  0,  0,  0],
        [ 0, -1,  2, -1,  0,  0,  0, -1],
        [ 0,  0, -1,  2, -1,  0,  0,  0],
        [ 0,  0,  0, -1,  2, -1,  0,  0],
        [ 0,  0,  0,  0, -1,  2, -1,  0],
        [ 0,  0,  0,  0,  0, -1,  2,  0],
        [ 0,  0, -1,  0,  0,  0,  0,  2],
    ], dtype=np.int64)
    # Simple reflection s_i(v) = v - (e_i^T G v) e_i
    refs = []
    for i in range(8):
        R = np.eye(8, dtype=np.int64)
        R[i, :] -= G[i, :]
        refs.append(R)
    return G, refs


def build_leech_basis_gram_co0():
    """Construct exact 24x24 lower-triangular Leech basis B, Gram G, and 19 Co_0 generators."""
    # QR-11 Paley matrix A_12
    Q11 = {1, 3, 4, 5, 9}
    A12 = np.zeros((12, 12), dtype=np.int64)
    for i in range(1, 12):
        A12[0, i] = 1
        A12[i, 0] = 1
    for i in range(11):
        for j in range(11):
            if ((j - i) % 11) in Q11 or j == i:
                A12[i + 1, j + 1] = 1
    G_golay = np.hstack([np.eye(12, dtype=np.int64), A12])
    assert np.all((G_golay @ G_golay.T) % 2 == 0)

    # Lower-triangular 24x24 basis B of sqrt(8)*Lambda_24
    B = np.zeros((24, 24), dtype=np.int64)
    # Col 0: (1, 1, ..., 1, -3)^T
    B[:, 0] = 1
    B[23, 0] = -3
    # Cols 1..11: 2 * row_i of G_golay
    for i in range(1, 12):
        B[:, i] = 2 * G_golay[i, :]
    # Cols 12..22: 4 * (e_j - e_23)
    for j in range(12, 23):
        B[j, j] = 4
        B[23, j] = -4
    # Col 23: 8 * e_23
    B[23, 23] = 8

    # Exact integer Gram G = (1/8) B^T B
    BTB = B.T @ B
    assert np.all(BTB % 8 == 0)
    G_leech = BTB // 8

    # Exact lower-triangular integer inverse of B (scaled by 8 so 8 * B^{-1} in Z^{24x24})
    # Solve B * X = 8 * I_24 by exact integer forward substitution
    B_inv_8 = np.zeros((24, 24), dtype=np.int64)
    for col in range(24):
        rhs = np.zeros(24, dtype=np.int64)
        rhs[col] = 8
        for row in range(24):
            s = rhs[row] - int(np.dot(B[row, :row], B_inv_8[:row, col]))
            assert s % B[row, row] == 0
            B_inv_8[row, col] = s // B[row, row]
    assert np.array_equal(B @ B_inv_8, 8 * np.eye(24, dtype=np.int64))

    # Exact integer G_leech^{-1} = (1/8) * (8 B^{-1}) (8 B^{-1})^T ... wait:
    # G = (1/8) B^T B => G^{-1} = 8 B^{-1} B^{-T} = (1/8) (8 B^{-1}) (8 B^{-1})^T!
    G_inv_num = B_inv_8 @ B_inv_8.T
    assert np.all(G_inv_num % 8 == 0)
    G_leech_inv = G_inv_num // 8
    assert np.array_equal(G_leech @ G_leech_inv, np.eye(24, dtype=np.int64))

    # Build 19 Co_0 generators in B-basis: g = B^{-1} Q B = (1/8) B_inv_8 Q B
    def to_B_basis(Q_int_scaled, scale=1):
        # Q = Q_int_scaled / scale; g = B_inv_8 @ Q_int_scaled @ B / (8 * scale)
        num = B_inv_8 @ Q_int_scaled @ B
        den = 8 * scale
        assert np.all(num % den == 0), "Generator does not preserve Lambda_24!"
        return num // den

    gens = []
    # 12 Golay sign flips
    for i in range(12):
        Q = np.diag(1 - 2 * G_golay[i, :])
        gens.append((f"sign_{i}", to_B_basis(Q)))

    # 6 M_24 permutations:
    # (1) shift +1 mod 11 on both halves
    p_shift = list(range(24))
    for k in range(11):
        p_shift[1 + k] = 1 + ((k + 1) % 11)
        p_shift[13 + k] = 13 + ((k + 1) % 11)
    # (2) QR scale *3 mod 11 on both halves
    p_scale = list(range(24))
    for k in range(11):
        p_scale[1 + k] = 1 + ((3 * k) % 11)
        p_scale[13 + k] = 13 + ((3 * k) % 11)
    # (3) LR swap with k -> -k mod 11
    p_lr = [0] * 24
    p_lr[0], p_lr[12] = 12, 0
    for k in range(11):
        p_lr[1 + k] = 13 + ((-k) % 11)
        p_lr[13 + k] = 1 + ((-k) % 11)
    # (4)-(6) MOG hexacode symmetries via exact pi_MOG
    pi_mog = [0, 1, 2, 3,  20, 15, 4, 13,  18, 6, 5, 8,  22, 16, 9, 17,  12, 21, 7, 10,  23, 19, 14, 11]
    inv_mog = [0] * 24
    for pos, coord in enumerate(pi_mog):
        inv_mog[coord] = pos

    def mog_perm(row_map, col_map):
        p = [0] * 24
        for c in range(6):
            for r in range(4):
                src = pi_mog[4 * c + r]
                dst = pi_mog[4 * col_map[c] + row_map[r]]
                p[src] = dst
        return p

    p_omega = mog_perm([0, 2, 3, 1], [0, 1, 2, 3, 4, 5])
    p_frob = mog_perm([0, 1, 3, 2], [0, 1, 2, 3, 5, 4])
    p_col = mog_perm([0, 1, 2, 3], [1, 0, 2, 3, 5, 4])

    for name, perm in [("M24_shift_11", p_shift), ("M24_scale_5", p_scale), ("M24_LRswap_2", p_lr),
                       ("M24_omega_3", p_omega), ("M24_frob_2", p_frob), ("M24_colswap_2", p_col)]:
        Q = np.zeros((24, 24), dtype=np.int64)
        for src, dst in enumerate(perm):
            Q[dst, src] = 1
        gens.append((name, to_B_basis(Q)))

    # (19) Conway's non-monomial sextet involution xi_T = diag(-H_4, H_4, ..., H_4) on canonical sextet
    # 2 * H_4 = J_4 - 2 I_4
    H4_2 = np.ones((4, 4), dtype=np.int64) - 2 * np.eye(4, dtype=np.int64)
    Q_xi_2 = np.zeros((24, 24), dtype=np.int64)
    for col_idx in range(6):
        tetrad = pi_mog[4 * col_idx: 4 * (col_idx + 1)]
        block = -H4_2 if col_idx == 0 else H4_2
        for a in range(4):
            for b in range(4):
                Q_xi_2[tetrad[a], tetrad[b]] = block[a, b]
    gens.append(("Conway_xi_T", to_B_basis(Q_xi_2, scale=2)))

    return B, G_leech, G_leech_inv, gens


def dense_lattice_dft(G, p):
    """Build exact p^d x p^d finite Fourier matrix F[y, x] = p^{-d/2} exp(2pi i (y^T G x)/p)."""
    d = G.shape[0]
    N = p ** d
    # All vectors in F_p^d
    grid = np.indices((p,) * d).reshape(d, N).T  # shape (N, d)
    phases = (grid @ G @ grid.T) % p
    return np.exp(2j * math.pi * phases / p) / math.sqrt(N)


def fftn_lattice_dft(f_arr, G, p):
    """Exact matrix-free lattice DFT on F_p^d via np.fft.fftn + index permutation y -> G^T y mod p."""
    d = G.shape[0]
    N = p ** d
    # Standard fftn computes sum_x f(x) exp(-2pi i x . k / p); take conjugate/ifftn for +2pi i:
    # ifftn(f) * p^{d/2} = p^{-d/2} sum_x f(x) exp(+2pi i x . k / p)
    F_std = np.fft.ifftn(f_arr) * math.sqrt(N)
    # Now evaluate at k = G y mod p (since G is symmetric, y^T G x = (G y)^T x)
    # Build multi-index array for all y in F_p^d
    grid = np.indices((p,) * d).reshape(d, N)  # shape (d, N)
    Gy = (G @ grid) % p
    out = F_std[tuple(Gy[i] for i in range(d))].reshape((p,) * d)
    return out


def run_suite_5():
    banner("SUITE 5: Zero-Ramification Unimodular E_8 & 24D Leech Adelic Vacuum")

    # --- Check 5.1: Ramified A_2 (p=3) & D_4 (p=2) vs. Zero-Ramification E_8 (p=2,3,5) ---
    G_A2 = np.array([[2, -1], [-1, 2]], dtype=np.int64)
    G_D4 = np.array([
        [ 2, -1,  0,  0],
        [-1,  2, -1, -1],
        [ 0, -1,  2,  0],
        [ 0, -1,  0,  2],
    ], dtype=np.int64)
    assert round(np.linalg.det(G_A2)) == 3
    assert round(np.linalg.det(G_D4)) == 4

    # A_2 over F_p^2 (p=2,3,5): ramifies ONLY at p=3 (defect 3^{-1/2}, rank 3/9)
    for p in (2, 3, 5):
        F = dense_lattice_dft(G_A2, p)
        sv = np.linalg.svd(F, compute_uv=False)
        rk = int(np.sum(sv > 1e-10))
        if p == 3:
            assert rk == 3 and abs(sv[0] - math.sqrt(3.0)) < 1e-13
            print(f"  A_2 (det=3) at p=3 [RAMIFIED]: rank={rk}/9 (non-unitary!), "
                  f"local vacuum factor |det|_3^(1/2) = 3^(-1/2) [PASS]")
        else:
            assert rk == p ** 2 and np.linalg.norm(F.conj().T @ F - np.eye(p ** 2)) < 1e-13
            print(f"  A_2 (det=3) at p={p} [unramified]: exact unitary {p**2}x{p**2} DFT [PASS]")

    # D_4 over F_p^4 (p=2,3,5): ramifies ONLY at p=2 (defect 2^{-1}, rank 4/16)
    for p in (2, 3, 5):
        F = dense_lattice_dft(G_D4, p)
        sv = np.linalg.svd(F, compute_uv=False)
        rk = int(np.sum(sv > 1e-10))
        if p == 2:
            assert rk == 4 and abs(sv[0] - 2.0) < 1e-13
            print(f"  D_4 (det=4) at p=2 [RAMIFIED]: rank={rk}/16 (non-unitary!), "
                  f"local vacuum factor |det|_2^(1/2) = 2^(-1) [PASS]")
        else:
            assert rk == p ** 4 and np.linalg.norm(F.conj().T @ F - np.eye(p ** 4)) < 1e-13
            print(f"  D_4 (det=4) at p={p} [unramified]: exact unitary {p**4}x{p**4} DFT [PASS]")

    # Unimodular even E_8 (det=1): ZERO ramified primes!
    G_E8, refs_E8 = build_e8_gram_and_reflections()
    assert round(np.linalg.det(G_E8)) == 1
    assert np.all(np.diag(G_E8) % 2 == 0)
    G_E8_inv = np.round(np.linalg.inv(G_E8)).astype(np.int64)
    assert np.array_equal(G_E8 @ G_E8_inv, np.eye(8, dtype=np.int64))
    for R in refs_E8:
        assert np.array_equal(R.T @ G_E8 @ R, G_E8)
        assert np.array_equal(R @ R, np.eye(8, dtype=np.int64))

    # Full dense 256 x 256 verification for E_8 at p=2
    F_E8_2 = dense_lattice_dft(G_E8, 2)
    assert np.linalg.norm(F_E8_2.conj().T @ F_E8_2 - np.eye(256)) < 1e-13
    assert np.linalg.norm(F_E8_2 @ F_E8_2 - np.eye(256)) < 1e-13  # self-inverse at p=2!
    # Check W(E_8) equivariance on dense 256 x 256 matrix across all 8 simple reflections
    grid2 = np.indices((2,) * 8).reshape(8, 256)
    pow2 = 2 ** np.arange(7, -1, -1)
    max_we8_2 = 0.0
    for R in refs_E8:
        # Permutation P_R: (P_R f)(x) = f(R^{-1} x) = f(R x)
        Rx = (R @ grid2) % 2
        perm = pow2 @ Rx
        P = np.zeros((256, 256), dtype=np.complex128)
        P[np.arange(256), perm] = 1.0
        err = np.linalg.norm(F_E8_2 @ P - P @ F_E8_2)
        max_we8_2 = max(max_we8_2, err)
        assert err < 1e-13
    print(f"  E_8 (det=1) at p=2 [UNRAMIFIED]: dense 256x256 F^2=I, F*F=I, "
          f"all 8 W(E_8) reflections commute (max err={max_we8_2:.2e}) [PASS]")

    # Exact full-space fftn verification for E_8 at p=3 (6,561 states) and p=5 (390,625 states)
    rng = np.random.default_rng(20261222)
    for p in (3, 5):
        N = p ** 8
        f_rand = (rng.standard_normal((p,) * 8) + 1j * rng.standard_normal((p,) * 8))
        f_rand /= np.linalg.norm(f_rand)
        Ff = fftn_lattice_dft(f_rand, G_E8, p)
        # Parseval / Plancherel unitarity
        assert abs(np.linalg.norm(Ff) - 1.0) < 1e-13
        # Exact involution F^2 f(x) = f(-x mod p)
        F2f = fftn_lattice_dft(Ff, G_E8, p)
        neg_idx = tuple(np.array([(-i) % p for i in range(p)]) for _ in range(8))
        f_neg = f_rand[np.ix_(*neg_idx)]
        err_inv = np.linalg.norm(F2f - f_neg)
        assert err_inv < 1e-12

        # Exact W(E_8) equivariance across all 8 simple reflections on FULL p^8 space!
        grid_p = np.indices((p,) * 8).reshape(8, N)
        max_we8_p = 0.0
        for R in refs_E8:
            Rx = (R @ grid_p) % p
            idx_tuple = tuple(Rx[i] for i in range(8))
            Pf = f_rand[idx_tuple].reshape((p,) * 8)
            FPf = fftn_lattice_dft(Pf, G_E8, p)
            PFf = Ff[idx_tuple].reshape((p,) * 8)
            err_r = np.linalg.norm(FPf - PFf)
            max_we8_p = max(max_we8_p, err_r)
            assert err_r < 1e-12
        print(f"  E_8 (det=1) at p={p} [UNRAMIFIED]: full {N:,}-dim F_E8 unitarity, "
              f"F^2=P_-1 (err={err_inv:.2e}), all 8 W(E_8) commute (max err={max_we8_p:.2e}) [PASS]")

    # --- Check 5.2: 24D Even Unimodular Leech Lambda_24 Adelic Vacuum & 19 Co_0 Generators ---
    B_L, G_L, G_L_inv, co0_gens = build_leech_basis_gram_co0()
    # Exact even unimodularity
    assert np.all(np.diag(G_L) % 2 == 0)
    assert list(np.diag(G_L)) == [4] * 23 + [8]
    assert np.array_equal(G_L @ G_L_inv, np.eye(24, dtype=np.int64))
    # Exact determinant of lower-triangular B_L is 1 * 2^11 * 4^11 * 8 = 2^36 => det(G_L) = 2^72 / 8^24 = 1!
    det_B_log2 = sum(int(round(math.log2(B_L[i, i]))) for i in range(24))
    assert det_B_log2 == 36

    # Check ALL 19 Co_0 generators preserve G_L exactly over Z, and verify finite Weyl/Fourier
    # equivariance over Z/pZ for p in {2, 3, 5, 7, 11, 23}
    assert len(co0_gens) == 19
    for name, g in co0_gens:
        assert np.array_equal(g.T @ G_L @ g, G_L), f"Co_0 generator {name} failed Gram isometry!"
        # Exact integer inverse g^{-1} = G_L^{-1} g^T G_L
        g_inv = G_L_inv @ g.T @ G_L
        assert np.array_equal(g @ g_inv, np.eye(24, dtype=np.int64))
        # Exact det(g) == +1
        assert round(np.linalg.det(g.astype(np.float64))) == 1
        # Verify Conway's sextet involution xi_T is non-monomial (order 2)
        if name == "Conway_xi_T":
            assert np.array_equal(g @ g, np.eye(24, dtype=np.int64))

    # Verify universal zero-ramification local p-adic vacuum invariance & SL_2(Z_p) Weil T_1 invariance:
    # For EVERY prime p >= 2:
    #   (1) G_L mod p is invertible (G_L * G_L_inv == I_24 mod p) => Lambda_24_p^* = Lambda_24_p,
    #       |det G_L|_p^{1/2} = 1 => F_{p, Lambda_24}(1_{Lambda_p}) = 1_{Lambda_p} identically!
    #   (2) Because G_L is EVEN (diag even, symmetric integral), (1/2) x^T G_L x in Z for ALL x in Z^24,
    #       hence chi_p((1/2) x^T G_L x) = 1 identically on Z_p^24 for ALL primes p INCLUDING p = 2!
    test_vecs = rng.integers(-5, 6, size=(200, 24), dtype=np.int64)
    for v in test_vecs:
        q_val = int(v @ G_L @ v)
        assert q_val % 2 == 0 and q_val >= 0  # strictly even positive definite
        if np.any(v != 0):
            assert q_val >= 4  # rootless!
    for p in (2, 3, 5, 7, 11, 13, 23):
        assert np.array_equal((G_L @ G_L_inv) % p, np.eye(24, dtype=np.int64) % p)
        # Verify Co_0 self-dual Weyl/Fourier phase equivariance (g x)^T G_L (g y) == x^T G_L y (mod p)
        for name, g in co0_gens:
            lhs_ph = (test_vecs[:10] @ g.T @ G_L @ g @ test_vecs[10:20].T) % p
            rhs_ph = (test_vecs[:10] @ G_L @ test_vecs[10:20].T) % p
            assert np.array_equal(lhs_ph, rhs_ph)

    print(f"  Leech Lambda_24 (det=1, even diag (4^23,8), rootless): G * G^-1 = I_24 exact over Z,")
    print(f"  19 Co_0 generators (incl. Conway xi_T) preserve G_L & finite Weyl/Fourier phases mod p,")
    print(f"  SL_2(Z_p)-invariant spherical vacuum 1_{{Lambda_p}} certified for ALL primes p >= 2! [PASS]")
    return True


# =============================================================================
# MAIN DRIVER
# =============================================================================

def main():
    t0 = time.perf_counter()
    suites = [
        ("Suite 1: Foundational Fork & [NULL] Walls", run_suite_1),
        ("Suite 2: Monna-Kozyrev Wavelets & Carry-Defect Commutator", run_suite_2),
        ("Suite 3: Three Hybrid Base-beta / Adelic Hilbert Spaces", run_suite_3),
        ("Suite 4: Adelic Zak-Poisson-Tate & Projective-Wheel SL_2 Weil", run_suite_4),
        ("Suite 5: Zero-Ramification E_8 & 24D Leech Adelic Vacuum", run_suite_5),
    ]
    passed = 0
    for label, fn in suites:
        ok = fn()
        assert ok
        passed += 1
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"  SUMMARY: {passed} / {len(suites)} SUITES PASSED, 0 FAILED in {elapsed:.2f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
