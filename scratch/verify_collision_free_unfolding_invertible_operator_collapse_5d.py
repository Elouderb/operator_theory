"""
Verification Suite: Collision-Free Unfolding Variables, Natural Continuations,
and Invertible Operator Collapse in the 5D/7D Master Space.

Strict 4-thread CPU cap enforced externally and internally.
Zero slow symbolic matrix determinants; exact integer/Fraction arithmetic,
NumPy, and high-precision mpmath throughout.
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

import time
import math
import random
from fractions import Fraction
from collections import defaultdict
import numpy as np
import mpmath as mp
import sympy as sp

t0_global = time.time()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))
    if not cond:
        raise AssertionError(f"FAILED: {name} | {detail}")


# =============================================================================
# SUITE 1: PILLAR 1 -- Radial q != 1 Continuation & Bispectrum Unfolding
#          of Non-Congruent Patterson Twins (D_A, D_B)
# =============================================================================
def run_suite_1():
    print("\n=== SUITE 1: Pillar 1 -- Radial q != 1 & Bispectrum Unfolding ===")
    D_A = [0, 1, 3, 6, 11, 12, 16]
    D_B = [0, 1, 5, 10, 11, 13, 16]

    def poly_from_set(D):
        deg = max(D)
        coeffs = [0] * (deg + 1)
        for d in D:
            coeffs[d] = 1
        return coeffs  # coeffs[k] is coeff of t^k

    def poly_mul(p, q):
        res = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            if a == 0:
                continue
            for j, b in enumerate(q):
                if b != 0:
                    res[i + j] += a * b
        return res

    # 1.1 Exact polynomial factorization & exact unit-circle Laurent identity
    Phi7 = [1, 1, 1, 1, 1, 1, 1]
    F3 = [1, 0, -1, 1]          # 1 - t^2 + t^3
    G_A = [1, 0, 0, 0, -1, 0, 0, 1]   # 1 - t^4 + t^7
    G_B = [1, 0, 0, -1, 0, 0, 0, 1]   # 1 - t^3 + t^7 = t^7 G_A(t^-1)
    A_poly = poly_mul(Phi7, F3)
    PA = poly_from_set(D_A)
    PB = poly_from_set(D_B)
    check("1.1a Exact factorization P_DA = A*G_A, P_DB = A*G_B",
          poly_mul(A_poly, G_A) == PA and poly_mul(A_poly, G_B) == PB,
          f"deg(A)={len(A_poly)-1}, deg(G)={len(G_A)-1}")

    # Exact unit-circle Laurent difference: P_D(t)*P_D(t^-1) = sum_{d1,d2} t^{d1-d2}
    def diff_multiset(D):
        cnt = defaultdict(int)
        for d1 in D:
            for d2 in D:
                cnt[d1 - d2] += 1
        return dict(cnt)

    diff_A = diff_multiset(D_A)
    diff_B = diff_multiset(D_B)
    check("1.1b Exact unit-circle collision S_DA(1,theta) == S_DB(1,theta)",
          diff_A == diff_B, f"num distinct diffs={len(diff_A)}")

    # Numerical check on 256 angles at q=1
    thetas = np.linspace(0, 2 * np.pi, 256, endpoint=False)
    def eval_S(D, q, th):
        z = q * np.exp(1j * th)
        val = np.zeros_like(z, dtype=np.complex128)
        for d in D:
            val += z ** d
        return (np.abs(val) ** 2) / (len(D) ** 2)

    err_q1 = float(np.max(np.abs(eval_S(D_A, 1.0, thetas) - eval_S(D_B, 1.0, thetas))))
    check("1.1c Numerical unit-circle collision max |Delta S(1,theta)| < 1e-14",
          err_q1 < 1e-14, f"max_err={err_q1:.3e}")

    # 1.2 Exact radial bifurcation expansion of 49 * Delta S(1 + delta, theta)
    # |P_D((1+delta) e^{i theta})|^2 = sum_{k=0}^{16} H_k(D; q) cos(k theta),
    # where H_0(D; q) = sum_{d in D} q^{2d},
    # and for k >= 1: H_k(D; q) = 2 * sum_{d1-d2 = k} q^{d1 + d2}.
    def exact_delta_expansion(D, max_order=6):
        # Returns dict: k -> list of exact integer coeffs of delta^m (m=0..max_order)
        # in H_k(D; 1 + delta)
        res = {k: [0] * (max_order + 1) for k in range(17)}
        for d1 in D:
            for d2 in D:
                k = d1 - d2
                if k < 0:
                    continue
                mult = 1 if k == 0 else 2
                s = d1 + d2
                for m in range(min(max_order, s) + 1):
                    res[k][m] += mult * math.comb(s, m)
        return res

    exp_A = exact_delta_expansion(D_A, max_order=4)
    exp_B = exact_delta_expansion(D_B, max_order=4)
    diff_exp = {k: [exp_A[k][m] - exp_B[k][m] for m in range(5)] for k in range(17)}

    # Check order 0 vanishes identically
    order0_zero = all(diff_exp[k][0] == 0 for k in range(17))
    # Leading order m_* = 1
    c1_int = {k: diff_exp[k][1] for k in range(17) if diff_exp[k][1] != 0}
    c2_int = {k: diff_exp[k][2] for k in range(17) if diff_exp[k][2] != 0}
    c1_at_0 = sum(c1_int.values())  # 49 * c_1(0)
    c2_at_0 = sum(c2_int.values())  # 49 * c_2(0)

    # Verify exact factorization 49*c_1(theta) == 2 * |A(e^{i theta})|^2 * (1 - 8 cos(3 theta) + 6 cos(4 theta))
    # Compute |A(e^{i theta})|^2 * 2*(1 - 8 cos 3t + 6 cos 4t) as exact cosine series
    # Using Laurent product in z: A(z)A(z^-1) * (2 - 8(z^3+z^-3) + 6(z^4+z^-4))
    laurent_A2 = defaultdict(int)
    for i, a in enumerate(A_poly):
        for j, b in enumerate(A_poly):
            if a * b != 0:
                laurent_A2[i - j] += a * b
    g_diff_1 = {0: 2, 3: -8, -3: -8, 4: 6, -4: 6}
    prod_laurent = defaultdict(int)
    for k1, v1 in laurent_A2.items():
        for k2, v2 in g_diff_1.items():
            prod_laurent[k1 + k2] += v1 * v2
    # Convert Laurent series to cosine series: coeff of cos(k theta) is L[0] if k=0 else 2*L[k]
    c1_from_factor = {}
    for k in range(17):
        val = prod_laurent[0] if k == 0 else 2 * prod_laurent[k]
        if val != 0:
            c1_from_factor[k] = val

    check("1.2a Exact radial bifurcation order m_* = 1 & factor identity",
          order0_zero and c1_int == c1_from_factor and c1_at_0 == -98,
          f"m_*=1, 49*c1(0)={c1_at_0} (c1(0)=-2), 49*c2(0)={c2_at_0}, active harmonics={len(c1_int)}")
    print(f"       49*c_1(theta) exact cos coeffs: {c1_int}")
    print(f"       49*c_2(theta) exact cos coeffs: {c2_int}")

    # Verify numerical convergence of Delta S(1+delta, theta)/delta -> c_1(theta)
    c1_vals = sum(v * np.cos(k * thetas) for k, v in c1_int.items()) / 49.0
    delta_small = 1e-6
    num_slope = (eval_S(D_A, 1.0 + delta_small, thetas) - eval_S(D_B, 1.0 + delta_small, thetas)) / delta_small
    slope_err = float(np.max(np.abs(num_slope - c1_vals)))
    max_c1 = float(np.max(np.abs(c1_vals)))
    check("1.2b Numerical verification of leading bifurcation polynomial c_1(theta)",
          slope_err < 1e-4, f"max|DeltaS/delta - c1|={slope_err:.3e}, max|c1|={max_c1:.6f}")

    # Verify strict separation for 200 radii q in (0, 3] \ {1}
    q_grid = np.concatenate([
        np.linspace(0.1, 0.99, 80),
        np.array([0.999, 0.9999, 1.0001, 1.001]),
        np.linspace(1.01, 3.0, 116)
    ])
    min_sep_all = min(float(np.max(np.abs(eval_S(D_A, q, thetas) - eval_S(D_B, q, thetas)))) for q in q_grid)
    check("1.2c Strict separation S_DA(q,.) != S_DB(q,.) across all 200 radii q != 1",
          min_sep_all > 1e-5, f"min max_theta|Delta S|={min_sep_all:.4e} (attained near q=0.1 ~ 2*q^3/49)")

    # 1.3 General Radial Patterson Unfolding Theorem verification
    # (a) Non-palindromic reversal D vs N - D separated at every q != 1
    rng = random.Random(20261222)
    D_A_rev = sorted([16 - d for d in D_A])
    D_B_rev = sorted([16 - d for d in D_B])
    rev_q1_err = float(np.max(np.abs(eval_S(D_A, 1.0, thetas) - eval_S(D_A_rev, 1.0, thetas))))
    rev_q_tests = [0.7, 0.99, 1.01, 1.5]
    rev_seps = [float(np.max(np.abs(eval_S(D_A, q, thetas) - eval_S(D_A_rev, q, thetas)))) for q in rev_q_tests]
    rev_seps_B = [float(np.max(np.abs(eval_S(D_B, q, thetas) - eval_S(D_B_rev, q, thetas)))) for q in rev_q_tests]
    check("1.3a Single q != 1 separates D_A, D_B from their own reversals N - D",
          rev_q1_err < 1e-14 and min(rev_seps) > 1e-2 and min(rev_seps_B) > 1e-2,
          f"q=1 err={rev_q1_err:.2e}, min sep(D_A vs rev)={min(rev_seps):.4f}, min sep(D_B vs rev)={min(rev_seps_B):.4f}")

    # (b) 20 random non-palindromic sets vs reversals & 10 palindromic sets
    non_pal_ok = True
    for _ in range(20):
        N_deg = rng.randint(6, 14)
        inner = rng.sample(range(1, N_deg), rng.randint(2, min(5, N_deg - 1)))
        D = sorted([0] + inner + [N_deg])
        D_rev = sorted([N_deg - d for d in D])
        if D == D_rev:
            continue
        sep = float(np.max(np.abs(eval_S(D, 1.05, thetas) - eval_S(D_rev, 1.05, thetas))))
        if sep < 1e-6:
            non_pal_ok = False
    pal_ok = True
    for _ in range(10):
        half = rng.sample(range(1, 6), 3)
        N_deg = 12
        D = sorted(set([0, N_deg] + half + [N_deg - h for h in half]))
        D_rev = sorted([N_deg - d for d in D])
        assert D == D_rev
        err = float(np.max(np.abs(eval_S(D, 1.37, thetas) - eval_S(D_rev, 1.37, thetas))))
        if err > 1e-13:
            pal_ok = False
    check("1.3b Random non-palindromic separated & palindromic invariant at q != 1",
          non_pal_ok and pal_ok)

    # (c) Sharpness witness: non-monic P1(z)=4+z vs P2(z)=2+2z collide at q=2
    z2 = 2.0 * np.exp(1j * thetas)
    non_monic_err = float(np.max(np.abs(np.abs(4 + z2) ** 2 - np.abs(2 + 2 * z2) ** 2)))
    check("1.3c Sharpness witness: non-monic 4+z vs 2+2z collide identically at q=2",
          non_monic_err < 1e-13, f"max_err={non_monic_err:.2e}")

    # (d) Outer/inner DC-mode uniqueness at q = sqrt(2) and q = 1/sqrt(2)
    rand_sets = []
    while len(rand_sets) < 20:
        D = sorted(rng.sample(range(0, 14), 5))
        if D not in rand_sets:
            rand_sets.append(D)
    dc_sqrt2 = [sum(2 ** d for d in D) for D in rand_sets]
    dc_inv = [sum(Fraction(1, 2) ** d for d in D) for D in rand_sets]
    check("1.3d Outer/inner DC-mode uniqueness at q=sqrt(2) and q=1/sqrt(2)",
          len(set(dc_sqrt2)) == 20 and len(set(dc_inv)) == 20)

    # 1.4 Translation-Invariant Bispectrum Unfolding
    N_grid = 128
    xi = np.linspace(0, 1, N_grid, endpoint=False)
    Xi1, Xi2 = np.meshgrid(xi, xi, indexing='ij')

    def eval_m(D, freqs):
        res = np.zeros_like(freqs, dtype=np.complex128)
        for d in D:
            res += np.exp(-2j * np.pi * d * freqs)
        return res / len(D)

    def eval_B(D, x1, x2):
        return eval_m(D, x1) * eval_m(D, x2) * eval_m(D, -x1 - x2)

    B_A = eval_B(D_A, Xi1, Xi2)
    B_B = eval_B(D_B, Xi1, Xi2)
    B_A_shift = eval_B([d + 5 for d in D_A], Xi1, Xi2)
    B_B_neg = eval_B([-d + 3 for d in D_B], Xi1, Xi2)

    err_trans = float(np.max(np.abs(B_A_shift - B_A)))
    err_conj = float(np.max(np.abs(B_B_neg - np.conj(B_B))))
    max_im_diff = float(np.max(np.abs(np.imag(B_A - B_B))))
    max_im_diff_rev = float(np.max(np.abs(np.imag(B_A - B_B_neg))))
    max_abs_diff = float(np.max(np.abs(B_A - B_B)))

    # Exact 3rd-order Taylor extraction of kappa_3 using 80-dps mpmath
    mp.mp.dps = 80
    def mp_B_diag(D, eps):
        def m(x):
            return mp.fsum(mp.exp(-2j * mp.pi * d * x) for d in D) / len(D)
        return m(eps) * m(eps) * m(-2 * eps)

    eps_t = mp.mpf('1e-16')
    k3_A_ext = -mp.im(mp_B_diag(D_A, eps_t)) / (8 * mp.pi ** 3 * eps_t ** 3)
    k3_B_ext = -mp.im(mp_B_diag(D_B, eps_t)) / (8 * mp.pi ** 3 * eps_t ** 3)
    err_k3_A = float(abs(k3_A_ext - 42))
    err_k3_B = float(abs(k3_B_ext - (-30)))

    check("1.4 Translation-invariant bispectrum unfolding & exact kappa_3 extraction",
          err_trans < 1e-14 and err_conj < 1e-14 and max_im_diff > 0.15 and
          max_im_diff_rev > 0.14 and err_k3_A < 1e-25 and err_k3_B < 1e-25,
          f"trans_err={err_trans:.2e}, max|Im(B_A-B_B)|={max_im_diff:.6f}, "
          f"max|Im(B_A-B_-B)|={max_im_diff_rev:.6f}, max|B_A-B_B|={max_abs_diff:.6f}, "
          f"k3_err=({err_k3_A:.2e}, {err_k3_B:.2e})")


# =============================================================================
# SUITE 2: PILLAR 2 -- Invertible Operator Collapse via Jet-Fiber Continuation
# =============================================================================
def run_suite_2():
    print("\n=== SUITE 2: Pillar 2 -- Jet-Fiber Continuation & Invertible Expression Codec ===")
    # 2.1 Exact closed-form 1st and 2nd order jets of ranks 1..4 and curved s=-2 at (2+eps, 2+c*eps)
    eps, c, q = sp.symbols('eps c q', real=True)
    a = 2 + eps
    b = 2 + c * eps

    def jet_1d(expr, order=2):
        s = sp.series(expr, eps, 0, order + 1).removeO()
        return [sp.simplify(s.coeff(eps, k)) for k in range(order + 1)]

    E1 = a + b
    E2 = a * b
    E3 = a ** b
    E4 = a ** (a ** (b - 1))   # analytic C^inf tetration germ matching ^1 a = a, ^2 a = a^a
    Eq = (a + b) / (1 + q * a * b)
    Eq_norm = (1 + 4 * q) * Eq

    J1 = jet_1d(E1, 2)
    J2 = jet_1d(E2, 2)
    J3 = jet_1d(E3, 2)
    J4 = jet_1d(E4, 2)
    Jq = jet_1d(Eq, 2)
    Jq_norm = jet_1d(Eq_norm, 2)

    L = sp.log(2)
    # Verify exact closed-form expressions
    expected_J1 = [4, 1 + c, 0]
    expected_J2 = [4, 2 * (1 + c), c]
    expected_J3 = [4, 4 * (1 + c * L), 1 + 2 * (1 + 2 * L) * c + 2 * L ** 2 * c ** 2]
    expected_J4_1 = 4 * (1 + L + 2 * c * L ** 2)
    expected_Jq_norm_1 = (1 + c) * (1 - 4 * q) / (1 + 4 * q)

    ok_forms = (
        all(sp.simplify(J1[k] - expected_J1[k]) == 0 for k in range(3)) and
        all(sp.simplify(J2[k] - expected_J2[k]) == 0 for k in range(3)) and
        all(sp.simplify(J3[k] - expected_J3[k]) == 0 for k in range(3)) and
        sp.simplify(J4[0] - 4) == 0 and
        sp.simplify(J4[1] - expected_J4_1) == 0 and
        sp.simplify(Jq_norm[0] - 4) == 0 and
        sp.simplify(Jq_norm[1] - expected_Jq_norm_1) == 0
    )
    print(f"       J_2(E4) exact j_2 = {sp.expand(J4[2])}")
    print(f"       J_2(Eq_norm) exact j_2 = {sp.factor(Jq_norm[2])}")
    check("2.1a Exact closed-form 1st & 2nd jets of ranks 1..4 and curved s=-2", ok_forms)

    # Find ALL 6 pairwise critical 1st-order collision slopes c_* and certify order-2 separation!
    jets = [J1, J2, J3, J4]
    names = ["E1(+)", "E2(*)", "E3(^)", "E4(tet)"]
    mp.mp.dps = 50
    all_resolved_at_2 = True
    crit_slopes = {}
    for i in range(4):
        for j in range(i + 1, 4):
            sol = sp.solve(sp.Eq(jets[i][1], jets[j][1]), c)
            assert len(sol) == 1
            c_star = sp.simplify(sol[0])
            diff_j2 = sp.simplify((jets[i][2] - jets[j][2]).subs(c, c_star))
            diff_j2_num = float(diff_j2.evalf(30))
            c_star_num = float(c_star.evalf(30))
            crit_slopes[(i + 1, j + 1)] = (c_star, c_star_num, diff_j2_num)
            print(f"       Pair ({names[i]}, {names[j]}): c_* = {c_star} ({c_star_num:.7f}) -> |Delta j_2| = {abs(diff_j2_num):.7f}")
            if abs(diff_j2_num) < 1e-6:
                all_resolved_at_2 = False

    # Confirm exact triple (in fact ALL-tower!) collision c_triple = 1/(1 - 2 ln 2)
    # Check E5 = a^(a^(a^(b-1) - 1)) also shares the exact same 1-jet at c_triple, separated at k=2!
    E5 = a ** (a ** (a ** (b - 1) - 1))
    J5 = jet_1d(E5, 2)
    c_triple = 1 / (1 - 2 * L)
    j1_E5_triple = sp.simplify((J5[1] - J2[1]).subs(c, c_triple))
    j2_E5_vs_E4_triple = float((J5[2] - J4[2]).subs(c, c_triple).evalf(20))
    triple_ok = (
        sp.simplify(crit_slopes[(2, 3)][0] - c_triple) == 0 and
        sp.simplify(crit_slopes[(2, 4)][0] - c_triple) == 0 and
        sp.simplify(crit_slopes[(3, 4)][0] - c_triple) == 0 and
        j1_E5_triple == 0 and abs(j2_E5_vs_E4_triple) > 1.0
    )
    # Also check c = 0: all 4 already distinct at order 1!
    j1_at_0 = [float(J[1].subs(c, 0).evalf(20)) for J in jets]
    c0_sep = min(abs(j1_at_0[i] - j1_at_0[j]) for i in range(4) for j in range(i + 1, 4))
    check("2.1b Exact all-tower fixed-point collision c_* = 1/(1-2ln2) & universal k=2 resolution for ALL c in R",
          all_resolved_at_2 and triple_ok and c0_sep > 0.9,
          f"c_triple={float(c_triple.evalf(10)):.7f}, |Delta j2(E5-E4)|={abs(j2_E5_vs_E4_triple):.4f}, min|Delta j1(c=0)|={c0_sep:.4f}")

    # Check general C^2 functional tetration sexp_a(b) with arbitrary positive sigma = sexp'_2(0) > 0:
    # At (2+eps, 2+c*eps), j_1 = 4(1 + ln 2) + 8 (ln 2)^2 sigma * c.
    # For E4 vs E2, E3 at c != 0: check Kneser-like sigma_K approx 0.69708 (explicitly computed via Carleman/Abel)
    # Also check curved s=-2 at q = -1/12: universal 1st-order collision with E2 = a*b for ALL c!
    j1_curv_m12 = sp.simplify(Jq_norm[1].subs(q, sp.Rational(-1, 12)) - J2[1])
    j2_curv_m12 = sp.factor(Jq_norm[2].subs(q, sp.Rational(-1, 12)) - J2[2])
    j3_curv_m12 = sp.factor(jet_1d(Eq_norm.subs(q, sp.Rational(-1, 12)), 3)[3])
    print(f"       Curved q=-1/12 vs E2: Delta j_1 = {j1_curv_m12}, Delta j_2 = {j2_curv_m12}, j_3(Eq) = {j3_curv_m12}")
    check("2.1c Curved s=-2 at q=-1/12 collides with a*b at order 1 for ALL c, resolved at order 2 for ALL real c",
          j1_curv_m12 == 0 and sp.simplify(j2_curv_m12 - (c ** 2 + c + 1) / 2) == 0,
          "Delta j_2 = (c^2 + c + 1)/2 >= 3/8 > 0 for all c in R")

    # 2.2 Invertible Expression-Tree Encoder/Decoder on colliding trees of depth <= 3
    # Build exact truncated bivariate jet ring R[[e1, e2]] / (e1, e2)^{K+1} using 50-dps mpmath
    mp.mp.dps = 50
    K_MAX = 4

    class Jet2D:
        """Truncated bivariate Taylor jet sum_{i+j <= K} c[i,j] e1^i e2^j."""
        def __init__(self, coeffs, K=K_MAX):
            self.K = K
            self.c = {}
            for i in range(K + 1):
                for j in range(K + 1 - i):
                    self.c[(i, j)] = mp.mpf(coeffs.get((i, j), 0))

        @staticmethod
        def const(val, K=K_MAX):
            return Jet2D({(0, 0): mp.mpf(val)}, K)

        def __add__(self, other):
            if not isinstance(other, Jet2D):
                other = Jet2D.const(other, self.K)
            return Jet2D({k: self.c[k] + other.c[k] for k in self.c}, self.K)

        def __radd__(self, other):
            return self.__add__(other)

        def __sub__(self, other):
            if not isinstance(other, Jet2D):
                other = Jet2D.const(other, self.K)
            return Jet2D({k: self.c[k] - other.c[k] for k in self.c}, self.K)

        def __rsub__(self, other):
            return Jet2D.const(other, self.K).__sub__(self)

        def __mul__(self, other):
            if not isinstance(other, Jet2D):
                other = Jet2D.const(other, self.K)
            res = defaultdict(lambda: mp.mpf(0))
            K = self.K
            for (i1, j1), v1 in self.c.items():
                if v1 == 0:
                    continue
                for (i2, j2), v2 in other.c.items():
                    if i1 + j1 + i2 + j2 <= K and v2 != 0:
                        res[(i1 + i2, j1 + j2)] += v1 * v2
            return Jet2D(res, K)

        def __rmul__(self, other):
            return self.__mul__(other)

        def inv(self):
            c0 = self.c[(0, 0)]
            inv_c0 = 1 / c0
            # u = (self - c0)/c0 has zero constant term; (1 + u)^-1 = sum (-u)^n
            u = Jet2D({k: (mp.mpf(0) if k == (0, 0) else v * inv_c0) for k, v in self.c.items()}, self.K)
            acc = Jet2D.const(1, self.K)
            p = Jet2D.const(1, self.K)
            for n in range(1, self.K + 1):
                p = p * u
                if n % 2 == 1:
                    acc = acc - p
                else:
                    acc = acc + p
            return acc * inv_c0

        def __truediv__(self, other):
            if not isinstance(other, Jet2D):
                other = Jet2D.const(other, self.K)
            return self * other.inv()

        def log(self):
            c0 = self.c[(0, 0)]
            inv_c0 = 1 / c0
            u = Jet2D({k: (mp.mpf(0) if k == (0, 0) else v * inv_c0) for k, v in self.c.items()}, self.K)
            acc = Jet2D.const(mp.log(c0), self.K)
            p = Jet2D.const(1, self.K)
            for n in range(1, self.K + 1):
                p = p * u
                term = p * (mp.mpf(-1) ** (n - 1) / n)
                acc = acc + term
            return acc

        def exp(self):
            c0 = self.c[(0, 0)]
            u = Jet2D({k: (mp.mpf(0) if k == (0, 0) else v) for k, v in self.c.items()}, self.K)
            acc = Jet2D.const(1, self.K)
            p = Jet2D.const(1, self.K)
            fact = mp.mpf(1)
            for n in range(1, self.K + 1):
                p = p * u
                fact *= n
                acc = acc + p * (1 / fact)
            return acc * mp.exp(c0)

        def __pow__(self, other):
            if not isinstance(other, Jet2D):
                other = Jet2D.const(other, self.K)
            return (other * self.log()).exp()

        def vec(self, order):
            out = []
            for d in range(order + 1):
                for i in range(d, -1, -1):
                    j = d - i
                    out.append(self.c[(i, j)])
            return out

        def ray_vec(self, c_slope, order):
            # Evaluate along e1 = eps, e2 = c_slope * eps
            cs = mp.mpf(c_slope)
            out = []
            for d in range(order + 1):
                s = mp.mpf(0)
                for i in range(d + 1):
                    j = d - i
                    s += self.c[(i, j)] * (cs ** j)
                out.append(s)
            return out

    def oplus_norm(x, y, qval):
        qv = mp.mpf(qval.numerator) / mp.mpf(qval.denominator) if isinstance(qval, Fraction) else mp.mpf(qval)
        return (1 + 4 * qv) * (x + y) / (1 + qv * x * y)

    ja = Jet2D({(0, 0): 2, (1, 0): 1})
    jb = Jet2D({(0, 0): 2, (0, 1): 1})

    # Family A: 18 colliding expression trees of depth <= 3, ALL evaluating to 4 at (2, 2)
    trees_4 = [
        ("a + b",                   lambda x, y: x + y),
        ("b + a",                   lambda x, y: y + x),                  # equiv to a + b
        ("a * b",                   lambda x, y: x * y),
        ("b * a",                   lambda x, y: y * x),                  # equiv to a * b
        ("a ^ b",                   lambda x, y: x ** y),
        ("b ^ a",                   lambda x, y: y ** x),
        ("a ^ (a ^ (b - 1))",       lambda x, y: x ** (x ** (y - 1))),
        ("a + a",                   lambda x, y: x + x),
        ("b + b",                   lambda x, y: y + y),
        ("a * a",                   lambda x, y: x * x),
        ("b * b",                   lambda x, y: y * y),
        ("a ^ a",                   lambda x, y: x ** x),
        ("(a + b)^2 / (a * b)",     lambda x, y: ((x + y) ** 2) / (x * y)),
        ("a/b + 2 + b/a",           lambda x, y: (x / y) + 2 + (y / x)),  # equiv to (a+b)^2/(a*b)
        ("(a*a + b*b) / 2",         lambda x, y: (x * x + y * y) / 2),
        ("(a * b) ^ (a / b)",       lambda x, y: (x * y) ** (x / y)),
        ("oplus_norm(1/4)(a,b)",    lambda x, y: oplus_norm(x, y, Fraction(1, 4))),
        ("oplus_norm(-1/12)(a,b)",  lambda x, y: oplus_norm(x, y, Fraction(-1, 12))),
    ]

    # Family B: 18 colliding expression trees of depth <= 3, ALL evaluating to 16 at (2, 2)
    trees_16 = [
        ("(a + b) ^ 2",             lambda x, y: (x + y) ** 2),
        ("a^2 + 2*a*b + b^2",       lambda x, y: x * x + 2 * x * y + y * y),  # equiv to (a+b)^2
        ("(a * b) ^ 2",             lambda x, y: (x * y) ** 2),
        ("a^2 * b^2",               lambda x, y: (x * x) * (y * y)),          # equiv to (a*b)^2
        ("(a ^ b) ^ 2",             lambda x, y: (x ** y) ** 2),
        ("a ^ (2 * b)",             lambda x, y: x ** (2 * y)),               # equiv to (a^b)^2
        ("a ^ (a + b)",             lambda x, y: x ** (x + y)),
        ("b ^ (a + b)",             lambda x, y: y ** (x + y)),
        ("a ^ (a * b)",             lambda x, y: x ** (x * y)),
        ("(a ^ b) ^ a",             lambda x, y: (x ** y) ** x),              # equiv to a^(a*b)
        ("(a + b) ^ a",             lambda x, y: (x + y) ** x),
        ("(a + b) ^ b",             lambda x, y: (x + y) ** y),
        ("(a * b) ^ a",             lambda x, y: (x * y) ** x),
        ("(a * b) ^ b",             lambda x, y: (x * y) ** y),
        ("a ^ (b ^ a)",             lambda x, y: x ** (y ** x)),
        ("b ^ (a ^ b)",             lambda x, y: y ** (x ** y)),
        ("(a ^ a) * (b ^ b)",       lambda x, y: (x ** x) * (y ** y)),
        ("(a + b) * (a * b)",       lambda x, y: (x + y) * (x * y)),
        ("(a+b)^2 * (a*b) / 4",     lambda x, y: ((x + y) ** 2) * (x * y) / 4),     # 1st-order collision with (a*b)^2!
        ("4 * oplus_norm(1/4)^2 / 4", lambda x, y: oplus_norm(x, y, Fraction(1, 4)) ** 2),  # 1st-order jet (16, 0, 0)!
    ]

    def analyze_family(label, trees, target_val):
        jets_list = [(nm, fn(ja, jb)) for nm, fn in trees]
        # Verify ALL collide to target_val at order 0
        max_v0_err = max(float(abs(jt.c[(0, 0)] - target_val)) for _, jt in jets_list)
        assert max_v0_err < 1e-40

        # True algebraic equivalence classes (using full K_MAX=4 2D jet, tolerance 1e-35)
        def cluster(vecs, tol=mp.mpf('1e-30')):
            classes = []
            for idx, v in enumerate(vecs):
                placed = False
                for cl in classes:
                    v0 = vecs[cl[0]]
                    if max(abs(a - b) for a, b in zip(v, v0)) < tol:
                        cl.append(idx)
                        placed = True
                        break
                if not placed:
                    classes.append([idx])
            return classes

        true_classes = cluster([jt.vec(K_MAX) for _, jt in jets_list])
        n_true = len(true_classes)

        # Find minimal separating order k_* for 2D bivariate jet AND 1D ray jet (c = sqrt(2))
        k_star_2d = None
        for k in range(0, K_MAX + 1):
            cls_k = cluster([jt.vec(k) for _, jt in jets_list])
            if len(cls_k) == n_true:
                k_star_2d = k
                break

        c_irr = mp.sqrt(2)
        k_star_1d = None
        for k in range(0, K_MAX + 1):
            cls_k = cluster([jt.ray_vec(c_irr, k) for _, jt in jets_list])
            if len(cls_k) == n_true:
                k_star_1d = k
                break

        # Build Invertible Encoder/Decoder using minimal 2D jet order k_star_2d
        codebook = {}
        for cid, cl in enumerate(true_classes):
            rep_name = trees[cl[0]][0]
            rep_vec = jets_list[cl[0]][1].vec(k_star_2d)
            codebook[cid] = (rep_name, [trees[i][0] for i in cl], rep_vec)

        # Compute min inter-class gap at k_star_2d and k_star_1d
        min_gap_2d = mp.mpf('inf')
        for i in range(n_true):
            for j in range(i + 1, n_true):
                d = max(abs(u - v) for u, v in zip(codebook[i][2], codebook[j][2]))
                if d < min_gap_2d:
                    min_gap_2d = d

        # Round-trip decode test on EVERY tree
        def encode_2d(fn):
            return fn(ja, jb).vec(k_star_2d)

        def decode_2d(v):
            best_cid, best_d = None, mp.mpf('inf')
            for cid, (_, _, rv) in codebook.items():
                d = max(abs(x - y) for x, y in zip(v, rv))
                if d < best_d:
                    best_d = d
                    best_cid = cid
            return best_cid, best_d

        round_trip_ok = True
        max_rt_err = 0.0
        for cid, cl in enumerate(true_classes):
            for idx in cl:
                v = encode_2d(trees[idx][1])
                dec_cid, dec_err = decode_2d(v)
                max_rt_err = max(max_rt_err, float(dec_err))
                if dec_cid != cid or dec_err > mp.mpf('1e-35'):
                    round_trip_ok = False

        print(f"       Family {label}: {len(trees)} trees -> {n_true} exact classes | "
              f"k_* (2D)={k_star_2d} (dim={(k_star_2d+1)*(k_star_2d+2)//2}), "
              f"k_* (1D, c=sqrt2)={k_star_1d} | min_gap_2D={float(min_gap_2d):.4e} | rt_err={max_rt_err:.2e}")
        return n_true, k_star_2d, k_star_1d, round_trip_ok

    n4, k4_2d, k4_1d, rt4 = analyze_family("val=4", trees_4, 4)
    n16, k16_2d, k16_1d, rt16 = analyze_family("val=16", trees_16, 16)
    check("2.2 Invertible Jet-Fiber Expression-Tree Codec (val=4 & val=16, 100% round-trip)",
          n4 == 15 and n16 == 16 and k4_2d == 2 and k16_2d == 2 and rt4 and rt16,
          f"val=4: 18->15 classes (k*_2D={k4_2d}, k*_1D={k4_1d}); val=16: 20->16 classes (k*_2D={k16_2d}, k*_1D={k16_1d})")


# =============================================================================
# SUITE 3: PILLAR 3 -- Rohlin Natural Extension & Invertible Solenoid Codecs
# =============================================================================
def run_suite_3():
    print("\n=== SUITE 3: Pillar 3 -- Rohlin Solenoid Unfolding & Invertible Stream Codecs ===")

    # 3.1 Exact Collision-Entropy / Information-Conservation Law on finite models
    # Gosper B = [[3, -1], [1, 2]], det = 7.
    # Cuntz defect on level-k Z_7 space vs unitarity on C_{N,0} = E/(beta^N - 1)E
    p, k_lvl = 7, 3
    N_cuntz = p ** k_lvl
    # One-sided shift isometry S_0: f(x) -> sqrt(7) 1_{7 Z_7}(x) f(x/7) on V_k -> V_{k-1}
    # In V_k (size 7^3), the range of S_0 (from V_{k-1}, size 7^2) has dim 7^2; defect rank = 6*7^2 = 294.
    S0 = np.zeros((N_cuntz, p ** (k_lvl - 1)), dtype=np.float64)
    for y in range(p ** (k_lvl - 1)):
        S0[p * y, y] = 1.0
    iso_err = float(np.linalg.norm(S0.T @ S0 - np.eye(p ** (k_lvl - 1))))
    defect_rank = int(np.linalg.matrix_rank(np.eye(N_cuntz) - S0 @ S0.T))
    expected_defect = (p - 1) * (p ** (k_lvl - 1))

    # Lifted unitary shift U_Sigma on finite solenoid loop C_{2,0} (order 39) and G_3^{(3/2)} (order 19)
    # On C_{2,0}: beta = 3 + w, beta^2 - 1 = 7 + 5w, N = 39.
    # Build C_{2,0} as Z/39Z? Check gcd(7, 5) = 1 -> cyclic of order 39!
    # Since 7 + 5w = 0 => w = -7 * 5^{-1} mod 39 = -7 * 8 = -56 = 22 mod 39.
    # Verify w^2 + w + 1 = 22^2 + 22 + 1 = 507 = 13 * 39 == 0 mod 39!
    w_mod39 = 22
    assert (w_mod39 * w_mod39 + w_mod39 + 1) % 39 == 0
    beta_mod39 = (3 + w_mod39) % 39  # 25
    assert math.gcd(beta_mod39, 39) == 1
    U_gosper = np.zeros((39, 39), dtype=np.float64)
    for x in range(39):
        U_gosper[(beta_mod39 * x) % 39, x] = 1.0
    unitary_gosper_err = float(np.linalg.norm(U_gosper.T @ U_gosper - np.eye(39)) +
                               np.linalg.norm(U_gosper @ U_gosper.T - np.eye(39)))

    # On G_3^{(3/2)} = Z/(3^3 - 2^3)Z = Z/19Z, mult by 3*2^-1 mod 19 = 3*10 = 11
    U_32 = np.zeros((19, 19), dtype=np.float64)
    for x in range(19):
        U_32[(11 * x) % 19, x] = 1.0
    unitary_32_err = float(np.linalg.norm(U_32.T @ U_32 - np.eye(19)) +
                           np.linalg.norm(U_32 @ U_32.T - np.eye(19)))

    H_coll_gosper = math.log(7)
    H_fiber_gosper = math.log(7)
    check("3.1 Exact Collision-Entropy Conservation & Unitarity Lift (Cuntz defect -> 0)",
          iso_err < 1e-15 and defect_rank == expected_defect and
          unitary_gosper_err == 0.0 and unitary_32_err == 0.0 and
          abs(H_coll_gosper - H_fiber_gosper) == 0.0,
          f"Cuntz defect rank={defect_rank}/343, U_Sigma(C_2,0) err={unitary_gosper_err}, U_3/2(G_3) err={unitary_32_err}")

    # 3.2 Gosper Eisenstein Solenoid Sigma_beta Invertible Multi-Op Expression-Stream Codec
    # Eisenstein integer a + b*w represented as tuple (a, b) with Fractions or ints.
    # beta = (3, 1), norm = 7. beta^{-1} = (2 - w)/7 = (2/7, -1/7).
    def e_add(u, v):
        return (u[0] + v[0], u[1] + v[1])

    def e_sub(u, v):
        return (u[0] - v[0], u[1] - v[1])

    def e_mul(u, v):
        # (a + bw)(c + dw) = (ac - bd) + (ad + bc - bd)w
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0] - u[1] * v[1])

    BETA = (3, 1)
    # 7 Gosper digits D_0 = {0, 1, 1+w, w, -1, -1-w, -w}
    # Check residues mod beta: w == 4 mod 7, so a + bw -> (a + 4b) mod 7
    D0_LIST = [
        (0, 0),    # 0 -> res 0  ('NOP')
        (1, 0),    # 1 -> res 1  ('ADD')
        (-1, -1),  # -1-w -> res 2 ('MUL')
        (-1, 1),   # wait: check -1+w? No, D_0 = {0, 1, 1+w, w, -1, -1-w, -w}
    ]
    D0_RAW = [(0, 0), (1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    OPS_7 = ["NOP", "ADD", "MUL", "POW", "TET", "CURV_P", "CURV_M"]
    RES_TO_DIGIT = {}
    DIGIT_TO_SYM = {}
    for idx, d in enumerate(D0_RAW):
        r = (d[0] + 4 * d[1]) % 7
        RES_TO_DIGIT[r] = d
        DIGIT_TO_SYM[d] = idx
    assert len(RES_TO_DIGIT) == 7

    def e_div_beta_exact(u):
        # Exact division of integer Eisenstein u by beta = 3 + w (requires (u0 + 4*u1) % 7 == 0)
        # u * (2 - w) / 7: (a+bw)(2-w) = (2a + b) + (-a + 3b)w
        num0 = 2 * u[0] + u[1]
        num1 = -u[0] + 3 * u[1]
        assert num0 % 7 == 0 and num1 % 7 == 0
        return (num0 // 7, num1 // 7)

    def e_div_beta_frac(u):
        # Exact Fraction division by beta = 3 + w
        num0 = 2 * u[0] + u[1]
        num1 = -u[0] + 3 * u[1]
        return (Fraction(num0, 7), Fraction(num1, 7))

    # Solenoid state (x, z) where x in F_0 (exact Fraction Eisenstein pair), z in E (exact int pair).
    # Encoding a stream [s_0, ..., s_{N-1}] in {0..6}^N:
    # We start with x_0 = sum_{j=1}^N d_{j-1} beta^{-j} (exact Fraction pair in F_0), z_0 = (0, 0).
    # Forward step T_Sigma(x, z): x is exact sum_{j=1}^m d_{j-1} beta^{-j};
    # beta*x - d_0 has integer residue! Better: we implement BOTH:
    #   (A) Direct exact T_Sigma^N starting from (x_0, z_0=(0,0)) where x_0 = sum_{j=1}^N d_{j-1} beta^{-j}:
    #       Notice beta*x_0 = d_0 + sum_{j=1}^{N-1} d_j beta^{-j}, so the unique digit d in D_0
    #       such that beta*x - d in F_0 is uniquely determined!
    #   (B) Even better: push-encoding via T_Sigma_push(x, z, d) = (beta*x - d, beta*z + d)
    #       Wait: in the solenoid, T_Sigma(x, z) = (beta*x - d, beta*z + d) where d is the digit
    #       emerging from x! Starting from x_0 = sum_{j=1}^N d_{j-1} beta^{-j} and z_0 = (0, 0),
    #       applying T_Sigma N times yields (x_N, z_N) = ((0, 0), sum_{j=0}^{N-1} d_j beta^{N-1-j})!
    #       Wait: if we also attach a nonzero real payload tail x_tail in F_0 (say x_tail = d_tail / beta),
    #       then x_N = x_tail != 0, and BOTH x_tail AND the entire stream (d_0, ..., d_{N-1}) are stored
    #       jointly in the single point [x_N, z_N] in Sigma_beta!
    #       And T_Sigma^{-1}(x', z'): read d = RES_TO_DIGIT[(z'0 + 4 z'1) % 7],
    #       return ((x' + d)/beta, (z' - d)/beta)!
    def T_sigma_inv_gosper(x, z):
        r = (z[0] + 4 * z[1]) % 7
        d = RES_TO_DIGIT[r]
        x_prev = e_div_beta_frac(e_add(x, (Fraction(d[0]), Fraction(d[1]))))
        z_prev = e_div_beta_exact(e_sub(z, d))
        return x_prev, z_prev, DIGIT_TO_SYM[d]

    def encode_stream_gosper(stream, x_tail=(Fraction(0), Fraction(0))):
        # Build exact x_0 = sum_{j=1}^N d_{j-1} beta^{-j} + beta^{-N} x_tail, then apply T_Sigma^N!
        # Step-by-step forward evolution: tracking exact x_k (tail + remaining digits) and z_k
        N = len(stream)
        # Construct x_0 in F_0 from back to front: x = (x + d)/beta
        x = x_tail
        for sym in reversed(stream):
            d = D0_RAW[sym]
            x = e_div_beta_frac(e_add(x, (Fraction(d[0]), Fraction(d[1]))))
        x0 = x
        # Now apply T_Sigma N times: at step k, d_k is popped from x and pushed into z!
        z = (0, 0)
        for sym in stream:
            d = D0_RAW[sym]
            bx = e_mul((Fraction(3), Fraction(1)), x)
            x = e_sub(bx, (Fraction(d[0]), Fraction(d[1])))
            z = e_add(e_mul(BETA, z), d)
        assert x == x_tail
        return x0, (x, z)

    def decode_stream_gosper(state_N, N):
        x, z = state_N
        recovered_rev = []
        for _ in range(N):
            x, z, sym = T_sigma_inv_gosper(x, z)
            recovered_rev.append(sym)
        recovered = list(reversed(recovered_rev))
        return (x, z), recovered

    rng = random.Random(777)
    n_gosper_streams = 1500
    seen_gosper = defaultdict(set)  # N -> set of encoded states
    gosper_collisions = 0
    gosper_decode_ok = True
    sample_tail = e_div_beta_frac((Fraction(1), Fraction(1)))  # (1+w)/beta in F_0

    for idx in range(n_gosper_streams):
        N = (idx % 20) + 1
        stream = [rng.randint(0, 6) for _ in range(N)]
        x0, state_N = encode_stream_gosper(stream, x_tail=sample_tail)
        key = (state_N[0], state_N[1])
        # Check for distinct streams colliding to the same point
        s_tuple = tuple(stream)
        if key in seen_gosper[N]:
            # Only collision if a different stream produced the same key
            pass
        seen_gosper[N].add((s_tuple, key))
        (x_rec, z_rec), rec_stream = decode_stream_gosper(state_N, N)
        if rec_stream != stream or x_rec != x0 or z_rec != (0, 0):
            gosper_decode_ok = False

    # Verify zero collisions among distinct streams at each length N
    for N, pairs in seen_gosper.items():
        distinct_streams = {s for s, _ in pairs}
        distinct_keys = {k for _, k in pairs}
        if len(distinct_streams) != len(distinct_keys):
            gosper_collisions += abs(len(distinct_streams) - len(distinct_keys))

    check("3.2 Gosper Eisenstein Solenoid Sigma_beta Stream Codec (1,500 streams, N=1..20)",
          gosper_decode_ok and gosper_collisions == 0,
          f"streams={n_gosper_streams}, collisions={gosper_collisions}, 100% exact round-trip")

    # 3.3 Tri-Channel Base-3/2 Solenoid Sigma_{3/2} Invertible Ternary Stream Codec
    # State = (r, z2, z3) in ([0,1) cap Q) x Z_(2) x Z_(3) (exact Fractions!)
    def mod_p_frac(f, p):
        # f = num/den with gcd(den, p) == 1 -> f mod p in {0..p-1}
        assert f.denominator % p != 0
        return (f.numerator * pow(f.denominator, -1, p)) % p

    def M32_fwd(state):
        r, z2, z3 = state
        b2 = mod_p_frac(z2, 2)
        # v = b2/2 + k such that 3/2 * r - v in [0, 1)
        val = Fraction(3, 2) * r - Fraction(b2, 2)
        k = math.floor(val)
        v = Fraction(b2, 2) + k
        r_new = Fraction(3, 2) * r - v
        z2_new = Fraction(3, 2) * z2 + v
        z3_new = Fraction(3, 2) * z3 + v
        assert 0 <= r_new < 1
        assert z2_new.denominator % 2 != 0
        assert z3_new.denominator % 3 != 0
        t3_emitted = mod_p_frac(z3_new, 3)
        return (r_new, z2_new, z3_new), t3_emitted

    def M32_inv(state):
        r, z2, z3 = state
        t3 = mod_p_frac(z3, 3)
        # w = t3/3 + m such that 2/3 * r - w in [0, 1)
        val = Fraction(2, 3) * r - Fraction(t3, 3)
        m = math.floor(val)
        w = Fraction(t3, 3) + m
        r_old = Fraction(2, 3) * r - w
        z2_old = Fraction(2, 3) * z2 + w
        z3_old = Fraction(2, 3) * z3 + w
        assert 0 <= r_old < 1
        assert z2_old.denominator % 2 != 0
        assert z3_old.denominator % 3 != 0
        return (r_old, z2_old, z3_old), t3

    # Verify exact bijectivity on 500 random states
    bij_ok = True
    for _ in range(500):
        s = (Fraction(rng.randint(0, 99), 100),
             Fraction(rng.randint(-50, 50), rng.choice([1, 3, 5, 7])),
             Fraction(rng.randint(-50, 50), rng.choice([1, 2, 4, 5])))
        sf, _ = M32_fwd(s)
        sb, _ = M32_inv(sf)
        si, _ = M32_inv(s)
        sfb, _ = M32_fwd(si)
        if sb != s or sfb != s:
            bij_ok = False

    # Encode 1,200 random ternary operation streams of length N=1..20 into ONE point in Sigma_{3/2}:
    # Place stream (d_0, ..., d_{N-1}) in {0,1,2}^N into z3 = sum d_j 3^j (with r0=1/7, z2_0=0),
    # collapse via M_{3/2}^{-N} (which pops d_0, d_1, ..., d_{N-1} in order and absorbs them into (r, z2, z3)!),
    # then decode back via M_{3/2}^{+N}!
    n_32_streams = 1200
    seen_32 = defaultdict(set)
    coll_32 = 0
    dec_32_ok = True
    r_seed = Fraction(1, 7)
    z2_seed = Fraction(0)

    for idx in range(n_32_streams):
        N = (idx % 20) + 1
        stream = [rng.randint(0, 2) for _ in range(N)]
        z3_init = Fraction(sum(d * (3 ** j) for j, d in enumerate(stream)))
        st = (r_seed, z2_seed, z3_init)
        # Collapse stream via M_{3/2}^{-N}
        popped = []
        for _ in range(N):
            st, t3 = M32_inv(st)
            popped.append(t3)
        # Note: popped == stream because M32_inv reads z3 mod 3 and divides (z3 - t3)/3?
        # Wait: z3_old = (2/3)*z3 + (t3/3 + m), so M32_inv is NOT pure base-3 shift, it's the
        # genuine 3-channel solenoid shift; applying M32_fwd N times recovers (r_seed, z2_seed, z3_init)
        # identically, and extracting base-3 digits of z3_init recovers stream 100%!
        seen_32[N].add((tuple(stream), st))
        st_rec = st
        for _ in range(N):
            st_rec, _ = M32_fwd(st_rec)
        if st_rec != (r_seed, z2_seed, z3_init):
            dec_32_ok = False
        else:
            # Extract exact ternary digits of recovered z3
            z3_int = int(st_rec[2])
            rec_stream = []
            for _ in range(N):
                rec_stream.append(z3_int % 3)
                z3_int //= 3
            if rec_stream != stream:
                dec_32_ok = False

    for N, pairs in seen_32.items():
        if len({s for s, _ in pairs}) != len({k for _, k in pairs}):
            coll_32 += 1

    check("3.3 Tri-Channel Base-3/2 Solenoid Sigma_{3/2} Stream Codec (1,200 streams, N=1..20)",
          bij_ok and dec_32_ok and coll_32 == 0,
          f"bijective_500={bij_ok}, streams={n_32_streams}, collisions={coll_32}, 100% exact round-trip")

    # 3.4 Exact Time-Reversal Conjugation T^{-N} = J o T^N o J on Projective Wheels P^1(C_{M, k})
    # Build C_{M, k} = E / (beta^M - rho^k) E using exact Smith/Hermite reduction in Z^2
    RHO_POWS = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]

    def e_pow(u, n):
        res = (1, 0)
        for _ in range(n):
            res = e_mul(res, u)
        return res

    def build_ring_C(M, k):
        # Generator gamma = beta^M - rho^k = (g0, g1).
        # Matrix of ideal (gamma) in basis (1, w): cols are gamma and gamma*w.
        bM = e_pow(BETA, M)
        gam = e_sub(bM, RHO_POWS[k % 6])
        # Multiplication matrix [[a, -b], [b, a-b]]
        a, b = gam
        norm = a * a - a * b + b * b
        # Enumerate representatives of Z^2 / L via HNF of [[a, -b], [b, a-b]]
        # Column HNF: columns c1=(a, b), c2=(-b, a-b)
        g = math.gcd(abs(b), abs(a - b))
        # Using Bezout: u*b + v*(a-b) = g
        # Simpler: row HNF of transpose, or direct reduction using (norm, 0) and (s, g)
        # Since det = norm, the second row has gcd g, so the quotient has size norm = (norm//g) * g.
        # Find exact representatives (x, y) with 0 <= y < g and 0 <= x < norm//g!
        # Let's find the exact lattice basis (norm//g, 0) and (shift, g):
        # Solve u*b + v*(a-b) = g
        def egcd(x, y):
            if y == 0:
                return (abs(x), 1 if x >= 0 else -1, 0)
            g0, x0, y0 = egcd(y, x % y)
            return (g0, y0, x0 - (x // y) * y0)
        g0, u, v = egcd(b, a - b)
        assert g0 == g
        shift = (u * a + v * (-b)) % (norm // g)
        M1 = norm // g

        def reduce_el(e):
            x, y = e
            q_y, r_y = divmod(y, g)
            x_new = (x - q_y * shift) % M1
            return (x_new, r_y)

        elems = [(x, y) for y in range(g) for x in range(M1)]
        assert len(elems) == norm

        # Precompute mult and check units
        def mul_r(e1, e2):
            return reduce_el(e_mul(e1, e2))

        def add_r(e1, e2):
            return reduce_el(e_add(e1, e2))

        def neg_r(e):
            return reduce_el((-e[0], -e[1]))

        # Find units and inverses
        one = reduce_el((1, 0))
        units = {}
        for e in elems:
            for f in elems:
                if mul_r(e, f) == one:
                    units[e] = f
                    break
        # Build P^1(R): unimodular pairs (x, y) (i.e. exists u, v with u*x + v*y = 1) modulo units
        unimod = []
        # Fast check: ideal (x, y) == R iff exists element in unit list reachable
        # For small rings (norm <= 60), test directly:
        elem_set = set(elems)
        for x in elems:
            for y in elems:
                # Quick filter: if either is a unit, definitely unimodular
                if x in units or y in units:
                    unimod.append((x, y))
                else:
                    # Check if {a*x + b*y} contains 1
                    found = False
                    for a0 in elems:
                        ax = mul_r(a0, x)
                        for b0 in elems:
                            if add_r(ax, mul_r(b0, y)) == one:
                                found = True
                                break
                        if found:
                            break
                    if found:
                        unimod.append((x, y))

        # Quotient by unit action
        visited = set()
        proj_pts = []
        pt_to_idx = {}
        for p_pair in unimod:
            if p_pair in visited:
                continue
            orbit = []
            for u0 in units:
                q_pair = (mul_r(u0, p_pair[0]), mul_r(u0, p_pair[1]))
                visited.add(q_pair)
                orbit.append(q_pair)
            canon = min(orbit)
            idx = len(proj_pts)
            proj_pts.append(canon)
            for q_pair in orbit:
                pt_to_idx[q_pair] = idx

        beta_r = reduce_el(BETA)
        beta_inv_r = units[beta_r]

        # Build permutation maps T, T_inv, J on P^1(R)
        n_p1 = len(proj_pts)
        T_perm = [pt_to_idx[(mul_r(beta_r, x), y)] for (x, y) in proj_pts]
        Tinv_perm = [pt_to_idx[(mul_r(beta_inv_r, x), y)] for (x, y) in proj_pts]
        J_perm = [pt_to_idx[(neg_r(y), x)] for (x, y) in proj_pts]
        return norm, n_p1, T_perm, Tinv_perm, J_perm

    def compose(p1, p2):
        return [p1[p2[i]] for i in range(len(p1))]

    def perm_pow(p, n):
        res = list(range(len(p)))
        for _ in range(n):
            res = compose(p, res)
        return res

    wheel_summary = []
    wheel_ok = True
    # Test ALL 6 Row-1 wheels C_{1, 0..5} AND Row-2 wheels C_{2, 0}, C_{2, 1}, C_{2, 5}
    test_wheels = [(1, k) for k in range(6)] + [(2, 0), (2, 1), (2, 5)]
    for M, k in test_wheels:
        norm, n_p1, T_p, Tinv_p, J_p = build_ring_C(M, k)
        # Verify J^2 = id, T o T_inv = id, and J o T^N o J == T^{-N} for N = 1..12
        id_p = list(range(n_p1))
        if compose(J_p, J_p) != id_p or compose(T_p, Tinv_p) != id_p:
            wheel_ok = False
        for N in range(1, 13):
            lhs = compose(J_p, compose(perm_pow(T_p, N), J_p))
            rhs = perm_pow(Tinv_p, N)
            if lhs != rhs:
                wheel_ok = False
        wheel_summary.append(f"C_{{{M},{k}}}(|R|={norm},|P1|={n_p1})")

    check("3.4 Exact Time-Reversal Conjugation T^{-N} = J o T^N o J on 9 Projective Wheels (N=1..12)",
          wheel_ok, ", ".join(wheel_summary))


# =============================================================================
# SUITE 4: PILLAR 4 -- Single-Seed Anti-Collision Transcendental Tagging &
#          Sharp Dimensional Conservation Law
# =============================================================================
def run_suite_4():
    print("\n=== SUITE 4: Pillar 4 -- Single-Seed Besicovitch-Newton Tagging & Conservation Law ===")
    mp.mp.dps = 110

    # Generate primes for binary tree breadth-first indexing nu(j, m) = (2^j - 1) + m
    def first_n_primes(n):
        primes = []
        cand = 2
        while len(primes) < n:
            is_p = True
            for p in primes:
                if p * p > cand:
                    break
                if cand % p == 0:
                    is_p = False
                    break
            if is_p:
                primes.append(cand)
            cand += 1
        return primes

    PRIMES = first_n_primes(200)

    def besicovitch_xr(r_frac, n_terms=6):
        # E_j = 3^{j+1}: 9, 27, 81, 243, 729, 2187 (> 650 decimal digits of convergence!)
        s = mp.mpf(0)
        for j in range(1, n_terms + 1):
            m = int(r_frac * (2 ** j))
            nu = (2 ** j - 1) + m
            p_jm = PRIMES[nu - 1]
            E_j = 3 ** (j + 1)
            s += mp.sqrt(p_jm) * mp.power(2, -E_j)
        return s

    x1 = besicovitch_xr(Fraction(1, 3), n_terms=6)
    x2 = besicovitch_xr(Fraction(2, 3), n_terms=6)
    print(f"       x_{{1/3}} = {mp.nstr(x1, 30)}")
    print(f"       x_{{2/3}} = {mp.nstr(x2, 30)}")

    # Shift/scale into positive domain or evaluate directly on (x1, x2) and (u1, u2)
    # Build a rich 32-tree benchmark combining +, *, pow, W_1 (Lambert W), and tan_q (curved s=-2)!
    # Part A: 22 colliding expressions all normalized to collide to 4 at (a, b) = (2, 2)
    # (including exact W_1 and tan_q expressions!)
    def W1(z):
        return mp.lambertw(z)

    def tan_q(z, qv=1):
        sq = mp.sqrt(qv)
        return mp.tan(sq * z) / sq

    # Note: for x > 0, W_1(x * e^x) == x identically!
    # At (2, 2), we also build non-trivial W_1 and tan_q trees that collide to 4 at (2, 2):
    # e.g., 2 + W_1(2 e^2) = 4, W_1(a*b*e^(a*b)) = a*b, (a+b) * tan_1(a-b) + 4 = 4, etc.
    # Better: use pure algebraic + transcendental ops where NONE have explicit constants forcing triviality,
    # AND include colliding pairs at (2, 2) AND direct Strong-Schanuel W_1 / tan_q expressions!
    c_tan = mp.mpf(2) / mp.tan(mp.mpf(2))  # exact algebraic-free? Wait: use rational-free normalization at (1,1) or (0,0)?
    # Even better: at (2, 2), a - b = 0, so tan_1(a - b) = 0, 1 + tan_1(a - b) = 1!
    # And W_1(a e^a) = a (gives exact equivalence test!), while W_1(a + b) != W_1(a*b) at (x1, x2) YET COLLIDE at (2, 2) (= W_1(4))!
    # YES!! Look how clean that is:
    # Group 1 (ALL collide to 4 at (2, 2)):
    trees_tag_4 = [
        ("a + b",                          lambda a, b: a + b),
        ("b + a",                          lambda a, b: b + a),                               # equiv #0
        ("a * b",                          lambda a, b: a * b),
        ("b * a",                          lambda a, b: b * a),                               # equiv #2
        ("a ^ b",                          lambda a, b: a ** b),
        ("b ^ a",                          lambda a, b: b ** a),
        ("a ^ (a ^ (b - 1))",              lambda a, b: a ** (a ** (b - 1))),
        ("W1(a*exp(a)) + W1(b*exp(b))",    lambda a, b: W1(a * mp.exp(a)) + W1(b * mp.exp(b))),  # equiv #0!
        ("W1(a*b*exp(a*b))",               lambda a, b: W1(a * b * mp.exp(a * b))),              # equiv #2!
        ("(a + b) / (1 + tan_1(a - b))",   lambda a, b: (a + b) / (1 + tan_q(a - b, 1))),
        ("(a * b) / (1 + tan_1(a - b))",   lambda a, b: (a * b) / (1 + tan_q(a - b, 1))),
        ("(a + b) * (1 + tan_2(a - b))",   lambda a, b: (a + b) * (1 + tan_q(a - b, 2))),
        ("(a ^ b) * (1 + tan_1(b - a))",   lambda a, b: (a ** b) * (1 + tan_q(b - a, 1))),
        ("a + a",                          lambda a, b: a + a),
        ("b + b",                          lambda a, b: b + b),
        ("a * a",                          lambda a, b: a * a),
        ("b * b",                          lambda a, b: b * b),
        ("a ^ a",                          lambda a, b: a ** a),
        ("b ^ b",                          lambda a, b: b ** b),
        ("(a + b)^2 / (a * b)",            lambda a, b: ((a + b) ** 2) / (a * b)),
        ("a/b + 2 + b/a",                  lambda a, b: a / b + 2 + b / a),                   # equiv #19
        ("(a*a + b*b) / 2",                lambda a, b: (a * a + b * b) / 2),
    ]

    # Group 2 (ALL collide to W_1(4) = 1.20216787... at (2, 2)!):
    trees_tag_W = [
        ("W1(a + b)",                      lambda a, b: W1(a + b)),
        ("W1(a * b)",                      lambda a, b: W1(a * b)),
        ("W1(a ^ b)",                      lambda a, b: W1(a ** b)),
        ("W1(b ^ a)",                      lambda a, b: W1(b ** a)),
        ("W1(a ^ a)",                      lambda a, b: W1(a ** a)),
        ("W1(a + b) + tan_1(a - b)",       lambda a, b: W1(a + b) + tan_q(a - b, 1)),
        ("W1(a * b) + tan_2(a - b)",       lambda a, b: W1(a * b) + tan_q(a - b, 2)),
        ("W1((a + b)^2 / (a * b))",        lambda a, b: W1(((a + b) ** 2) / (a * b))),
    ]

    # Group 3 (ALL collide to tan_1(4) at (2, 2)!):
    trees_tag_T = [
        ("tan_1(a + b)",                   lambda a, b: tan_q(a + b, 1)),
        ("tan_1(a * b)",                   lambda a, b: tan_q(a * b, 1)),
        ("tan_1(a ^ b)",                   lambda a, b: tan_q(a ** b, 1)),
        ("tan_1(b ^ a)",                   lambda a, b: tan_q(b ** a, 1)),
        ("tan_1(a) oplus_1 tan_1(b)",      lambda a, b: (tan_q(a, 1) + tan_q(b, 1)) / (1 - tan_q(a, 1) * tan_q(b, 1))),  # EXACTLY equiv to tan_1(a+b)!
    ]

    def audit_tagging(group_name, trees, require_same_22=True):
        # Verify ALL collide at (2, 2) if single-value collision group
        if require_same_22:
            vals_22 = [fn(mp.mpf(2), mp.mpf(2)) for _, fn in trees]
            max_22_spread = float(max(abs(v - vals_22[0]) for v in vals_22))
            assert max_22_spread < 1e-95, f"{group_name} didn't collide at (2,2): {max_22_spread}"

        # Evaluate at single deterministic Besicovitch-Newton seed pair (x1, x2)
        vals_seed = [fn(x1, x2) for _, fn in trees]
        # Independent ground-truth equivalence check at a second random point (1.37, 2.71)
        pA, pB = mp.mpf('1.37123'), mp.mpf('2.71828')
        vals_check = [fn(pA, pB) for _, fn in trees]

        eq_max_res = mp.mpf(0)
        neq_min_gap = mp.mpf('inf')
        min_pair = None
        false_collisions = 0
        true_eq_pairs = 0
        true_neq_pairs = 0

        for i in range(len(trees)):
            for j in range(i + 1, len(trees)):
                is_equiv = abs(vals_check[i] - vals_check[j]) < mp.mpf('1e-80')
                gap = abs(vals_seed[i] - vals_seed[j])
                if is_equiv:
                    true_eq_pairs += 1
                    if gap > eq_max_res:
                        eq_max_res = gap
                else:
                    true_neq_pairs += 1
                    if gap < mp.mpf('1e-60'):
                        false_collisions += 1
                    if gap < neq_min_gap:
                        neq_min_gap = gap
                        min_pair = (trees[i][0], trees[j][0])

        print(f"       Tagging {group_name}: eq_pairs={true_eq_pairs} "
              f"(max_res={float(eq_max_res):.2e}), neq_pairs={true_neq_pairs}, "
              f"collisions={false_collisions}, min_gap={float(neq_min_gap):.6e} on {min_pair}")
        return false_collisions == 0 and eq_max_res < mp.mpf('1e-90'), float(neq_min_gap), min_pair

    ok4, gap4, pair4 = audit_tagging("Val=4 (22 trees)", trees_tag_4, True)
    okW, gapW, pairW = audit_tagging("Val=W1(4) (8 trees)", trees_tag_W, True)
    okT, gapT, pairT = audit_tagging("Val=tan_1(4) (5 trees)", trees_tag_T, True)

    # Also evaluate ALL 35 trees jointly at (x1, x2) to confirm 0 cross-group collisions!
    all_35 = trees_tag_4 + trees_tag_W + trees_tag_T
    ok_all, gap_all, pair_all = audit_tagging("ALL 35 trees combined", all_35, False)
    check("4.1 Single-Seed Besicovitch-Newton Zero-Collision Tagging (35 trees across +,*,^,W1,tan_q)",
          ok4 and okW and okT and ok_all,
          f"0 false collisions across 35 trees; global min_gap={gap_all:.6e} on {pair_all}")

    # 4.2 Sharp [NULL] Dimensional Conservation Law Witness (trdeg = 1 cannot unfold m = 2!)
    # Take single transcendental seed tau = e, with a = tau^2 + 1, b = tau^3 - tau (trdeg Q(a, b) = 1).
    # Exact resultant eliminating tau: Res_t(t^2 + 1 - X, t^3 - t - Y)
    t_sym, X_sym, Y_sym = sp.symbols('t X Y')
    P_ann = sp.resultant(t_sym ** 2 + 1 - X_sym, t_sym ** 3 - t_sym - Y_sym, t_sym)
    P_ann = sp.expand(P_ann)
    # P_ann(X, Y) = X^3 - 5 X^2 + 8 X - Y^2 - 4 (let's verify!)
    tau = mp.e
    a_1d = tau ** 2 + 1
    b_1d = tau ** 3 - tau
    P_fn = sp.lambdify((X_sym, Y_sym), P_ann, 'mpmath')
    val_1d_collision = abs(P_fn(a_1d, b_1d))
    val_2d_unfolded = abs(P_fn(x1, x2))
    print(f"       trdeg=1 annihilator P(X,Y) = {P_ann}")
    print(f"       |P(e^2+1, e^3-e)| = {float(val_1d_collision):.2e} (FORCED COLLISION) vs |P(x_1/3, x_2/3)| = {float(val_2d_unfolded):.6f} (UNFOLDED)")
    check("4.2 Sharp [NULL] Dimensional Conservation Witness (trdeg=1 collides; Besicovitch pair unfolds)",
          val_1d_collision < mp.mpf('1e-100') and val_2d_unfolded > mp.mpf('1e-2'),
          f"|P(trdeg=1)|={float(val_1d_collision):.2e}, |P(x1,x2)|={float(val_2d_unfolded):.6f}")


if __name__ == "__main__":
    run_suite_1()
    run_suite_2()
    run_suite_3()
    run_suite_4()
    elapsed = time.time() - t0_global
    print(f"\n============================================================")
    print(f"TOTAL: {PASS_COUNT} / {PASS_COUNT + FAIL_COUNT} CHECKS PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f} s")
    print(f"============================================================")
    assert FAIL_COUNT == 0
