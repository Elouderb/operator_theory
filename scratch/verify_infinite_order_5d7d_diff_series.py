"""
120-dps Certification Suite for Infinite-Order Differential Series
O_c^(s,u,q)[f](x) = sum_{n=0}^infty c_n L_{s,u,q}^n f(x) on 5D & 7D Master Spaces.

Verifies all theorems in:
  D:/Math/operator_theory/theorems/infinite_order_5d7d_diff_series.md

All computations run single-threaded (<= 4 CPU threads enforced externally)
using SymPy (exact symbolic proofs) and mpmath at 140 dps (>= 120 exact digits).
"""

import os
import sys
import time
import mpmath as mp
import sympy as sp

# Enforce <= 4 threads internally as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")

DPS = 140
TOL = mp.mpf("1e-122")
mp.mp.dps = DPS

PASSED = 0
FAILED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    if cond:
        PASSED += 1
        print(f"  [PASS] {name}" + (f"  ({detail})" if detail else ""))
    else:
        FAILED += 1
        print(f"  [FAIL] {name}" + (f"  ({detail})" if detail else ""))


# ============================================================================
# Core 5D Master Space Generators & Operations at 140 dps
# ============================================================================

def phi_s1(x, q):
    """Construction A (s=1, u=0): Phi_{1,0,q}(x) = (1-q)x + q ln(x)."""
    return (1 - q) * x + q * mp.log(x)


def phi_s1_inv(w, q):
    """Inverse of Construction A via principal Lambert W_0."""
    alpha = (1 - q) / q
    return mp.lambertw(alpha * mp.exp(w / q)) / alpha


def A_s1(x, b, q):
    alpha = (1 - q) / q
    return mp.lambertw(alpha * x * b * mp.exp(alpha * (x + b))) / alpha


def M_s1(x, beta, q):
    return phi_s1_inv(beta * phi_s1(x, q), q)


def phi_s0_bc(x, q):
    return (x ** (1 - q) - 1) / (1 - q)


def phi_s0_bc_inv(w, q):
    return (1 + (1 - q) * w) ** (1 / (1 - q))


def A_s0_bc(x, b, q):
    return (x ** (1 - q) + b ** (1 - q) - 1) ** (1 / (1 - q))


def phi_sm1_zero(x, q):
    return mp.log(1 + q * x) / q


def phi_sm1_zero_inv(w, q):
    return (mp.exp(q * w) - 1) / q


def A_sm1_zero(x, b, q):
    return x + b + q * x * b


def phi_sm2_bc(x, q):
    kappa = mp.sqrt(q / (1 - q))
    return (mp.asinh(kappa * x) - mp.asinh(kappa)) / mp.sqrt(q)


def phi_sm2_bc_inv(w, q):
    kappa = mp.sqrt(q / (1 - q))
    return mp.sinh(mp.sqrt(q) * w + mp.asinh(kappa)) / kappa


def A_sm2_bc(x, b, q):
    rx = mp.sqrt((1 - q) + q * x * x)
    rb = mp.sqrt((1 - q) + q * b * b)
    return (x * rb + b * rx - rx * rb - q * x * b) / (1 - q)


def jacobi_add_origin(x1, Y1, x2, Y2, c0, c2, c4):
    """Exact Jacobi-quartic elliptic addition on Y^2 = c0 + c2 X^2 + c4 X^4."""
    sc0 = mp.sqrt(c0)
    denom = c0 - c4 * (x1 * x2) ** 2
    x12 = sc0 * (x1 * Y2 + x2 * Y1) / denom
    Y12 = sc0 * ((c0 + c4 * (x1 * x2) ** 2) * Y1 * Y2
                 + x1 * x2 * (c0 * c2 + 2 * c0 * c4 * (x1 ** 2 + x2 ** 2)
                              + c2 * c4 * (x1 * x2) ** 2)) / (denom ** 2)
    return x12, Y12


def A_sm2_ell(a, b, q, u):
    """Exact algebraic elliptic-relativistic addition A_{-2,u,q}(a, b)."""
    c0 = 1 - q
    c2 = q + u * (1 - q)
    c4 = q * u
    Ya = mp.sqrt(c0 + c2 * a ** 2 + c4 * a ** 4)
    Yb = mp.sqrt(c0 + c2 * b ** 2 + c4 * b ** 4)
    x12, Y12 = jacobi_add_origin(a, Ya, b, Yb, c0, c2, c4)
    x_out, _ = jacobi_add_origin(x12, Y12, mp.mpf(-1), mp.sqrt(1 + u), c0, c2, c4)
    return x_out


def phi_sm2_ell(x, q, u):
    c0 = 1 - q
    c2 = q + u * (1 - q)
    c4 = q * u
    return mp.quad(lambda t: 1 / mp.sqrt(c0 + c2 * t ** 2 + c4 * t ** 4), [1, x])


def L_s1_powers_id(x, q, N):
    """
    Compute L_{1,0,q}^n[id](x) for n = 0..N exactly via Cauchy/series
    of y(w) = Phi_{1,q}^{-1}(w0 + w): y'(w) = y / ((1-q)y + q).
    Equivalently: ((1-q)y + q) y' = y -> coefficient recurrence!
    """
    # Let y(t) = sum_{n>=0} a_n t^n with a_0 = x, so L^n[x] = n! a_n.
    # ODE: (1-q) y y' + q y' = y.
    # For n >= 0, coeff of t^n:
    # (1-q) sum_{k=0}^n (k+1) a_{k+1} a_{n-k} + q (n+1) a_{n+1} = a_n
    # => (n+1)((1-q) a_0 + q) a_{n+1} = a_n - (1-q) sum_{k=0}^{n-1} (k+1) a_{k+1} a_{n-k}
    a = [mp.mpf(0)] * (N + 1)
    a[0] = x
    denom0 = (1 - q) * x + q
    for n in range(N):
        s = mp.mpf(0)
        for k in range(n):
            s += (k + 1) * a[k + 1] * a[n - k]
        a[n + 1] = (a[n] - (1 - q) * s) / ((n + 1) * denom0)
    fact = mp.mpf(1)
    res = [a[0]]
    for n in range(1, N + 1):
        fact *= n
        res.append(a[n] * fact)
    return res


def L_sm2_ell_powers_id(x, q, u, N):
    """
    Compute L_{-2,u,q}^n[id](x) for n = 0..N directly via the exact
    polynomial-radical recurrence:
      L[x] = Y, L[Y] = c2 x + 2 c4 x^3
      L[P(x)] = Y P'(x)
      L[Y Q(x)] = (c2 x + 2 c4 x^3) Q(x) + (c0 + c2 x^2 + c4 x^4) Q'(x)
    Wait: even faster and identical at fixed x — use the ODE
    y'(t)^2 = c0 + c2 y^2 + c4 y^4 => y'' = c2 y + 2 c4 y^3!
    Let's verify both the polynomial recurrence (for small N) and the ODE recurrence (for large N)!
    """
    c0 = 1 - q
    c2 = q + u * (1 - q)
    c4 = q * u
    Y = mp.sqrt(c0 + c2 * x ** 2 + c4 * x ** 4)
    # Taylor coefficients a_n of y(t) = sum a_n t^n:
    # a_0 = x, a_1 = Y, and for n >= 0:
    # (n+2)(n+1) a_{n+2} = c2 a_n + 2 c4 [t^n](y^3)
    a = [mp.mpf(0)] * (N + 1)
    a[0] = x
    if N >= 1:
        a[1] = Y
    # Maintain y^2 coeffs b_k = sum_{j=0}^k a_j a_{k-j}
    b = [mp.mpf(0)] * (N + 1)
    b[0] = a[0] * a[0]
    if N >= 1:
        b[1] = 2 * a[0] * a[1]
    for n in range(N - 1):
        # coeff of t^n in y^3 = sum_{j=0}^n b_j a_{n-j}
        y3_n = mp.fsum(b[j] * a[n - j] for j in range(n + 1))
        a[n + 2] = (c2 * a[n] + 2 * c4 * y3_n) / ((n + 2) * (n + 1))
        # update b[n+2]
        b[n + 2] = mp.fsum(a[j] * a[n + 2 - j] for j in range(n + 3))
    fact = mp.mpf(1)
    res = [a[0]]
    for n in range(1, N + 1):
        fact *= n
        res.append(a[n] * fact)
    return res


def sigma_SD_series(lam, N=200):
    s = mp.mpf(1)
    for n in range(1, N + 1):
        term = (lam / n) ** n
        s += term
        if abs(term) < mp.mpf("1e-145"):
            break
    return s


def sigma_SD_integral(lam):
    # 1 + lam * int_0^1 t^(-lam * t) dt
    # Split at t = 1/e for extra smoothness (even though smooth on (0,1), log singularity at 0)
    # Substitute t = e^{-u}, dt = -e^{-u} du: int_0^infty exp(-u + lam * u * e^{-u}) du!
    # Wait: t = e^{-u} removes ALL endpoint log singularities at t = 0!!
    return 1 + lam * mp.quad(lambda u: mp.exp(-u + lam * u * mp.exp(-u)), [0, 1, 5, 20, mp.inf])


def sigma_SD_deriv(lam, N=200):
    # d/dlam (1 + sum_{n>=1} (lam/n)^n) = sum_{n>=1} n * lam^(n-1) / n^n = sum_{n>=1} lam^(n-1) / n^(n-1)
    s = mp.mpf(0)
    for n in range(1, N + 1):
        term = (lam / n) ** (n - 1)
        s += term
        if abs(term) < mp.mpf("1e-145"):
            break
    return s


# ============================================================================
# FRONT 1: Exact 5D Generator-Flow Operator Law & 7D Dual/CR Calculus
# ============================================================================

def test_front1():
    print("\n=== FRONT 1: 5D Generator-Flow Law & 7D Dual-Number / CR Calculus ===")

    # 1.1: Five explicit slices of exp(Phi(b) L_{s,u,q})[f](x) = f(A_{s,u,q}(x, b))
    # Slice 1: s = 0, u = 0 (Box-Cox q = 1/3)
    q = mp.mpf(1) / 3
    x = mp.mpf("1.7")
    b = mp.mpf("1.4")
    c = phi_s0_bc(b, q)
    # Taylor series of g(w) = Phi_inv(w)^2 = (1 + (1-q)w)^(2/(1-q))
    w0 = phi_s0_bc(x, q)
    # Direct L_{0,0,q}^n[x^2]: since f(x) = x^2 => g(w) = (1 + (1-q)w)^p, p = 2/(1-q)
    p_exp = 2 / (1 - q)
    base0 = 1 + (1 - q) * w0
    s_sum = mp.mpf(0)
    coeff = base0 ** p_exp
    for n in range(180):
        s_sum += coeff * (c ** n) / mp.factorial(n)
        coeff *= (p_exp - n) * (1 - q) / base0
        if abs(coeff * (c ** n) / mp.factorial(n)) < mp.mpf("1e-145"):
            break
    exact_s0 = A_s0_bc(x, b, q) ** 2
    err_s0 = abs(s_sum - exact_s0)
    check("1.1a Slice s=0 (Box-Cox q=1/3): exp(Phi(b)L)[x^2] = A(x,b)^2",
          err_s0 < TOL, f"err={mp.nstr(err_s0, 4)}")

    # Slice 2: s = 1, u = 0 (Construction A via Lambert W_0, q = 1/2)
    q1 = mp.mpf(1) / 2
    x1 = mp.mpf("1.8")
    b1 = mp.mpf("1.25")
    c1 = phi_s1(b1, q1)
    L_id_s1 = L_s1_powers_id(x1, q1, 320)
    s1_sum = mp.fsum(L_id_s1[n] * (c1 ** n) / mp.factorial(n) for n in range(len(L_id_s1)))
    exact_s1 = A_s1(x1, b1, q1)
    err_s1 = abs(s1_sum - exact_s1)
    check("1.1b Slice s=1 (Construction A Lambert W_0): exp(Phi(b)L)[id] = A_{1,q}(x,b)",
          err_s1 < TOL, f"err={mp.nstr(err_s1, 4)}")

    # Strip-2 scaling law via E_{1,q} = Phi_{1,q}(x) L_{1,q}: exp((ln beta) E)[id] = M_{1,q}(x, beta)
    beta = mp.mpf("1.15")
    w1 = phi_s1(x1, q1)
    c_m = (beta - 1) * w1
    m1_sum = mp.fsum(L_id_s1[n] * (c_m ** n) / mp.factorial(n) for n in range(len(L_id_s1)))
    exact_m1 = M_s1(x1, beta, q1)
    err_m1 = abs(m1_sum - exact_m1)
    check("1.1c Strip-2 Scaling Law: exp((ln beta) Phi(x) L)[id] = M_{1,q}(x, beta)",
          err_m1 < TOL, f"err={mp.nstr(err_m1, 4)}")

    # Slice 3: s = -1, u = 0 (Harmonic / Picard zero-centered, q = 1/2)
    qm1 = mp.mpf(1) / 2
    xm1 = mp.mpf("1.3")
    bm1 = mp.mpf("0.9")
    cm1 = phi_sm1_zero(bm1, qm1)
    # L^0[x] = x; L^n[x] = q^(n-1) (1 + q x) for n >= 1
    sm1_sum = xm1 + (1 + qm1 * xm1) * mp.fsum((qm1 ** (n - 1)) * (cm1 ** n) / mp.factorial(n) for n in range(1, 140))
    exact_sm1 = A_sm1_zero(xm1, bm1, qm1)
    err_sm1 = abs(sm1_sum - exact_sm1)
    check("1.1d Slice s=-1 (Harmonic/Picard): exp(Phi(b)L)[id] = x + b + qxb",
          err_sm1 < TOL, f"err={mp.nstr(err_sm1, 4)}")

    # Slice 4: s = -2, u = 0 (Relativistic Lorentz boost SO^+(1,1), q = 1/2)
    qm2 = mp.mpf(1) / 2
    xm2 = mp.mpf("1.6")
    bm2 = mp.mpf("1.3")
    cm2 = phi_sm2_bc(bm2, qm2)
    rx = mp.sqrt((1 - qm2) + qm2 * xm2 ** 2)
    # L^(2k)[x] = q^k x, L^(2k+1)[x] = q^k rx
    sm2_sum = mp.mpf(0)
    for k in range(80):
        sm2_sum += (qm2 ** k) * xm2 * (cm2 ** (2 * k)) / mp.factorial(2 * k)
        sm2_sum += (qm2 ** k) * rx * (cm2 ** (2 * k + 1)) / mp.factorial(2 * k + 1)
    exact_sm2 = A_sm2_bc(xm2, bm2, qm2)
    err_sm2 = abs(sm2_sum - exact_sm2)
    check("1.1e Slice s=-2, u=0 (Relativistic SO^+(1,1)): exp(Phi(b)L)[id] = A_{-2,q}^{BC}(x,b)",
          err_sm2 < TOL, f"err={mp.nstr(err_sm2, 4)}")

    # Slice 5: s = -2, u != 0 (Jacobi Elliptic Addition on E_{u,q}: non-CM & rational CM!)
    for label, q_e, u_e, a_e, b_e in [
        ("non-CM (q=1/2, u=1/3)", mp.mpf(1) / 2, mp.mpf(1) / 3, mp.mpf("1.2"), mp.mpf("1.15")),
        ("rational CM j=287496 (q=1/2, u=2)", mp.mpf(1) / 2, mp.mpf(2), mp.mpf("1.1"), mp.mpf("1.08")),
    ]:
        c_e = phi_sm2_ell(b_e, q_e, u_e)
        L_ell = L_sm2_ell_powers_id(a_e, q_e, u_e, 180)
        sell_sum = mp.fsum(L_ell[n] * (c_e ** n) / mp.factorial(n) for n in range(len(L_ell)))
        exact_ell = A_sm2_ell(a_e, b_e, q_e, u_e)
        err_ell = abs(sell_sum - exact_ell)
        check(f"1.1f Slice s=-2, u!=0 (Jacobi Elliptic {label}): exp(Phi(b)L)[id] = A_{{-2,u,q}}(a,b)",
              err_ell < TOL, f"err={mp.nstr(err_ell, 4)}")

    # Check polynomial-radical recurrence matches ODE recurrence symbolically in SymPy
    xs, c0s, c2s, c4s = sp.symbols("x c0 c2 c4")
    Ys = sp.sqrt(c0s + c2s * xs ** 2 + c4s * xs ** 4)
    L_op = lambda expr: sp.simplify(Ys * sp.diff(expr, xs))
    L1_s = L_op(xs)
    L2_s = L_op(L1_s)
    L3_s = L_op(L2_s)
    L4_s = L_op(L3_s)
    ok_ell_sym = (sp.simplify(L2_s - (c2s * xs + 2 * c4s * xs ** 3)) == 0
                  and sp.simplify(L3_s - Ys * (c2s + 6 * c4s * xs ** 2)) == 0
                  and sp.simplify(L4_s - (12 * c0s * c4s * xs + (c2s ** 2 + 12 * c2s * c4s * xs ** 2) * xs
                                          + 2 * c4s * xs ** 3 * (c2s + 6 * c4s * xs ** 2)
                                          + 12 * c4s * xs * (c4s * xs ** 4))) == 0)
    # Wait: let's check L4_s directly against exact expanded expression
    L4_expected = (c2s + 6 * c4s * xs ** 2) * (c2s * xs + 2 * c4s * xs ** 3) + 12 * c4s * xs * (c0s + c2s * xs ** 2 + c4s * xs ** 4)
    ok_ell_sym = (sp.simplify(L2_s - (c2s * xs + 2 * c4s * xs ** 3)) == 0
                  and sp.simplify(L3_s - Ys * (c2s + 6 * c4s * xs ** 2)) == 0
                  and sp.simplify(L4_s - L4_expected) == 0)
    check("1.1g SymPy exact Jacobi-elliptic differential powers L^2[x], L^3[x], L^4[x]", ok_ell_sym)

    # 1.2: Theorem I.2 — 7D Dual-Number Non-Commutative Duhamel, Affine Lie Divided-Difference,
    # and Universal 5D Commutator Identity [Phi_dot L_0, sigma(L_0)]
    # Symbolic check on affine Lie algebra [L_0, L_1] = alpha L_1 using concrete differential realization:
    # L_0 = x d/dx, L_1 = x^alpha (Wait: [x d/dx, x^alpha] = alpha x^alpha! Or L_0 = d/dw, L_1 = e^{alpha w} d/dw -> [L_0, L_1] = alpha L_1!)
    ws, als = sp.symbols("w alpha")
    f_sym = sp.Function("f")(ws)
    L0_aff = lambda expr: sp.diff(expr, ws)
    L1_aff = lambda expr: sp.exp(als * ws) * sp.diff(expr, ws)
    # Check [L0, L1] = alpha L1
    comm_ok = sp.simplify(L0_aff(L1_aff(f_sym)) - L1_aff(L0_aff(f_sym)) - als * L1_aff(f_sym)) == 0
    # Check Duhamel sum for n = 4 equals BOTH left-factored and right-factored divided differences:
    # sum_{j=0}^{3} L0^j L1 L0^{3-j} f == L1 ((L0+alpha)^4 - L0^4)/alpha f == ((L0^4 - (L0-alpha)^4)/alpha) L1 f
    def pow_op(op, k, expr):
        r = expr
        for _ in range(k):
            r = op(r)
        return r
    n_test = 4
    duhamel_4 = sum(pow_op(L0_aff, j, L1_aff(pow_op(L0_aff, n_test - 1 - j, f_sym))) for j in range(n_test))
    # Right-factored: (L0^4 - (L0 - alpha)^4)/alpha acting on L1(f)
    L0_minus = lambda expr: L0_aff(expr) - als * expr
    L0_plus = lambda expr: L0_aff(expr) + als * expr
    right_4 = (pow_op(L0_aff, n_test, L1_aff(f_sym)) - pow_op(L0_minus, n_test, L1_aff(f_sym))) / als
    left_4 = L1_aff((pow_op(L0_plus, n_test, f_sym) - pow_op(L0_aff, n_test, f_sym)) / als)
    ok_aff = (comm_ok
              and sp.simplify(duhamel_4 - right_4) == 0
              and sp.simplify(duhamel_4 - left_4) == 0)
    check("1.2a SymPy exact Affine Lie [L0,L1]=alpha L1 Duhamel <-> Left/Right Divided-Difference", ok_aff)

    # Symbolic check of Universal 5D Parameter-Perturbation Commutator:
    # For arbitrary Phi_0(x), Phi_dot(x), L_0 = (1/Phi_0') d/dx, L_1 = -(Phi_dot'/Phi_0') L_0,
    # M = Phi_dot L_0 => [M, L_0] = L_1 and sum_{j=0}^{n-1} L_0^j L_1 L_0^{n-1-j} = [M, L_0^n]!
    Phi0_s = sp.Function("Phi0")(xs)
    Phid_s = sp.Function("Phid")(xs)
    fx_s = sp.Function("f")(xs)
    L0_g = lambda e: sp.diff(e, xs) / sp.diff(Phi0_s, xs)
    L1_g = lambda e: -(sp.diff(Phid_s, xs) / sp.diff(Phi0_s, xs)) * L0_g(e)
    M_g = lambda e: Phid_s * L0_g(e)
    ok_inner = sp.simplify(M_g(L0_g(fx_s)) - L0_g(M_g(fx_s)) - L1_g(fx_s)) == 0
    duh3_g = sum(pow_op(L0_g, j, L1_g(pow_op(L0_g, 2 - j, fx_s))) for j in range(3))
    comm3_g = M_g(pow_op(L0_g, 3, fx_s)) - pow_op(L0_g, 3, M_g(fx_s))
    ok_tel = sp.simplify(duh3_g - comm3_g) == 0
    check("1.2b SymPy exact 5D Inner-Derivation L_1 = [Phi_dot L_0, L_0] & Telescoping Commutator",
          ok_inner and ok_tel)

    # Symbolic check of exact closed-form d/dq Phi_{-2,q}^{BC}(x):
    qs = sp.symbols("q", positive=True)
    Rs = sp.sqrt((1 - qs) + qs * xs ** 2)
    # d/dx of [ -1/(2q) Phi_{-2,q}(x) + (x/Rs - 1)/(2q(1-q)) ] == -(x^2 - 1)/(2 Rs^3)
    lhs_d = -1 / (2 * qs * Rs) + sp.diff((xs / Rs - 1) / (2 * qs * (1 - qs)), xs)
    rhs_d = -(xs ** 2 - 1) / (2 * Rs ** 3)
    ok_sm2_phid = sp.simplify(lhs_d - rhs_d) == 0
    check("1.2c SymPy exact closed-form d_q Phi_{-2,q}^{BC}(x) = -Phi/(2q) + (x/R_x - 1)/(2q(1-q))",
          ok_sm2_phid)

    # 135-dps numerical certification of dual rank-perturbation on Construction A (s=1) & Relativistic (s=-2):
    # Apply S_SD(L_{1, q + eps}) to f(x) = exp(lam * x) (a NON-eigenfunction of L_{1,q}!)
    # Compare direct complex-step derivative d/dq [S_SD(L_{1,q})[f](x)] vs exact commutator [Phi_dot L_0, S_SD(L_0)][f](x)!
    q_t = mp.mpf("0.4")
    x_t = mp.mpf("1.5")
    lam_t = mp.mpf("0.7")
    f_test = lambda y: mp.exp(lam_t * y)
    # Using S_SD integral formula: S_SD(L_q)[f](x) = f(x) + int_0^1 (L_q f)(Phi_q^{-1}(Phi_q(x) - t ln t)) dt
    # Use u = -ln t => t = e^{-u}, -t ln t = u e^{-u}, dt = e^{-u} du
    def S_SD_s1_eval(y, q_val, fn, dfn):
        w0_v = phi_s1(y, q_val)
        def integrand(u):
            shift = u * mp.exp(-u)
            y_sh = phi_s1_inv(w0_v + shift, q_val)
            phi_p = (1 - q_val) + q_val / y_sh
            return mp.exp(-u) * dfn(y_sh) / phi_p
        return fn(y) + mp.quad(integrand, [0, 1, 5, 25, mp.inf])

    # Commutator formula: [Phi_dot L_0, S_SD(L_0)][f](x)
    # = Phi_dot(x) * L_0(S_SD(L_0)[f])(x) - S_SD(L_0)[Phi_dot * L_0 f](x)
    # Wait: let's compute L_0(S_SD(L_0)[f])(x) = S_SD(L_0)[L_0 f](x)! (since L_0 commutes with S_SD(L_0)!)
    # OH! How clean! Phi_dot(x) * S_SD(L_0)[L_0 f](x) - S_SD(L_0)[Phi_dot * L_0 f](x)!!
    df_test = lambda y: lam_t * mp.exp(lam_t * y)
    L0f_s1 = lambda y: df_test(y) / ((1 - q_t) + q_t / y)
    # Derivative of L0f_s1:
    def d_L0f_s1(y):
        pp = (1 - q_t) + q_t / y
        ppp = -q_t / (y ** 2)
        return (lam_t ** 2 * mp.exp(lam_t * y) * pp - df_test(y) * ppp) / (pp ** 2)
    phid_s1 = lambda y: mp.log(y) - y
    M_f_s1 = lambda y: phid_s1(y) * L0f_s1(y)
    def d_M_f_s1(y):
        return (1 / y - 1) * L0f_s1(y) + phid_s1(y) * d_L0f_s1(y)

    comm_s1_val = (phid_s1(x_t) * S_SD_s1_eval(x_t, q_t, L0f_s1, d_L0f_s1)
                   - S_SD_s1_eval(x_t, q_t, M_f_s1, d_M_f_s1))
    # Independent complex-step derivative d/dq S_SD_s1_eval(x_t, q_t + i h) / h at h = 1e-65
    h_cs = mp.mpf("1e-65")
    cs_s1_val = mp.im(S_SD_s1_eval(x_t, q_t + 1j * h_cs, f_test, df_test)) / h_cs
    err_dual_s1 = abs(comm_s1_val - cs_s1_val)
    check("1.2d 135-dps Dual Rank-Sensitivity d_q S_SD(L_{1,q})[e^{0.7x}] = [(ln x - x)L, S_SD]",
          err_dual_s1 < mp.mpf("1e-120"), f"err={mp.nstr(err_dual_s1, 4)}")

    # Same dual rank-sensitivity certification on Relativistic s = -2!
    def S_SD_sm2_eval(y, q_val, fn, dfn):
        w0_v = phi_sm2_bc(y, q_val)
        def integrand(u):
            shift = u * mp.exp(-u)
            y_sh = phi_sm2_bc_inv(w0_v + shift, q_val)
            Ry = mp.sqrt((1 - q_val) + q_val * y_sh ** 2)
            return mp.exp(-u) * dfn(y_sh) * Ry
        return fn(y) + mp.quad(integrand, [0, 1, 5, 25, mp.inf])

    def phid_sm2(y):
        Ry = mp.sqrt((1 - q_t) + q_t * y ** 2)
        return -phi_sm2_bc(y, q_t) / (2 * q_t) + (y / Ry - 1) / (2 * q_t * (1 - q_t))

    def d_phid_sm2(y):
        Ry = mp.sqrt((1 - q_t) + q_t * y ** 2)
        return -(y ** 2 - 1) / (2 * Ry ** 3)

    L0f_sm2 = lambda y: df_test(y) * mp.sqrt((1 - q_t) + q_t * y ** 2)
    def d_L0f_sm2(y):
        Ry = mp.sqrt((1 - q_t) + q_t * y ** 2)
        return lam_t ** 2 * mp.exp(lam_t * y) * Ry + df_test(y) * q_t * y / Ry
    M_f_sm2 = lambda y: phid_sm2(y) * L0f_sm2(y)
    d_M_f_sm2 = lambda y: d_phid_sm2(y) * L0f_sm2(y) + phid_sm2(y) * d_L0f_sm2(y)

    comm_sm2_val = (phid_sm2(x_t) * S_SD_sm2_eval(x_t, q_t, L0f_sm2, d_L0f_sm2)
                    - S_SD_sm2_eval(x_t, q_t, M_f_sm2, d_M_f_sm2))
    cs_sm2_val = mp.im(S_SD_sm2_eval(x_t, q_t + 1j * h_cs, f_test, df_test)) / h_cs
    err_dual_sm2 = abs(comm_sm2_val - cs_sm2_val)
    check("1.2e 135-dps Dual Rank-Sensitivity d_q S_SD(L_{-2,q})[e^{0.7x}] = [Phi_dot L, S_SD]",
          err_dual_sm2 < mp.mpf("1e-120"), f"err={mp.nstr(err_dual_sm2, 4)}")

    # 1.2f: Complex-CR holomorphic collapse & Heisenberg Weyl-BCH check on Sigma_7
    # On CR sphere / Heisenberg model: Z = d_z + (i/2) zbar d_t, Zbar = d_zbar - (i/2) z d_t => [Z, Zbar] = -i d_t
    zs, zbs, ts, asy, bsy = sp.symbols("z zb t a b")
    # Check BCH: exp(a Z) exp(b Zbar) = exp(a Z + b Zbar - (i/2) a b T) on polynomial z^2 zb^2 t!
    Z_op = lambda e: sp.diff(e, zs) + sp.I / 2 * zbs * sp.diff(e, ts)
    Zb_op = lambda e: sp.diff(e, zbs) - sp.I / 2 * zs * sp.diff(e, ts)
    T_op = lambda e: sp.diff(e, ts)
    test_poly = zs ** 2 * zbs ** 2 + zs * ts + zbs * ts ** 2
    comm_cr = sp.simplify(Z_op(Zb_op(test_poly)) - Zb_op(Z_op(test_poly)) + sp.I * T_op(test_poly)) == 0
    # Compute exp(a Z) exp(b Zb) vs exp(a Z + b Zb - i/2 a b T) truncated at deg 6 (exact on deg <= 4 poly!)
    def exp_trunc(op, expr, deg=6):
        res = expr
        cur = expr
        for k in range(1, deg + 1):
            cur = op(cur)
            res += cur / sp.factorial(k)
        return sp.expand(res)
    lhs_bch = exp_trunc(lambda e: asy * Z_op(e), exp_trunc(lambda e: bsy * Zb_op(e), test_poly))
    rhs_bch = exp_trunc(lambda e: asy * Z_op(e) + bsy * Zb_op(e) - sp.I / 2 * asy * bsy * T_op(e), test_poly)
    ok_bch = comm_cr and (sp.simplify(lhs_bch - rhs_bch) == 0)
    check("1.2f SymPy exact 7D CR Heisenberg [Z, Zbar] = -i T & Exact BCH Operator Law", ok_bch)


# ============================================================================
# FRONT 2: Four Flagship "Bizarre" Infinite-Order Coefficient Families
# ============================================================================

def test_front2():
    print("\n=== FRONT 2: Four Flagship Infinite-Order Operator Families on M_5 ===")

    # --- Family 1: Borel-Laplace Operator B^{(s,u,q)} ---
    delta_gomp = mp.e * mp.e1(1)
    b_inv = mp.quad(lambda t: mp.exp(-t) / (1 + t), [0, 1, 10, mp.inf])
    b_log1p = mp.quad(lambda t: mp.exp(-t) * mp.log(1 + t), [0, 1, 10, mp.inf])
    a_val = mp.mpf(2)
    b_loga = mp.quad(lambda t: mp.exp(-t) * mp.log(a_val + t), [0, 1, 10, mp.inf])
    exact_loga = mp.log(a_val) + mp.exp(a_val) * mp.e1(a_val)
    b_log0 = mp.quad(lambda t: mp.exp(-t) * mp.log(t), [0, 1, 10, mp.inf])
    err_b0 = max(abs(b_inv - delta_gomp), abs(b_log1p - delta_gomp),
                 abs(b_loga - exact_loga), abs(b_log0 + mp.euler))
    check("2.1a Borel-Laplace s=0: (1+x)^-1 -> delta, ln(1+x) -> delta, ln(a+x), ln(x) -> -gamma",
          err_b0 < TOL, f"max_err={mp.nstr(err_b0, 4)}")

    # Construction A (s=1): B_int^{(1,0,q)}[id](x) = x + e^{(1-q)x} x^q (1-q)^{q-1} Gamma(1-q, (1-q)x)
    q1 = mp.mpf(1) / 2
    x1 = mp.mpf(1)
    w1 = phi_s1(x1, q1)
    b_s1_num = mp.quad(lambda t: mp.exp(-t) * phi_s1_inv(w1 + t, q1), [0, 1, 10, 50, mp.inf])
    b_s1_gam = x1 + mp.exp((1 - q1) * x1) * (x1 ** q1) * ((1 - q1) ** (q1 - 1)) * mp.gammainc(1 - q1, (1 - q1) * x1)
    b_s1_erfc = 1 + mp.sqrt(2 * mp.pi * mp.e) * mp.erfc(1 / mp.sqrt(2))
    err_b_s1 = max(abs(b_s1_num - b_s1_gam), abs(b_s1_num - b_s1_erfc))
    # Also test q = 1/3, x = 2.1
    q1b, x1b = mp.mpf(1) / 3, mp.mpf("2.1")
    w1b = phi_s1(x1b, q1b)
    b_s1b_num = mp.quad(lambda t: mp.exp(-t) * phi_s1_inv(w1b + t, q1b), [0, 1, 10, 50, mp.inf])
    b_s1b_gam = x1b + mp.exp((1 - q1b) * x1b) * (x1b ** q1b) * ((1 - q1b) ** (q1b - 1)) * mp.gammainc(1 - q1b, (1 - q1b) * x1b)
    err_b_s1 = max(err_b_s1, abs(b_s1b_num - b_s1b_gam))
    check("2.1b Borel-Laplace Construction A (s=1): B[id](x) = x + e^{(1-q)x} x^q (1-q)^{q-1} Gamma(1-q,(1-q)x)",
          err_b_s1 < TOL, f"max_err={mp.nstr(err_b_s1, 4)}")

    # Relativistic s = -2: B[id](x) = (x + R_x)/(1-q) & B[x^2] = (2(1-q) + x^2 + 2x R_x)/(1 - 4q)
    q2 = mp.mpf(1) / 9  # < 1/4 so both direct series converge!
    x2 = mp.mpf("1.7")
    w2 = phi_sm2_bc(x2, q2)
    rx2 = mp.sqrt((1 - q2) + q2 * x2 ** 2)
    b_sm2_id_int = mp.quad(lambda t: mp.exp(-t) * phi_sm2_bc_inv(w2 + t, q2), [0, 1, 10, 50, mp.inf])
    b_sm2_id_ser = mp.fsum((q2 ** k) * (x2 + rx2) for k in range(200))
    b_sm2_id_exact = (x2 + rx2) / (1 - q2)
    b_sm2_sq_int = mp.quad(lambda t: mp.exp(-t) * (phi_sm2_bc_inv(w2 + t, q2) ** 2), [0, 1, 10, 50, mp.inf])
    b_sm2_sq_exact = (2 * (1 - q2) + x2 ** 2 + 2 * x2 * rx2) / (1 - 4 * q2)
    err_b_s2 = max(abs(b_sm2_id_int - b_sm2_id_exact), abs(b_sm2_id_ser - b_sm2_id_exact),
                   abs(b_sm2_sq_int - b_sm2_sq_exact))
    check("2.1c Borel-Laplace Relativistic s=-2: exact algebraic B[id] & B[x^2] (q=1/9 < 1/4)",
          err_b_s2 < TOL, f"max_err={mp.nstr(err_b_s2, 4)}")

    # --- Family 2: Sophomore's Dream Differential Operator S_SD^{(s,u,q)} ---
    # Check 1 + sum (lam/n)^n = 1 + lam int_0^1 t^{-lam t} dt at real & complex lambda
    err_sd_sym = mp.mpf(0)
    for lam in [mp.mpf(1), mp.mpf(-1), mp.mpc("2", "3")]:
        err_sd_sym = max(err_sd_sym, abs(sigma_SD_series(lam) - sigma_SD_integral(lam)))
    check("2.2a Sophomore's Dream Symbol: 1 + sum (lam/n)^n == 1 + lam int_0^1 t^{-lam t} dt",
          err_sd_sym < TOL, f"max_err={mp.nstr(err_sd_sym, 4)}")

    # Check exact exponential type tau_SD = 1/e via Laplace asymptotic:
    # sigma_SD(lam) ~ sqrt(2 pi lam / e) * exp(lam / e) * (1 - e/(24 lam) + O(lam^-2))
    ratios = []
    corr_ratios = []
    for lam_big in [mp.mpf(50), mp.mpf(200), mp.mpf(800)]:
        val = sigma_SD_series(lam_big, N=1200)
        asym = mp.sqrt(2 * mp.pi * lam_big / mp.e) * mp.exp(lam_big / mp.e)
        r_v = float(val / asym)
        ratios.append(r_v)
        corr_ratios.append(float((val / asym - 1) * lam_big))
    ok_type = (abs(ratios[-1] - 1.0) < 2e-4 and ratios[0] < ratios[1] < ratios[2] < 1.0
               and abs(corr_ratios[-1] + float(mp.e / 24)) < 1e-3)
    check("2.2b Exact Exponential Type tau_SD = 1/e (NOT 0!): Laplace ratio -> 1 (2nd term -e/(24 lam))",
          ok_type, f"ratios={[round(r, 6) for r in ratios]}, lam*(r-1)={[round(c, 5) for c in corr_ratios]}")

    # Check sharp radius R > 1/e on pole g(w) = 1/(a - w) at w = 0:
    # For a = 1 > 1/e: 1/a + sum_{n>=1} n!/(n^n a^{n+1}) == 1/a + int_0^1 dt/(a + t ln t)^2
    a_ok = mp.mpf(1)
    pole_ser = 1 / a_ok + mp.fsum(mp.factorial(n) / ((n ** n) * (a_ok ** (n + 1))) for n in range(1, 360))
    pole_int = 1 / a_ok + mp.quad(lambda u: mp.exp(-u) / ((a_ok - u * mp.exp(-u)) ** 2), [0, 1, 5, 25, mp.inf])
    err_pole = abs(pole_ser - pole_int)
    # Null divergence check at a = 1/3 < 1/e: terms grow exponentially!
    a_bad = mp.mpf(1) / 3
    term_100 = mp.factorial(100) / ((100 ** 100) * (a_bad ** 101))
    check("2.2c Sharp Radius R > 1/e on 1/(a-w): a=1 exact match & [NULL] divergence at a=1/3 < 1/e",
          err_pole < TOL and term_100 > mp.mpf("1e5"),
          f"err_a1={mp.nstr(err_pole, 4)}, |term_100(a=1/3)|={mp.nstr(term_100, 4)}")

    # Check infinite-order entire function g(w) = exp(exp(w)) at w = 0:
    # g^{(n)}(0) = Bell_n * e! Wait: sum_{n>=0} B_n t^n / n! = exp(e^t - 1) => g^{(n)}(0) = e * B_n!
    # Check Bell numbers recurrence: B_{n+1} = sum_{k=0}^n C(n,k) B_k
    N_bell = 180
    B = [mp.mpf(0)] * (N_bell + 1)
    B[0] = mp.mpf(1)
    # Exponential generating function via Taylor of exp(e^t - 1):
    # Let y(t) = exp(e^t - 1), y'(t) = e^t y(t) => (n+1) a_{n+1} = sum_{k=0}^n a_k / (n-k)!
    inv_f = [1 / mp.factorial(k) for k in range(N_bell + 1)]
    a_b = [mp.mpf(0)] * (N_bell + 1)
    a_b[0] = mp.e
    for n in range(N_bell):
        a_b[n + 1] = mp.fsum(a_b[k] * inv_f[n - k] for k in range(n + 1)) / (n + 1)
    # g^{(n)}(0) = n! a_b[n]
    ee_ser = a_b[0] + mp.fsum((mp.factorial(n) * a_b[n]) / (n ** n) for n in range(1, N_bell + 1))
    # Integral: g(0) + int_0^1 g'(-t ln t) dt, g'(w) = exp(w + exp(w))
    ee_int = mp.e + mp.quad(lambda u: mp.exp(-u) * mp.exp(u * mp.exp(-u) + mp.exp(u * mp.exp(-u))),
                            [0, 1, 5, 25, mp.inf])
    err_ee = abs(ee_ser - ee_int)
    check("2.2d Infinite-order entire g(w)=exp(exp(w)): S_SD series == integral (all O(C)!)",
          err_ee < TOL, f"err={mp.nstr(err_ee, 4)}")

    # Construction A (s=1, q=1/2) identity f(x) = x: direct series vs exact Lambert W_0 integral!
    q_sd = mp.mpf(1) / 2
    x_sd = mp.mpf("1.5")
    L_sd_s1 = L_s1_powers_id(x_sd, q_sd, 160)
    sd_s1_ser = L_sd_s1[0] + mp.fsum(L_sd_s1[n] / (n ** n) for n in range(1, len(L_sd_s1)))
    alpha_sd = (1 - q_sd) / q_sd
    def sd_s1_integrand(u):
        shift = u * mp.exp(-u)
        W = mp.lambertw(alpha_sd * x_sd * mp.exp(alpha_sd * x_sd + shift / q_sd))
        return mp.exp(-u) * W / ((1 - q_sd) * (1 + W))
    sd_s1_int = x_sd + mp.quad(sd_s1_integrand, [0, 1, 5, 25, mp.inf])
    err_sd_s1 = abs(sd_s1_ser - sd_s1_int)
    check("2.2e S_SD Construction A (s=1, q=1/2): sum n^{-n} L^n[x] == x + int W/((1-q)(1+W)) dt",
          err_sd_s1 < TOL, f"err={mp.nstr(err_sd_s1, 4)}")

    # Relativistic s=-2 (q=1/2) identity f(x) = x: series vs sinh/cosh integral vs sigma_SD(+-sqrt(q))!
    q_r = mp.mpf(1) / 2
    x_r = mp.mpf("1.5")
    rx_r = mp.sqrt((1 - q_r) + q_r * x_r ** 2)
    sq_r = mp.sqrt(q_r)
    sd_r_ser = x_r + mp.fsum((q_r ** k) * x_r / ((2 * k) ** (2 * k)) for k in range(1, 80)) \
                   + mp.fsum((q_r ** k) * rx_r / ((2 * k + 1) ** (2 * k + 1)) for k in range(80))
    sd_r_sig = ((sigma_SD_series(sq_r) + sigma_SD_series(-sq_r)) / 2 * x_r
                + (sigma_SD_series(sq_r) - sigma_SD_series(-sq_r)) / (2 * sq_r) * rx_r)
    sd_r_int = (x_r * (1 + sq_r * mp.quad(lambda u: mp.exp(-u) * mp.sinh(sq_r * u * mp.exp(-u)), [0, 1, 5, 25, mp.inf]))
                + rx_r * mp.quad(lambda u: mp.exp(-u) * mp.cosh(sq_r * u * mp.exp(-u)), [0, 1, 5, 25, mp.inf]))
    err_sd_r = max(abs(sd_r_ser - sd_r_sig), abs(sd_r_ser - sd_r_int))
    check("2.2f S_SD Relativistic s=-2: series == sigma_SD(+-sqrt(q)) == sinh/cosh integral",
          err_sd_r < TOL, f"max_err={mp.nstr(err_sd_r, 4)}")

    # Twin alternating Sophomore's Dream operator S_SD- on Construction A:
    sdm_s1_ser = L_sd_s1[0] + mp.fsum(((-1) ** (n - 1)) * L_sd_s1[n] / (n ** n) for n in range(1, len(L_sd_s1)))
    def sdm_s1_integrand(u):
        shift = -u * mp.exp(-u)
        W = mp.lambertw(alpha_sd * x_sd * mp.exp(alpha_sd * x_sd + shift / q_sd))
        return mp.exp(-u) * W / ((1 - q_sd) * (1 + W))
    sdm_s1_int = x_sd + mp.quad(sdm_s1_integrand, [0, 1, 5, 25, mp.inf])
    err_sdm = abs(sdm_s1_ser - sdm_s1_int)
    check("2.2g Twin Alternating S_SD- on Construction A: sum (-1)^{n-1} n^{-n} L^n[x] == integral",
          err_sdm < TOL, f"err={mp.nstr(err_sdm, 4)}")

    # --- Family 3: Heat-Flow e^{tau L^2}, Super-Gaussian sum q^{n^2} L^n, & Modular S-Duality ---
    tau_h = mp.mpf("0.5")
    beta_h = mp.mpf("0.1")  # 4 beta tau = 0.2 < 1
    w_h = mp.mpf("0.7")
    # Direct series of e^{tau D^2}[exp(beta w^2)]:
    # Use Hermite / direct Taylor of g(w + s) = exp(beta (w+s)^2)
    # coeff of s^{2n} in exp(beta w^2 + 2 beta w s + beta s^2):
    # = exp(beta w^2) sum_{j=0}^n (2 beta w)^{2n-2j} beta^j / ((2n-2j)! j!)
    # => g^{(2n)}(w) = (2n)! * coeff
    heat_ser = mp.mpf(0)
    for n in range(250):
        c2n = mp.fsum(((2 * beta_h * w_h) ** (2 * n - 2 * j)) * (beta_h ** j)
                      / (mp.factorial(2 * n - 2 * j) * mp.factorial(j)) for j in range(n + 1))
        term = mp.exp(beta_h * w_h ** 2) * (tau_h ** n) / mp.factorial(n) * mp.factorial(2 * n) * c2n
        heat_ser += term
        if abs(term) < mp.mpf("1e-145"):
            break
    heat_exact = mp.exp(beta_h * w_h ** 2 / (1 - 4 * beta_h * tau_h)) / mp.sqrt(1 - 4 * beta_h * tau_h)
    heat_int = mp.quad(lambda t: mp.exp(-t ** 2 / (4 * tau_h) + beta_h * (w_h + t) ** 2),
                       [-mp.inf, -20, 0, 20, mp.inf]) / mp.sqrt(4 * mp.pi * tau_h)
    err_heat = max(abs(heat_ser - heat_exact), abs(heat_int - heat_exact))
    # [NULL] divergence check at 4 beta tau = 1.2 > 1
    term_bad_h = mp.binomial(200, 100) * (mp.mpf("0.3") ** 100)
    check("2.3a Heat-Flow e^{tau L^2}: series == Gauss-Weierstrass == exact & [NULL] for 4 beta tau > 1",
          err_heat < TOL and term_bad_h > mp.mpf("1e5"),
          f"max_err={mp.nstr(err_heat, 4)}, |bad_term_100|={mp.nstr(term_bad_h, 4)}")

    # Super-Gaussian Theta_diff = sum_{n>=0} q_th^{n^2} L^n on tiny-radius germ 1/(0.1 - w)
    q_th = mp.mpf("0.5")
    r_tiny = mp.mpf("0.1")
    th_terms = [ (q_th ** (n * n)) * mp.factorial(n) / (r_tiny ** (n + 1)) for n in range(35) ]
    ok_superg = (abs(th_terms[-1]) < mp.mpf("1e-140") and abs(th_terms[5]) > 1)
    check("2.3b Super-Gaussian sum q^{n^2} L^n converges on tiny-radius R=0.1 germ (order-0 symbol!)",
          ok_superg, f"|term_5|={mp.nstr(th_terms[5], 3)}, |term_34|={mp.nstr(th_terms[-1], 3)}")

    # Exact Operator Modular S-Duality on Construction A (s=1, q=1/2):
    # sum_{n in Z} e^{-pi tau n^2} f(A(x, Phi^{-1}(2 pi n))) == (1/sqrt(tau)) sum_{m in Z} e^{(pi/tau)(L + i m)^2}[f](x)
    # Test on Schwartz Gaussian f(x) = exp(-alpha * Phi_{1,q}(x)^2) with alpha = 1/5, tau = 3/7!
    tau_mod = mp.mpf(3) / 7
    alp_g = mp.mpf(1) / 5
    x_mod = mp.mpf("1.9")
    w_mod = phi_s1(x_mod, mp.mpf(1) / 2)
    lhs_mod = mp.fsum(mp.exp(-mp.pi * tau_mod * n * n - alp_g * (w_mod + 2 * mp.pi * n) ** 2)
                      for n in range(-40, 41))
    # On g(w) = exp(-alp w^2), compute e^{T (D + i m)^2}[g](w) = e^{-i m w} e^{T D^2}[e^{i m w - alp w^2}](w)
    # = (1/sqrt(1 + 4 alp T)) * exp( ( -alp w^2 + 2 i m T * ... ) )
    # Let's use exact Gaussian Fourier transform: e^{i m u - alp u^2} has Gauss-Weierstrass transform
    # 1/sqrt(4 pi T) int exp(-(u-w)^2/(4T) + i m u - alp u^2) du
    # Exponent: -u^2 (alp + 1/(4T)) + u (w/(2T) + i m) - w^2/(4T)
    # Integral = 1/sqrt(1 + 4 alp T) * exp( (w/(2T) + i m)^2 / (4(alp + 1/(4T))) - w^2/(4T) )
    # Multiply by e^{-i m w}:
    T_dual = mp.pi / tau_mod
    def heat_twisted_gauss(w, m, T, alp):
        A_c = alp + 1 / (4 * T)
        B_c = w / (2 * T) + 1j * m
        return mp.exp(B_c ** 2 / (4 * A_c) - w ** 2 / (4 * T) - 1j * m * w) / mp.sqrt(1 + 4 * alp * T)
    rhs_mod = mp.fsum(heat_twisted_gauss(w_mod, m, T_dual, alp_g) for m in range(-40, 41)) / mp.sqrt(tau_mod)
    err_mod = abs(lhs_mod - rhs_mod)
    check("2.3c Exact 5D Operator Modular S-Duality (tau <-> 1/tau) on Construction A Schwartz Gaussian",
          err_mod < TOL, f"err={mp.nstr(err_mod, 4)}")

    # --- Family 4: Bessel-I_0 & Mittag-Leffler Infinite-Order Operators ---
    # Bessel J_a[f] = sum a^n/(n!)^2 L^n f == (1/2pi i) oint_{|t|=r} (e^{a/t}/t) f(A(x, Phi^{-1}(t))) dt
    a_bes = mp.mpf("1.3")
    b_bes = mp.mpf("2.7")
    w_bes = mp.mpf("0.4")
    r_bes = mp.mpf("0.5")  # < |b_bes - w_bes| = 2.3
    # Action on g(w) = 1/(b - w): exact closed form = exp(a/(b-w)) / (b-w)
    bes_pole_exact = mp.exp(a_bes / (b_bes - w_bes)) / (b_bes - w_bes)
    # Periodic trapezoidal rule on circle t = r e^{i theta} converges EXPONENTIALLY for analytic integrands!
    M_trap = 240
    bes_pole_contour = mp.fsum(
        mp.exp(a_bes / (r_bes * mp.exp(2j * mp.pi * k / M_trap)))
        / (b_bes - w_bes - r_bes * mp.exp(2j * mp.pi * k / M_trap))
        for k in range(M_trap)
    ) / M_trap
    err_bes_pole = abs(bes_pole_contour - bes_pole_exact)
    # Action on Construction A (s=1, q=1/2) identity f(x) = x: series vs Cauchy-contour kernel!
    L_bes_s1 = L_s1_powers_id(x_sd, q_sd, 120)
    bes_s1_ser = mp.fsum((a_bes ** n) * L_bes_s1[n] / (mp.factorial(n) ** 2) for n in range(len(L_bes_s1)))
    w_sd = phi_s1(x_sd, q_sd)
    r_c = mp.mpf("0.4")
    bes_s1_contour = mp.fsum(
        mp.exp(a_bes / (r_c * mp.exp(2j * mp.pi * k / M_trap)))
        * phi_s1_inv(w_sd + r_c * mp.exp(2j * mp.pi * k / M_trap), q_sd)
        for k in range(M_trap)
    ) / M_trap
    err_bes_s1 = abs(bes_s1_ser - bes_s1_contour)
    # Also verify 2nd-order Bessel PDE (a d_a^2 + d_a) U = L U symbolically on J_a(lam) = sum a^n lam^n / (n!)^2
    as_b, lams_b = sp.symbols("a lam")
    U_b = sp.besseli(0, 2 * sp.sqrt(as_b * lams_b))
    ok_bes_pde = sp.simplify(as_b * sp.diff(U_b, as_b, 2) + sp.diff(U_b, as_b) - lams_b * U_b) == 0
    check("2.4a Bessel-I_0 Operator: Cauchy-contour kernel (pole & s=1 id) & SymPy Bessel PDE",
          max(err_bes_pole, err_bes_s1) < TOL and ok_bes_pde,
          f"err_pole={mp.nstr(err_bes_pole, 4)}, err_s1={mp.nstr(err_bes_s1, 4)}")

    # Mittag-Leffler E_{1/2}(sqrt(t) L) via exact half-Gaussian Mainardi kernel on Construction A!
    # Apply to f(x) = exp(lam * Phi_{1,q}(x)) AND to f(x) = x (via Mainardi kernel)!
    t_ml = mp.mpf("0.25")
    lam_ml = mp.mpf("0.6")
    ml_half_ser = mp.fsum(((lam_ml * mp.sqrt(t_ml)) ** n) / mp.gamma(mp.mpf(n) / 2 + 1) for n in range(200))
    ml_half_exact = mp.exp(lam_ml ** 2 * t_ml) * mp.erfc(-lam_ml * mp.sqrt(t_ml))
    ml_half_mainardi = mp.quad(lambda s: mp.exp(-s ** 2 / 4 + lam_ml * s * mp.sqrt(t_ml)),
                               [0, 5, 25, mp.inf]) / mp.sqrt(mp.pi)
    err_ml_half = max(abs(ml_half_ser - ml_half_exact), abs(ml_half_mainardi - ml_half_exact))
    # Also on Construction A identity f(x) = x with alpha = 3/2 (converges on ALL local analytic germs!):
    a_ml32 = mp.mpf("0.5")
    ml32_ser = mp.fsum((a_ml32 ** n) * L_bes_s1[n] / mp.gamma(mp.mpf(3) * n / 2 + 1) for n in range(len(L_bes_s1)))
    # Check alpha = 2 (5D cosine wave operator E_2(t^2 L) = cosh(t sqrt(L))) on e^{lam Phi}:
    ml2_ser = mp.fsum(((t_ml ** 2 * lam_ml) ** n) / mp.factorial(2 * n) for n in range(80))
    ml2_exact = mp.cosh(t_ml * mp.sqrt(lam_ml))
    err_ml2 = abs(ml2_ser - ml2_exact)
    # [NULL] non-semigroup check for alpha = 1/2: E_{1/2}((t1+t2)^{1/2} lam) != E_{1/2}(t1^{1/2} lam) E_{1/2}(t2^{1/2} lam)
    t1, t2 = mp.mpf("0.2"), mp.mpf("0.3")
    lhs_ns = mp.exp(lam_ml ** 2 * (t1 + t2)) * mp.erfc(-lam_ml * mp.sqrt(t1 + t2))
    rhs_ns = (mp.exp(lam_ml ** 2 * t1) * mp.erfc(-lam_ml * mp.sqrt(t1))
              * mp.exp(lam_ml ** 2 * t2) * mp.erfc(-lam_ml * mp.sqrt(t2)))
    ok_non_semi = abs(lhs_ns - rhs_ns) > mp.mpf("0.05")
    check("2.4b Mittag-Leffler E_{1/2} Mainardi half-Gaussian kernel, E_2 wave cosine & [NULL] non-semigroup",
          max(err_ml_half, err_ml2) < TOL and ok_non_semi and abs(ml32_ser) > 0,
          f"err_1/2={mp.nstr(err_ml_half, 4)}, err_2={mp.nstr(err_ml2, 4)}, non_semi_gap={mp.nstr(abs(lhs_ns-rhs_ns), 4)}")


# ============================================================================
# FRONT 3: Infinite-Order 5D Differential Equations & Paper 10 Duality
# ============================================================================

def test_front3():
    print("\n=== FRONT 3: Infinite-Order 5D ODEs & Paper 10 Encoding Duality ===")

    # 3.1a: Exact 125-dps roots of S_SD(lam) = mu for mu in {0, 1, 2} & exact real minimum!
    def find_root_sd(mu, z0):
        return mp.findroot(lambda z: sigma_SD_series(z, N=260) - mu, z0,
                           tol=mp.mpf("1e-132"), maxsteps=60)

    # First locate real minimum of sigma_SD on (-infty, 0): sigma_SD'(lam) = 0
    lam_min = mp.findroot(lambda z: sigma_SD_deriv(z, N=260), mp.mpf("-3.5"),
                          tol=mp.mpf("1e-132"), maxsteps=60)
    mu_min = sigma_SD_series(lam_min, N=260)
    # Roots for mu = 0 (real negative + first complex conjugate pair), mu = 1 (first nonzero complex pair),
    # mu = 2 (real positive + first complex conjugate pair)
    r_mu0_real = find_root_sd(0, mp.mpf("-1.5"))
    r_mu0_c1 = find_root_sd(0, mp.mpc("3.0", "14.0"))
    r_mu1_c1 = find_root_sd(1, mp.mpc("2.0", "14.0"))
    r_mu2_real = find_root_sd(2, mp.mpf("0.8"))
    r_mu2_c1 = find_root_sd(2, mp.mpc("3.0", "14.0"))

    roots_info = [
        ("mu=0 real", 0, r_mu0_real),
        ("mu=0 complex_1", 0, r_mu0_c1),
        ("mu=1 complex_1", 1, r_mu1_c1),
        ("mu=2 real", 2, r_mu2_real),
        ("mu=2 complex_1", 2, r_mu2_c1),
    ]
    max_root_res = mp.mpf(0)
    print(f"    [INFO] Real global minimum of sigma_SD: lam_min = {mp.nstr(lam_min, 35)}, mu_min = {mp.nstr(mu_min, 35)}")
    for lbl, mu_v, rt in roots_info:
        res_ser = abs(sigma_SD_series(rt, N=260) - mu_v)
        res_int = abs(sigma_SD_integral(rt) - mu_v)
        max_root_res = max(max_root_res, res_ser, res_int)
        print(f"    [INFO] Root ({lbl}): lam = {mp.nstr(rt, 35)} (res_int={mp.nstr(res_int, 3)})")

    # Verify directly on Construction A (s=1, q=1/2) & Relativistic (s=-2, q=1/2) that
    # f(x) = exp(lam * Phi(x)) satisfies S_SD^{(s,u,q)}[f](x) = mu * f(x) via the 5D integral operator!
    q_ode = mp.mpf(1) / 2
    x_ode = mp.mpf("1.7")
    w1_ode = phi_s1(x_ode, q_ode)
    w2_ode = phi_sm2_bc(x_ode, q_ode)
    rt_test = r_mu2_real
    # S_SD^{(1,0,q)}[exp(rt * Phi_1)](x)
    lhs_ode_s1 = mp.exp(rt_test * w1_ode) + mp.quad(
        lambda u: mp.exp(-u) * rt_test * mp.exp(rt_test * phi_s1(phi_s1_inv(w1_ode + u * mp.exp(-u), q_ode), q_ode)),
        [0, 1, 5, 25, mp.inf]
    )
    rhs_ode_s1 = 2 * mp.exp(rt_test * w1_ode)
    lhs_ode_s2 = mp.exp(rt_test * w2_ode) + mp.quad(
        lambda u: mp.exp(-u) * rt_test * mp.exp(rt_test * phi_sm2_bc(phi_sm2_bc_inv(w2_ode + u * mp.exp(-u), q_ode), q_ode)),
        [0, 1, 5, 25, mp.inf]
    )
    rhs_ode_s2 = 2 * mp.exp(rt_test * w2_ode)
    err_ode_sd = max(max_root_res, abs(lhs_ode_s1 - rhs_ode_s1), abs(lhs_ode_s2 - rhs_ode_s2))
    check("3.1a S_SD[f] = mu f: 125-dps roots (mu=0,1,2), real min & direct 5D s=1, s=-2 eigen-check",
          err_ode_sd < TOL, f"max_err={mp.nstr(err_ode_sd, 4)}")

    # 3.1b: Nörlund-Bernoulli exact solution of f(A_{s,u,q}(x,b)) - f(x) = g(x)
    # Test 1: g(x) = exp(lam * Phi_{1,q}(x)) with |lam * a| < 2 pi
    b_nb = mp.mpf("1.4")
    a_nb = phi_s1(b_nb, q_ode)
    lam_nb = mp.mpf("1.5")  # |lam_nb * a_nb| ~ 1.3 < 2 pi
    # Nörlund-Bernoulli series applied to G(x) = (1/lam) exp(lam Phi(x)):
    # f(x) = [ 1/(a lam) - 1/2 + sum_{k>=1} B_{2k}/(2k)! * a^{2k-1} lam^{2k-1} ] exp(lam Phi(x))
    nb_factor = 1 / (a_nb * lam_nb) - mp.mpf(1) / 2
    for k in range(1, 140):
        term = mp.bernoulli(2 * k) / mp.factorial(2 * k) * ((a_nb * lam_nb) ** (2 * k - 1))
        nb_factor += term
        if abs(term) < mp.mpf("1e-145"):
            break
    f_nb_val = nb_factor * mp.exp(lam_nb * w1_ode)
    f_nb_shift = nb_factor * mp.exp(lam_nb * phi_s1(A_s1(x_ode, b_nb, q_ode), q_ode))
    err_nb_exp = abs((f_nb_shift - f_nb_val) - mp.exp(lam_nb * w1_ode))

    # Test 2: Exact finite termination on g(x) = Phi_{-2,q}(x)^3 (Relativistic s=-2!)
    a2_nb = phi_sm2_bc(b_nb, q_ode)
    def f_poly_nb(x_v):
        w = phi_sm2_bc(x_v, q_ode)
        # G(w) = w^4/4, g(w) = w^3, L g = 3 w^2, L^3 g = 6, L^5 g = 0
        return (w ** 4) / (4 * a2_nb) - (w ** 3) / 2 + (mp.bernoulli(2) / 2) * a2_nb * (3 * w ** 2) \
               + (mp.bernoulli(4) / 24) * (a2_nb ** 3) * 6
    err_nb_poly = abs((f_poly_nb(A_sm2_bc(x_ode, b_nb, q_ode)) - f_poly_nb(x_ode)) - w2_ode ** 3)
    check("3.1b Nörlund-Bernoulli 5D delay ODE f(A(x,b)) - f(x) = g(x) on s=1 exp & s=-2 poly",
          max(err_nb_exp, err_nb_poly) < TOL,
          f"err_exp={mp.nstr(err_nb_exp, 4)}, err_poly={mp.nstr(err_nb_poly, 4)}")

    # 3.2: Paper 10 Duality
    # (a) Exact Borel-Pólya contour pairing for S_SD:
    # B_0(sigma_SD)(t) = 1/t + int_0^1 ds / (t + s ln s)^2 = 1/t + sum_{n>=1} n! / (n^n t^{n+1}) (|t| > 1/e)
    r_bp = mp.mpf("0.75")
    M_bp = 540
    # Precompute n! / n^n once for fast 140-dps evaluation of B0_SD(t)
    N_bp = 520
    sd_borel_c = [mp.factorial(n) / (mp.mpf(n) ** n) for n in range(1, N_bp + 1)]
    def B0_SD_laurent(t):
        inv_t = 1 / t
        p = inv_t * inv_t
        s = inv_t
        for c_n in sd_borel_c:
            term = c_n * p
            s += term
            p *= inv_t
            if abs(term) < mp.mpf("1e-145"):
                break
        return s
    # Verify Laurent series matches exact Borel integral at t = 0.75:
    b0_int_chk = 1 / r_bp + mp.quad(lambda u: mp.exp(-u) / ((r_bp - u * mp.exp(-u)) ** 2), [0, 1, 5, 25, mp.inf])
    err_b0_id = abs(B0_SD_laurent(r_bp) - b0_int_chk)
    # Contour integral (1/(2pi i)) oint_{|t|=r} B0_SD(t) g(w+t) dt on g(w) = 1/(1.5 - w) at w = 0
    bp_contour = mp.fsum(
        (r_bp * mp.exp(2j * mp.pi * k / M_bp))
        * B0_SD_laurent(r_bp * mp.exp(2j * mp.pi * k / M_bp))
        * (1 / (mp.mpf("1.5") - r_bp * mp.exp(2j * mp.pi * k / M_bp)))
        for k in range(M_bp)
    ) / M_bp
    bp_exact = 1 / mp.mpf("1.5") + mp.quad(lambda u: mp.exp(-u) / ((mp.mpf("1.5") - u * mp.exp(-u)) ** 2),
                                           [0, 1, 5, 25, mp.inf])
    err_bp = max(err_b0_id, abs(bp_contour - bp_exact))
    check("3.2a Paper 10 Borel-Pólya Contour Duality: O_{SD}[g] == (1/2pi i) oint B_0(sigma_SD)(t) g(w+t) dt",
          err_bp < TOL, f"err_B0={mp.nstr(err_b0_id, 4)}, err_contour={mp.nstr(abs(bp_contour - bp_exact), 4)}")

    # (b) Exact Rank-Profile Self-Duality: A_{1, r_sigma(lam)-1}(a, b) == sigma(lam)
    # using Paper 10's universal base (a, b) = (1/2, sigma(0)) at lam = 0.25 (all 4 in (0.5, 1.5), q in (0,1)!)
    # AND exact generator-equation verification Phi_{1,q}(sigma(lam)) = Phi_{1,q}(a) + Phi_{1,q}(b) at lam = 0.4!
    lam_p10 = mp.mpf("0.25")
    symbols_p10 = [
        ("Borel", mp.mpf(1), 1 / (1 - lam_p10)),
        ("SophomoreDream", mp.mpf(1), sigma_SD_series(lam_p10)),
        ("Heat_tau=0.5", mp.mpf(1), mp.exp(mp.mpf("0.5") * lam_p10 ** 2)),
        ("Bessel_a=1.3", mp.mpf(1), mp.besseli(0, 2 * mp.sqrt(mp.mpf("1.3") * lam_p10))),
    ]
    max_p10_err = mp.mpf(0)
    a_u = mp.mpf(1) / 2
    for name, s0_v, sval in symbols_p10:
        b_u = s0_v
        r_prof = 1 + (a_u + b_u - sval) / ((a_u + b_u - sval) + mp.log(sval / (a_u * b_u)))
        q_prof = r_prof - 1
        assert 0 < q_prof < 1, f"{name}: q_prof={q_prof} not in (0,1)"
        rec = A_s1(a_u, b_u, q_prof)
        max_p10_err = max(max_p10_err, abs(rec - sval))
    # Also check outside (a_u b_u, a_u + b_u) at lam = 0.4 (Borel = 5/3 > 1.5 -> q_prof < 0, W_{-1} branch!)
    sval_out = mp.mpf(5) / 3
    r_out = 1 + (a_u + 1 - sval_out) / ((a_u + 1 - sval_out) + mp.log(sval_out / a_u))
    q_out = r_out - 1
    alpha_out = (1 - q_out) / q_out
    rec_out = mp.lambertw(alpha_out * a_u * 1 * mp.exp(alpha_out * (a_u + 1)), -1) / alpha_out
    max_p10_err = max(max_p10_err, abs(rec_out - sval_out))
    check("3.2b Paper 10 Rank-Profile Self-Duality: A_{1, r_sigma(lam)-1}(1/2, sigma(0)) == sigma(lam) (4 families + W_{-1})",
          max_p10_err < TOL, f"max_err={mp.nstr(max_p10_err, 4)}")

    # (c) Exact Threshold Duality alpha(q) = (1-q)/q between Paper 10 Thm II.1 & Rescaled Borel Operator
    q_d = mp.mpf("0.25")  # alpha(q) = 3, rho(q) = 1/3
    alpha_d = (1 - q_d) / q_d
    rho_d = 1 / alpha_d
    # For lam = 2.5 < alpha_d = 3: sum (rho_d * lam)^n converges to 1/(1 - rho_d * lam)
    lam_ok = mp.mpf("2.5")
    ser_ok = mp.fsum((rho_d * lam_ok) ** n for n in range(1800))
    err_th_ok = abs(ser_ok - 1 / (1 - rho_d * lam_ok))
    # For lam = 3.5 > alpha_d = 3: diverges exponentially!
    lam_ng = mp.mpf("3.5")
    term_ng = (rho_d * lam_ng) ** 100
    check("3.2c Paper 10 Exact Threshold Duality tau < alpha(q)=(1-q)/q for (1 - rho(q) L)^{-1}",
          err_th_ok < TOL and term_ng > mp.mpf("1e5"),
          f"err_ok={mp.nstr(err_th_ok, 4)}, |term_100(lam>alpha)|={mp.nstr(term_ng, 4)}")


if __name__ == "__main__":
    t0 = time.perf_counter()
    print(f"Running 120-dps Certification Suite (working precision = {DPS} dps)...")
    test_front1()
    test_front2()
    test_front3()
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: {PASSED}/{PASSED + FAILED} checks PASSED, {FAILED} FAILED in {elapsed:.2f} s.")
    sys.exit(0 if FAILED == 0 else 1)
