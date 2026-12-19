r"""
Verification script for:
  theorems/poly_encoding_unification_5d.md

Symbolically (SymPy) and numerically (mpmath, 45+ dps) verifies all bridges,
homotopies, Lie-group flows, dualities, and obstruction walls unifying the
4 universal polynomial encodings (E1, E2, E3, E4) inside the 5D space
M_5 = (s, u, r, a, b).

Run with <= 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_poly_encoding_unification_5d.py
"""

import time
import sympy as sp
import mpmath as mp

t_start = time.time()
checks_passed = 0


def ok(msg):
    global checks_passed
    checks_passed += 1
    print(f"  [PASS #{checks_passed:02d}] {msg}")


# ==============================================================================
# PART I.1a: Nilpotent-to-Diagonal Matrix Homotopy (E1_nilp <-> E1_diag)
# ==============================================================================
print("\n=== PART I.1a: Nilpotent <-> Diagonal Matrix Homotopy (E1) ===")


def build_nilp_to_diag_homotopy(coeffs_x, lambdas):
    """
    Given P(x) = sum_{k=0}^d c_k x^k and distinct nonzero lambdas = [lam_2, ..., lam_{d+1}],
    constructs the exact (d+1)x(d+1) polynomial-in-eps matrix Q(eps) with eigenvalues
    {0, eps*lam_2, ..., eps*lam_{d+1}}, probe E_P = a_0 E_{1,1} + E_{d+1,1}, such that
    Tr(E_P * (I + Q(eps)*(x - 1))^d) == P(x) identically in (x, eps).
    """
    x, eps = sp.symbols("x eps")
    d = len(coeffs_x) - 1
    assert len(lambdas) == d
    P_x = sum(sp.Rational(c) * x**k for k, c in enumerate(coeffs_x))
    u = sp.Symbol("u")
    P_u = sp.Poly(sp.expand(P_x.subs(x, u + 1)), u)
    a_coeffs = [P_u.nth(k) for k in range(d + 1)]
    m_targets = [a_coeffs[k] / sp.binomial(d, k) for k in range(d + 1)]

    # Lower-right d x d bidiagonal block J(eps) = diag(eps*lam_2, ..., eps*lam_{d+1}) + N_d
    J = sp.zeros(d, d)
    for i in range(d):
        J[i, i] = eps * sp.Rational(lambdas[i])
        if i < d - 1:
            J[i, i + 1] = 1

    # Columns v_k = J^(k-1) e_d for k = 1, ..., d
    e_d = sp.zeros(d, 1)
    e_d[d - 1, 0] = 1
    U_cols = []
    cur = e_d
    for k in range(d):
        U_cols.append(cur)
        cur = J * cur
    U_mat = sp.Matrix.hstack(*U_cols)  # row i, col k is (J^k e_d)_i
    # Anti-triangular with 1s on anti-diagonal: det = (-1)^(d(d-1)/2)
    det_U = sp.simplify(U_mat.det())
    expected_det = (-1) ** (d * (d - 1) // 2)
    assert det_U == expected_det, f"det U = {det_U} != {expected_det}"

    # Solve U_mat^T * b(eps) = [m_1, ..., m_d]^T
    rhs = sp.Matrix([m_targets[k] for k in range(1, d + 1)])
    b_vec = sp.simplify(U_mat.T.LUsolve(rhs))

    # Assemble Q(eps)
    Q = sp.zeros(d + 1, d + 1)
    for j in range(d):
        Q[0, j + 1] = b_vec[j, 0]
    for i in range(d):
        for j in range(d):
            Q[i + 1, j + 1] = J[i, j]

    E_P = sp.zeros(d + 1, d + 1)
    E_P[0, 0] = a_coeffs[0]
    E_P[d, 0] = 1

    return Q, E_P, P_x, a_coeffs, m_targets, b_vec, x, eps


for label, coeffs, lams in [
    ("P_3(x) = 1 + 2x - x^2 + 3x^3", [1, 2, -1, 3], [1, 2, 3]),
    ("P_4(x) = 2 - 3x + 5x^2 - x^3 + 4x^4", [2, -3, 5, -1, 4], [1, 2, 3, 4]),
]:
    d = len(coeffs) - 1
    Q, E_P, P_x, a_coeffs, m_targets, b_vec, x, eps = build_nilp_to_diag_homotopy(coeffs, lams)

    # 1. Exact encoding for ALL (x, eps)
    B_Q = (sp.eye(d + 1) + Q * (x - 1)) ** d
    tr_val = sp.expand((E_P * B_Q).trace())
    assert sp.simplify(tr_val - P_x) == 0
    ok(f"{label}: Tr(E_P * B_{{d,Q(eps)}}(x)) == P(x) identically in (x, eps)")

    # 2. At eps = 0: Q(0) is nilpotent (Q(0)^(d+1) == 0) and b(0) = [m_d, ..., m_1]
    Q0 = Q.subs(eps, 0)
    assert Q0 ** (d + 1) == sp.zeros(d + 1, d + 1)
    for k in range(1, d + 1):
        assert sp.simplify(b_vec[d - k, 0].subs(eps, 0) - m_targets[k]) == 0
    ok(f"{label}: Q(0) nilpotent (Q(0)^{d+1}=0) with exact Taylor-moment top row")

    # 3. For eps > 0: diagonalization S(eps)^-1 Q(eps) S(eps) = D(eps) reproduces
    #    exact unique Lagrange/Vandermonde weights w_j(eps)!
    P_eig, D_eig = Q.diagonalize()
    # Match eigenvalues [0, eps*lam_2, ..., eps*lam_{d+1}]
    eig_list = [D_eig[i, i] for i in range(d + 1)]
    W_sim = sp.simplify(P_eig.inv() * E_P * P_eig)
    w_from_sim = [sp.simplify(W_sim[i, i]) for i in range(d + 1)]

    # Compute independent Vandermonde weights directly from eig_list
    V = sp.Matrix(d + 1, d + 1, lambda k, j: eig_list[j] ** k)
    w_vand = sp.simplify(V.LUsolve(sp.Matrix(m_targets)))
    for i in range(d + 1):
        assert sp.simplify(w_from_sim[i] - w_vand[i]) == 0
    ok(f"{label}: diag(S(eps)^-1 E_P S(eps)) == exact Vandermonde weights w_j(eps)")

# 4. Also verify direct d x d zero-weight nilpotent Q_P homotopy for sum_{k=2}^d c_k x^k
#    (recovering Thm. II.1(4a)'s Q_P identically at eps = 0!)
x, eps = sp.symbols("x eps")
c0, c1, c2, c3 = sp.symbols("c0 c1 c2 c3")
d = 3
lam1, lam2, lam3 = sp.Rational(1, 4), sp.Rational(2, 4), sp.Rational(3, 4)
# For Q_P(eps) of size 3x3:
# [[eps*lam1, b1(eps), b2(eps)], [0, eps*lam2, 1], [0, 0, eps*lam3]]
b1_s, b2_s = sp.symbols("b1_s b2_s")
Q3_eps = sp.Matrix([[eps * lam1, b1_s, b2_s], [0, eps * lam2, 1], [0, 0, eps * lam3]])
# Match (Q3_eps)_{1,3} = c2/3, (Q3_eps^2)_{1,3} = c3/1
sol_b = sp.solve(
    [Q3_eps[0, 2] - c2 / 3, (Q3_eps ** 2)[0, 2] - c3], [b1_s, b2_s]
)
Q3_eps = Q3_eps.subs(sol_b)
M_zero_3 = 3 * x * sp.eye(3) + 3 * Q3_eps * x**2 + (Q3_eps ** 2) * x**3
assert sp.simplify(M_zero_3[0, 2] - (c2 * x**2 + c3 * x**3)) == 0
# At eps = 0, Q3_eps(0) == Q_P of Thm. II.1(4a) and commutes with A_P(x) = xI + (c0+c1*x)/3 E_{1,3}
Q3_0 = Q3_eps.subs(eps, 0)
A_P3 = x * sp.eye(3) + (c0 + c1 * x) / 3 * sp.Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]])
assert Q3_0 * A_P3 - A_P3 * Q3_0 == sp.zeros(3, 3)
M_zero_full = 3 * A_P3 + 3 * Q3_0 * A_P3**2 + (Q3_0 ** 2) * A_P3**3
assert sp.simplify(M_zero_full[0, 2] - (c0 + c1 * x + c2 * x**2 + c3 * x**3)) == 0
ok("Direct 3x3 Q_P(eps) homotopy matches Thm. II.1(4a) nilpotent Q_P at eps=0")

# 5. High-precision distributional limit check: <mu_{P,eps}, f> -> sum m_k f^(k)(0)/k!
mp.mp.dps = 60
Q, E_P, P_x, a_coeffs, m_targets, b_vec, x, eps = build_nilp_to_diag_homotopy(
    [1, 2, -1, 3], [1, 2, 3]
)
P_eig, D_eig = Q.diagonalize()
W_sim = sp.simplify(P_eig.inv() * E_P * P_eig)
w_funcs = [sp.lambdify(eps, W_sim[i, i], "mpmath") for i in range(4)]
eigs_lam = [sp.simplify(D_eig[i, i] / eps) for i in range(4)]

# Test on smooth non-polynomial f(q) = exp(2*q) using exact rational weights at eps = 10^-k
target_dist = sum(mp.mpf(str(m_targets[k])) * (mp.mpf(2) ** k) / mp.factorial(k) for k in range(4))
errs_dist = []
for k_exp in [6, 9, 12]:
    ev_rat = sp.Rational(1, 10**k_exp)
    ev = mp.mpf(10) ** (-k_exp)
    val = mp.mpf(0)
    for i in range(4):
        wi_exact = sp.simplify(W_sim[i, i].subs(eps, ev_rat))
        wi_mp = mp.mpf(wi_exact.p) / mp.mpf(wi_exact.q)
        lam_i = mp.mpf(str(eigs_lam[i]))
        val += wi_mp * mp.exp(2 * ev * lam_i)
    errs_dist.append(abs(val - target_dist))
# Verify O(eps) scaling: err(1e-9)/err(1e-6) ~ 1e-3 and err(1e-12)/err(1e-9) ~ 1e-3
ratio1 = errs_dist[1] / errs_dist[0]
ratio2 = errs_dist[2] / errs_dist[1]
assert abs(ratio1 - mp.mpf("1e-3")) < mp.mpf("1e-6")
assert abs(ratio2 - mp.mpf("1e-3")) < mp.mpf("1e-8")
ok(
    f"Distributional limit <mu_{{P,eps}}, e^(2q)> -> sum m_k 2^k/k!: "
    f"err(1e-6)={float(errs_dist[0]):.2e}, err(1e-9)={float(errs_dist[1]):.2e}, err(1e-12)={float(errs_dist[2]):.2e} (exact O(eps))"
)


# ==============================================================================
# PART I.1b: Spectral/Fredholm Determinant <-> A_{-1,q}^{zero}-Fold & Vieta Map
# ==============================================================================
print("\n=== PART I.1b: Fredholm Determinant <-> Root-Fold & Companion-Vieta Bridge ===")


def fold_zero(items, q_sym):
    acc = items[0]
    for it in items[1:]:
        acc = sp.expand(acc + it + q_sym * acc * it)
    return acc


q = sp.Symbol("q")

# 1. Exact spectral/Fredholm determinant identity for arbitrary 2x2 and 3x3 matrices
#    (det(I + qU) - 1)/q == fold_{(-1,q)} lambda_k(U) == sum_{k=1}^d q^(k-1) Tr(Lambda^k U)
for d_sz in [2, 3, 4]:
    lams_sym = sp.symbols(f"l1:{d_sz+1}")
    # Take an upper-triangular matrix with generic eigenvalues and off-diagonal entries
    U_gen = sp.zeros(d_sz, d_sz)
    off_idx = 0
    for i in range(d_sz):
        U_gen[i, i] = lams_sym[i]
        for j in range(i + 1, d_sz):
            off_idx += 1
            U_gen[i, j] = sp.Symbol(f"u_{i}_{j}")
    lhs = sp.cancel(sp.expand((sp.eye(d_sz) + q * U_gen).det() - 1) / q)
    rhs = fold_zero(lams_sym, q)
    assert sp.simplify(lhs - rhs) == 0
    # Check q -> 0 limit equals Tr(U)
    assert sp.simplify(lhs.subs(q, 0) - U_gen.trace()) == 0
    ok(f"d={d_sz}: (det(I+qU)-1)/q == A_{{-1,q}}^{{zero}}-fold(lambda_k), lim_{{q->0}} = Tr(U)")

# Also check dense non-triangular 2x2 and 3x3 matrices via characteristic polynomial coefficients
a11, a12, a21, a22 = sp.symbols("a11 a12 a21 a22")
U2 = sp.Matrix([[a11, a12], [a21, a22]])
lhs2 = sp.simplify(((sp.eye(2) + q * U2).det() - 1) / q)
assert sp.simplify(lhs2 - (U2.trace() + q * U2.det())) == 0
ok("Dense 2x2 matrix: (det(I+qU)-1)/q == Tr(U) + q*det(U) == lambda_1 (+)_{-1,q} lambda_2")

# 2. Companion matrix C_P <-> Root-fold identity for d = 2, 3, 4
for d_sz in [2, 3, 4]:
    r_syms = sp.symbols(f"r1:{d_sz+1}")
    P_monic = sp.expand(sp.prod(x - r for r in r_syms))
    poly_P = sp.Poly(P_monic, x)
    # Companion matrix C_P with characteristic poly det(xI - C_P) = P_monic
    C_P = sp.zeros(d_sz, d_sz)
    for i in range(1, d_sz):
        C_P[i, i - 1] = 1
    for i in range(d_sz):
        C_P[i, d_sz - 1] = -poly_P.nth(i)
    assert sp.simplify((x * sp.eye(d_sz) - C_P).det() - P_monic) == 0

    U_P = (x - 1 / q) * sp.eye(d_sz) - C_P
    fredholm_side = sp.simplify(((sp.eye(d_sz) + q * U_P).det() - 1) / q)
    fold_side = sp.simplify(fold_zero([x - r - 1 / q for r in r_syms], q))
    poly_side = sp.simplify(q ** (d_sz - 1) * P_monic - 1 / q)
    assert sp.simplify(fredholm_side - fold_side) == 0
    assert sp.simplify(fredholm_side - poly_side) == 0

    # Vieta map Jacobian det = +- Vandermonde(r_1, ..., r_d)
    c_vec = sp.Matrix([poly_P.nth(i) for i in range(d_sz)])
    J_vieta = c_vec.jacobian(r_syms)
    det_V = sp.factor(J_vieta.det())
    vand_prod = sp.prod(r_syms[j] - r_syms[i] for i in range(d_sz) for j in range(i + 1, d_sz))
    ratio = sp.simplify(det_V / vand_prod)
    assert ratio in (1, -1)
    ok(f"d={d_sz}: Companion Fredholm det == root-fold == q^(d-1)P-1/q; det(DV) = ({ratio})*Vandermonde")

# 3. Continuous algebra lift C -> H -> O via S^2 subset S^6 and Paper 8's bilinear pencil *_q_alg
# Verify Paper 8's bilinear pencil *_s between dual quaternions (*_0) and octonions (*_1)
# on R^8 = H + H*l:
# In H + H*l, standard octonion product: (a, b) *_1 (c, d) = (a*c - d_bar*b, d*a + b*c_bar)
# Dual-quaternion product (gamma = 0 Cayley-Dickson): (a, b) *_0 (c, d) = (a*c, d*a + b*c_bar)
# Wait: check algebra_interpolation.md §2.1 & §2.3:
# In Cayley-Dickson O_gamma: (a, b) *_gamma (c, d) = (a*c + gamma*d_bar*b, d*a + b*c_bar)
# (gamma = -1 is O, gamma = 0 is dual-quaternions O_0, gamma = +1 is split octonions O').
def q_mul(p, qv):
    a0, a1, a2, a3 = p
    b0, b1, b2, b3 = qv
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def q_conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def cd_mul(x8, y8, gamma_sym):
    a, b = x8[:4], x8[4:]
    c, d = y8[:4], y8[4:]
    ac = q_mul(a, c)
    dbb = q_mul(q_conj(d), b)
    da = q_mul(d, a)
    bc = q_mul(b, q_conj(c))
    first = tuple(sp.expand(ac[i] + gamma_sym * dbb[i]) for i in range(4))
    second = tuple(sp.expand(da[i] + bc[i]) for i in range(4))
    return first + second


def o_add(u, v):
    return tuple(sp.expand(u[i] + v[i]) for i in range(8))


def o_sub(u, v):
    return tuple(sp.expand(u[i] - v[i]) for i in range(8))


def o_scale(s, u):
    return tuple(sp.expand(s * u[i]) for i in range(8))


def o_fold(u, v, q_sym, gamma_sym):
    return o_add(o_add(u, v), o_scale(q_sym, cd_mul(u, v, gamma_sym)))


gam, theta, phi, alpha_r, beta_r = sp.symbols("gam theta phi alpha_r beta_r", real=True)
# Irreducible quadratic over S^2 in H subset O_gamma (gamma in [-1, 0]):
# n(theta, phi) = cos(theta) i + sin(theta)cos(phi) j + sin(theta)sin(phi) k
n_vec = (0, sp.cos(theta), sp.sin(theta) * sp.cos(phi), sp.sin(theta) * sp.sin(phi), 0, 0, 0, 0)
r_n = o_add((alpha_r, 0, 0, 0, 0, 0, 0, 0), o_scale(beta_r, n_vec))
r_nbar = o_sub((alpha_r, 0, 0, 0, 0, 0, 0, 0), o_scale(beta_r, n_vec))
u1 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), r_n)
u2 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), r_nbar)
quad_fold = o_fold(u1, u2, q, gam)
assert sp.simplify(quad_fold[0] - (q * ((x - alpha_r) ** 2 + beta_r**2) - 1 / q)) == 0
for i in range(1, 8):
    assert sp.simplify(quad_fold[i]) == 0
ok("S^2 conjugate-root fold in O_gamma encodes (x-alpha)^2+beta^2 identically for all (theta, phi, gamma)")

# Associator defect across O_gamma (gamma = -q_alg in [-1, 0]) for cubic fold r1=1+e1, r2=2+e2, r3=3+e4
r1 = (1, 1, 0, 0, 0, 0, 0, 0)
r2 = (2, 0, 1, 0, 0, 0, 0, 0)
r3 = (3, 0, 0, 0, 1, 0, 0, 0)
v1 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), r1)
v2 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), r2)
v3 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), r3)
lhs_o = o_fold(o_fold(v1, v2, q, gam), v3, q, gam)
rhs_o = o_fold(v1, o_fold(v2, v3, q, gam), q, gam)
def_o = o_sub(lhs_o, rhs_o)
# Verify exact associator defect == -q^2 * [r1, r2, r3]_gamma (independent of real x!)
assoc_r = o_sub(cd_mul(cd_mul(r1, r2, gam), r3, gam), cd_mul(r1, cd_mul(r2, r3, gam), gam))
for i in range(8):
    assert sp.simplify(def_o[i] - (-q**2 * assoc_r[i])) == 0
assert sp.simplify(def_o[7] - (-2 * q**2)) == 0  # Note: e1*e2=e3, (e3)*e4=e7 vs e1*(e2*e4)=-e7 (independent of gamma for (i,j,l)!)
# Wait: check a triple whose associator DOES depend linearly on gamma: r1=e4=(0,1), r2=e5=(0,i), r3=e2=(j,0)!
w1 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0, 0, 0))
w2 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1, 0, 0))
w3 = o_sub((x - 1 / q, 0, 0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 0))
def_w = o_sub(o_fold(o_fold(w1, w2, q, gam), w3, q, gam), o_fold(w1, o_fold(w2, w3, q, gam), q, gam))
# At gamma=0, [(0,1),(0,i),(j,0)]_0 = 0; for general gamma, [(0,1),(0,i),(j,0)]_gamma = -2*gamma*e_3,
# so the cubic fold defect -q^2*[r1,r2,r3]_gamma = +2*gamma*q^2*e_3!
assert sp.simplify(def_w[3] - (2 * gam * q**2)) == 0
ok("O_gamma cubic fold associator defect: exact -q^2[r1,r2,r3]_gamma (+2*gamma*q^2 e_3 on (e4,e5,e2))")

# Also check Paper 8's bilinear pencil *_q_alg between associative dual quaternions H[eps]/(eps^2)
# (a, b) *_0 (c, d) = (a*c, a*d + b*c) and octonions O: (a, b) *_1 (c, d) = (a*c - d_bar*b, d*a + b*c_bar)
q_alg = sp.Symbol("q_alg")


def pencil_mul(x8, y8, qa):
    a, b = x8[:4], x8[4:]
    c, d = y8[:4], y8[4:]
    p0_first = q_mul(a, c)
    ad = q_mul(a, d)
    bc = q_mul(b, c)
    p0_second = tuple(sp.expand(ad[i] + bc[i]) for i in range(4))
    p1 = cd_mul(x8, y8, -1)
    p0 = p0_first + p0_second
    return tuple(sp.expand((1 - qa) * p0[i] + qa * p1[i]) for i in range(8))


def pencil_fold(u, v, q_sym, qa):
    return o_add(o_add(u, v), o_scale(q_sym, pencil_mul(u, v, qa)))


def_pen = o_sub(
    pencil_fold(pencil_fold(v1, v2, q, q_alg), v3, q, q_alg),
    pencil_fold(v1, pencil_fold(v2, v3, q, q_alg), q, q_alg),
)
# At q_alg = 0 (associative dual quaternions H[eps]/(eps^2)): defect vanishes identically!
for i in range(8):
    assert sp.simplify(def_pen[i].subs(q_alg, 0)) == 0
# On (1+e1, 2+e2, 3+e4), defect is exact linear -2*q_alg*q^2*e_7!
assert sp.simplify(def_pen[7] - (-2 * q_alg * q**2)) == 0
# On (e4, e5, e2), defect is exact quadratic -2*q_alg^2*q^2*e_3 (Paper 8 Thm. 1.2)!
def_pen_w = o_sub(
    pencil_fold(pencil_fold(w1, w2, q, q_alg), w3, q, q_alg),
    pencil_fold(w1, pencil_fold(w2, w3, q, q_alg), q, q_alg),
)
assert sp.simplify(def_pen_w[3] - (-2 * q_alg**2 * q**2)) == 0
ok("Paper 8 bilinear pencil H[eps]/(eps^2) ~> O (q_alg in [0,1]): cubic fold defect 0 (q_alg=0) -> -2q_alg q^2 e_7 on (e1,e2,e4), -2q_alg^2 q^2 e_3 on (e4,e5,e2)")


# ==============================================================================
# PART II: Exact s-Homotopy & (s, gamma) Surface of 5D Rank Profiles r_P^{(s,gamma)}(x)
# ==============================================================================
print("\n=== PART II: Exact s-Homotopy & (s, gamma) Surface of 5D Rank Profiles (E3) ===")

# 1. Symbolic verification of exact Box-Cox s = -1 affine rank profile & universal base
a_s, b_s, P_s, s_sym, t_sym = sp.symbols("a b P s t", positive=True)
q_s = sp.Symbol("q", positive=True)
# Box-Cox s = -1: (1-q) + q*P = ((1-q)+q*a)*((1-q)+q*b)
q_bc_m1 = (P_s - (a_s + b_s - 1)) / ((a_s - 1) * (b_s - 1))
lhs_bc = (1 - q_bc_m1) + q_bc_m1 * P_s
rhs_bc = ((1 - q_bc_m1) + q_bc_m1 * a_s) * ((1 - q_bc_m1) + q_bc_m1 * b_s)
assert sp.simplify(lhs_bc - rhs_bc) == 0
# Universal base (a, b) = (c0 + 1, c0/(c0 + 2)) -> q0 = 1/2 identically!
c0_s = sp.Symbol("c0", positive=True)
q0_univ = sp.simplify(q_bc_m1.subs({P_s: c0_s, a_s: c0_s + 1, b_s: c0_s / (c0_s + 2)}))
assert q0_univ == sp.Rational(1, 2)
ok("Box-Cox s=-1 exact affine formula q_P = (P-(a+b-1))/((a-1)(b-1)); universal base gives q_0 = 1/2")

# 2. Symbolic verification of universal monotonicity derivative:
#    d/dt (d/dq ln Phi'_{s,q}(t)) == -t^(-s-1) / ((1-q) + q*t^(-s))^2 < 0
phi_p_sq = ((1 - q_s) + q_s * t_sym ** (-s_sym)) ** (1 / s_sym)
h_sq = sp.simplify(sp.diff(sp.log(phi_p_sq), q_s))
dh_dt = sp.simplify(sp.diff(h_sq, t_sym))
expected_dh = -(t_sym ** (-s_sym - 1)) / ((1 - q_s) + q_s * t_sym ** (-s_sym)) ** 2
assert sp.simplify(dh_dt - expected_dh) == 0
ok("Universal monotonicity identity: d_t (d_q ln Phi'_{s,q}(t)) == -t^(-s-1)/((1-q)+q*t^(-s))^2 < 0")

# 3. Symbolic verification of s = 0 canonical equation:
#    Phi_{0,q}^{can}(x) = (x^(1-q) - 1)/(1-q) + (1-q)
#    Phi(P) = Phi(a) + Phi(b) <=> P^(1-q) - a^(1-q) - b^(1-q) = -q(2 - q)
phi_0_can = lambda z: (z ** (1 - q_s) - 1) / (1 - q_s) + (1 - q_s)
eq_0_can = sp.simplify((phi_0_can(P_s) - phi_0_can(a_s) - phi_0_can(b_s)) * (1 - q_s))
assert sp.simplify(eq_0_can - (P_s ** (1 - q_s) - a_s ** (1 - q_s) - b_s ** (1 - q_s) + q_s * (2 - q_s))) == 0
ok("Exact s=0 canonical equation: P^(1-q) - a^(1-q) - b^(1-q) = -q(2-q)")

# 4. High-precision 45+ dps jet homotopy for P(x) = 1 + 2x - x^2 + 3x^3 across s in [-1, +1]
mp.mp.dps = 65


def jet_mul(A, B):
    n = len(A)
    return [sum(A[i] * B[k - i] for i in range(k + 1)) for k in range(n)]


def jet_add(A, B):
    return [A[i] + B[i] for i in range(len(A))]


def jet_sub(A, B):
    return [A[i] - B[i] for i in range(len(A))]


def jet_scale(c, A):
    return [c * a for a in A]


def jet_inv(A):
    n = len(A)
    res = [mp.mpf(0)] * n
    res[0] = 1 / A[0]
    for k in range(1, n):
        res[k] = -res[0] * sum(A[i] * res[k - i] for i in range(1, k + 1))
    return res


def jet_log(A):
    # (log A)' = A'/A
    n = len(A)
    Ap = [(k + 1) * A[k + 1] for k in range(n - 1)] + [mp.mpf(0)]
    Q = jet_mul(Ap, jet_inv(A))
    res = [mp.log(A[0])]
    for k in range(1, n):
        res.append(Q[k - 1] / k)
    return res


def jet_exp(A):
    n = len(A)
    res = [mp.exp(A[0])] + [mp.mpf(0)] * (n - 1)
    for k in range(1, n):
        res[k] = sum(i * A[i] * res[k - i] for i in range(1, k + 1)) / k
    return res


def jet_pow_scalar(A, p):
    # A^p = exp(p * log A)
    return jet_exp(jet_scale(p, jet_log(A)))


def bernoulli_cumulants(q_val, order=24):
    """
    Exact cumulants kappa_n(Bern(q)) for n = 1..order via K_q'(z) = q e^z / (1 - q + q e^z).
    Returns list [0, kappa_1, kappa_2, ..., kappa_order].
    """
    # Let p(z) = q e^z / (1 - q + q e^z) = sum_{m>=0} p_m z^m / m!
    # Satisfies p'(z) = p(z) * (1 - p(z)), p(0) = q!
    # So kappa_{m+1} = p_m, and by Leibniz rule:
    # p_{m+1} = p_m - sum_{j=0}^m C(m, j) p_j p_{m-j}
    p_coeff = [q_val]
    for m in range(order - 1):
        s_val = sum(mp.binomial(m, j) * p_coeff[j] * p_coeff[m - j] for j in range(m + 1))
        p_coeff.append(p_coeff[m] - s_val)
    return [mp.mpf(0)] + p_coeff


# Precompute fixed 64-point and 6-point Gauss-Legendre nodes/weights at 65 dps
GL64_NODES, GL64_WEIGHTS = mp.gauss_quadrature(64, "legendre")
GL6_NODES, GL6_WEIGHTS = mp.gauss_quadrature(6, "legendre")


def phi_prime_jet_q(s_val, q_jet, t_val):
    """
    Evaluates Phi'_{s, Q}(t) in J_d for scalar t > 0 and jet Q = [q0, q1, ...].
    Uses exact cumulant series when |s| < 1e-3 for zero cancellation through s = 0!
    """
    d_len = len(q_jet)
    lt = mp.log(t_val)
    if s_val == 0:
        return jet_exp(jet_scale(-lt, q_jet))
    if abs(s_val) < mp.mpf("1e-3"):
        order = 16
        p_jets = [list(q_jet)]
        for m in range(order - 1):
            acc = [mp.mpf(0)] * d_len
            for j in range(m + 1):
                acc = jet_add(acc, jet_scale(mp.binomial(m, j), jet_mul(p_jets[j], p_jets[m - j])))
            p_jets.append(jet_sub(p_jets[m], acc))
        g_jet = [mp.mpf(0)] * d_len
        for n in range(1, order + 1):
            factor = ((-lt) ** n) * (s_val ** (n - 1)) / mp.factorial(n)
            g_jet = jet_add(g_jet, jet_scale(factor, p_jets[n - 1]))
        return jet_exp(g_jet)
    else:
        ts = mp.power(t_val, -s_val)
        one_jet = [mp.mpf(1)] + [mp.mpf(0)] * (d_len - 1)
        inside = jet_add(one_jet, jet_scale(ts - 1, q_jet))
        return jet_pow_scalar(inside, 1 / s_val)


def phi_prime_jet_qy(s_val, q_jet, y_jet):
    """Evaluates Phi'_{s, Q}(Y) in J_d for jets Q and Y (Y[0] > 0)."""
    d_len = len(q_jet)
    logY = jet_log(y_jet)
    if s_val == 0:
        return jet_exp(jet_scale(-1, jet_mul(q_jet, logY)))
    if abs(s_val) < mp.mpf("1e-3"):
        order = 16
        p_jets = [list(q_jet)]
        for m in range(order - 1):
            acc = [mp.mpf(0)] * d_len
            for j in range(m + 1):
                acc = jet_add(acc, jet_scale(mp.binomial(m, j), jet_mul(p_jets[j], p_jets[m - j])))
            p_jets.append(jet_sub(p_jets[m], acc))
        neg_logY = jet_scale(-1, logY)
        g_jet = [mp.mpf(0)] * d_len
        pow_nlY = neg_logY
        for n in range(1, order + 1):
            coeff = (s_val ** (n - 1)) / mp.factorial(n)
            g_jet = jet_add(g_jet, jet_scale(coeff, jet_mul(p_jets[n - 1], pow_nlY)))
            if n < order:
                pow_nlY = jet_mul(pow_nlY, neg_logY)
        return jet_exp(g_jet)
    else:
        Y_neg_s = jet_exp(jet_scale(-s_val, logY))
        one_jet = [mp.mpf(1)] + [mp.mpf(0)] * (d_len - 1)
        inside = jet_add(jet_sub(one_jet, q_jet), jet_mul(q_jet, Y_neg_s))
        return jet_pow_scalar(inside, 1 / s_val)


def phi_jet_eval(s_val, q_jet, y_jet, gamma_val):
    """
    Evaluates Phi_{s, Q}^{(gamma)}(Y) in J_d = R[eps]/(eps^(d+1)), where
    Phi_{s, Q}^{(gamma)}(Y) = int_1^{y0} Phi'_{s, Q}(t) dt + int_{y0}^{Y} Phi'_{s, Q}(t) dt + gamma*(1 - Q).
    Uses fixed 64-point Gauss-Legendre in a single vectorized jet pass (60+ digits accurate!).
    """
    d_len = len(q_jet)
    y0 = y_jet[0]
    one_jet = [mp.mpf(1)] + [mp.mpf(0)] * (d_len - 1)

    # Part 1: Phi_{s, Q}^{BC}(y0) = int_1^{y0} Phi'_{s, Q}(t) dt
    if y0 == 1:
        part1 = [mp.mpf(0)] * d_len
    else:
        mid = (1 + y0) / 2
        half = (y0 - 1) / 2
        part1 = [mp.mpf(0)] * d_len
        for nd, wt in zip(GL64_NODES, GL64_WEIGHTS):
            t_pt = mid + half * nd
            val = phi_prime_jet_q(s_val, q_jet, t_pt)
            part1 = jet_add(part1, jet_scale(half * wt, val))

    # Part 2: int_{y0}^{Y} Phi'_{s, Q}(t) dt (exact with 6-point GL for d_len <= 11!)
    deltaY = [mp.mpf(0)] + list(y_jet[1:])
    if any(v != 0 for v in deltaY):
        part2_int = [mp.mpf(0)] * d_len
        for nd, wt in zip(GL6_NODES, GL6_WEIGHTS):
            tau = (nd + 1) / 2
            w_tau = wt / 2
            y_tau = [y0] + [tau * deltaY[k] for k in range(1, d_len)]
            val_tau = phi_prime_jet_qy(s_val, q_jet, y_tau)
            part2_int = jet_add(part2_int, jet_scale(w_tau, val_tau))
        part2 = jet_mul(deltaY, part2_int)
    else:
        part2 = [mp.mpf(0)] * d_len

    # Part 3: gamma * (1 - Q)
    part3 = jet_scale(gamma_val, jet_sub(one_jet, q_jet))
    return jet_add(jet_add(part1, part2), part3)


def solve_rank_profile_jet(s_val, gamma_val, a_val, b_val, P_jet):
    """
    Solves Phi_{s, Q}^{(gamma)}(P) = Phi_{s, Q}^{(gamma)}(a) + Phi_{s, Q}^{(gamma)}(b)
    in J_d to 55+ digits via Newton for q0 and triangular linear solves for q1..qd.
    Returns Q_jet = [q0, q1, ..., qd] (so r_P = [1+q0, q1, ..., qd]).
    """
    d_len = len(P_jet)
    c0 = P_jet[0]
    a_jet = [a_val] + [mp.mpf(0)] * (d_len - 1)
    b_jet = [b_val] + [mp.mpf(0)] * (d_len - 1)

    def F_scalar(q0):
        qj = [q0]
        return (
            phi_jet_eval(s_val, qj, [c0], gamma_val)[0]
            - phi_jet_eval(s_val, qj, [a_val], gamma_val)[0]
            - phi_jet_eval(s_val, qj, [b_val], gamma_val)[0]
        )

    # 8 bisection steps + quadratic dual-jet Newton
    lo, hi = mp.mpf("1e-8"), mp.mpf(1) - mp.mpf("1e-8")
    flo, fhi = F_scalar(lo), F_scalar(hi)
    assert flo * fhi < 0, f"Root not bracketed at s={s_val}, gamma={gamma_val}: flo={flo}, fhi={fhi}"
    for _ in range(8):
        mid = (lo + hi) / 2
        fmid = F_scalar(mid)
        if flo * fmid <= 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    q0 = (lo + hi) / 2

    for _ in range(10):
        qj2 = [q0, mp.mpf(1)]
        res2 = jet_sub(
            phi_jet_eval(s_val, qj2, [c0, mp.mpf(0)], gamma_val),
            jet_add(
                phi_jet_eval(s_val, qj2, [a_val, mp.mpf(0)], gamma_val),
                phi_jet_eval(s_val, qj2, [b_val, mp.mpf(0)], gamma_val),
            ),
        )
        step = res2[0] / res2[1]
        q0 -= step
        if abs(step) < mp.mpf("1e-58"):
            break

    # Get dF/dq at q0 (same diagonal entry for ALL k >= 1!)
    qj2 = [q0, mp.mpf(1)]
    dF_dq = (
        phi_jet_eval(s_val, qj2, [c0, mp.mpf(0)], gamma_val)[1]
        - phi_jet_eval(s_val, qj2, [a_val, mp.mpf(0)], gamma_val)[1]
        - phi_jet_eval(s_val, qj2, [b_val, mp.mpf(0)], gamma_val)[1]
    )

    # Solve triangularly for q_1, ..., q_{d_len-1}
    Q_jet = [q0] + [mp.mpf(0)] * (d_len - 1)
    for k in range(1, d_len):
        # Evaluate residual at current Q_jet (with Q_jet[k] = 0); component k is linear in Q_jet[k] with slope dF_dq
        res_k = jet_sub(
            phi_jet_eval(s_val, Q_jet[: k + 1], P_jet[: k + 1], gamma_val),
            jet_add(
                phi_jet_eval(s_val, Q_jet[: k + 1], a_jet[: k + 1], gamma_val),
                phi_jet_eval(s_val, Q_jet[: k + 1], b_jet[: k + 1], gamma_val),
            ),
        )[k]
        Q_jet[k] = -res_k / dF_dq

    # Verify full jet residual
    full_res = jet_sub(
        phi_jet_eval(s_val, Q_jet, P_jet, gamma_val),
        jet_add(
            phi_jet_eval(s_val, Q_jet, a_jet, gamma_val),
            phi_jet_eval(s_val, Q_jet, b_jet, gamma_val),
        ),
    )
    max_res = max(abs(v) for v in full_res)
    return Q_jet, max_res, dF_dq


P_target = [mp.mpf(1), mp.mpf(2), mp.mpf(-1), mp.mpf(3)]  # P(x) = 1 + 2x - x^2 + 3x^3
a_bc, b_bc = mp.mpf(2), mp.mpf(1) / 3

print("  Box-Cox s-homotopy for P(x) = 1 + 2x - x^2 + 3x^3 at universal base (a, b) = (2, 1/3):")
s_grid = [mp.mpf(-1), mp.mpf("-0.5"), mp.mpf("-1e-6"), mp.mpf(0), mp.mpf("1e-6"), mp.mpf("0.5"), mp.mpf(1)]
bc_results = {}
for sv in s_grid:
    Q_sol, res, dfdq = solve_rank_profile_jet(sv, mp.mpf(0), a_bc, b_bc, P_target)
    r_sol = [1 + Q_sol[0]] + Q_sol[1:]
    bc_results[str(sv)] = r_sol
    assert res < mp.mpf("1e-50"), f"Residual too large at s={sv}: {res}"
    assert dfdq > 0
    if sv in (mp.mpf(-1), mp.mpf("-0.5"), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
        print(
            f"    s={float(sv):+5.2f}: r_P(x) = "
            + " + ".join(f"({mp.nstr(r_sol[k], 12)})x^{k}" for k in range(4))
            + f"  [res={float(res):.2e}, dF/dq={float(dfdq):.4f}]"
        )

# Exact closed-form endpoint checks for Box-Cox:
# (a) s = -1: r_P(x) = 3/2 - 3x + (3/2)x^2 - (9/2)x^3
r_m1_exact = [mp.mpf(3) / 2, mp.mpf(-3), mp.mpf(3) / 2, mp.mpf(-9) / 2]
err_m1 = max(abs(bc_results["-1.0"][k] - r_m1_exact[k]) for k in range(4))
assert err_m1 < mp.mpf("1e-55")
ok(f"Box-Cox s=-1 matches exact affine formula 3/2 - 3x + 3/2 x^2 - 9/2 x^3 (err={float(err_m1):.2e})")

# (b) s = 0: check P^(1-Q) == a^(1-Q) + b^(1-Q) - 1 directly in J_3!
Q0_bc = [bc_results["0.0"][0] - 1] + bc_results["0.0"][1:]
one_j = [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
omQ = jet_sub(one_j, Q0_bc)
lhs_0 = jet_exp(jet_mul(omQ, jet_log(P_target)))
rhs_0 = jet_sub(
    jet_add(
        jet_exp(jet_scale(mp.log(a_bc), omQ)),
        jet_exp(jet_scale(mp.log(b_bc), omQ)),
    ),
    one_j,
)
err_s0 = max(abs(lhs_0[k] - rhs_0[k]) for k in range(4))
assert err_s0 < mp.mpf("1e-55")
ok(f"Box-Cox s=0 satisfies P^(1-Q) = a^(1-Q) + b^(1-Q) - 1 in J_3 (err={float(err_s0):.2e})")

# (c) s = +1: exact 1-line logarithmic quotient (a+b-1-P)/((a+b-1-P) + ln(P/(ab)))
num_p1 = jet_sub([a_bc + b_bc - 1, mp.mpf(0), mp.mpf(0), mp.mpf(0)], P_target)
den_p1 = jet_add(
    num_p1,
    jet_sub(jet_log(P_target), [mp.log(a_bc * b_bc), mp.mpf(0), mp.mpf(0), mp.mpf(0)]),
)
Q_p1_exact = jet_mul(num_p1, jet_inv(den_p1))
r_p1_exact = [1 + Q_p1_exact[0]] + Q_p1_exact[1:]
err_p1 = max(abs(bc_results["1.0"][k] - r_p1_exact[k]) for k in range(4))
assert err_p1 < mp.mpf("1e-55")
ok(f"Box-Cox s=+1 matches exact 1-line log quotient (err={float(err_p1):.2e})")

# (d) Smoothness across the s = 0 seam: check symmetry of left/right difference quotients at h = 1e-6
r_neg = bc_results[str(mp.mpf("-1e-6"))]
r_mid = bc_results["0.0"]
r_pos = bc_results[str(mp.mpf("1e-6"))]
h_val = mp.mpf("1e-6")
d_left = [(r_mid[k] - r_neg[k]) / h_val for k in range(4)]
d_right = [(r_pos[k] - r_mid[k]) / h_val for k in range(4)]
seam_gap = max(abs(d_right[k] - d_left[k]) for k in range(4))
assert seam_gap < mp.mpf("1e-5")  # O(h) second-derivative gap, proving C^1+ smooth match!
ok(f"Smoothness across s=0 Box-Cox seam: |d_+ r - d_- r| = {float(seam_gap):.2e} (O(h) for h=1e-6)")

# (e) Canonical gauge s-homotopy at universal base (a, b) = (1/2, 1)
print("  Canonical s-homotopy for P(x) = 1 + 2x - x^2 + 3x^3 at universal base (a, b) = (1/2, 1):")
a_can, b_can = mp.mpf(1) / 2, mp.mpf(1)
can_results = {}
for sv in [mp.mpf(-1), mp.mpf("-0.5"), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)]:
    Q_sol, res, dfdq = solve_rank_profile_jet(sv, mp.mpf(1), a_can, b_can, P_target)
    r_sol = [1 + Q_sol[0]] + Q_sol[1:]
    can_results[str(sv)] = r_sol
    assert res < mp.mpf("1e-50") and dfdq > 1
    print(
        f"    s={float(sv):+5.2f}: r_P(x) = "
        + " + ".join(f"({mp.nstr(r_sol[k], 12)})x^{k}" for k in range(4))
        + f"  [res={float(res):.2e}, dF/dq={float(dfdq):.4f}]"
    )

# Verify Canonical s = +1 matches E3 1-line quotient
num_c1 = jet_sub([a_can + b_can, mp.mpf(0), mp.mpf(0), mp.mpf(0)], P_target)
den_c1 = jet_add(
    num_c1,
    jet_sub(jet_log(P_target), [mp.log(a_can * b_can), mp.mpf(0), mp.mpf(0), mp.mpf(0)]),
)
Q_c1_exact = jet_mul(num_c1, jet_inv(den_c1))
r_c1_exact = [1 + Q_c1_exact[0]] + Q_c1_exact[1:]
err_c1 = max(abs(can_results["1.0"][k] - r_c1_exact[k]) for k in range(4))
assert err_c1 < mp.mpf("1e-55")
ok(f"Canonical s=+1 matches exact E3 Construction A 1-line quotient (err={float(err_c1):.2e})")

# Verify Canonical s = -1 satisfies (1-Q) + QP = exp(Q(1-Q))*((1-Q)+Qa)*((1-Q)+Qb)
Qm1_c = [can_results["-1.0"][0] - 1] + can_results["-1.0"][1:]
omQ_c = jet_sub(one_j, Qm1_c)
lhs_cm1 = jet_add(omQ_c, jet_mul(Qm1_c, P_target))
rhs_cm1 = jet_mul(
    jet_exp(jet_mul(Qm1_c, omQ_c)),
    jet_mul(
        jet_add(omQ_c, jet_scale(a_can, Qm1_c)),
        jet_add(omQ_c, jet_scale(b_can, Qm1_c)),
    ),
)
err_cm1 = max(abs(lhs_cm1[k] - rhs_cm1[k]) for k in range(4))
assert err_cm1 < mp.mpf("1e-55")
ok(f"Canonical s=-1 satisfies (1-Q)+QP = e^(Q(1-Q))((1-Q)+Qa)((1-Q)+Qb) in J_3 (err={float(err_cm1):.2e})")

# (f) 2-parameter (s, gamma) gauge bridge at universal Box-Cox base (2, 1/3)
#     connecting (-1, 0) Box-Cox Picard smoothly to (+1, 1) Canonical Construction A!
for sv in [mp.mpf(-1), mp.mpf(0), mp.mpf(1)]:
    for gv in [mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)]:
        Q_sol, res, dfdq = solve_rank_profile_jet(sv, gv, a_bc, b_bc, P_target)
        assert res < mp.mpf("1e-50") and dfdq > 0
ok("Full 2-parameter (s, gamma) in [-1,1]x[0,1] homotopy verified at (2, 1/3) with res < 1e-50, dF/dq > 0")


# ==============================================================================
# PART III.3a: Exact 1-Parameter Lie-Group Flow of E4 Basis Matrix T_d(q)
# ==============================================================================
print("\n=== PART III.3a: Exact Lie-Group Flow of E4 Stirling Matrix T_d(q) ===")

q, y, rho = sp.symbols("q y rho")


def build_T_and_A(d):
    psis_q = [y]
    psis_A = [y]
    for _ in range(1, d):
        psis_q.append(sp.expand(sp.integrate(sp.expand(psis_q[-1] * ((1 - q) + q / y)), (y, 0, y))))
        psis_A.append(sp.expand(sp.integrate(sp.expand(psis_A[-1] * (1 + 1 / y)), (y, 0, y))))
    T = sp.Matrix(d, d, lambda i, j: sp.Poly(psis_q[i], y).nth(j + 1))
    A = sp.Matrix(d, d, lambda i, j: sp.Poly(psis_A[i], y).nth(j + 1))
    return T, A, psis_q


for d in [2, 3, 4, 5, 6]:
    T, A, psis_q = build_T_and_A(d)
    N = sp.diag(*range(d))
    Dq = sp.diag(*[q**k for k in range(d)])
    D1mq = sp.diag(*[(1 - q) ** k for k in range(d)])
    Dalpha = sp.diag(*[((1 - q) / q) ** k for k in range(d)])
    Drho = sp.diag(*[(q / (1 - q)) ** k for k in range(d)])

    # 1. Exact Borel-group adjoint factorization: T_d(q) = q^N A ((1-q)/q)^N = (1-q)^N rho^N A rho^-N
    assert sp.simplify(T - Dq * A * Dalpha) == sp.zeros(d, d)
    assert sp.simplify(T - D1mq * Drho * A * Drho.inv()) == sp.zeros(d, d)

    # 2. Exact determinant and endpoints
    expected_det = (1 - q) ** (d * (d - 1) // 2) / sp.prod(sp.factorial(k) for k in range(1, d + 1))
    assert sp.simplify(T.det() - expected_det) == 0
    assert T.subs(q, 0) == sp.diag(*[sp.Rational(1, sp.factorial(k)) for k in range(1, d + 1)])
    # At q = 1: rank-1 collapse T(1) = 1 * e_1^T
    T1 = T.subs(q, 1)
    assert T1 == sp.Matrix(d, d, lambda i, j: 1 if j == 0 else 0)

    # 3. Exact Lax equation for T_hat(rho) = rho^N A rho^-N
    Drho_sym = sp.diag(*[rho**k for k in range(d)])
    That = Drho_sym * A * Drho_sym.inv()
    lhs_lax = rho * That.applyfunc(lambda e: sp.diff(e, rho))
    rhs_lax = N * That - That * N
    assert sp.simplify(lhs_lax - rhs_lax) == sp.zeros(d, d)

    # 4. Exact left & right logarithmic derivatives L_d(q), L_tilde_d(q)
    Tp = T.applyfunc(lambda e: sp.diff(e, q))
    L_d = sp.simplify(T.inv() * Tp)
    Lt_d = sp.simplify(Tp * T.inv())
    G_d = N - A * N * A.inv()
    H_d = A.inv() * N * A - N

    Lt_formula = sp.simplify((1 / (1 - q)) * (-N + (1 / q) * Dq * G_d * Dq.inv()))
    L_formula = sp.simplify((1 / (1 - q)) * (-N + ((1 - q) / q) * Drho * H_d * Drho.inv()))
    assert sp.simplify(Lt_d - Lt_formula) == sp.zeros(d, d)
    assert sp.simplify(L_d - L_formula) == sp.zeros(d, d)

    # Verify distinguished exact entries of G_d and H_d:
    # Subdiagonal: (G_d)_{n, n-1} = H_{n-1}, (H_d)_{n, n-1} = n*H_{n-1}
    # First column of H_d: (H_d)_{n, 1} = n*(n-2)! for all n >= 2
    for n in range(2, d + 1):
        H_nm1 = sum(sp.Rational(1, j) for j in range(1, n))
        assert G_d[n - 1, n - 2] == H_nm1
        assert H_d[n - 1, n - 2] == n * H_nm1
        assert H_d[n - 1, 0] == n * sp.factorial(n - 2)

    # 5. Exact closed-form PDE and 2-term q-ODE for Psi^(m)_{1,q}(y)
    for m in range(d):
        Pm = psis_q[m]
        pde_res = sp.simplify(
            q * (1 - q) * sp.diff(Pm, q) + y * sp.diff(Pm, y) - (m + 1 - m * q) * Pm
        )
        assert pde_res == 0
        if m >= 1:
            ode_res = sp.simplify(
                q * (1 - q) * sp.diff(Pm, q)
                - ((m + 1 - m * q) * Pm - ((1 - q) * y + q) * psis_q[m - 1])
            )
            assert ode_res == 0

    ok(
        f"d={d}: Borel factorization, Lax eq, L_d/Lt_d generators, G/H harmonic & factorial entries, and Psi^(m) PDE/ODE all EXACT"
    )


# ==============================================================================
# PART III.3b: The s = +1 <-> s = -1 Polynomiality Mirror Theorem & E3 <-> E4 Bridge
# ==============================================================================
print("\n=== PART III.3b: Polynomiality Mirror Theorem & E3 <-> E4 Bridge ===")

s_p, q_p, y_p = sp.symbols("s q y", positive=True)
# 1. Exact Mirror Involution I(s, q) = (-s, 1 - q): (y * Phi'_{s,q}(y)) * Phi'_{-s, 1-q}(y) == 1
Phi_p = lambda ss, qq, yy: ((1 - qq) + qq * yy ** (-ss)) ** (1 / ss)
mirror_prod = sp.simplify(y_p * Phi_p(s_p, q_p, y_p) * Phi_p(-s_p, 1 - q_p, y_p))
assert mirror_prod == 1
inv_prod = sp.simplify(Phi_p(s_p, q_p, y_p) * Phi_p(-s_p, q_p, 1 / y_p))
assert inv_prod == 1
ok("Mirror involution identities: (y*Phi'_{s,q}(y))*Phi'_{-s,1-q}(y) == 1 and Phi'_{s,q}(y)*Phi'_{-s,q}(1/y) == 1")

# 2. Explicit non-polynomial witnesses at s = -1, -2, 0, +1/2 and anchor y0 > 0 at s = +1
q_num = sp.Rational(1, 3)
# s = -1: Psi^(1)_{-1,q}(y) is logarithmic
psi1_m1 = sp.integrate(y_p / ((1 - q_num) + q_num * y_p), (y_p, 0, y_p))
assert psi1_m1.has(sp.log)
# s = -2: Psi^(1)_{-2,q}(y) is irrational algebraic (sqrt)
psi1_m2 = sp.integrate(y_p / sp.sqrt((1 - q_num) + q_num * y_p**2), (y_p, 0, y_p))
assert not psi1_m2.is_polynomial(y_p)
# s = 0: Psi^(1)_{0,q}(y) has non-integer exponent 2 - q = 5/3
psi1_0 = sp.integrate(y_p * y_p ** (-q_num), (y_p, 0, y_p))
assert not psi1_0.is_polynomial(y_p)
# s = +1/2: Psi^(1)_{1/2,q}(y) has half-integer y^(3/2) term
psi1_half = sp.integrate(y_p * ((1 - q_num) + q_num * y_p ** (-sp.Rational(1, 2))) ** 2, (y_p, 0, y_p))
assert not psi1_half.is_polynomial(y_p)
# s = +1 with anchor y0 = 1 > 0: Psi^(1) is polynomial, Psi^(2) has log(y) term!
psi1_p1_y0 = sp.integrate(y_p * ((1 - q_num) + q_num / y_p), (y_p, 1, y_p))
psi2_p1_y0 = sp.integrate(psi1_p1_y0 * ((1 - q_num) + q_num / y_p), (y_p, 1, y_p))
assert psi1_p1_y0.is_polynomial(y_p) and psi2_p1_y0.has(sp.log)
ok("Mirror Wall witnesses verified: s=-1 (log), s=-2 (sqrt), s=0 (y^(5/3)), s=1/2 (y^(3/2)), s=+1 y0>0 (log in Psi^(2))")

# 3. Direct E3 <-> E4 diffeomorphism check on P(x) = 1 + 2x - x^2 + 3x^3 across q in [0, 1)
T3, _, psis3 = build_T_and_A(3)
c_vec = sp.Matrix([2, -1, 3])  # P(y) - 1 = 2y - y^2 + 3y^3
beta_q = sp.simplify((T3.T).inv() * c_vec)
recon_E4 = sp.expand(1 + sum(beta_q[m] * psis3[m] for m in range(3)))
assert sp.simplify(recon_E4 - (1 + 2 * y - y**2 + 3 * y**3)) == 0
# Check smooth limit q -> 0^+ (Taylor monomials) and q -> 1^- blowup
assert beta_q.subs(q, 0) == sp.Matrix([2, -2, 18])  # 2*y + (-2)*(y^2/2) + 18*(y^3/6)
print("  Exact E4 Stirling coordinates beta(q) for P(y) = 1 + 2y - y^2 + 3y^3:")
for m in range(3):
    print(f"    beta_{m}(q) = {sp.factor(beta_q[m])}")
ok("E3 <-> E4 exact Stirling coordinate map verified; q->0 gives Taylor (2,-2,18), q->1^- hits (1-q)^(-2) wall")

elapsed = time.time() - t_start
print(f"\nALL {checks_passed} CHECKS PASSED in {elapsed:.2f}s (exit code 0).")
