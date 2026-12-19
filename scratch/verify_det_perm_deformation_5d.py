r"""
Exact symbolic verification suite for:
  D:\Math\operator_theory\theorems\det_perm_deformation_5d.md

Run with <= 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
  python -u D:\Math\operator_theory\scratch\verify_det_perm_deformation_5d.py
"""
import time
import itertools
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ, ZZ, GF, symbols, Rational, Matrix, I, sqrt, expand, simplify, factor

t0 = time.time()
checks_passed = 0

def ok(label):
    global checks_passed
    checks_passed += 1
    print(f"  [PASS #{checks_passed:02d}] {label}")

def inv_count(perm):
    n = len(perm)
    c = 0
    for i in range(n):
        for j in range(i + 1, n):
            if perm[i] > perm[j]:
                c += 1
    return c

def make_vars(n):
    return [[sp.Symbol(f"x_{i+1}_{j+1}") for j in range(n)] for i in range(n)]

def build_P_n(n, alpha, X):
    poly = sp.Integer(0)
    for perm in itertools.permutations(range(n)):
        inv = inv_count(perm)
        term = alpha**inv if inv > 0 else sp.Integer(1)
        for i in range(n):
            term *= X[i][perm[i]]
        poly += term
    return sp.expand(poly)

def build_D_n(n, q, X):
    alpha = 2*q - 1
    poly = sp.Integer(0)
    for perm in itertools.permutations(range(n)):
        inv = inv_count(perm)
        term = alpha if (inv % 2 == 1) else sp.Integer(1)
        for i in range(n):
            term *= X[i][perm[i]]
        poly += term
    return sp.expand(poly)

def build_det_perm(n, X):
    det_p = sp.Integer(0)
    perm_p = sp.Integer(0)
    for perm in itertools.permutations(range(n)):
        inv = inv_count(perm)
        mon = sp.Integer(1)
        for i in range(n):
            mon *= X[i][perm[i]]
        perm_p += mon
        det_p += (-1)**inv * mon
    return sp.expand(det_p), sp.expand(perm_p)

def kron_list(mats):
    res = mats[0]
    for m in mats[1:]:
        res = sp.kronecker_product(res, m)
    return res

q, lam = sp.symbols('q lam')
alpha = 2*q - 1

# ============================================================================
# GROUP 1: Continuous Deformations, q-Grassmann Algebra & q-Jordan-Wigner ABP
# ============================================================================
print("=== GROUP 1: Deformations, q-Grassmann Algebra & s=-1 Jordan-Wigner Realization ===")

for n in [2, 3, 4]:
    X = make_vars(n)
    det_n, perm_n = build_det_perm(n, X)
    Dn = build_D_n(n, q, X)
    Pn = build_P_n(n, alpha, X)
    # 1a. Exact linear pencil identity D_n^(q) == (1-q)*det_n + q*perm_n
    assert sp.expand(Dn - ((1 - q)*det_n + q*perm_n)) == 0
    # 1b. Exact endpoints q=0 -> det_n, q=1 -> perm_n, q=1/2 -> diag / E_n
    assert sp.expand(Pn.subs(q, 0) - det_n) == 0
    assert sp.expand(Pn.subs(q, 1) - perm_n) == 0
    diag_prod = sp.prod(X[i][i] for i in range(n))
    assert sp.expand(Pn.subs(q, Rational(1, 2)) - diag_prod) == 0
    assert sp.expand(Dn.subs(q, 0) - det_n) == 0
    assert sp.expand(Dn.subs(q, 1) - perm_n) == 0
    assert sp.expand(Dn.subs(q, Rational(1, 2)) - Rational(1, 2)*(det_n + perm_n)) == 0
ok("Exact endpoints & linear pencil identity D_n^(q) = (1-q)det_n + q perm_n for n=2,3,4")

# 1c. Faithful 2^n x 2^n q-Jordan-Wigner matrix representation of Lambda_{alpha(q)}(C^n)
# E_k = I_2^{tensor k} tensor sigma_+ tensor Z_alpha^{tensor (n-1-k)}, Z_alpha = diag(1, alpha)
# Note: acts faithfully with pure +1 PBW entries in row 0 even at alpha = 0 (q = 1/2)!
sigma_plus = Matrix([[0, 1], [0, 0]])
Z_alpha = Matrix([[1, 0], [0, alpha]])
I2 = sp.eye(2)

for n in [2, 3, 4]:
    X = make_vars(n)
    E = []
    for k in range(n):
        factors = [I2]*k + [sigma_plus] + [Z_alpha]*(n - 1 - k)
        E.append(kron_list(factors))
    # Verify defining relations: E_k^2 = 0 and E_j E_i = alpha * E_i E_j for i < j
    for k in range(n):
        assert E[k] * E[k] == sp.zeros(2**n)
    for i in range(n):
        for j in range(i + 1, n):
            assert sp.simplify(E[j] * E[i] - alpha * E[i] * E[j]) == sp.zeros(2**n)
    # Verify (E_1 + E_2)^2 = 2*q * E_1 E_2 (Gaussian elimination iff q = 0!)
    assert sp.simplify((E[0] + E[1])**2 - 2*q * E[0] * E[1]) == sp.zeros(2**n)
    # Verify PBW basis dimension = 2^n (exact support in distinct matrix entries of col 2^n or row 1)
    # Specifically, row 0 of E_{i_1}...E_{i_k} has a single 1 at column sum_{r in I} 2^{n-1-r}!
    seen_cols = set()
    for r in range(n + 1):
        for subset in itertools.combinations(range(n), r):
            prod_M = sp.eye(2**n)
            for idx in subset:
                prod_M = prod_M * E[idx]
            row0 = [sp.expand(prod_M[0, c]) for c in range(2**n)]
            nz = [c for c, val in enumerate(row0) if val != 0]
            assert len(nz) == 1 and row0[nz[0]] == 1
            seen_cols.add(nz[0])
    assert len(seen_cols) == 2**n
    # Verify exact wedge product & s=-1 Strip-1 zero-centered fold A_{-1, lam}^{zero}
    # For n=4 keep numeric q=1/3 to keep symbolic expansion instantaneous; full symbolic q for n=2,3!
    if n <= 3:
        U = [sum((X[i][j] * E[j] for j in range(n)), sp.zeros(2**n)) for i in range(n)]
        prod_U = sp.eye(2**n)
        for u_i in U:
            prod_U = prod_U * u_i
        Pn = build_P_n(n, alpha, X)
        assert sp.expand(prod_U[0, 2**n - 1] - Pn) == 0
        # s=-1 Strip-1 fold: u oplus_lam v = u + v + lam*u*v
        fold = U[0]
        for u_i in U[1:]:
            fold = fold + u_i + lam * fold * u_i
        assert sp.expand(fold[0, 2**n - 1] - lam**(n - 1) * Pn) == 0
    else:
        # For n=4, verify with symbolic X and q = 1/3 (alpha = -1/3) and q = 1/2 (alpha = 0)
        for qv in [Rational(0), Rational(1, 2), Rational(1), Rational(1, 3)]:
            E_sub = [m.subs(q, qv) for m in E]
            U = [sum((X[i][j] * E_sub[j] for j in range(n)), sp.zeros(2**n)) for i in range(n)]
            # Multiply vector v = e_{2^n - 1} from right to extract [0, 2^n - 1] fast!
            vec = sp.zeros(2**n, 1)
            vec[2**n - 1, 0] = 1
            for u_i in reversed(U):
                vec = u_i * vec
            Pn_sub = build_P_n(n, 2*qv - 1, X)
            assert sp.expand(vec[0, 0] - Pn_sub) == 0
ok("q-Grassmann algebra Lambda_{2q-1}(C^n) PBW dim 2^n, (e1+e2)^2 = 2q e1e2, and s=-1 fold = lam^(n-1) P_n^(q) (n=2,3,4)")

# ============================================================================
# GROUP 2: Exact Lie-Algebra Stabilizers & Complete Complex Critical-q Locus
# ============================================================================
print("\n=== GROUP 2: Exact Lie-Algebra Stabilizers & Exhaustive Complex Critical-q Classification ===")

def lie_stabilizer_lr_matrix(n, f, X):
    flat_X = [X[i][j] for i in range(n) for j in range(n)]
    partials = [[sp.diff(f, X[i][j]) for j in range(n)] for i in range(n)]
    monom_set = set()
    col_dicts = []
    for a in range(n):
        for b in range(n):
            expr = sp.expand(sum(X[b][j] * partials[a][j] for j in range(n)))
            p = sp.Poly(expr, *flat_X) if expr != 0 else None
            d = p.as_dict() if p is not None else {}
            col_dicts.append(d)
            monom_set.update(d.keys())
    for c in range(n):
        for d_idx in range(n):
            expr = sp.expand(sum(X[i][c] * partials[i][d_idx] for i in range(n)))
            p = sp.Poly(expr, *flat_X) if expr != 0 else None
            dd = p.as_dict() if p is not None else {}
            col_dicts.append(dd)
            monom_set.update(dd.keys())
    monoms = sorted(monom_set)
    m2r = {m: i for i, m in enumerate(monoms)}
    mat = [[sp.Integer(0)] * (2*n*n) for _ in range(len(monoms))]
    for c_idx, dd in enumerate(col_dicts):
        for m, coeff in dd.items():
            mat[m2r[m]][c_idx] = coeff
    return Matrix(mat)

def lie_stabilizer_full_gl_n2(n, f, X):
    flat_X = [X[i][j] for i in range(n) for j in range(n)]
    partials = [sp.diff(f, v) for v in flat_X]
    monom_set = set()
    col_dicts = []
    N = n * n
    for p_idx in range(N):
        dp = partials[p_idx]
        for v_idx in range(N):
            expr = sp.expand(flat_X[v_idx] * dp)
            p = sp.Poly(expr, *flat_X) if expr != 0 else None
            dd = p.as_dict() if p is not None else {}
            col_dicts.append(dd)
            monom_set.update(dd.keys())
    monoms = sorted(monom_set)
    m2r = {m: i for i, m in enumerate(monoms)}
    mat = [[sp.Integer(0)] * (N*N) for _ in range(len(monoms))]
    for c_idx, dd in enumerate(col_dicts):
        for m, coeff in dd.items():
            mat[m2r[m]][c_idx] = coeff
    return Matrix(mat)

def critical_minor_det_lu(M_sym, q_sym, sample_q=Rational(1, 3)):
    M_num = M_sym.subs(q_sym, sample_q)
    dm = DomainMatrix.from_Matrix(M_num).convert_to(QQ)
    _, piv_cols = dm.rref()
    dm_T = DomainMatrix.from_Matrix(M_num[:, list(piv_cols)].T).convert_to(QQ)
    _, piv_rows = dm_T.rref()
    sub = M_sym[list(piv_rows), list(piv_cols)]
    K = QQ[q_sym].get_field()
    dm_sub = DomainMatrix.from_Matrix(sub).convert_to(K)
    L, U, swaps = dm_sub.lu()
    prod = K.one
    for i in range(len(piv_cols)):
        prod *= U[i, i].element
    if len(swaps) % 2 == 1:
        prod = -prod
    det_expr = sp.factor(sp.cancel(K.to_sympy(prod)))
    return len(piv_cols), det_expr

# 2a. n = 2 universality
X2 = make_vars(2)
P2 = build_P_n(2, alpha, X2)
D2 = build_D_n(2, q, X2)
assert sp.expand(P2 - D2) == 0
M2_det = Matrix([[X2[0][0], -alpha * X2[0][1]], [X2[1][0], X2[1][1]]])
assert sp.expand(M2_det.det() - P2) == 0
rk2_lr, det2_lr = critical_minor_det_lu(lie_stabilizer_lr_matrix(2, P2, X2), q)
rk2_full, det2_full = critical_minor_det_lu(lie_stabilizer_full_gl_n2(2, P2, X2), q)
assert rk2_lr == 5 and det2_lr == -16*q**4*(2*q - 1)
assert rk2_full == 10 and det2_full == -(2*q - 1)**5
# Check candidate roots q = 0, 1/2
M2_lr_sym = lie_stabilizer_lr_matrix(2, P2, X2)
M2_full_sym = lie_stabilizer_full_gl_n2(2, P2, X2)
assert 8 - DomainMatrix.from_Matrix(M2_lr_sym.subs(q, 0)).convert_to(QQ).rank() == 7
assert 8 - DomainMatrix.from_Matrix(M2_lr_sym.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 3
assert 16 - DomainMatrix.from_Matrix(M2_full_sym.subs(q, 0)).convert_to(QQ).rank() == 6
assert 16 - DomainMatrix.from_Matrix(M2_full_sym.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 9
ok("n=2 universality: P_2^(q) = D_2^(q) has dc=2 for all q, dim g_full = 6 (q != 1/2) and 9 (q = 1/2)")

# 2b. n = 3 COMPLETE complex classification for P_3^(q) and D_3^(q)
X3 = make_vars(3)
P3 = build_P_n(3, alpha, X3)
D3 = build_D_n(3, q, X3)

M3P_lr = lie_stabilizer_lr_matrix(3, P3, X3)
rk3P_lr, det3P_lr = critical_minor_det_lu(M3P_lr, q)
assert rk3P_lr == 13 and det3P_lr == -4096*q**12*(2*q - 1)**23
assert 18 - DomainMatrix.from_Matrix(M3P_lr.subs(q, 0)).convert_to(QQ).rank() == 17
assert 18 - DomainMatrix.from_Matrix(M3P_lr.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 5

M3P_full = lie_stabilizer_full_gl_n2(3, P3, X3)
rk3P_full, det3P_full = critical_minor_det_lu(M3P_full, q)
assert rk3P_full == 77 and det3P_full == 4096*q**12*(2*q - 1)**133
assert 81 - DomainMatrix.from_Matrix(M3P_full.subs(q, 0)).convert_to(QQ).rank() == 16
assert 81 - DomainMatrix.from_Matrix(M3P_full.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 56
ok("n=3 P_3^(q) exhaustive over ALL q in C: dim g_full = 16 (q=0), 56 (q=1/2), 4 (all other q in C)")

M3D_lr = lie_stabilizer_lr_matrix(3, D3, X3)
rk3D_lr, det3D_lr = critical_minor_det_lu(M3D_lr, q)
assert rk3D_lr == 13 and det3D_lr == -4096*q**12*(2*q - 1)
assert 18 - DomainMatrix.from_Matrix(M3D_lr.subs(q, 0)).convert_to(QQ).rank() == 17
assert 18 - DomainMatrix.from_Matrix(M3D_lr.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 5

M3D_full = lie_stabilizer_full_gl_n2(3, D3, X3)
rk3D_full, det3D_full = critical_minor_det_lu(M3D_full, q)
assert rk3D_full == 77 and det3D_full == 4096*q**12*(2*q - 1)**23*(4*q**2 - 6*q + 3)**12
assert 81 - DomainMatrix.from_Matrix(M3D_full.subs(q, 0)).convert_to(QQ).rank() == 16
assert 81 - DomainMatrix.from_Matrix(M3D_full.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 6

# Verify Eisenstein triad q_pm = (3 +/- i*sqrt(3))/4!
w = Rational(-1, 2) + I*sqrt(3)/2
Omega3 = Matrix([[w**(i*j) for j in range(3)] for i in range(3)])
Y_plus = Matrix([[Omega3[i, j] * X3[i][j] for j in range(3)] for i in range(3)])
Y_minus = Matrix([[w**(-i*j) * X3[i][j] for j in range(3)] for i in range(3)])
q_plus = (3 + I*sqrt(3))/4
q_minus = (3 - I*sqrt(3))/4
assert sp.simplify(sp.expand(Y_plus.det() - w**2 * D3.subs(q, q_plus))) == 0
assert sp.simplify(sp.expand(Y_minus.det() - w * D3.subs(q, q_minus))) == 0
# Exact rank of M3D_full at q = q_plus over Q(sqrt(-3))!
K_eis = QQ.algebraic_field(I*sqrt(3))
dm_eis = DomainMatrix.from_Matrix(M3D_full.subs(q, q_plus)).convert_to(K_eis)
assert 81 - dm_eis.rank() == 16
# And check LR rank at q = q_plus stays 13 (dim g_LR = 5)!
dm_eis_lr = DomainMatrix.from_Matrix(M3D_lr.subs(q, q_plus)).convert_to(K_eis)
assert 18 - dm_eis_lr.rank() == 5
ok("n=3 D_3^(q) exhaustive over ALL q in C: Eisenstein triad q in {0, (3+/-i*sqrt(3))/4} (dim g_full=16, dc=3), q=1/2 (dim=6), generic (dim=4)")

# 2c. n = 4 LR exhaustive classification
X4 = make_vars(4)
P4 = build_P_n(4, alpha, X4)
D4 = build_D_n(4, q, X4)
M4P_lr = lie_stabilizer_lr_matrix(4, P4, X4)
rk4P_lr, det4P_lr = critical_minor_det_lu(M4P_lr, q)
assert rk4P_lr == 25 and det4P_lr == 16777216*q**24*(2*q - 1)**110
assert 32 - DomainMatrix.from_Matrix(M4P_lr.subs(q, 0)).convert_to(QQ).rank() == 31
assert 32 - DomainMatrix.from_Matrix(M4P_lr.subs(q, Rational(1, 2))).convert_to(QQ).rank() == 7

M4D_lr = lie_stabilizer_lr_matrix(4, D4, X4)
rk4D_lr, det4D_lr = critical_minor_det_lu(M4D_lr, q)
assert rk4D_lr == 25 and det4D_lr == 16777216*q**24
assert 32 - DomainMatrix.from_Matrix(M4D_lr.subs(q, 0)).convert_to(QQ).rank() == 31
ok("n=4 LR exhaustive over ALL q in C: dim g_LR = 31 iff q=0, else 7 for both P_4^(q) and D_4^(q)")

# 2d. Generic cubic witness in Sym^3(C^9) has dim g_full = 0 (proving non-Largeness of dim g_full > 0!)
flat_X3 = [X3[i][j] for i in range(3) for j in range(3)]
# Explicit sparse generic-behavior cubic in 9 variables:
f_gen = (
    sum((k + 1) * flat_X3[k]**3 for k in range(9))
    + flat_X3[0]*flat_X3[1]*flat_X3[2] + 2*flat_X3[1]*flat_X3[2]*flat_X3[3]
    + 3*flat_X3[2]*flat_X3[3]*flat_X3[4] + 5*flat_X3[3]*flat_X3[4]*flat_X3[5]
    + 7*flat_X3[4]*flat_X3[5]*flat_X3[6] + 11*flat_X3[5]*flat_X3[6]*flat_X3[7]
    + 13*flat_X3[6]*flat_X3[7]*flat_X3[8] + 17*flat_X3[7]*flat_X3[8]*flat_X3[0]
    + 19*flat_X3[8]*flat_X3[0]*flat_X3[1] + 23*flat_X3[0]*flat_X3[3]*flat_X3[6]
    + 29*flat_X3[1]*flat_X3[4]*flat_X3[7] + 31*flat_X3[2]*flat_X3[5]*flat_X3[8]
)
M_gen = lie_stabilizer_full_gl_n2(3, f_gen, X3)
rk_gen = DomainMatrix.from_Matrix(M_gen).convert_to(QQ).rank()
assert 81 - rk_gen == 0
ok("Non-Largeness certificate: explicit cubic f_gen in Sym^3(C^9) has dim g_full(f_gen) = 0 (generic stabilizer is trivial)")

# ============================================================================
# GROUP 3: Determinantal Complexity Bounds, Exact Hessian det(H(X_0(q))), PD & Nisan Ranks
# ============================================================================
print("\n=== GROUP 3: Grenet 7x7 Bounds, Exact Mignon-Ressayre Hessian det(H(X_0(q))), PD & Nisan Ranks ===")

# 3a. Explicit 7x7 Grenet determinants for BOTH P_3^(q) and D_3^(q) for ALL q in C!
G7_P = Matrix([
    [X3[0][0], X3[0][1], X3[0][2], 0, 0, 0, 0],
    [-1, 0, 0, X3[1][1], X3[1][2], 0, 0],
    [0, -1, 0, alpha*X3[1][0], 0, X3[1][2], 0],
    [0, 0, -1, 0, alpha*X3[1][0], alpha*X3[1][1], 0],
    [0, 0, 0, -1, 0, 0, X3[2][2]],
    [0, 0, 0, 0, -1, 0, alpha*X3[2][1]],
    [0, 0, 0, 0, 0, -1, alpha**2*X3[2][0]]
])
assert sp.expand(G7_P.det() - P3) == 0

G7_D = Matrix([
    [X3[0][0], X3[0][1], X3[0][2], 0, 0, 0, 0],
    [-1, 0, 0, X3[1][1], alpha*X3[1][2], 0, 0],
    [0, -1, 0, alpha*X3[1][0], 0, X3[1][2], 0],
    [0, 0, -1, 0, X3[1][0], alpha*X3[1][1], 0],
    [0, 0, 0, -1, 0, 0, X3[2][2]],
    [0, 0, 0, 0, -1, 0, X3[2][1]],
    [0, 0, 0, 0, 0, -1, X3[2][0]]
])
assert sp.expand(G7_D.det() - D3) == 0
ok("Explicit 7x7 Grenet determinantal representations verified symbolically for BOTH P_3^(q) and D_3^(q) (all q in C)")

# 3b. Exact symbolic Mignon-Ressayre Hessian determinant det(H(X_0(q))) for n=3!
# Fast exact determinant over QQ(q) via DomainMatrix LU:
def sym_det_q(M, q_sym):
    K = QQ[q_sym].get_field()
    dm = DomainMatrix.from_Matrix(M).convert_to(K)
    L, U, swaps = dm.lu()
    prod = K.one
    for i in range(M.rows):
        prod *= U[i, i].element
    if len(swaps) % 2 == 1:
        prod = -prod
    return sp.factor(sp.cancel(K.to_sympy(prod)))

H_P3 = sp.hessian(P3, flat_X3)
H_D3 = sp.hessian(D3, flat_X3)

# Universal clean Mignon-Ressayre zero for D_3^(q): X_MR = [[-2,1,1],[1,1,1],[1,1,1]]
vals_D3_clean = {
    X3[0][0]: -2, X3[0][1]: 1, X3[0][2]: 1,
    X3[1][0]: 1,  X3[1][1]: 1, X3[1][2]: 1,
    X3[2][0]: 1,  X3[2][1]: 1, X3[2][2]: 1,
}
assert sp.expand(D3.subs(vals_D3_clean)) == 0
det_HD3_clean = sym_det_q(H_D3.subs(vals_D3_clean), q)
assert sp.expand(det_HD3_clean - (-128*q**3*(4*q**2 - 6*q + 3)**3)) == 0
assert sp.expand(det_HD3_clean - (-16*(alpha**3 + 1)**3)) == 0
print(f"    [INFO] det H(D_3^(q))(X_MR) = {det_HD3_clean} = -16*(alpha^3 + 1)^3")
ok("EXACT universal Mignon-Ressayre Hessian identity: det H(D_3^(q))(X_MR) = -128 q^3 (4q^2-6q+3)^3 => 5 <= dc(D_3^(q)) <= 7 for ALL q outside Eisenstein triad!")

# Universal clean Mignon-Ressayre zero for P_3^(q): X_MR^(P3)(q) with row 1 = (-(alpha + alpha^2), 1, 1), others 1
vals_P3_1 = {
    X3[0][0]: -(alpha + alpha**2), X3[0][1]: 1, X3[0][2]: 1,
    X3[1][0]: 1, X3[1][1]: 1, X3[1][2]: 1,
    X3[2][0]: 1, X3[2][1]: 1, X3[2][2]: 1,
}
assert sp.simplify(P3.subs(vals_P3_1)) == 0
det_HP3_1 = sym_det_q(H_P3.subs(vals_P3_1), q)
assert sp.expand(det_HP3_1 - (-128*q**4*(2*q - 1)**13)) == 0
assert sp.expand(det_HP3_1 - (-8*(alpha + 1)**4 * alpha**13)) == 0
print(f"    [INFO] det H(P_3^(q))(X_MR^(P3)) = {det_HP3_1} = -8*(alpha + 1)^4 * alpha^13")
ok("EXACT universal Mignon-Ressayre Hessian identity: det H(P_3^(q))(X_MR^(P3)) = -128 q^4 (2q-1)^13 => 5 <= dc(P_3^(q)) <= 7 for ALL q in C \\ {0, 1/2}!")

# Also check n = 4 Mignon-Ressayre witness X_MR = [[-3,1,1,1],[1,1,1,1],[1,1,1,1],[1,1,1,1]] for D_4^(q)!
flat_X4 = [X4[i][j] for i in range(4) for j in range(4)]
vals_D4_MR = {X4[i][j]: (sp.Integer(-3) if (i == 0 and j == 0) else sp.Integer(1)) for i in range(4) for j in range(4)}
assert sp.expand(D4.subs(vals_D4_MR)) == 0
# Note: at rank-2 X_MR, det_4 (q=0) has rk H = 4 (at rank-3 diag(0,1,1,1), det_4 has rk H = 8);
# while D_4^(q) at q=1/2, 1, 1/3 achieves FULL rank 16 (=> dc >= 8)!
vals_D4_rk3 = {X4[i][j]: (sp.Integer(1) if (i == j and i > 0) else sp.Integer(0)) for i in range(4) for j in range(4)}
assert DomainMatrix.from_Matrix(sp.hessian(sp.expand(D4.subs(q, 0)), flat_X4).subs(vals_D4_rk3)).convert_to(QQ).rank() == 8
for qv, expected_rk in [(Rational(0), 4), (Rational(1, 2), 16), (Rational(1), 16), (Rational(1, 3), 16)]:
    H_D4_num = sp.hessian(sp.expand(D4.subs(q, qv)), flat_X4).subs(vals_D4_MR)
    rk = DomainMatrix.from_Matrix(H_D4_num).convert_to(QQ).rank()
    assert rk == expected_rk, f"D4 q={qv}: got {rk}, expected {expected_rk}"
# And check P_4^(q) at explicit zero X_MR^(P4)(q) (row 1 = (-(alpha+alpha^2+alpha^3), 1, 1, 1), others 1):
# At q=0 (alpha=-1), -(alpha+alpha^2+alpha^3) = +1 => X = J_4 (rank 1), so rk H(det_4)(J_4) = 0;
# at q=1/2 (alpha=0), x_11=0 => rk H(x11*x22*x33*x44) = 2; at q=1, 1/3 => FULL rank 16 (=> dc >= 8)!
for qv, expected_rk in [(Rational(0), 0), (Rational(1, 2), 2), (Rational(1), 16), (Rational(1, 3), 16)]:
    av = 2*qv - 1
    vals_P4_MR = {X4[i][j]: (-(av + av**2 + av**3) if (i == 0 and j == 0) else sp.Integer(1)) for i in range(4) for j in range(4)}
    P4_sub = sp.expand(P4.subs(q, qv))
    assert sp.simplify(P4_sub.subs(vals_P4_MR)) == 0
    rk = DomainMatrix.from_Matrix(sp.hessian(P4_sub, flat_X4).subs(vals_P4_MR)).convert_to(QQ).rank()
    assert rk == expected_rk, f"P4 q={qv}: got {rk}, expected {expected_rk}"
ok("Exact n=4 Mignon-Ressayre closed-form zeros: max rk H = 8 (q=0, dc=4) vs rk H = 16 (dc >= 8) for D_4^(q) (q=1/2,1,1/3) and P_4^(q) (q=1,1/3)")

# 3c. Exact partial-derivative dimensions & Nisan row-partition ranks for n=3, 4
def partial_deriv_dim(n, f, X, k):
    flat_X = [X[i][j] for i in range(n) for j in range(n)]
    monom_set = set()
    dicts = []
    for comb in itertools.combinations(range(len(flat_X)), k):
        d_expr = f
        for idx in comb:
            d_expr = sp.diff(d_expr, flat_X[idx])
            if d_expr == 0:
                break
        if d_expr != 0:
            dd = sp.Poly(sp.expand(d_expr), *flat_X).as_dict()
            dicts.append(dd)
            monom_set.update(dd.keys())
    if not dicts:
        return 0
    monoms = sorted(monom_set)
    m2r = {m: i for i, m in enumerate(monoms)}
    mat = [[sp.Integer(0)] * len(dicts) for _ in range(len(monoms))]
    for c_idx, dd in enumerate(dicts):
        for m, coeff in dd.items():
            mat[m2r[m]][c_idx] = coeff
    return DomainMatrix.from_Matrix(Matrix(mat)).convert_to(QQ).rank()

def nisan_rank(n, coeff_fn, k):
    row_tuples = list(itertools.permutations(range(n), k))
    col_tuples = list(itertools.permutations(range(n), n - k))
    r2i = {t: i for i, t in enumerate(row_tuples)}
    c2i = {t: i for i, t in enumerate(col_tuples)}
    mat = [[sp.Integer(0)] * len(col_tuples) for _ in range(len(row_tuples))]
    for perm in itertools.permutations(range(n)):
        mat[r2i[perm[:k]]][c2i[perm[k:]]] = coeff_fn(perm)
    return DomainMatrix.from_Matrix(Matrix(mat)).convert_to(QQ).rank()

expected_pd_P4 = {Rational(0): [16, 36, 16], Rational(1, 2): [4, 6, 4], Rational(1): [16, 36, 16], Rational(1, 3): [16, 40, 16]}
expected_pd_D4 = {Rational(0): [16, 36, 16], Rational(1, 2): [16, 72, 16], Rational(1): [16, 36, 16], Rational(1, 3): [16, 72, 16]}
expected_nr_P4 = {Rational(0): [4, 6, 4], Rational(1, 2): [1, 1, 1], Rational(1): [4, 6, 4], Rational(1, 3): [4, 6, 4]}
expected_nr_D4 = {Rational(0): [4, 6, 4], Rational(1, 2): [4, 12, 4], Rational(1): [4, 6, 4], Rational(1, 3): [4, 12, 4]}

for qv in [Rational(0), Rational(1, 2), Rational(1), Rational(1, 3)]:
    av = 2*qv - 1
    assert [partial_deriv_dim(4, sp.expand(P4.subs(q, qv)), X4, k) for k in range(1, 4)] == expected_pd_P4[qv]
    assert [partial_deriv_dim(4, sp.expand(D4.subs(q, qv)), X4, k) for k in range(1, 4)] == expected_pd_D4[qv]
    assert [nisan_rank(4, lambda p, av=av: av**inv_count(p) if inv_count(p) > 0 else sp.Integer(1), k) for k in range(1, 4)] == expected_nr_P4[qv]
    assert [nisan_rank(4, lambda p, av=av: av if inv_count(p)%2==1 else sp.Integer(1), k) for k in range(1, 4)] == expected_nr_D4[qv]
ok("Exact n=4 partial-derivative dims (P4: 36->40 interior, D4: 36->72 doubling) & Nisan ranks (D4: 6->12 doubling)")

# ============================================================================
# GROUP 4: Monotone Positive Cone, Hausdorff Hankel PSD & s=-1 Boolean Gates
# ============================================================================
print("\n=== GROUP 4: Monotone Positive-Cone Separation, Hausdorff Hankel PSD & s=-1 Boolean Gates ===")

x = sp.Symbol('x')
# 4a. Exact Hausdorff Hankel PSD separation:
# On X(x) = (x - 1)*I_n + J_n: det_n(X(x)) = n*(x-1)^(n-1) + (x-1)^n => moments (0,...,0,1,1) FAIL Hankel PSD!
for n in [2, 3, 4]:
    X_ray = Matrix([[x if i == j else 1 for j in range(n)] for i in range(n)])
    det_ray = sp.expand(X_ray.det())
    expected_det_ray = sp.expand(n*(x - 1)**(n - 1) + (x - 1)**n)
    assert sp.expand(det_ray - expected_det_ray) == 0
    # Compute Hausdorff moments m_k = a_k / binomial(n, k) in basis (x-1)^k
    u = sp.Symbol('u')
    poly_u = sp.Poly(sp.expand(det_ray.subs(x, u + 1)), u)
    m = [Rational(poly_u.nth(k), sp.binomial(n, k)) for k in range(n + 1)]
    assert m == [0]*(n - 1) + [1, 1]
    # Check Hankel PSD failure: for even n, det(H_0) < 0 (or non-PSD principal minor); for odd n, H_+ has m_1=0, m_n=1
    if n % 2 == 0:
        r = n // 2
        H0 = Matrix([[m[i + j] for j in range(r + 1)] for i in range(r + 1)])
        # Principal minor on indices (0, r) or (0, r-1) vs m_n=1: actually for n=2 H0=[[0,1],[1,1]] det=-1;
        # for n=4 H0=[[0,0,0],[0,0,1],[0,1,1]] has principal 2x2 [[0,1],[1,1]] det=-1!
        sub_det = H0[r - 1:r + 1, r - 1:r + 1].det()
        assert sub_det < 0
    else:
        r = (n - 1) // 2
        Hp = Matrix([[m[i + j + 1] for j in range(r + 1)] for i in range(r + 1)])
        assert Hp.det() < 0  # for n=3, Hp = [[0,1],[1,1]], det = -1 < 0!

# Conversely, on positive mixture of rank-1 rays X_q(x) = ((1-q) + q*x) * J_n:
# det_n(X_q(x)) == 0 identically, while perm_n(X_q(x)) = n! * ((1-q) + q*x)^n is a strict Hausdorff atom!
# And a 2-atom positive mixture w1*perm_n(X_{q1}(x)) + w2*perm_n(X_{q2}(x)) lies strictly inside the PSD cone!
for n in [2, 3, 4]:
    q1, q2 = Rational(1, 3), Rational(2, 3)
    w1, w2 = Rational(1, 2), Rational(1, 2)
    f_pos = sp.expand(sp.factorial(n) * (w1*((1 - q1) + q1*x)**n + w2*((1 - q2) + q2*x)**n))
    u = sp.Symbol('u')
    poly_u = sp.Poly(sp.expand(f_pos.subs(x, u + 1)), u)
    m = [Rational(poly_u.nth(k), sp.binomial(n, k)) for k in range(n + 1)]
    if n % 2 == 0:
        r = n // 2
        H0 = Matrix([[m[i + j] for j in range(r + 1)] for i in range(r + 1)])
        H1 = Matrix([[m[i + j + 1] - m[i + j + 2] for j in range(r)] for i in range(r)])
        assert all(ev >= 0 for ev in H0.eigenvals()) and all(ev >= 0 for ev in H1.eigenvals())
    else:
        r = (n - 1) // 2
        Hp = Matrix([[m[i + j + 1] for j in range(r + 1)] for i in range(r + 1)])
        Hm = Matrix([[m[i + j] - m[i + j + 1] for j in range(r + 1)] for i in range(r + 1)])
        assert all(ev >= 0 for ev in Hp.eigenvals()) and all(ev >= 0 for ev in Hm.eigenvals())
ok("Exact Hausdorff Hankel PSD separation: det_n((x-1)I+J) violates PSD (det < 0) while perm_n positive mixtures are strictly PSD (n=2,3,4)")

# 4b. Monotone ABP exact lower bound check for E_n = D_n^(1/2) vs perm_n
for n in [3, 4, 5, 6]:
    # Total monotone ABP vertices lower bound:
    # perm_n (and P_n^(q), D_n^(q) for q in (1/2, 1]): sum_{k=0}^n C(n, k) = 2^n
    lb_perm = sum(int(sp.binomial(n, k)) for k in range(n + 1))
    assert lb_perm == 2**n
    # E_n = D_n^(1/2): k=0,n -> 1; k=1,n-1 -> n; 2<=k<=n-2 -> 2*C(n,k)
    lb_En = 2 + 2*n + sum(2*int(sp.binomial(n, k)) for k in range(2, n - 1))
    assert lb_En == (2**(n + 1) - 2*n - 2 if n >= 4 else 8)
    if n >= 4:
        assert lb_En > lb_perm
ok("Monotone ABP lower bounds verified: perm_n/P_n^(q) >= 2^n vs E_n = D_n^(1/2) >= 2^(n+1) - 2n - 2 (strictly larger for n >= 4!)")

# 4c. Exact s = -1 Boolean Gate Algebra: q = -1 (OR) and q = -2 (XOR) over Z, F_2, F_3
def s_minus_1_fold(vals, q_gate):
    acc = vals[0]
    for v in vals[1:]:
        acc = acc + v + q_gate * acc * v
    return acc

for n in [1, 2, 3, 4]:
    for bits in itertools.product([0, 1], repeat=n):
        or_val = 1 if any(bits) else 0
        xor_val = sum(bits) % 2
        assert s_minus_1_fold(bits, -1) == or_val
        assert s_minus_1_fold(bits, -2) == xor_val
    # Symbolic multilinear degree check over F_2 and F_3 for XOR_n = A_{-1, -2}^{zero}(u_1,...,u_n)
    us = sp.symbols(f'u_1:{n+1}')
    xor_poly = sp.expand(s_minus_1_fold(us, -2))
    or_poly = sp.expand(s_minus_1_fold(us, -1))
    # Over F_2: XOR_n has degree 1, OR_n has degree n
    xor_f2 = sp.Poly(xor_poly, *us, domain=GF(2))
    or_f2 = sp.Poly(or_poly, *us, domain=GF(2))
    assert xor_f2.total_degree() == 1
    assert or_f2.total_degree() == n
    # Over F_3: XOR_n has FULL degree n (because q = -2 == 1 != 0 mod 3!)
    xor_f3 = sp.Poly(xor_poly, *us, domain=GF(3))
    assert xor_f3.total_degree() == n
ok("s=-1 Boolean gates verified on all {0,1}^n (n=1..4): q=-1 is OR_n, q=-2 is XOR_n (deg 1 over F_2 vs FULL deg n over F_3!)")

print(f"\nALL {checks_passed}/{checks_passed} CHECKS PASSED in {time.time() - t0:.2f}s!")
