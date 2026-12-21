"""
Verification Suite for:
The 16D Octonionic Hyperbolic Plane OH^2 = F_4^{(-20)} / Spin(9),
the 27D Exceptional Albert Jordan Algebra h_{1,2}(O),
& the Dimensional Ceiling of Curved Division-Algebra Gyro-Arithmetics.

Strict CPU cap: OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
All symbolic proofs use exact SymPy arithmetic; all high-precision certifications
use 135-dps mpmath (>= 120 certified digits).
"""

import time
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 135

# ============================================================================
# 0. EXACT CAYLEY-DICKSON OCTONION ARITHMETIC (Matching Paper 19)
#    O = H + H e4, (a,b)(c,d) = (ac - dbar*b, d*a + b*cbar)
#    Oriented Fano triples: (1,2,3),(1,4,5),(2,4,6),(3,4,7),(6,1,7),(2,5,7),(5,3,6)
# ============================================================================

def _quat_mul_table():
    # (1, i, j, k)
    # 0=1, 1=e1, 2=e2, 3=e3
    t = [[None]*4 for _ in range(4)]
    rules = {
        (0,0):(1,0), (0,1):(1,1), (0,2):(1,2), (0,3):(1,3),
        (1,0):(1,1), (1,1):(-1,0),(1,2):(1,3), (1,3):(-1,2),
        (2,0):(1,2), (2,1):(-1,3),(2,2):(-1,0),(2,3):(1,1),
        (3,0):(1,3), (3,1):(1,2), (3,2):(-1,1),(3,3):(-1,0),
    }
    for (i,j), v in rules.items():
        t[i][j] = v
    return t

def _build_oct_table():
    # Basis e0..e7 where e0..e3 = (q, 0) and e4..e7 = (0, q)
    qt = _quat_mul_table()
    # qbar sign: +1 for 0, -1 for 1,2,3
    qconj = [1, -1, -1, -1]
    table = [[None]*8 for _ in range(8)]
    for i in range(8):
        for j in range(8):
            if i < 4 and j < 4:
                s, k = qt[i][j]
                table[i][j] = (s, k)
            elif i < 4 and j >= 4:
                # (a, 0)(0, d) = (0, d*a)
                s, k = qt[j - 4][i]
                table[i][j] = (s, k + 4)
            elif i >= 4 and j < 4:
                # (0, b)(c, 0) = (0, b*cbar)
                s, k = qt[i - 4][j]
                table[i][j] = (s * qconj[j], k + 4)
            else:
                # (0, b)(0, d) = (-dbar*b, 0)
                s, k = qt[j - 4][i - 4]
                table[i][j] = (-s * qconj[j - 4], k)
    return table

OCT_TABLE = _build_oct_table()

# Precompute sparse list of (i, j, sign) for each output component k
OCT_BY_OUT = [[] for _ in range(8)]
for _i in range(8):
    for _j in range(8):
        _s, _k = OCT_TABLE[_i][_j]
        OCT_BY_OUT[_k].append((_i, _j, _s))

def oct_zero(zero=0):
    return [zero]*8

def oct_real(r, zero=0):
    return [r, zero, zero, zero, zero, zero, zero, zero]

def oct_basis(k, one=1, zero=0):
    v = [zero]*8
    v[k] = one
    return v

def oct_add(x, y):
    return [x[i] + y[i] for i in range(8)]

def oct_sub(x, y):
    return [x[i] - y[i] for i in range(8)]

def oct_neg(x):
    return [-x[i] for i in range(8)]

def oct_scale(s, x):
    return [s * x[i] for i in range(8)]

def oct_conj(x):
    return [x[0], -x[1], -x[2], -x[3], -x[4], -x[5], -x[6], -x[7]]

def oct_dot(x, y):
    s = x[0] * y[0]
    for i in range(1, 8):
        s = s + x[i] * y[i]
    return s

def oct_norm2(x):
    return oct_dot(x, x)

def oct_mul(x, y):
    res = []
    for k in range(8):
        pairs = OCT_BY_OUT[k]
        i0, j0, s0 = pairs[0]
        acc = (x[i0] * y[j0]) if s0 == 1 else -(x[i0] * y[j0])
        for i, j, s in pairs[1:]:
            prod = x[i] * y[j]
            acc = (acc + prod) if s == 1 else (acc - prod)
        res.append(acc)
    return res

def oct_inv(x):
    n2 = oct_norm2(x)
    c = oct_conj(x)
    return [ci / n2 for ci in c]

def oct_assoc(x, y, z):
    return oct_sub(oct_mul(oct_mul(x, y), z), oct_mul(x, oct_mul(y, z)))

def oct_to_mp(x):
    return [mp.mpf(v) for v in x]

def oct_to_sp(x):
    return [sp.Rational(v) if isinstance(v, (int, sp.Rational)) else sp.nsimplify(v) for v in x]

def oct_max_abs(x):
    return max(abs(v) for v in x)


# ============================================================================
# 1. 27D LORENTZIAN ALBERT JORDAN ALGEBRA h_{1,2}(O)
#    J = diag(1, -1, -1), X^{*_J} = J X^dagger J = X
#    X = [[ r1,   u,  v ],
#         [-ubar, r2, w ],
#         [-vbar, wbar, r3]]
#    27-vector packing: [r1, r2, r3, u(0..7), v(0..7), w(0..7)]
# ============================================================================

def alb_pack(r1, r2, r3, u, v, w):
    return [r1, r2, r3] + list(u) + list(v) + list(w)

def alb_unpack(X):
    return X[0], X[1], X[2], X[3:11], X[11:19], X[19:27]

def alb_add(X, Y):
    return [X[i] + Y[i] for i in range(27)]

def alb_sub(X, Y):
    return [X[i] - Y[i] for i in range(27)]

def alb_scale(s, X):
    return [s * X[i] for i in range(27)]

def alb_to_mat(X):
    r1, r2, r3, u, v, w = alb_unpack(X)
    z = r1 - r1
    return [
        [oct_real(r1, z), u, v],
        [oct_neg(oct_conj(u)), oct_real(r2, z), w],
        [oct_neg(oct_conj(v)), oct_conj(w), oct_real(r3, z)],
    ]

def mat_mul_3x3_oct(A, B):
    C = [[None]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = oct_mul(A[i][0], B[0][j])
            acc = oct_add(acc, oct_mul(A[i][1], B[1][j]))
            acc = oct_add(acc, oct_mul(A[i][2], B[2][j]))
            C[i][j] = acc
    return C

def alb_jordan(X, Y):
    """Exact Jordan product X o Y = 1/2 (XY + YX) in h_{1,2}(O)."""
    r1, r2, r3, u1, v1, w1 = alb_unpack(X)
    s1, s2, s3, u2, v2, w2 = alb_unpack(Y)
    # Direct formula verified against 3x3 octonionic matrix multiplication!
    # Diagonal entries:
    d1 = r1*s1 - oct_dot(u1, u2) - oct_dot(v1, v2)
    d2 = r2*s2 - oct_dot(u1, u2) + oct_dot(w1, w2)
    d3 = r3*s3 - oct_dot(v1, v2) + oct_dot(w1, w2)
    half = sp.Rational(1, 2) if isinstance(r1, (sp.Expr, int)) else mp.mpf('0.5')
    # u_new = 1/2[(r1+r2)u2 + (s1+s2)u1 + v1*w2bar + v2*w1bar]
    u_new = oct_scale(
        half,
        oct_add(
            oct_add(oct_scale(r1 + r2, u2), oct_scale(s1 + s2, u1)),
            oct_add(oct_mul(v1, oct_conj(w2)), oct_mul(v2, oct_conj(w1)))
        )
    )
    # v_new = 1/2[(r1+r3)v2 + (s1+s3)v1 + u1*w2 + u2*w1]
    v_new = oct_scale(
        half,
        oct_add(
            oct_add(oct_scale(r1 + r3, v2), oct_scale(s1 + s3, v1)),
            oct_add(oct_mul(u1, w2), oct_mul(u2, w1))
        )
    )
    # w_new = 1/2[(r2+r3)w2 + (s2+s3)w1 - u1bar*v2 - u2bar*v1]
    w_new = oct_scale(
        half,
        oct_sub(
            oct_add(oct_scale(r2 + r3, w2), oct_scale(s2 + s3, w1)),
            oct_add(oct_mul(oct_conj(u1), v2), oct_mul(oct_conj(u2), v1))
        )
    )
    return alb_pack(d1, d2, d3, u_new, v_new, w_new)

def alb_tr(X):
    return X[0] + X[1] + X[2]

def alb_S(X):
    r1, r2, r3, u, v, w = alb_unpack(X)
    return r1*r2 + r2*r3 + r3*r1 + oct_norm2(u) + oct_norm2(v) - oct_norm2(w)

def alb_det(X):
    """Exact Freudenthal cubic determinant det_Fr(X) in h_{1,2}(O)."""
    r1, r2, r3, u, v, w = alb_unpack(X)
    uw_vbar = oct_mul(oct_mul(u, w), oct_conj(v))
    return (
        r1*r2*r3
        - r1*oct_norm2(w)
        + r2*oct_norm2(v)
        + r3*oct_norm2(u)
        - 2*uw_vbar[0]
    )

def alb_id(one=1, zero=0):
    return alb_pack(one, one, one, oct_zero(zero), oct_zero(zero), oct_zero(zero))

def alb_E1(one=1, zero=0):
    return alb_pack(one, zero, zero, oct_zero(zero), oct_zero(zero), oct_zero(zero))

def alb_sharp(X):
    """Freudenthal adjoint X^# = X^2 - tr(X) X + S(X) I_3."""
    one = X[0] * 0 + 1
    zero = X[0] * 0
    X2 = alb_jordan(X, X)
    t = alb_tr(X)
    s = alb_S(X)
    I3 = alb_id(one, zero)
    return alb_add(alb_sub(X2, alb_scale(t, X)), alb_scale(s, I3))

def alb_cross(X, Y):
    """Freudenthal cross product X x Y = 1/2((X+Y)^# - X^# - Y^#), so X x X = X^#."""
    half = sp.Rational(1, 2) if isinstance(X[0], (sp.Expr, int)) else mp.mpf('0.5')
    return alb_scale(half, alb_sub(alb_sub(alb_sharp(alb_add(X, Y)), alb_sharp(X)), alb_sharp(Y)))

def alb_tr_pair(X, Y):
    """Lorentzian trace inner product <X, Y>_tr = tr(X o Y) of signature (11, 16)."""
    r1, r2, r3, u1, v1, w1 = alb_unpack(X)
    s1, s2, s3, u2, v2, w2 = alb_unpack(Y)
    return r1*s1 + r2*s2 + r3*s3 - 2*oct_dot(u1, u2) - 2*oct_dot(v1, v2) + 2*oct_dot(w1, w2)

def alb_theta(X):
    """Cartan involution theta(X) = J X J: fixes J1 + J0, negates J_{1/2}."""
    r1, r2, r3, u, v, w = alb_unpack(X)
    return alb_pack(r1, r2, r3, oct_neg(u), oct_neg(v), w)

def alb_pos_pair(X, Y):
    """Positive-definite inner product <X, Y>_+ = tr(X o theta(Y))."""
    return alb_tr_pair(X, alb_theta(Y))

def alb_P(x, y):
    """Rank-1 primitive idempotent P(x, y) in h_{1,2}(O) for (x, y) in B_O^2."""
    one = x[0] * 0 + 1
    nx2 = oct_norm2(x)
    ny2 = oct_norm2(y)
    s = one - nx2 - ny2
    inv_s = one / s
    r1 = inv_s
    r2 = -nx2 * inv_s
    r3 = -ny2 * inv_s
    u = oct_scale(inv_s, x)
    v = oct_scale(inv_s, y)
    w = oct_scale(-inv_s, oct_mul(oct_conj(x), y))
    return alb_pack(r1, r2, r3, u, v, w)

def alb_extract_ball(P):
    """Inverse of alb_P: extract (x, y) = (u/r1, v/r1) from rank-1 idempotent P."""
    r1, r2, r3, u, v, w = alb_unpack(P)
    inv_r1 = (r1 * 0 + 1) / r1
    return oct_scale(inv_r1, u), oct_scale(inv_r1, v)

def alb_delta_apply(a, b, X):
    """
    Exact derivation Delta_A(X) = 4 [L_{B_A}, L_{E1}](X) in p subset f_4^{(-20)},
    where B_A = (0,0,0, a, b, 0) in J_{1/2}.
    """
    r1, r2, r3, u, v, w = alb_unpack(X)
    # 1) On r1*E1 -> r1 * B_A
    # 2) On X_{1/2} = (u, v) -> +2(<a,u>+<b,v>) E1 + (0, -2<a,u>, -2<b,v>, -(abar*v + ubar*b))
    # 3) On X_0 = (r2, r3, w) -> in J_{1/2}: (-(r2*a + b*wbar), -(r3*b + a*w))
    au = oct_dot(a, u)
    bv = oct_dot(b, v)
    dr1 = 2 * (au + bv)
    dr2 = -2 * au
    dr3 = -2 * bv
    du = oct_sub(oct_scale(r1, a), oct_add(oct_scale(r2, a), oct_mul(b, oct_conj(w))))
    dv = oct_sub(oct_scale(r1, b), oct_add(oct_scale(r3, b), oct_mul(a, w)))
    dw = oct_neg(oct_add(oct_mul(oct_conj(a), v), oct_mul(oct_conj(u), b)))
    return alb_pack(dr1, dr2, dr3, du, dv, dw)

def alb_delta_matrix(a, b, is_mp=True):
    """Build 27x27 matrix of Delta_A."""
    one = mp.mpf(1) if is_mp else sp.Integer(1)
    zero = mp.mpf(0) if is_mp else sp.Integer(0)
    cols = []
    for j in range(27):
        ej = [zero]*27
        ej[j] = one
        cols.append(alb_delta_apply(a, b, ej))
    if is_mp:
        M = mp.matrix(27, 27)
        for j in range(27):
            for i in range(27):
                M[i, j] = cols[j][i]
        return M
    else:
        return sp.Matrix([[cols[j][i] for j in range(27)] for i in range(27)])

def alb_transvection_apply(a, b, X, gamma=None):
    """
    Exact closed-form 5-term rational-radical F_4^{(-20)} transvection T(a, b)(X):
      T(A) = I + c1*D + c2*D^2 + c3*D^3 + c4*D^4
      c1 = g*(4-g)/3, c2 = g^2*(7-g)/(6*(g+1)),
      c3 = g^3/(3*(g+1)), c4 = g^4/(6*(g+1)^2),
      where g = 1/sqrt(1 - |a|^2 - |b|^2).
    """
    is_sp = isinstance(a[0], (sp.Expr, int))
    if gamma is None:
        r2 = oct_norm2(a) + oct_norm2(b)
        gamma = (1 / sp.sqrt(1 - r2)) if is_sp else (mp.mpf(1) / mp.sqrt(mp.mpf(1) - r2))
    if is_sp:
        three, six = sp.Integer(3), sp.Integer(6)
    else:
        three, six = mp.mpf(3), mp.mpf(6)
    g = gamma
    gp1 = g + 1
    c1 = g * (4 - g) / three
    c2 = g*g * (7 - g) / (six * gp1)
    c3 = g*g*g / (three * gp1)
    c4 = g*g*g*g / (six * gp1 * gp1)
    D1 = alb_delta_apply(a, b, X)
    D2 = alb_delta_apply(a, b, D1)
    D3 = alb_delta_apply(a, b, D2)
    D4 = alb_delta_apply(a, b, D3)
    return [X[i] + c1*D1[i] + c2*D2[i] + c3*D3[i] + c4*D4[i] for i in range(27)]

def alb_transvection_matrix(a, b, is_mp=True, gamma=None):
    """27x27 matrix of T(a, b) in F_4^{(-20)}."""
    one = mp.mpf(1) if is_mp else sp.Integer(1)
    zero = mp.mpf(0) if is_mp else sp.Integer(0)
    cols = []
    for j in range(27):
        ej = [zero]*27
        ej[j] = one
        cols.append(alb_transvection_apply(a, b, ej, gamma=gamma))
    if is_mp:
        M = mp.matrix(27, 27)
        for j in range(27):
            for i in range(27):
                M[i, j] = cols[j][i]
        return M
    else:
        return sp.Matrix([[cols[j][i] for j in range(27)] for i in range(27)])

def ball_norm2(A):
    return oct_norm2(A[0]) + oct_norm2(A[1])

def ball_neg(A):
    return (oct_neg(A[0]), oct_neg(A[1]))

def ball_max_diff(A, B):
    return max(oct_max_abs(oct_sub(A[0], B[0])), oct_max_abs(oct_sub(A[1], B[1])))

def gyro_add(A, B, gammaA=None):
    """Exact 16D octonionic hyperbolic gyro-addition A (+) B = T(A) . B."""
    PB = alb_P(B[0], B[1])
    PAB = alb_transvection_apply(A[0], A[1], PB, gamma=gammaA)
    return alb_extract_ball(PAB)

def gyro_aut_27(A, B, X, gammaA=None, gammaB=None, gammaAB=None):
    """Exact 27D Spin(9) gyro-automorphism gyr[A, B] = T(A (+) B)^{-1} T(A) T(B)."""
    AB = gyro_add(A, B, gammaA=gammaA)
    X1 = alb_transvection_apply(B[0], B[1], X, gamma=gammaB)
    X2 = alb_transvection_apply(A[0], A[1], X1, gamma=gammaA)
    return alb_transvection_apply(oct_neg(AB[0]), oct_neg(AB[1]), X2, gamma=gammaAB)

def gyro_aut_16(A, B, C):
    """Exact Spin(9) gyro-automorphism on B_O^2 (acts linearly on O^2!)."""
    # Because Spin(9) acts linearly on J_{1/2} and fixes E_1,
    # gyr[A, B](c, d) is literally the J_{1/2} block of gyr[A, B](0,0,0, c, d, 0)!
    zero = A[0][0] * 0
    X = alb_pack(zero, zero, zero, C[0], C[1], oct_zero(zero))
    GX = gyro_aut_27(A, B, X)
    return (GX[3:11], GX[11:19])

def gyro_aut_matrix_16(A, B, is_mp=True, gammaA=None, gammaB=None, gammaAB=None):
    """Exact 16x16 matrix of gyr[A, B] in Spin(9) subset SO(16)."""
    one = mp.mpf(1) if is_mp else sp.Integer(1)
    zero = mp.mpf(0) if is_mp else sp.Integer(0)
    AB = gyro_add(A, B, gammaA=gammaA)
    cols = []
    for j in range(16):
        X = [zero]*27
        X[3 + j] = one
        X1 = alb_transvection_apply(B[0], B[1], X, gamma=gammaB)
        X2 = alb_transvection_apply(A[0], A[1], X1, gamma=gammaA)
        GX = alb_transvection_apply(oct_neg(AB[0]), oct_neg(AB[1]), X2, gamma=gammaAB)
        cols.append(GX[3:19])
    if is_mp:
        M = mp.matrix(16, 16)
        for j in range(16):
            for i in range(16):
                M[i, j] = cols[j][i]
        return M
    else:
        return sp.Matrix([[cols[j][i] for j in range(16)] for i in range(16)])

def gyro_scalar(r, A):
    """Exact geodesic scalar multiplication r (x)_{OH^2} A."""
    n2 = ball_norm2(A)
    if n2 == 0:
        return A
    norm = mp.sqrt(n2)
    rho = mp.atanh(norm)
    scale = mp.tanh(r * rho) / norm
    return (oct_scale(scale, A[0]), oct_scale(scale, A[1]))

def ball_to_rnc(A):
    """Exact RNC coordinate X = artanh(|A|) * A / |A|."""
    n2 = ball_norm2(A)
    if n2 == 0:
        return A
    norm = mp.sqrt(n2)
    s = mp.atanh(norm) / norm
    return (oct_scale(s, A[0]), oct_scale(s, A[1]))

def rnc_to_ball(X):
    """Exact exponential map exp_O(X) = tanh(|X|) * X / |X|."""
    n2 = ball_norm2(X)
    if n2 == 0:
        return X
    norm = mp.sqrt(n2)
    s = mp.tanh(norm) / norm
    return (oct_scale(s, X[0]), oct_scale(s, X[1]))

def rnc_gyro_add(X, Y):
    return ball_to_rnc(gyro_add(rnc_to_ball(X), rnc_to_ball(Y)))


# ============================================================================
# CHECK 1: Octonion Moufang/Non-Associativity & 27D Albert Algebra h_{1,2}(O)
# ============================================================================

def check_1_octonions_and_albert():
    print("\n" + "="*76)
    print("CHECK 1: Exact Octonions O, Moufang Identities, & 27D Albert Algebra h_{1,2}(O)")
    print("="*76)

    # 1a. Verify exact Fano triples matching Paper 19
    expected_fano = [(1,2,3), (1,4,5), (2,4,6), (3,4,7), (6,1,7), (2,5,7), (5,3,6)]
    for i, j, k in expected_fano:
        s, idx = OCT_TABLE[i][j]
        assert (s, idx) == (1, k), f"Fano mismatch on ({i},{j}): got {(s,idx)}"
    # Non-associator [e1, e2, e4] = 2*e7
    e1, e2, e4, e7 = [oct_basis(k, sp.Integer(1), sp.Integer(0)) for k in (1, 2, 4, 7)]
    assoc_124 = oct_assoc(e1, e2, e4)
    assert assoc_124 == oct_scale(sp.Integer(2), e7), f"Expected 2*e7, got {assoc_124}"
    print("  [PASS] 7 Fano triples match Paper 19; [e1, e2, e4] = 2*e7 != 0")

    # 1b. Exact rational octonions: norm multiplicativity, Moufang 1-4, alternativity, cyclic Re
    x = [sp.Rational(v) for v in [2, -1, 3, 1, -2, 4, -1, 2]]
    y = [sp.Rational(v) for v in [-1, 2, 1, -3, 2, -1, 3, 1]]
    z = [sp.Rational(v) for v in [3, 1, -2, 2, 1, 2, -3, -1]]
    assert oct_norm2(oct_mul(x, y)) == oct_norm2(x) * oct_norm2(y)
    assoc_xyz = oct_assoc(x, y, z)
    assert any(v != 0 for v in assoc_xyz), "Generic triple must be non-associative!"
    assert assoc_xyz[0] == 0, "Real part of associator must vanish!"
    # Left Moufang: z(x(zy)) == ((zx)z)y
    assert oct_mul(z, oct_mul(x, oct_mul(z, y))) == oct_mul(oct_mul(oct_mul(z, x), z), y)
    # Right Moufang: x(z(yz)) == ((xz)y)z
    assert oct_mul(x, oct_mul(z, oct_mul(y, z))) == oct_mul(oct_mul(oct_mul(x, z), y), z)
    # Middle Moufang: (zx)(yz) == z((xy)z) == (z(xy))z
    m_lhs = oct_mul(oct_mul(z, x), oct_mul(y, z))
    assert m_lhs == oct_mul(z, oct_mul(oct_mul(x, y), z))
    assert m_lhs == oct_mul(oct_mul(z, oct_mul(x, y)), z)
    # Alternativity
    assert oct_mul(oct_mul(x, x), y) == oct_mul(x, oct_mul(x, y))
    assert oct_mul(oct_mul(y, x), x) == oct_mul(y, oct_mul(x, x))
    assert oct_mul(oct_mul(x, y), x) == oct_mul(x, oct_mul(y, x))
    # Cyclic Re
    assert oct_mul(oct_mul(x, y), z)[0] == oct_mul(x, oct_mul(y, z))[0]
    assert oct_mul(oct_mul(x, y), z)[0] == oct_mul(oct_mul(y, z), x)[0]
    print(f"  [PASS] Exact SymPy: norm law, all 4 Moufang laws, alternativity, Re((xy)z)=Re(x(yz)); |[x,y,z]|^2 = {oct_norm2(assoc_xyz)}")

    # 1c. Verify alb_jordan matches direct 3x3 octonionic matrix 1/2(XY + YX)
    X = alb_pack(sp.Rational(5), sp.Rational(-3), sp.Rational(7), x, y, z)
    u2 = [sp.Rational(v) for v in [1, 3, -1, 2, -2, 1, 2, -3]]
    v2 = [sp.Rational(v) for v in [-2, 1, 2, -1, 3, -2, 1, 1]]
    w2 = [sp.Rational(v) for v in [1, -2, 1, 3, -1, 2, -2, 2]]
    Y = alb_pack(sp.Rational(-2), sp.Rational(4), sp.Rational(3), u2, v2, w2)
    MX, MY = alb_to_mat(X), alb_to_mat(Y)
    MXY = mat_mul_3x3_oct(MX, MY)
    MYX = mat_mul_3x3_oct(MY, MX)
    M_half = [[oct_scale(sp.Rational(1, 2), oct_add(MXY[i][j], MYX[i][j])) for j in range(3)] for i in range(3)]
    MJ = alb_to_mat(alb_jordan(X, Y))
    for i in range(3):
        for j in range(3):
            assert M_half[i][j] == MJ[i][j], f"3x3 Jordan mismatch at ({i},{j})"
    print("  [PASS] Exact SymPy: 27D Jordan formula matches 1/2(XY + YX) in M_3(O) identically")

    # 1d. Jordan identity (X^2 o Y) o X == X^2 o (Y o X) on non-associative X, Y
    X2 = alb_jordan(X, X)
    lhs_J = alb_jordan(alb_jordan(X2, Y), X)
    rhs_J = alb_jordan(X2, alb_jordan(Y, X))
    assert lhs_J == rhs_J, "Jordan identity FAILED!"
    # Cayley-Hamilton: X^3 - tr(X) X^2 + S(X) X - det_Fr(X) I_3 == 0
    X3 = alb_jordan(X2, X)
    I3 = alb_id(sp.Integer(1), sp.Integer(0))
    ch = alb_sub(alb_add(alb_sub(X3, alb_scale(alb_tr(X), X2)), alb_scale(alb_S(X), X)), alb_scale(alb_det(X), I3))
    assert all(v == 0 for v in ch), "Cayley-Hamilton FAILED!"
    # Adjoint identity: X o X^# == det_Fr(X) I_3
    adj_prod = alb_jordan(X, alb_sharp(X))
    assert adj_prod == alb_scale(alb_det(X), I3), "Adjoint identity FAILED!"
    # Trilinear Freudenthal check: 1/3 tr((X x X) o X) == det_Fr(X)
    assert alb_tr(alb_jordan(alb_cross(X, X), X)) == 3 * alb_det(X)
    print(f"  [PASS] Exact SymPy: Jordan identity, Cayley-Hamilton, X o X^# = det_Fr(X) I_3 (det_Fr(X) = {alb_det(X)})")

    # 1e. Signature (11, 16) of <X, Y>_tr and positive-definiteness of <X, Y>_+
    tr_diag = []
    pos_diag = []
    for k in range(27):
        ek = [sp.Integer(0)]*27
        ek[k] = sp.Integer(1)
        tr_diag.append(alb_tr_pair(ek, ek))
        pos_diag.append(alb_pos_pair(ek, ek))
    n_pos = sum(1 for v in tr_diag if v > 0)
    n_neg = sum(1 for v in tr_diag if v < 0)
    assert (n_pos, n_neg) == (11, 16), f"Expected signature (11,16), got {(n_pos, n_neg)}"
    assert all(v > 0 for v in pos_diag), "<X, X>_+ must be strictly positive definite!"
    print("  [PASS] Exact SymPy: signature(<.,.>_tr) = (11, 16) on h_{1,2}(O); <.,.>_+ positive definite")

    # 1f. Rank-1 primitive idempotent embedding P(x, y) on B_O^2 (exact SymPy)
    px = [sp.Rational(v, 20) for v in [2, -1, 3, 1, -2, 1, -1, 2]]
    py = [sp.Rational(v, 20) for v in [-1, 2, 1, -2, 2, -1, 2, 1]]
    assert oct_norm2(px) + oct_norm2(py) < 1
    P = alb_P(px, py)
    assert alb_jordan(P, P) == P, "P o P != P!"
    assert alb_tr(P) == 1, "tr(P) != 1!"
    assert alb_S(P) == 0, "S(P) != 0!"
    assert all(v == 0 for v in alb_sharp(P)), "P^# != 0!"
    assert all(v == 0 for v in alb_cross(P, P)), "P x P != 0!"
    assert alb_det(P) == 0, "det_Fr(P) != 0!"
    print(f"  [PASS] Exact SymPy: P(x,y) o P(x,y) = P, tr(P) = 1, S(P) = 0, P x P = 0, det_Fr(P) = 0 (|x|^2+|y|^2 = {oct_norm2(px)+oct_norm2(py)})")


# ============================================================================
# CHECK 2: Exact F_4^{(-20)} Transvections, 16D Gyrogroup & Scalar Axioms,
#          Spin(9) Holonomy Spectrum (135 dps, < 1e-120)
# ============================================================================

def check_2_f4_transvections_and_gyrogroup():
    print("\n" + "="*76)
    print("CHECK 2: F_4^{(-20)} Transvections, 16D Gyrogroup Axioms, & Spin(9) Holonomy (135 dps)")
    print("="*76)

    # 2a. Exact SymPy proof that Delta_A is a Jordan derivation AND obeys the
    #     exact degree-5 minimal polynomial D(D^2 - r^2 I)(D^2 - 4r^2 I) = 0!
    a_sp = [sp.Rational(v, 10) for v in [1, -2, 1, 0, 2, -1, 1, 0]]
    b_sp = [sp.Rational(v, 10) for v in [0, 1, -1, 2, 0, 1, -1, 1]]
    r2_sp = oct_norm2(a_sp) + oct_norm2(b_sp)
    X_sp = alb_pack(sp.Rational(3), sp.Rational(-2), sp.Rational(5),
                    [sp.Rational(v) for v in [1, 2, -1, 0, 1, -2, 1, 1]],
                    [sp.Rational(v) for v in [-1, 0, 2, 1, -1, 1, 2, -1]],
                    [sp.Rational(v) for v in [2, -1, 0, 1, 2, -1, 0, 1]])
    Y_sp = alb_pack(sp.Rational(-1), sp.Rational(4), sp.Rational(2),
                    [sp.Rational(v) for v in [0, -1, 1, 2, -1, 0, 2, -1]],
                    [sp.Rational(v) for v in [2, 1, -1, 0, 1, -2, -1, 2]],
                    [sp.Rational(v) for v in [-1, 2, 1, -1, 0, 1, 2, -1]])
    # Derivation property: Delta_A(X o Y) == Delta_A(X) o Y + X o Delta_A(Y)
    lhs_d = alb_delta_apply(a_sp, b_sp, alb_jordan(X_sp, Y_sp))
    rhs_d = alb_add(alb_jordan(alb_delta_apply(a_sp, b_sp, X_sp), Y_sp),
                    alb_jordan(X_sp, alb_delta_apply(a_sp, b_sp, Y_sp)))
    assert lhs_d == rhs_d, "Delta_A is NOT a Jordan derivation!"
    # Exact minimal polynomial D(D^2 - r^2)(D^2 - 4r^2) = D^5 - 5 r^2 D^3 + 4 r^4 D == 0 on ALL 27 basis vectors!
    D_mat = alb_delta_matrix(a_sp, b_sp, is_mp=False)
    D2 = D_mat * D_mat
    D3 = D2 * D_mat
    D5 = D3 * D2
    minpoly = D5 - 5*r2_sp*D3 + 4*(r2_sp**2)*D_mat
    assert minpoly == sp.zeros(27, 27), "Minimal polynomial D^5 - 5 r^2 D^3 + 4 r^4 D != 0!"
    print(f"  [PASS] Exact SymPy: Delta_A in Der(h_{{1,2}}(O)) = f_4^{{(-20)}} & D^5 - 5|A|^2 D^3 + 4|A|^4 D == 0 identically (27x27)")

    # 2b. Compare exact 5-term rational-radical T(A) vs direct matrix exponential exp(delta_B) at 135 dps!
    A = ([mp.mpf(v)/mp.mpf(10) for v in [2, -1, 1, 0, 2, -1, 1, 0]],
         [mp.mpf(v)/mp.mpf(10) for v in [-1, 1, 0, 2, -1, 1, 0, 1]])
    B = ([mp.mpf(v)/mp.mpf(10) for v in [1, 2, -1, 1, 0, 1, -2, 1]],
         [mp.mpf(v)/mp.mpf(10) for v in [2, 0, 1, -1, 2, 0, -1, 1]])
    C = ([mp.mpf(v)/mp.mpf(10) for v in [-1, 1, 2, -1, 1, 2, 0, -1]],
         [mp.mpf(v)/mp.mpf(10) for v in [1, -2, 1, 1, -1, 0, 2, -1]])
    D_pt = ([mp.mpf(v)/mp.mpf(10) for v in [0, 1, -1, 2, -1, 1, 1, 0]],
            [mp.mpf(v)/mp.mpf(10) for v in [-2, 1, 0, -1, 1, -1, 2, 0]])

    # Confirm genuinely non-associative octonionic triple!
    assoc_1 = oct_assoc(A[0], B[0], C[0])
    assoc_2 = oct_assoc(A[1], B[1], C[1])
    assert oct_max_abs(assoc_1) > mp.mpf('1e-4') and oct_max_abs(assoc_2) > mp.mpf('1e-4')
    print(f"  [INFO] Non-associative witness norms: |[a1,b1,c1]| = {mp.nstr(mp.sqrt(oct_norm2(assoc_1)), 6)}, |[a2,b2,c2]| = {mp.nstr(mp.sqrt(oct_norm2(assoc_2)), 6)}")

    rA = mp.sqrt(ball_norm2(A))
    rhoA = mp.atanh(rA)
    DA_mp = alb_delta_matrix(A[0], A[1], is_mp=True)
    TA_mp = alb_transvection_matrix(A[0], A[1], is_mp=True)
    # Direct Taylor exp( (rhoA/rA) * DA_mp )
    delta_B_mp = (rhoA / rA) * DA_mp
    exp_mat = mp.expm(delta_B_mp)
    err_expm = max(abs(TA_mp[i, j] - exp_mat[i, j]) for i in range(27) for j in range(27))
    assert err_expm < mp.mpf('1e-130'), f"expm mismatch: {err_expm}"
    print(f"  [PASS] 135-dps: 5-term algebraic T(A) == exp(delta_B) (27x27 max err = {mp.nstr(err_expm, 4)})")

    # 2c. Verify T(A) preserves Jordan product, Freudenthal det_Fr, cross product, trace, E1 -> P(A), T(A)^{-1} = T(-A), <.,.>_+ symmetry
    X_mp = [mp.mpf(v) for v in X_sp]
    Y_mp = [mp.mpf(v) for v in Y_sp]
    TX = alb_transvection_apply(A[0], A[1], X_mp)
    TY = alb_transvection_apply(A[0], A[1], Y_mp)
    err_jord = max(abs(alb_transvection_apply(A[0], A[1], alb_jordan(X_mp, Y_mp))[i] - alb_jordan(TX, TY)[i]) for i in range(27))
    err_det = abs(alb_det(TX) - alb_det(X_mp)) / abs(alb_det(X_mp))
    err_cross = max(abs(alb_transvection_apply(A[0], A[1], alb_cross(X_mp, Y_mp))[i] - alb_cross(TX, TY)[i]) for i in range(27))
    err_tr = abs(alb_tr(TX) - alb_tr(X_mp))
    err_P = max(abs(alb_transvection_apply(A[0], A[1], alb_E1(mp.mpf(1), mp.mpf(0)))[i] - alb_P(A[0], A[1])[i]) for i in range(27))
    err_inv = max(abs(alb_transvection_apply(oct_neg(A[0]), oct_neg(A[1]), TX)[i] - X_mp[i]) for i in range(27))
    err_sym = abs(alb_pos_pair(TX, Y_mp) - alb_pos_pair(X_mp, TY))
    max_f4 = max(err_jord, err_det, err_cross, err_tr, err_P, err_inv, err_sym)
    assert max_f4 < mp.mpf('1e-128'), f"F4 preservation error too large: {max_f4}"
    print(f"  [PASS] 135-dps: T(A) in F_4^{{(-20)}} preserves Jordan, det_Fr, cross, tr, E1->P(A), T(-A)=T(A)^-1, <.,.>_+-sym (max err = {mp.nstr(max_f4, 4)})")

    # 2d. Exact 1-axis octonionic Mobius formula (a, 0) (+) (c, d) & explicit non-zero associator shift!
    A1 = (A[0], oct_zero(mp.mpf(0)))
    lhs_mob = gyro_add(A1, C)
    a0, c0, d0 = A[0], C[0], C[1]
    denom = oct_norm2(oct_add(oct_real(mp.mpf(1), mp.mpf(0)), oct_mul(a0, oct_conj(c0))))
    one_plus_cbar_a = oct_add(oct_real(mp.mpf(1), mp.mpf(0)), oct_mul(oct_conj(c0), a0))
    u_mob = oct_scale(mp.mpf(1)/denom, oct_mul(oct_add(a0, c0), one_plus_cbar_a))
    sqrt_1_a2 = mp.sqrt(mp.mpf(1) - oct_norm2(a0))
    # True non-associative formula: sqrt(1-|a|^2) * (d + a*(cbar*d)) / |1 + a*cbar|^2
    v_mob = oct_scale(sqrt_1_a2 / denom, oct_add(d0, oct_mul(a0, oct_mul(oct_conj(c0), d0))))
    err_mob = ball_max_diff(lhs_mob, (u_mob, v_mob))
    assert err_mob < mp.mpf('1e-132'), f"1-axis Mobius formula mismatch: {err_mob}"
    # Naive associative formula: sqrt(1-|a|^2) * ((1 + a*cbar)*d) / |1 + a*cbar|^2
    v_naive = oct_scale(sqrt_1_a2 / denom, oct_mul(oct_add(oct_real(mp.mpf(1), mp.mpf(0)), oct_mul(a0, oct_conj(c0))), d0))
    shift_true = oct_sub(v_mob, v_naive)
    shift_pred = oct_scale(-sqrt_1_a2 / denom, oct_assoc(a0, oct_conj(c0), d0))
    err_shift = oct_max_abs(oct_sub(shift_true, shift_pred))
    assert err_shift < mp.mpf('1e-132') and oct_max_abs(shift_true) > mp.mpf('1e-4')
    print(f"  [PASS] 135-dps: 1-axis Mobius formula err = {mp.nstr(err_mob, 4)}; explicit associator shift = {mp.nstr(mp.sqrt(oct_norm2(shift_true)), 6)} (pred err = {mp.nstr(err_shift, 4)})")

    # 2e. ALL Ungar Gyrocommutative Gyrogroup Axioms on non-associative triples (A, B, C, D_pt)
    O = (oct_zero(mp.mpf(0)), oct_zero(mp.mpf(0)))
    AB = gyro_add(A, B)
    BA = gyro_add(B, A)
    BC = gyro_add(B, C)
    CD = gyro_add(C, D_pt)

    axioms = {}
    axioms["Left Identity"] = ball_max_diff(gyro_add(O, A), A)
    axioms["Right Identity"] = ball_max_diff(gyro_add(A, O), A)
    axioms["Left Inverse"] = ball_max_diff(gyro_add(ball_neg(A), A), O)
    axioms["Right Inverse"] = ball_max_diff(gyro_add(A, ball_neg(A)), O)
    axioms["Left Cancellation"] = ball_max_diff(gyro_add(ball_neg(A), AB), B)
    axioms["Left Gyroassoc"] = ball_max_diff(gyro_add(A, BC), gyro_add(AB, gyro_aut_16(A, B, C)))
    axioms["Right Gyroassoc"] = ball_max_diff(gyro_add(AB, C), gyro_add(A, gyro_add(B, gyro_aut_16(B, A, C))))
    axioms["Gyrocommutativity"] = ball_max_diff(AB, gyro_aut_16(A, B, BA))
    axioms["Left Loop Prop"] = ball_max_diff(gyro_aut_16(AB, B, C), gyro_aut_16(A, B, C))
    axioms["Right Loop Prop"] = ball_max_diff(gyro_aut_16(A, BA, C), gyro_aut_16(A, B, C))
    axioms["Gyroautomorphism"] = ball_max_diff(gyro_aut_16(A, B, CD), gyro_add(gyro_aut_16(A, B, C), gyro_aut_16(A, B, D_pt)))
    axioms["Automorphic Inv"] = ball_max_diff(gyro_add(ball_neg(A), ball_neg(B)), ball_neg(AB))
    axioms["Gyr Inverse"] = ball_max_diff(gyro_aut_16(B, A, gyro_aut_16(A, B, C)), C)

    # Confirm genuine non-associativity & non-commutativity of gyro-addition!
    non_comm_norm = ball_max_diff(AB, BA)
    non_assoc_norm = ball_max_diff(gyro_add(A, BC), gyro_add(AB, C))
    assert non_comm_norm > mp.mpf('1e-2') and non_assoc_norm > mp.mpf('1e-2')

    # Geodesic Scalar Multiplication Axioms
    r_sc = mp.sqrt(mp.mpf(2))
    s_sc = mp.mpf(3) / mp.mpf(5)
    axioms["Scalar Dist"] = ball_max_diff(gyro_scalar(r_sc + s_sc, A), gyro_add(gyro_scalar(r_sc, A), gyro_scalar(s_sc, A)))
    axioms["Scalar Assoc"] = ball_max_diff(gyro_scalar(r_sc, gyro_scalar(s_sc, A)), gyro_scalar(r_sc * s_sc, A))
    axioms["Scalar Gyr-Equiv"] = ball_max_diff(gyro_aut_16(A, B, gyro_scalar(r_sc, C)), gyro_scalar(r_sc, gyro_aut_16(A, B, C)))
    axioms["Scalar Ray Gyr=I"] = ball_max_diff(gyro_aut_16(gyro_scalar(r_sc, A), gyro_scalar(s_sc, A), C), C)
    # T(2 (x) A) == T(A)^2
    T2A = alb_transvection_matrix(*gyro_scalar(mp.mpf(2), A), is_mp=True)
    TA2 = TA_mp * TA_mp
    axioms["T(2xA)==T(A)^2"] = max(abs(T2A[i, j] - TA2[i, j]) for i in range(27) for j in range(27))

    # [NULL] Failure of vector distributivity (Track A Tier 3 Curvature-Distributivity No-Go!)
    vec_dist_fail = ball_max_diff(gyro_scalar(mp.mpf(2), AB), gyro_add(gyro_scalar(mp.mpf(2), A), gyro_scalar(mp.mpf(2), B)))
    assert vec_dist_fail > mp.mpf('1e-2')

    max_ax = max(axioms.values())
    assert max_ax < mp.mpf('1e-128'), f"Gyrogroup axiom failed: {axioms}"
    print(f"  [PASS] 135-dps: ALL 18 Ungar gyrogroup & scalar axioms PASSED! Max residual = {mp.nstr(max_ax, 4)}")
    print(f"  [INFO] Non-comm = {mp.nstr(non_comm_norm, 6)}, Non-assoc = {mp.nstr(non_assoc_norm, 6)}, [NULL] Vec-dist defect = {mp.nstr(vec_dist_fail, 6)}")

    # 2f. Spin(9) Holonomy Matrix G16 in SO(16), det = +1, exact 8 eigen-angles, & Spin(9) -> SO(9) action on J_0!
    G16 = gyro_aut_matrix_16(A, B, is_mp=True)
    I16 = mp.eye(16)
    err_orth = max(abs((G16.T * G16)[i, j] - I16[i, j]) for i in range(16) for j in range(16))
    det_G16 = mp.det(G16)
    err_det16 = abs(det_G16 - mp.mpf(1))
    assert err_orth < mp.mpf('1e-130') and err_det16 < mp.mpf('1e-130')

    # Full 27x27 gyr[A, B] matrix: fixes E1, preserves J0 (10D, fixing E2+E3 -> 9D SO(9) rep!)
    G27 = mp.matrix(27, 27)
    for j in range(27):
        ej = [mp.mpf(0)]*27
        ej[j] = mp.mpf(1)
        col = gyro_aut_27(A, B, ej)
        for i in range(27):
            G27[i, j] = col[i]
    # Check G27 fixes E1 and preserves tr_J0 = r2 + r3
    E1_mp = alb_E1(mp.mpf(1), mp.mpf(0))
    err_fixE1 = max(abs(gyro_aut_27(A, B, E1_mp)[i] - E1_mp[i]) for i in range(27))
    # Extract 9D SO(9) representation on traceless J_0 = span{(E2-E3)/sqrt(2), w_0..w_7} (orthonormal in <.,.>_+!)
    # Recall <E2-E3, E2-E3>_tr = 2, <w_k, w_k>_tr = 2, so dividing by sqrt(2) gives orthonormal basis!
    inv_s2 = mp.mpf(1) / mp.sqrt(mp.mpf(2))
    basis_9 = []
    b0 = [mp.mpf(0)]*27
    b0[1] = inv_s2
    b0[2] = -inv_s2
    basis_9.append(b0)
    for k in range(8):
        bk = [mp.mpf(0)]*27
        bk[19 + k] = inv_s2
        basis_9.append(bk)
    G9 = mp.matrix(9, 9)
    for j in range(9):
        img = gyro_aut_27(A, B, basis_9[j])
        for i in range(9):
            G9[i, j] = alb_pos_pair(basis_9[i], img)
    err_G9_orth = max(abs((G9.T * G9)[i, j] - (1 if i == j else 0)) for i in range(9) for j in range(9))
    det_G9 = mp.det(G9)
    assert err_fixE1 < mp.mpf('1e-130') and err_G9_orth < mp.mpf('1e-130') and abs(det_G9 - 1) < mp.mpf('1e-130')

    # Eigen-angles of G16 (Spin(9) 16D spinor rep) vs G9 (SO(9) 9D vector rep)!
    # In Spin(9) -> SO(9), if SO(9) has 4 rotation angles (phi1, phi2, phi3, phi4) + 1 fixed axis,
    # the 16D spinor rep MUST have the 8 angles 1/2(+-phi1 +- phi2 +- phi3 +- phi4)!!
    eigs_16 = mp.eig(G16, left=False, right=False)
    eigs_9 = mp.eig(G9, left=False, right=False)
    angs_16 = sorted([abs(mp.arg(ev)) for ev in eigs_16 if mp.im(ev) >= 0])
    # Pair up conjugates carefully
    angs_16_pos = sorted([mp.arg(ev) for ev in eigs_16 if mp.im(ev) > mp.mpf('1e-20')])
    angs_9_pos = sorted([mp.arg(ev) for ev in eigs_9 if mp.im(ev) > mp.mpf('1e-20')])
    # Reconstruct 16D spinor angles from SO(9) angles!
    phis = list(angs_9_pos)
    while len(phis) < 4:
        phis.append(mp.mpf(0))
    pred_spinor_signed = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                for s4 in (-1, 1):
                    ang = (s1*phis[0] + s2*phis[1] + s3*phis[2] + s4*phis[3]) / 2
                    pred_spinor_signed.append(abs(ang))
    pred_8 = sorted(pred_spinor_signed)[::2]  # each abs value appears twice (+ang, -ang)
    err_spin_weight = max(abs(pred_8[k] - angs_16_pos[k]) for k in range(len(angs_16_pos)))
    assert err_spin_weight < mp.mpf('1e-125'), f"Spin(9) weight relation mismatch: {err_spin_weight}"
    # Verify exact single-pair SU(3)-centralizer (3, 1) SO(9) degeneracy -> (1, 3, 3, 1) Spin(9) spectrum!
    assert abs(phis[0] - phis[1]) < mp.mpf('1e-130') and abs(phis[1] - phis[2]) < mp.mpf('1e-130')
    print(f"  [PASS] 135-dps: gyr[A,B] in Spin(9) subset SO(16): orth err={mp.nstr(err_orth, 4)}, det=+1 (err={mp.nstr(err_det16, 4)})")
    print(f"  [PASS] 135-dps: Spin(9)->SO(9) weight law 1/2(+-phi1+-phi2+-phi3+-phi4) certified to err = {mp.nstr(err_spin_weight, 4)}!")
    print(f"  [PASS] 135-dps: Single-pair SU(3)-centralizer rigidity: SO(9) has exact (3,1) mults {[mp.nstr(p, 8) for p in phis]}")
    print(f"  [INFO] Single-pair Spin(9) 8 eigen-angles (1,3,3,1): {[mp.nstr(t, 8) for t in angs_16_pos]}")

    # 2g. 3-displacement full-rank Spin(9) spectral breaking on non-associative (A, B, C):
    #     Lambda_3 = gyr[A, B] * gyr[A (+) B, C] breaks SU(3) -> 4 DISTINCT SO(9) angles & 8 DISTINCT Spin(9) angles!
    G16_2 = gyro_aut_matrix_16(AB, C, is_mp=True)
    L3_16 = G16 * G16_2
    assert max(abs((L3_16.T * L3_16)[i, j] - I16[i, j]) for i in range(16) for j in range(16)) < mp.mpf('1e-129')
    assert abs(mp.det(L3_16) - 1) < mp.mpf('1e-129')
    # Corresponding 9D SO(9) matrix for L3:
    G9_2 = mp.matrix(9, 9)
    for j in range(9):
        img = gyro_aut_27(AB, C, basis_9[j])
        for i in range(9):
            G9_2[i, j] = alb_pos_pair(basis_9[i], img)
    L3_9 = G9 * G9_2
    eigs_L3_16 = mp.eig(L3_16, left=False, right=False)
    eigs_L3_9 = mp.eig(L3_9, left=False, right=False)
    angs_L3_16 = sorted([mp.arg(ev) for ev in eigs_L3_16 if mp.im(ev) > mp.mpf('1e-20')])
    phis_L3 = sorted([mp.arg(ev) for ev in eigs_L3_9 if mp.im(ev) > mp.mpf('1e-20')])
    assert len(phis_L3) == 4 and len(angs_L3_16) == 8
    # Confirm ALL 4 SO(9) angles and ALL 8 Spin(9) angles are strictly distinct!
    min_gap_9 = min(phis_L3[k+1] - phis_L3[k] for k in range(3))
    min_gap_16 = min(angs_L3_16[k+1] - angs_L3_16[k] for k in range(7))
    assert min_gap_9 > mp.mpf('1e-3') and min_gap_16 > mp.mpf('1e-4')
    # Verify Spin(9)->SO(9) weight formula still holds to < 1e-125!
    pred_L3 = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                for s4 in (-1, 1):
                    ang = (s1*phis_L3[0] + s2*phis_L3[1] + s3*phis_L3[2] + s4*phis_L3[3]) / 2
                    pred_L3.append(abs(ang))
    pred_L3_8 = sorted(pred_L3)[::2]
    err_L3_weight = max(abs(pred_L3_8[k] - angs_L3_16[k]) for k in range(8))
    assert err_L3_weight < mp.mpf('1e-125')
    print(f"  [PASS] 135-dps: 3-displacement full-rank Spin(9) breaking! 4 DISTINCT SO(9) angles {[mp.nstr(p, 7) for p in phis_L3]}")
    print(f"         8 DISTINCT Spin(9) angles {[mp.nstr(t, 7) for t in angs_L3_16]} (weight err = {mp.nstr(err_L3_weight, 4)})")


# ============================================================================
# CHECK 3: Quarter-Pinched Curvature K in [-4, -1], 3rd-Order Associator 4:1,
#          and Exact Lie Algebra Dimensions dim(spin(9))=36, dim(f4)=52
# ============================================================================

def check_3_curvature_and_lie_dims():
    print("\n" + "="*76)
    print("CHECK 3: Quarter-Pinched Curvature K in [-4,-1], 3rd-Order 4:1 Law, & dim(f4)=52")
    print("="*76)

    # 3a. Exact SymPy Lie algebra dimensions: span of {[D_i, D_j]} has dim 36 = dim(spin(9))!
    # Basis of p (16D): 8 u-basis and 8 v-basis
    zero_sp = sp.Integer(0)
    one_sp = sp.Integer(1)
    p_basis = []
    for k in range(8):
        p_basis.append(alb_delta_matrix(oct_basis(k, one_sp, zero_sp), oct_zero(zero_sp), is_mp=False))
    for k in range(8):
        p_basis.append(alb_delta_matrix(oct_zero(zero_sp), oct_basis(k, one_sp, zero_sp), is_mp=False))

    # Flatten commutators [p_i, p_j] (i < j) and compute exact rank over Q!
    # Faster: compute rank of 120 x 729 matrix using exact integer arithmetic / sparse Gram or SymPy rref via float? No, exact mod prime + SymPy!
    # Wait: entries of p_basis are ALL small integers (-2, -1, 0, 1, 2)!
    # Let's build a reduced basis incrementally in Python using exact Fraction or SymPy Rational?
    # Even faster: SymPy DomainMatrix over QQ!
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import QQ
    comm_rows = []
    for i in range(16):
        Pi = p_basis[i]
        for j in range(i + 1, 16):
            Pj = p_basis[j]
            C = Pi * Pj - Pj * Pi
            row = [QQ(int(C[r, c])) for r in range(27) for c in range(27)]
            comm_rows.append(row)
    DM_k = DomainMatrix(comm_rows, (len(comm_rows), 729), QQ)
    dim_k = len(DM_k.rref()[1])
    assert dim_k == 36, f"Expected dim(spin(9)) = 36, got {dim_k}"

    # Verify p_basis has dim 16 and is linearly independent of k (so dim f_4^{(-20)} = 52!)
    p_rows = [[QQ(int(M[r, c])) for r in range(27) for c in range(27)] for M in p_basis]
    DM_f4 = DomainMatrix(comm_rows + p_rows, (len(comm_rows) + 16, 729), QQ)
    dim_f4 = len(DM_f4.rref()[1])
    assert dim_f4 == 52, f"Expected dim(f_4) = 52, got {dim_f4}"
    print(f"  [PASS] Exact QQ DomainMatrix rank: dim(spin(9)) = {dim_k}, dim(p) = 16, dim(f_4^{{(-20)}}) = {dim_f4}!")

    # 3b. Exact symbolic curvature formula K(X, Y) = -(1 + 3|u|^2) on orthonormal pairs
    #     with X = (1, 0), Y = (u, v), Re(u) = 0, |u|^2 + |v|^2 = 1!
    def R_op_sp(X_pair, Y_pair, Z_pair):
        """R_O(X, Y) Z = -[Delta_X, Delta_Y](Z) in J_{1/2}."""
        DX = alb_delta_matrix(X_pair[0], X_pair[1], is_mp=False)
        DY = alb_delta_matrix(Y_pair[0], Y_pair[1], is_mp=False)
        Z27 = sp.Matrix(alb_pack(zero_sp, zero_sp, zero_sp, Z_pair[0], Z_pair[1], oct_zero(zero_sp)))
        W27 = -(DX * (DY * Z27) - DY * (DX * Z27))
        return (list(W27[3:11]), list(W27[11:19]))

    X_ref = (oct_basis(0, one_sp, zero_sp), oct_zero(zero_sp))
    # Symbolic u = (0, u1..u7), v = (v0..v7)
    u_syms = [zero_sp] + list(sp.symbols('u1:8'))
    v_syms = list(sp.symbols('v0:8'))
    Y_gen = (u_syms, v_syms)
    R_XY_Y = R_op_sp(X_ref, Y_gen, Y_gen)
    # <R(X, Y)Y, X> = R_XY_Y[0][0]
    u2_sum = sum(s**2 for s in u_syms[1:])
    v2_sum = sum(s**2 for s in v_syms)
    K_num = sp.expand(R_XY_Y[0][0])
    expected_K_num = sp.expand(-4*u2_sum - v2_sum)
    assert sp.simplify(K_num - expected_K_num) == 0, f"K_num = {K_num} != {expected_K_num}"
    print("  [PASS] Exact 15-variable SymPy proof: <R(X,Y)Y, X> = -4|u|^2 - |v|^2 = -(1 + 3|u|^2) in [-4, -1]!")

    # 3c. Explicit Track A 3rd-order associator law in RNC at eps = 1e-25 (135 dps):
    #     (A (+)_RNC B) (+)_RNC C - A (+)_RNC (B (+)_RNC C) = +1/2 R(A, B) C + O(eps^5)
    eps = mp.mpf('1e-25')
    # Case 1: Single octonionic line (K = -4): X = (1, 0), Y = (e1, 0), Z = (e1, 0)
    # R(X, Y) Y = -4 X => +1/2 R(X, Y) Y = -2 X
    X1 = (oct_scale(eps, oct_basis(0, mp.mpf(1), mp.mpf(0))), oct_zero(mp.mpf(0)))
    Y1 = (oct_scale(eps, oct_basis(1, mp.mpf(1), mp.mpf(0))), oct_zero(mp.mpf(0)))
    assoc_line = (
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y1), Y1)[0], rnc_gyro_add(X1, rnc_gyro_add(Y1, Y1))[0]),
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y1), Y1)[1], rnc_gyro_add(X1, rnc_gyro_add(Y1, Y1))[1]),
    )
    coeff_line = assoc_line[0][0] / (eps**3)
    err_line = abs(coeff_line - mp.mpf(-2))

    # Case 2: Totally real orthogonal 2-plane (K = -1): X = (1, 0), Y = (0, 1), Z = (0, 1)
    # R(X, Y) Y = -1 X => +1/2 R(X, Y) Y = -1/2 X
    Y2 = (oct_zero(mp.mpf(0)), oct_scale(eps, oct_basis(0, mp.mpf(1), mp.mpf(0))))
    assoc_real = (
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y2), Y2)[0], rnc_gyro_add(X1, rnc_gyro_add(Y2, Y2))[0]),
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y2), Y2)[1], rnc_gyro_add(X1, rnc_gyro_add(Y2, Y2))[1]),
    )
    coeff_real = assoc_real[0][0] / (eps**3)
    err_real = abs(coeff_real - mp.mpf('-0.5'))

    # Case 3: Intermediate angle theta = pi/4 (u = e1/sqrt(2), v = 1/sqrt(2)) -> K = -5/2, coeff = -5/4
    inv_s2 = mp.mpf(1) / mp.sqrt(mp.mpf(2))
    Y3 = (oct_scale(eps * inv_s2, oct_basis(1, mp.mpf(1), mp.mpf(0))),
          oct_scale(eps * inv_s2, oct_basis(0, mp.mpf(1), mp.mpf(0))))
    assoc_mid = (
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y3), Y3)[0], rnc_gyro_add(X1, rnc_gyro_add(Y3, Y3))[0]),
        oct_sub(rnc_gyro_add(rnc_gyro_add(X1, Y3), Y3)[1], rnc_gyro_add(X1, rnc_gyro_add(Y3, Y3))[1]),
    )
    coeff_mid = assoc_mid[0][0] / (eps**3)
    err_mid = abs(coeff_mid - mp.mpf('-1.25'))

    ratio_4_1 = coeff_line / coeff_real
    err_ratio = abs(ratio_4_1 - mp.mpf(4))
    assert max(err_line, err_real, err_mid, err_ratio) < mp.mpf('1e-48')
    print(f"  [PASS] 135-dps RNC 3rd-order associator at eps=1e-25:")
    print(f"         Octonionic line (K=-4):   coeff = {mp.nstr(coeff_line, 12)} (err = {mp.nstr(err_line, 4)})")
    print(f"         Totally real (K=-1):      coeff = {mp.nstr(coeff_real, 12)} (err = {mp.nstr(err_real, 4)})")
    print(f"         Midpoint pi/4 (K=-5/2):   coeff = {mp.nstr(coeff_mid, 12)} (err = {mp.nstr(err_mid, 4)})")
    print(f"         Exact Curvature Ratio:    {mp.nstr(ratio_4_1, 12)} (|ratio - 4| = {mp.nstr(err_ratio, 4)})")


# ============================================================================
# CHECK 4: Unconditional Dimensional Ceiling Theorem — [NULL] Witnesses
#          Why OH^3 Does NOT Exist (M_4(O) Idempotent & h_4(O) Jordan Failure)
# ============================================================================

def check_4_dimensional_ceiling_null():
    print("\n" + "="*76)
    print("CHECK 4: Unconditional Ceiling Theorem — [NULL] Witnesses for OH^3 & h_4(O)")
    print("="*76)

    def mat_mul_4x4(A, B):
        C = [[None]*4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = oct_mul(A[i][0], B[0][j])
                for k in range(1, 4):
                    acc = oct_add(acc, oct_mul(A[i][k], B[k][j]))
                C[i][j] = acc
        return C

    def mat_jordan_4x4(A, B):
        AB = mat_mul_4x4(A, B)
        BA = mat_mul_4x4(B, A)
        return [[oct_scale(sp.Rational(1, 2), oct_add(AB[i][j], BA[i][j])) for j in range(4)] for i in range(4)]

    # 4a. Explicit rank-1 idempotent failure in M_4(O) for (x, y, z) = (1/2 e1, 1/2 e2, 1/2 e4)
    z0 = sp.Integer(0)
    half = sp.Rational(1, 2)
    x = oct_basis(1, half, z0)
    y = oct_basis(2, half, z0)
    z = oct_basis(4, half, z0)
    s = sp.Integer(1) - oct_norm2(x) - oct_norm2(y) - oct_norm2(z)  # 1/4
    Q = [
        [oct_real(sp.Integer(1), z0), x, y, z],
        [oct_neg(oct_conj(x)), oct_real(-oct_norm2(x), z0), oct_neg(oct_mul(oct_conj(x), y)), oct_neg(oct_mul(oct_conj(x), z))],
        [oct_neg(oct_conj(y)), oct_neg(oct_mul(oct_conj(y), x)), oct_real(-oct_norm2(y), z0), oct_neg(oct_mul(oct_conj(y), z))],
        [oct_neg(oct_conj(z)), oct_neg(oct_mul(oct_conj(z), x)), oct_neg(oct_mul(oct_conj(z), y)), oct_real(-oct_norm2(z), z0)],
    ]
    Q2 = mat_mul_4x4(Q, Q)
    defect_23 = oct_sub(Q2[1][2], oct_scale(s, Q[1][2]))
    pred_23 = oct_sub(oct_mul(oct_mul(oct_conj(x), z), oct_mul(oct_conj(z), y)), oct_scale(oct_norm2(z), oct_mul(oct_conj(x), y)))
    assert defect_23 == pred_23
    assert defect_23 == oct_basis(3, sp.Rational(1, 8), z0)
    print(f"  [PASS] [NULL] M_4(O) rank-1 idempotent fails: (Q^2 - s*Q)_{{2,3}} = +1/8 * e3 != 0 (exact!)")

    # 4b. Explicit Jordan identity failure (A^2 o B) o A != A^2 o (B o A) in BOTH h_4(O) and h_{1,3}(O)!
    e0 = oct_basis(0, sp.Integer(1), z0)
    e1 = oct_basis(1, sp.Integer(1), z0)
    e2 = oct_basis(2, sp.Integer(1), z0)
    e4 = oct_basis(4, sp.Integer(1), z0)
    Z = oct_zero(z0)

    def make_h4_mat(sigs, entries):
        # sigs = (+1,+1,+1,+1) for h_4(O) or (+1,-1,-1,-1) for h_{1,3}(O)
        M = [[Z for _ in range(4)] for _ in range(4)]
        for (i, j), val in entries.items():
            M[i][j] = val
            if i != j:
                M[j][i] = oct_scale(sigs[i] * sigs[j], oct_conj(val))
        return M

    for name, sigs in [("Euclidean h_4(O)", (1,1,1,1)), ("Lorentzian h_{1,3}(O)", (1,-1,-1,-1))]:
        A = make_h4_mat(sigs, {(0,1): e1, (1,2): e2, (2,3): e4})
        B = make_h4_mat(sigs, {(0,0): e0, (1,1): oct_scale(sp.Integer(2), e0), (0,3): e0})
        A2 = mat_jordan_4x4(A, A)
        lhs = mat_jordan_4x4(mat_jordan_4x4(A2, B), A)
        rhs = mat_jordan_4x4(A2, mat_jordan_4x4(B, A))
        diff = [[oct_sub(lhs[i][j], rhs[i][j]) for j in range(4)] for i in range(4)]
        nonzero = [(i, j, diff[i][j]) for i in range(4) for j in range(4) if any(v != 0 for v in diff[i][j])]
        assert len(nonzero) > 0, f"Jordan identity unexpectedly held for {name}!"
        i0, j0, v0 = nonzero[0]
        print(f"  [PASS] [NULL] {name} Jordan identity FAILS! {len(nonzero)} nonzero entries; e.g. ({i0+1},{j0+1}) = {v0}")


# ============================================================================
# CHECK 5: Integral E_8 Cayley-Coxeter Octonions O_Cay, Integral Albert Norms,
#          Rational F_4/Spin(9) Boosts, & Unconditional OH^2 Transcendence
# ============================================================================

def check_5_e8_cayley_and_transcendence():
    print("\n" + "="*76)
    print("CHECK 5: E_8 Cayley-Coxeter Octonions O_Cay & Unconditional OH^2 Transcendence")
    print("="*76)

    # 5a. Construct the 240 units of Coxeter's maximal order O_Cay for our exact Fano table!
    # Our 7 Fano lines in {1..7}:
    fano_lines = [
        {1,2,3}, {1,4,5}, {2,4,6}, {3,4,7}, {6,1,7}, {2,5,7}, {5,3,6}
    ]
    all_idx = {0,1,2,3,4,5,6,7}

    # First verify Kirmse's historical mistake ([NULL]): using {0} U L and complements is NOT closed!
    def build_240_units(quads):
        units = set()
        # 16 standard units (+-2*e_k in doubled integer coordinates, norm2 = 4)
        for k in range(8):
            for s in (-2, 2):
                v = [0]*8
                v[k] = s
                units.add(tuple(v))
        # 224 half-integer units (+-1 on 4 coords in doubled integer coords, norm2 = 4)
        for q in quads:
            ql = sorted(q)
            for mask in range(16):
                v = [0]*8
                for bit, idx in enumerate(ql):
                    v[idx] = 1 if (mask >> bit) & 1 else -1
                units.add(tuple(v))
        return units

    def oct_mul_doubled(x, y):
        # x, y are doubled-integer 8-tuples (representing x/2, y/2); returns (x/2)*(y/2) in doubled coords (div by 2)
        res = []
        for k in range(8):
            acc = 0
            for i, j, s in OCT_BY_OUT[k]:
                acc += s * x[i] * y[j]
            if acc % 2 != 0:
                return None  # Not half-integral!
            res.append(acc // 2)
        return tuple(res)

    kirmse_quads = [({0} | L) for L in fano_lines] + [(all_idx - ({0} | L)) for L in fano_lines]
    kirmse_units = build_240_units(kirmse_quads)
    assert len(kirmse_units) == 240
    # Find explicit Kirmse closure failure!
    u_a = (1, 1, 1, 1, 0, 0, 0, 0)  # 1/2(1+e1+e2+e3)
    u_b = (1, 1, 0, 0, 1, 1, 0, 0)  # 1/2(1+e1+e4+e5)
    p_ab = oct_mul_doubled(u_a, u_b)
    assert p_ab == (0, 1, 1, 0, 0, 1, 0, 1) and (p_ab not in kirmse_units)
    # And multiplying u_a * (u_b * u_c) or p_ab * u_a produces quarter-integers!
    u_c = (1, 0, 1, 0, 1, 0, 1, 0)  # 1/2(1+e2+e4+e6)
    assert oct_mul_doubled(p_ab, u_c) is None
    print("  [PASS] [NULL] Kirmse 1924 naive 14-quadruple set fails closure: 1/2(1+e1+e2+e3)*1/2(1+e1+e4+e5) = 1/2(e1+e2+e5+e7) not in set (and * 1/2(1+e2+e4+e6) has quarter-integers)!")

    # Coxeter 1946 fix: swap index 0 with e_m (e.g. m = 7) in the 14 Kirmse quadruples!
    def swap_quad(q, m):
        out = set()
        for x in q:
            if x == 0:
                out.add(m)
            elif x == m:
                out.add(0)
            else:
                out.add(x)
        return out

    coxeter_quads = [swap_quad(q, 7) for q in kirmse_quads]
    e8_units = build_240_units(coxeter_quads)
    assert len(e8_units) == 240
    # Exhaustively verify ALL 240 x 240 = 57,600 products stay inside e8_units!
    e8_list = sorted(e8_units)
    for x in e8_list:
        for y in e8_list:
            p = oct_mul_doubled(x, y)
            assert p in e8_units, f"Closure failed on {x} * {y} = {p}"
    print("  [PASS] Exhaustive 57,600/57,600 product check: Coxeter E_8 Cayley units (240 units) form a closed Moufang loop!")

    # Verify E_8 lattice Gram matrix (scaled by sqrt(2), so <x, y>_{E8} = 2 * (x/2 . y/2) = (x . y)/2)
    # Construct explicit Z-basis of O_Cay from 8 units generating all 240 units:
    # Take the 4 standard + 4 half-integer basis elements forming an E_8 simple root system or Z-basis!
    # In doubled coords, O_Cay is generated over Z by:
    # 2*e0..2*e7 plus 4 generators of the extended Hamming [8,4,4] code (swapped 0<->7).
    # Let's take an explicit 8-element Z-basis from the shifted Hamming code:
    # Check basis: 4 codewords of weight 4 + 4 standard basis vectors -> compute Gram det!
    # The shifted Fano lines containing 0 are those originally containing 7:
    # {3,4,7}->{3,4,0}, {6,1,7}->{6,1,0}, {2,5,7}->{2,5,0}, plus {1,2,3} (no 7) -> {0,1,2,3} becomes {7,1,2,3}.
    # Codewords of the swapped [8,4,4] code:
    # c1 = (1,0,0,1,1,0,0,0)  [0,3,4,7->3,4,0? Wait: original {0,3,4,7} swapped 0<->7 is STILL {0,3,4,7}!]
    # Let's read off the 14 coxeter_quads directly and pick 8 vectors spanning the Z-lattice!
    basis_doubled = [
        (2, 0, 0, 0, 0, 0, 0, 0),
        (0, 2, 0, 0, 0, 0, 0, 0),
        (0, 0, 2, 0, 0, 0, 0, 0),
        (0, 0, 0, 2, 0, 0, 0, 0),
        (1, 0, 0, 1, 1, 0, 0, 1),  # {0,3,4,7}
        (1, 1, 0, 0, 0, 0, 1, 1),  # {0,1,6,7}
        (1, 0, 1, 0, 0, 1, 0, 1),  # {0,2,5,7}
        (0, 1, 1, 1, 0, 0, 0, 1),  # {1,2,3,7}
    ]
    for b in basis_doubled:
        assert b in e8_units, f"Basis vector {b} not in e8_units!"
    # Check Gram matrix G_ij = <b_i, b_j>_{E8} = (b_i . b_j) / 2 is integral, even diagonal, det = 1!
    G_E8 = sp.Matrix([[sp.Rational(sum(basis_doubled[i][k]*basis_doubled[j][k] for k in range(8)), 2) for j in range(8)] for i in range(8)])
    assert G_E8.det() == 1, f"Expected det(G_E8) = 1, got {G_E8.det()}"
    assert all(G_E8[i, j].q == 1 for i in range(8) for j in range(8)), "G_E8 must be integral!"
    assert all(int(G_E8[i, i]) == 2 for i in range(8)), "G_E8 diagonal must be 2!"
    # Verify EVERY one of the 240 units is an integer linear combination of basis_doubled!
    B_mat = sp.Matrix([[sp.Rational(basis_doubled[j][i], 2) for j in range(8)] for i in range(8)])
    B_inv = B_mat.inv()
    for u in e8_list:
        vec = sp.Matrix([sp.Rational(c, 2) for c in u])
        coords = B_inv * vec
        assert all(c.q == 1 for c in coords), f"Unit {u} not in Z-span of basis!"
    print("  [PASS] Exact SymPy: sqrt(2)*O_Cay has even unimodular E_8 Gram matrix (det = 1, diag = 2, all 240 units in Z-span)!")

    # 5b. Integral Albert Jordan algebra h_{1,2}(O_Cay): exact integer tr, S, det_Fr on non-associative E_8 triples!
    # Pick 3 half-integer E_8 units with genuinely non-zero associator!
    u_e8_d = (1, 0, 0, 1, 1, 0, 0, 1)   # 1/2(1 + e3 + e4 + e7)
    v_e8_d = (1, 1, 0, 0, 0, 0, 1, 1)   # 1/2(1 + e1 + e6 + e7)
    w_e8_d = (1, 0, 1, 0, 0, 1, 0, -1)  # 1/2(1 + e2 + e5 - e7)
    assert u_e8_d in e8_units and v_e8_d in e8_units and w_e8_d in e8_units
    u_e8 = [sp.Rational(c, 2) for c in u_e8_d]
    v_e8 = [sp.Rational(c, 2) for c in v_e8_d]
    w_e8 = [sp.Rational(c, 2) for c in w_e8_d]
    assoc_e8 = oct_assoc(u_e8, v_e8, w_e8)
    assert any(c != 0 for c in assoc_e8), f"Associator vanished: {assoc_e8}"
    X_e8 = alb_pack(sp.Integer(5), sp.Integer(-3), sp.Integer(2), u_e8, v_e8, w_e8)
    tr_e8, S_e8, det_e8 = alb_tr(X_e8), alb_S(X_e8), alb_det(X_e8)
    assert tr_e8.q == 1 and S_e8.q == 1 and det_e8.q == 1
    # Also verify non-unit integral elements in O_Cay (sums of E_8 units)
    u_e8_2 = oct_add(u_e8, oct_scale(sp.Integer(2), w_e8))
    v_e8_2 = oct_sub(v_e8, u_e8)
    w_e8_2 = oct_add(w_e8, v_e8)
    X_e8_2 = alb_pack(sp.Integer(7), sp.Integer(4), sp.Integer(-5), u_e8_2, v_e8_2, w_e8_2)
    det_e8_2 = alb_det(X_e8_2)
    assert det_e8_2.q == 1
    print(f"  [PASS] Exact SymPy: Integral h_{{1,2}}(O_Cay) norms in Z: det_Fr(X_e8) = {det_e8}, det_Fr(X_e8_2) = {det_e8_2} (|[u,v,w]|^2 = {oct_norm2(assoc_e8)})")

    # 5c. Exact Rational F_4^{(-20)}(Q) transvections & Spin(9, Q) holonomy matrices from E_8 boosts!
    # Take A_e8 = (3/5 * u_e8, 0) -> |A|^2 = 9/25, gamma_A = 5/4 in Q!
    # Take B_e8 = (0, 3/5 * v_e8) -> |B|^2 = 9/25, gamma_B = 5/4 in Q!
    # Because A_e8 and B_e8 are in orthogonal O-coordinates, gamma_{A+B} = gamma_A * gamma_B = 25/16 in Q!
    A_e8 = (oct_scale(sp.Rational(3, 5), u_e8), oct_zero(sp.Integer(0)))
    B_e8 = (oct_zero(sp.Integer(0)), oct_scale(sp.Rational(3, 5), v_e8))
    gA = sp.Rational(5, 4)
    gB = sp.Rational(5, 4)
    gAB = sp.Rational(25, 16)
    TA_e8 = alb_transvection_matrix(A_e8[0], A_e8[1], is_mp=False, gamma=gA)
    G16_e8 = gyro_aut_matrix_16(A_e8, B_e8, is_mp=False, gammaA=gA, gammaB=gB, gammaAB=gAB)
    assert all(isinstance(TA_e8[i, j], sp.Rational) for i in range(27) for j in range(27))
    assert all(isinstance(G16_e8[i, j], sp.Rational) for i in range(16) for j in range(16))
    assert G16_e8.T * G16_e8 == sp.eye(16)
    assert G16_e8.det() == 1
    # Check non-triviality & exact isoclinic Spin(9, Q) minimal polynomial (t^2 - 80/41 t + 1) of G16_e8!
    assert G16_e8 != sp.eye(16)
    tr_G16_e8 = G16_e8.trace()
    assert tr_G16_e8 == sp.Rational(640, 41)
    assert G16_e8 * G16_e8 - sp.Rational(80, 41) * G16_e8 + sp.eye(16) == sp.zeros(16, 16)
    print(f"  [PASS] Exact SymPy: E_8 boost T(A_e8) in F_4^{{(-20)}}(Q) & isoclinic gyr[A_e8, B_e8] in Spin(9, Q) (det=+1, tr=640/41, minpoly t^2 - 80/41 t + 1)")

    # 5d. Exact OH^2 Hyperbolic Distance Law & Unconditional Transcendence Certifications (135 dps)
    # Verify cosh^2(d(A, B)) == tr(P(A) o P(B)) == 1 / (1 - |(-A) (+) B|^2) on non-associative E_8 pair!
    A_e8_mp = (oct_to_mp(oct_scale(sp.Rational(3, 5), u_e8)), oct_to_mp(oct_scale(sp.Rational(1, 5), w_e8)))
    B_e8_mp = (oct_to_mp(oct_scale(sp.Rational(2, 5), v_e8)), oct_to_mp(oct_scale(sp.Rational(3, 5), u_e8)))
    tau_tr = alb_tr_pair(alb_P(*A_e8_mp), alb_P(*B_e8_mp))
    diff_AB = gyro_add(ball_neg(A_e8_mp), B_e8_mp)
    tau_gyro = mp.mpf(1) / (mp.mpf(1) - ball_norm2(diff_AB))
    err_dist_law = abs(tau_tr - tau_gyro)
    assert err_dist_law < mp.mpf('1e-132')
    d_e8 = mp.acosh(mp.sqrt(tau_tr))
    # Exact algebraic value of tau_tr in SymPy:
    tau_e8_exact = alb_tr_pair(alb_P(oct_scale(sp.Rational(3, 5), u_e8), oct_scale(sp.Rational(1, 5), w_e8)),
                               alb_P(oct_scale(sp.Rational(2, 5), v_e8), oct_scale(sp.Rational(3, 5), u_e8)))
    assert tau_e8_exact == sp.Rational(26, 9)
    alpha_e8_sq = (mp.mpf(43) + mp.mpf(2)*mp.sqrt(mp.mpf(442))) / mp.mpf(9)
    assert abs(d_e8 - mp.mpf('0.5')*mp.log(alpha_e8_sq)) < mp.mpf('1e-133')
    print(f"  [PASS] 135-dps: cosh^2(d) == tr(P(A)oP(B)) == (1-|(-A)(+)B|^2)^-1 (err = {mp.nstr(err_dist_law, 4)})")
    print(f"  [INFO] Non-associative E_8 pair: tau = 26/9, d_OH2 = 1/2 ln((43+2sqrt(442))/9) = {mp.nstr(d_e8, 45)}")

    # 5e. Exact K=-4 vs K=-1 Pythagorean Distance Comparison at r = 1/2
    r_half = mp.mpf('0.5')
    rho_half = mp.atanh(r_half)
    P_A = (oct_basis(0, r_half, mp.mpf(0)), oct_zero(mp.mpf(0)))
    P_line = (oct_basis(1, r_half, mp.mpf(0)), oct_zero(mp.mpf(0)))
    P_real = (oct_zero(mp.mpf(0)), oct_basis(0, r_half, mp.mpf(0)))

    tau_line = alb_tr_pair(alb_P(*P_A), alb_P(*P_line))
    tau_real = alb_tr_pair(alb_P(*P_A), alb_P(*P_real))
    d_line = mp.acosh(mp.sqrt(tau_line))
    d_real = mp.acosh(mp.sqrt(tau_real))
    # Verify exact Pythagorean identities:
    # cosh(2 d_line) == cosh^2(2 rho) AND cosh(d_real) == cosh^2(rho)
    err_pyth_line = abs(mp.cosh(2*d_line) - mp.cosh(2*rho_half)**2)
    err_pyth_real = abs(mp.cosh(d_real) - mp.cosh(rho_half)**2)
    # Verify exact algebraic logarithms:
    # d_real(1/2) = ln((4 + sqrt(7))/3)
    # d_line(1/2) = 1/2 ln((25 + 4*sqrt(34))/9)
    alpha_real = (mp.mpf(4) + mp.sqrt(mp.mpf(7))) / mp.mpf(3)
    alpha_line_sq = (mp.mpf(25) + mp.mpf(4)*mp.sqrt(mp.mpf(34))) / mp.mpf(9)
    err_alg_real = abs(d_real - mp.log(alpha_real))
    err_alg_line = abs(d_line - mp.mpf('0.5') * mp.log(alpha_line_sq))
    assert max(err_pyth_line, err_pyth_real, err_alg_real, err_alg_line) < mp.mpf('1e-132')
    # Verify exact 4:1 excess ratio at small rho = 1e-20
    rho_s = mp.mpf('1e-20')
    d_line_s = mp.mpf('0.5') * mp.acosh(mp.cosh(2*rho_s)**2)
    d_real_s = mp.acosh(mp.cosh(rho_s)**2)
    exc_line = (d_line_s - mp.sqrt(2)*rho_s) / (rho_s**3)
    exc_real = (d_real_s - mp.sqrt(2)*rho_s) / (rho_s**3)
    exc_ratio = exc_line / exc_real
    assert abs(exc_ratio - mp.mpf(4)) < mp.mpf('1e-38')
    print(f"  [PASS] 135-dps: K=-4 vs K=-1 Pythagorean laws certified (err <= {mp.nstr(max(err_pyth_line, err_pyth_real), 4)})")
    print(f"  [PASS] 135-dps: rho^3 hyperbolic excess ratio = {mp.nstr(exc_ratio, 12)} (exact 4:1!)")
    print(f"  [INFO] d_real(1/2) = ln((4+sqrt(7))/3)      = {mp.nstr(d_real, 45)}")
    print(f"  [INFO] d_line(1/2) = 1/2 ln((25+4sqrt34)/9) = {mp.nstr(d_line, 45)}")
    print(f"  [INFO] Ratio d_line(1/2) / d_real(1/2)      = {mp.nstr(d_line / d_real, 45)}")


def main():
    t0 = time.time()
    print("Octonionic 16D Cayley Plane OH^2 = F_4^{(-20)} / Spin(9) Verification Suite")
    print(f"mpmath precision = {mp.mp.dps} dps")
    check_1_octonions_and_albert()
    check_2_f4_transvections_and_gyrogroup()
    check_3_curvature_and_lie_dims()
    check_4_dimensional_ceiling_null()
    check_5_e8_cayley_and_transcendence()
    dt = time.time() - t0
    print("\n" + "="*76)
    print(f"ALL 5/5 CHECKS PASSED, 0 FAILED in {dt:.2f}s (exit code 0)")
    print("="*76)

if __name__ == "__main__":
    main()
