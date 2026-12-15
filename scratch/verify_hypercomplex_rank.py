"""
Unified numerical verification for theorems/hypercomplex_rank.md.
Checks:
  Part I   : Dual numbers D = R[eps]/(eps^2) in Construction A, elliptic pencil, (s,q) surface & Lax/zero-curvature.
  Part II  : Quaternionic twists (S^3 medial quasigroups, S^2 half-inverses, SU(2) Berry/holonomy),
             quaternionic Construction A (real & quaternionic rank, exact 4D Jacobians, Log-Euclidean/BCH, 2[q]2=4),
             quaternionic s=-1 affine law & homographic non-associativity on H.
  Part III : Octonions O (Cayley-Dickson), S^7 mediality, exact 8D Jacobians (real & octonionic rank),
             Artin threshold, Strip-2 power-law associator defect on S^4 subset S^7,
             octonionic rank slice-breaking, and universal 2[q]2=4 invariance.
"""
import math
import numpy as np
from scipy.special import lambertw

np.random.seed(20261212)

# =============================================================================
# PART I: DUAL NUMBERS D = R[eps]/(eps^2)
# =============================================================================
print("=" * 72)
print("PART I: DUAL NUMBERS D = R[eps]/(eps^2)")
print("=" * 72)

class Dual:
    __slots__ = ("r", "d")
    def __init__(self, r, d=0.0):
        self.r = float(r)
        self.d = float(d)
    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.r + o.r, self.d + o.d)
    def __radd__(self, o): return self + o
    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.r - o.r, self.d - o.d)
    def __rsub__(self, o): return Dual(o) - self
    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.r * o.r, self.r * o.d + self.d * o.r)
    def __rmul__(self, o): return self * o
    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.r / o.r, (self.d * o.r - self.r * o.d) / (o.r * o.r))
    def log(self):
        return Dual(math.log(self.r), self.d / self.r)
    def norm_diff(self, o):
        return max(abs(self.r - o.r), abs(self.d - o.d))

def phi_real(q, x):
    return (1.0 - q) * x + q * math.log(x)

def phi_real_p(q, x):
    return (1.0 - q) + q / x

def phi_real_inv(q, y):
    alpha = (1.0 - q) / q
    return float(np.real(lambertw(alpha * np.exp(y / q)) / alpha))

def phi_dual(q: Dual, x: Dual) -> Dual:
    return (Dual(1.0) - q) * x + q * x.log()

def phi_dual_inv(q: Dual, y: Dual) -> Dual:
    x0 = phi_real_inv(q.r, y.r)
    u0 = math.log(x0) - x0
    x1 = (y.d - q.d * u0) / phi_real_p(q.r, x0)
    return Dual(x0, x1)

def A_dual(q: Dual, a: Dual, b: Dual) -> Dual:
    return phi_dual_inv(q, phi_dual(q, a) + phi_dual(q, b))

def M_dual(q: Dual, a: Dual, b: Dual) -> Dual:
    return phi_dual_inv(q, b * phi_dual(q, a))

# 1. Bijection & group/module laws
max_inv_err = 0.0
max_assoc_err = 0.0
max_comm_err = 0.0
max_mod_err = 0.0
for _ in range(25):
    q = Dual(np.random.uniform(0.1, 0.9), np.random.uniform(-2, 2))
    a = Dual(np.random.uniform(0.3, 4.0), np.random.uniform(-2, 2))
    b = Dual(np.random.uniform(0.3, 4.0), np.random.uniform(-2, 2))
    c = Dual(np.random.uniform(0.3, 4.0), np.random.uniform(-2, 2))
    t1 = Dual(np.random.uniform(-2, 2), np.random.uniform(-2, 2))
    t2 = Dual(np.random.uniform(-2, 2), np.random.uniform(-2, 2))
    max_inv_err = max(max_inv_err, phi_dual_inv(q, phi_dual(q, a)).norm_diff(a))
    max_assoc_err = max(max_assoc_err, A_dual(q, A_dual(q, a, b), c).norm_diff(A_dual(q, a, A_dual(q, b, c))))
    max_comm_err = max(max_comm_err, A_dual(q, a, b).norm_diff(A_dual(q, b, a)))
    max_mod_err = max(max_mod_err, M_dual(q, M_dual(q, a, t1), t2).norm_diff(M_dual(q, a, t1 * t2)))
    max_mod_err = max(max_mod_err, M_dual(q, A_dual(q, a, b), t1).norm_diff(A_dual(q, M_dual(q, a, t1), M_dual(q, b, t1))))
print(f"[Dual] Inv err: {max_inv_err:.2e} | Assoc: {max_assoc_err:.2e} | Comm: {max_comm_err:.2e} | D-module: {max_mod_err:.2e}")

# 2. Moving dual identity e_q
q0, q1 = 0.37, 1.4
qd = Dual(q0, q1)
e_dual = phi_dual_inv(qd, Dual(0.0))
e0 = phi_real_inv(q0, 0.0)
e1_formula = q1 * (e0 * e0) / (q0 * ((1.0 - q0) * e0 + q0))
print(f"[Dual] Moving identity e_q dual part err: {abs(e_dual.d - e1_formula):.2e}")

# 3. Exact jet evaluation vs finite differences & degeneracy loci L1, L2
h = 1e-7
for (a, b, tag) in [(2.0, 2.0, "L1 cap L2"), (3.0, 1.5, "L1"), (2.5, 3.7, "generic")]:
    res = A_dual(qd, Dual(a), Dual(b))
    fd = q1 * (phi_real_inv(q0 + h, phi_real(q0 + h, a) + phi_real(q0 + h, b))
               - phi_real_inv(q0 - h, phi_real(q0 - h, a) + phi_real(q0 - h, b))) / (2 * h)
    closed = q1 * (res.r - (a + b)) / (q0 * phi_real_p(q0, res.r))
    print(f"[Dual Strip 1 ({tag:9s})] dual={res.d:+.3e} | vs FD err={abs(res.d - fd):.2e} | vs closed err={abs(res.d - closed):.2e}")

for (a, b, tag) in [(2.0, 2.0, "L2 upper"), (4.0, 0.5, "L2 lower"), (3.2, 1.0, "L2 line b=1"), (2.5, 1.7, "generic")]:
    res = M_dual(qd, Dual(a), Dual(b))
    fd = q1 * (phi_real_inv(q0 + h, b * phi_real(q0 + h, a))
               - phi_real_inv(q0 - h, b * phi_real(q0 - h, a))) / (2 * h)
    closed = q1 * (res.r - a * b) / (q0 * phi_real_p(q0, res.r))
    print(f"[Dual Strip 2 ({tag:11s})] dual={res.d:+.3e} | vs FD err={abs(res.d - fd):.2e} | vs closed err={abs(res.d - closed):.2e}")

# 4. (s, q) surface dual lift, s->0 limit, Lax equations & zero-curvature identity
def phi_sq_p(s, q, x):
    if abs(s) < 1e-12:
        return x ** (-q)
    return ((1.0 - q) + q * (x ** (-s))) ** (1.0 / s)

def phi_sq(s, q, x):
    # Numerical integral from 1 to x via Gauss-Legendre (32 pts)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    t = 0.5 * (x - 1.0) * nodes + 0.5 * (x + 1.0)
    vals = np.array([phi_sq_p(s, q, ti) for ti in t])
    return 0.5 * (x - 1.0) * float(np.dot(weights, vals))

# Check s -> 0 limit of d_s ln Phi'_{s,q}(x) = +1/2 q(1-q) (ln x)^2
q_test, x_test = 0.42, 2.7
eps_s = 1e-4
ds_ln_num = (math.log(phi_sq_p(eps_s, q_test, x_test)) - math.log(phi_sq_p(-eps_s, q_test, x_test))) / (2 * eps_s)
ds_ln_exact = 0.5 * q_test * (1.0 - q_test) * (math.log(x_test) ** 2)
print(f"[(s,q) surface] d_s ln Phi'|_{{s=0}} err: {abs(ds_ln_num - ds_ln_exact):.2e}")

# Check Lax equations d_q V = [Z^(q), V], d_s V = [Z^(s), V] and zero-curvature d_q Z^(s) - d_s Z^(q) + [Z^(s), Z^(q)] = 0
s0, q0_sq, x0 = 0.65, 0.38, 2.3
dh = 1e-6
def V_sq(s, q, x): return 1.0 / phi_sq_p(s, q, x)
def Zq_sq(s, q, x):
    uq = (phi_sq(s, q + dh, x) - phi_sq(s, q - dh, x)) / (2 * dh)
    return uq / phi_sq_p(s, q, x)
def Zs_sq(s, q, x):
    us = (phi_sq(s + dh, q, x) - phi_sq(s - dh, q, x)) / (2 * dh)
    return us / phi_sq_p(s, q, x)
def bracket(f_fn, g_fn, x):
    fp = (f_fn(x + dh) - f_fn(x - dh)) / (2 * dh)
    gp = (g_fn(x + dh) - g_fn(x - dh)) / (2 * dh)
    return f_fn(x) * gp - fp * g_fn(x)

dq_V = (V_sq(s0, q0_sq + dh, x0) - V_sq(s0, q0_sq - dh, x0)) / (2 * dh)
lax_q = bracket(lambda x: Zq_sq(s0, q0_sq, x), lambda x: V_sq(s0, q0_sq, x), x0)
ds_V = (V_sq(s0 + dh, q0_sq, x0) - V_sq(s0 - dh, q0_sq, x0)) / (2 * dh)
lax_s = bracket(lambda x: Zs_sq(s0, q0_sq, x), lambda x: V_sq(s0, q0_sq, x), x0)

dq_Zs = (Zs_sq(s0, q0_sq + dh, x0) - Zs_sq(s0, q0_sq - dh, x0)) / (2 * dh)
ds_Zq = (Zq_sq(s0 + dh, q0_sq, x0) - Zq_sq(s0 - dh, q0_sq, x0)) / (2 * dh)
br_Zs_Zq = bracket(lambda x: Zs_sq(s0, q0_sq, x), lambda x: Zq_sq(s0, q0_sq, x), x0)
zc_err = abs(dq_Zs - ds_Zq + br_Zs_Zq)
print(f"[(s,q) Lax] d_q V - [Z^q, V]: {abs(dq_V - lax_q):.2e} | d_s V - [Z^s, V]: {abs(ds_V - lax_s):.2e} | Zero-curv: {zc_err:.2e}")

# 5. Dual Elliptic Pencil on equianharmonic/lemniscatic-style rhombic lattice Lambda = 2Z + (1+iT)Z, T = 0.4 (< 1/sqrt(3))
# Compute Weierstrass zeta and wp by direct Eisenstein lattice sum (fast & accurate for verification)
T_lat = 0.4
# Generate lattice points m*2 + n*(1 + i*T) in a box
lat_pts = []
for m in range(-18, 19):
    for n in range(-36, 37):
        if m == 0 and n == 0:
            continue
        lat_pts.append(2.0 * m + n * (1.0 + 1j * T_lat))
lat_arr = np.array(lat_pts, dtype=np.complex128)
inv_lat = 1.0 / lat_arr
inv_lat2 = inv_lat ** 2

def wp_ell(u):
    return float(np.real(1.0 / (u * u) + np.sum(1.0 / ((u - lat_arr) ** 2) - inv_lat2)))

def zeta_ell(u):
    return float(np.real(1.0 / u + np.sum(1.0 / (u - lat_arr) + inv_lat + u * inv_lat2)))

def phi_ell(s, u):
    return (1.0 - s) * u - s * zeta_ell(u)

def phi_ell_p(s, u):
    return (1.0 - s) + s * wp_ell(u)

def phi_ell_inv(s, y, u_init=0.7):
    u = u_init
    for _ in range(30):
        f = phi_ell(s, u) - y
        fp = phi_ell_p(s, u)
        du = f / fp
        u = max(1e-4, min(1.9999, u - du))
        if abs(du) < 1e-13:
            break
    return u

e_min = wp_ell(1.0)
s_ell0, s_ell1 = 0.25, 1.3  # alpha = 3 > -e_min
a_ell, b_ell = 0.45, 0.72
y0_ell = phi_ell_inv(s_ell0, phi_ell(s_ell0, a_ell) + phi_ell(s_ell0, b_ell))
# Dual part formula: s1 * (y0 - (a+b)) / (s0 * D_{s0}(y0))
dual_ell_formula = s_ell1 * (y0_ell - (a_ell + b_ell)) / (s_ell0 * phi_ell_p(s_ell0, y0_ell))
h_ell = 1e-6
y_p = phi_ell_inv(s_ell0 + h_ell, phi_ell(s_ell0 + h_ell, a_ell) + phi_ell(s_ell0 + h_ell, b_ell), y0_ell)
y_m = phi_ell_inv(s_ell0 - h_ell, phi_ell(s_ell0 - h_ell, a_ell) + phi_ell(s_ell0 - h_ell, b_ell), y0_ell)
dual_ell_fd = s_ell1 * (y_p - y_m) / (2 * h_ell)
print(f"[Dual Elliptic] e_min={e_min:.4f} | A_s={y0_ell:.6f} | dual formula vs FD err: {abs(dual_ell_formula - dual_ell_fd):.2e}")

# =============================================================================
# PART II: QUATERNIONS H
# =============================================================================
print("\n" + "=" * 72)
print("PART II: QUATERNIONS H (S^3 TWISTS, HOLONOMY, CONSTRUCTION A, PSL_2(H))")
print("=" * 72)

def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qconj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qinv(a):
    return qconj(a) / np.dot(a, a)

def qnorm(a):
    return float(np.linalg.norm(a))

def qlog(x):
    r = qnorm(x)
    v = x[1:]
    vn = float(np.linalg.norm(v))
    if vn < 1e-14:
        return np.array([math.log(r), 0.0, 0.0, 0.0])
    theta = math.acos(max(-1.0, min(1.0, x[0] / r)))
    return np.concatenate(([math.log(r)], (theta / vn) * v))

def qexp(w):
    w0 = w[0]
    v = w[1:]
    vn = float(np.linalg.norm(v))
    e0 = math.exp(w0)
    if vn < 1e-14:
        return np.array([e0, 0.0, 0.0, 0.0])
    return e0 * np.concatenate(([math.cos(vn)], (math.sin(vn) / vn) * v))

# 1. Mediality of star_zeta on H & orthogonal half-inverses
max_med_H = 0.0
for _ in range(20):
    z, u, v, w, t = [np.random.randn(4) for _ in range(5)]
    lhs = (u + qmul(z, v)) + qmul(z, w + qmul(z, t))
    rhs = (u + qmul(z, w)) + qmul(z, v + qmul(z, t))
    max_med_H = max(max_med_H, qnorm(lhs - rhs))
print(f"[H-Twist] Mediality error over 20 random quintuples: {max_med_H:.2e}")

# 2. SU(2) Berry / spherical-triangle holonomy on S^2
def geodesic_rot(na, nb):
    # g_{a->b} = (1 - nb*na) / sqrt(2*(1 + na.nb))
    num = np.array([1.0, 0.0, 0.0, 0.0]) - qmul(nb, na)
    den = math.sqrt(2.0 * (1.0 + float(np.dot(na[1:], nb[1:]))))
    return num / den

def solid_angle_oosterom(n1, n2, n3):
    # 3D unit vectors
    num = float(np.linalg.det(np.vstack([n1, n2, n3])))
    den = 1.0 + float(np.dot(n1, n2) + np.dot(n2, n3) + np.dot(n3, n1))
    return 2.0 * math.atan2(num, den)

max_hol_err = 0.0
# First test octant (i, j, k)
e1 = np.array([0., 1., 0., 0.])
e2 = np.array([0., 0., 1., 0.])
e3 = np.array([0., 0., 0., 1.])
H_oct = qmul(geodesic_rot(e3, e1), qmul(geodesic_rot(e2, e3), geodesic_rot(e1, e2)))
Omega_oct = solid_angle_oosterom(e1[1:], e2[1:], e3[1:])
H_oct_pred = math.cos(Omega_oct / 2.0) * np.array([1., 0., 0., 0.]) + math.sin(Omega_oct / 2.0) * e1
max_hol_err = max(max_hol_err, qnorm(H_oct - H_oct_pred))
print(f"[H-Holonomy] Octant Omega={Omega_oct:.6f} (pi/2={math.pi/2:.6f}) | H_oct={np.round(H_oct, 6)} | err={qnorm(H_oct - H_oct_pred):.2e}")

for _ in range(25):
    pts = [np.random.randn(3) for _ in range(3)]
    pts = [p / np.linalg.norm(p) for p in pts]
    if np.linalg.det(np.vstack(pts)) < 0:
        pts[1], pts[2] = pts[2], pts[1]
    n1, n2, n3 = [np.concatenate(([0.0], p)) for p in pts]
    H_tri = qmul(geodesic_rot(n3, n1), qmul(geodesic_rot(n2, n3), geodesic_rot(n1, n2)))
    Om = solid_angle_oosterom(pts[0], pts[1], pts[2])
    H_pred = math.cos(Om / 2.0) * np.array([1., 0., 0., 0.]) + math.sin(Om / 2.0) * n1
    max_hol_err = max(max_hol_err, qnorm(H_tri - H_pred))
print(f"[H-Holonomy] Max error over 25 random spherical triangles: {max_hol_err:.2e}")

# 3. Quaternionic Construction A: exact 4D Jacobian for real q AND quaternionic q (Left & Right)
def phi_H_L(q, x):
    one_m_q = np.array([1., 0., 0., 0.]) - q
    return qmul(one_m_q, x) + qmul(q, qlog(x))

def phi_H_R(q, x):
    one_m_q = np.array([1., 0., 0., 0.]) - q
    return qmul(x, one_m_q) + qmul(qlog(x), q)

def phi_H_mix(q, x):
    one_m_q = np.array([1., 0., 0., 0.]) - q
    return qmul(one_m_q, x) + qmul(qlog(x), q)

def num_jac(f, x, eps=1e-7):
    n = len(x)
    J = np.zeros((n, n))
    for j in range(n):
        dx = np.zeros(n); dx[j] = eps
        J[:, j] = (f(x + dx) - f(x - dx)) / (2.0 * eps)
    return J

def det_formula_H(q, x):
    r = qnorm(x)
    v = x[1:]
    vn = float(np.linalg.norm(v))
    if vn < 1e-12:
        w = (np.array([1., 0., 0., 0.]) - q) + q / r
        return qnorm(w) ** 4
    theta = math.acos(max(-1.0, min(1.0, x[0] / r)))
    nx = v / vn
    c = math.cos(theta) / r
    s = math.sin(theta) / r
    lam = theta / (r * math.sin(theta))
    q0 = q[0]
    q2 = float(np.dot(q, q))
    one_m_q2 = float(np.dot(np.array([1.,0.,0.,0.]) - q, np.array([1.,0.,0.,0.]) - q))
    qI_dot_nx = float(np.dot(q[1:], nx))
    R1 = one_m_q2 + (q0 - q2) * (c + lam) + qI_dot_nx * s + q2 * c * lam
    R2 = -qI_dot_nx * (lam - c) - (q0 - q2) * s - q2 * s * lam
    return R1 * R1 + R2 * R2

# Check real q
max_jerr_real = 0.0
for _ in range(15):
    qr = np.random.uniform(0.05, 0.95)
    q = np.array([qr, 0., 0., 0.])
    x = np.random.randn(4)
    if x[0] < 0 and np.linalg.norm(x[1:]) < 0.2:
        x[1] += 1.0
    det_num = np.linalg.det(num_jac(lambda z: phi_H_L(q, z), x))
    det_ex = det_formula_H(q, x)
    max_jerr_real = max(max_jerr_real, abs(det_num - det_ex) / max(1.0, abs(det_ex)))

# Check quaternionic q (both Left and Right)
max_jerr_qL = 0.0
max_jerr_qR = 0.0
for _ in range(15):
    q = np.random.randn(4) * 0.8 + np.array([0.4, 0., 0., 0.])
    x = np.random.randn(4)
    if x[0] < 0 and np.linalg.norm(x[1:]) < 0.2:
        x[1] += 1.0
    det_num_L = np.linalg.det(num_jac(lambda z: phi_H_L(q, z), x))
    det_num_R = np.linalg.det(num_jac(lambda z: phi_H_R(q, z), x))
    det_ex = det_formula_H(q, x)
    max_jerr_qL = max(max_jerr_qL, abs(det_num_L - det_ex) / max(1.0, abs(det_ex)))
    max_jerr_qR = max(max_jerr_qR, abs(det_num_R - det_ex) / max(1.0, abs(det_ex)))
print(f"[H-Jacobian] Real q rel err: {max_jerr_real:.2e} | Quat q (Left) rel err: {max_jerr_qL:.2e} | (Right) rel err: {max_jerr_qR:.2e}")

# 4. Log-Euclidean vs quaternionic product at q=1
a_h = np.array([1.2, 0.5, -0.3, 0.4])
b_h = np.array([0.8, -0.2, 0.7, 0.1])
log_euc = qexp(qlog(a_h) + qlog(b_h))
prod_ab = qmul(a_h, b_h)
prod_ba = qmul(b_h, a_h)
print(f"[H q=1 Log-Euc] |A_1(a,b) - ab| = {qnorm(log_euc - prod_ab):.6f} | |ab - ba| = {qnorm(prod_ab - prod_ba):.6f}")
# Commuting pair in same slice
b_comm = np.array([0.8, 0.5*1.5, -0.3*1.5, 0.4*1.5])
print(f"[H q=1 commuting] |A_1(a,b) - ab| = {qnorm(qexp(qlog(a_h) + qlog(b_comm)) - qmul(a_h, b_comm)):.2e}")

# 5. Newton solver for A_q^L, A_q^R, A_q^mix at quaternionic q & 2[q]2 = 4 check
def newton_inv(f, target, x0, tol=1e-13, max_iter=40):
    x = x0.copy()
    for _ in range(max_iter):
        res = f(x) - target
        if np.linalg.norm(res) < tol:
            return x, True
        J = num_jac(f, x)
        dx = np.linalg.solve(J, res)
        x = x - dx
        if np.linalg.norm(dx) < tol:
            return x, np.linalg.norm(f(x) - target) < 1e-10
    return x, np.linalg.norm(f(x) - target) < 1e-10

q_quat = np.array([0.35, 0.25, -0.15, 0.2])
a_q = np.array([1.5, 0.3, 0.4, -0.1])
b_q = np.array([1.2, -0.2, 0.1, 0.5])
wL = phi_H_L(q_quat, a_q) + phi_H_L(q_quat, b_q)
wR = phi_H_R(q_quat, a_q) + phi_H_R(q_quat, b_q)
wM = phi_H_mix(q_quat, a_q) + phi_H_mix(q_quat, b_q)
resL, okL = newton_inv(lambda z: phi_H_L(q_quat, z), wL, a_q + b_q)
resR, okR = newton_inv(lambda z: phi_H_R(q_quat, z), wR, a_q + b_q)
resM, okM = newton_inv(lambda z: phi_H_mix(q_quat, z), wM, a_q + b_q)
print(f"[H Quat-rank] converged=({okL},{okR},{okM}) | |A_q^L - A_q^R| = {qnorm(resL - resR):.6f} | |A_q^L - A_q^mix| = {qnorm(resL - resM):.6f}")

# Check 2[q]2 = 4 and L1/L2 for 20 random quaternions
max_22_H = 0.0
max_L1_H = 0.0
max_L2_H = 0.0
for _ in range(20):
    q = np.random.randn(4) * 1.5
    if qnorm(q - np.array([4.0/3.0, 0., 0., 0.])) < 0.1:
        q[1] += 0.5
    x2 = np.array([2., 0., 0., 0.])
    x4 = np.array([4., 0., 0., 0.])
    # Perturb initial guess away from 4 to verify genuine local inversion
    sol, ok = newton_inv(lambda z: phi_H_L(q, z), 2.0 * phi_H_L(q, x2), x4 + np.array([0.05, 0.02, -0.01, 0.03]))
    assert ok
    max_22_H = max(max_22_H, qnorm(sol - x4))
    # Also check (3, 1.5) -> 4.5 in L1, and (4, 0.5) -> 2 in L2
    max_L1_H = max(max_L1_H, qnorm(phi_H_L(q, np.array([3.,0.,0.,0.])) + phi_H_L(q, np.array([1.5,0.,0.,0.])) - phi_H_L(q, np.array([4.5,0.,0.,0.]))))
    max_L2_H = max(max_L2_H, qnorm(0.5 * phi_H_L(q, x4) - phi_H_L(q, x2)))
print(f"[H 2[q]2=4] Max err over 20 random q in H: 2[q]2-4={max_22_H:.2e} | L1={max_L1_H:.2e} | L2={max_L2_H:.2e}")

# 6. Quaternionic s=-1 affine law & homographic non-associativity
def aff_H(t, e, a, b):
    one = np.array([1., 0., 0., 0.])
    s1 = (one - t) + qmul(t, a)
    se = (one - t) + qmul(t, e)
    s2 = (one - t) + qmul(t, b)
    return qmul(qinv(t), qmul(qmul(s1, qinv(se)), s2) - (one - t))

t_h = np.array([0.4, 0.3, -0.2, 0.1])
e_h = qmul(4.0 * t_h, qinv(np.array([1.,0.,0.,0.]) + 3.0 * t_h))
a1, a2, a3 = [np.random.randn(4) + np.array([2.,0.,0.,0.]) for _ in range(3)]
aff_assoc = qnorm(aff_H(t_h, e_h, aff_H(t_h, e_h, a1, a2), a3) - aff_H(t_h, e_h, a1, aff_H(t_h, e_h, a2, a3)))
aff_comm = qnorm(aff_H(t_h, e_h, a1, a2) - aff_H(t_h, e_h, a2, a1))
aff_22 = qnorm(aff_H(t_h, e_h, np.array([2.,0.,0.,0.]), np.array([2.,0.,0.,0.])) - np.array([4.,0.,0.,0.]))
# Naive homographic F_{0,-1}(u,v) = (u+v)(1+uv)^{-1}
def homog_H(u, v):
    return qmul(u + v, qinv(np.array([1.,0.,0.,0.]) + qmul(u, v)))
u_h = np.array([0.2, 0.3, 0.1, 0.0])
v_h = np.array([-0.1, 0.0, 0.4, 0.2])
w_h = np.array([0.3, 0.1, 0.0, 0.5])
homog_assoc_def = qnorm(homog_H(homog_H(u_h, v_h), w_h) - homog_H(u_h, homog_H(v_h, w_h)))
# Genuine Mobius-conjugated law theta^{-1}(theta(u)*theta(v)) with theta(x) = (1+x)(1-x)^{-1}
def cayley_H(x):
    one = np.array([1.,0.,0.,0.])
    return qmul(one + x, qinv(one - x))
def cayley_H_inv(y):
    one = np.array([1.,0.,0.,0.])
    return qmul(y - one, qinv(y + one))
def mob_law_H(u, v):
    return cayley_H_inv(qmul(cayley_H(u), cayley_H(v)))
mob_assoc = qnorm(mob_law_H(mob_law_H(u_h, v_h), w_h) - mob_law_H(u_h, mob_law_H(v_h, w_h)))
print(f"[H s=-1 Aff_1(H)] Assoc err: {aff_assoc:.2e} | Non-comm: {aff_comm:.4f} | 2o2-4: {aff_22:.2e}")
print(f"[H Homographic F_{{0,-1}}] Assoc defect (generic): {homog_assoc_def:.6f} | Genuine Mobius-conj assoc err: {mob_assoc:.2e}")

# =============================================================================
# PART III: OCTONIONS O (CAYLEY-DICKSON), S^7, S^4 SUBSET S^7
# =============================================================================
print("\n" + "=" * 72)
print("PART III: OCTONIONS O (CAYLEY-DICKSON), S^7, S^4 SUBSET S^7")
print("=" * 72)

def omul(x, y):
    # Cayley-Dickson: (p, q)(r, s) = (pr - sbar*q, sp + q*rbar)
    p, q = x[:4], x[4:]
    r, s = y[:4], y[4:]
    first = qmul(p, r) - qmul(qconj(s), q)
    second = qmul(s, p) + qmul(q, qconj(r))
    return np.concatenate((first, second))

def oconj(x):
    out = -x.copy()
    out[0] = x[0]
    return out

def onorm(x):
    return float(np.linalg.norm(x))

def oassoc(x, y, z):
    return omul(omul(x, y), z) - omul(x, omul(y, z))

def olog(x):
    r = onorm(x)
    v = x[1:]
    vn = float(np.linalg.norm(v))
    if vn < 1e-14:
        out = np.zeros(8); out[0] = math.log(r); return out
    theta = math.acos(max(-1.0, min(1.0, x[0] / r)))
    return np.concatenate(([math.log(r)], (theta / vn) * v))

def oexp(w):
    w0 = w[0]
    v = w[1:]
    vn = float(np.linalg.norm(v))
    e0 = math.exp(w0)
    if vn < 1e-14:
        out = np.zeros(8); out[0] = e0; return out
    return e0 * np.concatenate(([math.cos(vn)], (math.sin(vn) / vn) * v))

# 1. Verify octonion axioms (norm-multiplicative, alternative, non-associative, mediality of star_zeta)
max_norm_err = 0.0
max_alt_err = 0.0
max_med_O = 0.0
for _ in range(20):
    x, y, z, u, v = [np.random.randn(8) for _ in range(5)]
    max_norm_err = max(max_norm_err, abs(onorm(omul(x, y)) - onorm(x) * onorm(y)))
    max_alt_err = max(max_alt_err, onorm(oassoc(x, x, y)), onorm(oassoc(y, x, x)), onorm(oassoc(x, y, x)))
    lhs = (u + omul(z, v)) + omul(z, x + omul(z, y))
    rhs = (u + omul(z, x)) + omul(z, v + omul(z, y))
    max_med_O = max(max_med_O, onorm(lhs - rhs))
E = np.eye(8)
print(f"[O-Axioms] Norm mult err: {max_norm_err:.2e} | Alt err: {max_alt_err:.2e} | Mediality of star_zeta: {max_med_O:.2e}")
print(f"[O-Associator] |[e1, e2, e4]| = {onorm(oassoc(E[1], E[2], E[4])):.6f} (exact=2.0), [e1,e2,e4] = {oassoc(E[1], E[2], E[4])}")

# 2. Exact 8D Jacobian determinant for real q AND octonionic rank q in O
def phi_O_L(q, x):
    one = np.zeros(8); one[0] = 1.0
    return omul(one - q, x) + omul(q, olog(x))

def phi_O_R(q, x):
    one = np.zeros(8); one[0] = 1.0
    return omul(x, one - q) + omul(olog(x), q)

def det_formula_O(q, x):
    r = onorm(x)
    v = x[1:]
    vn = float(np.linalg.norm(v))
    one = np.zeros(8); one[0] = 1.0
    if vn < 1e-12:
        return onorm((one - q) + q / r) ** 8
    theta = math.acos(max(-1.0, min(1.0, x[0] / r)))
    nx = v / vn
    c = math.cos(theta) / r
    s = math.sin(theta) / r
    lam = theta / (r * math.sin(theta))
    q0 = q[0]
    q2 = float(np.dot(q, q))
    one_m_q2 = float(np.dot(one - q, one - q))
    qI_dot_nx = float(np.dot(q[1:], nx))
    R1 = one_m_q2 + (q0 - q2) * (c + lam) + qI_dot_nx * s + q2 * c * lam
    R2 = -qI_dot_nx * (lam - c) - (q0 - q2) * s - q2 * s * lam
    perp_factor = onorm((one - q) + lam * q) ** 4
    return (R1 * R1 + R2 * R2) * perp_factor

max_jerr_O_real = 0.0
max_jerr_O_oct = 0.0
for _ in range(12):
    qr = np.zeros(8); qr[0] = np.random.uniform(0.1, 0.9)
    x = np.random.randn(8)
    if x[0] < 0 and np.linalg.norm(x[1:]) < 0.2:
        x[1] += 1.0
    det_num = np.linalg.det(num_jac(lambda z: phi_O_L(qr, z), x))
    det_ex = det_formula_O(qr, x)
    max_jerr_O_real = max(max_jerr_O_real, abs(det_num - det_ex) / max(1.0, abs(det_ex)))

    qo = np.random.randn(8) * 0.4 + np.array([0.45, 0., 0., 0., 0., 0., 0., 0.])
    det_num_o = np.linalg.det(num_jac(lambda z: phi_O_L(qo, z), x))
    det_ex_o = det_formula_O(qo, x)
    max_jerr_O_oct = max(max_jerr_O_oct, abs(det_num_o - det_ex_o) / max(1.0, abs(det_ex_o)))
print(f"[O-Jacobian 8D] Real q rel err: {max_jerr_O_real:.2e} | Octonionic q rel err: {max_jerr_O_oct:.2e}")

# 3. Real-rank Strip-1 associativity vs Strip-2 power-law failure on H vs S^4 subset S^7 subset O
# Equatorial S^4 through 1 spanned by {1, e1, e2, e3, e4} (dim Im = 4 > 3)
def rand_S4_O():
    v = np.zeros(8)
    v[:5] = np.random.randn(5)
    v[0] = abs(v[0]) + 0.5  # stay well away from negative real axis
    return v / onorm(v)

def rand_H_in_O():
    v = np.zeros(8)
    v[:4] = np.random.randn(4)
    v[0] = abs(v[0]) + 0.5
    return v / onorm(v)

def phi_O_real_inv(q_scalar, w):
    # Exact slice-wise inversion using Wright omega via complex lambertw!
    alpha = (1.0 - q_scalar) / q_scalar
    w0 = w[0]
    v = w[1:]
    vn = float(np.linalg.norm(v))
    if vn < 1e-14:
        out = np.zeros(8); out[0] = phi_real_inv(q_scalar, w0); return out
    # Solve (1-q)z + q log z = w0 + i*vn  <=>  alpha*z * exp(alpha*z) = alpha * exp((w0 + i*vn)/q)
    # Use Newton on 2D complex plane initialized from lambertw
    z_init = lambertw(alpha * np.exp((w0 + 1j * vn) / q_scalar)) / alpha
    z = complex(z_init)
    for _ in range(25):
        fz = (1.0 - q_scalar) * z + q_scalar * np.log(z) - (w0 + 1j * vn)
        fpz = (1.0 - q_scalar) + q_scalar / z
        dz = fz / fpz
        z -= dz
        if abs(dz) < 1e-14:
            break
    return np.concatenate(([z.real], (z.imag / vn) * v))

def A_O_real(q_s, a, b):
    q_vec = np.zeros(8); q_vec[0] = q_s
    return phi_O_real_inv(q_s, phi_O_L(q_vec, a) + phi_O_L(q_vec, b))

def M_O_real_L(q_s, a, b):
    q_vec = np.zeros(8); q_vec[0] = q_s
    return phi_O_real_inv(q_s, omul(b, phi_O_L(q_vec, a)))

q_r = 0.45
q_r_vec = np.zeros(8); q_r_vec[0] = q_r
# Check Strip-1 associativity on S^4 subset S^7
a_s4, b_s4, c_s4 = rand_S4_O(), rand_S4_O(), rand_S4_O()
s1_assoc_O = onorm(A_O_real(q_r, A_O_real(q_r, a_s4, b_s4), c_s4) - A_O_real(q_r, a_s4, A_O_real(q_r, b_s4, c_s4)))
print(f"[O Real-rank Strip 1] Assoc err on S^4 subset S^7: {s1_assoc_O:.2e}")

# Check Strip-2 power law on H vs S^4 subset S^7, plus exact scaling identity for Phi-defect!
a_h0, b_h0, c_h0 = rand_H_in_O(), 0.4 * rand_H_in_O(), 0.4 * rand_H_in_O()
s2_H_def = onorm(M_O_real_L(q_r, M_O_real_L(q_r, a_h0, b_h0), c_h0) - M_O_real_L(q_r, a_h0, omul(c_h0, b_h0)))

# Scale b, c moderately so b*Phi(a) and cb*Phi(a) stay cleanly away from slit Sigma_q
b_s4_s = 0.5 * b_s4
c_s4_s = 0.5 * c_s4
lhs_M = M_O_real_L(q_r, M_O_real_L(q_r, a_s4, b_s4_s), c_s4_s)
rhs_M = M_O_real_L(q_r, a_s4, omul(c_s4_s, b_s4_s))
s2_O_def = onorm(lhs_M - rhs_M)
phi_def_actual = phi_O_L(q_r_vec, rhs_M) - phi_O_L(q_r_vec, lhs_M)
r_a = onorm(a_s4)
theta_a = math.acos(a_s4[0] / r_a)
scale_pref = (1.0 - q_r) + q_r * theta_a / (r_a * math.sin(theta_a))
phi_def_pred = scale_pref * oassoc(c_s4_s, b_s4_s, a_s4)
print(f"[O Real-rank Strip 2] Defect on H: {s2_H_def:.2e} | Defect on S^4 subset S^7: {s2_O_def:.6f}")
print(f"[O Strip-2 Scaling ID] |Phi_q(M(a,cb)) - Phi_q(M(M(a,b),c)) - ((1-q)+q*theta/(r*sin theta))[c,b,a]| = {onorm(phi_def_actual - phi_def_pred):.2e}")

# 4. Octonionic rank q in O: slice-breaking, nonzero associator [q, a, b], and 2[q]2 = 4 invariance!
q_oct = np.array([0.4, 0.15, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0])  # uses e1, e4
a_oct = np.array([1.4, 0.0, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0])   # uses e2
b_oct = np.array([1.3, 0.0, 0.0, 0.25, 0.0, 0.2, 0.0, 0.0])  # uses e3, e5
wO_L = phi_O_L(q_oct, a_oct) + phi_O_L(q_oct, b_oct)
wO_R = phi_O_R(q_oct, a_oct) + phi_O_R(q_oct, b_oct)
resO_L, okO_L = newton_inv(lambda z: phi_O_L(q_oct, z), wO_L, a_oct + b_oct)
resO_R, okO_R = newton_inv(lambda z: phi_O_R(q_oct, z), wO_R, a_oct + b_oct)
print(f"[O Oct-rank] converged=({okO_L},{okO_R}) | |[q,a,b]|={onorm(oassoc(q_oct, a_oct, b_oct)):.6f} | |A_q^L - A_q^R|={onorm(resO_L - resO_R):.6f} | |[q,a,A_q^L]|={onorm(oassoc(q_oct, a_oct, resO_L)):.6f}")

# Check 2[q]2 = 4 for 20 random octonions (including S^4 subset S^7)
max_22_O = 0.0
max_22_S2_O = 0.0
x2_O = np.zeros(8); x2_O[0] = 2.0
x4_O = np.zeros(8); x4_O[0] = 4.0
for idx in range(20):
    if idx < 10:
        q = rand_S4_O() * 1.2
    else:
        q = np.random.randn(8) * 0.9
    if onorm(q - (4.0/3.0)*E[0]) < 0.15:
        q[4] += 0.5
    pert = np.array([0.04, 0.01, -0.02, 0.01, 0.02, -0.01, 0.01, -0.01])
    sol1, ok1 = newton_inv(lambda z: phi_O_L(q, z), 2.0 * phi_O_L(q, x2_O), x4_O + pert)
    sol2, ok2 = newton_inv(lambda z: phi_O_L(q, z), omul(x2_O, phi_O_L(q, x2_O)), x4_O - pert)
    assert ok1 and ok2
    max_22_O = max(max_22_O, onorm(sol1 - x4_O))
    max_22_S2_O = max(max_22_S2_O, onorm(sol2 - x4_O))
print(f"[O 2[q]2=4] Max err over 20 random q in O (incl S^4): Strip1={max_22_O:.2e} | Strip2={max_22_S2_O:.2e}")
print("\nALL CHECKS COMPLETED SUCCESSFULLY.")
