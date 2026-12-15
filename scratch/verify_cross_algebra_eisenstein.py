"""
Verification script for theorems/cross_algebra_eisenstein.md
Covers:
  Part I  : Complete Cross-Algebra Interaction Matrix (R_rank, A_carrier)
            across R, D, C, H, O (dual jets, L_1^H non-commuting 5D locus,
            biquaternions C x H ~ M_2(C), doubled X-ray branch points,
            Jordan-block singularities, bioctonions C x O, slice collapse,
            internal vs external (H,C) & (O,C), (O,H) non-associativity).
  Part II : Eisenstein numbers Z[omega] / Q(omega) across the framework
            (triadic cancellation, 2/sqrt(3) slit-radius advantage,
             Eisenstein unit ranks & D(2,2), j=0 elliptic Z_3 equivariance,
             s=-3 FGL Z_p-integrality, Hurwitz 24-unit & Octavian 240-unit E_8
             Eisenstein subrings and non-associative octonionic triadic triples).
"""

import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import math
import cmath
from fractions import Fraction
import numpy as np
from scipy.special import lambertw, wrightomega

rng = np.random.default_rng(20261212)
OMEGA = complex(-0.5, math.sqrt(3.0) / 2.0)
OMEGA2 = OMEGA * OMEGA


# ============================================================================
# Core Algebra Utilities: Quaternions (4D) and Octonions (8D)
# ============================================================================

def qmul(a, b):
    """Quaternion product on R^4 (or C^4)."""
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return np.array([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], dtype=np.result_type(a, b))

def qconj(a):
    r = a.copy()
    r[1:] = -r[1:]
    return r

def omul(a, b):
    """Cayley-Dickson octonion product on R^8 (or C^8): (p,q)(r,s) = (pr - s*q, sp + q r*)."""
    p, q = a[:4], a[4:]
    r, s = b[:4], b[4:]
    left = qmul(p, r) - qmul(qconj(s), q)
    right = qmul(s, p) + qmul(q, qconj(r))
    return np.concatenate([left, right])

def oconj(a):
    r = a.copy()
    r[1:] = -r[1:]
    return r

def assoc(a, b, c):
    return omul(omul(a, b), c) - omul(a, omul(b, c))

def norm_r(x):
    return float(np.linalg.norm(x))

def alog(x):
    """Principal log on A_- (works for R^4 or R^8)."""
    r = norm_r(x)
    x0 = float(x[0])
    v = x[1:]
    vn = float(np.linalg.norm(v))
    out = np.zeros_like(x, dtype=float)
    out[0] = math.log(r)
    if vn > 1e-15:
        theta = math.acos(max(-1.0, min(1.0, x0 / r)))
        out[1:] = (theta / vn) * v
    return out

def aexp(w):
    """Exponential on R^4 or R^8."""
    w0 = float(w[0])
    v = w[1:]
    vn = float(np.linalg.norm(v))
    e0 = math.exp(w0)
    out = np.zeros_like(w, dtype=float)
    if vn > 1e-15:
        out[0] = e0 * math.cos(vn)
        out[1:] = e0 * (math.sin(vn) / vn) * v
    else:
        out[0] = e0
        out[1:] = e0 * v
    return out

def phi_real_q(q, x):
    """Real-rank Phi_q on R^4 or R^8."""
    return (1.0 - q) * x + q * alog(x)

def phi_inv_real_q(q, w):
    r"""Exact slice-wise inverse of Phi_q on A \ Sigma_q^A via Wright omega."""
    if abs(q - 1.0) < 1e-15:
        return aexp(w)
    alpha = (1.0 - q) / q
    w0 = float(w[0])
    v = w[1:]
    vn = float(np.linalg.norm(v))
    z = complex(w0, vn)
    x_c = wrightomega(z / q + math.log(alpha)) / alpha
    out = np.zeros_like(w, dtype=float)
    out[0] = x_c.real
    if vn > 1e-15:
        out[1:] = (x_c.imag / vn) * v
    return out

def A_real_q(q, a, b):
    return phi_inv_real_q(q, phi_real_q(q, a) + phi_real_q(q, b))

def Dphi_inv_real_q(q, x0, w):
    """Exact closed-form (D Phi_q(x0))^{-1}[w] on R^4 or R^8."""
    r = norm_r(x0)
    v = x0[1:]
    vn = float(np.linalg.norm(v))
    if vn < 1e-13:
        return w / ((1.0 - q) + q / float(x0[0]))
    n = v / vn
    theta = math.acos(max(-1.0, min(1.0, float(x0[0]) / r)))
    # Decompose w into C_n and C_n^perp
    w0 = float(w[0])
    w_n = float(np.dot(w[1:], n))
    w_perp = w[1:] - w_n * n
    # On C_n: divide by complex derivative (1-q) + q/z
    z = complex(float(x0[0]), vn)
    dphi_c = (1.0 - q) + q / z
    par_c = complex(w0, w_n) / dphi_c
    # On C_n^perp: divide by (1-q) + q * theta / (r sin theta)
    lam = theta / vn
    trans_scale = (1.0 - q) + q * lam
    out = np.zeros_like(w, dtype=float)
    out[0] = par_c.real
    out[1:] = par_c.imag * n + w_perp / trans_scale
    return out

def phi_c(q, z):
    return (1.0 - q) * z + q * cmath.log(z)

def phi_c_prime(q, z):
    return (1.0 - q) + q / z


print("=" * 74)
print("PART I.1: DUAL RANK ON C, H, O AND QUATERNIONIC DEGENERACY LOCUS L_1^H")
print("=" * 74)

# 1. Verify exact block-diagonal inverse differential on H and O
max_dinv_h = 0.0
max_dinv_o = 0.0
eps_fd = 1e-7
for d, tag in [(4, "H"), (8, "O")]:
    err_max = 0.0
    for _ in range(15):
        q0 = rng.uniform(0.15, 0.9)
        x0 = rng.normal(size=d)
        x0[0] = abs(x0[0]) + 0.5
        w = rng.normal(size=d)
        h = Dphi_inv_real_q(q0, x0, w)
        # Forward FD directional derivative DPhi_q0(x0)[h]
        dphi_h = (phi_real_q(q0, x0 + eps_fd * h) - phi_real_q(q0, x0 - eps_fd * h)) / (2 * eps_fd)
        err_max = max(err_max, norm_r(dphi_h - w) / norm_r(w))
    if d == 4:
        max_dinv_h = err_max
    else:
        max_dinv_o = err_max
print(f"[CHECK I.1a] Exact (DPhi_q0)^-1 vs FD: H max rel err = {max_dinv_h:.2e}, O max rel err = {max_dinv_o:.2e}")
assert max_dinv_h < 1e-7 and max_dinv_o < 1e-7

# 2. Verify dual-rank jet A_{q0 + eps q1}^A(a,b) = y0 + eps q1 (1/q0)(DPhi_q0(y0))^-1[y0 - (a+b)]
max_jet_h = 0.0
max_jet_o = 0.0
for d in (4, 8):
    err_max = 0.0
    for _ in range(15):
        q0 = rng.uniform(0.2, 0.85)
        a = rng.normal(size=d) * 0.4; a[0] = abs(a[0]) + 1.2
        b = rng.normal(size=d) * 0.4; b[0] = abs(b[0]) + 1.2
        y0 = A_real_q(q0, a, b)
        dq_exact = (1.0 / q0) * Dphi_inv_real_q(q0, y0, y0 - (a + b))
        dq_fd = (A_real_q(q0 + eps_fd, a, b) - A_real_q(q0 - eps_fd, a, b)) / (2 * eps_fd)
        err_max = max(err_max, norm_r(dq_exact - dq_fd) / max(1.0, norm_r(dq_exact)))
    if d == 4:
        max_jet_h = err_max
    else:
        max_jet_o = err_max
print(f"[CHECK I.1b] Dual-rank jet d_q A_q vs FD: H = {max_jet_h:.2e}, O = {max_jet_o:.2e}")
assert max_jet_h < 1e-7 and max_jet_o < 1e-7

# 3. Verify L_1^C is automatically principal (|arg a + arg b| < pi everywhere on (a-1)(b-1)=1)
max_arg_sum_c = 0.0
max_log_err_c = 0.0
for _ in range(300):
    a = complex(rng.uniform(-5, 5), rng.uniform(-5, 5))
    if abs(a - 1.0) < 0.05 or (a.real <= 0 and abs(a.imag) < 1e-6):
        continue
    b = a / (a - 1.0)
    if b.real <= 0 and abs(b.imag) < 1e-6:
        continue
    s_arg = abs(cmath.phase(a) + cmath.phase(b))
    max_arg_sum_c = max(max_arg_sum_c, s_arg)
    max_log_err_c = max(max_log_err_c, abs(cmath.log(a + b) - (cmath.log(a) + cmath.log(b))))
print(f"[CHECK I.1c] L_1^C principal automatic: max |arg a + arg b| = {max_arg_sum_c:.6f} < pi={math.pi:.6f}, max |ln(a+b)-ln a-ln b| = {max_log_err_c:.2e}")
assert max_arg_sum_c < math.pi and max_log_err_c < 1e-13

# 4. Verify non-commuting L_1^H witness (Eisenstein 120 deg pure imaginary pair) and general 5D family
def f_cot(t):
    return t / math.tan(t)

def solve_w_from_f(target):
    """Solve w cot w = target on (0, pi) by bisection."""
    lo, hi = 1e-9, math.pi - 1e-9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f_cot(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# 120-degree witness: a = i, b = -1/2 i + sqrt(3)/2 j
a_120 = np.array([0.0, 1.0, 0.0, 0.0])
b_120 = np.array([0.0, -0.5, math.sqrt(3.0)/2.0, 0.0])
err_120 = max(norm_r(A_real_q(q, a_120, b_120) - (a_120 + b_120)) for q in np.linspace(0.05, 1.0, 10))
comm_120 = norm_r(qmul(a_120, b_120) - qmul(b_120, a_120))
ab_diff_120 = norm_r((a_120 + b_120) - qmul(a_120, b_120))
print(f"[CHECK I.1d] 120-deg L_1^H witness: max |A_q(a,b)-(a+b)| = {err_120:.2e}, |[a,b]| = {comm_120:.6f}, |(a+b)-ab| = {ab_diff_120:.6f}")
assert err_120 < 1e-14 and comm_120 > 1.0 and ab_diff_120 > 1.0

# General 5D non-commuting family
n_nc_tested = 0
max_nc_err = 0.0
max_nc_dq = 0.0
for _ in range(50):
    th_a = rng.uniform(0.8, 2.5)
    th_b = rng.uniform(0.8, 2.5)
    rhs = f_cot(th_a) + f_cot(th_b)
    if rhs >= 0.99:
        continue
    w = solve_w_from_f(rhs)
    if not (abs(th_a - th_b) + 1e-3 < w < min(th_a + th_b, math.pi) - 1e-3):
        continue
    cphi = (w*w - th_a*th_a - th_b*th_b) / (2.0 * th_a * th_b)
    if abs(cphi) >= 0.999:
        continue
    sphi = math.sqrt(1.0 - cphi*cphi)
    # Random SO(3) frame
    M, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    n_a = M[:, 0]
    n_b = cphi * M[:, 0] + sphi * M[:, 1]
    sinc = lambda t: math.sin(t) / t
    r_a = sinc(th_b) / sinc(w)
    r_b = sinc(th_a) / sinc(w)
    a = np.concatenate([[r_a * math.cos(th_a)], r_a * math.sin(th_a) * n_a])
    b = np.concatenate([[r_b * math.cos(th_b)], r_b * math.sin(th_b) * n_b])
    q0 = rng.uniform(0.1, 0.95)
    y0 = A_real_q(q0, a, b)
    max_nc_err = max(max_nc_err, norm_r(y0 - (a + b)))
    dq = (1.0 / q0) * Dphi_inv_real_q(q0, y0, y0 - (a + b))
    max_nc_dq = max(max_nc_dq, norm_r(dq))
    assert norm_r(qmul(a, b) - qmul(b, a)) > 1e-4
    assert norm_r((a + b) - qmul(a, b)) > 1e-4
    n_nc_tested += 1
print(f"[CHECK I.1e] 5D L_{{1,nc}}^H family ({n_nc_tested} random non-commuting pairs): max |A_q-(a+b)| = {max_nc_err:.2e}, max |d_q A_q| = {max_nc_dq:.2e}")
assert n_nc_tested >= 15 and max_nc_err < 1e-13 and max_nc_dq < 1e-13


print("\n" + "=" * 74)
print("PART I.2: COMPLEX RANK ON H (BIQUATERNIONS M_2(C)) AND O (BIOCTONIONS)")
print("=" * 74)

SIGMA1 = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

def psi_mat(x):
    """Exact algebra isomorphism Psi: C x H -> M_2(C): 1->I, i->-i s1, j->-i s2, k->-i s3."""
    return x[0]*I2 - 1j*(x[1]*SIGMA1 + x[2]*SIGMA2 + x[3]*SIGMA3)

# 1. Verify isomorphism and idempotent splitting Phi_q(x) = Phi_q(z+) e+(n) + Phi_q(z-) e-(n)
max_iso_err = 0.0
max_idem_err = 0.0
for _ in range(15):
    x = rng.normal(size=4) + 1j*rng.normal(size=4)
    y = rng.normal(size=4) + 1j*rng.normal(size=4)
    max_iso_err = max(max_iso_err, np.linalg.norm(psi_mat(qmul(x, y)) - psi_mat(x) @ psi_mat(y)))
    xh = rng.normal(size=4); xh[0] = abs(xh[0]) + 0.5
    q = complex(rng.uniform(0.1, 1.5), rng.uniform(-1.0, 1.0))
    r = norm_r(xh); vn = norm_r(xh[1:]); n = xh[1:] / vn
    th = math.acos(xh[0] / r)
    zp, zm = r * cmath.exp(1j * th), r * cmath.exp(-1j * th)
    ep = np.array([0.5, -0.5j*n[0], -0.5j*n[1], -0.5j*n[2]], dtype=complex)
    em = np.array([0.5, +0.5j*n[0], +0.5j*n[1], +0.5j*n[2]], dtype=complex)
    lhs = (1.0 - q) * xh + q * alog(xh)
    rhs = phi_c(q, zp) * ep + phi_c(q, zm) * em
    max_idem_err = max(max_idem_err, np.linalg.norm(lhs - rhs))
print(f"[CHECK I.2a] Biquaternion iso err = {max_iso_err:.2e}, idempotent splitting err = {max_idem_err:.2e}")
assert max_iso_err < 1e-14 and max_idem_err < 1e-14

# 2. Doubled X-ray branch-point locus for commuting non-real quaternions
n0 = np.array([1.0, 2.0, -1.0]); n0 /= np.linalg.norm(n0)
za = 1.8 * cmath.exp(0.7j)
zb = 2.3 * cmath.exp(0.4j)
sp, pp = za + zb, za * zb
sm, pm = za.conjugate() + zb.conjugate(), za.conjugate() * zb.conjugate()
max_bp_err = 0.0
for k in [-5, -2, -1, 0, 1, 2, 5]:
    qkp = sp / (sp + lambertw(-sp / (math.e * pp), k=k))
    qkm = sm / (sm + lambertw(-sm / (math.e * pm), k=k))
    ap = (1.0 - qkp) / qkp
    am = (1.0 - qkm) / qkm
    max_bp_err = max(max_bp_err, abs(ap * pp * cmath.exp(ap * sp) + 1.0/math.e))
    max_bp_err = max(max_bp_err, abs(am * pm * cmath.exp(am * sm) + 1.0/math.e))
    # Verify conjugate mirroring: q_{-k}^- = conj(q_k^+)
    q_negk_m = sm / (sm + lambertw(-sm / (math.e * pm), k=-k))
    assert abs(q_negk_m - qkp.conjugate()) < 1e-13
# Check asymptotic X-ray ratio at k=50
q50p = sp / (sp + lambertw(-sp / (math.e * pp), k=50))
q50m = sm / (sm + lambertw(-sm / (math.e * pm), k=50))
asym_p = sp / (2j * math.pi * 50)
asym_m = sm / (2j * math.pi * 50)
print(f"[CHECK I.2b] Doubled branch points z_A(q_k^+-)+1/e max err = {max_bp_err:.2e};")
print(f"             k=50 rays: q50+/asym = {abs(q50p/asym_p):.6f}, arg diff = {abs(cmath.phase(q50p/asym_p)):.4f} rad, |q50+ - q50-| = {abs(q50p - q50m):.6f}")
assert max_bp_err < 1e-13 and abs(q50p - q50m) > 1e-3

# 3. Non-commuting biquaternion Jordan-block locus q_Jord^+-
a_h = np.array([0.8, 1.4, 0.0, 0.0])  # axis i
b_h = np.array([1.1, 0.3, 1.2, 0.0])  # axis in i-j plane
ra, rb = norm_r(a_h), norm_r(b_h)
ya, yb = norm_r(a_h[1:]), norm_r(b_h[1:])
na, nb = a_h[1:] / ya, b_h[1:] / yb
tha, thb = math.acos(a_h[0] / ra), math.acos(b_h[0] / rb)
cphi = float(np.dot(na, nb))
phi_ang = math.acos(cphi)

q_jp = (ya + cmath.exp(1j * phi_ang) * yb) / ((ya - tha) + cmath.exp(1j * phi_ang) * (yb - thb))
q_jm = q_jp.conjugate()

def biq_S_V(q):
    Sa = (1.0 - q)*a_h[0] + q*math.log(ra)
    Sb = (1.0 - q)*b_h[0] + q*math.log(rb)
    Va = (1.0 - q)*ya + q*tha
    Vb = (1.0 - q)*yb + q*thb
    return Sa + Sb, Va * na + Vb * nb

S0, V0 = biq_S_V(q_jp)
Delta0 = np.dot(V0, V0)  # complex bilinear dot
V0_biq = np.array([0.0, V0[0], V0[1], V0[2]], dtype=complex)
V0_sq = qmul(V0_biq, V0_biq)
M_jord = psi_mat(np.array([S0, V0[0], V0[1], V0[2]], dtype=complex))
# Verify M_jord - S0*I is nonzero nilpotent (rank 1, square 0)
N_mat = M_jord - S0 * I2
nilp_err = np.linalg.norm(N_mat @ N_mat)
n_norm = np.linalg.norm(N_mat)

# Verify holomorphic Jordan-block limit on symmetric (W_0, W_0) sheet:
alpha_j = (1.0 - q_jp) / q_jp
x0_j = wrightomega(S0 / q_jp + cmath.log(alpha_j)) / alpha_j
A_jord = np.array([x0_j, 0.0, 0.0, 0.0], dtype=complex) + (1.0 / phi_c_prime(q_jp, x0_j)) * V0_biq
# Verify Phi_{q_jp}(A_jord) = S0 + V0_biq directly using nilpotency (ln(x0 + N) = ln x0 + N/x0)
Phi_A_jord = np.array([phi_c(q_jp, x0_j), 0.0, 0.0, 0.0], dtype=complex) + phi_c_prime(q_jp, x0_j) * (A_jord - np.array([x0_j, 0, 0, 0]))
jord_inv_err = np.linalg.norm(Phi_A_jord - np.array([S0, V0[0], V0[1], V0[2]]))

# Verify limit from nearby diagonalizable q = q_jp + delta on symmetric sheet (W_0, W_0)
# AND blow-up ~ |delta|^{-1/2} on mixed sheet (W_{-1}, W_0)!
def biq_eval_sheets(q, k_plus=0, k_minus=0):
    Sq, Vq = biq_S_V(q)
    Dq = np.dot(Vq, Vq)
    sqD = cmath.sqrt(Dq)
    lp = Sq + 1j * sqD
    lm = Sq - 1j * sqD
    al = (1.0 - q) / q
    fp = lambertw(al * cmath.exp(lp / q), k=k_plus) / al
    fm = lambertw(al * cmath.exp(lm / q), k=k_minus) / al
    scalar = 0.5 * (fp + fm)
    vec = ((fp - fm) / (2j * sqD)) * Vq
    return np.array([scalar, vec[0], vec[1], vec[2]], dtype=complex)

# Identify which branch k0 matches x0_j at S0 (in case Wright omega is W_k0)
k0 = min(range(-3, 4), key=lambda k: abs(lambertw(alpha_j * cmath.exp(S0 / q_jp), k=k) / alpha_j - x0_j))
A_near_sym = biq_eval_sheets(q_jp + 1e-6, k_plus=k0, k_minus=k0)
sym_limit_err = np.linalg.norm(A_near_sym - A_jord)
# Mixed sheet scaling check: compare |A| at eps=1e-4 vs eps=1e-6 (ratio should be ~ 10.0 = sqrt(100))
norm_mix_4 = np.linalg.norm(biq_eval_sheets(q_jp + 1e-4, k_plus=k0 - 1, k_minus=k0))
norm_mix_6 = np.linalg.norm(biq_eval_sheets(q_jp + 1e-6, k_plus=k0 - 1, k_minus=k0))
mix_ratio = norm_mix_6 / norm_mix_4
print(f"[CHECK I.2c] Jordan locus q_Jord+ = {q_jp:.6f}: |Delta| = {abs(Delta0):.2e}, |N| = {n_norm:.4f}, |N^2| = {nilp_err:.2e}")
print(f"             Symmetric (W_{k0},W_{k0}) limit err = {sym_limit_err:.2e}, Jordan Phi-inv err = {jord_inv_err:.2e}")
print(f"             Mixed (W_{k0-1},W_{k0}) blow-up ratio (1e-6 vs 1e-4) = {mix_ratio:.4f} (expected 10.0000 for delta^-1/2)")
assert abs(Delta0) < 1e-14 and nilp_err < 1e-14 and n_norm > 0.1
assert jord_inv_err < 1e-14 and sym_limit_err < 1e-5 and abs(mix_ratio - 10.0) < 0.15

# 4. Bioctonions C x O: 3-idempotent associator & complex-rank Strip-2 associator scaling
e1 = np.zeros(8, dtype=complex); e1[1] = 1.0
e2 = np.zeros(8, dtype=complex); e2[2] = 1.0
e4 = np.zeros(8, dtype=complex); e4[4] = 1.0
one8 = np.zeros(8, dtype=complex); one8[0] = 1.0
ep1, ep2, ep4 = 0.5*(one8 - 1j*e1), 0.5*(one8 - 1j*e2), 0.5*(one8 - 1j*e4)
idem_assoc_err = np.linalg.norm(assoc(ep1, ep2, ep4) - (1j / 8.0) * assoc(e1, e2, e4))
# Complex-rank Strip-2 associator scaling: [c, b, Phi_q(a)] = ((1-q) + q theta/(r sin theta)) [c, b, a]
a_o = rng.normal(size=8); a_o[0] = abs(a_o[0]) + 1.0
b_o = rng.normal(size=8)
c_o = rng.normal(size=8)
q_c = complex(0.4, 0.7)
ra_o = norm_r(a_o); va_o = norm_r(a_o[1:]); tha_o = math.acos(a_o[0] / ra_o)
phi_a_c = (1.0 - q_c) * a_o.astype(complex) + q_c * alog(a_o).astype(complex)
lhs_s2 = assoc(c_o.astype(complex), b_o.astype(complex), phi_a_c)
rhs_s2 = ((1.0 - q_c) + q_c * (tha_o / va_o)) * assoc(c_o.astype(complex), b_o.astype(complex), a_o.astype(complex))
bio_s2_err = np.linalg.norm(lhs_s2 - rhs_s2)
print(f"[CHECK I.2d] Bioctonion 3-idempotent assoc err = {idem_assoc_err:.2e} (|assoc|={np.linalg.norm(assoc(ep1,ep2,ep4)):.4f}), Strip-2 complex scaling err = {bio_s2_err:.2e}")
assert idem_assoc_err < 1e-15 and bio_s2_err < 1e-14


print("\n" + "=" * 74)
print("PART I.3: HYPERCOMPLEX RANK (H, O) ON R, D, C AND (O, H)")
print("=" * 74)

# 1. Slice collapse on R_{>0} and non-vanishing transverse Jacobian for q in H\R
q_h = np.array([0.4, 0.3, -0.2, 0.5])
rho_q = norm_r(q_h[1:])
nq = q_h[1:] / rho_q
q_equiv = complex(q_h[0], rho_q)
a_r, b_r = 2.3, 3.7
# Complex rank solution on C_{n_q}
al_c = (1.0 - q_equiv) / q_equiv
w_r = phi_c(q_equiv, a_r) + phi_c(q_equiv, b_r)
y_c = wrightomega(w_r / q_equiv + cmath.log(al_c)) / al_c
y_h = np.array([y_c.real, y_c.imag*nq[0], y_c.imag*nq[1], y_c.imag*nq[2]])
# Verify Phi_q^L(y_h) = Phi_q^R(y_h) = Phi_q^L(a_r) + Phi_q^L(b_r)
phiL_y = qmul(np.array([1.0,0,0,0]) - q_h, y_h) + qmul(q_h, alog(y_h))
phiR_y = qmul(y_h, np.array([1.0,0,0,0]) - q_h) + qmul(alog(y_h), q_h)
rhs_r = (np.array([1.0,0,0,0]) - q_h)*(a_r + b_r) + q_h*(math.log(a_r) + math.log(b_r))
print(f"[CHECK I.3a] Slice collapse (H, R): |Phi_L(y)-rhs| = {norm_r(phiL_y - rhs_r):.2e}, |Phi_L - Phi_R| = {norm_r(phiL_y - phiR_y):.2e}")
assert norm_r(phiL_y - rhs_r) < 1e-14 and norm_r(phiL_y - phiR_y) < 1e-14

# 2. Internal vs External (H, C) and (O, C), plus (O, H) non-associativity
a_ci = np.array([1.5, 0.9, 0.0, 0.0])  # in C_i subset H
b_ci = np.array([1.2, -0.6, 0.0, 0.0])
phiL_a = qmul(np.array([1.0,0,0,0]) - q_h, a_ci) + qmul(q_h, alog(a_ci))
phiR_a = qmul(a_ci, np.array([1.0,0,0,0]) - q_h) + qmul(alog(a_ci), q_h)
# Exact commutator defect formula: [q, ln a - a] = 2(theta - y)(q_I x i) = 2(theta - y)(q3 j - q2 k)
th_ci = math.atan2(0.9, 1.5)
defect_pred = np.array([0.0, 0.0, 2.0*(th_ci - 0.9)*q_h[3], -2.0*(th_ci - 0.9)*q_h[2]])
defect_err = norm_r((phiL_a - phiR_a) - defect_pred)
# Internal (O, C): Artin forces [q, a, b] = 0 for ALL a, b in C_{e1}
q_o = np.array([0.4, 0.2, -0.1, 0.3, 0.25, -0.15, 0.1, 0.2])
a_c8 = np.array([1.5, 0.9, 0, 0, 0, 0, 0, 0])
b_c8 = np.array([1.2, -0.6, 0, 0, 0, 0, 0, 0])
oc_assoc = norm_r(assoc(q_o, a_c8, b_c8))
# Internal (O, H): [q, a, b] != 0 for non-commuting a, b in H!
b_h8 = np.array([1.2, 0.0, 0.8, 0, 0, 0, 0, 0])
oh_assoc = norm_r(assoc(q_o, a_c8, b_h8))
print(f"[CHECK I.3b] Internal (H,C) L-R defect = {norm_r(phiL_a-phiR_a):.6f} (formula err = {defect_err:.2e})")
print(f"             Internal (O,C) |[q,a,b]| = {oc_assoc:.2e} (Artin=0); Internal (O,H) |[q,a,b]| = {oh_assoc:.6f} > 0")
assert defect_err < 1e-15 and oc_assoc < 1e-15 and oh_assoc > 0.1


print("\n" + "=" * 74)
print("PART II.1: EISENSTEIN TRIADIC INVERSES & 2/sqrt(3) SLIT-RADIUS ADVANTAGE")
print("=" * 74)

def M_c_real_q(q, a, zeta):
    if abs(q - 1.0) < 1e-15:
        return cmath.exp(zeta * cmath.log(a))
    al = (1.0 - q) / q
    w = zeta * phi_c(q, a)
    return wrightomega(w / q + math.log(al)) / al

def A_c_real_q(q, a, b):
    if abs(q - 1.0) < 1e-15:
        return cmath.exp(cmath.log(a) + cmath.log(b))
    al = (1.0 - q) / q
    w = phi_c(q, a) + phi_c(q, b)
    return wrightomega(w / q + math.log(al)) / al

# 1. Triadic and general n-adic cancellation
max_triad_err = 0.0
for q in [0.25, 0.5, 0.75, 1.0]:
    eq = 1.0 if q == 1.0 else (lambertw((1.0 - q)/q).real / ((1.0 - q)/q))
    for a in [0.5, 1.5, 3.0]:
        t1 = M_c_real_q(q, a, OMEGA)
        t2 = M_c_real_q(q, a, OMEGA2)
        res = A_c_real_q(q, a, A_c_real_q(q, t1, t2))
        max_triad_err = max(max_triad_err, abs(res - eq))
        # Also verify pairwise Eisenstein sum: a (+) _omega a = M_q(a, -omega^2)
        pair_res = A_c_real_q(q, a, t1)
        pair_exp = M_c_real_q(q, a, -OMEGA2)
        max_triad_err = max(max_triad_err, abs(pair_res - pair_exp))

# General n-adic cancellation for n=2,3,4,5,6
max_nadic_err = 0.0
q_test = 0.6
eq_test = lambertw((1.0 - q_test)/q_test).real / ((1.0 - q_test)/q_test)
for n in [2, 3, 4, 5, 6]:
    zn = cmath.exp(2j * math.pi / n)
    acc = M_c_real_q(q_test, 2.0, 1.0)
    for j in range(1, n):
        acc = A_c_real_q(q_test, acc, M_c_real_q(q_test, 2.0, zn**j))
    max_nadic_err = max(max_nadic_err, abs(acc - eq_test))

print(f"[CHECK II.1a] Triadic cancellation & pairwise sum err = {max_triad_err:.2e}, n-adic (n=2..6) err = {max_nadic_err:.2e}")
assert max_triad_err < 1e-14 and max_nadic_err < 1e-14

# 2. Slit-radius table: Gaussian |Phi_q(a)| < q*pi vs Eisenstein |Phi_q(a)| < (2/sqrt(3))*q*pi
print("[CHECK II.1b] Principal-strip real-input intervals (a_-, a_+):")
print(f"              Ratio R_Eis / R_Gauss = 2/sqrt(3) = {2.0/math.sqrt(3.0):.10f} (+{(2.0/math.sqrt(3.0)-1)*100:.4f}%)")
q_slit_crit = 1.0 / (1.0 + math.exp(math.pi / math.sqrt(3.0) - 1.0))
q_slit_gauss = 1.0 / (1.0 + math.exp(-1.0))
print(f"              Direct slit-collision threshold: Eisenstein q >= {q_slit_crit:.6f}, Gaussian q >= {q_slit_gauss:.6f}")
for q in [0.2, 0.5, 0.8, 1.0]:
    if q == 1.0:
        ag_lo, ag_hi = math.exp(-math.pi), math.exp(math.pi)
        ae_lo, ae_hi = math.exp(-2*math.pi/math.sqrt(3)), math.exp(2*math.pi/math.sqrt(3))
    else:
        al = (1.0 - q) / q
        ag_lo = (wrightomega(-math.pi + math.log(al)) / al).real
        ag_hi = (wrightomega(+math.pi + math.log(al)) / al).real
        ae_lo = (wrightomega(-2*math.pi/math.sqrt(3) + math.log(al)) / al).real
        ae_hi = (wrightomega(+2*math.pi/math.sqrt(3) + math.log(al)) / al).real
    print(f"              q={q:.1f}: Gauss=({ag_lo:.5f}, {ag_hi:.5f}) subset Eis=({ae_lo:.5f}, {ae_hi:.5f})  [upper gain +{(ae_hi/ag_hi-1)*100:.2f}%]")
    assert ae_lo < ag_lo and ae_hi > ag_hi


print("\n" + "=" * 74)
print("PART II.2: EISENSTEIN UNIT RANKS q in Z[omega]^x & PRINCIPAL DOMAIN D(2,2)")
print("=" * 74)

for name, q_u in [("omega", OMEGA), ("omega^2", OMEGA2), ("-omega", -OMEGA), ("-omega^2 (zeta_6)", -OMEGA2)]:
    al = (1.0 - q_u) / q_u
    e_u = lambertw(al, k=0) / al
    res_e = abs(phi_c(q_u, e_u))
    # Check D(2,2): u = 4 * al, z_A = u * exp(u)
    u4 = 4.0 * al
    zA = u4 * cmath.exp(u4)
    A0 = lambertw(zA, k=0) / al
    # Find exact branch k such that W_k(zA) / al = 4
    k_hit = [k for k in range(-5, 6) if abs(lambertw(zA, k=k) / al - 4.0) < 1e-12]
    print(f"  q = {name:17s} = {q_u.real:+.6f}{q_u.imag:+.6f}i | alpha = {al.real:+.6f}{al.imag:+.6f}i (|alpha|={abs(al):.6f})")
    print(f"      e_q = {e_u.real:+.10f}{e_u.imag:+.10f}i (|Phi(e_q)|={res_e:.2e}) | W_0/alpha = {A0.real:+.6f}{A0.imag:+.6f}i (!=4) | 4 on branch k={k_hit}")
    assert res_e < 1e-14 and abs(A0 - 4.0) > 1.0 and len(k_hit) == 1

# Verify an Eisenstein rational INSIDE D(2,2): q = 1 + omega/4 = 7/8 + i sqrt(3)/8
q_in = 1.0 + OMEGA / 4.0
al_in = (1.0 - q_in) / q_in
u_in = 4.0 * al_in
A_in = lambertw(u_in * cmath.exp(u_in), k=0) / al_in
print(f"[CHECK II.2] Eisenstein rational inside D(2,2): q = 1 + omega/4 -> W_0(z_A)/alpha = {A_in.real:.12f}{A_in.imag:+.2e}i (err from 4 = {abs(A_in-4):.2e})")
assert abs(A_in - 4.0) < 1e-14


print("\n" + "=" * 74)
print("PART II.3: j=0 ELLIPTIC PENCIL Z_3-ACTION & s=-3 FERMAT-CUBIC BRIDGE")
print("=" * 74)

# Lattice Lambda_{1/sqrt(3)} = 2 Z + (1 + i/sqrt(3)) Z = (2i/sqrt(3)) Z[omega]
# Generate Eisenstein-symmetric lattice shells (all lambda = (2i/sqrt(3))*(m + n*omega) with 0 < |m+n*omega| <= N)
N_shell = 60
lat_pts = []
scale_lat = complex(0.0, 2.0 / math.sqrt(3.0))
lim = int(math.ceil(2.0 * N_shell / math.sqrt(3.0))) + 1
for m in range(-lim, lim + 1):
    for n in range(-lim, lim + 1):
        if m == 0 and n == 0:
            continue
        if m*m - m*n + n*n <= N_shell * N_shell:
            lat_pts.append(scale_lat * (m + n * OMEGA))
lat_arr = np.array(lat_pts, dtype=complex)

def wp_lat(u):
    return 1.0 / (u*u) + np.sum(1.0 / ((u - lat_arr)**2) - 1.0 / (lat_arr**2))

def wpp_lat(u):
    return -2.0 / (u**3) + np.sum(-2.0 / ((u - lat_arr)**3))

def zeta_lat(u):
    return 1.0 / u + np.sum(1.0 / (u - lat_arr) + 1.0 / lat_arr + u / (lat_arr**2))

# Check g_2 = 0 and g_3 < 0
g2_val = 60.0 * np.sum(1.0 / (lat_arr**4))
g3_val = 140.0 * np.sum(1.0 / (lat_arr**6))
print(f"[CHECK II.3a] Lattice Lambda_{{1/sqrt(3)}}: g_2 = {g2_val.real:.2e}{g2_val.imag:+.2e}i, g_3 = {g3_val.real:.6f}{g3_val.imag:+.2e}i (< 0!)")
assert abs(g2_val) < 1e-12 and g3_val.real < -10.0 and abs(g3_val.imag) < 1e-12

# Verify wp(omega u) = omega wp(u), wp'(omega u) = wp'(u), zeta(omega u) = omega^2 zeta(u)
# AND verify real 3-torsion point a = 2/3 has wp(2/3) = 0, zeta(4/3) = 2 zeta(2/3)
u_sample = complex(0.47, 0.21)
err_wp = abs(wp_lat(OMEGA * u_sample) - OMEGA * wp_lat(u_sample))
err_wpp = abs(wpp_lat(OMEGA * u_sample) - wpp_lat(u_sample))
err_zeta = abs(zeta_lat(OMEGA * u_sample) - OMEGA2 * zeta_lat(u_sample))
wp_23 = wp_lat(2.0 / 3.0)
zeta_dup_23 = zeta_lat(4.0 / 3.0) - 2.0 * zeta_lat(2.0 / 3.0)
print(f"[CHECK II.3b] CM identities: |wp(wu)-w*wp(u)|={err_wp:.2e}, |wp'(wu)-wp'(u)|={err_wpp:.2e}, |zeta(wu)-w^2*zeta(u)|={err_zeta:.2e}")
print(f"              Real 3-torsion a=2/3: |wp(2/3)|={abs(wp_23):.2e}, |zeta(4/3)-2*zeta(2/3)|={abs(zeta_dup_23):.2e}")
assert err_wp < 1e-6 and err_wpp < 1e-6 and err_zeta < 1e-6
assert abs(wp_23) < 1e-6 and abs(zeta_dup_23) < 1e-6

# Verify EXACT Eisenstein Z_3-equivariance of elliptic pencil Phi_s(omega u) = omega*(1+(omega-1)s)*Phi_{tau(s)}(u)
def phi_ell(s, u):
    return (1.0 - s) * u - s * zeta_lat(u)

def tau_omega(s):
    return (OMEGA * s) / (1.0 + (OMEGA - 1.0) * s)

max_equiv_err = 0.0
max_alpha_err = 0.0
for s_val in [0.3, 0.7, complex(0.4, 0.5), complex(-0.2, 0.8)]:
    s_tilde = tau_omega(s_val)
    lhs = phi_ell(s_val, OMEGA * u_sample)
    rhs = OMEGA * (1.0 + (OMEGA - 1.0) * s_val) * phi_ell(s_tilde, u_sample)
    max_equiv_err = max(max_equiv_err, abs(lhs - rhs))
    al_s = (1.0 - s_val) / s_val
    al_t = (1.0 - s_tilde) / s_tilde
    max_alpha_err = max(max_alpha_err, abs(al_t - OMEGA2 * al_s))
    # Verify tau^3 = id
    assert abs(tau_omega(tau_omega(s_tilde)) - s_val) < 1e-14
print(f"[CHECK II.3c] Elliptic pencil Z_3-equivariance err = {max_equiv_err:.2e}, alpha(tau(s))=w^2*alpha(s) err = {max_alpha_err:.2e}")
assert max_equiv_err < 1e-6 and max_alpha_err < 1e-14

# Verify s = -3 formal group law F_v(X, Y) = l_v^{-1}(l_v(X) + l_v(Y)) where l_v(v) = sum q^k v^{3k+1}/(3k+1)
# Test exact rational arithmetic with q = 1 (generic unit) up to degree 2p for p = 5, 7, 11!
def fgl_s_minus_3_check(p_prime, max_deg):
    """Compute F_v(X,Y) mod (X,Y)^{max_deg+1} at q=1 with exact Fraction coefficients."""
    # l(v) = sum_{3k+1 <= max_deg} v^{3k+1} / (3k+1)
    l_coeffs = [Fraction(0)] * (max_deg + 1)
    for k in range(max_deg):
        d = 3 * k + 1
        if d > max_deg:
            break
        l_coeffs[d] = Fraction(1, d)
    # Compute compositional inverse e(t) = l^{-1}(t) up to degree max_deg
    # l(e(t)) = t => e_1 = 1, solve sequentially
    e_coeffs = [Fraction(0)] * (max_deg + 1)
    e_coeffs[1] = Fraction(1)
    # Precompute powers of e(t) incrementally
    def poly_mul(a, b, deg):
        out = [Fraction(0)] * (deg + 1)
        for i in range(deg + 1):
            if a[i] == 0:
                continue
            for j in range(deg + 1 - i):
                if b[j] != 0:
                    out[i + j] += a[i] * b[j]
        return out
    for n in range(2, max_deg + 1):
        # Compute coeff of t^n in sum_{d=2..n} l_coeffs[d] * e(t)^d
        # Only need current e_coeffs up to n-1
        pow_e = e_coeffs[:]
        acc = Fraction(0)
        for d in range(2, n + 1):
            pow_e = poly_mul(pow_e, e_coeffs, n)
            if l_coeffs[d] != 0:
                acc += l_coeffs[d] * pow_e[n]
        e_coeffs[n] = -acc
    # Compute F(X, Y) = e(l(X) + l(Y)) for all monomials X^i Y^j with i+j <= max_deg
    # Track minimum p-adic valuation of coefficients!
    def padic_val(frac, p):
        if frac == 0:
            return 999
        num, den = abs(frac.numerator), frac.denominator
        v = 0
        while num % p == 0:
            num //= p; v += 1
        while den % p == 0:
            den //= p; v -= 1
        return v

    # Bivariate polynomial dict (i,j) -> Fraction, truncated to i+j <= max_deg
    S = {}
    for d in range(1, max_deg + 1):
        if l_coeffs[d] != 0:
            S[(d, 0)] = l_coeffs[d]
            S[(0, d)] = l_coeffs[d]
    F = {}
    pow_S = {(0, 0): Fraction(1)}
    for m in range(1, max_deg + 1):
        # pow_S = pow_S * S truncated to deg <= max_deg
        nxt = {}
        for (i1, j1), c1 in pow_S.items():
            for (i2, j2), c2 in S.items():
                if i1 + j1 + i2 + j2 <= max_deg:
                    key = (i1 + i2, j1 + j2)
                    nxt[key] = nxt.get(key, Fraction(0)) + c1 * c2
        pow_S = {k: v for k, v in nxt.items() if v != 0}
        em = e_coeffs[m]
        if em != 0:
            for k, v in pow_S.items():
                F[k] = F.get(k, Fraction(0)) + em * v
    min_v = 999
    worst_mon = None
    for (i, j), c in F.items():
        if c == 0:
            continue
        vp = padic_val(c, p_prime)
        if vp < min_v:
            min_v = vp
            worst_mon = (i, j, c)
    vp_pp = padic_val(F.get((p_prime, p_prime), Fraction(0)), p_prime)
    return min_v, worst_mon, vp_pp

print("[CHECK II.3d] Exact s = -3 FGL Z_p-integrality (l_v(v) = int dv/(1-v^3)):")
for p_pr, deg_lim in [(5, 10), (7, 14), (11, 22), (13, 14)]:
    min_v, worst, vp_pp = fgl_s_minus_3_check(p_pr, deg_lim)
    expected = "INTEGRAL (p=1 mod 3)" if p_pr % 3 == 1 else "NON-INTEGRAL (p=2 mod 3, v_p(c_{p,p})=-1)"
    print(f"              p={p_pr:2d} (deg<={deg_lim:2d}): min v_p = {min_v:+d}, v_p(X^p Y^p) = {vp_pp if vp_pp < 999 else 'N/A'}  [{expected}]")
    if p_pr % 3 == 1:
        assert min_v >= 0
    else:
        assert min_v == -1 and vp_pp == -1


print("\n" + "=" * 74)
print("PART II.4: HURWITZ 24-UNIT & OCTAVIAN 240-UNIT E_8 EISENSTEIN SUBRINGS")
print("=" * 74)

# 1. Hurwitz 24 units
hurwitz_units = []
for idx in range(4):
    for sgn in (-1.0, 1.0):
        u = np.zeros(4); u[idx] = sgn
        hurwitz_units.append(u)
for s0 in (-0.5, 0.5):
    for s1 in (-0.5, 0.5):
        for s2 in (-0.5, 0.5):
            for s3 in (-0.5, 0.5):
                hurwitz_units.append(np.array([s0, s1, s2, s3]))
H_set = {tuple(np.round(2 * u).astype(int)) for u in hurwitz_units}
assert len(H_set) == 24
# Verify 24x24 closure and classify orders
for u in hurwitz_units:
    for v in hurwitz_units:
        p = qmul(u, v)
        assert tuple(np.round(2 * p).astype(int)) in H_set

def unit_order_h(u):
    cur = u.copy()
    for k in range(1, 13):
        if norm_r(cur - np.array([1.0, 0, 0, 0])) < 1e-12:
            return k
        cur = qmul(cur, u)
    return -1

h_orders = {}
for u in hurwitz_units:
    ord_u = unit_order_h(u)
    h_orders[ord_u] = h_orders.get(ord_u, 0) + 1
print(f"[CHECK II.4a] Hurwitz H^x: 24/24 closed, order counts = {dict(sorted(h_orders.items()))}")
assert h_orders == {1: 1, 2: 1, 3: 8, 4: 6, 6: 8}

# Verify omega_1 * omega_2^2 = -j and discrete triadic cancellation in H
w1 = np.array([-0.5, 0.5, 0.5, 0.5])
w2 = np.array([-0.5, 0.5, -0.5, -0.5])
w2_sq = qmul(w2, w2)
prod_12 = qmul(w1, w2_sq)
assert norm_r(prod_12 - np.array([0.0, 0.0, -1.0, 0.0])) < 1e-15

# Tetrahedral face Berry holonomy for (n1, n2, n3)
n1 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
n2 = np.array([1.0, -1.0, -1.0]) / math.sqrt(3.0)
n3 = np.array([-1.0, 1.0, -1.0]) / math.sqrt(3.0)
def geod_trans(na, nb):
    q_na = np.concatenate([[0.0], na])
    q_nb = np.concatenate([[0.0], nb])
    num = np.array([1.0, 0, 0, 0]) - qmul(q_nb, q_na)
    return num / norm_r(num)
H_tet = qmul(geod_trans(n3, n1), qmul(geod_trans(n2, n3), geod_trans(n1, n2)))
# Note orientation: det(n1, n2, n3)
det_tet = np.linalg.det(np.column_stack([n1, n2, n3]))
# Check H_tet = +n1 or -n1 depending on orientation (Omega = +-pi)
hol_target = np.concatenate([[0.0], (1.0 if det_tet > 0 else -1.0) * n1])
print(f"[CHECK II.4b] w1*w2^2 = -j err = {norm_r(prod_12 - np.array([0,0,-1,0])):.2e}; tetrahedral Berry holonomy |H - sgn*n1| = {norm_r(H_tet - hol_target):.2e}")
assert norm_r(H_tet - hol_target) < 1e-15

# Discrete triadic cancellation in H with w1
q_h_test = 0.55
eq_h = np.array([lambertw((1.0 - q_h_test)/q_h_test).real / ((1.0 - q_h_test)/q_h_test), 0, 0, 0])
a_hq = np.array([1.4, 0.3, -0.2, 0.25])
m1 = phi_inv_real_q(q_h_test, qmul(w1, phi_real_q(q_h_test, a_hq)))
m2 = phi_inv_real_q(q_h_test, qmul(qmul(w1, w1), phi_real_q(q_h_test, a_hq)))
triad_h_err = norm_r(A_real_q(q_h_test, a_hq, A_real_q(q_h_test, m1, m2)) - eq_h)
print(f"[CHECK II.4c] Hurwitz triadic cancellation in H: err = {triad_h_err:.2e}")
assert triad_h_err < 1e-14

# 2. Construct the exact 240 Octavian E_8 units closed under our Cayley-Dickson omul!
# Strategy: start from the 16 coordinate units + the 7 associative lines with ONE transposition
# (Coxeter / Conway-Smith theorem: swapping 0 with any imaginary index k in the Kirmse quadruples
#  gives one of the 7 maximal Coxeter/Octavian integer rings!).
# Let's identify the 7 associative triples (a,b,c) of omul automatically:
assoc_quads = []
for i in range(1, 8):
    for j in range(i + 1, 8):
        ei = np.zeros(8); ei[i] = 1.0
        ej = np.zeros(8); ej[j] = 1.0
        p = omul(ei, ej)
        k = int(np.argmax(np.abs(p)))
        if k > j:
            assoc_quads.append((0, i, j, k))
assert len(assoc_quads) == 7

def build_240_units(quads_7):
    all_14 = list(quads_7)
    all_idx = set(range(8))
    for q4 in quads_7:
        all_14.append(tuple(sorted(all_idx - set(q4))))
    units = []
    for idx in range(8):
        for sgn in (-1.0, 1.0):
            u = np.zeros(8); u[idx] = sgn
            units.append(u)
    for q4 in all_14:
        for bits in range(16):
            u = np.zeros(8)
            for b_i, coord in enumerate(q4):
                u[coord] = 0.5 if ((bits >> b_i) & 1) else -0.5
            units.append(u)
    return units

def check_closed_octavian(units):
    uset = {tuple(np.round(2 * u).astype(int)) for u in units}
    if len(uset) != 240:
        return False, uset
    for u in units:
        for v in units:
            p = omul(u, v)
            key = tuple(np.round(2 * p).astype(int))
            if key not in uset or norm_r(2*p - np.array(key)) > 1e-9:
                return False, uset
    return True, uset

# First confirm Kirmse (unswapped) is NOT closed, then swap 0 <-> 1 (Coxeter ring O_1) and verify 100% closure!
kirmse_units = build_240_units(assoc_quads)
kirmse_closed, _ = check_closed_octavian(kirmse_units)

def swap_quads(quads, a, b):
    out = []
    for q4 in quads:
        new_q = tuple(sorted((b if x == a else (a if x == b else x)) for x in q4))
        out.append(new_q)
    return out

coxeter_quads = swap_quads(assoc_quads, 0, 1)
oct_units = build_240_units(coxeter_quads)
oct_closed, oct_set = check_closed_octavian(oct_units)
assert (not kirmse_closed) and oct_closed

# Classify all 240 Octavian units by order
def unit_order_o(u):
    cur = u.copy()
    for k in range(1, 13):
        if norm_r(cur - np.array([1.0, 0, 0, 0, 0, 0, 0, 0])) < 1e-12:
            return k
        cur = omul(cur, u)
    return -1

o_orders = {}
oct_cube_roots = []
for u in oct_units:
    ord_u = unit_order_o(u)
    o_orders[ord_u] = o_orders.get(ord_u, 0) + 1
    if ord_u == 3:
        oct_cube_roots.append(u)
print(f"[CHECK II.4d] Octavian E_8 ring O^x: Kirmse closed={kirmse_closed}, Coxeter(0<->1) 240x240 closed={oct_closed}!")
print(f"              Order counts = {dict(sorted(o_orders.items()))} (28 conjugate Eisenstein subrings!)")
assert o_orders == {1: 1, 2: 1, 3: 56, 4: 126, 6: 56}

# Find an explicit non-associating triple of Octavian cube roots of unity (w_a, w_b, w_c) in U_3(O)^3
found_triple = None
for i in range(len(oct_cube_roots)):
    for j in range(i + 1, len(oct_cube_roots)):
        for k in range(j + 1, len(oct_cube_roots)):
            wa, wb, wc = oct_cube_roots[i], oct_cube_roots[j], oct_cube_roots[k]
            asc = assoc(wc, wb, wa)
            if norm_r(asc) > 0.5:
                found_triple = (wa, wb, wc, asc)
                break
        if found_triple:
            break
    if found_triple:
        break

wa, wb, wc, asc_w = found_triple
# Verify Strip-2 power-law failure and exact scaling identity on (wa, wb, wc)
q_o_test = 0.65
def M_o_L(q, a, b):
    return phi_inv_real_q(q, omul(b, phi_real_q(q, a)))

lhs_oct_s2 = phi_real_q(q_o_test, M_o_L(q_o_test, wa, omul(wc, wb))) - phi_real_q(q_o_test, M_o_L(q_o_test, M_o_L(q_o_test, wa, wb), wc))
prefactor_w = (1.0 - q_o_test) + q_o_test * (4.0 * math.pi / (3.0 * math.sqrt(3.0)))
rhs_oct_s2 = prefactor_w * asc_w
oct_s2_err = norm_r(lhs_oct_s2 - rhs_oct_s2)
# Also verify discrete triadic cancellation in O for wa
a_oq = np.array([1.3, 0.2, -0.1, 0.15, 0.1, -0.2, 0.05, 0.1])
eq_o = np.zeros(8); eq_o[0] = lambertw((1.0 - q_o_test)/q_o_test).real / ((1.0 - q_o_test)/q_o_test)
mo1 = M_o_L(q_o_test, a_oq, wa)
mo2 = M_o_L(q_o_test, a_oq, omul(wa, wa))
triad_o_err = norm_r(A_real_q(q_o_test, a_oq, A_real_q(q_o_test, mo1, mo2)) - eq_o)

print(f"[CHECK II.4e] Non-associative Octavian Eisenstein triple in U_3(O)^3:")
print(f"              w_a = {wa}")
print(f"              w_b = {wb}")
print(f"              w_c = {wc}")
print(f"              |[w_c, w_b, w_a]| = {norm_r(asc_w):.6f}, Strip-2 defect scaling err = {oct_s2_err:.2e}")
print(f"              Octavian triadic cancellation err = {triad_o_err:.2e}")
assert oct_s2_err < 1e-14 and triad_o_err < 1e-14

print("\nALL CHECKS PASSED SUCCESSFULLY!")
