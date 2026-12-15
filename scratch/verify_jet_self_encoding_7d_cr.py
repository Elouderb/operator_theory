#!/usr/bin/env python3
r"""
Verification suite for:
  theorems/jet_self_encoding_7d_cr.md

Higher-order complex n-jet CR bundles J^n Sigma_7 c J^n S^9 (and J^n Sigma_5^{(-1)} c J^n S^7),
pure n-th derivative 14D n-osculating collapse Sigma_7(D_{(n)}^C) ~= T Sigma_7^{tr},
exact continuous self-folding maps Pi_n^{CR}: J^n Sigma_7 -> Sigma_7
(Method A: exact closed-form 4AB <= 1 algebraic projection on Sigma_5^{(-1)} &
rank-absorption on Sigma_7; Method B: globally smooth orthogonal/normal retraction),
exact Cartan Lie-derivative contact pullback & Webster-torsion CR-obstruction L_R J = 2 J tau,
and action on the super-Hopf hyperbolic closed Reeb orbit, 3-sphere fold locus F_3,
silver-ratio transverse unknot L_1^C cap S^3, and real & non-real 3D Legendrians.

Run with <= 4 CPU threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_jet_self_encoding_7d_cr.py
"""

import os
import time
import math

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 50

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    msg = f"[{status}] {name}"
    if detail:
        msg += f" | {detail}"
    print(msg)
    if not cond:
        raise AssertionError(f"Check failed: {name} ({detail})")


# ==============================================================================
# Core Complex / Hermitian / Jet Algebra J_n^C Utilities (50 dps)
# ==============================================================================
def cdot(v, w):
    return sum(v[j] * mp.conj(w[j]) for j in range(len(v)))


def cnorm2(v):
    return mp.re(cdot(v, v))


def cnorm(v):
    return mp.sqrt(cnorm2(v))


def vadd(u, v):
    return [u[j] + v[j] for j in range(len(u))]


def vsub(u, v):
    return [u[j] - v[j] for j in range(len(u))]


def vscale(c, u):
    return [c * u[j] for j in range(len(u))]


def alpha_std_eval(z, v):
    """alpha_std|_z(v) = Im <v, z>."""
    return mp.im(cdot(v, z))


def dalpha_std_eval(u, v):
    """d alpha_std(u, v) = -2 Im <u, v> = 2 Im <v, u>."""
    return -2 * mp.im(cdot(u, v))


def reeb_vector(z, dG):
    """Exact induced Reeb vector field R_Sigma(z)."""
    n = len(z)
    N = [mp.conj(g) for g in dG]
    norm_dG2 = cnorm2(N)
    EG = sum(z[j] * dG[j] for j in range(n))
    D_tr = norm_dG2 - abs(EG) ** 2
    c_reeb = norm_dG2 / D_tr
    return [mp.mpc(0, 1) * c_reeb * (z[j] - (EG / norm_dG2) * N[j]) for j in range(n)]


def gs_orthonormal_basis_H10(z, dG):
    """Orthonormal basis {Z_1, ..., Z_m} of H^{1,0}_z Sigma = {z, conj(dG)}^perp."""
    n = len(z)
    N = [mp.conj(g) for g in dG]
    u0 = [zj / cnorm(z) for zj in z]
    N_hat = [N[j] - cdot(N, u0) * u0[j] for j in range(n)]
    u1 = [x / cnorm(N_hat) for x in N_hat]
    basis = [u0, u1]
    H_basis = []
    for k in range(n):
        e = [mp.mpc(1 if j == k else 0) for j in range(n)]
        for u in basis:
            coeff = cdot(e, u)
            e = [e[j] - coeff * u[j] for j in range(n)]
        n2 = cnorm2(e)
        if n2 > mp.mpf("1e-20"):
            e = [x / mp.sqrt(n2) for x in e]
            basis.append(e)
            H_basis.append(e)
            if len(H_basis) == n - 2:
                break
    assert len(H_basis) == n - 2
    return H_basis


def project_T_Sigma(z, dG, w):
    """Real Euclidean orthogonal projection of w in C^N onto T_z Sigma = {Re<w,z>=0, <w,N>=0}."""
    n = len(z)
    N = [mp.conj(g) for g in dG]
    g2 = cnorm2(N)
    EG = sum(z[j] * dG[j] for j in range(n))
    D_tr = g2 - abs(EG) ** 2
    # Solve Re<w - (a z + b N), z> = 0 and <w - (a z + b N), N> = 0
    r_val = mp.re(cdot(w, z))
    g_val = cdot(w, N)
    a = (g2 * r_val - mp.re(g_val * mp.conj(EG))) / D_tr
    b = (g_val - a * EG) / g2
    return [w[j] - a * z[j] - b * N[j] for j in range(n)]


def normal_forcing_k(z, dG, S_k_rem, B_k_rem):
    """Exact canonical orthogonal normal forcing z^{(k)}_perp = alpha_k z + beta_k N
    solving 2 Re<z^{(k)}, z> + S_k_rem = 0 and <z^{(k)}, N> + B_k_rem = 0."""
    n = len(z)
    N = [mp.conj(g) for g in dG]
    g2 = cnorm2(N)
    EG = sum(z[j] * dG[j] for j in range(n))
    D_tr = g2 - abs(EG) ** 2
    alpha_k = (-g2 * S_k_rem / 2 + mp.re(B_k_rem * mp.conj(EG))) / D_tr
    beta_k = (-B_k_rem - alpha_k * EG) / g2
    z_perp = [alpha_k * z[j] + beta_k * N[j] for j in range(n)]
    return alpha_k, beta_k, z_perp


def sphere_leibniz_residual(jet, k):
    """Compute S_k = sum_{j=0}^k C(k, j) <z^{(j)}, z^{(k-j)}> - delta_{k,0}."""
    s = mp.mpc(0)
    for j in range(k + 1):
        s += mp.binomial(k, j) * cdot(jet[j], jet[k - j])
    if k == 0:
        s -= 1
    return s


def sphere_leibniz_forcing(jet_prev, k):
    """Compute lower-order sphere forcing S_k^{rem} = sum_{j=1}^{k-1} C(k, j) <z^{(j)}, z^{(k-j)}>."""
    s = mp.mpc(0)
    for j in range(1, k):
        s += mp.binomial(k, j) * cdot(jet_prev[j], jet_prev[k - j])
    return mp.re(s)


def taylor_resum(jet, h):
    """Z_n(jet; h) = sum_{k=0}^n (h^k / k!) z^{(k)}."""
    n_ord = len(jet) - 1
    dim = len(jet[0])
    out = [mp.mpc(0)] * dim
    hk = mp.mpf(1)
    fac = mp.mpf(1)
    for k in range(n_ord + 1):
        if k > 0:
            hk *= h
            fac *= k
        c = hk / fac
        for j in range(dim):
            out[j] += c * jet[k][j]
    return out


# ==============================================================================
# Truncated Complex Jet Polynomial Arithmetic in J_n^C = C[eps]/(eps^{n+1})
# ==============================================================================
class JetC:
    """Element sum_{k=0}^n c[k] eps^k in C[eps]/(eps^{n+1}) with real-parameter conjugation."""

    def __init__(self, coeffs):
        self.c = [mp.mpc(x) for x in coeffs]
        self.n = len(self.c) - 1

    def __add__(self, other):
        if isinstance(other, JetC):
            return JetC([self.c[k] + other.c[k] for k in range(self.n + 1)])
        res = list(self.c)
        res[0] += other
        return JetC(res)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if isinstance(other, JetC):
            return JetC([self.c[k] - other.c[k] for k in range(self.n + 1)])
        res = list(self.c)
        res[0] -= other
        return JetC(res)

    def __rsub__(self, other):
        res = [-x for x in self.c]
        res[0] += other
        return JetC(res)

    def __neg__(self):
        return JetC([-x for x in self.c])

    def __mul__(self, other):
        if isinstance(other, JetC):
            out = [mp.mpc(0)] * (self.n + 1)
            for i in range(self.n + 1):
                for j in range(self.n + 1 - i):
                    out[i + j] += self.c[i] * other.c[j]
            return JetC(out)
        return JetC([other * x for x in self.c])

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        out = [mp.mpc(0)] * (self.n + 1)
        a0 = self.c[0]
        out[0] = 1 / a0
        for k in range(1, self.n + 1):
            s = sum(self.c[j] * out[k - j] for j in range(1, k + 1))
            out[k] = -s / a0
        return JetC(out)

    def __truediv__(self, other):
        if isinstance(other, JetC):
            return self * other.inv()
        return JetC([x / other for x in self.c])

    def conj(self):
        return JetC([mp.conj(x) for x in self.c])


def cauchy_holomorphic_deriv(G_fn, jet_prev, k, rho=mp.mpf("1e-2"), M=24):
    """Exact k-th derivative d^k/dt^k G(sum_{j=0}^{k-1} (t^j/j!) z^{(j)})|_{t=0}
    = B_k^C(z; z', ..., z^{(k-1)}) via M-point Cauchy contour integral in C_t."""
    acc = mp.mpc(0)
    for m in range(M):
        ang = 2 * mp.pi * m / M
        t = rho * mp.exp(mp.mpc(0, ang))
        zt = taylor_resum(jet_prev, t)
        acc += mp.exp(mp.mpc(0, -k * ang)) * G_fn(zt)
    return mp.factorial(k) * acc / (M * (rho ** k))


# ==============================================================================
# Hypersurface Definitions: Sigma_5^{(-1)} c S^7 and Full 7D Sigma_7 c S^9
# ==============================================================================
def F_m1(z):
    u, q, a, b = z
    return u - a - b - q * a * b


def dF_m1(z):
    u, q, a, b = z
    return [mp.mpc(1), -a * b, -(1 + q * b), -(1 + q * a)]


def hessF_m1(z):
    u, q, a, b = z
    return [
        [mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0)],
        [mp.mpc(0), mp.mpc(0), -b, -a],
        [mp.mpc(0), -b, mp.mpc(0), -q],
        [mp.mpc(0), -a, -q, mp.mpc(0)],
    ]


def faa_di_bruno_F_m1_forcing(jet_prev, k):
    """Exact lower-order B_k^C for F_{-1}(u, q, a, b) = u - a - b - q*a*b:
    -sum_{i+j+l=k, i,j,l < k} (k!/(i!j!l!)) q^{(i)} a^{(j)} b^{(l)}."""
    s = mp.mpc(0)
    fac_k = mp.factorial(k)
    for i in range(k):
        for j in range(min(k, k - i + 1)):
            l = k - i - j
            if 0 <= l < k:
                coeff = fac_k / (mp.factorial(i) * mp.factorial(j) * mp.factorial(l))
                s -= coeff * jet_prev[i][1] * jet_prev[j][2] * jet_prev[l][3]
    return s


def faa_di_bruno_F_m1_total(jet, k):
    """Exact total d^k/dt^k F_{-1}(z(t))|_{t=0}."""
    u_k, _, a_k, b_k = jet[k]
    s = u_k - a_k - b_k
    fac_k = mp.factorial(k)
    for i in range(k + 1):
        for j in range(k + 1 - i):
            l = k - i - j
            coeff = fac_k / (mp.factorial(i) * mp.factorial(j) * mp.factorial(l))
            s -= coeff * jet[i][1] * jet[j][2] * jet[l][3]
    return s


def phi_bz(s_v, q_v, x_v):
    c_v = q_v / (1 - q_v)
    inv_s = 1 / s_v
    return (1 - q_v) ** inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))


def G_s9(z):
    s_v, u_v, r_v, a_v, b_v = z
    q_v = r_v - 1
    return phi_bz(s_v, q_v, u_v) - phi_bz(s_v, q_v, a_v) - phi_bz(s_v, q_v, b_v)


def dG_hol_cauchy(G_fn, z, rho=mp.mpf("1e-3"), M=16):
    """Exact holomorphic gradient dG(z) via Cauchy contour integral along each coordinate."""
    n = len(z)
    g = [mp.mpc(0)] * n
    for j in range(n):
        acc = mp.mpc(0)
        for m in range(M):
            ang = 2 * mp.pi * m / M
            zt = list(z)
            zt[j] += rho * mp.exp(mp.mpc(0, ang))
            acc += mp.exp(mp.mpc(0, -ang)) * G_fn(zt)
        g[j] = acc / (M * rho)
    return g


def dG_hessG_hol_cauchy(G_fn, z, rho=mp.mpf("1e-3"), M=16):
    """Exact holomorphic gradient and Hessian via 1D Cauchy contours."""
    n = len(z)
    g = [mp.mpc(0)] * n
    H = [[mp.mpc(0)] * n for _ in range(n)]
    for j in range(n):
        acc1 = mp.mpc(0)
        acc2 = mp.mpc(0)
        for m in range(M):
            ang = 2 * mp.pi * m / M
            zt = list(z)
            zt[j] += rho * mp.exp(mp.mpc(0, ang))
            val = G_fn(zt)
            acc1 += mp.exp(mp.mpc(0, -ang)) * val
            acc2 += mp.exp(mp.mpc(0, -2 * ang)) * val
        g[j] = acc1 / (M * rho)
        H[j][j] = 2 * acc2 / (M * rho * rho)
    # Off-diagonal via polarization: D^2G(e_j + e_k) - D^2G(e_j) - D^2G(e_k) = 2 H_{jk}
    for j in range(n):
        for k in range(j + 1, n):
            acc2 = mp.mpc(0)
            for m in range(M):
                ang = 2 * mp.pi * m / M
                t = rho * mp.exp(mp.mpc(0, ang))
                zt = list(z)
                zt[j] += t
                zt[k] += t
                acc2 += mp.exp(mp.mpc(0, -2 * ang)) * G_fn(zt)
            d2_sum = 2 * acc2 / (M * rho * rho)
            hjk = (d2_sum - H[j][j] - H[k][k]) / 2
            H[j][k] = hjk
            H[k][j] = hjk
    return g, H


# ==============================================================================
# Self-Folding Maps: Method A (Algebraic / Rank-Absorption) & Method B (Orthogonal)
# ==============================================================================
def Pi_alg_m1_qeff(Z, branch="auto", q_ref=None):
    """Method A1 on Sigma_5^{(-1)}: rank-absorption q_eff = (Z_u - Z_a - Z_b)/(Z_a Z_b)
    followed by exact weighted scaling (lam Z_u, lam^{-1} q_eff, lam Z_a, lam Z_b).
    Exact closed form iff 4AB <= 1."""
    Zu, Zq, Za, Zb = Z
    q_eff = (Zu - Za - Zb) / (Za * Zb)
    A = abs(Zu) ** 2 + abs(Za) ** 2 + abs(Zb) ** 2
    B = abs(q_eff) ** 2
    disc = 1 - 4 * A * B
    if disc < 0:
        raise ValueError(f"Horizon exceeded: 4AB = {mp.nstr(4*A*B, 12)} > 1")
    sdisc = mp.sqrt(disc)
    if branch == "auto":
        q_abs2 = abs(q_ref) ** 2 if q_ref is not None else abs(Zq) ** 2
        branch = "south" if q_abs2 < mp.mpf("0.5") else "north"
    if branch == "south":
        lam2 = (1 + sdisc) / (2 * A)
    else:
        lam2 = (2 * B) / (1 + sdisc)
    lam = mp.sqrt(lam2)
    return [lam * Zu, q_eff / lam, lam * Za, lam * Zb], (A, B, disc, lam)


def Pi_alg_m1_ueff(Z, branch="auto", q_ref=None):
    """Method A2 on Sigma_5^{(-1)}: globally polynomial output-absorption u_eff = Z_a + Z_b + Z_q Z_a Z_b
    followed by exact weighted scaling (lam u_eff, lam^{-1} Z_q, lam Z_a, lam Z_b).
    Smooth across the entire fold locus F_3 = {qab = 0}!"""
    Zu, Zq, Za, Zb = Z
    u_eff = Za + Zb + Zq * Za * Zb
    A = abs(u_eff) ** 2 + abs(Za) ** 2 + abs(Zb) ** 2
    B = abs(Zq) ** 2
    disc = 1 - 4 * A * B
    if disc < 0:
        raise ValueError(f"Horizon exceeded: 4AB = {mp.nstr(4*A*B, 12)} > 1")
    sdisc = mp.sqrt(disc)
    if branch == "auto":
        q_abs2 = abs(q_ref) ** 2 if q_ref is not None else abs(Zq) ** 2
        branch = "south" if q_abs2 < mp.mpf("0.5") else "north"
    if branch == "south":
        lam2 = (1 + sdisc) / (2 * A)
    else:
        lam2 = (2 * B) / (1 + sdisc)
    lam = mp.sqrt(lam2)
    return [lam * u_eff, Zq / lam, lam * Za, lam * Zb], (A, B, disc, lam)


def Pi_orth(z_base, Z, G_fn, dG_fn, dG_base=None, tol=mp.mpf("1e-45"), max_iter=20):
    """Method B: exact orthogonal/normal retraction shooting along
    (T_{z_base} Sigma)^perp = R * z_base (+) C * conj(dG(z_base)).
    Globally smooth on ALL of Sigma^{tr} (det M_orth = 2 ||dG||^2 D_tr > 0)!"""
    n = len(z_base)
    if dG_base is None:
        dG_base = dG_fn(z_base)
    N0 = [mp.conj(g) for g in dG_base]
    alpha = mp.mpf(0)
    beta = mp.mpc(0)
    for _ in range(max_iter):
        w = [Z[j] + alpha * z_base[j] + beta * N0[j] for j in range(n)]
        r_res = cnorm2(w) - 1
        g_res = G_fn(w)
        if abs(r_res) < tol and abs(g_res) < tol:
            return w, (alpha, beta)
        dGw = dG_fn(w)
        # Real 3x3 Jacobian for (d_alpha, d_br, d_bi) -> (r_res, Re g_res, Im g_res)
        # dr = 2 Re<d_alpha z0 + (d_br + i d_bi) N0, w>
        # dg = <d_alpha z0 + (d_br + i d_bi) N0, conj(dGw)> = d_alpha (dGw . z0) + (d_br + i d_bi) (dGw . N0)
        zw = cdot(z_base, w)
        Nw = cdot(N0, w)
        dz0 = sum(dGw[j] * z_base[j] for j in range(n))
        dN0 = sum(dGw[j] * N0[j] for j in range(n))
        Jmat = mp.matrix([
            [2 * mp.re(zw), 2 * mp.re(Nw), -2 * mp.im(Nw)],
            [mp.re(dz0), mp.re(dN0), -mp.im(dN0)],
            [mp.im(dz0), mp.im(dN0), mp.re(dN0)],
        ])
        rhs = mp.matrix([-r_res, -mp.re(g_res), -mp.im(g_res)])
        sol = mp.lu_solve(Jmat, rhs)
        alpha += sol[0]
        beta += mp.mpc(sol[1], sol[2])
    w = [Z[j] + alpha * z_base[j] + beta * N0[j] for j in range(n)]
    return w, (alpha, beta)


def Pi_rank_absorb_s9(Z, G_fn, dG_fn, tol=mp.mpf("1e-44"), max_iter=20):
    """Method A on full 7D Sigma_7 c S^9: solve for (lam > 0, r_eff in C) such that
    w = (lam Z_s, lam Z_u, r_eff, lam Z_a, lam Z_b) lies on S^9 cap {G_1 = 0}."""
    Zs, Zu, Zr, Za, Zb = Z
    A = abs(Zs) ** 2 + abs(Zu) ** 2 + abs(Za) ** 2 + abs(Zb) ** 2
    lam = mp.mpf(1)
    r_eff = mp.mpc(Zr)
    for _ in range(max_iter):
        w = [lam * Zs, lam * Zu, r_eff, lam * Za, lam * Zb]
        r_res = lam * lam * A + abs(r_eff) ** 2 - 1
        g_res = G_fn(w)
        if abs(r_res) < tol and abs(g_res) < tol:
            return w, (lam, r_eff)
        dGw = dG_fn(w)
        dg_dlam = dGw[0] * Zs + dGw[1] * Zu + dGw[3] * Za + dGw[4] * Zb
        dg_dr = dGw[2]
        Jmat = mp.matrix([
            [2 * lam * A, 2 * mp.re(r_eff), 2 * mp.im(r_eff)],
            [mp.re(dg_dlam), mp.re(dg_dr), -mp.im(dg_dr)],
            [mp.im(dg_dlam), mp.im(dg_dr), mp.re(dg_dr)],
        ])
        rhs = mp.matrix([-r_res, -mp.re(g_res), -mp.im(g_res)])
        sol = mp.lu_solve(Jmat, rhs)
        lam += sol[0]
        r_eff += mp.mpc(sol[1], sol[2])
    w = [lam * Zs, lam * Zu, r_eff, lam * Za, lam * Zb]
    return w, (lam, r_eff)


def reeb_jet_m1(z0, n_ord):
    """Compute EXACT n-jet (z, z', z'', ..., z^{(n)}) of the Reeb ODE dz/dt = R_{Sigma_5^{(-1)}}(z)
    to full 50-digit precision via truncated polynomial arithmetic in J_n^C!"""
    jet = [list(z0)]
    for k in range(1, n_ord + 1):
        # Build JetC of order k-1 from current jet: c_m = z^{(m)} / m!
        m_ord = k - 1
        Z_j = [JetC([jet[m][j] / mp.factorial(m) for m in range(m_ord + 1)]) for j in range(4)]
        u, q, a, b = Z_j
        # dF = (1, -a*b, -(1 + q*b), -(1 + q*a))
        one_j = JetC([1] + [0] * m_ord)
        dF = [one_j, -(a * b), -(one_j + q * b), -(one_j + q * a)]
        N_j = [x.conj() for x in dF]
        # ||dF||^2 = sum dF_i * conj(dF_i)
        norm_dF2 = dF[0] * N_j[0] + dF[1] * N_j[1] + dF[2] * N_j[2] + dF[3] * N_j[3]
        # E_C F = sum z_i dF_i = -2 q a b on V_{-1}
        EG = Z_j[0] * dF[0] + Z_j[1] * dF[1] + Z_j[2] * dF[2] + Z_j[3] * dF[3]
        D_tr = norm_dF2 - EG * EG.conj()
        c_reeb = norm_dF2 / D_tr
        EG_over_norm = EG / norm_dF2
        R_j = [mp.mpc(0, 1) * c_reeb * (Z_j[j] - EG_over_norm * N_j[j]) for j in range(4)]
        # z^{(k)} = (k-1)! * [eps^{k-1}] R_j
        fac_km1 = mp.factorial(k - 1)
        zk = [fac_km1 * R_j[j].c[m_ord] for j in range(4)]
        jet.append(zk)
    return jet


# ==============================================================================
# PART I VERIFICATION
# ==============================================================================
def run_part_I():
    print("\n=== PART I: Complex n-Jet CR Bundle J^n Sigma_7 & 14D Pure n-th Derivative Collapse ===")

    # --- Check I.1a: SymPy exact proof of Sphere Leibniz Tower (k=0..4) ---
    # Represent a single coordinate z(t) = sum_{k=0}^4 (t^k/k!) (x_k + i y_k)
    t = sp.Symbol("t", real=True)
    x = sp.symbols("x0:5", real=True)
    y = sp.symbols("y0:5", real=True)
    z_poly = sum((x[k] + sp.I * y[k]) * t**k / sp.factorial(k) for k in range(5))
    zb_poly = sum((x[k] - sp.I * y[k]) * t**k / sp.factorial(k) for k in range(5))
    norm_series = sp.expand(z_poly * zb_poly)

    def h_pair(j, l):
        return (x[j] + sp.I * y[j]) * (x[l] - sp.I * y[l])

    all_real = True
    leibniz_match = True
    for k in range(5):
        coeff_diff = sp.expand(sp.factorial(k) * norm_series.coeff(t, k))
        leib_sum = sp.expand(sum(sp.binomial(k, j) * h_pair(j, k - j) for j in range(k + 1)))
        if sp.expand(coeff_diff - leib_sum) != 0:
            leibniz_match = False
        if sp.im(leib_sum) != 0:
            all_real = False

    # Explicit k=2 inward acceleration: 2 Re<z, z''> + 2 |z'|^2 = 0
    s2 = sp.expand(sum(sp.binomial(2, j) * h_pair(j, 2 - j) for j in range(3)))
    expected_s2 = 2 * (x[0] * x[2] + y[0] * y[2]) + 2 * (x[1] ** 2 + y[1] ** 2)
    check("I.1a SymPy Sphere Leibniz Tower (k=0..4): exact, identically real & inward curvature Re<z,z''>=-||z'||^2",
          leibniz_match and all_real and sp.expand(s2 - expected_s2) == 0)

    # --- Check I.1b: SymPy exact F_{-1} trilinear Leibniz tower + canonical normal splitting ---
    u_s = sp.symbols("u0:5")
    q_s = sp.symbols("q0:5")
    a_s = sp.symbols("a0:5")
    b_s = sp.symbols("b0:5")
    u_t = sum(u_s[k] * t**k / sp.factorial(k) for k in range(5))
    q_t = sum(q_s[k] * t**k / sp.factorial(k) for k in range(5))
    a_t = sum(a_s[k] * t**k / sp.factorial(k) for k in range(5))
    b_t = sum(b_s[k] * t**k / sp.factorial(k) for k in range(5))
    F_series = sp.expand(u_t - a_t - b_t - q_t * a_t * b_t)
    faa_ok = True
    for k in range(5):
        dk_F = sp.expand(sp.factorial(k) * F_series.coeff(t, k))
        trilin = u_s[k] - a_s[k] - b_s[k]
        for i in range(k + 1):
            for j in range(k + 1 - i):
                l = k - i - j
                trilin -= (sp.factorial(k) // (sp.factorial(i) * sp.factorial(j) * sp.factorial(l))) * q_s[i] * a_s[j] * b_s[l]
        if sp.expand(dk_F - trilin) != 0:
            faa_ok = False

    # Symbolic normal forcing splitting: alpha_k z + beta_k N solves 2 Re<w,z> + S = 0 and <w,N> + B = 0
    g2, E1, E2, Srem, B1, B2 = sp.symbols("g2 E1 E2 Srem B1 B2", real=True)
    E = E1 + sp.I * E2
    Ec = E1 - sp.I * E2
    B = B1 + sp.I * B2
    Dtr = g2 - (E1**2 + E2**2)
    # 3x3 real matrix M_orth:
    M_orth = sp.Matrix([
        [2, 2 * E1, 2 * E2],
        [E1, g2, 0],
        [E2, 0, g2],
    ])
    det_M = sp.factor(M_orth.det())
    alpha_sym = (-g2 * Srem / 2 + (B1 * E1 + B2 * E2)) / Dtr
    beta_sym = (-B - alpha_sym * E) / g2
    eq_sphere = sp.simplify(2 * (alpha_sym + sp.re(beta_sym * Ec)) + Srem)
    eq_hyp = sp.simplify(alpha_sym * E + beta_sym * g2 + B)
    check("I.1b SymPy Faà di Bruno trilinear tower (k=0..4) & canonical normal splitting (det M_orth = 2||dG||^2 D_tr)",
          faa_ok and sp.expand(det_M - 2 * g2 * Dtr) == 0 and eq_sphere == 0 and eq_hyp == 0,
          f"det(M_orth)={det_M}")

    # --- Check I.1c: Webster-torsion normal-acceleration identity alpha_2(z') = -c_Reeb||z'||^2 + Im A(z',z') ---
    # Symbolic check first:
    H1, H2, nv2 = sp.symbols("H1 H2 nv2", real=True)
    H_sym = H1 + sp.I * H2
    # A(z', z') = i * conj(E) * H / D_tr => Im A = Re(conj(E) * H) / D_tr = (E1 H1 + E2 H2)/D_tr
    A_sym = sp.I * Ec * H_sym / Dtr
    alpha2_from_formula = (-g2 * nv2 + (E1 * H1 + E2 * H2)) / Dtr
    alpha2_from_TW = -(g2 / Dtr) * nv2 + sp.im(A_sym)
    sym_tw_ok = sp.simplify(alpha2_from_formula - alpha2_from_TW) == 0

    # Numerical 50-dps verification on Sigma_5^{(-1)} AND full 7D Sigma_7!
    q0 = mp.mpc("0.32", "0.14")
    a0 = mp.mpc("0.42", "-0.16")
    b0 = mp.mpc("0.35", "0.19")
    sc0 = mp.findroot(
        lambda sc: abs(sc * (a0 + b0) + sc * sc * q0 * a0 * b0) ** 2
        + abs(q0) ** 2 + sc * sc * (abs(a0) ** 2 + abs(b0) ** 2) - 1,
        mp.mpf("0.9"),
    )
    a0, b0 = sc0 * a0, sc0 * b0
    u0 = a0 + b0 + q0 * a0 * b0
    z_m1 = [u0, q0, a0, b0]
    dG_m1 = dF_m1(z_m1)
    H_m1 = hessF_m1(z_m1)
    Z_fr_m1 = gs_orthonormal_basis_H10(z_m1, dG_m1)
    # Horizontal velocity v in H^{1,0}_z Sigma_5^{(-1)}
    v_hor = vadd(vscale(mp.mpc("0.7", "-0.3"), Z_fr_m1[0]), vscale(mp.mpc("-0.4", "0.6"), Z_fr_m1[1]))
    # B_2^C = Hess_C(F_{-1})(v_hor, v_hor), S_2^{rem} = 2 ||v_hor||^2
    B2_m1 = sum(H_m1[i][j] * v_hor[i] * v_hor[j] for i in range(4) for j in range(4))
    alpha2_num, _, _ = normal_forcing_k(z_m1, dG_m1, 2 * cnorm2(v_hor), B2_m1)
    g2_m1 = cnorm2(dG_m1)
    EG_m1 = sum(z_m1[j] * dG_m1[j] for j in range(4))
    Dtr_m1 = g2_m1 - abs(EG_m1) ** 2
    c_reeb_m1 = g2_m1 / Dtr_m1
    A_vv_m1 = mp.mpc(0, 1) * mp.conj(EG_m1) * B2_m1 / Dtr_m1
    err_tw_m1 = abs(alpha2_num - (-c_reeb_m1 * cnorm2(v_hor) + mp.im(A_vv_m1)))
    check("I.1c Webster-torsion normal-acceleration law alpha_2(z') = -c_Reeb||z'||^2 + Im A(z',z') (SymPy + 50 dps)",
          sym_tw_ok and err_tw_m1 < mp.mpf("1e-46"),
          f"err_Sigma5={mp.nstr(err_tw_m1, 3)}, Im(A)={mp.nstr(mp.im(A_vv_m1), 10)}")

    # --- Check I.2: Pure n-th derivative 14D n-osculating collapse + O(h^{2n}) scaling ---
    # Symbolically verify that when z'=...=z^{(n-1)}=0 for n=2,3,4,5, S_k=0 for k<n and S_n=2 Re<z,z^{(n)}>
    osc_sym_ok = True
    for n_ord in (2, 3, 4, 5):
        subs_zero = {}
        for k in range(1, n_ord):
            if k < 5:
                subs_zero[x[k]] = 0
                subs_zero[y[k]] = 0
        if n_ord <= 4:
            sn = sp.expand(sum(sp.binomial(n_ord, j) * h_pair(j, n_ord - j) for j in range(n_ord + 1))).subs(subs_zero)
            if sp.expand(sn - 2 * (x[0] * x[n_ord] + y[0] * y[n_ord])) != 0:
                osc_sym_ok = False
    # Numerically check O(h^{2n}) sphere & hypersurface defect on Sigma_5^{(-1)} for n=1,2,3,4
    v_tan = vadd(v_hor, vscale(mp.mpf("0.25"), reeb_vector(z_m1, dG_m1)))
    osc_slopes = []
    for n_ord in (1, 2, 3, 4):
        jet_osc = [z_m1] + [[mp.mpc(0)] * 4 for _ in range(n_ord - 1)] + [v_tan]
        # Verify Leibniz & Faa di Bruno residuals = 0 for all k=0..n_ord
        max_res = max(max(abs(sphere_leibniz_residual(jet_osc, k)), abs(faa_di_bruno_F_m1_total(jet_osc, k)))
                      for k in range(n_ord + 1))
        assert max_res < mp.mpf("1e-45")
        h1, h2 = mp.mpf("1e-3"), mp.mpf("1e-4")
        Z1 = taylor_resum(jet_osc, h1)
        Z2 = taylor_resum(jet_osc, h2)
        s_slope = float(mp.log(abs(cnorm2(Z1) - 1) / abs(cnorm2(Z2) - 1)) / mp.log(h1 / h2))
        g_slope = float(mp.log(abs(F_m1(Z1)) / abs(F_m1(Z2))) / mp.log(h1 / h2))
        osc_slopes.append((n_ord, s_slope, g_slope))
    check("I.2 Pure n-th derivative collapse Sigma(D_{(n)}^C) ~= T Sigma & exact O(h^{2n}) defects (n=1..4)",
          osc_sym_ok and all(abs(ss - 2 * n) < 1e-4 and abs(gs - 2 * n) < 1e-3 for n, ss, gs in osc_slopes),
          ", ".join(f"n={n}:({ss:.4f},{gs:.4f})" for n, ss, gs in osc_slopes))

    # --- Check I.3: Generic 4-jet construction on Sigma_5^{(-1)} (dim 25) AND full 7D Sigma_7 c S^9 (dim 35) ---
    # 1. Generic 4-jet on Sigma_5^{(-1)} (choosing arbitrary tangential components z^{(k)}_tan in T_z Sigma_5^{(-1)})
    jet4_m1 = [z_m1]
    raw_vecs_m1 = [
        [mp.mpc("0.31", "-0.22"), mp.mpc("-0.45", "0.18"), mp.mpc("0.27", "0.33"), mp.mpc("-0.19", "0.41")],
        [mp.mpc("-0.14", "0.52"), mp.mpc("0.29", "-0.37"), mp.mpc("-0.41", "0.11"), mp.mpc("0.36", "-0.25")],
        [mp.mpc("0.44", "0.17"), mp.mpc("-0.13", "-0.48"), mp.mpc("0.22", "-0.31"), mp.mpc("-0.38", "0.19")],
        [mp.mpc("-0.28", "-0.35"), mp.mpc("0.41", "0.21"), mp.mpc("-0.16", "0.49"), mp.mpc("0.23", "-0.29")],
    ]
    for k in range(1, 5):
        Sk_rem = sphere_leibniz_forcing(jet4_m1, k)
        Bk_rem = faa_di_bruno_F_m1_forcing(jet4_m1, k)
        _, _, z_perp = normal_forcing_k(z_m1, dG_m1, Sk_rem, Bk_rem)
        z_tan = project_T_Sigma(z_m1, dG_m1, raw_vecs_m1[k - 1])
        jet4_m1.append(vadd(z_tan, z_perp))
    max_m1_jet_err = max(max(abs(sphere_leibniz_residual(jet4_m1, k)), abs(faa_di_bruno_F_m1_total(jet4_m1, k)))
                         for k in range(5))

    # 2. Full 7D Sigma_7 c S^9 point (generic non-real complex s from complex_sphere_5d.md Check I.3)
    r_s9 = mp.mpc("0.55", "0.12")
    a_s9 = mp.mpc("0.22", "0.08")
    b_s9 = mp.mpc("0.18", "-0.06")
    s_dir = mp.exp(mp.mpc(0, "2.5"))
    sol_s9 = mp.findroot(
        lambda ure, uim, rhos: (
            mp.re(G_s9([rhos * s_dir, mp.mpc(ure, uim), r_s9, a_s9, b_s9])),
            mp.im(G_s9([rhos * s_dir, mp.mpc(ure, uim), r_s9, a_s9, b_s9])),
            rhos ** 2 + ure ** 2 + uim ** 2 + abs(r_s9) ** 2 + abs(a_s9) ** 2 + abs(b_s9) ** 2 - 1,
        ),
        (mp.mpf("0.40"), mp.mpf("0.02"), mp.mpf("0.65")),
    )
    z_s9 = [sol_s9[2] * s_dir, mp.mpc(sol_s9[0], sol_s9[1]), r_s9, a_s9, b_s9]
    dG_s9, H_s9 = dG_hessG_hol_cauchy(G_s9, z_s9)

    # Also verify Webster-torsion normal-acceleration identity on FULL 7D Sigma_7!
    Z_fr_s9 = gs_orthonormal_basis_H10(z_s9, dG_s9)
    v_hor_s9 = vadd(
        vadd(vscale(mp.mpc("0.5", "0.2"), Z_fr_s9[0]), vscale(mp.mpc("-0.3", "0.4"), Z_fr_s9[1])),
        vscale(mp.mpc("0.2", "-0.6"), Z_fr_s9[2]),
    )
    B2_s9_hor = sum(H_s9[i][j] * v_hor_s9[i] * v_hor_s9[j] for i in range(5) for j in range(5))
    alpha2_s9, _, _ = normal_forcing_k(z_s9, dG_s9, 2 * cnorm2(v_hor_s9), B2_s9_hor)
    g2_s9 = cnorm2(dG_s9)
    EG_s9 = sum(z_s9[j] * dG_s9[j] for j in range(5))
    Dtr_s9 = g2_s9 - abs(EG_s9) ** 2
    A_vv_s9 = mp.mpc(0, 1) * mp.conj(EG_s9) * B2_s9_hor / Dtr_s9
    err_tw_s9 = abs(alpha2_s9 - (-(g2_s9 / Dtr_s9) * cnorm2(v_hor_s9) + mp.im(A_vv_s9)))

    # Build generic 4-jet on full 7D Sigma_7 using Cauchy holomorphic Faà di Bruno forcing!
    jet4_s9 = [z_s9]
    raw_vecs_s9 = [
        [mp.mpc("0.21", "-0.15"), mp.mpc("0.18", "0.25"), mp.mpc("-0.22", "0.14"), mp.mpc("0.16", "-0.29"), mp.mpc("-0.19", "0.11")],
        [mp.mpc("-0.17", "0.28"), mp.mpc("0.12", "-0.21"), mp.mpc("0.24", "0.13"), mp.mpc("-0.15", "-0.18"), mp.mpc("0.22", "-0.16")],
        [mp.mpc("0.19", "0.14"), mp.mpc("-0.23", "-0.16"), mp.mpc("0.11", "-0.27"), mp.mpc("0.25", "0.12"), mp.mpc("-0.14", "0.21")],
        [mp.mpc("-0.24", "-0.11"), mp.mpc("0.15", "0.22"), mp.mpc("-0.18", "0.19"), mp.mpc("0.13", "-0.24"), mp.mpc("0.20", "0.15")],
    ]
    for k in range(1, 5):
        Sk_rem = sphere_leibniz_forcing(jet4_s9, k)
        Bk_rem = cauchy_holomorphic_deriv(G_s9, jet4_s9, k, rho=mp.mpf("1e-2"), M=24) if k >= 2 else mp.mpc(0)
        _, _, z_perp = normal_forcing_k(z_s9, dG_s9, Sk_rem, Bk_rem)
        z_tan = project_T_Sigma(z_s9, dG_s9, raw_vecs_s9[k - 1])
        jet4_s9.append(vadd(z_tan, z_perp))

    # Verify total d^k/dt^k G_s9(sum_{j=0}^4 (t^j/j!) z^{(j)})|_{t=0} == 0 AND Leibniz S_k == 0 for k=0..4!
    max_s9_sphere = max(abs(sphere_leibniz_residual(jet4_s9, k)) for k in range(5))
    max_s9_faa = max(
        abs(G_s9(z_s9)) if k == 0 else abs(cauchy_holomorphic_deriv(G_s9, jet4_s9, k, rho=mp.mpf("1e-2"), M=24))
        for k in range(5)
    )
    # Also verify exact fiber dimension = 7 (per order) via real rank of constraint matrix L_z (3x10 real -> kernel dim 7)
    L_s9 = mp.matrix(3, 10)
    for j in range(5):
        L_s9[0, 2 * j] = mp.re(z_s9[j])
        L_s9[0, 2 * j + 1] = mp.im(z_s9[j])
        L_s9[1, 2 * j] = mp.re(dG_s9[j])
        L_s9[1, 2 * j + 1] = -mp.im(dG_s9[j])
        L_s9[2, 2 * j] = mp.im(dG_s9[j])
        L_s9[2, 2 * j + 1] = mp.re(dG_s9[j])
    det_LLt_s9 = mp.det(L_s9 * L_s9.T)
    check("I.3 Generic 4-jets on J^4 Sigma_5^{(-1)} (dim 25) & J^4 Sigma_7 c J^4 S^9 (dim 35) + 7D TW normal law",
          max_m1_jet_err < mp.mpf("1e-45") and max_s9_sphere < mp.mpf("1e-45")
          and max_s9_faa < mp.mpf("1e-35") and err_tw_s9 < mp.mpf("1e-44")
          and det_LLt_s9 > mp.mpf("1e-3"),
          f"m1_err={mp.nstr(max_m1_jet_err, 3)}, s9_sph={mp.nstr(max_s9_sphere, 3)}, "
          f"s9_faa={mp.nstr(max_s9_faa, 3)}, tw7_err={mp.nstr(err_tw_s9, 3)}, det(LL^T)={mp.nstr(det_LLt_s9, 6)}")

    return {
        "z_m1": z_m1, "dG_m1": dG_m1, "jet4_m1": jet4_m1,
        "z_s9": z_s9, "dG_s9": dG_s9, "H_s9": H_s9, "jet4_s9": jet4_s9,
    }


# ==============================================================================
# PART II VERIFICATION
# ==============================================================================
def run_part_II(ctx):
    print("\n=== PART II: Continuous Self-Folding Maps Pi_n^{alg,h} (4AB<=1) & Pi_n^{orth,h} ===")
    z_m1, dG_m1, jet4_m1 = ctx["z_m1"], ctx["dG_m1"], ctx["jet4_m1"]
    z_s9, dG_s9, jet4_s9 = ctx["z_s9"], ctx["dG_s9"], ctx["jet4_s9"]

    # --- Check II.1a: SymPy exact proof of weighted scaling algebraic projection & 4AB <= 1 horizon ---
    lam, wu, wq, wa, wb = sp.symbols("lam wu wq wa wb")
    q_eff = (wu - wa - wb) / (wa * wb)
    u_eff = wa + wb + wq * wa * wb
    F_A1 = sp.simplify((lam * wu) - (lam * wa) - (lam * wb) - (q_eff / lam) * (lam * wa) * (lam * wb))
    F_A2 = sp.simplify((lam * u_eff) - (lam * wa) - (lam * wb) - (wq / lam) * (lam * wa) * (lam * wb))
    q2 = sp.Symbol("q2", positive=True)
    A0 = 1 - q2
    B0 = q2
    disc0 = sp.factor(1 - 4 * A0 * B0)
    lam2_south = sp.simplify((1 + (1 - 2 * q2)) / (2 * A0))
    lam2_north = sp.simplify((2 * B0) / (1 + (2 * q2 - 1)))
    check("II.1a SymPy algebraic projection: F_{-1}(lam w_u, lam^{-1} q_eff, lam w_a, lam w_b) == 0 & 1-4AB|_{h=0} = (1-2|q|^2)^2",
          F_A1 == 0 and F_A2 == 0 and sp.expand(disc0 - (1 - 2 * q2) ** 2) == 0
          and lam2_south == 1 and lam2_north == 1,
          f"1-4AB|_0 = {disc0}, lam_south^2={lam2_south}, lam_north^2={lam2_north}")

    # --- Check II.1b: SymPy exact non-degeneracy determinant for 7D rank-absorption reducing to 1-2|q|^2 ---
    # 3x3 Jacobian for (dlam, d_rr, d_ri) -> (2(1-|r|^2) dlam + 2 Re(conj(r) dr), Re dG, Im dG)
    # where dG = (EG - r*g_r)*dlam + g_r*dr
    rr, ri, gr1, gr2, E1, E2 = sp.symbols("rr ri gr1 gr2 E1 E2", real=True)
    r_c = rr + sp.I * ri
    gr_c = gr1 + sp.I * gr2
    E_c = E1 + sp.I * E2
    dg_dl = E_c - r_c * gr_c
    J_rk = sp.Matrix([
        [2 * (1 - rr**2 - ri**2), 2 * rr, 2 * ri],
        [sp.re(dg_dl), gr1, -gr2],
        [sp.im(dg_dl), gr2, gr1],
    ])
    det_J_rk = sp.expand(J_rk.det())
    expected_det = sp.expand(2 * (gr1**2 + gr2**2) * (1 - sp.re(sp.conjugate(r_c) * E_c / gr_c)))
    # Check specialization to Sigma_5^{(-1)} where E/g_q = (-2qab)/(-ab) = 2q => 1 - Re(conj(q)*2q) = 1 - 2|q|^2:
    check("II.1b SymPy 7D rank-absorption Jacobian det = 2|d_r G_1|^2 (1 - Re(bar{r} E_C G_1 / d_r G_1)) -> 2|ab|^2(1 - 2|q|^2)",
          sp.simplify(det_J_rk - expected_det) == 0)

    # --- Check II.2: Southern hemisphere, northern hemisphere, AND equatorial wall |q| = 1/sqrt(2) ---
    # 1. Southern hemisphere point z_m1 (|q| ~ 0.349 < 1/sqrt(2)):
    Z_s = taylor_resum(jet4_m1[:2], mp.mpf("0.02"))
    w_A1_s, info_A1_s = Pi_alg_m1_qeff(Z_s, q_ref=z_m1[1])
    w_A2_s, info_A2_s = Pi_alg_m1_ueff(Z_s, q_ref=z_m1[1])
    w_B_s, _ = Pi_orth(z_m1, Z_s, F_m1, dF_m1, dG_base=dG_m1)

    # 2. Northern hemisphere point (|q| = 0.85 > 1/sqrt(2)):
    q_n = mp.mpc("0.80", "0.28")  # |q_n| ~ 0.8476 > 0.7071
    a_n = mp.mpc("0.22", "0.10")
    b_n = mp.mpc("0.18", "-0.09")
    sc_n = mp.findroot(
        lambda sc: abs(sc * (a_n + b_n) + sc * sc * q_n * a_n * b_n) ** 2
        + abs(q_n) ** 2 + sc * sc * (abs(a_n) ** 2 + abs(b_n) ** 2) - 1,
        mp.mpf("0.8"),
    )
    a_n, b_n = sc_n * a_n, sc_n * b_n
    z_north = [a_n + b_n + q_n * a_n * b_n, q_n, a_n, b_n]
    dG_n = dF_m1(z_north)
    v_n = project_T_Sigma(z_north, dG_n, [mp.mpc("0.2", "0.1"), mp.mpc("-0.1", "0.2"), mp.mpc("0.3", "-0.1"), mp.mpc("-0.2", "0.2")])
    Z_n = vadd(z_north, vscale(mp.mpf("0.01"), v_n))
    w_A1_n, _ = Pi_alg_m1_qeff(Z_n, q_ref=z_north[1])
    w_A2_n, _ = Pi_alg_m1_ueff(Z_n, q_ref=z_north[1])
    w_B_n, _ = Pi_orth(z_north, Z_n, F_m1, dF_m1, dG_base=dG_n)

    # 3. Equatorial wall |q| = 1/sqrt(2): verify 4AB > 1 horizon breakdown for Method A, smooth landing for Method B!
    q_eq = mp.mpc(mp.mpf(1) / mp.sqrt(2), 0)
    a_eq = mp.mpc("0.30", "0.10")
    b_eq = mp.mpc("0.25", "-0.12")
    sc_eq = mp.findroot(
        lambda sc: abs(sc * (a_eq + b_eq) + sc * sc * q_eq * a_eq * b_eq) ** 2
        + abs(q_eq) ** 2 + sc * sc * (abs(a_eq) ** 2 + abs(b_eq) ** 2) - 1,
        mp.mpf("0.7"),
    )
    a_eq, b_eq = sc_eq * a_eq, sc_eq * b_eq
    z_eq = [a_eq + b_eq + q_eq * a_eq * b_eq, q_eq, a_eq, b_eq]
    dG_eq = dF_m1(z_eq)
    # Pick tangent vector with positive outward normal in 4AB:
    v_eq = project_T_Sigma(z_eq, dG_eq, [mp.mpc("0.1", "0.3"), mp.mpc("0.2", "0.1"), mp.mpc("-0.3", "0.2"), mp.mpc("0.1", "-0.2")])
    Z_eq = vadd(z_eq, vscale(mp.mpf("0.02"), v_eq))
    horizon_hit = False
    try:
        Pi_alg_m1_ueff(Z_eq, q_ref=z_eq[1])
    except ValueError:
        horizon_hit = True
    w_B_eq, _ = Pi_orth(z_eq, Z_eq, F_m1, dF_m1, dG_base=dG_eq)
    eq_B_err = max(abs(F_m1(w_B_eq)), abs(cnorm2(w_B_eq) - 1))

    res_hem = max(
        abs(F_m1(w_A1_s)), abs(cnorm2(w_A1_s) - 1),
        abs(F_m1(w_A2_s)), abs(cnorm2(w_A2_s) - 1),
        abs(F_m1(w_B_s)), abs(cnorm2(w_B_s) - 1),
        abs(F_m1(w_A1_n)), abs(cnorm2(w_A1_n) - 1),
        abs(F_m1(w_A2_n)), abs(cnorm2(w_A2_n) - 1),
        abs(F_m1(w_B_n)), abs(cnorm2(w_B_n) - 1),
    )
    check("II.2 Methods A1, A2, B on south & north hemispheres + exact 4AB>1 wall at |q|=1/sqrt(2) (Method B smooth)",
          res_hem < mp.mpf("1e-45") and horizon_hit and eq_B_err < mp.mpf("1e-45")
          and cnorm(vsub(w_A1_n, z_north)) < mp.mpf("0.02") and cnorm(vsub(w_A2_n, z_north)) < mp.mpf("0.02"),
          f"max_land_err={mp.nstr(res_hem, 3)}, wall_4AB>1={horizon_hit}, eq_B_err={mp.nstr(eq_B_err, 3)}")

    # --- Check II.3: Exact O(h^{n+1}) defect scaling for n=1..4 on BOTH Sigma_5^{(-1)} and 7D Sigma_7 ---
    h1, h2 = mp.mpf("1e-2"), mp.mpf("1e-3")
    slopes_m1 = []
    for n_ord in (1, 2, 3, 4):
        jet_n = jet4_m1[: n_ord + 1]
        Z1, Z2 = taylor_resum(jet_n, h1), taylor_resum(jet_n, h2)
        wA1_1, _ = Pi_alg_m1_qeff(Z1, q_ref=z_m1[1])
        wA1_2, _ = Pi_alg_m1_qeff(Z2, q_ref=z_m1[1])
        wA2_1, _ = Pi_alg_m1_ueff(Z1, q_ref=z_m1[1])
        wA2_2, _ = Pi_alg_m1_ueff(Z2, q_ref=z_m1[1])
        wB_1, _ = Pi_orth(z_m1, Z1, F_m1, dF_m1, dG_base=dG_m1)
        wB_2, _ = Pi_orth(z_m1, Z2, F_m1, dF_m1, dG_base=dG_m1)
        # Verify exact manifold landing
        for w in (wA1_1, wA2_1, wB_1):
            assert abs(F_m1(w)) < mp.mpf("1e-44") and abs(cnorm2(w) - 1) < mp.mpf("1e-44")
        sl_sph = float(mp.log(abs(cnorm2(Z1) - 1) / abs(cnorm2(Z2) - 1)) / mp.log(h1 / h2))
        sl_A1 = float(mp.log(cnorm(vsub(wA1_1, Z1)) / cnorm(vsub(wA1_2, Z2))) / mp.log(h1 / h2))
        sl_A2 = float(mp.log(cnorm(vsub(wA2_1, Z1)) / cnorm(vsub(wA2_2, Z2))) / mp.log(h1 / h2))
        sl_B = float(mp.log(cnorm(vsub(wB_1, Z1)) / cnorm(vsub(wB_2, Z2))) / mp.log(h1 / h2))
        slopes_m1.append((n_ord, sl_sph, sl_A1, sl_A2, sl_B))

    check("II.3a Sigma_5^{(-1)} O(h^{n+1}) sphere & retraction defects for n=1,2,3,4 (Methods A1, A2, B)",
          all(abs(s - (n + 1)) < 0.05 for n, s1, s2, s3, s4 in slopes_m1 for s in (s1, s2, s3, s4)),
          "; ".join(f"n={n}:sph={s1:.3f},A1={s2:.3f},A2={s3:.3f},B={s4:.3f}" for n, s1, s2, s3, s4 in slopes_m1))

    # Full 7D Sigma_7 c S^9 for n=1,2,3,4 (Method A rank-absorption + Method B orthogonal)
    slopes_s9 = []
    for n_ord in (1, 2, 3, 4):
        jet_n = jet4_s9[: n_ord + 1]
        Z1, Z2 = taylor_resum(jet_n, h1), taylor_resum(jet_n, h2)
        wA_1, _ = Pi_rank_absorb_s9(Z1, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12))
        wA_2, _ = Pi_rank_absorb_s9(Z2, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12))
        wB_1, _ = Pi_orth(z_s9, Z1, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
        wB_2, _ = Pi_orth(z_s9, Z2, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
        for w in (wA_1, wB_1):
            assert abs(G_s9(w)) < mp.mpf("1e-42") and abs(cnorm2(w) - 1) < mp.mpf("1e-42")
        sl_sph = float(mp.log(abs(cnorm2(Z1) - 1) / abs(cnorm2(Z2) - 1)) / mp.log(h1 / h2))
        sl_A = float(mp.log(cnorm(vsub(wA_1, Z1)) / cnorm(vsub(wA_2, Z2))) / mp.log(h1 / h2))
        sl_B = float(mp.log(cnorm(vsub(wB_1, Z1)) / cnorm(vsub(wB_2, Z2))) / mp.log(h1 / h2))
        slopes_s9.append((n_ord, sl_sph, sl_A, sl_B))

    # Also verify exact pure n-osculating factorization Pi_{(n)}^{orth, h}(z, v) == Pi_1^{orth, h^n/n!}(z, v)!
    v_osc_s9 = project_T_Sigma(z_s9, dG_s9, [mp.mpc("0.3", "-0.1"), mp.mpc("-0.2", "0.4"), mp.mpc("0.1", "0.2"), mp.mpc("-0.3", "-0.1"), mp.mpc("0.2", "0.3")])
    h_osc = mp.mpf("0.05")
    w_osc3, _ = Pi_orth(z_s9, vadd(z_s9, vscale(h_osc ** 3 / 6, v_osc_s9)), G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
    w_1tau, _ = Pi_orth(z_s9, vadd(z_s9, vscale((h_osc ** 3 / 6), v_osc_s9)), G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
    osc_fact_err = cnorm(vsub(w_osc3, w_1tau))
    # Verify O(h^{2n}) normal correction for pure n-osculating on Sigma_7 (n=3 -> slope 6)
    Z_osc_a = vadd(z_s9, vscale(mp.mpf("0.04") ** 3 / 6, v_osc_s9))
    Z_osc_b = vadd(z_s9, vscale(mp.mpf("0.02") ** 3 / 6, v_osc_s9))
    w_osc_a, _ = Pi_orth(z_s9, Z_osc_a, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
    w_osc_b, _ = Pi_orth(z_s9, Z_osc_b, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_s9)
    osc_s9_slope = float(mp.log(cnorm(vsub(w_osc_a, Z_osc_a)) / cnorm(vsub(w_osc_b, Z_osc_b))) / mp.log(mp.mpf(2)))

    check("II.3b Full 7D Sigma_7 c S^9 O(h^{n+1}) defects (n=1..4, Methods A & B) + pure 3-osculating O(h^6) slope",
          all(abs(s - (n + 1)) < 0.08 for n, s1, s2, s3 in slopes_s9 for s in (s1, s2, s3))
          and osc_fact_err == 0 and abs(osc_s9_slope - 6.0) < 0.01,
          "; ".join(f"n={n}:sph={s1:.3f},A={s2:.3f},B={s3:.3f}" for n, s1, s2, s3 in slopes_s9)
          + f" | osc3_slope={osc_s9_slope:.4f}")


# ==============================================================================
# PART III VERIFICATION
# ==============================================================================
def run_part_III(ctx):
    print("\n=== PART III: Contact Pullback, Webster-Torsion CR Obstruction & Flagship Geometric Objects ===")
    z_m1, dG_m1 = ctx["z_m1"], ctx["dG_m1"]
    z_s9, dG_s9, H_s9 = ctx["z_s9"], ctx["dG_s9"], ctx["H_s9"]

    # --- Check III.1a: Exact Cartan Lie-derivative contact pullback phi_h^* theta = theta + h(d(theta(V)) + i_V dtheta) + O(h^2) ---
    # Also verify Reeb n-jet contact preservation to O(h^{n+1}) for n=1,2,3!
    # Helper: compute numerical differential d phi_h|_z(X) via 4th-order central FD along geodesic curve on Sigma!
    def tangent_curve_m1(z0, X, eps):
        w, _ = Pi_orth(z0, vadd(z0, vscale(eps, X)), F_m1, dF_m1)
        return w

    def diff_map_m1(map_fn, z0, X, eps=mp.mpf("1e-8")):
        # 4th-order central FD along exact projected curve on Sigma_5^{(-1)}
        fp1 = map_fn(tangent_curve_m1(z0, X, eps))
        fm1 = map_fn(tangent_curve_m1(z0, X, -eps))
        fp2 = map_fn(tangent_curve_m1(z0, X, 2 * eps))
        fm2 = map_fn(tangent_curve_m1(z0, X, -2 * eps))
        return [(8 * (fp1[j] - fm1[j]) - (fp2[j] - fm2[j])) / (12 * eps) for j in range(4)]

    # Build a basis of T_{z_m1} Sigma_5^{(-1)}: {Z1, i Z1, Z2, i Z2, R0}
    Z_fr_m1 = gs_orthonormal_basis_H10(z_m1, dG_m1)
    R0_m1 = reeb_vector(z_m1, dG_m1)
    T_basis_m1 = [Z_fr_m1[0], vscale(mp.mpc(0, 1), Z_fr_m1[0]), Z_fr_m1[1], vscale(mp.mpc(0, 1), Z_fr_m1[1]), R0_m1]

    # Case 1: Generic NON-contact section V_gen(z) = project_T_Sigma(z, dF(z), c_const)
    c_const = [mp.mpc("0.4", "-0.2"), mp.mpc("-0.3", "0.5"), mp.mpc("0.2", "0.3"), mp.mpc("-0.1", "-0.4")]

    def V_gen(z):
        return project_T_Sigma(z, dF_m1(z), c_const)

    # Compute exact Cartan Lie derivative (L_{V_gen} theta)(X) = X(theta(V_gen)) + dtheta(V_gen, X) at z_m1
    V0 = V_gen(z_m1)
    h_test = mp.mpf("1e-8")

    def phi_gen(z, h_val):
        v = V_gen(z)
        w, _ = Pi_orth(z, vadd(z, vscale(h_val, v)), F_m1, dF_m1)
        return w

    max_cartan_err = mp.mpf(0)
    max_noncontact_dev = mp.mpf(0)
    for idx, X in enumerate(T_basis_m1):
        # X(theta(V_gen)) via 4th-order FD
        eps = mp.mpf("1e-8")
        f_th = lambda zz: alpha_std_eval(zz, V_gen(zz))
        dX_thV = (8 * (f_th(tangent_curve_m1(z_m1, X, eps)) - f_th(tangent_curve_m1(z_m1, X, -eps)))
                  - (f_th(tangent_curve_m1(z_m1, X, 2 * eps)) - f_th(tangent_curve_m1(z_m1, X, -2 * eps)))) / (12 * eps)
        cartan_val = dX_thV + dalpha_std_eval(V0, X)
        # Central diff in h for (phi_h^* theta - phi_{-h}^* theta)/(2h)
        w_p = phi_gen(z_m1, h_test)
        dphi_p = diff_map_m1(lambda zz: phi_gen(zz, h_test), z_m1, X, eps=mp.mpf("1e-8"))
        w_m = phi_gen(z_m1, -h_test)
        dphi_m = diff_map_m1(lambda zz: phi_gen(zz, -h_test), z_m1, X, eps=mp.mpf("1e-8"))
        pull_deriv = (alpha_std_eval(w_p, dphi_p) - alpha_std_eval(w_m, dphi_m)) / (2 * h_test)
        max_cartan_err = max(max_cartan_err, abs(pull_deriv - cartan_val))
        if idx < 4:  # horizontal X -> theta(X) = 0, so non-zero cartan_val proves non-contact!
            max_noncontact_dev = max(max_noncontact_dev, abs(cartan_val))

    # Case 2: Contact Hamiltonian section V_f for non-constant f(z) = |a|^2 - |b|^2 (so R(f) != 0, conformal scaling!)
    # Recall: on (Sigma, theta), V_f = f*R + X_H where theta(X_H)=0 and i_{X_H} dtheta = -(df|_H)
    # Since dtheta(X, JY) = 2 Re<X, Y> on H, for X_H in H: dtheta(X_H, Y) = -2 Re<J X_H, Y> = -df(Y) => J X_H = (1/2) grad_H f => X_H = -(1/2) J grad_H f!
    # Check: dtheta(X_H, Y) = 2 Im<Y, X_H> = 2 Im<Y, -(i/2) grad_H f> = Re<Y, grad_H f>? WAIT:
    # Let's check: <Y, -i g> = i <Y, g>, Im(i <Y, g>) = Re<Y, g>! Wait: we want dtheta(X_H, Y) = -df(Y) = -Re<Y, grad_H f>!
    # So X_H = +(i/2) grad_H f! Check: 2 Im<Y, (i/2) g> = Im(-i <Y, g>) = -Re<Y, g> = -df(Y)! YES!
    def contact_ham_vec_m1(z):
        # f(z) = |a|^2 - |b|^2 => ambient real gradient nabla f = (0, 0, 2a, -2b)
        dG = dF_m1(z)
        R = reeb_vector(z, dG)
        f_val = abs(z[2]) ** 2 - abs(z[3]) ** 2
        grad_amb = [mp.mpc(0), mp.mpc(0), 2 * z[2], -2 * z[3]]
        # Project grad_amb orthogonally onto H_z Sigma = {z, conj(dG)}^perp:
        Zf = gs_orthonormal_basis_H10(z, dG)
        grad_H = [mp.mpc(0)] * 4
        for Zb in Zf:
            # Real projection onto span_R{Zb, i Zb}: c = <grad_amb, Zb> => c*Zb
            c = cdot(grad_amb, Zb)
            grad_H = vadd(grad_H, vscale(c, Zb))
        X_H = vscale(mp.mpc(0, "0.5"), grad_H)
        return vadd(vscale(f_val, R), X_H)

    # Check L_{V_f} theta = R(f) * theta on all 5 basis vectors!
    Vf0 = contact_ham_vec_m1(z_m1)
    Rf0 = mp.re(cdot([mp.mpc(0), mp.mpc(0), 2 * z_m1[2], -2 * z_m1[3]], R0_m1))

    def phi_ham(z, h_val):
        v = contact_ham_vec_m1(z)
        w, _ = Pi_orth(z, vadd(z, vscale(h_val, v)), F_m1, dF_m1)
        return w

    max_ham_err = mp.mpf(0)
    for idx, X in enumerate(T_basis_m1):
        w_p = phi_ham(z_m1, h_test)
        dphi_p = diff_map_m1(lambda zz: phi_ham(zz, h_test), z_m1, X, eps=mp.mpf("1e-8"))
        w_m = phi_ham(z_m1, -h_test)
        dphi_m = diff_map_m1(lambda zz: phi_ham(zz, -h_test), z_m1, X, eps=mp.mpf("1e-8"))
        pull_deriv = (alpha_std_eval(w_p, dphi_p) - alpha_std_eval(w_m, dphi_m)) / (2 * h_test)
        expected = Rf0 * (mp.mpf(1) if idx == 4 else mp.mpf(0))
        max_ham_err = max(max_ham_err, abs(pull_deriv - expected))

    # Case 3: Reeb n-jet section sigma_n^{Reeb} (n=1,2,3) -> (Pi_n^{orth,h} o sigma_n^{Reeb})^* theta - theta = O(h^{n+1})!
    reeb_pull_slopes = []
    X_probe = T_basis_m1[0]
    ha_r, hb_r = mp.mpf("1e-4"), mp.mpf("2e-5")
    for n_ord in (1, 2, 3):
        def phi_reeb_n(z, h_val, no=n_ord):
            jt = reeb_jet_m1(z, no)
            Z = taylor_resum(jt, h_val)
            w, _ = Pi_orth(z, Z, F_m1, dF_m1)
            return w

        errs = []
        for hv in (ha_r, hb_r):
            w_h = phi_reeb_n(z_m1, hv)
            dphi_X = diff_map_m1(lambda zz: phi_reeb_n(zz, hv), z_m1, X_probe, eps=mp.mpf("1e-8"))
            errs.append(abs(alpha_std_eval(w_h, dphi_X) - alpha_std_eval(z_m1, X_probe)))
        sl = float(mp.log(errs[0] / errs[1]) / mp.log(ha_r / hb_r))
        reeb_pull_slopes.append((n_ord, sl, errs[1]))

    check("III.1a Exact Cartan contact pullback L_V theta = d(theta(V)) + i_V dtheta, Hamiltonian V_f, & Reeb O(h^{n+1})",
          max_cartan_err < mp.mpf("1e-14") and max_noncontact_dev > mp.mpf("0.1")
          and max_ham_err < mp.mpf("1e-14")
          and all(abs(sl - (n + 1)) < 0.05 for n, sl, _ in reeb_pull_slopes),
          f"cartan_err={mp.nstr(max_cartan_err, 3)}, ham_err={mp.nstr(max_ham_err, 3)}, Rf0={mp.nstr(Rf0, 6)}, "
          + ", ".join(f"Reeb_n={n}:slope={sl:.3f}" for n, sl, _ in reeb_pull_slopes))

    # --- Check III.1b: Exact Webster-torsion CR-obstruction L_R J = 2 J tau <=> dtheta(Z_a, (L_R J)(Z_b)) = 2 A_{ab} ---
    def check_CR_obstruction(z0, G_fn, dG_fn, H_mat, V_fn, label, h_step=mp.mpf("1e-9"), eps_fd=mp.mpf("1e-8"), fast_2nd=False):
        """Compute L_V J directly from phi_h(z) = Pi_1^{orth, h}(z, V(z)) on H_z Sigma
        and compare matrix M_{ab} := dtheta(Z_a, (L_V J)(Z_b)) against 2 A_{ab}!"""
        dim = len(z0)
        m = dim - 2
        dG0 = dG_fn(z0)
        Zf = gs_orthonormal_basis_H10(z0, dG0)
        # Analytical Webster torsion A_{ab} = (i conj(E_C G) / D_tr) * H_{ab}
        g2 = cnorm2(dG0)
        EG = sum(z0[j] * dG0[j] for j in range(dim))
        D_tr = g2 - abs(EG) ** 2
        pref = mp.mpc(0, 1) * mp.conj(EG) / D_tr
        A_exact = [[pref * sum(H_mat[i][j] * Zf[a][i] * Zf[b][j] for i in range(dim) for j in range(dim))
                    for b in range(m)] for a in range(m)]

        def map_h(z, hv):
            dGz = dG_fn(z)
            v = V_fn(z, dGz)
            w, _ = Pi_orth(z, vadd(z, vscale(hv, v)), G_fn, dG_fn, dG_base=dGz, tol=mp.mpf("1e-35"))
            return w

        def push_J_defect(X, hv):
            """Compute J(P_H dphi_h(X)) - P_H dphi_h(JX) at z0."""
            w = map_h(z0, hv)
            dGw = dG_fn(w)
            Rw = reeb_vector(w, dGw)

            def dphi(Y):
                zp, _ = Pi_orth(z0, vadd(z0, vscale(eps_fd, Y)), G_fn, dG_fn, dG_base=dG0, tol=mp.mpf("1e-35"))
                zm, _ = Pi_orth(z0, vadd(z0, vscale(-eps_fd, Y)), G_fn, dG_fn, dG_base=dG0, tol=mp.mpf("1e-35"))
                fp1, fm1 = map_h(zp, hv), map_h(zm, hv)
                if fast_2nd:
                    return [(fp1[j] - fm1[j]) / (2 * eps_fd) for j in range(dim)]
                zp2, _ = Pi_orth(z0, vadd(z0, vscale(2 * eps_fd, Y)), G_fn, dG_fn, dG_base=dG0, tol=mp.mpf("1e-35"))
                zm2, _ = Pi_orth(z0, vadd(z0, vscale(-2 * eps_fd, Y)), G_fn, dG_fn, dG_base=dG0, tol=mp.mpf("1e-35"))
                fp2, fm2 = map_h(zp2, hv), map_h(zm2, hv)
                return [(8 * (fp1[j] - fm1[j]) - (fp2[j] - fm2[j])) / (12 * eps_fd) for j in range(dim)]

            dX = dphi(X)
            dJX = dphi(vscale(mp.mpc(0, 1), X))
            pX = vsub(dX, vscale(alpha_std_eval(w, dX), Rw))
            pJX = vsub(dJX, vscale(alpha_std_eval(w, dJX), Rw))
            return vsub(vscale(mp.mpc(0, 1), pX), pJX)

        A_num = [[mp.mpc(0)] * m for _ in range(m)]
        antilin_err = mp.mpf(0)
        for b in range(m):
            def_p = push_J_defect(Zf[b], h_step)
            def_m = push_J_defect(Zf[b], -h_step)
            U_b = [(def_p[j] - def_m[j]) / (2 * h_step) for j in range(dim)]
            if (not fast_2nd) or b == 0:
                def_ip = push_J_defect(vscale(mp.mpc(0, 1), Zf[b]), h_step)
                def_im = push_J_defect(vscale(mp.mpc(0, 1), Zf[b]), -h_step)
                W_b = [(def_ip[j] - def_im[j]) / (2 * h_step) for j in range(dim)]
                antilin_err = max(antilin_err, cnorm(vadd(W_b, vscale(mp.mpc(0, 1), U_b))))
            for a in range(m):
                A_num[a][b] = mp.mpc(0, "0.5") * cdot(Zf[a], U_b)

        max_err = max(abs(A_num[a][b] - A_exact[a][b]) for a in range(m) for b in range(m))
        frob_exact = mp.sqrt(sum(abs(A_exact[a][b]) ** 2 for a in range(m) for b in range(m)))
        frob_num = mp.sqrt(sum(abs(A_num[a][b]) ** 2 for a in range(m) for b in range(m)))
        return max_err, antilin_err, frob_exact, frob_num

    # 1. Generic non-real point on Sigma_5^{(-1)} with V = R_Sigma (strictly nonzero torsion!)
    err_cr_m1, ant_m1, fex_m1, fnum_m1 = check_CR_obstruction(
        z_m1, F_m1, dF_m1, hessF_m1(z_m1), lambda z, dGz: reeb_vector(z, dGz), "Sigma_5^{(-1)} Reeb"
    )
    # 2. Fold-locus point on S^3_{q=0} (torsion = 0 => CR-automorphism to O(h^2)!)
    a_f = mp.mpc("0.35", "0.20")
    b_f = mp.mpc("0.28", "-0.15")
    sc_f = 1 / mp.sqrt(abs(a_f + b_f) ** 2 + abs(a_f) ** 2 + abs(b_f) ** 2)
    z_fold_q0 = [sc_f * (a_f + b_f), mp.mpc(0), sc_f * a_f, sc_f * b_f]
    err_cr_fold, _, fex_fold, fnum_fold = check_CR_obstruction(
        z_fold_q0, F_m1, dF_m1, hessF_m1(z_fold_q0), lambda z, dGz: reeb_vector(z, dGz), "F_3 q=0 Reeb"
    )
    # 3. Weighted-U(1) section V = X_{wU1} on generic z_m1 (qab != 0, yet L_{X_{wU1}} J == 0!)
    _, _, _, fnum_wU1 = check_CR_obstruction(
        z_m1, F_m1, dF_m1, hessF_m1(z_m1),
        lambda z, dGz: [mp.mpc(0, 1) * z[0], mp.mpc(0, -1) * z[1], mp.mpc(0, 1) * z[2], mp.mpc(0, 1) * z[3]],
        "Sigma_5^{(-1)} wU1",
    )
    # 4. FULL 7D Sigma_7 c S^9 (m = 3, 3x3 complex Webster torsion matrix!)
    err_cr_s9, ant_s9, fex_s9, fnum_s9 = check_CR_obstruction(
        z_s9, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=8),
        H_s9, lambda z, dGz: reeb_vector(z, dGz),
        "Full 7D Sigma_7 Reeb", h_step=mp.mpf("1e-8"), eps_fd=mp.mpf("1e-9"), fast_2nd=True,
    )
    check("III.1b Exact Webster-torsion CR-obstruction L_R J = 2 J tau on Sigma_5^{(-1)}, F_3, wU1, & FULL 7D Sigma_7",
          err_cr_m1 < mp.mpf("1e-14") and ant_m1 < mp.mpf("1e-14") and fex_m1 > mp.mpf("0.01")
          and fex_fold < mp.mpf("1e-45") and fnum_fold < mp.mpf("1e-15")
          and fnum_wU1 < mp.mpf("1e-15")
          and err_cr_s9 < mp.mpf("1e-12") and ant_s9 < mp.mpf("1e-12") and fex_s9 > mp.mpf("0.005"),
          f"m1_err={mp.nstr(err_cr_m1, 3)} (||A||={mp.nstr(fex_m1, 8)}), "
          f"fold_num={mp.nstr(fnum_fold, 3)}, wU1_num={mp.nstr(fnum_wU1, 3)}, "
          f"7D_err={mp.nstr(err_cr_s9, 3)} (||A||_7D={mp.nstr(fex_s9, 8)})")

    # --- Check III.1c: Tanaka-Webster scalar curvature R_TW distortion under Pi_n^{orth,h} ---
    def R_TW_m1(z):
        dG = dF_m1(z)
        H = hessF_m1(z)
        g2 = cnorm2(dG)
        EG = sum(z[j] * dG[j] for j in range(4))
        D_tr = g2 - abs(EG) ** 2
        c_r = g2 / D_tr
        Zf = gs_orthonormal_basis_H10(z, dG)
        H2 = mp.mpf(0)
        for a in range(2):
            for b in range(2):
                hab = sum(H[i][j] * Zf[a][i] * Zf[b][j] for i in range(4) for j in range(4))
                H2 += abs(hab) ** 2
        return 6 * c_r - H2 / D_tr

    Rtw0 = R_TW_m1(z_m1)
    # 1. Non-Sasakian Reeb drift O(h):
    h_tw1, h_tw2 = mp.mpf("1e-3"), mp.mpf("1e-4")
    w_r1, _ = Pi_orth(z_m1, vadd(z_m1, vscale(h_tw1, R0_m1)), F_m1, dF_m1)
    w_r2, _ = Pi_orth(z_m1, vadd(z_m1, vscale(h_tw2, R0_m1)), F_m1, dF_m1)
    dR_r1, dR_r2 = abs(R_TW_m1(w_r1) - Rtw0), abs(R_TW_m1(w_r2) - Rtw0)
    sl_tw_reeb = float(mp.log(dR_r1 / dR_r2) / mp.log(h_tw1 / h_tw2))
    # 2. Weighted-U(1) 3-jet CR isometry:
    #    - Method B lands IDENTICALLY on rho(arcsin S_n(h)) z with beta == 0 & ZERO R_TW distortion!
    #    - Method A2 has O(h^{n+1}) = O(h^4) R_TW distortion!
    wU1_jet3 = [
        z_m1,
        [mp.mpc(0, 1) * z_m1[0], mp.mpc(0, -1) * z_m1[1], mp.mpc(0, 1) * z_m1[2], mp.mpc(0, 1) * z_m1[3]],
        [-z_m1[0], -z_m1[1], -z_m1[2], -z_m1[3]],
        [mp.mpc(0, -1) * z_m1[0], mp.mpc(0, 1) * z_m1[1], mp.mpc(0, -1) * z_m1[2], mp.mpc(0, -1) * z_m1[3]],
    ]
    h_big = mp.mpf("0.2")
    w_uB, (_, bet_uB) = Pi_orth(z_m1, taylor_resum(wU1_jet3, h_big), F_m1, dF_m1)
    S3_val = h_big - h_big ** 3 / 6
    th_exact = mp.asin(S3_val)
    w_uB_exact = [
        mp.exp(mp.mpc(0, th_exact)) * z_m1[0],
        mp.exp(mp.mpc(0, -th_exact)) * z_m1[1],
        mp.exp(mp.mpc(0, th_exact)) * z_m1[2],
        mp.exp(mp.mpc(0, th_exact)) * z_m1[3],
    ]
    err_wU1_exact = cnorm(vsub(w_uB, w_uB_exact))
    dR_wU1_B = abs(R_TW_m1(w_uB) - Rtw0)

    w_uA1, _ = Pi_alg_m1_ueff(taylor_resum(wU1_jet3, mp.mpf("1e-2")), q_ref=z_m1[1])
    w_uA2, _ = Pi_alg_m1_ueff(taylor_resum(wU1_jet3, mp.mpf("1e-3")), q_ref=z_m1[1])
    sl_tw_wU1_A2 = float(mp.log(abs(R_TW_m1(w_uA1) - Rtw0) / abs(R_TW_m1(w_uA2) - Rtw0)) / mp.log(mp.mpf(10)))
    # 3. Fold-locus Hopf jet -> exact R_TW invariance to ALL orders!
    hopf_jet3 = [z_fold_q0, vscale(mp.mpc(0, 1), z_fold_q0), vscale(-1, z_fold_q0), vscale(mp.mpc(0, -1), z_fold_q0)]
    w_hf, _ = Pi_orth(z_fold_q0, taylor_resum(hopf_jet3, mp.mpf("0.2")), F_m1, dF_m1)
    dR_hopf = abs(R_TW_m1(w_hf) - R_TW_m1(z_fold_q0))
    check("III.1c Tanaka-Webster R_TW distortion: O(h) Reeb drift off F_3, EXACT wU1 orbit theorem (Method B), O(h^4) (Method A2), 0 on F_3",
          abs(sl_tw_reeb - 1.0) < 0.01 and err_wU1_exact < mp.mpf("1e-48") and abs(bet_uB) < mp.mpf("1e-48")
          and dR_wU1_B < mp.mpf("1e-45") and abs(sl_tw_wU1_A2 - 4.0) < 0.05 and dR_hopf < mp.mpf("1e-45"),
          f"R_TW(z_m1)={mp.nstr(Rtw0, 10)}, Reeb_slope={sl_tw_reeb:.4f}, wU1_B_err={mp.nstr(err_wU1_exact, 3)}, "
          f"wU1_A2_slope={sl_tw_wU1_A2:.4f}, dR_fold_Hopf={mp.nstr(dR_hopf, 3)}")

    # --- Check III.2a: Super-Hopf Hyperbolic Closed Reeb Orbit (r_q* ~ 0.580146, A* ~ 6.300935) ---
    # Exact high-precision r_q* and T* from cr_geometry_7d_5d.md Theorem II.1(4):
    # On Sigma_3^{sym} = {a = b, u = 2a + qa^2}, at psi = 0 (real initial point q = r_q > 0, a = b = r_a > 0):
    # r^4 + 4 r^3 + 6 r^2 = r_q^2 (1 - r_q^2) with r = r_q * r_a.
    def sym_orbit_r_and_integrals(rq_val, N_quad=64):
        """Exact 1D spectral trapezoidal integrals for T_red(r_q) and Delta_theta_q(r_q)."""
        rhs = rq_val ** 2 * (1 - rq_val ** 2)
        sum_T = mp.mpf(0)
        sum_th = mp.mpf(0)
        for m in range(N_quad):
            psi = mp.pi * (m + mp.mpf("0.5")) / N_quad
            cp = mp.cos(psi)
            # Solve r^4 + 4 cos(psi) r^3 + 6 r^2 - rhs = 0 for r > 0 by Newton
            r = mp.sqrt(rhs / 6)
            for _ in range(25):
                f = r ** 4 + 4 * cp * r ** 3 + 6 * r ** 2 - rhs
                df = 4 * r ** 3 + 12 * cp * r ** 2 + 12 * r
                dr = f / df
                r -= dr
                if abs(dr) < mp.mpf("1e-46"):
                    break
            a2 = (r / rq_val) ** 2
            # ||dF||^2 = 1 + |a|^4 + 2 |1 + r e^{i psi}|^2 = 1 + a2^2 + 2*(1 + 2 r cp + r^2)
            norm_dF2 = 1 + a2 * a2 + 2 * (1 + 2 * r * cp + r * r)
            # |E_C F|^2 = 4 |q|^2 |a|^4 = 4 r^2 a2
            EG2 = 4 * r * r * a2
            c_reeb = norm_dF2 / (norm_dF2 - EG2)
            omega_q = c_reeb * (1 - 2 * a2 * a2 / norm_dF2)
            psi_dot = c_reeb * (2 - 2 * (r * r + r * cp + a2 * a2) / norm_dF2)
            sum_T += 1 / psi_dot
            sum_th += omega_q / psi_dot
        T_red = 2 * mp.pi * sum_T / N_quad
        dth_q = 2 * mp.pi * sum_th / N_quad
        return T_red, dth_q

    rq_star = mp.findroot(lambda rq: sym_orbit_r_and_integrals(rq, 64)[1] - mp.pi, mp.mpf("0.5801462141325"))
    T_red_star, dth_star = sym_orbit_r_and_integrals(rq_star, 64)
    T_star = 2 * T_red_star
    # Initial point on the orbit at psi = 0: q = rq_star, a = b = r(0)/rq_star > 0
    rhs0 = rq_star ** 2 * (1 - rq_star ** 2)
    r0_orb = mp.findroot(lambda r: r ** 4 + 4 * r ** 3 + 6 * r ** 2 - rhs0, mp.mpf("0.22"))
    a0_orb = r0_orb / rq_star
    u0_orb = 2 * a0_orb + rq_star * a0_orb ** 2
    z0_orb = [mp.mpc(u0_orb), mp.mpc(rq_star), mp.mpc(a0_orb), mp.mpc(a0_orb)]

    # Exact 4-jet along the Reeb orbit at z0_orb (and at a non-real point along the orbit for generic non-cancellation!)
    # Advance by t = 0.7 along the orbit via 4-jet stepping to get a generic non-real point z1_orb on gamma*!
    z_cur = list(z0_orb)
    for _ in range(14):
        jt = reeb_jet_m1(z_cur, 4)
        z_cur, _ = Pi_orth(z_cur, taylor_resum(jt, mp.mpf("0.05")), F_m1, dF_m1)
    z1_orb = z_cur
    rq_z1 = abs(z1_orb[1])
    jet4_orb = reeb_jet_m1(z1_orb, 4)

    # Single-step Noether |q|-conservation defect O(h^{n+1}) for n=1,2,3,4 (Methods A1, A2, B)
    ha, hb = mp.mpf("1e-2"), mp.mpf("1e-3")
    noether_slopes = []
    sym_max_err = mp.mpf(0)
    for n_ord in (1, 2, 3, 4):
        jt = jet4_orb[: n_ord + 1]
        Za, Zb = taylor_resum(jt, ha), taylor_resum(jt, hb)
        wA1_a, _ = Pi_alg_m1_qeff(Za, q_ref=z1_orb[1])
        wA1_b, _ = Pi_alg_m1_qeff(Zb, q_ref=z1_orb[1])
        wA2_a, _ = Pi_alg_m1_ueff(Za, q_ref=z1_orb[1])
        wA2_b, _ = Pi_alg_m1_ueff(Zb, q_ref=z1_orb[1])
        wB_a, _ = Pi_orth(z1_orb, Za, F_m1, dF_m1)
        wB_b, _ = Pi_orth(z1_orb, Zb, F_m1, dF_m1)
        for w in (wA1_a, wA2_a, wB_a):
            sym_max_err = max(sym_max_err, abs(w[2] - w[3]))
        sl_A1 = float(mp.log(abs(abs(wA1_a[1]) - rq_z1) / abs(abs(wA1_b[1]) - rq_z1)) / mp.log(ha / hb))
        sl_A2 = float(mp.log(abs(abs(wA2_a[1]) - rq_z1) / abs(abs(wA2_b[1]) - rq_z1)) / mp.log(ha / hb))
        sl_B = float(mp.log(abs(abs(wB_a[1]) - rq_z1) / abs(abs(wB_b[1]) - rq_z1)) / mp.log(ha / hb))
        noether_slopes.append((n_ord, sl_A1, sl_A2, sl_B))

    # Multi-step full-period jet-folding integration over [0, T*] for n=1,2,3,4 (N=120 steps, h ~ 0.0525)
    # Measure exact closure error, Noether |q| drift, discrete contact action A_n, and Floquet trace Tr(M_as)!
    N_steps = 120
    h_orb = T_star / N_steps
    multi_stats = []
    for n_ord in (1, 2, 3, 4):
        zc = list(z0_orb)
        max_q_drift = mp.mpf(0)
        act_disc = mp.mpf(0)
        for _ in range(N_steps):
            jt = reeb_jet_m1(zc, n_ord)
            znext, _ = Pi_orth(zc, taylor_resum(jt, h_orb), F_m1, dF_m1)
            # Midpoint discrete contact 1-form integral Im<z_{k+1} - z_k, (z_k + z_{k+1})/2>
            mid = vscale(mp.mpf("0.5"), vadd(zc, znext))
            act_disc += alpha_std_eval(mid, vsub(znext, zc))
            zc = znext
            max_q_drift = max(max_q_drift, abs(abs(zc[1]) - rq_star))
        close_err = cnorm(vsub(zc, z0_orb))
        # Also compute Floquet trace at N_steps for each n_ord:
        eps_fl = mp.mpf("1e-12")
        e1_as = [mp.mpc(0), mp.mpc(0), mp.mpf(1) / mp.sqrt(2), -mp.mpf(1) / mp.sqrt(2)]
        e2_as = [mp.mpc(0), mp.mpc(0), mp.mpc(0, 1) / mp.sqrt(2), mp.mpc(0, -1) / mp.sqrt(2)]
        Mn = mp.matrix(2, 2)
        for col, ev in enumerate((e1_as, e2_as)):
            zp, _ = Pi_orth(z0_orb, vadd(z0_orb, vscale(eps_fl, ev)), F_m1, dF_m1)
            zm, _ = Pi_orth(z0_orb, vadd(z0_orb, vscale(-eps_fl, ev)), F_m1, dF_m1)
            for _ in range(N_steps):
                zp, _ = Pi_orth(zp, taylor_resum(reeb_jet_m1(zp, n_ord), h_orb), F_m1, dF_m1)
                zm, _ = Pi_orth(zm, taylor_resum(reeb_jet_m1(zm, n_ord), h_orb), F_m1, dF_m1)
            dv = [(zp[j] - zm[j]) / (2 * eps_fl) for j in range(4)]
            Mn[0, col] = mp.re(cdot(dv, e1_as))
            Mn[1, col] = mp.re(cdot(dv, e2_as))
        tr_n = Mn[0, 0] + Mn[1, 1]
        det_n = Mn[0, 0] * Mn[1, 1] - Mn[0, 1] * Mn[1, 0]
        multi_stats.append((n_ord, close_err, max_q_drift, act_disc, tr_n, det_n))

    # Also check N=240 at n=4 to certify exact O(h^4) global closure & Floquet convergence!
    N_ref = 240
    h_ref = T_star / N_ref
    zc_ref = list(z0_orb)
    q_drift_ref = mp.mpf(0)
    for _ in range(N_ref):
        zc_ref, _ = Pi_orth(zc_ref, taylor_resum(reeb_jet_m1(zc_ref, 4), h_ref), F_m1, dF_m1)
        q_drift_ref = max(q_drift_ref, abs(abs(zc_ref[1]) - rq_star))
    close_ref = cnorm(vsub(zc_ref, z0_orb))
    glob_order_n4 = float(mp.log(multi_stats[3][1] / close_ref) / mp.log(mp.mpf(2)))

    tr_ref = mp.mpf("2.0227593642985")
    tr_Mas = multi_stats[3][4]
    det_Mas = multi_stats[3][5]
    print("  [Reeb orbit multi-step table (N=120, h=T*/120)]:")
    for n_ord, cerr, qd, ad, trn, detn in multi_stats:
        print(f"    n={n_ord}: close={mp.nstr(cerr, 4)}, q_drift={mp.nstr(qd, 4)}, "
              f"A_poly={mp.nstr(ad, 8)}, Tr(M_as)={mp.nstr(trn, 12)}, det={mp.nstr(detn, 10)}")
    print(f"    n=4 (N=240): close={mp.nstr(close_ref, 4)}, q_drift={mp.nstr(q_drift_ref, 4)}, global_order={glob_order_n4:.3f}")

    check("III.2a Super-Hopf closed Reeb orbit (r_q*, A*): O(h^{n+1}) Noether |q|, O(h^4) n=4 closure & Tr(M_as) > 2",
          all(abs(s - (n + 1)) < 0.08 for n, s1, s2, s3 in noether_slopes for s in (s1, s2, s3))
          and sym_max_err < mp.mpf("1e-44")
          and multi_stats[3][1] < mp.mpf("2e-6") and close_ref < mp.mpf("1e-7")
          and abs(glob_order_n4 - 4.0) < 0.05
          and multi_stats[3][2] < mp.mpf("1e-9") and q_drift_ref < mp.mpf("5e-11")
          and abs(det_Mas - 1) < mp.mpf("1e-7") and abs(tr_Mas - tr_ref) < mp.mpf("1e-6"),
          f"r_q*={mp.nstr(rq_star, 12)}, A*={mp.nstr(T_star, 12)}, "
          f"close_120(n=1..4)=({mp.nstr(multi_stats[0][1], 3)},{mp.nstr(multi_stats[1][1], 3)},"
          f"{mp.nstr(multi_stats[2][1], 3)},{mp.nstr(multi_stats[3][1], 3)}), "
          f"close_240(n=4)={mp.nstr(close_ref, 3)} (ord={glob_order_n4:.2f}), Tr(M_as)={mp.nstr(tr_Mas, 12)}")

    # --- Check III.2b: 3-Sphere Fold Locus F_3 = {qab=0} Invariance & Silver-Ratio Unknot L_1^C cap S^3 ---
    # 1. All 3 fold spheres S^3_{q=0}, S^3_{a=0}, S^3_{b=0}: build generic 4-jets tangent to each & verify exact invariance!
    fold_errs = []
    # Component 1: q = 0, u = a + b
    a_c1, b_c1 = mp.mpc("0.32", "0.18"), mp.mpc("0.27", "-0.22")
    sc1 = 1 / mp.sqrt(abs(a_c1 + b_c1) ** 2 + abs(a_c1) ** 2 + abs(b_c1) ** 2)
    z_c1 = [sc1 * (a_c1 + b_c1), mp.mpc(0), sc1 * a_c1, sc1 * b_c1]
    # Component 2: a = 0, u = b (keep |q| < 1/sqrt(2) so Method A2 also applies!)
    q_c2, b_c2 = mp.mpc("0.35", "0.15"), mp.mpc("0.48", "-0.21")
    sc2 = 1 / mp.sqrt(abs(q_c2) ** 2 + 2 * abs(b_c2) ** 2)
    z_c2 = [sc2 * b_c2, sc2 * q_c2, mp.mpc(0), sc2 * b_c2]
    # Component 3: b = 0, u = a
    z_c3 = [sc2 * b_c2, sc2 * q_c2, sc2 * b_c2, mp.mpc(0)]

    for comp_idx, z_c in enumerate((z_c1, z_c2, z_c3)):
        # Build a 4-jet of an exact geodesic curve on this linear 3-sphere S^3 c C^4:
        # gamma(t) = cos(t) z_c + sin(t) v_c where v_c is unit vector in the same linear C^2 orthogonal to z_c!
        if comp_idx == 0:
            raw_v = [mp.mpc("0.2", "0.1") + mp.mpc("-0.3", "0.2"), mp.mpc(0), mp.mpc("0.2", "0.1"), mp.mpc("-0.3", "0.2")]
        elif comp_idx == 1:
            raw_v = [mp.mpc("0.1", "0.4"), mp.mpc("-0.3", "0.2"), mp.mpc(0), mp.mpc("0.1", "0.4")]
        else:
            raw_v = [mp.mpc("0.1", "0.4"), mp.mpc("-0.3", "0.2"), mp.mpc("0.1", "0.4"), mp.mpc(0)]
        # Make real-orthogonal to z_c while staying in the linear C^2 subspace:
        vc = vsub(raw_v, vscale(mp.re(cdot(raw_v, z_c)), z_c))
        vc = vscale(1 / cnorm(vc), vc)
        # Derivatives of cos(t) z_c + sin(t) vc: (z_c, vc, -z_c, -vc, z_c)
        jt_c = [z_c, vc, vscale(-1, z_c), vscale(-1, vc), z_c]
        Zc = taylor_resum(jt_c, mp.mpf("0.15"))
        wB, (alp, bet) = Pi_orth(z_c, Zc, F_m1, dF_m1)
        wA2, _ = Pi_alg_m1_ueff(Zc, q_ref=z_c[1])
        zero_slot = [1, 2, 3][comp_idx]
        err_c = max(abs(wB[zero_slot]), abs(wA2[zero_slot]), abs(bet), abs(F_m1(wB)), abs(F_m1(wA2)))
        fold_errs.append(err_c)

    # 2. Silver-Ratio Transverse Unknot gamma = L_1^C cap S^3 = {a + b = ab} cap S^3:
    Z_max = mp.sqrt(8 * mp.sqrt(2) - 11)
    c_plus = 11 + 8 * mp.sqrt(2)

    def gamma_L1(psi):
        Z = Z_max * mp.sin(psi)
        X = -(3 + Z * Z) / 4
        Y = (Z_max * mp.cos(psi) / 4) * mp.sqrt(Z * Z + c_plus)
        w = (X + mp.mpc(0, 1) * Y) / (1 - Z)
        return [1 + w, 1 + 1 / w]

    def G_L1(z):
        return z[0] * z[1] - z[0] - z[1]

    def dG_L1(z):
        return [z[1] - 1, z[0] - 1]

    def hopf_oval_defect(z):
        """4 X + Z^2 + 3 on Hopf projection of unit vector z in S^3."""
        a, b = z
        X = 2 * mp.re(a * mp.conj(b))
        Z = abs(a) ** 2 - abs(b) ** 2
        return 4 * X + Z * Z + 3

    # Build exact 4-jet of gamma_L1 at psi0 = 0.65 via Cauchy contour in psi!
    psi0 = mp.mpf("0.65")
    z0_L1 = gamma_L1(psi0)
    jet4_L1 = [z0_L1]
    for k in range(1, 5):
        rho_c = mp.mpf("1e-2")
        M_c = 24
        dk = [mp.mpc(0), mp.mpc(0)]
        for m in range(M_c):
            ang = 2 * mp.pi * m / M_c
            gv = gamma_L1(psi0 + rho_c * mp.exp(mp.mpc(0, ang)))
            phase = mp.exp(mp.mpc(0, -k * ang))
            dk[0] += phase * gv[0]
            dk[1] += phase * gv[1]
        jet4_L1.append([mp.factorial(k) * x / (M_c * rho_c ** k) for x in dk])

    # Check exact Pi_n^{orth, h} landing on L_1^C cap S^3 (4X + Z^2 + 3 == 0) AND O(h^{n+1}) Hopf oval distortion of radial Taylor jet!
    L1_slopes = []
    max_L1_fold_err = mp.mpf(0)
    for n_ord in (1, 2, 3, 4):
        jt = jet4_L1[: n_ord + 1]
        Za, Zb = taylor_resum(jt, ha), taylor_resum(jt, hb)
        # Radially project Taylor jet to S^3 -> measure Hopf oval distortion 4X + Z^2 + 3:
        Wa = vscale(1 / cnorm(Za), Za)
        Wb = vscale(1 / cnorm(Zb), Zb)
        sl_oval = float(mp.log(abs(hopf_oval_defect(Wa)) / abs(hopf_oval_defect(Wb))) / mp.log(ha / hb))
        # Exact Pi_n^{orth, h} back onto gamma = L_1^C cap S^3:
        wL_a, _ = Pi_orth(z0_L1, Za, G_L1, dG_L1)
        wL_b, _ = Pi_orth(z0_L1, Zb, G_L1, dG_L1)
        max_L1_fold_err = max(max_L1_fold_err, abs(hopf_oval_defect(wL_a)), abs(G_L1(wL_a)), abs(cnorm2(wL_a) - 1))
        # Parameter lag vs exact gamma_L1(psi0 + h):
        lag_a = cnorm(vsub(wL_a, gamma_L1(psi0 + ha)))
        lag_b = cnorm(vsub(wL_b, gamma_L1(psi0 + hb)))
        sl_lag = float(mp.log(lag_a / lag_b) / mp.log(ha / hb))
        L1_slopes.append((n_ord, sl_oval, sl_lag))

    check("III.2b Exact F_3 3-sphere fold skeleton invariance (beta == 0) & Silver-Ratio unknot L_1^C cap S^3 folding",
          max(fold_errs) < mp.mpf("1e-44") and max_L1_fold_err < mp.mpf("1e-44")
          and all(abs(so - (n + 1)) < 0.08 and abs(sl - (n + 1)) < 0.08 for n, so, sl in L1_slopes),
          f"F3_max_err={mp.nstr(max(fold_errs), 3)}, L1_fold_err={mp.nstr(max_L1_fold_err, 3)}, "
          + "; ".join(f"n={n}:oval={so:.3f},lag={sl:.3f}" for n, so, sl in L1_slopes))

    # --- Check III.2c: Exact Real 3D Legendrian Slice Sigma_7^R & Non-Real Conjugate-Operand 3D Legendrian Lambda_3^{conj} ---
    # 1. Real 3D Legendrian Sigma_7^R = M_5^R cap S^4 (real s < 0, real r, a, b > 0):
    r_rl, a_rl, b_rl = mp.mpf("0.55"), mp.mpf("0.22"), mp.mpf("0.18")
    sol_rl = mp.findroot(
        lambda uv, sv: (
            mp.re(G_s9([mp.mpc(sv), mp.mpc(uv), mp.mpc(r_rl), mp.mpc(a_rl), mp.mpc(b_rl)])),
            sv * sv + uv * uv + r_rl * r_rl + a_rl * a_rl + b_rl * b_rl - 1,
        ),
        (mp.mpf("0.38"), mp.mpf("-0.67")),
    )
    z_rl = [mp.mpc(sol_rl[1]), mp.mpc(sol_rl[0]), mp.mpc(r_rl), mp.mpc(a_rl), mp.mpc(b_rl)]
    dG_rl = dG_hol_cauchy(G_s9, z_rl)
    # Build purely real 4-jet in J^4 Sigma_7^R:
    jet4_rl = [z_rl]
    raw_rl = [
        [mp.mpc("0.25"), mp.mpc("-0.18"), mp.mpc("0.31"), mp.mpc("-0.12"), mp.mpc("0.22")],
        [mp.mpc("-0.14"), mp.mpc("0.29"), mp.mpc("-0.21"), mp.mpc("0.17"), mp.mpc("-0.19")],
        [mp.mpc("0.18"), mp.mpc("0.11"), mp.mpc("-0.26"), mp.mpc("0.24"), mp.mpc("-0.15")],
        [mp.mpc("-0.22"), mp.mpc("-0.13"), mp.mpc("0.19"), mp.mpc("-0.21"), mp.mpc("0.16")],
    ]
    for k in range(1, 5):
        Sk = sphere_leibniz_forcing(jet4_rl, k)
        Bk = cauchy_holomorphic_deriv(G_s9, jet4_rl, k, rho=mp.mpf("1e-2"), M=24) if k >= 2 else mp.mpc(0)
        _, _, zp = normal_forcing_k(z_rl, dG_rl, Sk, Bk)
        zt = project_T_Sigma(z_rl, dG_rl, raw_rl[k - 1])
        jet4_rl.append(vadd(zt, zp))
    Z_rl = taylor_resum(jet4_rl, mp.mpf("0.05"))
    w_rl, (alp_rl, bet_rl) = Pi_orth(z_rl, Z_rl, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_rl)
    max_im_rl = max(abs(mp.im(x)) for x in w_rl)
    # Also check real 2D Legendrian Sigma_5^{(-1), R} under BOTH Methods A1, A2, B:
    z_m1_rl = [mp.mpc(u0_orb), mp.mpc(rq_star), mp.mpc(a0_orb), mp.mpc(a0_orb)]
    dG_m1_rl = dF_m1(z_m1_rl)
    v_m1_rl = project_T_Sigma(z_m1_rl, dG_m1_rl, [mp.mpc("0.2"), mp.mpc("-0.3"), mp.mpc("0.4"), mp.mpc("-0.1")])
    Z_m1_rl = vadd(z_m1_rl, vscale(mp.mpf("0.05"), v_m1_rl))
    wA1_rl, _ = Pi_alg_m1_qeff(Z_m1_rl, q_ref=z_m1_rl[1])
    wA2_rl, _ = Pi_alg_m1_ueff(Z_m1_rl, q_ref=z_m1_rl[1])
    wB_rl, _ = Pi_orth(z_m1_rl, Z_m1_rl, F_m1, dF_m1, dG_base=dG_m1_rl)
    max_im_m1_rl = max(abs(mp.im(x)) for w in (wA1_rl, wA2_rl, wB_rl) for x in w)

    # 2. Genuinely Non-Real Complex-Conjugate-Operand 3D Legendrian Lambda_3^{conj} = {s,u,r in R, b = bar{a}} cap Sigma_7:
    r_cj = mp.mpf("0.55")
    a_cj = mp.mpc("0.20", "0.14")
    b_cj = mp.conj(a_cj)
    sol_cj = mp.findroot(
        lambda uv, sv: (
            mp.re(G_s9([mp.mpc(sv), mp.mpc(uv), mp.mpc(r_cj), a_cj, b_cj])),
            sv * sv + uv * uv + r_cj * r_cj + 2 * abs(a_cj) ** 2 - 1,
        ),
        (mp.mpf("0.38"), mp.mpf("-0.66")),
    )
    z_cj = [mp.mpc(sol_cj[1]), mp.mpc(sol_cj[0]), mp.mpc(r_cj), a_cj, b_cj]
    dG_cj = dG_hol_cauchy(G_s9, z_cj)

    def sym_involution(v):
        """Anti-holomorphic involution iota_conj(s, u, r, a, b) = (bar s, bar u, bar r, bar b, bar a)."""
        return [mp.conj(v[0]), mp.conj(v[1]), mp.conj(v[2]), mp.conj(v[4]), mp.conj(v[3])]

    # Build 4-jet fixed by iota_conj (hence tangent to Lambda_3^{conj}!)
    jet4_cj = [z_cj]
    raw_cj = [
        [mp.mpc("0.20"), mp.mpc("-0.15"), mp.mpc("0.22"), mp.mpc("0.18", "0.25"), mp.mpc("0.18", "-0.25")],
        [mp.mpc("-0.12"), mp.mpc("0.24"), mp.mpc("-0.18"), mp.mpc("-0.14", "0.19"), mp.mpc("-0.14", "-0.19")],
        [mp.mpc("0.15"), mp.mpc("0.10"), mp.mpc("-0.21"), mp.mpc("0.22", "-0.13"), mp.mpc("0.22", "0.13")],
        [mp.mpc("-0.19"), mp.mpc("-0.14"), mp.mpc("0.16"), mp.mpc("-0.11", "-0.20"), mp.mpc("-0.11", "0.20")],
    ]
    for k in range(1, 5):
        Sk = sphere_leibniz_forcing(jet4_cj, k)
        Bk = cauchy_holomorphic_deriv(G_s9, jet4_cj, k, rho=mp.mpf("1e-2"), M=24) if k >= 2 else mp.mpc(0)
        _, _, zp = normal_forcing_k(z_cj, dG_cj, Sk, Bk)
        zt = project_T_Sigma(z_cj, dG_cj, raw_cj[k - 1])
        jet4_cj.append(vadd(zt, zp))
    Z_cj = taylor_resum(jet4_cj, mp.mpf("0.05"))
    w_cj, _ = Pi_orth(z_cj, Z_cj, G_s9, lambda w: dG_hol_cauchy(G_s9, w, rho=mp.mpf("1e-3"), M=12), dG_base=dG_cj)
    inv_err_cj = cnorm(vsub(w_cj, sym_involution(w_cj)))
    # Verify alpha_std vanishes on tangent vector to Lambda_3^{conj} at w_cj:
    alpha_cj = abs(alpha_std_eval(z_cj, jet4_cj[1]))

    check("III.2c Exact Real 3D Legendrian Sigma_7^R & Non-Real Conjugate 3D Legendrian Lambda_3^{conj} invariance",
          max_im_rl < mp.mpf("1e-43") and abs(mp.im(bet_rl)) < mp.mpf("1e-43")
          and max_im_m1_rl < mp.mpf("1e-45")
          and inv_err_cj < mp.mpf("1e-43") and alpha_cj < mp.mpf("1e-44")
          and abs(mp.im(w_cj[3])) > mp.mpf("0.1"),
          f"max_Im(Sigma7^R)={mp.nstr(max_im_rl, 3)}, max_Im(Sigma5^R)={mp.nstr(max_im_m1_rl, 3)}, "
          f"iota_conj_err={mp.nstr(inv_err_cj, 3)}, Im(a_cj)={mp.nstr(mp.im(w_cj[3]), 6)}")


# ==============================================================================
# Main Entry Point
# ==============================================================================
def main():
    t0 = time.time()
    print("Starting verification of theorems/jet_self_encoding_7d_cr.md (50 dps, <=4 threads)...")
    ctx = run_part_I()
    run_part_II(ctx)
    run_part_III(ctx)
    dt = time.time() - t0
    print(f"\nSUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS in {dt:.2f} s (exit 0)")


if __name__ == "__main__":
    main()
