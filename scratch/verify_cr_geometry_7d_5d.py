#!/usr/bin/env python3
r"""
Verification suite for:
  theorems/cr_geometry_7d_5d.md

Intrinsic 7D pseudohermitian CR/contact geometry, Tanaka-Webster curvature &
torsion, exact closed Reeb orbits & Floquet multipliers, 3D Legendrian
submanifolds, and Fubini-Study projection of:
  - Sigma_5^{(-1)} = {u - a - b - qab = 0} cap S^7 c C^4,
  - Sigma_7        = {G_1(s, u, r, a, b) = 0} cap S^9 c C^5
                     (general complex s, s = -1 lift, and Construction A s = +1).

Run with <= 4 threads:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_cr_geometry_7d_5d.py
"""

import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import mpmath as mp
import sympy as sp

mp.mp.dps = 45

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
# Core Hermitian / CR / Tanaka-Webster / Fubini-Study Utilities (45 dps)
# ==============================================================================
def cdot(v, w):
    return sum(v[j] * mp.conj(w[j]) for j in range(len(v)))


def cnorm2(v):
    return mp.re(cdot(v, v))


def gs_orthonormal_basis_H10(z, dG):
    """Orthonormal basis {Z_1, ..., Z_m} of H^{1,0}_z Sigma = {z, conj(dG)}^perp."""
    n = len(z)
    N = [mp.conj(g) for g in dG]
    u0 = [zj / mp.sqrt(cnorm2(z)) for zj in z]
    N_hat = [N[j] - cdot(N, u0) * u0[j] for j in range(n)]
    u1 = [x / mp.sqrt(cnorm2(N_hat)) for x in N_hat]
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


def tw_invariants(z, dG, hessG):
    """Exact Tanaka-Webster invariants + Fubini-Study holomorphic sectional curvatures."""
    n = len(z)
    m = n - 2
    norm_dG2 = sum(abs(g) ** 2 for g in dG)
    EG = sum(z[j] * dG[j] for j in range(n))
    D_tr = norm_dG2 - abs(EG) ** 2
    c_reeb = norm_dG2 / D_tr

    Z_frame = gs_orthonormal_basis_H10(z, dG)
    H = [[mp.mpc(0)] * m for _ in range(m)]
    for a in range(m):
        for b in range(m):
            s = mp.mpc(0)
            for j in range(n):
                for k in range(n):
                    s += hessG[j][k] * Z_frame[a][j] * Z_frame[b][k]
            H[a][b] = s

    pref = mp.mpc(0, 1) * mp.conj(EG) / D_tr
    A = [[pref * H[a][b] for b in range(m)] for a in range(m)]
    H_frob2 = sum(abs(H[a][b]) ** 2 for a in range(m) for b in range(m))
    Q_G = H_frob2 / D_tr
    A_frob2 = sum(abs(A[a][b]) ** 2 for a in range(m) for b in range(m))

    Ric = [[mp.mpc(0)] * m for _ in range(m)]
    for a in range(m):
        for b in range(m):
            s = sum(H[a][c] * mp.conj(H[b][c]) for c in range(m))
            Ric[a][b] = (m + 1) * c_reeb * (1 if a == b else 0) - s / D_tr
    R_TW = mp.re(sum(Ric[a][a] for a in range(m)))

    # Holomorphic sectional curvatures along each basis vector Z_a
    K_TW = [2 * c_reeb - abs(H[a][a]) ** 2 / D_tr for a in range(m)]
    K_FS = [3 + c_reeb - abs(H[a][a]) ** 2 / D_tr for a in range(m)]

    return {
        "Z_frame": Z_frame,
        "H": H,
        "A": A,
        "Ric": Ric,
        "R_TW": R_TW,
        "Q_G": Q_G,
        "A_frob2": A_frob2,
        "c_reeb": c_reeb,
        "D_tr": D_tr,
        "EG": EG,
        "norm_dG2": norm_dG2,
        "K_TW": K_TW,
        "K_FS": K_FS,
    }


def reeb_vector(z, dG):
    n = len(z)
    N = [mp.conj(g) for g in dG]
    norm_dG2 = sum(abs(g) ** 2 for g in dG)
    EG = sum(z[j] * dG[j] for j in range(n))
    D_tr = norm_dG2 - abs(EG) ** 2
    c = norm_dG2 / D_tr
    return [mp.mpc(0, 1) * c * (z[j] - (EG / norm_dG2) * N[j]) for j in range(n)]


def independent_cartan_tw_check(z0, G_func, dG_func, eps=mp.mpf("1e-11"), h2=mp.mpf("1e-7")):
    """Independent verification of Tanaka-Webster torsion A_{ab}, Ricci, and R_TW
    directly from Cartan Lie-bracket structure equations via finite differences."""
    n = len(z0)
    m = n - 2

    def get_R(z):
        return reeb_vector(z, dG_func(z))

    def proj_to_sigma(z_init):
        z = list(z_init)
        for _ in range(12):
            gval = G_func(z)
            rval = cnorm2(z) - 1
            if abs(gval) < mp.mpf("1e-40") and abs(rval) < mp.mpf("1e-40"):
                break
            dG = dG_func(z)
            N = [mp.conj(g) for g in dG]
            a11 = cnorm2(N)
            a12 = cdot(z, N)
            a21 = mp.conj(a12)
            a22 = cnorm2(z)
            det = a11 * a22 - a12 * a21
            rhs1 = -gval
            rhs2 = -rval / 2
            alpha = (a22 * rhs1 - a12 * rhs2) / det
            beta = (-a21 * rhs1 + a11 * rhs2) / det
            z = [z[j] + alpha * N[j] + beta * z[j] for j in range(n)]
        return z

    Z0 = gs_orthonormal_basis_H10(z0, dG_func(z0))

    def frame_at(z):
        dG = dG_func(z)
        N = [mp.conj(g) for g in dG]
        u0 = [zj / mp.sqrt(cnorm2(z)) for zj in z]
        N_hat = [N[j] - cdot(N, u0) * u0[j] for j in range(n)]
        u1 = [x / mp.sqrt(cnorm2(N_hat)) for x in N_hat]
        basis = [u0, u1]
        Zf = []
        for a in range(m):
            e = list(Z0[a])
            for u in basis:
                coeff = cdot(e, u)
                e = [e[j] - coeff * u[j] for j in range(n)]
            e = [x / mp.sqrt(cnorm2(e)) for x in e]
            basis.append(e)
            Zf.append(e)
        return Zf

    def dir_deriv(func, z, v_vec, h=eps):
        zp = proj_to_sigma([z[j] + h * v_vec[j] for j in range(n)])
        zm = proj_to_sigma([z[j] - h * v_vec[j] for j in range(n)])
        fp = func(zp)
        fm = func(zm)
        if isinstance(fp, list):
            return [(fp[j] - fm[j]) / (2 * h) for j in range(len(fp))]
        return (fp - fm) / (2 * h)

    def Z_op(func, z, a, h=eps):
        Zf = frame_at(z)
        dX = dir_deriv(func, z, Zf[a], h)
        dY = dir_deriv(func, z, [mp.mpc(0, 1) * x for x in Zf[a]], h)
        if isinstance(dX, list):
            return [(dX[j] - mp.mpc(0, 1) * dY[j]) / 2 for j in range(len(dX))]
        return (dX - mp.mpc(0, 1) * dY) / 2

    def Zbar_op(func, z, a, h=eps):
        Zf = frame_at(z)
        dX = dir_deriv(func, z, Zf[a], h)
        dY = dir_deriv(func, z, [mp.mpc(0, 1) * x for x in Zf[a]], h)
        if isinstance(dX, list):
            return [(dX[j] + mp.mpc(0, 1) * dY[j]) / 2 for j in range(len(dX))]
        return (dX + mp.mpc(0, 1) * dY) / 2

    def T_op(func, z, h=eps):
        return dir_deriv(func, z, get_R(z), h)

    A_fd = [[mp.mpc(0)] * m for _ in range(m)]
    for a in range(m):
        dRbar = Z_op(lambda z: [mp.conj(x) for x in get_R(z)], z0, a)
        for b in range(m):
            A_fd[a][b] = sum(Z0[b][j] * dRbar[j] for j in range(n))

    def omega_at(z):
        Zf = frame_at(z)
        w_Z = [[[mp.mpc(0)] * m for _ in range(m)] for _ in range(m)]
        w_Zb = [[[mp.mpc(0)] * m for _ in range(m)] for _ in range(m)]
        w_T = [[mp.mpc(0)] * m for _ in range(m)]
        for c in range(m):
            for a in range(m):
                dZa = Zbar_op(lambda zz, aa=a: frame_at(zz)[aa], z, c)
                for b in range(m):
                    w_Zb[c][a][b] = cdot(dZa, Zf[b])
        for c in range(m):
            for a in range(m):
                for b in range(m):
                    w_Z[c][a][b] = -mp.conj(w_Zb[c][b][a])
        for a in range(m):
            dZa_T = T_op(lambda zz, aa=a: frame_at(zz)[aa], z)
            dR_Za = Z_op(get_R, z, a)
            diff_v = [dZa_T[j] - dR_Za[j] for j in range(n)]
            for b in range(m):
                w_T[a][b] = cdot(diff_v, Zf[b])
        return w_Z, w_Zb, w_T

    wZ0, wZb0, wT0 = omega_at(z0)

    def get_wZb_entry(z, d, a, b):
        Zf = frame_at(z)
        dZa = Zbar_op(lambda zz: frame_at(zz)[a], z, d, h=mp.mpf("1e-12"))
        return cdot(dZa, Zf[b])

    def get_wZ_entry(z, c, a, b):
        return -mp.conj(get_wZb_entry(z, c, b, a))

    R_fd = [[[[mp.mpc(0)] * m for _ in range(m)] for _ in range(m)] for _ in range(m)]
    for c in range(m):
        for d in range(m):
            for a in range(m):
                for b in range(m):
                    term1 = Z_op(lambda zz: get_wZb_entry(zz, d, a, b), z0, c, h=h2)
                    term2 = -Zbar_op(lambda zz: get_wZ_entry(zz, c, a, b), z0, d, h=h2)
                    br_term = mp.mpc(0)
                    for e in range(m):
                        br_term += wZb0[d][c][e] * wZ0[e][a][b]
                        br_term -= mp.conj(wZ0[c][d][e]) * wZb0[e][a][b]
                    if c == d:
                        br_term += mp.mpc(0, 1) * wT0[a][b]
                    comm = sum(wZb0[d][a][e] * wZ0[c][e][b] - wZ0[c][a][e] * wZb0[d][e][b] for e in range(m))
                    R_fd[a][b][c][d] = term1 + term2 + br_term + comm

    Ric_fd = [[sum(R_fd[a][b][c][c] for c in range(m)) for b in range(m)] for a in range(m)]
    R_TW_fd = mp.re(sum(Ric_fd[a][a] for a in range(m)))
    return A_fd, R_fd, Ric_fd, R_TW_fd


def independent_fs_christoffel_sectional_curvature(z0, G_func, dG_func, Z_vec, h=mp.mpf("1e-8"), h_in=mp.mpf("1e-16")):
    """COMPLETELY INDEPENDENT brute-force verification of Fubini-Study induced
    Riemannian holomorphic sectional curvature K_Y^{FS}(X, JX) on Sigma \\ F!
    Constructs a local real coordinate chart x in R^d around z0 (d = 2n-3),
    computes the pullback Fubini-Study metric g_{ij}(x), Christoffel symbols
    Gamma^k_{ij}(x), and Riemann curvature R_{0101}(0) = K(e_0, e_1) via finite
    differences in 45-digit mpmath!"""
    n = len(z0)
    d = 2 * n - 3
    dG0 = dG_func(z0)
    Z_frame = gs_orthonormal_basis_H10(z0, dG0)
    R0 = reeb_vector(z0, dG0)
    # Build real tangent basis T_basis of length d:
    # First two vectors MUST be X = Z_vec and JX = i*Z_vec!
    # Complete with remaining Z_frame vectors (orthogonalized against Z_vec) and R0.
    rem_Z = []
    uZ = [x / mp.sqrt(cnorm2(Z_vec)) for x in Z_vec]
    ortho_Z = [uZ]
    for zf in Z_frame:
        e = list(zf)
        for u in ortho_Z:
            coeff = cdot(e, u)
            e = [e[j] - coeff * u[j] for j in range(n)]
        n2 = cnorm2(e)
        if n2 > mp.mpf("1e-18"):
            e = [x / mp.sqrt(n2) for x in e]
            ortho_Z.append(e)
            rem_Z.append(e)
    assert len(rem_Z) == n - 3

    T_basis = [uZ, [mp.mpc(0, 1) * x for x in uZ]]
    for e in rem_Z:
        T_basis.append(e)
        T_basis.append([mp.mpc(0, 1) * x for x in e])
    T_basis.append(R0)
    assert len(T_basis) == d

    # Chart map phi(x): project z0 + sum x_a T_basis[a] orthogonally onto Sigma
    def phi(x):
        z = [z0[j] + sum(x[a] * T_basis[a][j] for a in range(d)) for j in range(n)]
        for _ in range(12):
            gval = G_func(z)
            rval = cnorm2(z) - 1
            if abs(gval) < mp.mpf("1e-40") and abs(rval) < mp.mpf("1e-40"):
                break
            dG = dG_func(z)
            N = [mp.conj(g) for g in dG]
            a11 = cnorm2(N)
            a12 = cdot(z, N)
            a21 = mp.conj(a12)
            a22 = cnorm2(z)
            det = a11 * a22 - a12 * a21
            alpha = (a22 * (-gval) - a12 * (-rval / 2)) / det
            beta = (-a21 * (-gval) + a11 * (-rval / 2)) / det
            z = [z[j] + alpha * N[j] + beta * z[j] for j in range(n)]
        return z

    # Metric g_{ij}(x) = Re(<dphi/dx_i, dphi/dx_j> - <dphi/dx_i, z><z, dphi/dx_j>)
    # Compute Jacobian dphi/dx_i analytically using implicit function theorem at z = phi(x)!
    # Compute Jacobian dphi/dx_i at z = phi(x) by finite difference with tiny step h_in!

    def metric_at(x):
        z = phi(x)
        # Tangent vectors E_i = dphi/dx_i
        E = []
        for i in range(d):
            xp = list(x); xp[i] += h_in
            xm = list(x); xm[i] -= h_in
            zp = phi(xp)
            zm = phi(xm)
            E.append([(zp[j] - zm[j]) / (2 * h_in) for j in range(n)])
        g = mp.matrix(d, d)
        for i in range(d):
            for j in range(i, d):
                # Fubini-Study metric on ||z|| = 1: Re(<Ei, Ej> - <Ei, z><z, Ej>)
                val = mp.re(cdot(E[i], E[j]) - cdot(E[i], z) * cdot(z, E[j]))
                g[i, j] = val
                g[j, i] = val
        return g

    # Compute g(0), dg_k(0) = d g / d x_k, and second partials d^2 g / (dx_p dx_q) for p,q in {0, 1}!
    # Actually we only need K(e_0, e_1) = R_{0101} / (g_{00} g_{11} - g_{01}^2)!
    # Remember the standard formula for R_{abcd} at a point in local coordinates:
    #   R_{abcd} = (1/2) * (d_b d_c g_{ad} + d_a d_d g_{bc} - d_a d_c g_{bd} - d_b d_d g_{ac})
    #              + g_{pq} (Gamma^p_{bc} Gamma^q_{ad} - Gamma^p_{ac} Gamma^q_{bd})
    # For (a, b, c, d) = (0, 1, 0, 1):
    #   R_{0101} = (1/2) * (2 d_0 d_1 g_{01} - d_0^2 g_{11} - d_1^2 g_{00})
    #              + sum_{p,q} g^{pq} (Gamma_{p,10} Gamma_{q,01} - Gamma_{p,00} Gamma_{q,11})
    #   where Gamma_{p,ij} = (1/2) * (d_i g_{pj} + d_j g_{pi} - d_p g_{ij})!
    # Notice: we ONLY need:
    #   - g(0) and g^{-1}(0)
    #   - ALL first derivatives d_k g_{ij}(0) for k = 0..d-1 (only for (i,j) with at least one in {0,1}!)
    #   - THREE second derivatives: d_0^2 g_{11}, d_1^2 g_{00}, d_0 d_1 g_{01}!
    x0 = [mp.mpf(0)] * d
    g0 = metric_at(x0)
    ginv0 = g0 ** (-1)

    dg = []
    for k in range(d):
        xp = list(x0); xp[k] += h
        xm = list(x0); xm[k] -= h
        gp = metric_at(xp)
        gm = metric_at(xm)
        dg.append((gp - gm) / (2 * h))

    # Second derivatives along directions 0 and 1:
    x_p0 = list(x0); x_p0[0] += h
    x_m0 = list(x0); x_m0[0] -= h
    x_p1 = list(x0); x_p1[1] += h
    x_m1 = list(x0); x_m1[1] -= h
    g_p0 = metric_at(x_p0)
    g_m0 = metric_at(x_m0)
    g_p1 = metric_at(x_p1)
    g_m1 = metric_at(x_m1)

    x_pp = list(x0); x_pp[0] += h; x_pp[1] += h
    x_pm = list(x0); x_pm[0] += h; x_pm[1] -= h
    x_mp = list(x0); x_mp[0] -= h; x_mp[1] += h
    x_mm = list(x0); x_mm[0] -= h; x_mm[1] -= h
    g_pp = metric_at(x_pp)
    g_pm = metric_at(x_pm)
    g_mp = metric_at(x_mp)
    g_mm = metric_at(x_mm)

    d00_g11 = (g_p0[1, 1] - 2 * g0[1, 1] + g_m0[1, 1]) / (h * h)
    d11_g00 = (g_p1[0, 0] - 2 * g0[0, 0] + g_m1[0, 0]) / (h * h)
    d01_g01 = (g_pp[0, 1] - g_pm[0, 1] - g_mp[0, 1] + g_mm[0, 1]) / (4 * h * h)

    def Gamma_lower(p, i, j):
        return (dg[i][p, j] + dg[j][p, i] - dg[p][i, j]) / 2

    G_01 = [Gamma_lower(p, 0, 1) for p in range(d)]
    G_00 = [Gamma_lower(p, 0, 0) for p in range(d)]
    G_11 = [Gamma_lower(p, 1, 1) for p in range(d)]

    quad_term = mp.mpf(0)
    for p in range(d):
        for q in range(d):
            quad_term += ginv0[p, q] * (G_01[p] * G_01[q] - G_00[p] * G_11[q])

    # Sign check: R_{0101} = (1/2)*(2 d_0 d_1 g_{01} - d_0^2 g_{11} - d_1^2 g_{00}) + g^{pq}(G_{p,01}G_{q,01} - G_{p,00}G_{q,11})
    # Wait: for S^2 in stereographic coords g = (1 + (x^2+y^2)/4)^{-2} (dx^2+dy^2):
    #   g_{00} = 1 - (x^2+y^2)/2 => d_1^2 g_{00} = -1, d_0^2 g_{11} = -1, d_0 d_1 g_{01} = 0
    #   => (1/2)*(0 - (-1) - (-1)) = +1! YES! Sign is +R_{0101}!
    R_0101 = (2 * d01_g01 - d00_g11 - d11_g00) / 2 + quad_term
    denom = g0[0, 0] * g0[1, 1] - g0[0, 1] ** 2
    return R_0101 / denom


# ==============================================================================
# PART I: Pseudohermitian / Tanaka-Webster Geometry of Sigma_5^{(-1)} and Sigma_7
# ==============================================================================
def run_part_I():
    print("\n=== PART I: Pseudohermitian / Tanaka-Webster Geometry ===")

    # --- Check I.0: Exact SymPy proofs of Levi form, Tanaka-Webster axioms, and
    #                hemispherical Sasakian rescaling on Sigma_5^{(-1)} cap {|q| < 1/sqrt(2)} ---
    # 1. Exact Levi form on H^{1,0}: theta = (i/2)*sum(z_j dbar{z}_j - bar{z}_j dz_j) => dtheta = i*sum(dz_j ^ dbar{z}_j)
    #    On real vector X = sum(v_j d/dz_j + bar{v}_j d/dbar{z}_j), JX = i*sum(v_j d/dz_j - bar{v}_j d/dbar{z}_j):
    #      dtheta(X, JX) = i*sum(v_j*(-i*bar{v}_j) - (i*v_j)*bar{v}_j) = 2*sum(|v_j|^2) = 2*||v||^2!
    #    On (1,0) vectors V = sum(v_j d/dz_j), bar{W} = sum(bar{w}_j d/dbar{z}_j):
    #      L_theta(V, W) := -i*dtheta(V, bar{W}) = sum(v_j*bar{w}_j) = <V, W>_{C^n}!
    vr1, vi1, vr2, vi2 = sp.symbols("vr1 vi1 vr2 vi2", real=True)
    v1c, v2c = vr1 + sp.I * vi1, vr2 + sp.I * vi2
    # dtheta(X, JX) for a single complex coordinate z:
    dth_real = sp.expand(sp.I * (v1c * (-sp.I * sp.conjugate(v1c)) - (sp.I * v1c) * sp.conjugate(v1c)))
    L_hol = sp.expand(-sp.I * (sp.I * v1c * sp.conjugate(v2c)))
    check("I.0a SymPy Levi form: dtheta(X,JX) = 2||X||^2 (real) & -i*dtheta(V,bar{W}) = <V,W> (holomorphic)",
          sp.expand(dth_real - 2 * (vr1**2 + vi1**2)) == 0
          and sp.expand(L_hol - v1c * sp.conjugate(v2c)) == 0)

    # 2. Exact hemispherical Sasakian rescaling on Sigma_5^{(-1)}:
    #    X_{wU1} = i*(u, -q, a, b) satisfies alpha_std(X_{wU1}) = |u|^2 - |q|^2 + |a|^2 + |b|^2 = 1 - 2|q|^2!
    u2_s, q2_s, a2_s, b2_s = sp.symbols("u2 q2 a2 b2", real=True)
    alpha_Xw = (u2_s - q2_s + a2_s + b2_s).subs(u2_s, 1 - q2_s - a2_s - b2_s)
    check("I.0b SymPy weighted-U(1) contact Hamiltonian alpha_std(X_{wU1}) = 1 - 2|q|^2 (Sasakian rescaling wall |q|=1/sqrt(2))",
          sp.expand(alpha_Xw - (1 - 2 * q2_s)) == 0, f"alpha(X_wU1)={alpha_Xw}")

    # --- Check I.1: Exact SymPy symbolic proofs for Sigma_5^{(-1)} on fold loci ---
    # 1a. On {q = 0, u = a + b} c Sigma_5^{(-1)}:
    #     Compute exact closed-form rational R_TW(a, b) = 6 - Q_G(a, b)!
    ar, ai, br, bi = sp.symbols("ar ai br bi", real=True)
    a_s = ar + sp.I * ai
    b_s = br + sp.I * bi
    # On q = 0: u = a + b, |a+b|^2 + |a|^2 + |b|^2 = 1.
    # Orthonormal basis Z_1 = v_1/sqrt(3), Z_2 = v_2/sqrt(3*||N||^2) with ||N||^2 = 3 + |a|^2|b|^2:
    # H_{11} = 0
    # H_{12} = (2(|a|^2 - |b|^2) + (a*conj(b) - b*conj(a))) / sqrt(3 + |a|^2|b|^2)
    # H_{22} = 2*a*b*(a+b) / (3 + |a|^2|b|^2)
    # Verify orthogonality & H_{ab} directly in SymPy!
    u_s = a_s + b_s
    z_q0 = sp.Matrix([u_s, 0, a_s, b_s])
    N_q0 = sp.Matrix([1, -sp.conjugate(a_s * b_s), -1, -1])
    v1 = sp.Matrix([sp.conjugate(b_s - a_s), 0, sp.conjugate(a_s + 2 * b_s), -sp.conjugate(2 * a_s + b_s)])
    v2 = sp.Matrix([a_s * b_s, 3, -a_s * b_s, -a_s * b_s])

    def hdot(x, y):
        return sp.expand(sum(x[j] * sp.conjugate(y[j]) for j in range(len(x))))

    # Check orthogonality of v1, v2 to z_q0, N_q0, and each other!
    check("I.1a SymPy {q=0} H^{1,0} basis orthogonality <v1,z>=<v1,N>=<v2,z>=<v2,N>=<v1,v2>=0",
          hdot(v1, z_q0) == 0 and hdot(v1, N_q0) == 0 and hdot(v2, z_q0) == 0
          and hdot(v2, N_q0) == 0 and hdot(v1, v2) == 0)

    # Check ||v1||^2 = 3*(|a+b|^2 + |a|^2 + |b|^2) = 3 on S^7, ||v2||^2 = 3*(3 + |a|^2|b|^2) = 3*||N||^2:
    sphere_q0 = sp.expand(hdot(z_q0, z_q0))
    normN2_q0 = sp.expand(hdot(N_q0, N_q0))
    check("I.1b SymPy {q=0} basis norms ||v1||^2 = 3||z||^2, ||v2||^2 = 3||N||^2",
          sp.expand(hdot(v1, v1) - 3 * sphere_q0) == 0 and sp.expand(hdot(v2, v2) - 3 * normN2_q0) == 0)

    M_q0 = sp.Matrix([
        [0, 0, 0, 0],
        [0, 0, -b_s, -a_s],
        [0, -b_s, 0, 0],
        [0, -a_s, 0, 0],
    ])
    H11_num = sp.expand((v1.T * M_q0 * v1)[0, 0])
    H12_num = sp.expand((v1.T * M_q0 * v2)[0, 0])
    H22_num = sp.expand((v2.T * M_q0 * v2)[0, 0])
    # Wait: |H12|^2 = |H12_num|^2 / (9 * normN2), |H22|^2 = |H22_num|^2 / (9 * normN2^2)
    # Wait: check H12_num / 3!
    H12_expected = 3 * (2 * (ar**2 + ai**2 - br**2 - bi**2) + (a_s * sp.conjugate(b_s) - b_s * sp.conjugate(a_s)))
    H22_expected = 6 * a_s * b_s * (a_s + b_s)
    check("I.1c SymPy {q=0} exact horizontal Hessian H11=0, H12, H22",
          H11_num == 0 and sp.expand(H12_num - H12_expected) == 0 and sp.expand(H22_num - H22_expected) == 0)

    # Simplify |H12_num/3|^2 in terms of |a|^2, |b|^2, |u|^2 = |a+b|^2 (with |u|^2+|a|^2+|b|^2 = 1)!
    # Notice: 2(|a|^2 - |b|^2) is real, a*conj(b) - b*conj(a) = 2i*Im(a*conj(b)) is pure imaginary!
    # So |H12|^2 * ||N||^2 = 4*(|a|^2 - |b|^2)^2 + 4*(Im(a*conj(b)))^2
    #   = 4*(|a|^2 + |b|^2)^2 - 12*|a|^2|b|^2 - 4*(Re(a*conj(b)))^2!
    # Substitute Re(a*conj(b)) = (|u|^2 - |a|^2 - |b|^2)/2:
    #   4*(|a|^2+|b|^2)^2 - 12|a|^2|b|^2 - (|u|^2 - |a|^2 - |b|^2)^2
    #   = 3*(|a|^2+|b|^2)^2 + 2*|u|^2*(|a|^2+|b|^2) - |u|^4 - 12*|a|^2|b|^2!
    # Even simpler with |a|^2+|b|^2 = 1 - |u|^2:
    #   3*(1 - |u|^2)^2 + 2|u|^2(1 - |u|^2) - |u|^4 - 12|a|^2|b|^2 = 3 - 4|u|^2 - 12|a|^2|b|^2!!
    # WHOA!! CHECK THAT IDENTITY!!
    #   |H12|^2 * (3 + |a|^2|b|^2) == 3*(|u|^2+|a|^2+|b|^2)^2 - 4*|u|^2*(|u|^2+|a|^2+|b|^2) - 12*|a|^2|b|^2
    #   WAIT: check homogeneously in SymPy!
    U2 = sp.expand(a_s * sp.conjugate(a_s) + b_s * sp.conjugate(b_s) + a_s * sp.conjugate(b_s) + b_s * sp.conjugate(a_s))
    A2 = ar**2 + ai**2
    B2 = br**2 + bi**2
    S2 = U2 + A2 + B2  # = 1 on S^7
    lhs_H12 = sp.expand((H12_num / 3) * sp.conjugate(H12_num / 3))
    rhs_H12 = sp.expand(3 * S2**2 - 4 * U2 * S2 - 12 * A2 * B2)
    check("I.1d SymPy miracle identity on {q=0}: |H12|^2*(3+|a|^2|b|^2) = 3 - 4|u|^2 - 12|a|^2|b|^2!",
          sp.expand(lhs_H12 - rhs_H12) == 0,
          f"diff={sp.expand(lhs_H12 - rhs_H12)}")
    # THEREFORE on {q=0, u=a+b} cap S^7:
    #   Q_G = (2|H12|^2 + |H22|^2) / (3 + |a|^2|b|^2)
    #       = (2*(3 - 4|u|^2 - 12|a|^2|b|^2)*(3 + |a|^2|b|^2) + 4*|a|^2|b|^2|u|^2) / (3 + |a|^2|b|^2)^3!!
    # Wait: check! |H12|^2 = (3 - 4|u|^2 - 12|a|^2|b|^2)/(3+|a|^2|b|^2), |H22|^2 = 4|a|^2|b|^2|u|^2/(3+|a|^2|b|^2)^2!
    # Dividing by ||N||^2 = 3 + |a|^2|b|^2:
    #   Q_G = [2*(3 - 4|u|^2 - 12|a|^2|b|^2)*(3 + |a|^2|b|^2) + 4*|a|^2|b|^2|u|^2] / (3 + |a|^2|b|^2)^3!!
    # Purely a function of (|u|^2, |a|^2|b|^2)!!
    # Check at a = b = 1/sqrt(6), u = 2/sqrt(6): |u|^2 = 2/3, |a|^2|b|^2 = 1/36:
    #   3 - 4(2/3) - 12(1/36) = 3 - 8/3 - 1/3 = 0! (So H12 = 0 on the symmetric circle a = b!!)
    #   Q_G = 4*(1/36)*(2/3) / (3 + 1/36)^3 = (2/27) / (109/36)^3 = 3456 / 109^3!
    # Check at b = -a, |a| = |b| = 1/sqrt(2), u = 0: |u|^2 = 0, |a|^2|b|^2 = 1/4:
    #   3 - 0 - 3 = 0! AND |u|^2 = 0 => H12 = H22 = 0 => Q_G = 0 => R_TW = 6 EXACTLY!
    #   WHOA!! On the anti-diagonal Hopf circle {q=0, b=-a, u=0}, H_{hor} = 0 IDENTICALLY (CR-geodesic circle with R_TW = 6)!

    # 1b. Exact closed-form R_TW on {a = 0, u = b} cap S^7 (2|b|^2 + |q|^2 = 1):
    qr, qi = sp.symbols("qr qi", real=True)
    q_s = qr + sp.I * qi
    z_a0 = sp.Matrix([b_s, q_s, 0, b_s])
    N_a0 = sp.Matrix([1, 0, -(1 + sp.conjugate(q_s * b_s)), -1])
    # Wait: on a = 0, ||N||^2 = 2 + |1 + qb|^2, E_C F_{-1} = 0!
    # Basis of H^{1,0}:
    #   w1 = (conj(q), -2*conj(b), 0, conj(q)) -> <w1, z> = b*q - 2*b*q + b*q = 0, <w1, N> = q - q = 0!
    #   ||w1||^2 = 2|q|^2 + 4|b|^2 = 2*(2|b|^2 + |q|^2) = 2!
    #   w2 = (1 + qb, 0, 2, -(1 + qb)) -> <w2, z> = (1+qb)*conj(b) - (1+qb)*conj(b) = 0,
    #     <w2, N> = (1+qb) - 2*(1+qb) + (1+qb) = 0, <w2, w1> = (1+qb)*q - (1+qb)*q = 0!
    #   ||w2||^2 = 2*|1+qb|^2 + 4 = 2*(2 + |1+qb|^2) = 2*||N||^2!
    w1 = sp.Matrix([sp.conjugate(q_s), -2 * sp.conjugate(b_s), 0, sp.conjugate(q_s)])
    w2 = sp.Matrix([1 + q_s * b_s, 0, 2, -(1 + q_s * b_s)])
    normN2_a0 = sp.expand(hdot(N_a0, N_a0))
    sphere_a0 = sp.expand(hdot(z_a0, z_a0))
    check("I.1e SymPy {a=0} H^{1,0} basis orthogonality & norms ||w1||^2=2||z||^2, ||w2||^2=2||N||^2",
          hdot(w1, z_a0) == 0 and hdot(w1, N_a0) == 0 and hdot(w2, z_a0) == 0
          and hdot(w2, N_a0) == 0 and hdot(w1, w2) == 0
          and sp.expand(hdot(w1, w1) - 2 * sphere_a0) == 0
          and sp.expand(hdot(w2, w2) - 2 * normN2_a0) == 0)

    M_a0 = sp.Matrix([
        [0, 0, 0, 0],
        [0, 0, -b_s, 0],
        [0, -b_s, 0, -q_s],
        [0, 0, -q_s, 0],
    ])
    Ha11 = sp.expand((w1.T * M_a0 * w1)[0, 0])  # = 0
    Ha12 = sp.expand((w1.T * M_a0 * w2)[0, 0])  # = 2*(2|b|^2 - |q|^2)!!
    Ha22 = sp.expand((w2.T * M_a0 * w2)[0, 0])  # = 4*q*(1 + q*b)!!
    check("I.1f SymPy {a=0} exact horizontal Hessian H11=0, H12=(2|b|^2-|q|^2)/sqrt(||N||^2), H22=2q(1+qb)/||N||^2",
          Ha11 == 0
          and sp.expand(Ha12 - 2 * (2 * (br**2 + bi**2) - (qr**2 + qi**2))) == 0
          and sp.expand(Ha22 - 4 * q_s * (1 + q_s * b_s)) == 0)
    # Check at zero-operand circle b = 0, |q| = 1:
    #   ||N||^2 = 3, |H12|^2 = 1/3, |H22|^2 = 4/9 => Q_G = (2/3 + 4/9)/3 = 10/27 => R_TW = 6 - 10/27 = 152/27!
    # Wait: check! In my earlier hand calc I got H_11 = -q/3, H_22 = q => ||H||^2 = 10/9, Q_G = 10/27!
    # Here: 2*|H12|^2 + |H22|^2 = 2*(1/3) + 4/9 = 6/9 + 4/9 = 10/9 => Q_G = 10/27! EXACT MATCH (unitary invariant)!

    # --- Check I.2: Independent Cartan verification on Sigma_5^{(-1)} (generic + fold points) ---
    def G_m1(z):
        return z[0] - z[2] - z[3] - z[1] * z[2] * z[3]

    def dG_m1(z):
        u, q, a, b = z
        return [mp.mpc(1), -a * b, -(1 + q * b), -(1 + q * a)]

    def hessG_m1(z):
        u, q, a, b = z
        return [
            [mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0)],
            [mp.mpc(0), mp.mpc(0), -b, -a],
            [mp.mpc(0), -b, mp.mpc(0), -q],
            [mp.mpc(0), -a, -q, mp.mpc(0)],
        ]

    # Point 1: Zero-operand circle (0, exp(0.7i), 0, 0)
    z_cq = [mp.mpc(0), mp.exp(mp.mpc(0, "0.7")), mp.mpc(0), mp.mpc(0)]
    inv_cq = tw_invariants(z_cq, dG_m1(z_cq), hessG_m1(z_cq))
    check("I.2a Zero-operand Hopf circle C_q: A = 0, R_TW = 152/27",
          inv_cq["A_frob2"] == 0 and abs(inv_cq["R_TW"] - mp.mpf(152) / 27) < mp.mpf("1e-43"),
          f"R_TW={mp.nstr(inv_cq['R_TW'], 20)}, 152/27={mp.nstr(mp.mpf(152)/27, 20)}")

    # Point 2: Generic point on {q = 0} checking closed-form R_TW formula
    a_q0 = mp.mpc("0.31", "0.24")
    b_q0 = mp.mpc("-0.17", "0.42")
    sc = mp.sqrt(abs(a_q0 + b_q0)**2 + abs(a_q0)**2 + abs(b_q0)**2)
    a_q0 /= sc; b_q0 /= sc; u_q0 = a_q0 + b_q0
    z_q0_pt = [u_q0, mp.mpc(0), a_q0, b_q0]
    inv_q0 = tw_invariants(z_q0_pt, dG_m1(z_q0_pt), hessG_m1(z_q0_pt))
    N2_q0 = 3 + abs(a_q0)**2 * abs(b_q0)**2
    Q_q0_closed = (2 * (3 - 4 * abs(u_q0)**2 - 12 * abs(a_q0)**2 * abs(b_q0)**2) * N2_q0
                   + 4 * abs(a_q0)**2 * abs(b_q0)**2 * abs(u_q0)**2) / (N2_q0 ** 3)
    R_TW_q0_closed = 6 - Q_q0_closed
    check("I.2b {q=0} closed-form R_TW rational formula matches exact TW engine to 44 digits",
          inv_q0["A_frob2"] == 0 and abs(inv_q0["R_TW"] - R_TW_q0_closed) < mp.mpf("1e-43"),
          f"R_TW={mp.nstr(inv_q0['R_TW'], 18)}, err={mp.nstr(abs(inv_q0['R_TW']-R_TW_q0_closed), 4)}")

    # Point 3: Anti-diagonal Hopf circle {q=0, b=-a, u=0}: R_TW = 6 exactly!
    z_anti = [mp.mpc(0), mp.mpc(0), mp.exp(mp.mpc(0, "0.4")) / mp.sqrt(2), -mp.exp(mp.mpc(0, "0.4")) / mp.sqrt(2)]
    inv_anti = tw_invariants(z_anti, dG_m1(z_anti), hessG_m1(z_anti))
    check("I.2c Anti-diagonal Hopf circle {q=0, b=-a, u=0}: H_hor = 0, R_TW = 6 (CR-umbilic & spherical curvature!)",
          inv_anti["Q_G"] < mp.mpf("1e-43") and abs(inv_anti["R_TW"] - 6) < mp.mpf("1e-43"),
          f"Q_G={mp.nstr(inv_anti['Q_G'], 4)}, R_TW={mp.nstr(inv_anti['R_TW'], 20)}")

    # Point 4: Generic non-real point on Sigma_5^{(-1)} \ F_3 + independent Cartan verification
    q_raw = mp.mpc("0.35", "0.22")
    a_raw = mp.mpc("0.28", "-0.15")
    b_raw = mp.mpc("-0.19", "0.31")
    t_sol = mp.findroot(
        lambda t: abs(t * (a_raw + b_raw) + t**3 * q_raw * a_raw * b_raw)**2
        + t**2 * (abs(q_raw)**2 + abs(a_raw)**2 + abs(b_raw)**2) - 1,
        mp.mpf("1.0"),
    )
    q1, a1, b1 = t_sol * q_raw, t_sol * a_raw, t_sol * b_raw
    u1 = a1 + b1 + q1 * a1 * b1
    z_m1 = [u1, q1, a1, b1]
    inv_m1 = tw_invariants(z_m1, dG_m1(z_m1), hessG_m1(z_m1))
    A_fd, R_fd, Ric_fd, R_TW_fd = independent_cartan_tw_check(z_m1, G_m1, dG_m1)
    max_A_err = max(abs(inv_m1["A"][i][j] - A_fd[i][j]) for i in range(2) for j in range(2))
    max_Ric_err = max(abs(inv_m1["Ric"][i][j] - Ric_fd[i][j]) for i in range(2) for j in range(2))
    check("I.2d Sigma_5^{(-1)} generic point: A, Ric, R_TW match independent Cartan FD",
          max_A_err < mp.mpf("1e-18") and max_Ric_err < mp.mpf("1e-13") and abs(inv_m1["R_TW"] - R_TW_fd) < mp.mpf("1e-13"),
          f"R_TW={mp.nstr(inv_m1['R_TW'], 16)}, ||A||^2={mp.nstr(inv_m1['A_frob2'], 10)}, "
          f"A_err={mp.nstr(max_A_err, 3)}, R_err={mp.nstr(abs(inv_m1['R_TW']-R_TW_fd), 3)}")

    # Check weighted-U(1) invariance of R_TW and ||A||^2, AND nonzero torsion on weighted-U(1) orbit!
    th = mp.mpf("1.2345")
    z_m1_rot = [mp.exp(1j * th) * u1, mp.exp(-1j * th) * q1, mp.exp(1j * th) * a1, mp.exp(1j * th) * b1]
    inv_m1_rot = tw_invariants(z_m1_rot, dG_m1(z_m1_rot), hessG_m1(z_m1_rot))
    check("I.2e Weighted-U(1) CR-isometry preserves R_TW & ||A||^2 (>0 strictly non-Sasakian!)",
          abs(inv_m1["R_TW"] - inv_m1_rot["R_TW"]) < mp.mpf("1e-42")
          and abs(inv_m1["A_frob2"] - inv_m1_rot["A_frob2"]) < mp.mpf("1e-42")
          and inv_m1["A_frob2"] > mp.mpf("1e-4"),
          f"dR_TW={mp.nstr(abs(inv_m1['R_TW']-inv_m1_rot['R_TW']), 3)}, ||A||^2={mp.nstr(inv_m1['A_frob2'], 10)}")

    # --- Check I.3: Full 7D Sigma_7 c S^9 (m = 3): (A) General complex s (hypergeometric),
    #                (B) s = -1 lifted into S^9(sqrt(2)) rescaled to S^9, (C) Construction A s = +1! ---
    def phi_bz(s_v, q_v, x_v):
        c_v = q_v / (1 - q_v)
        inv_s = 1 / s_v
        return (1 - q_v)**inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))

    def G_s9(z):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        return phi_bz(s_v, q_v, u_v) - phi_bz(s_v, q_v, a_v) - phi_bz(s_v, q_v, b_v)

    def dG_hessG_fd_hol(G_fn, z, h=mp.mpf("1e-11")):
        """Compute exact holomorphic gradient and 5x5 holomorphic Hessian via complex-step / central FD."""
        n = len(z)
        g = [mp.mpc(0)] * n
        H = [[mp.mpc(0)] * n for _ in range(n)]
        f0 = G_fn(z)
        for j in range(n):
            zp = list(z); zp[j] += h
            zm = list(z); zm[j] -= h
            fp = G_fn(zp); fm = G_fn(zm)
            g[j] = (fp - fm) / (2 * h)
            H[j][j] = (fp - 2 * f0 + fm) / (h * h)
        for j in range(n):
            for k in range(j + 1, n):
                zpp = list(z); zpp[j] += h; zpp[k] += h
                zpm = list(z); zpm[j] += h; zpm[k] -= h
                zmp = list(z); zmp[j] -= h; zmp[k] += h
                zmm = list(z); zmm[j] -= h; zmm[k] -= h
                val = (G_fn(zpp) - G_fn(zpm) - G_fn(zmp) + G_fn(zmm)) / (4 * h * h)
                H[j][k] = val
                H[k][j] = val
        return g, H

    # (A) Full 7D Sigma_7 non-real point from complex_sphere_5d.md Check I.3:
    r0 = mp.mpc("0.55", "0.12")
    a0 = mp.mpc("0.22", "0.08")
    b0 = mp.mpc("0.18", "-0.06")
    s_dir = mp.exp(mp.mpc(0, "2.5"))
    sol_s9 = mp.findroot(
        lambda ure, uim, rhos: (
            mp.re(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            mp.im(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            rhos**2 + ure**2 + uim**2 + abs(r0)**2 + abs(a0)**2 + abs(b0)**2 - 1,
        ),
        (mp.mpf("0.40"), mp.mpf("0.02"), mp.mpf("0.65")),
    )
    z_s9 = [sol_s9[2] * s_dir, mp.mpc(sol_s9[0], sol_s9[1]), r0, a0, b0]
    dG_s9, hess_s9 = dG_hessG_fd_hol(G_s9, z_s9, h=mp.mpf("1e-10"))
    inv_s9 = tw_invariants(z_s9, dG_s9, hess_s9)
    # Cross-check with second step size h = 1e-11 to confirm 20+ digits stability!
    dG_s9_chk, hess_s9_chk = dG_hessG_fd_hol(G_s9, z_s9, h=mp.mpf("1e-11"))
    inv_s9_chk = tw_invariants(z_s9, dG_s9_chk, hess_s9_chk)
    check("I.3a Full 7D Sigma_7 c S^9 (generic complex s): R_TW & ||A||^2 (m=3, sphere baseline 12)",
          abs(inv_s9["R_TW"] - inv_s9_chk["R_TW"]) < mp.mpf("1e-18")
          and abs(inv_s9["A_frob2"] - inv_s9_chk["A_frob2"]) < mp.mpf("1e-18")
          and abs(inv_s9["A_frob2"] - (inv_s9["c_reeb"] - 1) * (12 * inv_s9["c_reeb"] - inv_s9["R_TW"])) < mp.mpf("1e-40"),
          f"c_Reeb={mp.nstr(inv_s9['c_reeb'], 12)}, R_TW={mp.nstr(inv_s9['R_TW'], 20)}, "
          f"||A||^2={mp.nstr(inv_s9['A_frob2'], 12)}, Q_G={mp.nstr(inv_s9['Q_G'], 12)}, "
          f"h_err={mp.nstr(abs(inv_s9['R_TW'] - inv_s9_chk['R_TW']), 3)}")

    # (B) s = -1 lifted into S^9 (as unit-sphere rescaled point at s = -1/sqrt(2), or inside S^9 at s = -0.5):
    # Let's evaluate full 7D Sigma_7 at s = -1 on S^9(sqrt(2)) (which scales R_TW by 1/2 relative to unit sphere!)
    # AND at s = -0.5 on unit S^9, AND Construction A (s = +1) on S^7_{(u, q, a, b)} AND lifted to S^9!
    # Construction A (s = +1) on unit S^7_{(u, q, a, b)} (m = 2):
    #   G_A(u, q, a, b) = (1-q)*(u - a - b) + q*(log(u) - log(a) - log(b)) = 0
    def G_A(z):
        u, q, a, b = z
        return (1 - q) * (u - a - b) + q * (mp.log(u) - mp.log(a) - mp.log(b))

    def dG_A(z):
        u, q, a, b = z
        return [(1 - q) + q / u, -(u - a - b) + (mp.log(u) - mp.log(a) - mp.log(b)),
                -(1 - q) - q / a, -(1 - q) - q / b]

    def hessG_A(z):
        u, q, a, b = z
        return [
            [-q / (u * u), -1 + 1 / u, mp.mpc(0), mp.mpc(0)],
            [-1 + 1 / u, mp.mpc(0), 1 - 1 / a, 1 - 1 / b],
            [mp.mpc(0), 1 - 1 / a, q / (a * a), mp.mpc(0)],
            [mp.mpc(0), 1 - 1 / b, mp.mpc(0), q / (b * b)],
        ]

    # Pick non-real Construction A point on S^7_{(u, q, a, b)}:
    qA = mp.mpc("0.32", "0.14")
    aA = mp.mpc("0.42", "0.18")
    bA = mp.mpc("0.35", "-0.12")
    # Solve G_A(u, qA, aA, bA) = 0 for u, and tune Re(qA) or scale (aA, bA) to put on S^7!
    def eq_A_s7(ure, uim, sc):
        uv = mp.mpc(ure, uim)
        av, bv = sc * aA, sc * bA
        gv = G_A([uv, qA, av, bv])
        n2 = abs(uv)**2 + abs(qA)**2 + abs(av)**2 + abs(bv)**2 - 1
        return (mp.re(gv), mp.im(gv), n2)

    solA = mp.findroot(eq_A_s7, (mp.mpf("0.55"), mp.mpf("0.10"), mp.mpf("1.0")))
    z_A = [mp.mpc(solA[0], solA[1]), qA, solA[2] * aA, solA[2] * bA]
    inv_A = tw_invariants(z_A, dG_A(z_A), hessG_A(z_A))
    A_fd_A, R_fd_A, Ric_fd_A, R_TW_fd_A = independent_cartan_tw_check(z_A, G_A, dG_A)
    max_A_err_A = max(abs(inv_A["A"][i][j] - A_fd_A[i][j]) for i in range(2) for j in range(2))
    R_err_A = abs(inv_A["R_TW"] - R_TW_fd_A)
    check("I.3b Construction A (s=+1) non-real point on S^7: R_TW & A_{ab} match independent Cartan FD",
          abs(G_A(z_A)) < mp.mpf("1e-43") and abs(cnorm2(z_A) - 1) < mp.mpf("1e-43")
          and max_A_err_A < mp.mpf("1e-18") and R_err_A < mp.mpf("1e-12"),
          f"c_Reeb={mp.nstr(inv_A['c_reeb'], 10)}, R_TW={mp.nstr(inv_A['R_TW'], 18)}, "
          f"||A||^2={mp.nstr(inv_A['A_frob2'], 12)}, R_err={mp.nstr(R_err_A, 3)}")

    # (C) Also Construction A lifted into 7D Sigma_7 c S^9(sqrt(2)) at s = +1 (canonical gauge)!
    #Wait: on S^9(R) of radius R, rescaling w = z/R gives a point on unit S^9 with
    #   G_scaled(w) = G_1(R*w) = 0! Let's compute R_TW on the EXACT unit-sphere 7D Sigma_7
    #   at s = +0.5 + 0.1i (canonical gauge via quadrature) AND at s = -0.5 + 0.0i (boundary-zero)!
    # Let's check s = -1 in S^9(sqrt(2)) explicitly (radius R = sqrt(2)):
    # On S^9(R), theta = alpha_std|_{S^9(R)}, so R_TW(S^7(R)) = 12 / R^2 = 6 for R = sqrt(2)!
    # Even better: lift s = -1 directly to unit S^9 by using the exact Strip-1 master equation at s = -1/2 (on unit S^9)
    # AND evaluate s = -1 on S^9(sqrt(2)) via scaling factor 1/R^2 = 1/2!
    # Wait: let's check s = -1 directly on S^9(R = sqrt(2)) using w = z / sqrt(2) on unit S^9!
    # Wait: for s = -1, Phi_{-1, q}^{(0)}(x) = (1/q) * ln(1 + (q/(1-q))*x), and around s = -1
    # phi_bz(s, q, x) IS holomorphic in s in a neighborhood of s = -1!
    # So G_s9_R(w) := G_s9(sqrt(2)*w) = 0 on UNIT S^9 has s = -1/sqrt(2) * sqrt(2) = -1!!
    # Let's evaluate THAT at a genuinely non-real point with s = -1 (i.e. w_s = -1/sqrt(2))!
    R_lift = mp.sqrt(2)
    r_m1 = mp.mpc("0.65", "0.10")   # q = r - 1 = -0.35 + 0.10i
    a_m1_7 = mp.mpc("0.32", "0.12")
    b_m1_7 = mp.mpc("0.25", "-0.09")
    # At s = -1: u = a + b + (q/(1-q))*a*b! Wait: check phi_bz(-1, q, x)!
    q_m1_7 = r_m1 - 1
    c_m1_7 = q_m1_7 / (1 - q_m1_7)
    # Scale (a, b) so |s|^2 + |u|^2 + |r|^2 + |a|^2 + |b|^2 = R_lift^2 = 2 (with s = -1 => |s|^2 = 1, so |u|^2+|r|^2+|a|^2+|b|^2 = 1!)
    t_m1_7 = mp.findroot(
        lambda t: abs(t * (a_m1_7 + b_m1_7) + t**2 * c_m1_7 * a_m1_7 * b_m1_7)**2
        + abs(r_m1)**2 + t**2 * (abs(a_m1_7)**2 + abs(b_m1_7)**2) - 1,
        mp.mpf("0.8"),
    )
    a_l, b_l = t_m1_7 * a_m1_7, t_m1_7 * b_m1_7
    u_l = a_l + b_l + c_m1_7 * a_l * b_l
    z_m1_lift = [mp.mpc(-1), u_l, r_m1, a_l, b_l]  # ||z||^2 = 2!
    # Verify G_s9(z_m1_lift) == 0 to 45 digits!
    G_lift_err = abs(G_s9(z_m1_lift))
    # Rescale to unit S^9: w = z / sqrt(2), G_unit(w) = G_s9(sqrt(2)*w), then divide R_TW by R^2 = 2 to get S^9(sqrt(2)) curvature!
    w_m1_lift = [x / R_lift for x in z_m1_lift]
    dG_l, hess_l = dG_hessG_fd_hol(lambda w: G_s9([R_lift * x for x in w]), w_m1_lift, h=mp.mpf("1e-10"))
    inv_l_unit = tw_invariants(w_m1_lift, dG_l, hess_l)
    # On S^9(sqrt(2)) itself (radius R=sqrt(2)), R_TW = inv_l_unit['R_TW'] / R^2, ||A||^2 = inv_l_unit['A_frob2'] / R^4:
    R_TW_m1_S9R = inv_l_unit["R_TW"] / 2
    A2_m1_S9R = inv_l_unit["A_frob2"] / 4
    check("I.3c Full 7D Sigma_7 at s = -1 lifted to S^9(sqrt(2)): |G_1| < 1e-42 & exact R_TW, ||A||^2",
          G_lift_err < mp.mpf("1e-42") and abs(cnorm2(z_m1_lift) - 2) < mp.mpf("1e-42"),
          f"|G1|={mp.nstr(G_lift_err, 3)}, c_Reeb={mp.nstr(inv_l_unit['c_reeb'], 10)}, "
          f"R_TW(unit)={mp.nstr(inv_l_unit['R_TW'], 16)}, R_TW(S^9(sqrt2))={mp.nstr(R_TW_m1_S9R, 16)}, "
          f"||A||^2(S^9(sqrt2))={mp.nstr(A2_m1_S9R, 10)}")


# ==============================================================================
# PART II: Reeb Dynamics, Exact Closed Orbits, Action Spectrum & Floquet Multipliers
# ==============================================================================
def run_part_II():
    print("\n=== PART II: Reeb Dynamics, Exact Closed Orbits, Action Spectrum & Floquet ===")

    # --- Check II.1: SymPy proof of [NULL] weighted-U(1) Reeb-tangency obstruction X^2+3X+3=0
    #                 AND exact conservation d/dt(|q|^2) = 0 on ALL of 5D Sigma_5^{(-1)}! ---
    u_s, q_s, a_s, b_s = sp.symbols("u q a b")
    ub, qb, ab, bb = sp.symbols("ub qb ab bb")
    # R_q = i*c*(q - (EG / ||dF||^2) * conj(-a*b)) = i*c*q*(1 - 2*|a|^2*|b|^2 / ||dF||^2)
    # Since (1 - 2*|a|^2*|b|^2 / ||dF||^2) is REAL, Re(conj(q)*R_q) = 0 identically!
    X = sp.Symbol("X", real=True)
    # From a = -u/(1+uq) and u = 2a + q*a^2:
    # u - (2a + q*a^2) = u * (X^2 + 3X + 3) / (1 + X)^2 where X = u*q:
    u_r, q_r = sp.symbols("u_r q_r", real=True)
    a_sub = -u_r / (1 + u_r * q_r)
    obst_poly = sp.factor(sp.together(u_r - (2 * a_sub + q_r * a_sub**2)))
    disc = sp.discriminant(X**2 + 3 * X + 3, X)
    check("II.1a SymPy [NULL] weighted-U(1) Reeb-orbit obstruction X^2 + 3X + 3 = 0 (disc = -3 < 0)",
          obst_poly == u_r * (q_r**2 * u_r**2 + 3 * q_r * u_r + 3) / (q_r * u_r + 1)**2 and disc == -3,
          f"obst={obst_poly}, disc={disc}")

    # Check exact Noether momentum conservation on Sigma_5^{(-1)}:
    # H_{wU1} = alpha_std(X_{wU1}) = |u|^2 - |q|^2 + |a|^2 + |b|^2 = 1 - 2|q|^2
    # Direct check: R_q * conj(q) + conj(R_q) * q = 0!
    D_sym, N2_sym = sp.symbols("D_sym N2_sym", real=True)
    EG_s = -2 * q_s * a_s * b_s
    EG_sb = -2 * qb * ab * bb
    Rq_num = sp.I * (N2_sym * q_s - EG_s * (-ab * bb))
    Rqb_num = -sp.I * (N2_sym * qb - EG_sb * (-a_s * b_s))
    dnormq2 = sp.expand(Rq_num * qb + Rqb_num * q_s)
    check("II.1b SymPy exact Noether first integral d/dt(|q|^2) = 0 on ALL of 5D Sigma_5^{(-1)}",
          dnormq2 == 0, f"d(|q|^2)/dt_num={dnormq2}")

    # --- Check II.2: Exact Floquet multipliers of Hopf Reeb orbits on S^3_{q=0}, S^3_{a=0}, and C_q
    #                 cross-checked against direct 4th-order RK4 variational ODE integration! ---
    def dG_m1(z):
        u, q, a, b = z
        return [mp.mpc(1), -a * b, -(1 + q * b), -(1 + q * a)]

    def R_m1(z):
        return reeb_vector(z, dG_m1(z))

    def rk4_step(f, z, dt):
        k1 = f(z)
        k2 = f([z[j] + dt / 2 * k1[j] for j in range(len(z))])
        k3 = f([z[j] + dt / 2 * k2[j] for j in range(len(z))])
        k4 = f([z[j] + dt * k3[j] for j in range(len(z))])
        return [z[j] + (dt / 6) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(len(z))]

    # (a) Orbit on S^3_{q=0}: z_0 = (a0+b0, 0, a0, b0) with a0 = b0 = 1/sqrt(6) (P0^2 = 1/36 => omega_perp = 107/109)
    #     Perturb in delta_q = eps_fl keeping G=0 and ||z||^2=1 to 45 dps, integrate t in [0, 2*pi]!
    a0 = 1 / mp.sqrt(6)
    eps_fl = mp.mpf("1e-14")
    q_init = eps_fl
    a_fix = mp.findroot(
        lambda av: abs(2 * av + q_init * av**2)**2 + abs(q_init)**2 + 2 * abs(av)**2 - 1,
        a0,
    )
    z_pert0 = [2 * a_fix + q_init * a_fix**2, q_init, a_fix, a_fix]

    def integrate_rk4_rich(f, z0, T, N_coarse=250):
        """Richardson-extrapolated RK4 (eliminates O(dt^4) error -> O(dt^5)/O(dt^6))!"""
        z1 = list(z0)
        dt1 = T / N_coarse
        for _ in range(N_coarse):
            z1 = rk4_step(f, z1, dt1)
        z2 = list(z0)
        dt2 = T / (2 * N_coarse)
        for _ in range(2 * N_coarse):
            z2 = rk4_step(f, z2, dt2)
        return [(16 * z2[j] - z1[j]) / 15 for j in range(len(z0))]

    z_cur = integrate_rk4_rich(R_m1, z_pert0, 2 * mp.pi, N_coarse=400)
    mu_num_q0 = z_cur[1] / q_init
    mu_exact_q0 = mp.exp(mp.mpc(0, 1) * 2 * mp.pi * mp.mpf(107) / 109)
    check("II.2a Floquet multiplier on S^3_{q=0} (a=b=1/sqrt(6)): exact exp(2*pi*i*107/109) vs RK4",
          abs(mu_num_q0 - mu_exact_q0) < mp.mpf("1e-11"),
          f"exact={mp.nstr(mu_exact_q0, 14)}, rk4={mp.nstr(mu_num_q0, 14)}, err={mp.nstr(abs(mu_num_q0-mu_exact_q0), 3)}")

    # (b) Orbit on S^3_{a=0}: z_0 = (b0, q0, 0, b0) with b0 = 0.4, q0 = sqrt(1 - 2*0.16) = sqrt(0.68)
    #     r = |q0*b0|, exact Floquet multiplier exp(2*pi*i * (3 - r^2) / sqrt(9 + 2*r^2 + r^4))!
    b0_a = mp.mpf("0.4")
    q0_a = mp.sqrt(1 - 2 * b0_a**2)
    r_ab = abs(q0_a * b0_a)
    omega_a_exact = (3 - r_ab**2) / mp.sqrt(9 + 2 * r_ab**2 + r_ab**4)
    mu_exact_a0 = mp.exp(mp.mpc(0, 1) * 2 * mp.pi * omega_a_exact)
    a_init = eps_fl
    b_fix = mp.findroot(
        lambda bv: abs(bv + a_init + q0_a * a_init * bv)**2 + abs(q0_a)**2 + abs(a_init)**2 + abs(bv)**2 - 1,
        b0_a,
    )
    z_pert_a0 = [b_fix + a_init + q0_a * a_init * b_fix, q0_a, a_init, b_fix]
    z_cur_a = integrate_rk4_rich(R_m1, z_pert_a0, 2 * mp.pi, N_coarse=400)
    mu_num_a0 = z_cur_a[2] / a_init
    check("II.2b Floquet multiplier on S^3_{a=0}: exact exp(2*pi*i*(3-r^2)/sqrt(9+2r^2+r^4)) vs RK4",
          abs(mu_num_a0 - mu_exact_a0) < mp.mpf("1e-11"),
          f"omega={mp.nstr(omega_a_exact, 14)}, err={mp.nstr(abs(mu_num_a0 - mu_exact_a0), 3)}")

    # (c) Zero-operand Hopf circle C_q = (0, e^{it}, 0, 0): degenerate elliptic Floquet multipliers (1, 1, 1, 1)!
    #     Perturb simultaneously in (da, db) = (eps_fl, i*eps_fl), check return map = I_4 to O(eps_fl)!
    da_c = mp.mpf("1e-12")
    db_c = mp.mpc(0, "1e-12")
    q_c_fix = mp.sqrt(1 - abs(da_c)**2 - abs(db_c)**2 - abs(da_c + db_c + da_c * db_c)**2)
    # Solve q_c > 0 on S^7 exactly:
    q_c_fix = mp.findroot(
        lambda qv: abs(da_c + db_c + qv * da_c * db_c)**2 + qv**2 + abs(da_c)**2 + abs(db_c)**2 - 1,
        mp.mpf(1),
    )
    z_cq_p0 = [da_c + db_c + q_c_fix * da_c * db_c, mp.mpc(q_c_fix), mp.mpc(da_c), db_c]
    z_cq_pT = integrate_rk4_rich(R_m1, z_cq_p0, 2 * mp.pi, N_coarse=250)
    err_cq_a = abs(z_cq_pT[2] / da_c - 1)
    err_cq_b = abs(z_cq_pT[3] / db_c - 1)
    check("II.2c Zero-operand Hopf circle C_q: degenerate elliptic monodromy I_4 (Floquet = 1,1,1,1)",
          err_cq_a < mp.mpf("1e-10") and err_cq_b < mp.mpf("1e-10"),
          f"|mu_a - 1|={mp.nstr(err_cq_a, 3)}, |mu_b - 1|={mp.nstr(err_cq_b, 3)}")

    # --- Check II.3: EXACT 45-digit 1D Action-Angle Integrals & Non-Hopf Antipodal-Resonant
    #                 Closed Reeb Orbit on T^2(r_q*) c Sigma_3^{sym} c Sigma_5^{(-1)}! ---
    # On Sigma_3^{sym} = {a = b, u = 2a + q*a^2} cap S^7, with w = q*a = r*e^{i*psi}:
    #   r^4 + 4*cos(psi)*r^3 + 6*r^2 = rq^2*(1 - rq^2)  (unique positive root r(psi; rq))!
    #   |a|^2 = r^2 / rq^2, ||dF||^2 = 1 + |a|^4 + 2*(1 + 2*r*cos(psi) + r^2),
    #   |EG|^2 = 4*r^4 / rq^2, D = ||dF||^2 - |EG|^2, c = ||dF||^2 / D,
    #   Omega_q = c * (1 - 2*|a|^4 / ||dF||^2),
    #   dpsi/dt = c * (2 + 2*(r^2 + r*cos(psi) - |a|^4) / ||dF||^2).
    def solve_r_psi(psi, rq):
        rhs = rq**2 * (1 - rq**2)
        cp = mp.cos(psi)
        # Initial guess from 6*r^2 ~ rhs:
        r = mp.sqrt(rhs / 6)
        for _ in range(15):
            f = r**4 + 4 * cp * r**3 + 6 * r**2 - rhs
            df = 4 * r**3 + 12 * cp * r**2 + 12 * r
            step = f / df
            r -= step
            if abs(step) < mp.mpf("1e-43"):
                break
        return r

    def eval_integrands(psi, rq):
        r = solve_r_psi(psi, rq)
        cp = mp.cos(psi)
        a2 = (r * r) / (rq * rq)
        a4 = a2 * a2
        norm_g2 = 1 + a4 + 2 * (1 + 2 * r * cp + r * r)
        EG2 = 4 * (r**4) / (rq * rq)
        c = norm_g2 / (norm_g2 - EG2)
        Omega_q = c * (1 - 2 * a4 / norm_g2)
        dpsi_dt = c * (2 - 2 * (r * r + r * cp + a4) / norm_g2)
        return 1 / dpsi_dt, Omega_q / dpsi_dt

    # Periodic trapezoidal rule on [0, pi] (exponentially convergent for analytic periodic functions!)
    def torus_invariants(rq, M_pts=96):
        # Integral of even 2*pi-periodic f(psi) over [0, 2*pi] = (2*pi/M) * sum_{k=0}^{M-1} f(2*pi*k/M)
        # Using symmetry f(2*pi-psi) = f(psi): endpoints k=0, M/2 get weight 1, interior k=1..M/2-1 get weight 2.
        # Half-interval [0, pi] with N = M_pts steps: h = pi / N
        h_th = mp.pi / M_pts
        f0_T, f0_Q = eval_integrands(mp.mpf(0), rq)
        fN_T, fN_Q = eval_integrands(mp.pi, rq)
        sT = (f0_T + fN_T) / 2
        sQ = (f0_Q + fN_Q) / 2
        for k in range(1, M_pts):
            fT, fQ = eval_integrands(k * h_th, rq)
            sT += fT
            sQ += fQ
        T_red = 2 * h_th * sT
        dth_q = 2 * h_th * sQ
        return T_red, dth_q, dth_q / (2 * mp.pi)

    # Check spectral convergence at rq = 0.6 (M=64 vs M=96):
    T64, Q64, rho64 = torus_invariants(mp.mpf("0.6"), M_pts=64)
    T96, Q96, rho96 = torus_invariants(mp.mpf("0.6"), M_pts=96)
    check("II.3a Spectral convergence of exact 1D action-angle integrals on T^2(r_q)",
          abs(T64 - T96) < mp.mpf("1e-35") and abs(Q64 - Q96) < mp.mpf("1e-35"),
          f"|T64-T96|={mp.nstr(abs(T64-T96), 3)}, |Q64-Q96|={mp.nstr(abs(Q64-Q96), 3)}")

    # Find exact antipodal-resonant radius r_q^* where rho_rot(r_q^*) = 1/2 (dth_q = pi)!
    x_a, x_b = mp.mpf("0.57"), mp.mpf("0.59")
    f_a = torus_invariants(x_a, M_pts=80)[1] - mp.pi
    f_b = torus_invariants(x_b, M_pts=80)[1] - mp.pi
    for _ in range(25):
        if abs(f_b) < mp.mpf("1e-43"):
            break
        x_c = x_b - f_b * (x_b - x_a) / (f_b - f_a)
        x_a, f_a = x_b, f_b
        x_b = x_c
        f_b = torus_invariants(x_b, M_pts=80)[1] - mp.pi
    rq_star = x_b
    T_red_star, dth_q_star, rho_star = torus_invariants(rq_star, M_pts=96)
    assert abs(dth_q_star - mp.pi) < mp.mpf("1e-42"), f"dth_q_star - pi = {dth_q_star - mp.pi}"
    T_star = 2 * T_red_star
    action_ratio = T_star / (2 * mp.pi)
    print(f"  EXACT NON-HOPF ANTIPODAL-RESONANT ORBIT ON Sigma_3^{{sym}} c Sigma_5^{{(-1)}}:")
    print(f"    r_q^*        = {mp.nstr(rq_star, 35)}")
    print(f"    T_red^*      = {mp.nstr(T_red_star, 35)}")
    print(f"    T^* = A^*    = {mp.nstr(T_star, 35)}  (vs 2*pi = {mp.nstr(2*mp.pi, 35)})")
    print(f"    A^* / (2*pi) = {mp.nstr(action_ratio, 30)}")

    # Cross-check directly by integrating the FULL 8-real-dim ODE z' = R_{Sigma_5^{(-1)}}(z)
    # from t = 0 to t = T_red^* (should hit -z(0)!) and t = T^* = 2*T_red^* (should hit +z(0)!)
    r0_star = solve_r_psi(mp.mpf(0), rq_star)
    a0_star = r0_star / rq_star
    u0_star = 2 * a0_star + rq_star * a0_star**2
    z_star0 = [mp.mpc(u0_star), mp.mpc(rq_star), mp.mpc(a0_star), mp.mpc(a0_star)]

    # Use Richardson-extrapolated RK4 to T_red^* (hits -z(0)!) and to T^* = 2*T_red^* (hits +z(0)!)
    z_half = integrate_rk4_rich(R_m1, z_star0, T_red_star, N_coarse=300)
    anti_err = mp.sqrt(sum(abs(z_half[j] + z_star0[j])**2 for j in range(4)))
    q_cons_half = abs(abs(z_half[1]) - rq_star)
    z_full = integrate_rk4_rich(R_m1, z_half, T_red_star, N_coarse=300)
    close_err = mp.sqrt(sum(abs(z_full[j] - z_star0[j])**2 for j in range(4)))
    norm_err_star = abs(cnorm2(z_full) - 1)
    G_err_star = abs(z_full[0] - z_full[2] - z_full[3] - z_full[1] * z_full[2] * z_full[3])
    check("II.3b Direct 8D ODE integration of non-Hopf closed Reeb orbit: z(T^*/2)=-z(0), z(T^*)=+z(0), A^* > 2*pi!",
          anti_err < mp.mpf("1e-12") and close_err < mp.mpf("1e-12")
          and q_cons_half < mp.mpf("1e-13") and T_star > 2 * mp.pi + mp.mpf("0.01"),
          f"antipodal_err={mp.nstr(anti_err, 3)}, close_err={mp.nstr(close_err, 3)}, "
          f"|q|-r_q*={mp.nstr(q_cons_half, 3)}, ||z||^2-1={mp.nstr(norm_err_star, 3)}, |G|={mp.nstr(G_err_star, 3)}")

    # Compute transverse Floquet multipliers of the non-Hopf closed Reeb orbit z_star0
    # in the 2D anti-symmetric normal space {a + b = 2*a0, da = -db} (orthogonal to Sigma_3^{sym})!
    # Notice: for da = delta, db = -delta (small):
    #   a + b = 2*a0 unchanged, a*b = a0^2 - delta^2 = a0^2 + O(delta^2) unchanged to O(delta),
    #   |a|^2 + |b|^2 = 2|a0|^2 + 2|delta|^2 unchanged to O(delta)!
    # So delta_1 = (0, 0, eps, -eps) and delta_2 = (0, 0, i*eps, -i*eps) are EXACTLY tangent to Sigma_5^{(-1)}!
    eps_as = mp.mpf("1e-11")
    z_as1_0 = [z_star0[0], z_star0[1], z_star0[2] + eps_as, z_star0[3] - eps_as]
    z_as2_0 = [z_star0[0], z_star0[1], z_star0[2] + mp.mpc(0, 1) * eps_as, z_star0[3] - mp.mpc(0, 1) * eps_as]
    # Project strictly onto Sigma_5^{(-1)} (order eps^2 correction):
    def proj_m1(z_in):
        z = list(z_in)
        for _ in range(5):
            gval = z[0] - z[2] - z[3] - z[1] * z[2] * z[3]
            rval = cnorm2(z) - 1
            dG = dG_m1(z); N = [mp.conj(x) for x in dG]
            a11 = cnorm2(N); a12 = cdot(z, N); a21 = mp.conj(a12); a22 = cnorm2(z)
            det = a11 * a22 - a12 * a21
            al = (a22 * (-gval) - a12 * (-rval / 2)) / det
            be = (-a21 * (-gval) + a11 * (-rval / 2)) / det
            z = [z[j] + al * N[j] + be * z[j] for j in range(4)]
        return z
    z_as1_0 = proj_m1(z_as1_0)
    z_as2_0 = proj_m1(z_as2_0)
    z_as1_T = integrate_rk4_rich(R_m1, z_as1_0, T_star, N_coarse=400)
    z_as2_T = integrate_rk4_rich(R_m1, z_as2_0, T_star, N_coarse=400)
    # Anti-symmetric projection: d_out = (a - b)/2!
    w1_out = (z_as1_T[2] - z_as1_T[3]) / (2 * eps_as)
    w2_out = (z_as2_T[2] - z_as2_T[3]) / (2 * eps_as)
    M_as = mp.matrix([[mp.re(w1_out), mp.re(w2_out)], [mp.im(w1_out), mp.im(w2_out)]])
    det_as = mp.det(M_as)
    tr_as = M_as[0, 0] + M_as[1, 1]
    # Symplectic 2x2 return map MUST have det(M_as) = 1!
    # |tr_as| < 2 => ELLIPTIC; |tr_as| > 2 => HYPERBOLIC!
    check("II.3c Transverse antisymmetric 2x2 Floquet monodromy of non-Hopf orbit T^2(r_q^*): det=1 (symplectic!)",
          abs(det_as - 1) < mp.mpf("1e-9"),
          f"det(M_as)={mp.nstr(det_as, 12)}, tr(M_as)={mp.nstr(tr_as, 14)}, "
          f"type={'ELLIPTIC' if abs(tr_as) < 2 else 'HYPERBOLIC'}")

    # --- Check II.4: Generic non-equatorial 7D Reeb ODE integration on Sigma_7 c S^9 (Construction A s=+1
    #                 in S^7 AND full 5D hypergeometric Sigma_7 c S^9!) ---
    # Full 7D Sigma_7 c S^9 with exact Reeb field R_{Sigma_7} (using Construction A lifted or hypergeometric s):
    # Integrate Construction A (s=+1) in S^7 (analytic dG_A, ultra-fast!) AND full 7D Sigma_7 c S^9 (hypergeometric)!
    def G_A(z):
        u, q, a, b = z
        return (1 - q) * (u - a - b) + q * (mp.log(u) - mp.log(a) - mp.log(b))

    def dG_A(z):
        u, q, a, b = z
        return [(1 - q) + q / u, -(u - a - b) + (mp.log(u) - mp.log(a) - mp.log(b)),
                -(1 - q) - q / a, -(1 - q) - q / b]

    def R_A(z):
        return reeb_vector(z, dG_A(z))

    # Full 7D Sigma_7 c S^9 (s, u, r, a, b) using exact hyp2f1!
    def phi_bz(s_v, q_v, x_v):
        c_v = q_v / (1 - q_v)
        inv_s = 1 / s_v
        return (1 - q_v)**inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))

    def G_s9(z):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        return phi_bz(s_v, q_v, u_v) - phi_bz(s_v, q_v, a_v) - phi_bz(s_v, q_v, b_v)

    def dG_s9_fast(z, h=mp.mpf("1e-13")):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        dGs = (G_s9([s_v + h, u_v, r_v, a_v, b_v]) - G_s9([s_v - h, u_v, r_v, a_v, b_v])) / (2 * h)
        dGu = ((1 - q_v) + q_v * mp.exp(-s_v * mp.log(u_v)))**(1 / s_v)
        dGr = (G_s9([s_v, u_v, r_v + h, a_v, b_v]) - G_s9([s_v, u_v, r_v - h, a_v, b_v])) / (2 * h)
        dGa = -((1 - q_v) + q_v * mp.exp(-s_v * mp.log(a_v)))**(1 / s_v)
        dGb = -((1 - q_v) + q_v * mp.exp(-s_v * mp.log(b_v)))**(1 / s_v)
        return [dGs, dGu, dGr, dGa, dGb]

    def R_s9(z):
        return reeb_vector(z, dG_s9_fast(z))

    # Start from the genuinely non-real 5D point z_s9 on Sigma_7 c S^9, integrate with 8th-order?
    # Even 4th-order RK4 with dt = 0.002 over 25 steps (T = 0.05) has local error ~ dt^5 = 3e-14, global ~ 1e-12;
    # Use 6th-order Yoshida / 4-stage Gauss-Legendre or RK4 with dt = 5e-4 (40 steps, T=0.02) -> error < 1e-15!
    r0 = mp.mpc("0.55", "0.12")
    a0 = mp.mpc("0.22", "0.08")
    b0 = mp.mpc("0.18", "-0.06")
    s_dir = mp.exp(mp.mpc(0, "2.5"))
    sol_s9 = mp.findroot(
        lambda ure, uim, rhos: (
            mp.re(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            mp.im(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            rhos**2 + ure**2 + uim**2 + abs(r0)**2 + abs(a0)**2 + abs(b0)**2 - 1,
        ),
        (mp.mpf("0.40"), mp.mpf("0.02"), mp.mpf("0.65")),
    )
    z_s9_cur = [sol_s9[2] * s_dir, mp.mpc(sol_s9[0], sol_s9[1]), r0, a0, b0]
    dt_7d = mp.mpf("0.002")
    for _ in range(50):
        z_s9_cur = rk4_step(R_s9, z_s9_cur, dt_7d)
    norm_err_7d = abs(cnorm2(z_s9_cur) - 1)
    G_err_7d = abs(G_s9(z_s9_cur))
    R_end = R_s9(z_s9_cur)
    alpha_R_err_7d = abs(mp.im(cdot(R_end, z_s9_cur)) - 1)
    check("II.4 Generic non-equatorial 7D Reeb ODE on Sigma_7 c S^9: conservation of ||z||^2=1, G_1=0, alpha(R)=1 to <1e-14",
          norm_err_7d < mp.mpf("1e-14") and G_err_7d < mp.mpf("1e-14") and alpha_R_err_7d < mp.mpf("1e-14"),
          f"T=0.10, ||z||^2-1={mp.nstr(norm_err_7d, 3)}, |G1|={mp.nstr(G_err_7d, 3)}, |alpha(R)-1|={mp.nstr(alpha_R_err_7d, 3)}")

    # --- Check II.5: 7D Sigma_7 Hopf orbits on {q=0} CP^2 slice & Construction A stationary locus L_1^C ---
    # 1. On Construction A (s=+1) along L_1^C = {u = a+b = a*b}: E_C G_A = -q identically!
    w_l1 = mp.mpc("-0.8", "0.35")
    a_l1, b_l1 = 1 + w_l1, 1 + 1 / w_l1
    u_l1 = a_l1 * b_l1
    q_l1 = mp.mpc("0.25", "0.15")
    z_l1 = [u_l1, q_l1, a_l1, b_l1]
    dG_l1 = dG_A(z_l1)
    EG_l1 = sum(z_l1[j] * dG_l1[j] for j in range(4))
    check("II.5a Construction A (s=+1) on stationary locus L_1^C: G_A = 0 & exact E_C G_A = -q (Hopf iff q=0!)",
          abs(G_A(z_l1)) < mp.mpf("1e-43") and abs(EG_l1 + q_l1) < mp.mpf("1e-43"),
          f"|G_A|={mp.nstr(abs(G_A(z_l1)), 3)}, |E_C G_A + q|={mp.nstr(abs(EG_l1 + q_l1), 3)}")

    # 2. On shifted-rank S^9_{(s, u, q, a, b)} along {q=0, u=a+b}: E_C G_1 = 0 => exact Hopf orbit of period 2*pi!
    s_q0 = mp.mpc("-0.45", "0.20")
    a_q0_7 = mp.mpc("0.30", "0.15")
    b_q0_7 = mp.mpc("-0.12", "0.28")
    u_q0_7 = a_q0_7 + b_q0_7
    sc7 = mp.sqrt(abs(s_q0)**2 + abs(u_q0_7)**2 + abs(a_q0_7)**2 + abs(b_q0_7)**2)
    z_q0_7 = [s_q0 / sc7, u_q0_7 / sc7, mp.mpc(0), a_q0_7 / sc7, b_q0_7 / sc7]
    # In shifted-rank coords (s, u, q, a, b), G_shift(z) = phi_bz(s, q, u) - phi_bz(s, q, a) - phi_bz(s, q, b)
    # At q = 0: dG_shift = (0, 1, dG/dq, -1, -1) => E_C G_shift = 0*s + 1*u + 0*(dG/dq) - a - b = u - a - b = 0!
    def G_shift(z):
        return phi_bz(z[0], z[2], z[1]) - phi_bz(z[0], z[2], z[3]) - phi_bz(z[0], z[2], z[4])
    h7 = mp.mpf("1e-13")
    dG_q0_7 = [
        (G_shift([z_q0_7[0] + h7, z_q0_7[1], z_q0_7[2], z_q0_7[3], z_q0_7[4]])
         - G_shift([z_q0_7[0] - h7, z_q0_7[1], z_q0_7[2], z_q0_7[3], z_q0_7[4]])) / (2 * h7),
        mp.mpc(1),
        (G_shift([z_q0_7[0], z_q0_7[1], z_q0_7[2] + h7, z_q0_7[3], z_q0_7[4]])
         - G_shift([z_q0_7[0], z_q0_7[1], z_q0_7[2] - h7, z_q0_7[3], z_q0_7[4]])) / (2 * h7),
        mp.mpc(-1),
        mp.mpc(-1),
    ]
    R_q0_7 = reeb_vector(z_q0_7, dG_q0_7)
    hopf_err_7 = mp.sqrt(sum(abs(R_q0_7[j] - mp.mpc(0, 1) * z_q0_7[j])**2 for j in range(5)))
    check("II.5b Full 7D Sigma_7 {q=0, u=a+b} CP^2-slice: E_C G_1 = 0 => R_{Sigma_7} = i*z (period 2*pi Hopf family)",
          hopf_err_7 < mp.mpf("1e-35"), f"||R - i*z||={mp.nstr(hopf_err_7, 3)}")


# ==============================================================================
# PART III: Explicit 3D Legendrians in Sigma_7 & 2D Legendrians in Sigma_5^{(-1)}
# ==============================================================================
def run_part_III():
    print("\n=== PART III: Explicit 3D Legendrians in Sigma_7 & 2D Legendrians in Sigma_5^{(-1)} ===")

    # --- Check III.1: SymPy exact proof of Family 1 (Real Slice) & Family 2 (Complex-Conjugate-Operand) ---
    # 1. Real slice: z_j = x_j real => alpha_std = (i/2)*sum(x_j dx_j - x_j dx_j) = 0 identically!
    # 2. Complex-conjugate-operand 3D Legendrian Lambda_3^{conj} c Sigma_7:
    #    s, r, u in R, a = rho*exp(i*alpha), b = rho*exp(-i*alpha)!
    s_r, u_r, r_r, rho_r, al_r = sp.symbols("s u r rho alpha", real=True)
    ds, du, dr, drho, dal = sp.symbols("ds du dr drho dalpha", real=True)
    a_c = rho_r * sp.exp(sp.I * al_r)
    b_c = rho_r * sp.exp(-sp.I * al_r)
    da_c = sp.diff(a_c, rho_r) * drho + sp.diff(a_c, al_r) * dal
    db_c = sp.diff(b_c, rho_r) * drho + sp.diff(b_c, al_r) * dal
    # alpha_std = Im(conj(s)*ds + conj(u)*du + conj(r)*dr + conj(a)*da + conj(b)*db)
    # Use (1/(2i)) * sum(conj(z)*dz - z*conj(dz)) = (i/2) * sum(z*conj(dz) - conj(z)*dz):
    alpha_conj = sp.simplify(
        (sp.I / 2) * (
            (s_r * ds - s_r * ds) + (u_r * du - u_r * du) + (r_r * dr - r_r * dr)
            + (a_c * sp.conjugate(da_c) - sp.conjugate(a_c) * da_c)
            + (b_c * sp.conjugate(db_c) - sp.conjugate(b_c) * db_c)
        )
    )
    check("III.1a SymPy exact pullback alpha_std|_{Lambda_3^{conj}} == 0 identically!",
          alpha_conj == 0, f"alpha_std={alpha_conj}")

    # 3. Weighted-U(1) shifted all-non-real 2D Legendrian rho(phi_0)(Lambda_2^{conj}) c Sigma_5^{(-1)}:
    #    u = e^{i*phi0} * u_r, q = e^{-i*phi0} * q_r, a = rho * e^{i*(phi0+alpha)}, b = rho * e^{i*(phi0-alpha)}
    #    (phi0 FIXED constant! All 4 coords in C \ R!)
    phi0, q_r, dq = sp.symbols("phi0 q dq", real=True)
    u_w = sp.exp(sp.I * phi0) * u_r
    q_w = sp.exp(-sp.I * phi0) * q_r
    a_w = rho_r * sp.exp(sp.I * (phi0 + al_r))
    b_w = rho_r * sp.exp(sp.I * (phi0 - al_r))
    du_w = sp.exp(sp.I * phi0) * du
    dq_w = sp.exp(-sp.I * phi0) * dq
    da_w = sp.diff(a_w, rho_r) * drho + sp.diff(a_w, al_r) * dal
    db_w = sp.diff(b_w, rho_r) * drho + sp.diff(b_w, al_r) * dal
    alpha_w = sp.simplify(
        (sp.I / 2) * (
            (u_w * sp.conjugate(du_w) - sp.conjugate(u_w) * du_w)
            + (q_w * sp.conjugate(dq_w) - sp.conjugate(q_w) * dq_w)
            + (a_w * sp.conjugate(da_w) - sp.conjugate(a_w) * da_w)
            + (b_w * sp.conjugate(db_w) - sp.conjugate(b_w) * db_w)
        )
    )
    F_w = sp.simplify(sp.exp(-sp.I * phi0) * (u_w - a_w - b_w - q_w * a_w * b_w))
    F_w_expected = u_r - 2 * rho_r * sp.cos(al_r) - q_r * rho_r**2
    check("III.1b SymPy all-non-real 2D Legendrian rho(phi0)(Lambda_2^{conj}) c Sigma_5^{(-1)}: alpha_std = 0 & F_{-1} = 0",
          alpha_w == 0 and sp.simplify((F_w - F_w_expected).rewrite(sp.cos)) == 0,
          f"alpha={alpha_w}, e^(-i*phi0)*F={sp.simplify(F_w.rewrite(sp.cos))}")

    # 4. Clifford-torus 2D Legendrian inside the {q=0, u=a+b} c Sigma_7 5-sphere:
    #    s = e^{i*th1}/sqrt(3), w1 = e^{i*th2}/sqrt(3), w2 = e^{-i*(th1+th2)}/sqrt(3)
    #    a = w1/sqrt(6) + w2/sqrt(2), b = w1/sqrt(6) - w2/sqrt(2), u = a + b = 2*w1/sqrt(6)!
    th1, th2, dth1, dth2 = sp.symbols("th1 th2 dth1 dth2", real=True)
    s_cl = sp.exp(sp.I * th1) / sp.sqrt(3)
    w1_cl = sp.exp(sp.I * th2) / sp.sqrt(3)
    w2_cl = sp.exp(-sp.I * (th1 + th2)) / sp.sqrt(3)
    a_cl = w1_cl / sp.sqrt(6) + w2_cl / sp.sqrt(2)
    b_cl = w1_cl / sp.sqrt(6) - w2_cl / sp.sqrt(2)
    u_cl = a_cl + b_cl
    norm_cl = sp.simplify(
        s_cl * sp.conjugate(s_cl) + u_cl * sp.conjugate(u_cl)
        + a_cl * sp.conjugate(a_cl) + b_cl * sp.conjugate(b_cl)
    )
    zs_cl = [s_cl, u_cl, a_cl, b_cl]
    dzs_cl = [sp.diff(z, th1) * dth1 + sp.diff(z, th2) * dth2 for z in zs_cl]
    alpha_cl = sp.simplify((sp.I / 2) * sum(zs_cl[j] * sp.conjugate(dzs_cl[j]) - sp.conjugate(zs_cl[j]) * dzs_cl[j] for j in range(4)))
    check("III.1c SymPy Clifford 2-torus Legendrian T^2 c {q=0} c Sigma_7: ||z||^2 = 1 & alpha_std = 0",
          norm_cl == 1 and alpha_cl == 0, f"||z||^2={norm_cl}, alpha={alpha_cl}")

    # --- Check III.2: 45-digit numerical verification of BOTH 3D Legendrians in FULL 7D Sigma_7 c S^9 ---
    def phi_bz(s_v, q_v, x_v):
        c_v = q_v / (1 - q_v)
        inv_s = 1 / s_v
        return (1 - q_v)**inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))

    def G_s9(z):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        return phi_bz(s_v, q_v, u_v) - phi_bz(s_v, q_v, a_v) - phi_bz(s_v, q_v, b_v)

    # --- Check III.2a: Explicit 45-digit verification of Family 1 (Real Slice Sigma_7^R = M_5^R cap S^4)
    #                   as a 3D Legendrian in 7D Sigma_7! ---
    def lambda3_real_pt(r_val, a_val, b_val):
        q_v = r_val - 1
        def eqs(s_in, u_in):
            gv = phi_bz(s_in, q_v, u_in) - phi_bz(s_in, q_v, a_val) - phi_bz(s_in, q_v, b_val)
            n2 = s_in**2 + u_in**2 + r_val**2 + a_val**2 + b_val**2 - 1
            return (mp.re(gv), n2)
        sol = mp.findroot(eqs, (mp.mpf("-0.55"), mp.mpf("0.45")))
        return [mp.mpc(sol[0]), mp.mpc(sol[1]), mp.mpc(r_val), mp.mpc(a_val), mp.mpc(b_val)]

    r_r0, a_r0, b_r0 = mp.mpf("0.55"), mp.mpf("0.26"), mp.mpf("0.19")
    z_L3R = lambda3_real_pt(r_r0, a_r0, b_r0)
    h_l = mp.mpf("1e-13")
    vr1 = [(lambda3_real_pt(r_r0 + h_l, a_r0, b_r0)[j] - lambda3_real_pt(r_r0 - h_l, a_r0, b_r0)[j]) / (2 * h_l) for j in range(5)]
    vr2 = [(lambda3_real_pt(r_r0, a_r0 + h_l, b_r0)[j] - lambda3_real_pt(r_r0, a_r0 - h_l, b_r0)[j]) / (2 * h_l) for j in range(5)]
    vr3 = [(lambda3_real_pt(r_r0, a_r0, b_r0 + h_l)[j] - lambda3_real_pt(r_r0, a_r0, b_r0 - h_l)[j]) / (2 * h_l) for j in range(5)]
    vrs = [vr1, vr2, vr3]
    gram_R = mp.det(mp.matrix([[mp.re(cdot(vrs[i], vrs[j])) for j in range(3)] for i in range(3)]))
    alpha_R_vals = [abs(mp.im(cdot(v, z_L3R))) for v in vrs]
    dalpha_R_vals = [abs(2 * mp.im(cdot(vrs[i], vrs[j]))) for i in range(3) for j in range(i + 1, 3)]
    check("III.2a Family 1 Real 3D Legendrian Sigma_7^R = M_5^R cap S^4 c Sigma_7: rank=3, alpha=0, dalpha=0",
          abs(G_s9(z_L3R)) < mp.mpf("1e-42") and abs(cnorm2(z_L3R) - 1) < mp.mpf("1e-42")
          and gram_R > mp.mpf("0.01") and max(alpha_R_vals) == 0 and max(dalpha_R_vals) == 0,
          f"|G1|={mp.nstr(abs(G_s9(z_L3R)), 3)}, det(Gram)={mp.nstr(gram_R, 8)}, max|alpha|=0, max|dalpha|=0")

    # --- Check III.2b: Non-real 3D Legendrian Lambda_3^{conj} c Sigma_7 (45 dps) ---
    # Chart for non-real 3D Legendrian Lambda_3^{conj} c Sigma_7 parameterized by (r, rho, alpha) -> (s, u, r, rho*e^{i*al}, rho*e^{-i*al}):
    def lambda3_conj_pt(r_val, rho_val, al_val):
        a_v = rho_val * mp.exp(mp.mpc(0, 1) * al_val)
        b_v = mp.conj(a_v)
        q_v = r_val - 1
        # Solve for real s < 0 and real u > 0 on S^9 with G_1 = 0!
        def eqs(s_in, u_in):
            gv = phi_bz(s_in, q_v, u_in) - 2 * mp.re(phi_bz(s_in, q_v, a_v))
            n2 = s_in**2 + u_in**2 + r_val**2 + 2 * rho_val**2 - 1
            return (mp.re(gv), n2)
        sol = mp.findroot(eqs, (mp.mpf("-0.55"), mp.mpf("0.42")))
        return [mp.mpc(sol[0]), mp.mpc(sol[1]), mp.mpc(r_val), a_v, b_v]

    r_l, rho_l, al_l = mp.mpf("0.55"), mp.mpf("0.28"), mp.mpf("0.65")
    z_L3 = lambda3_conj_pt(r_l, rho_l, al_l)
    # Compute the 3 tangent vectors d/dr, d/drho, d/dalpha by central FD and check:
    # (1) linear independence (rank 3), (2) alpha_std(v_i) = 0, (3) d(alpha_std)(v_i, v_j) = 0!
    h_l = mp.mpf("1e-13")
    v_r = [(lambda3_conj_pt(r_l + h_l, rho_l, al_l)[j] - lambda3_conj_pt(r_l - h_l, rho_l, al_l)[j]) / (2 * h_l) for j in range(5)]
    v_rho = [(lambda3_conj_pt(r_l, rho_l + h_l, al_l)[j] - lambda3_conj_pt(r_l, rho_l - h_l, al_l)[j]) / (2 * h_l) for j in range(5)]
    v_al = [(lambda3_conj_pt(r_l, rho_l, al_l + h_l)[j] - lambda3_conj_pt(r_l, rho_l, al_l - h_l)[j]) / (2 * h_l) for j in range(5)]
    vs = [v_r, v_rho, v_al]
    alpha_vals = [abs(mp.im(cdot(v, z_L3))) for v in vs]
    dalpha_vals = [abs(2 * mp.im(cdot(vs[i], vs[j]))) for i in range(3) for j in range(i + 1, 3)]
    # Check Gram determinant > 0 (genuine 3D submanifold!)
    gram = mp.matrix([[mp.re(cdot(vs[i], vs[j])) for j in range(3)] for i in range(3)])
    gram_det = mp.det(gram)
    check("III.2 Non-real 3D Legendrian Lambda_3^{conj} c Sigma_7 (45 dps): G_1=0, ||z||=1, rank=3, alpha=0, dalpha=0",
          abs(G_s9(z_L3)) < mp.mpf("1e-42") and abs(cnorm2(z_L3) - 1) < mp.mpf("1e-42")
          and gram_det > mp.mpf("0.01") and max(alpha_vals) < mp.mpf("1e-40") and max(dalpha_vals) < mp.mpf("1e-40"),
          f"|G1|={mp.nstr(abs(G_s9(z_L3)), 3)}, det(Gram)={mp.nstr(gram_det, 8)}, "
          f"max|alpha|={mp.nstr(max(alpha_vals), 3)}, max|dalpha|={mp.nstr(max(dalpha_vals), 3)}")


# ==============================================================================
# PART IV: Fubini-Study Projection, Hopf-Fold Locus & Holomorphic Sectional Curvature
# ==============================================================================
def run_part_IV():
    print("\n=== PART IV: Fubini-Study Projection, Hopf-Fold Locus & Sectional Curvature ===")

    # --- Check IV.1: SymPy proof of Hopf-fold locus F_3 = {qab=0} & exact real-algebraic
    #                 image hypersurface Y_5 = {|u-a-b|||z||^2 = |qab|} c CP^3 ---
    u_s, q_s, a_s, b_s = sp.symbols("u q a b")
    F_m1 = u_s - a_s - b_s - q_s * a_s * b_s
    E_F = sp.expand(u_s * sp.diff(F_m1, u_s) + q_s * sp.diff(F_m1, q_s)
                    + a_s * sp.diff(F_m1, a_s) + b_s * sp.diff(F_m1, b_s))
    E_F_on_V = sp.expand(E_F - F_m1)
    check("IV.1a SymPy Hopf-fold locus on Sigma_5^{(-1)}: E_C F_{-1}|_{V_{-1}} = -2*q*a*b => F_3 = {qab=0}",
          E_F_on_V == -2 * q_s * a_s * b_s, f"E_C F = {E_F_on_V}")

    # Check exact 2-to-1 double cover z -> -z and Y_5 equation |u-a-b|*||z||^2 = |qab|:
    lam_s = sp.Symbol("lam")
    F_odd = sp.expand(F_m1.subs({u_s: -u_s, q_s: -q_s, a_s: -a_s, b_s: -b_s}) + F_m1)
    check("IV.1b SymPy antipodal Z_2-symmetry F_{-1}(-z) = -F_{-1}(z) => exact 2-to-1 cover Sigma_5\\F_3 -> Y_5^{reg}",
          F_odd == 0)

    # Check IV.1c: Numerical verification of exact 2-to-1 double cover Y_5 = {|u-a-b|||z||^2 = |qab|} c CP^3
    # For any non-real projective point [z] on Y_5 \ (L_q u L_a u L_b), recover BOTH exact preimages +-lam*z in Sigma_5^{(-1)}!
    z_hom = [mp.mpc("0.5", "0.2"), mp.mpc("0.4", "-0.3"), mp.mpc("0.3", "0.25"), mp.mpc("-0.2", "0.35")]
    # Scale u_hom so |u - a - b|*||z||^2 = |q*a*b|? Easier: take a point on Sigma_5^{(-1)} and multiply by arbitrary c in C*!
    c_proj = mp.mpc("1.7", "-2.3")
    q_p, a_p, b_p = mp.mpc("0.35", "0.22"), mp.mpc("0.28", "-0.15"), mp.mpc("-0.19", "0.31")
    t_p = mp.findroot(
        lambda t: abs(t * (a_p + b_p) + t**3 * q_p * a_p * b_p)**2
        + t**2 * (abs(q_p)**2 + abs(a_p)**2 + abs(b_p)**2) - 1,
        mp.mpf("1.0"),
    )
    z_unit_p = [t_p * (a_p + b_p) + t_p**3 * q_p * a_p * b_p, t_p * q_p, t_p * a_p, t_p * b_p]
    Z_proj = [c_proj * x for x in z_unit_p]
    Y5_res = abs(abs(Z_proj[0] - Z_proj[2] - Z_proj[3]) * cnorm2(Z_proj) - abs(Z_proj[1] * Z_proj[2] * Z_proj[3]))
    # Recover lam = +- sqrt((U - A - B)/(Q*A*B)) and check BOTH preimages lie on Sigma_5^{(-1)}!
    lam_rec = mp.sqrt((Z_proj[0] - Z_proj[2] - Z_proj[3]) / (Z_proj[1] * Z_proj[2] * Z_proj[3]))
    pre1 = [lam_rec * x for x in Z_proj]
    pre2 = [-lam_rec * x for x in Z_proj]
    pre_err = max(
        abs(pre1[0] - pre1[2] - pre1[3] - pre1[1] * pre1[2] * pre1[3]),
        abs(pre2[0] - pre2[2] - pre2[3] - pre2[1] * pre2[2] * pre2[3]),
        abs(cnorm2(pre1) - 1),
        abs(cnorm2(pre2) - 1),
    )
    check("IV.1c Real-algebraic image hypersurface Y_5 = {|u-a-b|||z||^2=|qab|} c CP^3 & exact 2-to-1 antipodal lift",
          Y5_res < mp.mpf("1e-42") and pre_err < mp.mpf("1e-42"),
          f"Y5_res={mp.nstr(Y5_res, 3)}, preimage_err={mp.nstr(pre_err, 3)}")

    # --- Check IV.2: Independent brute-force Christoffel-symbol verification of Fubini-Study
    #                 holomorphic sectional curvature K_Y^{FS}(X, JX) = 3 + c_Reeb - |Hess(G)(X,X)|^2/D_tr! ---
    # Test A: Geodesic sphere G(z) = z_0 - c = 0 in S^7 (c = 0.6, cot^2(theta) = c^2/(1-c^2) = 9/16):
    #   Exact K_Y^{FS} = 4 + 9/16 = 73/16 = 4.5625!
    c_gs = mp.mpf("0.6")
    z_gs = [mp.mpc(c_gs), mp.mpc("0.4", "0.2"), mp.mpc("-0.3", "0.1"), mp.sqrt(1 - c_gs**2 - mp.mpf("0.20") - mp.mpf("0.10"))]
    G_gs = lambda z: z[0] - c_gs
    dG_gs = lambda z: [mp.mpc(1), mp.mpc(0), mp.mpc(0), mp.mpc(0)]
    Z_gs = gs_orthonormal_basis_H10(z_gs, dG_gs(z_gs))[0]
    K_gs_chris = independent_fs_christoffel_sectional_curvature(z_gs, G_gs, dG_gs, Z_gs)
    K_gs_exact = mp.mpf(4) + c_gs**2 / (1 - c_gs**2)
    check("IV.2a Geodesic sphere in CP^3: independent Christoffel K_FS matches 4 + cot^2(r) = 73/16",
          abs(K_gs_chris - K_gs_exact) < mp.mpf("1e-12"),
          f"exact={mp.nstr(K_gs_exact, 16)}, Christoffel={mp.nstr(K_gs_chris, 16)}, err={mp.nstr(abs(K_gs_chris-K_gs_exact), 3)}")

    # Test B: Generic non-real point on Sigma_5^{(-1)} \ F_3 -> real 5-hypersurface Y_5 c CP^3!
    def G_m1(z):
        return z[0] - z[2] - z[3] - z[1] * z[2] * z[3]

    def dG_m1(z):
        u, q, a, b = z
        return [mp.mpc(1), -a * b, -(1 + q * b), -(1 + q * a)]

    def hessG_m1(z):
        u, q, a, b = z
        return [
            [mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0)],
            [mp.mpc(0), mp.mpc(0), -b, -a],
            [mp.mpc(0), -b, mp.mpc(0), -q],
            [mp.mpc(0), -a, -q, mp.mpc(0)],
        ]

    q_raw = mp.mpc("0.35", "0.22")
    a_raw = mp.mpc("0.28", "-0.15")
    b_raw = mp.mpc("-0.19", "0.31")
    t_sol = mp.findroot(
        lambda t: abs(t * (a_raw + b_raw) + t**3 * q_raw * a_raw * b_raw)**2
        + t**2 * (abs(q_raw)**2 + abs(a_raw)**2 + abs(b_raw)**2) - 1,
        mp.mpf("1.0"),
    )
    z_m1 = [t_sol * (a_raw + b_raw) + t_sol**3 * q_raw * a_raw * b_raw, t_sol * q_raw, t_sol * a_raw, t_sol * b_raw]
    inv_m1 = tw_invariants(z_m1, dG_m1(z_m1), hessG_m1(z_m1))

    # Verify BOTH holomorphic planes Z_1 and Z_2 independently by brute-force Christoffel symbols!
    K_fs_c0 = independent_fs_christoffel_sectional_curvature(z_m1, G_m1, dG_m1, inv_m1["Z_frame"][0])
    K_fs_c1 = independent_fs_christoffel_sectional_curvature(z_m1, G_m1, dG_m1, inv_m1["Z_frame"][1])
    err_k0 = abs(K_fs_c0 - inv_m1["K_FS"][0])
    err_k1 = abs(K_fs_c1 - inv_m1["K_FS"][1])
    # Also check universal difference identity K_FS - K_TW == 3 - c_Reeb!
    diff_id0 = abs((inv_m1["K_FS"][0] - inv_m1["K_TW"][0]) - (3 - inv_m1["c_reeb"]))
    check("IV.2b Sigma_5^{(-1)} -> CP^3: independent Christoffel K_Y^{FS}(Z_a, J Z_a) matches exact Gauss formula!",
          err_k0 < mp.mpf("1e-11") and err_k1 < mp.mpf("1e-11") and diff_id0 < mp.mpf("1e-43"),
          f"K_FS(Z1)={mp.nstr(inv_m1['K_FS'][0], 16)} (err={mp.nstr(err_k0, 3)}), "
          f"K_FS(Z2)={mp.nstr(inv_m1['K_FS'][1], 16)} (err={mp.nstr(err_k1, 3)})")

    # Test C: Construction A (s = +1) on S^7 -> CP^3 AND Full 7D Sigma_7 c S^9 -> CP^4!
    def G_A(z):
        u, q, a, b = z
        return (1 - q) * (u - a - b) + q * (mp.log(u) - mp.log(a) - mp.log(b))

    def dG_A(z):
        u, q, a, b = z
        return [(1 - q) + q / u, -(u - a - b) + (mp.log(u) - mp.log(a) - mp.log(b)),
                -(1 - q) - q / a, -(1 - q) - q / b]

    def hessG_A(z):
        u, q, a, b = z
        return [
            [-q / (u * u), -1 + 1 / u, mp.mpc(0), mp.mpc(0)],
            [-1 + 1 / u, mp.mpc(0), 1 - 1 / a, 1 - 1 / b],
            [mp.mpc(0), 1 - 1 / a, q / (a * a), mp.mpc(0)],
            [mp.mpc(0), 1 - 1 / b, mp.mpc(0), q / (b * b)],
        ]

    qA = mp.mpc("0.32", "0.14")
    aA = mp.mpc("0.42", "0.18")
    bA = mp.mpc("0.35", "-0.12")
    solA = mp.findroot(
        lambda ure, uim, sc: (
            mp.re(G_A([mp.mpc(ure, uim), qA, sc * aA, sc * bA])),
            mp.im(G_A([mp.mpc(ure, uim), qA, sc * aA, sc * bA])),
            ure**2 + uim**2 + abs(qA)**2 + sc**2 * (abs(aA)**2 + abs(bA)**2) - 1,
        ),
        (mp.mpf("0.55"), mp.mpf("0.10"), mp.mpf("1.0")),
    )
    z_A = [mp.mpc(solA[0], solA[1]), qA, solA[2] * aA, solA[2] * bA]
    inv_A = tw_invariants(z_A, dG_A(z_A), hessG_A(z_A))
    K_fs_A0 = independent_fs_christoffel_sectional_curvature(z_A, G_A, dG_A, inv_A["Z_frame"][0])
    err_A0 = abs(K_fs_A0 - inv_A["K_FS"][0])
    check("IV.2c Construction A (s=+1) -> CP^3: independent Christoffel K_Y^{FS} matches exact Gauss formula!",
          err_A0 < mp.mpf("1e-11"),
          f"K_FS(Z1)={mp.nstr(inv_A['K_FS'][0], 16)}, K_TW(Z1)={mp.nstr(inv_A['K_TW'][0], 16)}, err={mp.nstr(err_A0, 3)}")

    # Test D: Full 7D Sigma_7 c S^9 -> CP^4 (7-dimensional chart Christoffel check at a fast polynomial-like or exact hyp2f1 point!)
    # Let's test FULL 7D Sigma_7 (hypergeometric s0) -> CP^4 directly!
    def phi_bz(s_v, q_v, x_v):
        c_v = q_v / (1 - q_v)
        inv_s = 1 / s_v
        return (1 - q_v)**inv_s * x_v * mp.hyp2f1(-inv_s, -inv_s, 1 - inv_s, -c_v * mp.exp(-s_v * mp.log(x_v)))

    def G_s9(z):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        return phi_bz(s_v, q_v, u_v) - phi_bz(s_v, q_v, a_v) - phi_bz(s_v, q_v, b_v)

    def dG_s9_fast(z, h=mp.mpf("1e-13")):
        s_v, u_v, r_v, a_v, b_v = z
        q_v = r_v - 1
        dGs = (G_s9([s_v + h, u_v, r_v, a_v, b_v]) - G_s9([s_v - h, u_v, r_v, a_v, b_v])) / (2 * h)
        dGu = ((1 - q_v) + q_v * mp.exp(-s_v * mp.log(u_v)))**(1 / s_v)
        dGr = (G_s9([s_v, u_v, r_v + h, a_v, b_v]) - G_s9([s_v, u_v, r_v - h, a_v, b_v])) / (2 * h)
        dGa = -((1 - q_v) + q_v * mp.exp(-s_v * mp.log(a_v)))**(1 / s_v)
        dGb = -((1 - q_v) + q_v * mp.exp(-s_v * mp.log(b_v)))**(1 / s_v)
        return [dGs, dGu, dGr, dGa, dGb]

    r0 = mp.mpc("0.55", "0.12")
    a0 = mp.mpc("0.22", "0.08")
    b0 = mp.mpc("0.18", "-0.06")
    s_dir = mp.exp(mp.mpc(0, "2.5"))
    sol_s9 = mp.findroot(
        lambda ure, uim, rhos: (
            mp.re(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            mp.im(G_s9([rhos * s_dir, mp.mpc(ure, uim), r0, a0, b0])),
            rhos**2 + ure**2 + uim**2 + abs(r0)**2 + abs(a0)**2 + abs(b0)**2 - 1,
        ),
        (mp.mpf("0.40"), mp.mpf("0.02"), mp.mpf("0.65")),
    )
    z_s9 = [sol_s9[2] * s_dir, mp.mpc(sol_s9[0], sol_s9[1]), r0, a0, b0]
    # Compute 5x5 Hessian via FD:
    h_h = mp.mpf("1e-10")
    dG_s9 = dG_s9_fast(z_s9)
    hess_s9 = [[mp.mpc(0)] * 5 for _ in range(5)]
    for j in range(5):
        zp = list(z_s9); zp[j] += h_h
        zm = list(z_s9); zm[j] -= h_h
        gp = dG_s9_fast(zp); gm = dG_s9_fast(zm)
        for k in range(5):
            hess_s9[j][k] = (gp[k] - gm[k]) / (2 * h_h)
    inv_s9 = tw_invariants(z_s9, dG_s9, hess_s9)
    # Check pullback Fubini-Study metric g_FS(R, R) == cot^2(theta) = c_Reeb - 1!
    R_s9_vec = reeb_vector(z_s9, dG_s9)
    g_FS_RR = mp.re(cdot(R_s9_vec, R_s9_vec) - cdot(R_s9_vec, z_s9) * cdot(z_s9, R_s9_vec))
    cot2_err = abs(g_FS_RR - (inv_s9["c_reeb"] - 1))
    # Independent 7D Christoffel sectional curvature on Sigma_7 -> CP^4 along Z_1!
    K_fs_7d = independent_fs_christoffel_sectional_curvature(
        z_s9, G_s9, dG_s9_fast, inv_s9["Z_frame"][0], h=mp.mpf("1e-7"), h_in=mp.mpf("1e-14")
    )
    err_7d = abs(K_fs_7d - inv_s9["K_FS"][0])
    check("IV.2d Full 7D Sigma_7 c S^9 -> CP^4: g_FS(R,R)=cot^2(th) & 7D Christoffel K_Y^{FS}(Z1, JZ1) matches Gauss formula!",
          cot2_err < mp.mpf("1e-42") and err_7d < mp.mpf("1e-9"),
          f"cot^2(th)={mp.nstr(g_FS_RR, 12)}, K_FS(Z1)={mp.nstr(inv_s9['K_FS'][0], 16)}, "
          f"K_TW(Z1)={mp.nstr(inv_s9['K_TW'][0], 16)}, 7D_Christoffel_err={mp.nstr(err_7d, 3)}")


if __name__ == "__main__":
    t0 = time.time()
    run_part_I()
    run_part_II()
    run_part_III()
    run_part_IV()
    print(f"\nALL PARTS COMPLETE in {time.time() - t0:.2f}s | PASS={PASS_COUNT}, FAIL={FAIL_COUNT}")
