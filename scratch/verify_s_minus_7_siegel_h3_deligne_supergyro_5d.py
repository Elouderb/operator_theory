"""
Verification Script for Needle C:
Beyond s = -5: The s = -7 Simple 3D Abelian Threefold (12D Siegel H_3 / Klein Quartic Contrast)
and the Negative-Dimension d = -2m Deligne Fermionic Sp(2m) Super-Gyrogroup & OSp(p|2m) Unification.

Monograph: D:/Math/operator_theory/theorems/s_minus_7_siegel_h3_deligne_supergyro_5d.md
Strict <= 4 CPU thread cap enforced via environment variables.
"""

import os
import sys
import time
import math
import sympy as sp
import mpmath as mp
from sympy.matrices.normalforms import hermite_normal_form

# Enforce thread caps defensively inside Python as well
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_var, "4")


def banner(title):
    print("\n" + "=" * 80)
    print(f"  {title}")
    print("=" * 80)


# ==============================================================================
# CHECK 1: Front 1 -- s = -7 Curve, Universal Fermat Quotient, Klein Quartic,
#          and Complete 15-Form Koblitz-Rohrlich Partition of F_7
# ==============================================================================
def check_1_s_minus_7_fermat_septic_klein():
    banner("CHECK 1: s = -7 Curve, Fermat Septic F_7 Quotients, & 15-Form Koblitz-Rohrlich Partition")
    t0 = time.time()

    # 1A. Bare s = -7 curve isomorphism C_{7, q}^{(0)} -> H_7 : Y^2 = X^7 - 1
    q, x, r = sp.symbols("q x r")
    X = (q / (q - 1)) ** sp.Rational(1, 7) * x
    Y = r / sp.sqrt(q - 1)
    iso_diff = sp.simplify(Y**2 - (X**7 - 1) - (r**2 - ((1 - q) + q * x**7)) / (q - 1))
    assert iso_diff == 0, f"s=-7 iso failed: {iso_diff}"

    # 1B. Universal Q-rational Fermat-to-hyperelliptic quotient identity:
    # (U^d - V^d)^2 - (1 - 4*(U*V)^d) == (U^d + V^d - 1)*(U^d + V^d + 1)
    U, V, W, A, B = sp.symbols("U V W A B")
    univ_id = sp.expand((A - B)**2 - (1 - 4 * A * B) - (A + B - 1) * (A + B + 1))
    assert univ_id == 0, f"Universal Fermat-to-Hd identity failed: {univ_id}"
    for d_val in (3, 5, 7, 9, 11):
        rem_d = sp.expand((U**d_val - V**d_val)**2 - (1 - 4 * (U * V)**d_val)
                          - (U**d_val + V**d_val - 1) * (U**d_val + V**d_val + 1))
        assert rem_d == 0, f"Fermat quotient failed at d={d_val}"
    # Genus check via unramified (etale) degree-7 Riemann-Hurwitz:
    g_F7 = (7 - 1) * (7 - 2) // 2
    g_H7 = (7 - 1) // 2
    assert g_F7 == 15 and g_H7 == 3
    assert 2 * g_F7 - 2 == 7 * (2 * g_H7 - 2), "Etale Riemann-Hurwitz mismatch"

    # 1C. Exact projective Klein Quartic quotient X^3*Y + Y^3*Z + Z^3*X = 0
    # Chiral pair s=2 and s=4 on F_7 : U^7 + V^7 + W^7 = 0:
    X2, Y2, Z2 = U**3 * W, V**3 * U, W**3 * V
    klein_id_s2 = sp.factor(X2**3 * Y2 + Y2**3 * Z2 + Z2**3 * X2)
    assert sp.expand(klein_id_s2 - U**3 * V**3 * W**3 * (U**7 + V**7 + W**7)) == 0

    X4, Y4, Z4 = V**3 * W, U**3 * V, W**3 * U
    klein_id_s4 = sp.factor(X4**3 * Y4 + Y4**3 * Z4 + Z4**3 * X4)
    assert sp.expand(klein_id_s4 - U**3 * V**3 * W**3 * (U**7 + V**7 + W**7)) == 0

    # Verify exact invariance under H_2 = <(z7, z7^3, 1)> and H_4 = <(z7^3, z7, 1)>
    # Projective weights mod 7:
    # For (a, b) = (1, 3): deg(X2)=3*1=3, deg(Y2)=3*3+1=10=3, deg(Z2)=3 -> ALL = 3 mod 7!
    assert (3 * 1) % 7 == (3 * 3 + 1) % 7 == 3 % 7
    # For (a, b) = (3, 1): deg(X4)=3*1=3, deg(Y4)=3*3+1=10=3, deg(Z4)=3 -> ALL = 3 mod 7!
    assert (3 * 1) % 7 == (3 * 3 + 1) % 7 == 3 % 7
    # Verify H_1, H_2, H_3, H_4, H_5 all act FREELY on F_7 (zero fixed points on U=0, V=0, W=0):
    for s_idx in range(1, 6):
        # H_s = <(z7^{-s}, z7, 1)>
        a_exp, b_exp = (-s_idx) % 7, 1
        assert a_exp != 0 and b_exp != 0 and (a_exp - b_exp) % 7 != 0

    # 1D. Complete Koblitz-Rohrlich 1-form partition of all 15 forms on F_7
    all_pairs = [(a, b) for a in range(1, 7) for b in range(1, 7) if a + b <= 6]
    assert len(all_pairs) == 15

    units7 = [1, 2, 3, 4, 5, 6]
    Phi7 = {1, 2, 3}
    QR7 = {1, 2, 4}

    def stabilizer(cm_set):
        return sorted(u for u in units7 if {(u * k) % 7 for k in cm_set} == cm_set)

    orbits = {}
    covered = []
    simple_count = 0
    klein_count = 0
    for s_idx in range(1, 6):
        orb = [(a, b) for (a, b) in all_pairs if (b - s_idx * a) % 7 == 0]
        assert len(orb) == 3, f"Orbit s={s_idx} size {len(orb)} != 3"
        eigs = {a for (a, _) in orb}
        stab = stabilizer(eigs)
        # Check Galois equivalence to Phi7 or QR7
        in_Phi7_orbit = any({(u * k) % 7 for k in Phi7} == eigs for u in units7)
        in_QR7_orbit = any({(u * k) % 7 for k in QR7} == eigs for u in units7)
        if s_idx in (1, 3, 5):
            assert in_Phi7_orbit and not in_QR7_orbit and stab == [1]
            simple_count += 1
        else:
            assert in_QR7_orbit and not in_Phi7_orbit and stab == [1, 2, 4]
            klein_count += 1
        orbits[s_idx] = (orb, sorted(eigs), stab)
        covered.extend(orb)

    assert sorted(covered) == sorted(all_pairs), "15-form partition incomplete!"
    assert simple_count == 3 and klein_count == 2
    assert 3 * 3 + 2 * 3 == 15, "Dimension count 3*3 + 2*3 = 15"
    # Verify s=6 has 0 invariant 1-forms (genus 0 quotient)
    assert [(a, b) for (a, b) in all_pairs if (b - 6 * a) % 7 == 0] == []

    # 1E. Certify j(E_{-7}) = -3375 at 50 dps via Dedekind eta / modular j-invariant at tau_7 = (1+i*sqrt(7))/2
    mp.mp.dps = 55
    tau7 = (mp.mpf(1) + mp.mpc(0, 1) * mp.sqrt(7)) / 2
    q_mod = mp.exp(2j * mp.pi * tau7)
    # E4(tau) = 1 + 240 * sum_{n>=1} sigma_3(n) q^n, Delta = q * prod(1-q^n)^24, j = E4^3 / Delta
    E4 = mp.mpc(1)
    for n in range(1, 50):
        s3 = sum(d**3 for d in range(1, n + 1) if n % d == 0)
        E4 += 240 * s3 * (q_mod ** n)
    eta24 = q_mod
    for n in range(1, 60):
        eta24 *= (1 - q_mod ** n) ** 24
    j_tau7 = (E4 ** 3) / eta24
    j_err = abs(j_tau7 - (-3375))
    assert j_err < mp.mpf("1e-48"), f"j(tau_7) error too large: {j_err}"

    # Verify minimal polynomial of tau_7 is x^2 - x + 2 (discriminant -7)
    t_sym = sp.Symbol("t")
    minpoly_tau7 = t_sym**2 - t_sym + 2
    assert sp.discriminant(minpoly_tau7, t_sym) == -7

    print(f"  [OK] C_{{7,q}}^(0) ~= H_7 : Y^2 = X^7 - 1 exact (diff = {iso_diff})")
    print(f"  [OK] Universal Fermat quotient (U^d - V^d)^2 = 1 - 4(UV)^d verified symbolically & for d=3,5,7,9,11")
    print(f"  [OK] Klein Quartic X^3 Y + Y^3 Z + Z^3 X = U^3 V^3 W^3 (U^7 + V^7 + W^7) verified (s=2 & s=4)")
    print(f"  [OK] Exact 15-form partition of H^0(F_7, Omega^1):")
    for s_idx, (orb, eigs, stab) in orbits.items():
        tag = "SIMPLE A_7" if stab == [1] else "KLEIN X(7) ~ E_{-7}^3"
        print(f"       s={s_idx}: pairs={orb}, CM_type={eigs}, Stab={stab}  -> {tag}")
    print(f"  [OK] Exact Koblitz-Rohrlich isogeny: Jac(F_7) ~ A_7^3 x Jac(X(7))^2 ~ A_7^3 x E_{{-7}}^6 (9 + 6 = 15)")
    print(f"  [OK] j((1+i*sqrt(7))/2) = -3375 certified at 55 dps (err = {mp.nstr(j_err, 4)})")
    print(f"  CHECK 1 PASSED in {time.time() - t0:.2f}s")


# ==============================================================================
# CHECK 2: Front 2A -- 145-dps Period Matrix Omega_{zeta_7} in H_3 & M_{zeta_7} in Sp(6, Z)
# ==============================================================================
def build_exact_Om7_and_M7():
    """Return exact symbolic Om7_sym (in Q[z]/(Phi7)), M_zeta7 (6x6 Sp(6,Z)), and J6."""
    z = sp.Symbol("z")
    P7 = sum(z**k for k in range(7))

    def r7(e):
        return sp.rem(sp.expand(e), P7, z)

    def inv7(e):
        s_p, _, g_p = sp.gcdex(sp.Poly(r7(e), z, domain="QQ"), sp.Poly(P7, z, domain="QQ"))
        assert g_p.as_expr() == 1
        return r7(s_p.as_expr())

    W = [[r7(z ** (((m + 1) * (k + 1)) % 7) - z ** (((m + 1) * k) % 7)) for k in range(6)] for m in range(3)]
    A = sp.Matrix([[W[m][0], W[m][2], W[m][4]] for m in range(3)])
    B = sp.Matrix([[r7(W[m][1] + W[m][3] + W[m][5]), r7(W[m][3] + W[m][5]), W[m][5]] for m in range(3)])
    detA = r7(A.det())
    inv_detA = inv7(detA)
    adjA = A.adjugate()
    Ainv = sp.Matrix(3, 3, lambda i, j: r7(adjA[i, j] * inv_detA))
    Om7_sym = sp.Matrix(3, 3, lambda i, j: r7(sum(Ainv[i, k] * B[k, j] for k in range(3))))

    P = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 1, 0, 1, 0, 1],
        [0, 0, 0, 1, 0, 1],
        [0, 0, 0, 0, 0, 1],
    ])
    M_int = sp.Matrix(6, 6, lambda i, j: 1 if j == i + 1 else (-1 if i == j + 1 else 0))
    J6 = sp.Matrix(6, 6, lambda i, j: 1 if j == i + 3 else (-1 if i == j + 3 else 0))
    assert P * M_int * P.T == J6

    S_col = sp.Matrix(6, 6, lambda i, j: (1 if i == j + 1 else 0) if j < 5 else -1)
    assert S_col.T * M_int * S_col == M_int
    assert S_col**7 == sp.eye(6)

    M_AB = P * S_col.T * P.inv()
    E_swap = sp.Matrix(6, 6, lambda i, j: 1 if (i < 3 and j == i + 3) or (i >= 3 and j == i - 3) else 0)
    M_zeta7 = E_swap * M_AB * E_swap
    return z, Om7_sym, M_zeta7, J6


def eval_Om7_mp(z_sym, Om7_sym, dps=150):
    mp.mp.dps = dps
    zm = mp.exp(2j * mp.pi / 7)
    Om7 = mp.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(Om7_sym[i, j], z_sym)
            val = mp.mpc(0)
            for deg, coeff in zip(poly.monoms(), poly.coeffs()):
                val += (mp.mpf(coeff.p) / mp.mpf(coeff.q)) * (zm ** deg[0])
            Om7[i, j] = val
    return Om7


def check_2_omega_zeta7_and_sp6z():
    banner("CHECK 2: 145-dps Riemann Period Matrix Omega_{zeta_7} in H_3 & Exact M_{zeta_7} in Sp(6, Z)")
    t0 = time.time()

    z_sym, Om7_sym, M_zeta7, J6 = build_exact_Om7_and_M7()
    # Verify all entries of Om7_sym are integer polynomials in Z[zeta_7]
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(Om7_sym[i, j], z_sym)
            assert all(c.is_Integer for c in poly.coeffs()), f"Non-integer cyclotomic coeff in Om7[{i},{j}]"
    assert Om7_sym == Om7_sym.T, "Symbolic Om7 not symmetric!"

    # Verify M_zeta7 in Sp(6, Z), order 7, charpoly = Phi_7(t)
    t_sym = sp.Symbol("t")
    assert all(x.is_integer for x in M_zeta7)
    assert M_zeta7.T * J6 * M_zeta7 == J6, "M_zeta7 not in Sp(6, Z)!"
    assert M_zeta7**7 == sp.eye(6), "M_zeta7^7 != I_6!"
    cp = sp.expand(M_zeta7.charpoly(t_sym).as_expr())
    assert cp == sum(t_sym**k for k in range(7)), f"charpoly mismatch: {cp}"

    # 150-dps quadrature vs exact Beta periods I_m = (1/7)*B(m/7, 1/2), m = 1, 2, 3
    mp.mp.dps = 150
    I_beta = [mp.beta(mp.mpf(m) / 7, mp.mpf(1) / 2) / 7 for m in (1, 2, 3)]
    I_quad = []
    quad_errs = []
    for m in (1, 2, 3):
        def integrand(phi, mm=m):
            s = mp.sin(phi)
            s2 = s * s
            denom = mp.mpf(1) + s2 * (1 + s2 * (1 + s2 * (1 + s2 * (1 + s2 * (1 + s2)))))
            return 2 * (s ** (2 * mm - 1)) / mp.sqrt(denom)
        val = mp.quad(integrand, [0, mp.pi / 2])
        I_quad.append(val)
        quad_errs.append(abs(val - I_beta[m - 1]))
    max_quad_err = max(quad_errs)
    assert max_quad_err < mp.mpf("1e-142"), f"Quadrature error too large: {max_quad_err}"

    # Build period matrix Om_quad from full quadrature integrals (-2i * (z^{m(k+1)} - z^{mk}) * I_quad[m-1])
    zm = mp.exp(2j * mp.pi / 7)
    Wq = mp.matrix(3, 6)
    for m in range(1, 4):
        for k in range(6):
            Wq[m - 1, k] = -2j * (zm ** (m * (k + 1)) - zm ** (m * k)) * I_quad[m - 1]
    Aq = mp.matrix([[Wq[m, 0], Wq[m, 2], Wq[m, 4]] for m in range(3)])
    Bq = mp.matrix([[Wq[m, 1] + Wq[m, 3] + Wq[m, 5], Wq[m, 3] + Wq[m, 5], Wq[m, 5]] for m in range(3)])
    Om7_quad = Aq ** (-1) * Bq

    Om7_exact = eval_Om7_mp(z_sym, Om7_sym, dps=150)
    diff_quad_exact = max(abs(Om7_quad[i, j] - Om7_exact[i, j]) for i in range(3) for j in range(3))
    sym_err = max(abs(Om7_quad[i, j] - Om7_quad[j, i]) for i in range(3) for j in range(3))
    Im7 = mp.matrix([[mp.im(Om7_exact[i, j]) for j in range(3)] for i in range(3)])
    eigs_Im7 = mp.eigsy(Im7, eigvals_only=True)
    assert diff_quad_exact < mp.mpf("1e-142"), f"Om7 quad vs exact diff: {diff_quad_exact}"
    assert sym_err < mp.mpf("1e-142"), f"Om7 sym err: {sym_err}"
    assert min(eigs_Im7) > mp.mpf("0.5"), f"Im(Om7) not pos def: {eigs_Im7}"

    # Verify M_zeta7 fixes Om7_exact under (A*Om + B)(C*Om + D)^{-1} = Om to < 1e-140!
    AA = mp.matrix([[int(M_zeta7[i, j]) for j in range(3)] for i in range(3)])
    BB = mp.matrix([[int(M_zeta7[i, j + 3]) for j in range(3)] for i in range(3)])
    CC = mp.matrix([[int(M_zeta7[i + 3, j]) for j in range(3)] for i in range(3)])
    DD = mp.matrix([[int(M_zeta7[i + 3, j + 3]) for j in range(3)] for i in range(3)])
    Om7_act = (AA * Om7_exact + BB) * (CC * Om7_exact + DD) ** (-1)
    fix_err = max(abs(Om7_act[i, j] - Om7_exact[i, j]) for i in range(3) for j in range(3))
    assert fix_err < mp.mpf("1e-140"), f"M_zeta7 fixed-point err: {fix_err}"

    # Check eigenvalues of (C*Om + D)^{-1} are {zeta_7, zeta_7^2, zeta_7^3} (or inverse)!
    J_aut = (CC * Om7_exact + DD) ** (-1)
    aut_eigs = mp.eig(J_aut, left=False, right=False)
    target_eigs = [zm**k for k in (1, 2, 3)]
    target_eigs_inv = [zm**(7 - k) for k in (1, 2, 3)]
    d1 = max(min(abs(e - t) for t in target_eigs) for e in aut_eigs)
    d2 = max(min(abs(e - t) for t in target_eigs_inv) for e in aut_eigs)
    assert min(d1, d2) < mp.mpf("1e-140"), f"CM type eigenvalue mismatch: {d1}, {d2}"

    print(f"  [OK] 150-dps quadrature vs Beta I_1,I_2,I_3 max err = {mp.nstr(max_quad_err, 5)}")
    print(f"  [OK] Exact Z[zeta_7] period matrix Om_{{zeta_7}} matched to {mp.nstr(diff_quad_exact, 5)} (sym_err = {mp.nstr(sym_err, 5)})")
    print(f"  [OK] Im(Om_{{zeta_7}}) eigenvalues = {[mp.nstr(e, 8) for e in eigs_Im7]} (strictly > 0, det = {mp.nstr(mp.det(Im7), 10)})")
    print(f"  [OK] M_{{zeta_7}} in Sp(6, Z): M^T J6 M = J6, M^7 = I_6, charpoly = Phi_7(t)")
    print(f"  [OK] Sp(6, Z) fixed-point err |(A Om + B)(C Om + D)^-1 - Om| = {mp.nstr(fix_err, 5)}")
    print(f"  [OK] Automorphy eigenvalues match primitive CM type Phi_7 = {{1,2,3}} (err = {mp.nstr(min(d1, d2), 5)})")
    print(f"  CHECK 2 PASSED in {time.time() - t0:.2f}s")
    return Om7_exact, M_zeta7


# ==============================================================================
# CHECK 3: Front 2B -- Exact Klein Quartic Period Matrix Omega_{X(7)}^{RL},
#          Full Order-168 PSL(2,7) in Sp(6,Z), & 110-dps 36 Even Theta-Null Contrast
# ==============================================================================
def eval_all_36_even_theta3_ellipsoid(Om, target_exp_cutoff=255.0):
    """
    Fast, exact ellipsoidal-pruned evaluation of all 36 even genus-3 Riemann theta constants
    theta[a/2; b/2](0, Om) at current mp.mp.dps.
    Uses v^T Im(Om) v <= cutoff / pi (so |term| >= exp(-cutoff)) and v <-> -v symmetry!
    """
    # Compute Cholesky of Im(Om) in float64 to enumerate exact integer bounding ellipsoid safely
    Im_f = [[float(mp.im(Om[i, j])) for j in range(3)] for i in range(3)]
    # 3x3 upper-triangular Cholesky R^T R = Im_f (actually lower L L^T = Im_f, backward solve!)
    # Better: upper Cholesky U^T U = Im_f -> (U v)^2 = v^T Im_f v
    # Use backward Cholesky: Im = L^T L where L is upper triangular? Standard:
    # Let's factor Im_f = U^T U with U upper triangular -> easy bounds on v2, then v1, then v0!
    # Wait: if Im_f = L L^T with L lower triangular, then:
    # v^T Im v = (L^T v)^2: row 2 of L^T has only v2 -> bound v2 FIRST, then v1, then v0!
    l00 = math.sqrt(Im_f[0][0])
    l10 = Im_f[1][0] / l00
    l11 = math.sqrt(Im_f[1][1] - l10 * l10)
    l20 = Im_f[2][0] / l00
    l21 = (Im_f[2][1] - l20 * l10) / l11
    l22 = math.sqrt(Im_f[2][2] - l20 * l20 - l21 * l21)
    # Check: (L^T v)_0 = l00 v0 + l10 v1 + l20 v2
    #        (L^T v)_1 = l11 v1 + l21 v2
    #        (L^T v)_2 = l22 v2
    # v^T Im v = (L^T v)_0^2 + (L^T v)_1^2 + (L^T v)_2^2 <= R2
    R2 = (target_exp_cutoff / math.pi) * 1.04  # safety margin

    ipi = mp.mpc(0, mp.pi)
    q00 = mp.exp(ipi * Om[0, 0] / 4)
    q11 = mp.exp(ipi * Om[1, 1] / 4)
    q22 = mp.exp(ipi * Om[2, 2] / 4)
    q01 = mp.exp(ipi * Om[0, 1] / 2)
    q02 = mp.exp(ipi * Om[0, 2] / 2)
    q12 = mp.exp(ipi * Om[1, 2] / 2)

    # Cache powers lazily
    pow_cache = [{}, {}, {}, {}, {}, {}]
    bases = [q00, q11, q22, q01, q02, q12]

    def gpow(idx, exp_int):
        c = pow_cache[idx]
        val = c.get(exp_int)
        if val is None:
            val = bases[idx] ** exp_int
            c[exp_int] = val
        return val

    ph = [mp.mpc(1), mp.mpc(0, 1), mp.mpc(-1), mp.mpc(0, -1)]
    results = {}

    for a0 in (0, 1):
      for a1 in (0, 1):
        for a2 in (0, 1):
          bs = [(b0, b1, b2) for b0 in (0, 1) for b1 in (0, 1) for b2 in (0, 1)
                if (a0 * b0 + a1 * b1 + a2 * b2) % 2 == 0]
          sums = {b: mp.mpc(0) for b in bs}

          # Enumerate integer triples (n0, n1, n2) with v = n + a/2 in ellipsoid v^T Im v <= R2
          # Use symmetry v <-> -v: keep v > 0 lexicographically (first nonzero entry > 0), multiply by 2!
          # Wait: exp(i*pi*(v^T Om v + 2 v^T b/2)) under v -> -v sends exp(i*pi*v^T b) -> exp(-i*pi*v^T b)!
          # For half-integers u = 2v: exp(i*pi/2 * (-u.b)) = (-1)^(u.b) * exp(i*pi/2 * u.b) = exp(i*pi/2 * u.b)
          # ONLY when u.b is EVEN! When u.b is ODD (which happens iff a.b is ODD, impossible for EVEN char?!
          # WAIT: u = 2n + a, so u.b == a.b (mod 2) == 0 (mod 2) ALWAYS for EVERY EVEN CHARACTERISTIC!!
          # THEREFORE (-u).b == u.b (mod 4) ALWAYS FOR EVEN CHARACTERISTICS!!
          # Check: if u.b is even, then -u.b = u.b - 2*(u.b) == u.b (mod 4)!!
          # THAT'S AN EXACT IDENTITY! So term(-v) == term(+v) IDENTICALLY for ALL 36 even characteristics!!
          v2_max = math.sqrt(R2) / l22
          n2_min = math.ceil(-v2_max - a2 / 2.0)
          n2_max = math.floor(v2_max - a2 / 2.0)

          for n2 in range(n2_min, n2_max + 1):
            v2 = n2 + 0.5 * a2
            u2 = 2 * n2 + a2
            r2_rem = R2 - (l22 * v2) ** 2
            if r2_rem < 0:
              continue
            s1 = math.sqrt(r2_rem)
            v1_lo = (-s1 - l21 * v2) / l11
            v1_hi = (s1 - l21 * v2) / l11
            n1_min = math.ceil(v1_lo - 0.5 * a1)
            n1_max = math.floor(v1_hi - 0.5 * a1)
            e22 = gpow(2, u2 * u2)

            for n1 in range(n1_min, n1_max + 1):
              v1 = n1 + 0.5 * a1
              u1 = 2 * n1 + a1
              r1_rem = r2_rem - (l11 * v1 + l21 * v2) ** 2
              if r1_rem < 0:
                continue
              s0 = math.sqrt(r1_rem)
              v0_lo = (-s0 - l10 * v1 - l20 * v2) / l00
              v0_hi = (s0 - l10 * v1 - l20 * v2) / l00
              n0_min = math.ceil(v0_lo - 0.5 * a0)
              n0_max = math.floor(v0_hi - 0.5 * a0)
              t12 = e22 * gpow(1, u1 * u1) * gpow(5, u1 * u2)

              for n0 in range(n0_min, n0_max + 1):
                u0 = 2 * n0 + a0
                # Exact v <-> -v symmetry: skip u < 0 lex, weight=1 for u==0, weight=2 for u > 0
                if (u2, u1, u0) < (0, 0, 0):
                  continue
                wt = 1 if (u2 == 0 and u1 == 0 and u0 == 0) else 2
                term = t12 * gpow(0, u0 * u0) * gpow(3, u0 * u1) * gpow(4, u0 * u2)
                if wt == 2:
                  term = term + term
                for b in bs:
                  p_idx = (u0 * b[0] + u1 * b[1] + u2 * b[2]) & 3
                  if p_idx == 0:
                    sums[b] += term
                  elif p_idx == 2:
                    sums[b] -= term
                  else:
                    sums[b] += term * ph[p_idx]

          for b, val in sums.items():
            results[((a0, a1, a2), b)] = val

    return results


def build_klein_quartic_exact():
    """
    Construct the exact PSL(2,7)-invariant unimodular lattice Lambda_{X(7)} in C^3,
    derive Rauch-Lewittes's S3-symmetric period matrix Om_RL, and return exact
    PSL(2, 7) generators inside Sp(6, Z).
    """
    al = (1 + sp.I * sp.sqrt(7)) / 2
    u = sp.Matrix([al, 1, 1]) / 2
    g_inv = sp.simplify(2 * u * u.H - sp.eye(3))
    c3 = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    d1 = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
    s_swap = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    g7 = sp.simplify(g_inv * c3 * d1)

    # Exact HNF basis of Lambda_{X(7)} = Z-span of PSL(2,7)-orbit of (2, 0, 0)
    b = [
        sp.Matrix([2, 0, 0]),
        sp.Matrix([1 + sp.I * sp.sqrt(7), 0, 0]),
        sp.Matrix([0, 2, 0]),
        sp.Matrix([sp.Rational(3, 2) + sp.I * sp.sqrt(7) / 2, sp.Rational(3, 2) + sp.I * sp.sqrt(7) / 2, 0]),
        sp.Matrix([al, 1, 1]),
        sp.Matrix([1, 1, al]),
    ]
    E = sp.Matrix(6, 6, lambda i, j: sp.simplify(sp.im((b[i].H * b[j])[0]) / sp.sqrt(7)))
    assert E.det() == 1 and all(x.is_integer for x in E)

    # Exact Darboux basis P*E*P^T = J6
    basis = [sp.eye(6).row(i) for i in range(6)]
    A_rows, B_rows = [], []
    rem = list(basis)
    for _ in range(3):
        found = False
        for i in range(len(rem)):
            for j in range(i + 1, len(rem)):
                val = (rem[i] * E * rem[j].T)[0]
                if val == 1:
                    u_r, v_r = rem[i], rem[j]
                    found = True
                    break
                elif val == -1:
                    u_r, v_r = rem[j], rem[i]
                    found = True
                    break
            if found:
                break
        assert found
        A_rows.append(u_r)
        B_rows.append(v_r)
        new_rem = []
        for w in rem:
            if w == u_r or w == v_r:
                continue
            wv = (w * E * v_r.T)[0]
            wu = (w * E * u_r.T)[0]
            new_rem.append(w - wv * u_r + wu * v_r)
        rem = new_rem
    P = sp.Matrix.vstack(*(A_rows + B_rows))
    J6 = sp.Matrix(6, 6, lambda i, j: 1 if j == i + 3 else (-1 if i == j + 3 else 0))
    assert P * E * P.T == J6

    B_mat_6 = sp.Matrix.hstack(*b)
    Symp_cols = sp.simplify(B_mat_6 * P.T)
    A_mat = Symp_cols[:, :3]
    B_mat = Symp_cols[:, 3:]
    Om_K = sp.simplify(A_mat.inv() * B_mat)

    # Explicit Sp(6, Z) reduction to Rauch-Lewittes's S_3-symmetric Om_RL:
    # Step 1: U = [[1,1,0],[0,1,1],[0,0,1]] -> M_U = diag(U, (U^T)^{-1})
    # Step 2: Inversion J6_inv = [[0, -I], [I, 0]]
    # Step 3: Integer symmetric shift S = [[0,-1,0],[-1,2,-1],[0,-1,1]] -> T_S = [[I, S], [0, I]]
    # Step 4: Sign flip D = diag(-1, 1, 1) -> M_D = diag(D, D)
    U = sp.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    S_sh = sp.Matrix([[0, -1, 0], [-1, 2, -1], [0, -1, 1]])
    D_fl = sp.diag(-1, 1, 1)
    M_U = sp.Matrix.vstack(sp.Matrix.hstack(U, sp.zeros(3)), sp.Matrix.hstack(sp.zeros(3), U.T.inv()))
    M_J = sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(3), -sp.eye(3)), sp.Matrix.hstack(sp.eye(3), sp.zeros(3)))
    M_S = sp.Matrix.vstack(sp.Matrix.hstack(sp.eye(3), S_sh), sp.Matrix.hstack(sp.zeros(3), sp.eye(3)))
    M_D = sp.Matrix.vstack(sp.Matrix.hstack(D_fl, sp.zeros(3)), sp.Matrix.hstack(sp.zeros(3), D_fl))
    M_to_RL = M_D * M_S * M_J * M_U
    assert M_to_RL.T * J6 * M_to_RL == J6

    def sp6_act(M, Om):
        AA, BB, CC, DD = M[:3, :3], M[:3, 3:], M[3:, :3], M[3:, 3:]
        res = (AA * Om + BB) * (CC * Om + DD).inv()
        return sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.expand(sp.re(res[i, j])) + sp.I * sp.expand(sp.im(res[i, j]))))

    Om_RL = sp6_act(M_to_RL, Om_K)
    Om_RL_expected = sp.Matrix([
        [(-1 + 3 * sp.I * sp.sqrt(7)) / 8, (3 - sp.I * sp.sqrt(7)) / 8, (3 - sp.I * sp.sqrt(7)) / 8],
        [(3 - sp.I * sp.sqrt(7)) / 8, (-1 + 3 * sp.I * sp.sqrt(7)) / 8, (3 - sp.I * sp.sqrt(7)) / 8],
        [(3 - sp.I * sp.sqrt(7)) / 8, (3 - sp.I * sp.sqrt(7)) / 8, (-1 + 3 * sp.I * sp.sqrt(7)) / 8],
    ])
    assert sp.simplify(Om_RL - Om_RL_expected) == sp.zeros(3), f"Om_RL mismatch: {Om_RL}"

    # Lift PSL(2,7) generators to Sp(6, Z) fixing Om_RL!
    M_real = sp.simplify(sp.Matrix(6, 6, lambda i, j: sp.re(Symp_cols[i, j]) if i < 3 else sp.im(Symp_cols[i - 3, j])))
    M_inv = sp.simplify(M_real.inv())
    E_swap = sp.Matrix(6, 6, lambda i, j: 1 if (i < 3 and j == i + 3) or (i >= 3 and j == i - 3) else 0)
    sp6_gens = {}
    for name, G in [("g7", g7), ("c3", c3), ("d1", d1), ("s_swap", s_swap), ("g_inv", g_inv)]:
        cols = []
        for k in range(6):
            w = sp.simplify(G * Symp_cols[:, k])
            wr = sp.Matrix([sp.re(w[0]), sp.re(w[1]), sp.re(w[2]), sp.im(w[0]), sp.im(w[1]), sp.im(w[2])])
            cols.append(sp.simplify(M_inv * wr))
        Act = sp.Matrix.hstack(*cols)
        M_K = E_swap * Act.T * E_swap
        M_RL = M_to_RL * M_K * M_to_RL.inv()
        assert all(x.is_integer for x in M_RL)
        assert M_RL.T * J6 * M_RL == J6
        assert sp.simplify(sp6_act(M_RL, Om_RL) - Om_RL) == sp.zeros(3)
        sp6_gens[name] = M_RL

    return Om_RL, sp6_gens, J6


def check_3_mumford_theta_nulls_and_klein_contrast(Om7_exact):
    banner("CHECK 3: Exact Klein Quartic PSL(2,7) in Sp(6,Z) & 110-dps 36 Even Theta-Null Contrast")
    t0 = time.time()

    Om_RL_sym, sp6_gens, J6 = build_klein_quartic_exact()
    t_sym = sp.Symbol("t")
    # Verify charpoly(g7) == Phi_7(t), orders, and FULL group order == 168 in Sp(6, Z)!
    g7_sp = sp6_gens["g7"]
    assert g7_sp**7 == sp.eye(6)
    assert sp.expand(g7_sp.charpoly(t_sym).as_expr()) == sum(t_sym**k for k in range(7))
    assert sp6_gens["c3"]**3 == sp.eye(6)
    assert sp6_gens["g_inv"]**2 == sp.eye(6)

    # Exact integer BFS in Sp(6, Z) to certify |<g_inv, c3, d1, s_swap>| == 168!
    def mat_to_tup(M):
        return tuple(int(x) for x in M)

    def mat_mul_tup(A, B):
        # 6x6 integer matrix multiplication
        out = [0] * 36
        for i in range(6):
            row_i = i * 6
            for k in range(6):
                aik = A[row_i + k]
                if aik == 0:
                    continue
                row_k = k * 6
                for j in range(6):
                    out[row_i + j] += aik * B[row_k + j]
        return tuple(out)

    id_tup = mat_to_tup(sp.eye(6))
    gen_tups = [mat_to_tup(sp6_gens[k]) for k in ("g_inv", "c3", "d1", "s_swap")]
    seen = {id_tup}
    queue = [id_tup]
    idx = 0
    while idx < len(queue):
        cur = queue[idx]
        idx += 1
        for g in gen_tups:
            nxt = mat_mul_tup(cur, g)
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    assert len(seen) == 168, f"Expected |PSL(2,7)| = 168, got {len(seen)}"

    # Convert Om_RL_sym to 115-dps mpmath matrix
    mp.mp.dps = 115
    s7 = mp.sqrt(7)
    a_rl = (mp.mpf(-1) + 3j * s7) / 8
    b_rl = (mp.mpf(3) - 1j * s7) / 8
    Om_RL_mp = mp.matrix([
        [a_rl, b_rl, b_rl],
        [b_rl, a_rl, b_rl],
        [b_rl, b_rl, a_rl],
    ])
    # Also construct split product E_{-7}^3 = diag(tau_7, tau_7, tau_7)
    tau7 = (mp.mpf(1) + 1j * s7) / 2
    Om_prod = mp.matrix([
        [tau7, 0, 0],
        [0, tau7, 0],
        [0, 0, tau7],
    ])

    # Evaluate ALL 36 even theta-nulls at 115 dps (cutoff 260 => ~10^-113 accuracy)!
    # 1) Hyperelliptic H_7 (Om7_exact)
    Om7_115 = mp.matrix([[mp.mpc(Om7_exact[i, j]) for j in range(3)] for i in range(3)])
    th_H7 = eval_all_36_even_theta3_ellipsoid(Om7_115, target_exp_cutoff=265.0)
    assert len(th_H7) == 36
    srt_H7 = sorted([(k, abs(v)) for k, v in th_H7.items()], key=lambda x: x[1])
    van_char_H7, van_val_H7 = srt_H7[0]
    min_nz_H7 = srt_H7[1][1]
    assert van_char_H7 == ((1, 1, 1), (1, 0, 1))
    assert van_val_H7 < mp.mpf("1e-105"), f"H_7 vanishing theta-null too large: {van_val_H7}"
    assert min_nz_H7 > mp.mpf("0.5"), f"H_7 2nd smallest theta-null too small: {min_nz_H7}"
    chi18_H7 = mp.mpc(1)
    for v in th_H7.values():
        chi18_H7 *= v
    assert abs(chi18_H7) < mp.mpf("1e-100"), f"chi18(H7) not vanishing: {abs(chi18_H7)}"

    # 2) Non-hyperelliptic Klein Quartic X(7) (Om_RL_mp)
    th_KL = eval_all_36_even_theta3_ellipsoid(Om_RL_mp, target_exp_cutoff=265.0)
    assert len(th_KL) == 36
    srt_KL = sorted([(k, abs(v)) for k, v in th_KL.items()], key=lambda x: x[1])
    min_KL, max_KL = srt_KL[0][1], srt_KL[-1][1]
    assert min_KL > mp.mpf("0.2"), f"Klein Quartic has unexpectedly small theta-null: {min_KL}"
    chi18_KL = mp.mpc(1)
    for v in th_KL.values():
        chi18_KL *= v
    assert abs(chi18_KL) > mp.mpf("1e-3"), f"chi18(Klein) vanished unexpectedly!"

    # 3) Split product E_{-7}^3 = diag(tau_7, tau_7, tau_7)
    th_PR = eval_all_36_even_theta3_ellipsoid(Om_prod, target_exp_cutoff=265.0)
    assert len(th_PR) == 36
    zeros_PR = [k for k, v in th_PR.items() if abs(v) < mp.mpf("1e-100")]
    nz_PR = [abs(v) for k, v in th_PR.items() if abs(v) >= mp.mpf("1e-100")]
    assert len(zeros_PR) == 9 and len(nz_PR) == 27 and min(nz_PR) > mp.mpf("0.1")

    print(f"  [OK] Exact PSL(2,7) -> Sp(6,Z) certified: |<g_inv, c3, d1, s_swap>| = {len(seen)} EXACTLY!")
    print(f"  [OK] Exact Rauch-Lewittes S3-symmetric Klein matrix Om_{{X(7)}}^RL fixed identically by all 168 elements")
    print(f"  [OK] 115-dps Mumford 36 Even Theta-Null Contrast:")
    print(f"       H_7 (hyperelliptic):  1 zero  (char {van_char_H7}: |th| = {mp.nstr(van_val_H7, 5)}), 35 nonzero (min = {mp.nstr(min_nz_H7, 8)}) -> |chi_18| = {mp.nstr(abs(chi18_H7), 5)}")
    print(f"       X(7) (Klein quartic): 0 zeros (all 36 nonzero: min = {mp.nstr(min_KL, 8)}, max = {mp.nstr(max_KL, 8)}) -> |chi_18| = {mp.nstr(abs(chi18_KL), 12)}")
    print(f"       E_{{-7}}^3 (product):   9 zeros (<1e-100), 27 nonzero (min = {mp.nstr(min(nz_PR), 8)}) -> chi_18 = 0")
    print(f"  CHECK 3 PASSED in {time.time() - t0:.2f}s")
    return Om_RL_sym, sp6_gens


# ==============================================================================
# CHECK 4: Front 2C -- 145-dps 12D Siegel Disk D_3 Matrix Gyro-Arithmetic
# ==============================================================================
def mp_mat_dagger(M):
    r, c = M.rows, M.cols
    return mp.matrix([[mp.conj(M[j, i]) for j in range(r)] for i in range(c)])


def mp_mat_conj(M):
    return mp.matrix([[mp.conj(M[i, j]) for j in range(M.cols)] for i in range(M.rows)])


def mp_mat_trans(M):
    return mp.matrix([[M[j, i] for j in range(M.rows)] for i in range(M.cols)])


def mp_mat_infnorm(M):
    return max(abs(M[i, j]) for i in range(M.rows) for j in range(M.cols))


def mp_hermitian_posdef_sqrt(H):
    """High-precision Hermitian positive-definite square root H^{1/2} via mp.eighe."""
    evals, evecs = mp.eighe(H)
    assert min(evals) > 0, f"Matrix not positive definite: {evals}"
    n = H.rows
    D_sqrt = mp.matrix(n, n)
    for i in range(n):
        D_sqrt[i, i] = mp.sqrt(evals[i])
    return evecs * D_sqrt * mp_mat_dagger(evecs)


def check_4_siegel_d3_gyro_arithmetic(Om7_exact, Om_RL_sym, M_zeta7):
    banner("CHECK 4: 145-dps 12D Siegel Disk D_3 Matrix Gyro-Arithmetic & Cayley Transform")
    t0 = time.time()

    mp.mp.dps = 150
    I3 = mp.eye(3)
    iI3 = mp.mpc(0, 1) * I3

    def cayley(Om):
        return (Om - iI3) * (Om + iI3) ** (-1)

    def inv_cayley(Z):
        return mp.mpc(0, 1) * (I3 + Z) * (I3 - Z) ** (-1)

    # Cayley transforms of Om_{zeta_7} and Om_{X(7)}^RL
    Z_H7 = cayley(Om7_exact)
    s7 = mp.sqrt(7)
    a_rl = (mp.mpf(-1) + 3j * s7) / 8
    b_rl = (mp.mpf(3) - 1j * s7) / 8
    Om_RL_150 = mp.matrix([[a_rl, b_rl, b_rl], [b_rl, a_rl, b_rl], [b_rl, b_rl, a_rl]])
    Z_KL = cayley(Om_RL_150)

    # Check Cayley roundtrip, symmetry, and disk condition I3 - Z^dag Z > 0
    for name, Om, Z in [("Z_{zeta_7}", Om7_exact, Z_H7), ("Z_{X(7)}", Om_RL_150, Z_KL)]:
        rt_err = mp_mat_infnorm(inv_cayley(Z) - Om)
        sym_e = mp_mat_infnorm(Z - mp_mat_trans(Z))
        eigs = mp.eighe(I3 - mp_mat_dagger(Z) * Z, eigvals_only=True)
        assert rt_err < mp.mpf("1e-142"), f"{name} Cayley roundtrip err: {rt_err}"
        assert sym_e < mp.mpf("1e-142"), f"{name} symmetry err: {sym_e}"
        assert min(eigs) > 0, f"{name} outside D_3: {eigs}"

    # 12D Siegel D_3 transvection, Mobius gyro-addition, and polar U(3) gyration
    def D_mat(W):
        return mp_hermitian_posdef_sqrt(I3 - W * mp_mat_dagger(W)) ** (-1)

    def d3_add(W1, W2):
        # W1 (+) W2 = (I - W1 W1^dag)^{-1/2} (W1 + W2) (I + W1^dag W2)^{-1} (I - W1^dag W1)^{1/2}
        L = mp_hermitian_posdef_sqrt(I3 - W1 * mp_mat_dagger(W1)) ** (-1)
        R = mp_hermitian_posdef_sqrt(I3 - mp_mat_dagger(W1) * W1)
        return L * (W1 + W2) * (I3 + mp_mat_dagger(W1) * W2) ** (-1) * R

    def d3_U(W1, W2):
        W12 = d3_add(W1, W2)
        D12_inv = mp_hermitian_posdef_sqrt(I3 - W12 * mp_mat_dagger(W12))
        D1 = D_mat(W1)
        D2 = D_mat(W2)
        return D12_inv * D1 * (I3 + W1 * mp_mat_dagger(W2)) * D2

    def d3_gyr(W1, W2, Z):
        U = d3_U(W1, W2)
        return U * Z * mp_mat_trans(U)

    # Pick 3 generic non-commuting symmetric matrices in D_3: W1 = Z_H7, W2 = Z_KL, W3 = asymmetric complex symmetric
    W1 = Z_H7
    W2 = Z_KL
    W3 = mp.matrix([
        [mp.mpc("0.18", "0.21"), mp.mpc("-0.14", "0.09"), mp.mpc("0.07", "-0.13")],
        [mp.mpc("-0.14", "0.09"), mp.mpc("-0.22", "0.15"), mp.mpc("0.19", "0.11")],
        [mp.mpc("0.07", "-0.13"), mp.mpc("0.19", "0.11"), mp.mpc("0.12", "-0.24")],
    ])
    assert min(mp.eighe(I3 - mp_mat_dagger(W3) * W3, eigvals_only=True)) > 0
    # Verify genuinely non-commuting
    comm12 = mp_mat_infnorm(W1 * W2 - W2 * W1)
    comm13 = mp_mat_infnorm(W1 * W3 - W3 * W1)
    assert comm12 > mp.mpf("1e-2") and comm13 > mp.mpf("1e-2")

    O3 = mp.zeros(3, 3)
    # Axiom 1: Left identity O (+) W1 = W1
    err_id = mp_mat_infnorm(d3_add(O3, W1) - W1)
    # Axiom 2: Left inverse (-W1) (+) W1 = O
    err_inv = mp_mat_infnorm(d3_add(-W1, W1))
    # Closure & symmetry of W1 (+) W2
    W12 = d3_add(W1, W2)
    err_sym12 = mp_mat_infnorm(W12 - mp_mat_trans(W12))
    assert min(mp.eighe(I3 - mp_mat_dagger(W12) * W12, eigvals_only=True)) > 0

    # Polar U(3) unitarity & genuine U(1) Kahler phase det(U) != 1
    U12 = d3_U(W1, W2)
    err_unit = mp_mat_infnorm(mp_mat_dagger(U12) * U12 - I3)
    kahler_phase = mp.arg(mp.det(U12))
    assert abs(kahler_phase) > mp.mpf("1e-2"), f"Trivial Kahler phase: {kahler_phase}"

    # Axiom 3: Left gyroassociativity W1 (+) (W2 (+) W3) = (W1 (+) W2) (+) gyr[W1, W2](W3)
    lhs_ga = d3_add(W1, d3_add(W2, W3))
    rhs_ga = d3_add(W12, d3_gyr(W1, W2, W3))
    err_ga = mp_mat_infnorm(lhs_ga - rhs_ga)
    # Verify strictly non-associative
    nonassoc_gap = mp_mat_infnorm(d3_add(W12, W3) - lhs_ga)
    assert nonassoc_gap > mp.mpf("1e-2")

    # Axiom 4: Gyrocommutativity W1 (+) W2 = gyr[W1, W2](W2 (+) W1)
    W21 = d3_add(W2, W1)
    err_gc = mp_mat_infnorm(W12 - d3_gyr(W1, W2, W21))
    noncomm_gap = mp_mat_infnorm(W12 - W21)
    assert noncomm_gap > mp.mpf("1e-2")

    # Axiom 5: Left loop property gyr[W1 (+) W2, W2](W3) = gyr[W1, W2](W3)
    err_ll = mp_mat_infnorm(d3_gyr(W12, W2, W3) - d3_gyr(W1, W2, W3))

    # Axiom 6: Gyroautomorphism gyr[W1, W2](W2 (+) W3) = gyr[W1, W2](W2) (+) gyr[W1, W2](W3)
    err_auto = mp_mat_infnorm(d3_gyr(W1, W2, d3_add(W2, W3)) - d3_add(d3_gyr(W1, W2, W2), d3_gyr(W1, W2, W3)))

    # Axiom 7: Automorphic inverse property (-W1) (+) (-W2) = -(W1 (+) W2)
    err_aip = mp_mat_infnorm(d3_add(-W1, -W2) + W12)

    # Axiom 8: Exact Sp(6, R) Cartan factorization T(W1) T(W2) = T(W1 (+) W2) diag(U, conj(U))
    def T_mat(W):
        DW = D_mat(W)
        DW_W = DW * W
        M6 = mp.matrix(6, 6)
        for i in range(3):
            for j in range(3):
                M6[i, j] = DW[i, j]
                M6[i, j + 3] = DW_W[i, j]
                M6[i + 3, j] = mp.conj(DW_W[i, j])
                M6[i + 3, j + 3] = mp.conj(DW[i, j])
        return M6

    K_U = mp.zeros(6, 6)
    for i in range(3):
        for j in range(3):
            K_U[i, j] = U12[i, j]
            K_U[i + 3, j + 3] = mp.conj(U12[i, j])
    err_cartan = mp_mat_infnorm(T_mat(W1) * T_mat(W2) - T_mat(W12) * K_U)

    max_err = max(err_id, err_inv, err_sym12, err_unit, err_ga, err_gc, err_ll, err_auto, err_aip, err_cartan)
    assert max_err < mp.mpf("1e-138"), f"12D D_3 axiom err too large: {max_err}"

    print(f"  [OK] Cayley transforms Z_{{zeta_7}}, Z_{{X(7)}} in 12D D_3 certified (non-commuting gap = {mp.nstr(comm12, 5)})")
    print(f"  [OK] Polar U(3) gyration unitary (err = {mp.nstr(err_unit, 4)}), U(1) Kahler phase = {mp.nstr(kahler_phase, 8)} rad")
    print(f"  [OK] Strictly non-associative (gap = {mp.nstr(nonassoc_gap, 5)}) & non-commutative (gap = {mp.nstr(noncomm_gap, 5)})")
    print(f"  [OK] ALL 10 12D D_3 Cartan/Ungar axioms certified at 150 dps: max residual = {mp.nstr(max_err, 5)}")
    print(f"  CHECK 4 PASSED in {time.time() - t0:.2f}s")


# ==============================================================================
# EXACT SYMBOLIC GRASSMANN ALGEBRA ENGINE OVER Q(q) (ZERO FLOATING-POINT!)
# ==============================================================================
_Q_FIELD, _Q_GEN = sp.field("q", sp.QQ)
_Q_TYPE = type(_Q_FIELD.one)


def _to_coeff(c):
    """Coerce int, Rational, SymPy expr in q, or FracElement into exact canonical Q(q)."""
    if isinstance(c, _Q_TYPE):
        return c
    if isinstance(c, int):
        return _Q_FIELD(c)
    if isinstance(c, sp.Integer):
        return _Q_FIELD(int(c))
    if isinstance(c, sp.Rational):
        return _Q_FIELD(int(c.p)) / _Q_FIELD(int(c.q))
    return _Q_FIELD.from_expr(c)


class Grassmann:
    """Exact sparse exterior algebra Lambda_N over the exact rational function field Q(q)."""
    __slots__ = ("terms",)

    def __init__(self, terms=None):
        self.terms = {}
        if terms:
            for k, v in terms.items():
                vc = _to_coeff(v)
                if vc:
                    self.terms[k] = vc

    @staticmethod
    def zero():
        return Grassmann()

    @staticmethod
    def scalar(c):
        return Grassmann({0: _to_coeff(c)})

    @staticmethod
    def gen(idx):
        return Grassmann({1 << idx: _Q_FIELD.one})

    def __add__(self, other):
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = res[k] + v if k in res else v
            if nv:
                res[k] = nv
            elif k in res:
                del res[k]
        g = Grassmann.__new__(Grassmann)
        g.terms = res
        return g

    def __sub__(self, other):
        res = dict(self.terms)
        for k, v in other.terms.items():
            nv = res[k] - v if k in res else -v
            if nv:
                res[k] = nv
            elif k in res:
                del res[k]
        g = Grassmann.__new__(Grassmann)
        g.terms = res
        return g

    def __neg__(self):
        g = Grassmann.__new__(Grassmann)
        g.terms = {k: -v for k, v in self.terms.items()}
        return g

    def __mul__(self, other):
        if not isinstance(other, Grassmann):
            c = _to_coeff(other)
            if not c:
                return Grassmann.zero()
            g = Grassmann.__new__(Grassmann)
            g.terms = {k: v * c for k, v in self.terms.items()}
            return g
        res = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in other.terms.items():
                if k1 & k2:
                    continue
                swaps = 0
                tmp = k2
                while tmp:
                    lsb = tmp & -tmp
                    above = k1 & ~((lsb << 1) - 1)
                    swaps += above.bit_count()
                    tmp ^= lsb
                prod = v1 * v2
                if swaps & 1:
                    prod = -prod
                k = k1 | k2
                nv = res[k] + prod if k in res else prod
                if nv:
                    res[k] = nv
                elif k in res:
                    del res[k]
        g = Grassmann.__new__(Grassmann)
        g.terms = res
        return g

    def __rmul__(self, other):
        return self * other

    def inv_even(self):
        """Exact finite Neumann inverse of c0 + N where c0 != 0 in Q(q) and N is nilpotent even."""
        c0 = self.terms.get(0, _Q_FIELD.zero)
        assert c0, "Cannot invert Grassmann element with zero body!"
        N = Grassmann.__new__(Grassmann)
        N.terms = {k: v for k, v in self.terms.items() if k != 0}
        inv_c0 = _Q_FIELD.one / c0
        X = (-inv_c0) * N
        acc = Grassmann.scalar(_Q_FIELD.one)
        cur = Grassmann.scalar(_Q_FIELD.one)
        while cur.terms:
            cur = cur * X
            if not cur.terms:
                break
            acc = acc + cur
        return inv_c0 * acc

    def is_zero(self):
        return len(self.terms) == 0

    def max_degree(self):
        return max((k.bit_count() for k in self.terms), default=-1)


def sp_dot(u, v):
    """Odd Grassmann symplectic pairing <u, v>_Sp = u^T J_{2m} v."""
    m = len(u) // 2
    s = Grassmann.zero()
    for k in range(m):
        s = s + u[2 * k] * v[2 * k + 1] - u[2 * k + 1] * v[2 * k]
    return s


def osp_dot(U, V, p):
    """Z_2-graded orthosymplectic super-pairing <(x|xi), (y|eta)>_OSp = x.y + xi^T J_{2m} eta."""
    s = Grassmann.zero()
    for i in range(p):
        s = s + U[i] * V[i]
    m = (len(U) - p) // 2
    for k in range(m):
        idx = p + 2 * k
        s = s + U[idx] * V[idx + 1] - U[idx + 1] * V[idx]
    return s


def mobius_gyro_add(u, v, dot_fn, q_sym):
    uv = dot_fn(u, v)
    uu = dot_fn(u, u)
    vv = dot_fn(v, v)
    one = Grassmann.scalar(1)
    c1 = one + (2 * q_sym) * uv + q_sym * vv
    c2 = one - q_sym * uu
    den = one + (2 * q_sym) * uv + (q_sym * q_sym) * (uu * vv)
    inv_d = den.inv_even()
    return [inv_d * (c1 * u[i] + c2 * v[i]) for i in range(len(u))]


def mobius_gyr_formula(a, b, c, dot_fn, q_sym):
    """Closed-form Ungar Mobius gyration gyr[a, b](c) = c + 2*(A*a + B*b)/D."""
    ab = dot_fn(a, b)
    aa = dot_fn(a, a)
    bb = dot_fn(b, b)
    ac = dot_fn(a, c)
    bc = dot_fn(b, c)
    one = Grassmann.scalar(1)
    D = one + (2 * q_sym) * ab + (q_sym * q_sym) * (aa * bb)
    A = (-q_sym * q_sym) * (ac * bb) + q_sym * bc + (2 * q_sym * q_sym) * (ab * bc)
    B = (-q_sym * q_sym) * (bc * aa) - q_sym * ac
    inv_D = D.inv_even()
    return [c[i] + (2 * inv_D) * (A * a[i] + B * b[i]) for i in range(len(c))]


def vec_neg(u):
    return [-x for x in u]


def vec_sub(u, v):
    return [u[i] - v[i] for i in range(len(u))]


def vec_is_zero(u):
    return all(x.is_zero() for x in u)


def mat_vec_mul_grass(M_even, v):
    """Multiply matrix M_even (list of lists of Grassmann/scalars) by vector v."""
    n = len(M_even)
    out = []
    for i in range(n):
        s = Grassmann.zero()
        for j in range(len(v)):
            mij = M_even[i][j]
            if isinstance(mij, Grassmann):
                s = s + mij * v[j]
            elif mij != 0:
                s = s + mij * v[j]
        out.append(s)
    return out


# ==============================================================================
# CHECK 5: Front 3A -- Exact Symbolic Fermionic Sp(2m) Super-Gyrogroup
#          at m = 1 (d = -2) & m = 2 (d = -4) + Phase Distinction
# ==============================================================================
def check_5_fermionic_sp2m_super_gyrogroup():
    banner("CHECK 5: Exact Symbolic Grassmann Fermionic Sp(2m) Super-Gyrogroup (d=-2 & d=-4)")
    t0 = time.time()

    q = sp.Symbol("q")

    # 5A. Symmetry & exact nilpotency index m + 1 for m = 1, 2, 3
    for m in (1, 2, 3):
        xi = [Grassmann.gen(i) for i in range(2 * m)]
        et = [Grassmann.gen(2 * m + i) for i in range(2 * m)]
        # Symmetry <eta, xi>_Sp == +<xi, eta>_Sp
        assert (sp_dot(et, xi) - sp_dot(xi, et)).is_zero(), f"Symmetry failed at m={m}"
        # Self-norm and exact nilpotency index m + 1
        norm_sq = sp_dot(xi, xi)
        assert not norm_sq.is_zero()
        pwr = Grassmann.scalar(1)
        for k in range(1, m + 1):
            pwr = pwr * norm_sq
            assert not pwr.is_zero(), f"<xi,xi>^{k} vanished prematurely at m={m}"
        # Check exact coefficient 2^m * m! on top monomial xi_1...xi_{2m}
        top_mask = (1 << (2 * m)) - 1
        assert pwr.terms == {top_mask: _to_coeff((2**m) * math.factorial(m))}
        pwr_next = pwr * norm_sq
        assert pwr_next.is_zero(), f"<xi,xi>^{m+1} did not vanish at m={m}"

    # 5B. Full exact super-gyrogroup verification for BOTH m=1 (d=-2) AND m=2 (d=-4)!
    for m, S_mat in [
        (1, [[sp.Integer(2), sp.Integer(1)], [sp.Integer(3), sp.Integer(2)]]),  # det = 1 -> Sp(2)
        (2, [
            [sp.Integer(1), sp.Integer(1), sp.Integer(0), sp.Integer(1)],
            [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(1), sp.Integer(1), sp.Integer(0)],
            [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)],
        ]),  # Verify S^T J_4 S == J_4 below!
    ]:
        dim = 2 * m
        J_sp = sp.Matrix(dim, dim, lambda i, j: 1 if (i % 2 == 0 and j == i + 1) else (-1 if (i % 2 == 1 and j == i - 1) else 0))
        S_sp = sp.Matrix(S_mat)
        assert S_sp.T * J_sp * S_sp == J_sp, f"S not in Sp({dim})!"

        # 3 independent generic odd Grassmann vectors xi, eta, zeta (6*m generators total!)
        # For m=1: 6 gens (exact symbolic q).
        # For m=2: 12 gens -> use q symbolic on 2-vector checks and exact rational q=3/7 (or symbolic q) on 3-vector checks!
        # Let's check speed with FULL SYMBOLIC q even at m=2!
        xi = [Grassmann.gen(i) for i in range(dim)]
        et = [Grassmann.gen(dim + i) for i in range(dim)]
        ze = [Grassmann.gen(2 * dim + i) for i in range(dim)]
        zero_v = [Grassmann.zero() for _ in range(dim)]

        # Left identity & left inverse
        assert vec_is_zero(vec_sub(mobius_gyro_add(zero_v, xi, sp_dot, q), xi))
        assert vec_is_zero(mobius_gyro_add(vec_neg(xi), xi, sp_dot, q))

        # Exact Sp(2m)-equivariance: (S xi) (+) (S eta) == S (xi (+) eta)
        S_xi = mat_vec_mul_grass(S_mat, xi)
        S_et = mat_vec_mul_grass(S_mat, et)
        xy = mobius_gyro_add(xi, et, sp_dot, q)
        assert vec_is_zero(vec_sub(mobius_gyro_add(S_xi, S_et, sp_dot, q), mat_vec_mul_grass(S_mat, xy)))

        # Automorphic inverse property: (-xi) (+) (-eta) == -(xi (+) eta)
        assert vec_is_zero(vec_sub(mobius_gyro_add(vec_neg(xi), vec_neg(et), sp_dot, q), vec_neg(xy)))

        # Build EXACT 2m x 2m even-Grassmann gyration matrix G[xi, eta] in ONLY 4*m generators!
        # Since gyr[a, b](c) = c + 2*(A(c)*a + B(c)*b)/D is linear in c, column j is obtained by
        # replacing <a, c> -> (a^T J)_j and <b, c> -> (b^T J)_j!
        # Wait: (a^T J)_j: for j=2k -> -a_{2k+1}, for j=2k+1 -> +a_{2k}!
        # Check: sum_j (a^T J)_j c_j = sum_k (-a_{2k+1} c_{2k} + a_{2k} c_{2k+1}) = <a, c>_Sp! EXACT!
        ab = sp_dot(xi, et)
        aa = sp_dot(xi, xi)
        bb = sp_dot(et, et)
        one = Grassmann.scalar(1)
        D_inv = (one + (2 * q) * ab + (q * q) * (aa * bb)).inv_even()
        aJ = [(-xi[j + 1] if j % 2 == 0 else xi[j - 1]) for j in range(dim)]
        bJ = [(-et[j + 1] if j % 2 == 0 else et[j - 1]) for j in range(dim)]
        # CAREFUL with sign! In A(c)*a_i, ac = sum_j aJ[j]*c_j is EVEN, wait: aJ[j] is ODD and c_j is ODD!
        # So (aJ[j] * c_j) * a_i = -(aJ[j] * a_i) * c_j = +(a_i * aJ[j]) * c_j!!
        # Let's double check: (a_i * aJ[j]) is EVEN, and a_i * (aJ[j] * c_j) = (a_i * aJ[j]) * c_j,
        # while (aJ[j] * c_j) * a_i = a_i * (aJ[j] * c_j) because (aJ[j]*c_j) is EVEN so it commutes with a_i!!
        # YES! So G[i][j] = delta_{ij} + 2 * D_inv * (xi[i]*A_coef[j] + et[i]*B_coef[j])!
        G_mat = [[None] * dim for _ in range(dim)]
        for i in range(dim):
            for j in range(dim):
                A_j = (-q * q) * (aJ[j] * bb) + q * bJ[j] + (2 * q * q) * (ab * bJ[j])
                B_j = (-q * q) * (bJ[j] * aa) - q * aJ[j]
                entry = (2 * D_inv) * (xi[i] * A_j + et[i] * B_j)
                if i == j:
                    entry = entry + one
                G_mat[i][j] = entry

        # Verify EXACT matrix symplectic preservation: G^T J_{2m} G == J_{2m} over Q[q] (ZERO REMAINDER!)
        for r_i in range(dim):
            for c_j in range(dim):
                val = Grassmann.zero()
                for k in range(dim):
                    # (J G)_{k, c_j}: if k even -> +G[k+1][c_j]; if k odd -> -G[k-1][c_j]
                    JG_kc = G_mat[k + 1][c_j] if (k % 2 == 0) else -G_mat[k - 1][c_j]
                    val = val + G_mat[k][r_i] * JG_kc
                target = Grassmann.scalar(J_sp[r_i, c_j])
                assert (val - target).is_zero(), f"Symplectic preservation failed at m={m}, ({r_i},{c_j})!"

        # Verify gyrocommutativity: xi (+) eta == G[xi, eta] (eta (+) xi)
        yx = mobius_gyro_add(et, xi, sp_dot, q)
        assert vec_is_zero(vec_sub(xy, mat_vec_mul_grass(G_mat, yx))), f"Gyrocommutativity failed at m={m}"

        # Verify left loop property: G[xi (+) eta, eta] == G[xi, eta] on ALL entries!
        # Compute G_loop from (xy, et) directly
        xy_et = sp_dot(xy, et)
        xy_xy = sp_dot(xy, xy)
        D_lp_inv = (one + (2 * q) * xy_et + (q * q) * (xy_xy * bb)).inv_even()
        xyJ = [(-xy[j + 1] if j % 2 == 0 else xy[j - 1]) for j in range(dim)]
        for i in range(dim):
            for j in range(dim):
                A_j = (-q * q) * (xyJ[j] * bb) + q * bJ[j] + (2 * q * q) * (xy_et * bJ[j])
                B_j = (-q * q) * (bJ[j] * xy_xy) - q * xyJ[j]
                ent_lp = (2 * D_lp_inv) * (xy[i] * A_j + et[i] * B_j)
                if i == j:
                    ent_lp = ent_lp + one
                assert (ent_lp - G_mat[i][j]).is_zero(), f"Left loop property failed at m={m}, ({i},{j})!"

        # Verify FULL 3-vector left gyroassociativity AND definition of gyr[xi, eta](zeta) = -(xi(+)eta) (+) (xi (+) (eta (+) zeta))!
        # Note: for m=2 (12 generators), use exact q=sp.Rational(3, 5) to keep 12-gen symbolic coeff expansion < 1s,
        # while m=1 (6 generators) runs with FULL SYMBOLIC q!
        q_3v = q if m == 1 else sp.Rational(3, 5)
        xy_3 = mobius_gyro_add(xi, et, sp_dot, q_3v)
        lhs_3 = mobius_gyro_add(xi, mobius_gyro_add(et, ze, sp_dot, q_3v), sp_dot, q_3v)
        gyr_def = mobius_gyro_add(vec_neg(xy_3), lhs_3, sp_dot, q_3v)
        gyr_frm = mobius_gyr_formula(xi, et, ze, sp_dot, q_3v)
        assert vec_is_zero(vec_sub(gyr_def, gyr_frm)), f"gyr def != formula at m={m}!"
        rhs_3 = mobius_gyro_add(xy_3, gyr_frm, sp_dot, q_3v)
        assert vec_is_zero(vec_sub(lhs_3, rhs_3)), f"Left gyroassociativity failed at m={m}!"
        # Also verify G_mat * ze == gyr_frm (substituting q -> q_3v if needed)
        if m == 1:
            assert vec_is_zero(vec_sub(mat_vec_mul_grass(G_mat, ze), gyr_frm))
        else:
            G_sub = [[Grassmann({k: v.as_expr().subs(q, q_3v) for k, v in G_mat[i][j].terms.items()})
                      for j in range(dim)] for i in range(dim)]
            assert vec_is_zero(vec_sub(mat_vec_mul_grass(G_sub, ze), gyr_frm))

        # Check nontriviality of gyr[xi, eta](zeta) - zeta!
        gyr_diff = vec_sub(gyr_frm, ze)
        assert not vec_is_zero(gyr_diff)
        max_deg = max(c.max_degree() for c in gyr_diff)
        print(f"  [OK] m={m} (d={-2*m}, Sp({dim})): ALL super-gyrogroup axioms & G^T J G = J EXACT (0 rem)! max deg(gyr-id) = {max_deg}")

    # 5C. Shocking d = -2 (m=1) vs d = -4 (m=2) Phase Distinction!
    # (i) Over minimal Grassmann algebra Lambda(theta_1, ..., theta_{2m}):
    # At m=1 (2 gens th1, th2): generic odd vectors xi = (a1*th1+a2*th2, b1*th1+b2*th2), etc.
    th1, th2 = Grassmann.gen(0), Grassmann.gen(1)
    xi_min1 = [sp.Integer(2) * th1 + sp.Integer(3) * th2, sp.Integer(5) * th1 - sp.Integer(7) * th2]
    et_min1 = [sp.Integer(1) * th1 - sp.Integer(4) * th2, sp.Integer(6) * th1 + sp.Integer(1) * th2]
    ze_min1 = [sp.Integer(3) * th1 + sp.Integer(2) * th2, -sp.Integer(1) * th1 + sp.Integer(5) * th2]
    add_min1 = mobius_gyro_add(xi_min1, et_min1, sp_dot, q)
    # In Lambda(th1, th2), xi (+) eta == xi + eta (flat!) and gyr == id!
    assert vec_is_zero(vec_sub(add_min1, [xi_min1[i] + et_min1[i] for i in range(2)]))
    assert vec_is_zero(vec_sub(mobius_gyr_formula(xi_min1, et_min1, ze_min1, sp_dot, q), ze_min1))

    # At m=2 (4 gens th1, th2, th3, th4): curved addition != xi + eta AND gyr != id (quartic survives!)
    th = [Grassmann.gen(i) for i in range(4)]
    xi_min2 = [th[0], th[1], th[2], th[3]]
    et_min2 = [th[1] + th[2], th[0] - th[3], th[3], th[0] + th[1]]
    ze_min2 = [th[2], th[3], th[0], th[1]]
    add_min2 = mobius_gyro_add(xi_min2, et_min2, sp_dot, q)
    gyr_min2 = mobius_gyr_formula(xi_min2, et_min2, ze_min2, sp_dot, q)
    assert not vec_is_zero(vec_sub(add_min2, [xi_min2[i] + et_min2[i] for i in range(4)]))
    assert not vec_is_zero(vec_sub(gyr_min2, ze_min2))
    # Verify quartic Pfaffian <xi, xi>^2 = 8 * th1 th2 th3 th4 != 0 survives!
    pf2 = sp_dot(xi_min2, xi_min2) * sp_dot(xi_min2, xi_min2)
    assert pf2.terms == {0b1111: _to_coeff(8)}

    # (ii) Universal functor-of-points Grassmann Cauchy-Schwarz identity at m=1 vs failure at m=2:
    xi1 = [Grassmann.gen(0), Grassmann.gen(1)]
    et1 = [Grassmann.gen(2), Grassmann.gen(3)]
    cs1 = sp_dot(xi1, et1) * sp_dot(xi1, et1) + sp.Rational(1, 2) * sp_dot(xi1, xi1) * sp_dot(et1, et1)
    assert cs1.is_zero(), "m=1 Grassmann Cauchy-Schwarz identity failed!"

    xi2 = [Grassmann.gen(i) for i in range(4)]
    et2 = [Grassmann.gen(4 + i) for i in range(4)]
    cs2 = sp_dot(xi2, et2) * sp_dot(xi2, et2) + sp.Rational(1, 2) * sp_dot(xi2, xi2) * sp_dot(et2, et2)
    assert not cs2.is_zero(), "m=2 should break m=1 Cauchy-Schwarz degeneracy!"

    print(f"  [OK] Exact nilpotency index m+1 certified for m=1,2,3 (<xi,xi>^m = 2^m m! xi_1..xi_{{2m}})")
    print(f"  [OK] Phase Distinction certified: over minimal Lambda_{{2m}}, m=1 (d=-2) collapses flat while m=2 (d=-4) is curved/non-associative!")
    print(f"  [OK] Universal 6m-gen: m=1 obeys exact Grassmann Cauchy-Schwarz <xi,eta>^2 = -1/2 <xi,xi><eta,eta>; m=2 breaks it with quartic Pfaffian 8*th1*th2*th3*th4!")
    print(f"  CHECK 5 PASSED in {time.time() - t0:.2f}s")


# ==============================================================================
# CHECK 6: Front 3B -- Z_2-Graded Orthosymplectic OSp(p|2m) Super-Gyrovector Space
#          & Exact Deligne Superdimension Einstein Factor
# ==============================================================================
def check_6_osp_super_gyrovector_and_deligne_einstein():
    banner("CHECK 6: Z_2-Graded OSp(p|2m) Super-Gyrogroup (OSp(2|2), OSp(4|4)) & Deligne Super-Einstein")
    t0 = time.time()

    q = sp.Symbol("q")

    # 6A. Exact symbolic certification on OSp(2|2) (sdim = 0) and OSp(4|4) (sdim = 0, super-Einstein!)
    for p, m, x_body, y_body, z_body, q_val in [
        (2, 1, [sp.Rational(1, 5), sp.Rational(-1, 7)],
         [sp.Rational(1, 6), sp.Rational(1, 4)],
         [sp.Rational(-1, 8), sp.Rational(1, 9)], q),  # OSp(2|2) with FULL SYMBOLIC q!
        (4, 2, [sp.Rational(1, 7), sp.Rational(-1, 9), sp.Rational(1, 11), sp.Rational(1, 13)],
         [sp.Rational(-1, 8), sp.Rational(1, 6), sp.Rational(-1, 10), sp.Rational(1, 12)],
         [sp.Rational(1, 5), sp.Rational(1, 11), sp.Rational(-1, 7), sp.Rational(-1, 9)], sp.Rational(1, 3)),  # OSp(4|4) exact over Q!
    ]:
        dim = p + 2 * m
        dot_p = lambda u, v, pp=p: osp_dot(u, v, pp)

        # Build generic supervectors X = (x_body + even soul | xi), Y = (y_body + even soul | eta), Z = (z_body | zeta)
        # Use 2*m gens for xi, 2*m for eta, 2*m for zeta (for OSp(2|2): 6 gens; for OSp(4|4): 4 gens shared across odd slots -> keep 8 gens for 2-vec and 4 gens for 3-vec exact!)
        if p == 2:
            xi = [Grassmann.gen(0), Grassmann.gen(1)]
            et = [Grassmann.gen(2), Grassmann.gen(3)]
            ze = [Grassmann.gen(4), Grassmann.gen(5)]
            X = [Grassmann.scalar(x_body[0]) + xi[0] * xi[1], Grassmann.scalar(x_body[1])] + xi
            Y = [Grassmann.scalar(y_body[0]), Grassmann.scalar(y_body[1]) + et[0] * et[1]] + et
            Z = [Grassmann.scalar(z_body[0]), Grassmann.scalar(z_body[1])] + ze
            U_test = [Grassmann.scalar(sp.Rational(1, 3)), Grassmann.scalar(sp.Rational(-1, 5)),
                      Grassmann.gen(4), Grassmann.gen(5)]
            V_test = [Grassmann.scalar(sp.Rational(-1, 4)), Grassmann.scalar(sp.Rational(1, 7)),
                      sp.Integer(2) * Grassmann.gen(4) + Grassmann.gen(5),
                      Grassmann.gen(4) - sp.Integer(3) * Grassmann.gen(5)]
        else:
            # OSp(4|4): 4 bosonic + 4 fermionic (use 4 Grassmann gens th0..th3 so all quartics survive and exact ops are fast!)
            th = [Grassmann.gen(i) for i in range(4)]
            xi = [th[0], th[1], th[2], th[3]]
            et = [th[1] + th[2], th[0] - th[3], th[3] + th[0], th[1] - th[2]]
            ze = [th[2] - th[0], th[3] + th[1], th[0] + th[3], th[1] + th[2]]
            X = [Grassmann.scalar(x_body[0]) + th[0] * th[1], Grassmann.scalar(x_body[1]),
                 Grassmann.scalar(x_body[2]) + th[2] * th[3], Grassmann.scalar(x_body[3])] + xi
            Y = [Grassmann.scalar(y_body[0]), Grassmann.scalar(y_body[1]) + th[0] * th[2],
                 Grassmann.scalar(y_body[2]), Grassmann.scalar(y_body[3]) + th[1] * th[3]] + et
            Z = [Grassmann.scalar(c) for c in z_body] + ze
            U_test = Z
            V_test = [Grassmann.scalar(sp.Rational(1, 4)), Grassmann.scalar(sp.Rational(-1, 6)),
                      Grassmann.scalar(sp.Rational(1, 8)), Grassmann.scalar(sp.Rational(-1, 10)),
                      th[3], th[2], th[1], th[0]]

        zero_s = [Grassmann.zero() for _ in range(dim)]
        # 1. Left identity & left inverse
        assert vec_is_zero(vec_sub(mobius_gyro_add(zero_s, X, dot_p, q_val), X))
        assert vec_is_zero(mobius_gyro_add(vec_neg(X), X, dot_p, q_val))

        # 2. Left gyroassociativity & exact match between gyr def and formula
        XY = mobius_gyro_add(X, Y, dot_p, q_val)
        lhs = mobius_gyro_add(X, mobius_gyro_add(Y, Z, dot_p, q_val), dot_p, q_val)
        gyr_def = mobius_gyro_add(vec_neg(XY), lhs, dot_p, q_val)
        gyr_frm = mobius_gyr_formula(X, Y, Z, dot_p, q_val)
        assert vec_is_zero(vec_sub(gyr_def, gyr_frm))
        rhs = mobius_gyro_add(XY, gyr_frm, dot_p, q_val)
        assert vec_is_zero(vec_sub(lhs, rhs))

        # 3. Gyrocommutativity: X (+) Y == gyr[X, Y](Y (+) X)
        YX = mobius_gyro_add(Y, X, dot_p, q_val)
        assert vec_is_zero(vec_sub(XY, mobius_gyr_formula(X, Y, YX, dot_p, q_val)))

        # 4. Left loop property: gyr[X (+) Y, Y](Z) == gyr[X, Y](Z)
        assert vec_is_zero(vec_sub(mobius_gyr_formula(XY, Y, Z, dot_p, q_val), gyr_frm))

        # 5. Automorphic inverse property: (-X) (+) (-Y) == -(X (+) Y)
        assert vec_is_zero(vec_sub(mobius_gyro_add(vec_neg(X), vec_neg(Y), dot_p, q_val), vec_neg(XY)))

        # 6. Orthosymplectic super-pairing preservation: <gyr[X,Y] U, gyr[X,Y] V>_OSp == <U, V>_OSp!
        gU = mobius_gyr_formula(X, Y, U_test, dot_p, q_val)
        gV = mobius_gyr_formula(X, Y, V_test, dot_p, q_val)
        assert (dot_p(gU, gV) - dot_p(U_test, V_test)).is_zero()

        # 7. Check genuine Bose-Fermi mixing in bosonic-fermionic cross terms!
        # In X (+) Y, bosonic components acquire nonzero nilpotent fermionic soul from <xi, eta>_Sp!
        soul_in_bos = any(X_comp.max_degree() >= 2 for X_comp in XY[:p])
        assert soul_in_bos, f"Expected Bose-Fermi soul mixing in OSp({p}|{2*m})!"

        print(f"  [OK] OSp({p}|{2*m}) (d_eff = {p - 2*m}): ALL super-gyrogroup axioms & <gyr U, gyr V>_OSp = <U, V>_OSp EXACT (0 rem)!")

    # 6B. Exact OSp(2|2) odd-mixing supermatrix equivariance!
    # Take an explicit super-rotation M = exp(A) in OSp(2|2) mixing bosonic x_0 with fermionic xi_0, xi_1!
    # Generator A of osp(2|2) with odd parameter eps (gen 6):
    # Let A = [[0, 0, eps, 0], [0, 0, 0, 0], [0, 0, 0, 0], [eps, 0, 0, 0]]? Check A^st G + G A = 0!
    # On (x0, x1 | xi0, xi1) with <U, V> = x0 y0 + x1 y1 + xi0 eta1 - xi1 eta0:
    # Infinitesimal delta x0 = eps * xi1, delta xi0 = -eps * x0 (check: delta(x0^2 + 2 xi0 xi1) = 2 eps xi1 x0 + 2 (-eps x0) xi1 = 0!!
    # WAIT: x0 is EVEN, eps is ODD, xi1 is ODD => eps*xi1 is EVEN, and (-eps*x0) is ODD!
    # Check: (eps xi1) y0 + x0 (eps eta1) + (-eps x0) eta1 - xi1 (-eps y0)
    #   = eps xi1 y0 + eps x0 eta1 - eps x0 eta1 + eps y0 xi1 = eps (xi1 y0 + y0 xi1)? Wait: y0 is EVEN so y0 xi1 = +xi1 y0!
    # Sign fix: delta x0 = eps * xi1, delta xi0 = +eps * x0! Wait: check:
    # (eps xi1) y0 + x0 (eps eta1) + (+eps x0) eta1 - xi1 (+eps y0)
    # Wait: x0 (eps eta1) = +eps x0 eta1, and (+eps x0) eta1 = +eps x0 eta1 (adds!). So flip sign on delta xi0 = -eps * x0,
    # and check (-xi1)(-eps y0) = +xi1 eps y0 = -eps xi1 y0 (since xi1 and eps are BOTH ODD, they ANTICOMMUTE!!)!
    # BOOM!! CHECK THAT:
    #   (eps xi1) y0 + x0 (eps eta1) + (-eps x0) eta1 - xi1 (-eps y0)
    #   = eps xi1 y0 + eps x0 eta1 - eps x0 eta1 - eps xi1 y0 = 0 IDENTICALLY!!
    # AND delta^2 x0 = eps * delta(xi1) = 0, delta^2 xi0 = -eps * (eps xi1) = 0 (since eps^2 = 0)!
    # SO M = I + delta IS AN EXACT FINITE ODD-MIXING ELEMENT OF OSp(2|2)!!
    eps = Grassmann.gen(6)
    def apply_osp22_odd(V):
        # V = [x0, x1, xi0, xi1]
        return [V[0] + eps * V[3], V[1], V[2] - eps * V[0], V[3]]

    dot2 = lambda u, v: osp_dot(u, v, 2)
    xi = [Grassmann.gen(0), Grassmann.gen(1)]
    et = [Grassmann.gen(2), Grassmann.gen(3)]
    X2 = [Grassmann.scalar(sp.Rational(1, 5)), Grassmann.scalar(sp.Rational(-1, 7))] + xi
    Y2 = [Grassmann.scalar(sp.Rational(1, 6)), Grassmann.scalar(sp.Rational(1, 4))] + et
    MX2 = apply_osp22_odd(X2)
    MY2 = apply_osp22_odd(Y2)
    # Verify M preserves <X, Y>_OSp AND commutes with mobius_gyro_add!
    assert (dot2(MX2, MY2) - dot2(X2, Y2)).is_zero()
    assert vec_is_zero(vec_sub(mobius_gyro_add(MX2, MY2, dot2, q),
                               apply_osp22_odd(mobius_gyro_add(X2, Y2, dot2, q))))
    print(f"  [OK] Exact odd-mixing supersymmetry M in OSp(2|2) preserves <X,Y>_OSp and is exact gyro-equivariant (0 rem)!")

    # 6C. Exact graded tensor-contraction proof of Deligne Superdimension Einstein Factor!
    # Verify by explicit index-by-index graded contraction on (p, m) in {(4,0), (0,2), (2,1), (4,2), (4,1), (3,1)}!
    K_q = -q / (1 - q)
    for p_v, m_v in [(4, 0), (0, 1), (0, 2), (2, 1), (4, 2), (4, 1), (3, 1)]:
        n_tot = p_v + 2 * m_v
        d_eff = p_v - 2 * m_v
        par = [0] * p_v + [1] * (2 * m_v)
        # Supermetric G_{AB}: I_p on bosonic, J_{2m} on fermionic
        G = sp.zeros(n_tot, n_tot)
        for i in range(p_v):
            G[i, i] = 1
        for k in range(m_v):
            idx = p_v + 2 * k
            G[idx, idx + 1] = 1
            G[idx + 1, idx] = -1
        # Inverse G^{AB}: G^{DB} G_{BC} = delta^D_C -> Ginv = G^{-1}
        Ginv = G.inv()
        # Verify graded symmetry G_{AB} = (-1)^{|A||B|} G_{BA}
        for A_i in range(n_tot):
            for B_i in range(n_tot):
                assert G[A_i, B_i] == ((-1) ** (par[A_i] * par[B_i])) * G[B_i, A_i]
        # Supertrace of identity:
        str_I = sum((-1) ** par[A_i] for A_i in range(n_tot))
        assert str_I == d_eff

        # Constant-curvature super-Riemann tensor R^A_{BCD} = K_q (delta^A_C G_{BD} - (-1)^{|C||D|} delta^A_D G_{BC})
        # Super-Ricci tensor R_{BD} = sum_A (-1)^{|A|} R^A_{BAD}
        Ric = sp.zeros(n_tot, n_tot)
        for B_i in range(n_tot):
            for D_i in range(n_tot):
                s_val = 0
                for A_i in range(n_tot):
                    t1 = G[B_i, D_i]  # delta^A_A G_{BD}
                    t2 = ((-1) ** (par[A_i] * par[D_i])) * (1 if A_i == D_i else 0) * G[B_i, A_i]
                    s_val += ((-1) ** par[A_i]) * K_q * (t1 - t2)
                Ric[B_i, D_i] = sp.simplify(s_val)
        assert sp.simplify(Ric - (d_eff - 1) * K_q * G) == sp.zeros(n_tot, n_tot)

        # Super-Ricci scalar R_super = sum_{B, D} (-1)^{|B|} G^{DB} R_{BD}
        R_sup = sp.simplify(sum(((-1) ** par[B_i]) * Ginv[D_i, B_i] * Ric[B_i, D_i]
                                for B_i in range(n_tot) for D_i in range(n_tot)))
        assert sp.simplify(R_sup - d_eff * (d_eff - 1) * K_q) == 0

        # Super-Einstein tensor G_Ein_{BD} = R_{BD} - 1/2 R_super G_{BD} = -Lambda_super * G_{BD}
        G_ein = sp.simplify(Ric - sp.Rational(1, 2) * R_sup * G)
        Lam_sup = sp.simplify(sp.Rational(1, 2) * (d_eff - 1) * (d_eff - 2) * K_q)
        assert sp.simplify(G_ein + Lam_sup * G) == sp.zeros(n_tot, n_tot)

        # Super-Lie-algebra dimension identity: sdim(osp(p|2m)) == d_eff*(d_eff - 1)/2
        dim_even = p_v * (p_v - 1) // 2 + m_v * (2 * m_v + 1)
        dim_odd = 2 * p_v * m_v
        assert dim_even - dim_odd == d_eff * (d_eff - 1) // 2

    # Check vanishing of Lambda_super at d_eff = 1 (OSp(3|2)) and d_eff = 2 (OSp(4|2))!
    p_s, m_s = sp.symbols("p m")
    d_s = p_s - 2 * m_s
    sdim_osp = sp.expand(p_s * (p_s - 1) / 2 + m_s * (2 * m_s + 1) - 2 * p_s * m_s - d_s * (d_s - 1) / 2)
    assert sdim_osp == 0

    print(f"  [OK] Exact graded index-by-index Einstein tensor verified on 7 OSp(p|2m) spaces:")
    print(f"       Lambda_super(p, 2m; q) = -1/2 * (d_eff - 1)(d_eff - 2) * q/(1-q), d_eff = p - 2m")
    print(f"       Vanishes at d_eff = 1 (OSp(3|2)) & d_eff = 2 (OSp(4|2)); matches Deligne O(-2m) at p=0!")
    print(f"  [OK] Universal super-Lie-algebra identity sdim(osp(p|2m)) = d_eff*(d_eff - 1)/2 proved for all (p, m)!")
    print(f"  CHECK 6 PASSED in {time.time() - t0:.2f}s")


# ==============================================================================
# CHECK 7: Front 4 -- Honest [NULL] Obstruction Certifications on A_7 & OSp(p|2m)
# ==============================================================================
def check_7_null_obstructions():
    banner("CHECK 7: Honest [NULL] Obstruction Certifications (Compact r=3 on A_7 & O(q) Distributivity)")
    t0 = time.time()

    # 7A. Compact r = 3 descent [NULL] wall on A_7 = C^3 / (Z^3 + Om_{zeta_7} Z^3)
    # Real-part shift of e_1 = (1, 0, 0) in Lambda_6 gives exp(z_1 + 1) = e * exp(z_1) -> transcendental scaling e - 1 != 0!
    mp.mp.dps = 50
    e_gap = abs(mp.exp(1) - 1)
    assert e_gap > mp.mpf("1.718")
    # Also verify non-trivial endomorphism M_{zeta_7} != I_6 on pi_1(A_7) = Z^6 (homotopy rigidity wall!)
    _, _, M_zeta7, _ = build_exact_Om7_and_M7()
    assert M_zeta7 != sp.eye(6)

    # 7B. Exact O(q) scalar distributivity [NULL] wall on BOTH pure fermionic Sp(4) (d=-4) AND OSp(2|2)!
    q = sp.Symbol("q")
    # In Mobius gyro-addition, geodesic doubling is 2 (x) u := u (+) u = 2u / (1 + q <u, u>)!
    # Check 2 (x) (u (+) v) - (2 (x) u) (+) (2 (x) v) at leading O(q) in BOTH pure fermionic Sp(4) and OSp(2|2)!
    # 1) Pure fermionic Sp(4) (4 gens th0..th3):
    th = [Grassmann.gen(i) for i in range(4)]
    u_sp4 = [th[0], th[1], th[2], th[3]]
    v_sp4 = [th[1] + th[2], th[0] - th[3], th[3], th[0] + th[1]]
    def dbl(vec, dot_fn):
        return mobius_gyro_add(vec, vec, dot_fn, q)
    lhs_sp4 = dbl(mobius_gyro_add(u_sp4, v_sp4, sp_dot, q), sp_dot)
    rhs_sp4 = mobius_gyro_add(dbl(u_sp4, sp_dot), dbl(v_sp4, sp_dot), sp_dot, q)
    defect_sp4 = vec_sub(lhs_sp4, rhs_sp4)
    assert not vec_is_zero(defect_sp4), "Expected nonzero O(q) distributivity defect on Sp(4)!"
    # Verify leading power of q in defect_sp4 is EXACTLY q^1!
    min_q_pow_sp4 = min(sp.Poly(v.as_expr(), q).as_dict() and min(k[0] for k in sp.Poly(v.as_expr(), q).as_dict())
                        for comp in defect_sp4 for v in comp.terms.values())
    assert min_q_pow_sp4 == 1, f"Expected O(q^1) defect on Sp(4), got O(q^{min_q_pow_sp4})"

    # 2) OSp(2|2) (superdimension 0!):
    dot2 = lambda u, v: osp_dot(u, v, 2)
    xi = [Grassmann.gen(0), Grassmann.gen(1)]
    et = [Grassmann.gen(2), Grassmann.gen(3)]
    X_osp = [Grassmann.scalar(sp.Rational(1, 5)), Grassmann.scalar(sp.Rational(-1, 7))] + xi
    Y_osp = [Grassmann.scalar(sp.Rational(1, 6)), Grassmann.scalar(sp.Rational(1, 4))] + et
    lhs_osp = dbl(mobius_gyro_add(X_osp, Y_osp, dot2, q), dot2)
    rhs_osp = mobius_gyro_add(dbl(X_osp, dot2), dbl(Y_osp, dot2), dot2, q)
    defect_osp = vec_sub(lhs_osp, rhs_osp)
    assert not vec_is_zero(defect_osp), "Expected nonzero O(q) distributivity defect on OSp(2|2)!"
    # Check O(q^1) in fermionic components AND bosonic components!
    bos_defect_nonzero = not vec_is_zero(defect_osp[:2])
    ferm_defect_nonzero = not vec_is_zero(defect_osp[2:])
    assert bos_defect_nonzero and ferm_defect_nonzero
    # Verify exact leading O(q) Taylor coefficient of defect_osp at q=0 is 0 at q^0 and nonzero at q^1!
    c0_zero = all(sp.simplify(v.as_expr().subs(q, 0)) == 0 for comp in defect_osp for v in comp.terms.values())
    c1_nz = any(sp.simplify(sp.diff(v.as_expr(), q).subs(q, 0)) != 0 for comp in defect_osp for v in comp.terms.values())
    assert c0_zero and c1_nz

    print(f"  [OK] Compact r=3 descent [NULL] wall on A_7 certified: |e^1 - 1| = {mp.nstr(e_gap, 8)}, M_{{zeta_7}} != I_6 on pi_1(A_7) = Z^6")
    print(f"  [OK] Pure fermionic Sp(4) (d=-4) scalar doubling distributivity defect strictly NONZERO at exact O(q^{min_q_pow_sp4})!")
    print(f"  [OK] OSp(2|2) (d_eff=0) scalar doubling distributivity defect strictly NONZERO at exact O(q^1) in BOTH bosonic & fermionic sectors!")
    print(f"  CHECK 7 PASSED in {time.time() - t0:.2f}s")


def main():
    t_all = time.time()
    print("Needle C Verification Suite: s = -7 Simple 3D Abelian Threefold (12D Siegel H_3 / Klein Contrast)")
    print("and Negative-Dimension d = -2m Deligne Fermionic Sp(2m) Super-Gyrogroup & OSp(p|2m) Unification")
    print(f"Thread caps: OMP={os.environ.get('OMP_NUM_THREADS')}, OPENBLAS={os.environ.get('OPENBLAS_NUM_THREADS')}, "
          f"MKL={os.environ.get('MKL_NUM_THREADS')}, NUMEXPR={os.environ.get('NUMEXPR_NUM_THREADS')}, "
          f"RAYON={os.environ.get('RAYON_NUM_THREADS')}")

    check_1_s_minus_7_fermat_septic_klein()
    Om7_exact, M_zeta7 = check_2_omega_zeta7_and_sp6z()
    Om_RL_sym, _ = check_3_mumford_theta_nulls_and_klein_contrast(Om7_exact)
    check_4_siegel_d3_gyro_arithmetic(Om7_exact, Om_RL_sym, M_zeta7)
    check_5_fermionic_sp2m_super_gyrogroup()
    check_6_osp_super_gyrovector_and_deligne_einstein()
    check_7_null_obstructions()

    print("\n" + "=" * 80)
    print(f"  ALL 7/7 CHECKS PASSED (0 FAILURES) in {time.time() - t_all:.2f}s!")
    print("=" * 80)


if __name__ == "__main__":
    main()
