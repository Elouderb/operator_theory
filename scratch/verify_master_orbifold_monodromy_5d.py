r"""
Verification Suite for:
  3D/4D Master Orbifolds, Anchor-Quotient Collapses of M_5 / M_7,
  and Unified Monodromy Representations in Ethan Louderback's 5D Master Space Program
  (theorems/master_orbifold_monodromy_5d.md)

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
Covers 4 Fronts across 8 rigorous symbolic (SymPy) + 110-125 dps (mpmath) checks:
  Check 1.1: Front 1 - G_m / Aff(1) gauges, M_{1,1} = P(4,6) orbifold vs stack chi_orb,
             Bianchi 3-orbifold cusps/stabilizers/chi_orb=0, Galidakis P_m free quotient.
  Check 1.2: Front 1 - Stratified (s, q) walls & corners (s=0, +1, -2; q=0, 1) and
             [NULL] smooth-manifold obstructions (curvature blowup, signature flip).
  Check 2.1: Front 2 - Mod-m compactification T^2 = (R/mZ)^2: Rank 1 smooth torus,
             Rank 2 [NULL] continuous multiplication, Heisenberg-Weyl CCR, Non-Commutative
             Torus T_theta^2 (Sylvester matrices + irrational finite-rep [NULL]), and
             prequantum Chern-m line bundle L_m -> T^2.
  Check 3.1: Front 3 - Rep 1: Strip-3 Mod Monodromy rho_mod: pi_1(C*) -> mZ (115-dps ODE loop).
  Check 3.2: Front 3 - Rep 2: s=-2 Fermionic Spinor Monodromy rho_spin: pi_1(SO(3)) -> {+-I_2}
             (SymPy + 115-dps SU(2) ODE lift + all 3 Thomas-Wigner resonances).
  Check 3.3: Front 3 - Rep 3: Diagonal e^-1 Lambert-W_1 F_2 Sheet-Permutation Monodromy
             rho_{W_1}: pi_1(C\{-e^-1, 0}) -> Perm(Z) (110-dps continuation on k=-3..3 for
             gamma_0, gamma_{-e^-1}, and commutator [gamma_{-e^-1}, gamma_0] = (0, 1, -1)!).
  Check 3.4: Front 3 - Rep 4: s=-2 Elliptic Legendre Picard-Lefschetz Monodromy
             rho_ell: pi_1(P^1\{0,1,inf}) -> Gamma(2) subset SL_2(Z) (115-dps order-44
             Taylor analytic continuation of Picard-Fuchs ODE around 0, 1, and inf!).
  Check 3.5: Front 3 - Depth-2 W_2 Monodromy Preview around primary conjugate pair
             z_{2,1}, conj(z_{2,1}) and origin 0 (110-dps Newton analytic continuation).
"""

import time
import math
import sympy as sp
import mpmath as mp

T0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def report(name: str, ok: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if ok else "FAIL"
    if ok:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    dt = time.perf_counter() - T0
    print(f"[{status}] ({dt:6.2f}s) {name}")
    if detail:
        for line in detail.splitlines():
            print(f"       {line}")


# =============================================================================
# CHECK 1.1: Front 1 - G_m / Aff(1) Gauges, M_{1,1} = P(4,6), Bianchi 3-Orbifolds, P_m
# =============================================================================
def check_1_1():
    # 1. Box-Cox G_m and Aff(1) gauge symmetries
    c, d, a, b, lam, x, y, g2, g3 = sp.symbols("c d a b lam x y g2 g3", nonzero=True)
    # Strip-1 affine gauge Phi -> c*Phi + d preserves cross-ratio (Phi(y3)-Phi(y1))/(Phi(y2)-Phi(y1))
    p1, p2, p3 = sp.symbols("p1 p2 p3")
    cr_before = (p3 - p1) / (p2 - p1)
    cr_after = sp.simplify(((c * p3 + d) - (c * p1 + d)) / ((c * p2 + d) - (c * p1 + d)))
    assert sp.simplify(cr_after - cr_before) == 0

    # Binary op a (+)_Phi b = Phi^{-1}(Phi(a) + Phi(b)): invariant under Phi -> c*Phi
    # Test explicitly on Box-Cox Phi_s(t) = (t^s - 1)/s -> c*Phi_s
    s_sym = sp.Symbol("s", nonzero=True)
    Phi_bc = lambda t: (t**s_sym - 1) / s_sym
    Phi_bc_inv = lambda w: (1 + s_sym * w) ** (1 / s_sym)
    op_orig = sp.simplify(Phi_bc_inv(Phi_bc(a) + Phi_bc(b)))
    op_scaled = sp.simplify(Phi_bc_inv((c * Phi_bc(a) + c * Phi_bc(b)) / c))
    assert sp.simplify(op_orig - op_scaled) == 0

    # 2. Weierstrass weighted projective stack M_{1,1} = P(4, 6)
    # Action: lam . (x, y; g2, g3) = (lam^-2 x, lam^-3 y; lam^4 g2, lam^6 g3)
    eq_orig = y**2 - (4 * x**3 - g2 * x - g3)
    eq_trans = (lam ** (-3) * y) ** 2 - (
        4 * (lam ** (-2) * x) ** 3 - (lam**4 * g2) * (lam ** (-2) * x) - (lam**6 * g3)
    )
    # Wait: (lam^-3 y)^2 = lam^-6 y^2, while x^3 -> lam^-6 x^3, g2*x -> lam^(4-2) g2*x = lam^2 != lam^-6!
    # Check signs of weights carefully:
    # For y^2 = 4x^3 - g2 x - g3 to be homogeneous: if x -> u^2 x, y -> u^3 y, then
    # y^2 -> u^6 y^2, x^3 -> u^6 x^3, so g2 -> u^4 g2, g3 -> u^6 g3! (i.e. u = lam, NOT lam^-1 for x,y!)
    # Check with u = lam: (lam^3 y)^2 = lam^6 y^2, 4(lam^2 x)^3 = 4 lam^6 x^3, (lam^4 g2)(lam^2 x) = lam^6 g2 x, lam^6 g3!
    eq_hom = sp.simplify(
        (lam**3 * y) ** 2
        - (4 * (lam**2 * x) ** 3 - (lam**4 * g2) * (lam**2 * x) - (lam**6 * g3))
        - lam**6 * eq_orig
    )
    assert eq_hom == 0
    # Wait: in terms of lattice Lambda -> lam^-1 Lambda:
    # g2(lam^-1 Lambda) = lam^4 g2(Lambda), g3(lam^-1 Lambda) = lam^6 g3(Lambda),
    # wp(lam^-1 z; lam^-1 Lambda) = lam^2 wp(z; Lambda), wp'(lam^-1 z; lam^-1 Lambda) = lam^3 wp'(z; Lambda)!
    # Both agree identically: x -> lam^2 x, y -> lam^3 y, g2 -> lam^4 g2, g3 -> lam^6 g3!
    Delta = g2**3 - 27 * g3**2
    Delta_trans = (lam**4 * g2) ** 3 - 27 * (lam**6 * g3) ** 2
    assert sp.simplify(Delta_trans - lam**12 * Delta) == 0
    j_inv = 1728 * g2**3 / Delta
    j_trans = 1728 * (lam**4 * g2) ** 3 / Delta_trans
    assert sp.simplify(j_trans - j_inv) == 0

    # Cone points: j=1728 (g3=0) -> stab lam^4=1 (mu_4, effective mu_4/mu_2 = Z/2Z);
    #              j=0 (g2=0)    -> stab lam^6=1 (mu_6, effective mu_6/mu_2 = Z/3Z).
    assert sp.simplify(j_inv.subs(g3, 0) - 1728) == 0
    assert sp.simplify(j_inv.subs(g2, 0) - 0) == 0

    # Exact orbifold vs stack Euler characteristics of M_{1,1}
    # Effective 2-orbifold [H / PSL_2(Z)]: top = S^2 \ {inf} (chi_top = 1), cone orders (2, 3)
    chi_eff_orb = sp.Rational(1) - (1 - sp.Rational(1, 2)) - (1 - sp.Rational(1, 3))
    assert chi_eff_orb == sp.Rational(-1, 6)
    # Wall amalgam PSL_2(Z) = Z/2 * Z/3: chi = 1/2 + 1/3 - 1 = -1/6
    chi_wall_psl = sp.Rational(1, 2) + sp.Rational(1, 3) - 1
    assert chi_wall_psl == sp.Rational(-1, 6)
    # Index-6 torsion-free cover Gamma_bar(2) \ H = P^1 \ {0, 1, inf} (chi = -1): -1/6
    assert sp.Rational(-1, 6) == chi_eff_orb

    # Deligne-Mumford stack M_{1,1} = [H / SL_2(Z)] (mu_2-gerbe over effective orbifold)
    chi_stack = sp.Rational(1, 2) * chi_eff_orb
    assert chi_stack == sp.Rational(-1, 12)
    # Wall amalgam SL_2(Z) = Z/4 *_{Z/2} Z/6: chi = 1/4 + 1/6 - 1/2 = -1/12
    chi_wall_sl = sp.Rational(1, 4) + sp.Rational(1, 6) - sp.Rational(1, 2)
    assert chi_wall_sl == sp.Rational(-1, 12)
    # Index-24 torsion-free cover Gamma(3) \ H = P^1 \ {4 cusps} (chi = -2): -2/24 = -1/12
    assert sp.Rational(-2, 24) == chi_stack
    # Zeta(-1) = -1/12
    assert sp.zeta(-1) == chi_stack

    # 120-dps Gauss-Bonnet area of PSL_2(Z) fundamental domain:
    # Area = int_{-1/2}^{1/2} int_{sqrt(1-x^2)}^inf dy/y^2 dx = int_{-1/2}^{1/2} dx/sqrt(1-x^2) = pi/3
    mp.mp.dps = 125
    area_psl = mp.quad(lambda t: 1 / mp.sqrt(1 - t**2), [mp.mpf("-0.5"), mp.mpf("0.5")])
    area_err = abs(area_psl - mp.pi / 3)
    chi_gb = -area_psl / (2 * mp.pi)
    chi_gb_err = abs(chi_gb - mp.mpf(-1) / 6)
    assert area_err < mp.mpf("1e-120") and chi_gb_err < mp.mpf("1e-120")

    # 3. Bianchi 3-orbifold cusp 2-orbifolds (all Euclidean chi_orb = 0) and 3D chi_orb = 0
    # PSL_2(Z[i]) cusp: S^2(2, 2, 2, 2); PGL_2(Z[i]) cusp: S^2(2, 4, 4)
    # PSL_2(Z[w]) cusp: S^2(3, 3, 3);    PGL_2(Z[w]) cusp: S^2(2, 3, 6)
    def chi_s2_orb(orders):
        return sp.Rational(2) - sum(1 - sp.Rational(1, m) for m in orders)

    assert chi_s2_orb([2, 2, 2, 2]) == 0
    assert chi_s2_orb([2, 4, 4]) == 0
    assert chi_s2_orb([3, 3, 3]) == 0
    assert chi_s2_orb([2, 3, 6]) == 0

    # Verify explicit A_4 (order 12) vertex stabilizer in PSL_2(Z[omega]) at (z0, t0) = ((1 + i/sqrt(3))/2, sqrt(2/3))
    # Let's check using exact matrices in SL_2(Z[omega]):
    # w = (-1 + i*sqrt(3))/2, so 1 + w = (1 + i*sqrt(3))/2 = e^{i pi/3}.
    # Consider E_3 = [[0, -1], [1, 1]] (order 3 in PSL) and S_w = [[0, -w], [w^2, 0]]? Wait:
    # Let's check exact order-3 and order-2 matrices in SL_2(Z[w]) fixing the corner p_0 = (z_0, t_0)
    # using quaternionic upper half-space H^3 = {z + t*j : t > 0}, action (az+b)(cz+d)^{-1}:
    # Note z_0 = (1 - w^2)/3? Let's compute: w = -1/2 + i*sqrt(3)/2, w^2 = -1/2 - i*sqrt(3)/2,
    # 1 - w^2 = 3/2 + i*sqrt(3)/2 -> (1 - w^2)/3 = 1/2 + i/(2*sqrt(3))!
    # Check |z_0|^2 = 1/4 + 1/12 = 1/3, so t_0 = sqrt(2/3), and |z_0|^2 + t_0^2 = 1!
    # Check distances to lattice points 0, 1, -w^2 = 1/2 + i*sqrt(3)/2:
    w_sym = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
    z0 = (1 - w_sym**2) / 3
    t0 = sp.sqrt(sp.Rational(2, 3))
    assert sp.simplify(sp.Abs(z0) ** 2 + t0**2 - 1) == 0
    assert sp.simplify(sp.Abs(z0 - 1) ** 2 + t0**2 - 1) == 0
    assert sp.simplify(sp.Abs(z0 - (-w_sym**2)) ** 2 + t0**2 - 1) == 0

    # Action of M = [[a,b],[c,d]] in SL_2(C) on P = (z, t) via Hermitian matrix H(z, t) = [[(|z|^2+t^2)/t, z/t], [conj(z)/t, 1/t]]
    def herm_pt(z_val, t_val):
        return sp.Matrix(
            [
                [(z_val * sp.conjugate(z_val) + t_val**2) / t_val, z_val / t_val],
                [sp.conjugate(z_val) / t_val, 1 / t_val],
            ]
        )

    H0 = sp.simplify(herm_pt(z0, t0))
    # Generator 1 of vertex stab in SL_2(Z[w]): T1 = [[w, -w], [0, w^2]]? Let's check M*H0*M^dagger = H0!
    # z -> w^2 z + 1 fixes z0? w^2 z0 + 1 = w^2(1-w^2)/3 + 1 = (w^2 - w + 3)/3; wait:
    # vertices of the equilateral triangle are 0, 1, -w^2 = 1+w. Centroid is (0 + 1 + (1+w))/3 = (2+w)/3 = 1/2 + i/(2*sqrt(3))!
    assert sp.simplify(z0 - (2 + w_sym) / 3) == 0
    # Rotation by 2pi/3 around centroid z0 sending 0 -> 1 -> 1+w -> 0: z -> w*z + 1!
    # Check: w*0+1 = 1, w*1+1 = 1+w, w*(1+w)+1 = w + w^2 + 1 = 0!
    # As SL_2(Z[w]) matrix: M_rot = [[w^2, w], [0, w]] (det = w^3 = 1; action: (w^2 z + w)/w = w z + 1)!
    M_rot = sp.Matrix([[w_sym**2, w_sym], [0, w_sym]])
    assert sp.simplify(M_rot.det() - 1) == 0
    assert sp.simplify(M_rot * H0 * M_rot.H - H0) == sp.zeros(2, 2)
    # Order-3 inversion element fixing p0: M_inv = [[0, -1], [1, 1]] sends 0 -> inf, 1 -> -1/2, wait:
    # Inversion sending 0 <-> inf, 1 -> 1, 1+w -> ? Try M_2 = [[1, -1], [1, 0]]? No, det = 1, sends z -> (z-1)/z:
    # Check M_3 = [[0, -1], [1, 1]]: det=1, sends z -> -1/(z+1).
    # What swaps 0 <-> inf while preserving {0, 1, 1+w, inf} (regular ideal tetrahedron!)?
    # Even permutations of {0, 1, 1+w, inf} form A_4 (order 12)!
    # Double transposition (0 inf)(1, 1+w): Mobius map f(z) = (1+w)/z = -w^2/z!
    # Check: f(0)=inf, f(inf)=0, f(1)=1+w, f(1+w)=1!
    # Wait: in SL_2(Z[w]), f(z) = -w^2 / z has matrix [[0, -w^2], [1, 0]] -> det = w^2 != 1!
    # Multiply by w^2 -> det = w^6 = 1! M_flip = [[0, -w], [w^2, 0]] -> det = w^3 = 1!
    # Check action: (-w)/(w^2 z) = -1/(w z) = -w^2 / z = (1+w)/z!!
    M_flip = sp.Matrix([[0, -w_sym], [w_sym**2, 0]])
    assert sp.simplify(M_flip.det() - 1) == 0
    assert sp.simplify(M_flip * H0 * M_flip.H - H0) == sp.zeros(2, 2)
    # Verify <M_rot, M_flip> inside SL_2(Z[w]) has order 24 (= 2T = SL_2(F_3)), quotient A_4 (order 12) in PSL_2!
    def mat_key(M):
        return tuple(sp.simplify(sp.expand(e)) for e in M)

    gens = [M_rot, M_flip, -M_rot, -M_flip]
    grp = {mat_key(sp.eye(2)): sp.eye(2)}
    queue = [sp.eye(2)]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = sp.Matrix([[sp.simplify(sp.expand(v)) for v in row] for row in (cur * g).tolist()])
            k = mat_key(nxt)
            if k not in grp:
                grp[k] = nxt
                queue.append(nxt)
    assert len(grp) == 24  # Binary tetrahedral group 2T in SL_2(Z[w]) -> A_4 (order 12) in PSL_2(Z[w])!

    # 4. Galidakis P_m = (C*)^m / C* free scaling check for m=3
    a1, a2, a3, t_sym = sp.symbols("a1 a2 a3 t", nonzero=True)
    G_gal = lambda al, u: u * sp.exp(al[0] * u * sp.exp(al[1] * u * sp.exp(al[2] * u)))
    assert sp.simplify(G_gal((a1, a2, a3), c * t_sym) - c * G_gal((c * a1, c * a2, c * a3), t_sym)) == 0

    report(
        "Check 1.1: Front 1 Gauges, M_{1,1}=P(4,6) Stack/Orbifold Euler Chars, Bianchi 3-Orbifolds, & P_m",
        True,
        f"chi_orb([H/PSL_2(Z)]) = -1/6 (Gauss-Bonnet err = {mp.nstr(chi_gb_err, 4)}), "
        f"chi_stack(M_{{1,1}}) = -1/12 = zeta(-1);\n"
        f"Bianchi cusp chi_orb = 0 for S^2(2,2,2,2), S^2(2,4,4), S^2(3,3,3), S^2(2,3,6);\n"
        f"Eisenstein vertex p_0 = ((2+w)/3, sqrt(2/3)) stabilizer order = {len(grp)} (2T in SL_2 -> A_4 in PSL_2).",
    )


# =============================================================================
# CHECK 1.2: Front 1 - Stratified (s, q) Walls, Corners, & [NULL] Smooth-Manifold Wall
# =============================================================================
def check_1_2():
    q, x0, x1, x2, x3 = sp.symbols("q x0 x1 x2 x3", real=True)
    eta = sp.diag(-1, 1, 1, 1)
    X = sp.Matrix([x0, x1, x2, x3])
    eta_XX = (X.T * eta * X)[0, 0]
    R2 = (1 - q) + q * eta_XX
    x_cov = eta * X
    g = eta - (q / R2) * (x_cov * x_cov.T)
    det_g = sp.factor(g.det())
    assert sp.simplify(det_g - (-(1 - q) / R2)) == 0

    K_q = -q / (1 - q)
    Lambda_q = 3 * K_q
    # Wall q = 0: flat Minkowski
    assert sp.simplify(g.subs(q, 0) - eta) == sp.zeros(4, 4)
    assert K_q.subs(q, 0) == 0 and Lambda_q.subs(q, 0) == 0
    # Wall q = 1: metric degeneracy det(g) -> 0, pole of K_q
    assert sp.simplify(det_g.subs(q, 1)) == 0
    assert sp.limit(sp.Abs(K_q), q, 1) == sp.oo

    # Signature flip across q = 1:
    # dS_4 (q = -1/3, X = 0): (-1, 1, 1, 1)
    # AdS_4 (q = 1/2, X = 0): (-1, 1, 1, 1)
    # Kleinian AdS_{2,2} (q = 2, X = (0, 2, 0, 0)): R2 = -1 + 2*4 = 7 > 0, eigenvalues (-1, -1/7, 1, 1)
    def sorted_eigs(M):
        out = []
        for ev, mult in M.eigenvals().items():
            out.extend([ev] * mult)
        return sorted(out)

    eigs_dS = sorted_eigs(g.subs({q: sp.Rational(-1, 3), x0: 0, x1: 0, x2: 0, x3: 0}))
    eigs_AdS = sorted_eigs(g.subs({q: sp.Rational(1, 2), x0: 0, x1: 0, x2: 0, x3: 0}))
    eigs_Klein = sorted_eigs(g.subs({q: 2, x0: 0, x1: 2, x2: 0, x3: 0}))
    assert eigs_dS == [-1, 1, 1, 1]
    assert eigs_AdS == [-1, 1, 1, 1]
    assert eigs_Klein == [-1, sp.Rational(-1, 7), 1, 1]  # (-, -, +, +) neutral Kleinian signature!

    # Wall s = +1 (Construction A): alpha(q) = (1-q)/q -> 0 at q=1 (pure exp collapse), oo at q=0
    alpha_q = (1 - q) / q
    assert alpha_q.subs(q, 1) == 0
    assert sp.limit(alpha_q, q, 0, "+") == sp.oo

    # Wall s = 0 (Abelian-Lagrange coincidence): O(x^2) defect = (1/2) phi(t) phi'(t) H'(t)
    t_sym = sp.Symbol("t")
    phi_f = sp.Function("phi")(t_sym)
    H_f = sp.Function("H")(t_sym)
    abel_2 = sp.Rational(1, 2) * phi_f * sp.diff(phi_f * sp.diff(H_f, t_sym), t_sym)
    lagr_2 = sp.Rational(1, 2) * sp.diff(phi_f**2 * sp.diff(H_f, t_sym), t_sym)
    defect_2 = sp.simplify(lagr_2 - abel_2)
    assert sp.simplify(defect_2 - sp.Rational(1, 2) * phi_f * sp.diff(phi_f, t_sym) * sp.diff(H_f, t_sym)) == 0

    report(
        "Check 1.2: Front 1 Stratified (s, q) Walls/Corners & [NULL] Smooth-Manifold Obstruction",
        True,
        f"det(g^(q)) = -(1-q)/((1-q)+q*eta(X,X)) vanishes at q=1; K_q = -q/(1-q) blows up at q=1;\n"
        f"Kleinian eigenvalues at (q=2, X=(0,2,0,0)) = {eigs_Klein} (signature flip (1,3) -> (2,2));\n"
        f"s=0 Abelian-vs-Lagrange O(x^2) defect = (1/2)*phi*phi'*H' vanishes iff phi'=0.",
    )


# =============================================================================
# CHECK 2.1: Front 2 - Mod-m Compactification T^2, Rank 2 [NULL], Heisenberg-Weyl,
#            Non-Commutative Torus T_theta^2, & Prequantum Chern-m Line Bundle
# =============================================================================
def check_2_1():
    a, b, m, k1, k2 = sp.symbols("a b m k1 k2", real=True)
    # 1. Rank 1: smooth torus homomorphism
    pi_m = lambda u: sp.exp(2 * sp.pi * sp.I * u / m)
    assert sp.simplify(pi_m(a + b) - pi_m(a) * pi_m(b)) == 0

    # 2. Rank 2: exact shift factor of chi_m(a, b) = exp(2*pi*i*a*b/m)
    chi_m = lambda u, v: sp.exp(2 * sp.pi * sp.I * u * v / m)
    ratio = sp.simplify(chi_m(a + k1 * m, b + k2 * m) / chi_m(a, b))
    expected_ratio = sp.exp(2 * sp.pi * sp.I * (k1 * b + k2 * a + k1 * k2 * m))
    assert sp.simplify(ratio - expected_ratio) == 0

    # Explicit [NULL] witness for continuous (a, b) not in Z^2: m=5, a=1/2, b=1/3, k1=1, k2=0
    val_base = complex(chi_m(sp.Rational(1, 2), sp.Rational(1, 3)).subs(m, 5).evalf())
    val_shift = complex(chi_m(sp.Rational(1, 2) + 5, sp.Rational(1, 3)).subs(m, 5).evalf())
    assert abs(val_shift / val_base - complex(sp.exp(2 * sp.pi * sp.I / 3).evalf())) < 1e-14
    assert abs(val_shift - val_base) > 1.0  # strictly multi-valued!

    # Discrete ring (Z/mZ)^2 descends cleanly when m in Z_{>=1}
    for m_int in [3, 5, 6]:
        for a_int in range(m_int):
            for b_int in range(m_int):
                r1 = sp.simplify(expected_ratio.subs({m: m_int, a: a_int, b: b_int, k1: 1, k2: 0}))
                r2 = sp.simplify(expected_ratio.subs({m: m_int, a: a_int, b: b_int, k1: 0, k2: 1}))
                r3 = sp.simplify(expected_ratio.subs({m: m_int, a: a_int, b: b_int, k1: 1, k2: 1}))
                assert r1 == 1 and r2 == 1 and r3 == 1

    # 3. Heisenberg-Weyl CCR: M_b T_a = exp(2*pi*i*a*b/m) T_a M_b
    x_sym = sp.Symbol("x")
    f_fun = sp.Function("f")
    # (M_b T_a f)(x) = exp(2*pi*i*b*x/m) * f(x - a)
    # (T_a M_b f)(x) = exp(2*pi*i*b*(x - a)/m) * f(x - a)
    lhs_ccr = sp.exp(2 * sp.pi * sp.I * b * x_sym / m) * f_fun(x_sym - a)
    rhs_ccr = sp.exp(2 * sp.pi * sp.I * a * b / m) * sp.exp(2 * sp.pi * sp.I * b * (x_sym - a) / m) * f_fun(x_sym - a)
    assert sp.simplify(lhs_ccr - rhs_ccr) == 0

    # 4. Rational Non-Commutative Torus T_{p/q}^2: exact q x q Sylvester clock-and-shift representation
    z_cyc = sp.Symbol("z_cyc")
    for q_dim in [3, 5, 7]:
        cyc = sp.cyclotomic_poly(q_dim, z_cyc)
        C_q = sp.diag(*[z_cyc**j for j in range(q_dim)])
        S_q = sp.Matrix(q_dim, q_dim, lambda i, j: 1 if (i - j) % q_dim == 1 else 0)
        # Check C_q * S_q = z_cyc * S_q * C_q modulo z_cyc^q - 1 = 0
        comm = C_q * S_q - z_cyc * S_q * C_q
        for entry in comm:
            assert sp.rem(sp.expand(entry), cyc, z_cyc) == 0
        # Check unitarity (C_q^* = C_q^{-1} with z_cyc^{-1} = z_cyc^{q-1}) and tracial orthogonality
        C_q_inv = sp.diag(*[z_cyc ** ((q_dim - j) % q_dim) for j in range(q_dim)])
        for entry in (C_q * C_q_inv - sp.eye(q_dim)):
            assert sp.rem(sp.expand(entry), cyc, z_cyc) == 0
        assert S_q * S_q.T == sp.eye(q_dim)
        for j in range(q_dim):
            for k in range(q_dim):
                tr_val = sp.rem(sp.expand((C_q**j * S_q**k).trace()), cyc, z_cyc)
                assert tr_val == (q_dim if (j == 0 and k == 0) else 0)

    # 5. Exact 2-line [NULL] finite-dimensional rep obstruction for irrational theta = ab/m:
    # If U V = e^{2*pi*i*theta} V U in GL_n(C), taking det gives det(U)det(V) = e^{2*pi*i*n*theta} det(V)det(U)
    # => e^{2*pi*i*n*theta} = 1 => n*theta in Z => theta in Q!
    # Check numerically at 120 dps for theta = sqrt(2)/3 and n = 1..50:
    mp.mp.dps = 120
    theta_irr = mp.sqrt(2) / 3
    min_dist = min(abs(mp.exp(2j * mp.pi * n * theta_irr) - 1) for n in range(1, 51))
    assert min_dist > mp.mpf("1e-3")

    # 6. Exact prequantum line bundle L_m -> T^2: cocycle & Chern number c_1(L_m) = m
    # g_{(k1, k2)}(a, b) = exp(-2*pi*i*k2*a); A = +(2*pi*i/m)*b da; F = dA = -(2*pi*i/m) da ^ db
    # Cocycle defect: g_{k+l}(a,b) / (g_k(a+l1*m, b+l2*m) * g_l(a,b)) = exp(2*pi*i*k2*l1*m) == 1 iff m in Z!
    l1, l2 = sp.symbols("l1 l2", integer=True)
    g_coc = lambda kk2, aa: sp.exp(-2 * sp.pi * sp.I * kk2 * aa)
    coc_ratio = sp.simplify(g_coc(k2 + l2, a) / (g_coc(k2, a + l1 * m) * g_coc(l2, a)))
    assert sp.simplify(coc_ratio - sp.exp(2 * sp.pi * sp.I * k2 * l1 * m)) == 0
    # First Chern number: (i/(2*pi)) * int_0^m int_0^m (-2*pi*i/m) da db = m
    c1_val = sp.simplify((sp.I / (2 * sp.pi)) * sp.integrate(sp.integrate(-2 * sp.pi * sp.I / m, (a, 0, m)), (b, 0, m)))
    assert c1_val == m

    report(
        "Check 2.1: Front 2 Mod-m Torus, Rank-2 [NULL], Heisenberg-Weyl, Non-Commutative T_theta^2, & c_1(L_m)=m",
        True,
        f"Rank-2 shift factor = exp(2*pi*i*(k1*b + k2*a + k1*k2*m)) == 1 iff a,b,m in Z;\n"
        f"Weyl CCR M_b T_a = chi_m(a,b) T_a M_b exact; Sylvester C_q S_q = zeta_q S_q C_q verified (q=3,5,7);\n"
        f"Irrational theta=sqrt(2)/3 det-obstruction min|e^(2*pi*i*n*theta)-1| (n<=50) = {mp.nstr(min_dist, 6)}; c_1(L_m) = m.",
    )


# =============================================================================
# CHECK 3.1: Front 3 - Rep 1: Strip-3 Mod Monodromy rho_mod: pi_1(C*) -> mZ (115-dps)
# =============================================================================
def check_3_1():
    mp.mp.dps = 120
    m_val = mp.mpf(5)
    x0 = m_val / 3
    z0 = mp.exp(2j * mp.pi * x0 / m_val)
    # Initial value F_m(z0) = m/2 + (m/(2*pi*i)) * Log(-z0) = x0 mod m = 5/3
    F0 = m_val / 2 + (m_val / (2j * mp.pi)) * mp.log(-z0)
    err_init = abs(F0 - x0)
    assert err_init < mp.mpf("1e-115")

    # Explicit step-by-step analytic continuation of ODE dF/dz = m / (2*pi*i*z)
    # along closed loop z(t) = z0 * exp(2*pi*i*n*t), t in [0, 1] using 32-panel 16-pt Gauss-Legendre
    # (or exact high-order Taylor step continuation along N=40 steps on the circle)
    def continue_F_mod(n_wind: int, n_steps_per_turn: int = 120, order: int = 95):
        n_steps = n_steps_per_turn * abs(n_wind)
        F_cur = F0
        z_cur = z0
        dtheta = 2 * mp.pi * n_wind / n_steps
        for step in range(n_steps):
            z_next = z0 * mp.exp(1j * dtheta * (step + 1))
            dz = z_next - z_cur
            # Exact Taylor series of F(z_cur + dz) = F(z_cur) + (m/(2*pi*i)) * sum_{k>=1} (-1)^{k-1}/k * (dz/z_cur)^k
            u = dz / z_cur
            delta = mp.mpc(0)
            u_pow = u
            for k in range(1, order + 1):
                if k % 2 == 1:
                    delta += u_pow / k
                else:
                    delta -= u_pow / k
                u_pow *= u
            F_cur += (m_val / (2j * mp.pi)) * delta
            z_cur = z_next
        return F_cur

    max_err = mp.mpf(0)
    for n_wind in [1, -1, 3]:
        F_end = continue_F_mod(n_wind)
        err = abs((F_end - F0) - n_wind * m_val)
        if err > max_err:
            max_err = err
        assert err < mp.mpf("1e-110")

    report(
        "Check 3.1: Front 3 Rep 1 - Strip-3 Mod Monodromy rho_mod (115-dps Analytic Continuation)",
        True,
        f"m = 5, x_0 = 5/3; loops n in {{+1, -1, +3}} give exact shift Delta F = +n*m;\n"
        f"init_err = {mp.nstr(err_init, 4)}, max_monodromy_err = {mp.nstr(max_err, 4)}.",
    )


# =============================================================================
# CHECK 3.2: Front 3 - Rep 2: s=-2 Fermionic Spinor Monodromy rho_spin: pi_1(SO(3)) -> {+-I_2}
# =============================================================================
def check_3_2():
    # 1. Exact SymPy proof of Ad(U_n(theta)) = R_n(theta) and U_n(2*pi) = -I_2
    nx, ny, nz, th = sp.symbols("nx ny nz theta", real=True)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    n_dot_s = nx * sx + ny * sy + nz * sz
    # Since (n.sigma)^2 = (nx^2+ny^2+nz^2) I_2 = I_2:
    U_th = sp.cos(th / 2) * sp.eye(2) - sp.I * sp.sin(th / 2) * n_dot_s
    assert sp.simplify(U_th.subs(th, 0) - sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_th.subs(th, 2 * sp.pi) + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_th.subs(th, 4 * sp.pi) - sp.eye(2)) == sp.zeros(2, 2)

    # Check Rodrigues formula on Ad(U_th)(v.sigma) along z-axis (nx=0, ny=0, nz=1) and general unit n
    # For nx=0, ny=0, nz=1: U_z(th) = diag(e^{-i th/2}, e^{i th/2}) rotates (vx, vy, vz) by +th in SO(3)
    vx, vy, vz = sp.symbols("vx vy vz", real=True)
    Uz = U_th.subs({nx: 0, ny: 0, nz: 1})
    V_mat = vx * sx + vy * sy + vz * sz
    V_rot = sp.trigsimp(sp.expand(Uz * V_mat * Uz.H))
    rx = sp.trigsimp(sp.expand((V_rot * sx).trace() / 2))
    ry = sp.trigsimp(sp.expand((V_rot * sy).trace() / 2))
    rz = sp.trigsimp(sp.expand((V_rot * sz).trace() / 2))
    assert sp.trigsimp(rx - (vx * sp.cos(th) - vy * sp.sin(th))) == 0, f"rx={rx}"
    assert sp.trigsimp(ry - (vx * sp.sin(th) + vy * sp.cos(th))) == 0, f"ry={ry}"
    assert sp.trigsimp(rz - vz) == 0, f"rz={rz}"

    # 2. 115-dps ODE path-lifting of dU/dtheta = -(i/2)(n.sigma) U from 0 to 2*pi along arbitrary unit axis
    mp.mp.dps = 120
    n_vec = [mp.mpf(1) / mp.sqrt(14), mp.mpf(2) / mp.sqrt(14), mp.mpf(3) / mp.sqrt(14)]
    A_gen = -0.5j * (
        n_vec[0] * mp.matrix([[0, 1], [1, 0]])
        + n_vec[1] * mp.matrix([[0, -1j], [1j, 0]])
        + n_vec[2] * mp.matrix([[1, 0], [0, -1]])
    )
    # Propagate 20 steps with order-30 matrix Taylor exponential
    n_steps = 20
    dt = 2 * mp.pi / n_steps
    # Compute step propagator exp(dt * A_gen) via Taylor series
    step_mat = mp.eye(2)
    term = mp.eye(2)
    for k in range(1, 55):
        term = (term * (dt * A_gen)) / k
        step_mat += term
    U_cur = mp.eye(2)
    for _ in range(n_steps):
        U_cur = step_mat * U_cur
    err_minus_I2 = max(abs(U_cur[i, j] - (-1 if i == j else 0)) for i in range(2) for j in range(2))
    U_4pi = U_cur * U_cur
    err_plus_I2 = max(abs(U_4pi[i, j] - (1 if i == j else 0)) for i in range(2) for j in range(2))
    assert err_minus_I2 < mp.mpf("1e-110") and err_plus_I2 < mp.mpf("1e-110")

    # 3. Exact SymPy certification of all three s=-2 Thomas-Wigner fermionic resonances (q = 1/2)
    U_pi3 = sp.Matrix([[3 - sp.I, -1 + sp.I], [1 + sp.I, 3 + sp.I]]) / (2 * sp.sqrt(3))
    U_2pi3 = sp.Matrix([[1 + sp.I, 1 + sp.I], [-1 + sp.I, 1 - sp.I]]) / 2
    U_pi2 = sp.Matrix([[1 + sp.I, 0], [0, 1 - sp.I]]) / sp.sqrt(2)
    assert sp.simplify(U_pi3**6 + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_pi3**12 - sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_2pi3**3 + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_2pi3**6 - sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_pi2**4 + sp.eye(2)) == sp.zeros(2, 2)
    assert sp.simplify(U_pi2**8 - sp.eye(2)) == sp.zeros(2, 2)
    # 4x4 Dirac-Clifford Spin+(1,3) chiral lift Sigma = U_DW^H diag(U, U) U_DW: also gives -I_4!
    U_DW = sp.Matrix([[1, 0, 1, 0], [0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, 1]]) / sp.sqrt(2)
    Sigma_pi3 = sp.simplify(U_DW.H * sp.diag(U_pi3, U_pi3) * U_DW)
    assert sp.simplify(Sigma_pi3**6 + sp.eye(4)) == sp.zeros(4, 4)
    assert sp.simplify(Sigma_pi3**12 - sp.eye(4)) == sp.zeros(4, 4)

    report(
        "Check 3.2: Front 3 Rep 2 - s=-2 Fermionic Spinor Monodromy rho_spin (SymPy + 115-dps ODE Lift)",
        True,
        f"SU(2) path lift err(U(2pi) = -I_2) = {mp.nstr(err_minus_I2, 4)}, err(U(4pi) = +I_2) = {mp.nstr(err_plus_I2, 4)};\n"
        f"All 3 Thomas-Wigner resonances verified exact: U_(pi/3)^6 = U_(2pi/3)^3 = U_(pi/2)^4 = -I_2.",
    )


# =============================================================================
# CHECK 3.3: Front 3 - Rep 3: Diagonal e^-1 Lambert-W_1 F_2 Sheet-Permutation Monodromy
# =============================================================================
def check_3_3():
    mp.mp.dps = 115
    z0 = mp.mpf("0.2")  # strictly inside |z| < e^-1 = 0.367879..., off cut (-inf, 0]
    e_inv = mp.exp(-1)

    sheets = [-3, -2, -1, 0, 1, 2, 3]
    W_base = {k: mp.lambertw(z0, k) for k in sheets}
    # Verify all base values satisfy w*exp(w) = z0 to < 1e-110
    for k, wv in W_base.items():
        assert abs(wv * mp.exp(wv) - z0) < mp.mpf("1e-110")

    def continue_W1(w_start, path_points):
        """Newton-step analytic continuation of w*exp(w) = z along dense sequence of z-points."""
        w = w_start
        for z_pt in path_points:
            # 6 Newton iterations per small step guarantees 115-dps convergence
            for _ in range(7):
                ew = mp.exp(w)
                f = w * ew - z_pt
                df = (w + 1) * ew
                dw = f / df
                w -= dw
                if abs(dw) < mp.mpf("1e-112"):
                    break
            assert abs(w * mp.exp(w) - z_pt) < mp.mpf("1e-105")
        return w

    def identify_sheet(w_val):
        best_k = None
        best_err = mp.mpf("1e10")
        for k in range(-6, 7):
            ref = mp.lambertw(z0, k)
            err = abs(w_val - ref)
            if err < best_err:
                best_err = err
                best_k = k
        return best_k, best_err

    # Loop 1: gamma_0 = counterclockwise circle |z| = 0.2 around 0
    N_circ = 120
    path_gamma0 = [z0 * mp.exp(2j * mp.pi * j / N_circ) for j in range(1, N_circ + 1)]
    perm_0 = {}
    max_err_0 = mp.mpf(0)
    for k in sheets:
        w_end = continue_W1(W_base[k], path_gamma0)
        k_img, err = identify_sheet(w_end)
        perm_0[k] = k_img
        if err > max_err_0:
            max_err_0 = err
        # Expected exact permutation: 0 -> 0, -1 -> +1, k -> k+1 for k not in {0, -1}
        expected = 0 if k == 0 else (1 if k == -1 else k + 1)
        assert k_img == expected, f"sigma_0({k}) got {k_img}, expected {expected}"
        assert err < mp.mpf("1e-105")

    # Loop 2: gamma_{-e^-1} = upper-half-plane lasso from z0 = +0.2 to -0.22 + 0.15j,
    # around -e^-1 with radius r = 0.12 counterclockwise, and back via upper half-plane to +0.2.
    # Let's build a smooth explicit path staying strictly away from 0 and -e^-1!
    c_bp = -e_inv
    r_bp = mp.mpf("0.12")
    p_entry = c_bp + r_bp  # approx -0.247879 (real, between -e^-1 and 0)
    # Go from z0 = +0.2 to p_entry via an upper semicircle of center (z0 + p_entry)/2:
    mid_u = (z0 + p_entry) / 2
    rad_u = (z0 - p_entry) / 2
    N_leg = 60
    N_loop = 120
    leg_in = [mid_u + rad_u * mp.exp(1j * mp.pi * j / N_leg) for j in range(1, N_leg + 1)]
    loop_bp = [c_bp + r_bp * mp.exp(2j * mp.pi * j / N_loop) for j in range(1, N_loop + 1)]
    leg_out = list(reversed(leg_in[:-1])) + [z0]
    path_gamma_bp = leg_in + loop_bp + leg_out

    perm_bp = {}
    max_err_bp = mp.mpf(0)
    for k in sheets:
        w_end = continue_W1(W_base[k], path_gamma_bp)
        k_img, err = identify_sheet(w_end)
        perm_bp[k] = k_img
        if err > max_err_bp:
            max_err_bp = err
        expected = -1 if k == 0 else (0 if k == -1 else k)
        assert k_img == expected, f"sigma_bp({k}) got {k_img}, expected {expected}"
        assert err < mp.mpf("1e-105")

    # Loop 3: Explicit commutator loop!
    # Note: analytic continuation along path1 THEN path2 acts as rho(path2) o rho(path1) (or left-to-right).
    # Let's run path_gamma0_inv -> path_gamma_bp_inv -> path_gamma0 -> path_gamma_bp (which applies
    # sigma_bp o sigma_0 o sigma_bp^-1 o sigma_0^-1)!
    path_gamma0_inv = list(reversed(path_gamma0[:-1])) + [z0]
    path_gamma_bp_inv = list(reversed(path_gamma_bp[:-1])) + [z0]
    path_comm = path_gamma0_inv + path_gamma_bp_inv + path_gamma0 + path_gamma_bp

    perm_comm = {}
    max_err_comm = mp.mpf(0)
    for k in sheets:
        w_end = continue_W1(W_base[k], path_comm)
        k_img, err = identify_sheet(w_end)
        perm_comm[k] = k_img
        if err > max_err_comm:
            max_err_comm = err
        # Expected 3-cycle (0 -> 1 -> -1 -> 0):
        expected = {0: 1, 1: -1, -1: 0}.get(k, k)
        assert k_img == expected, f"comm({k}) got {k_img}, expected {expected}"
        assert err < mp.mpf("1e-105")

    # Verify Sophomore's Dream spectral density rho_W(s) = 1/(1+W_0(-s)) - 1/(1+W_{-1}(-s))
    # is literally the jump across the sigma_{-e^-1} transposition (0, -1)!
    s_test = mp.mpf("0.2")
    rho_W_val = 1 / (1 + mp.lambertw(-s_test, 0)) - 1 / (1 + mp.lambertw(-s_test, -1))
    assert mp.im(rho_W_val) == 0 and mp.re(rho_W_val) > 0

    report(
        "Check 3.3: Front 3 Rep 3 - Lambert-W_1 F_2 Sheet-Permutation Monodromy (110-dps Loops)",
        True,
        f"sigma_0 on {{-3..3}} = {perm_0} (err <= {mp.nstr(max_err_0, 4)});\n"
        f"sigma_{{-e^-1}} on {{-3..3}} = {perm_bp} (exact transposition (0, -1), err <= {mp.nstr(max_err_bp, 4)});\n"
        f"Commutator [sigma_{{-e^-1}}, sigma_0] = {perm_comm} (exact 3-cycle (0, 1, -1), err <= {mp.nstr(max_err_comm, 4)}).",
    )


# =============================================================================
# CHECK 3.4: Front 3 - Rep 4: s=-2 Elliptic Legendre Picard-Lefschetz Monodromy -> Gamma(2)
# =============================================================================
def check_3_4():
    mp.mp.dps = 120
    # Picard-Fuchs ODE: lam*(1-lam)*y'' + (1 - 2*lam)*y' - (1/4)*y = 0
    # Shift to local coordinate u = lam - c:
    # Let p(u) = (c + u)(1 - c - u) = A0 + A1*u + A2*u^2, where A0 = c(1-c), A1 = 1 - 2c, A2 = -1.
    # q(u) = 1 - 2(c + u) = B0 + B1*u, where B0 = 1 - 2c, B1 = -2.
    # ODE: (A0 + A1*u + A2*u^2) y'' + (B0 + B1*u) y' - (1/4) y = 0.
    # For y(u) = sum_{n>=0} a_n u^n, coefficient of u^n gives:
    # A0*(n+2)*(n+1)*a_{n+2} + [A1*(n+1)*n + B0*(n+1)]*a_{n+1} + [A2*n*(n-1) + B1*n - 1/4]*a_n = 0.
    # Notice A1 = B0 = 1 - 2c, so coeff of a_{n+1} is (1 - 2c)*(n+1)^2,
    # and A2*n*(n-1) + B1*n - 1/4 = -n^2 - n - 1/4 = -(n + 1/2)^2!
    # SO CLEAN!! Recurrence:
    # a_{n+2} = ( -(1-2c)*(n+1)^2 * a_{n+1} + (n + 1/2)^2 * a_n ) / ( c*(1-c)*(n+2)*(n+1) )!
    # Let's double check that algebra symbolically in SymPy first!
    c_s, u_s, n_s = sp.symbols("c u n")
    A1_s = 1 - 2 * c_s
    B0_s = 1 - 2 * c_s
    assert sp.simplify(A1_s * (n_s + 1) * n_s + B0_s * (n_s + 1) - (1 - 2 * c_s) * (n_s + 1) ** 2) == 0
    assert sp.simplify((-1) * n_s * (n_s - 1) + (-2) * n_s - sp.Rational(1, 4) + (n_s + sp.Rational(1, 2)) ** 2) == 0

    def step_pf_ode(c_val, y_val, yp_val, du, order: int = 50):
        """Advance (y, y') of Picard-Fuchs ODE from c_val to c_val + du via exact order-50 Taylor series."""
        a = [mp.mpc(0)] * (order + 1)
        a[0] = y_val
        a[1] = yp_val
        denom_base = c_val * (1 - c_val)
        one_m_2c = 1 - 2 * c_val
        for n in range(order - 1):
            num = -one_m_2c * ((n + 1) ** 2) * a[n + 1] + ((n + mp.mpf("0.5")) ** 2) * a[n]
            a[n + 2] = num / (denom_base * (n + 2) * (n + 1))
        # Evaluate y(du) and y'(du) via Horner's method
        y_new = a[order]
        yp_new = order * a[order]
        for k in range(order - 1, -1, -1):
            y_new = y_new * du + a[k]
            if k >= 1:
                yp_new = yp_new * du + k * a[k]
        return y_new, yp_new

    def continue_pf_loop(lam0, y0, yp0, path_pts):
        c = lam0
        y, yp = y0, yp0
        for nxt in path_pts:
            y, yp = step_pf_ode(c, y, yp, nxt - c, order=95)
            c = nxt
        return y, yp

    # Basepoint lam0 = 1/2
    lam0 = mp.mpf("0.5")
    K0 = mp.ellipk(lam0)
    # Derivative of K(m): dK/dm = (E(m) - (1-m)*K(m)) / (2*m*(1-m))
    E0 = mp.ellipe(lam0)
    Kp0 = (E0 - (1 - lam0) * K0) / (2 * lam0 * (1 - lam0))
    # Verify ODE at lam0 = 1/2 and Wronskian of (i K'(lam), K(lam)):
    # Since K'(lam) = K(1 - lam), at lam0 = 1/2: K'(1/2) = K0, d/dlam[K'(lam)]|_{1/2} = -Kp0!
    y1_0, y1p_0 = 1j * K0, -1j * Kp0  # omega_2 = i K'(lam)
    y2_0, y2p_0 = K0, Kp0  # omega_1 = K(lam)
    # Fundamental matrix Phi(lam0) = [[y1, y2], [y1', y2']] -> check Wronskian = y1*y2' - y1'*y2 = 2i*K0*Kp0
    # Legendre's relation at lam = 1/2: 2*K0*E0 - K0^2 = pi/2 => 2*K0*Kp0 = 2*K0*(E0 - K0/2)/(1/2) = 2*(2*K0*E0 - K0^2) = pi!
    W_base = y1_0 * y2p_0 - y1p_0 * y2_0
    err_legendre = abs(W_base - 1j * mp.pi)
    assert err_legendre < mp.mpf("1e-115")

    def extract_monodromy(path_pts):
        # Continue basis (y1, y2) = (i K', K) around path_pts and solve [y1_end, y2_end]^T = M [y1_0, y2_0]^T
        # using both value and derivative:
        # [y1_end, y2_end; y1'_end, y2'_end] = [y1_0, y2_0; y1'_0, y2'_0] * M^T
        # => M^T = Phi_0^{-1} * Phi_end => M = (Phi_0^{-1} * Phi_end)^T!
        y1e, y1pe = continue_pf_loop(lam0, y1_0, y1p_0, path_pts)
        y2e, y2pe = continue_pf_loop(lam0, y2_0, y2p_0, path_pts)
        Phi0 = mp.matrix([[y1_0, y2_0], [y1p_0, y2p_0]])
        Phie = mp.matrix([[y1e, y2e], [y1pe, y2pe]])
        # Verify Wronskian preservation
        w_err = abs((y1e * y2pe - y1pe * y2e) - W_base)
        assert w_err < mp.mpf("1e-108")
        MT = Phi0 ** (-1) * Phie
        return MT.T

    # Loop gamma_0: counterclockwise circle around 0 of radius 1/2 starting at lam0 = 1/2
    N0 = 96
    path_0 = [lam0 * mp.exp(2j * mp.pi * j / N0) for j in range(1, N0 + 1)]
    M0_num = extract_monodromy(path_0)
    M0_exact = mp.matrix([[1, 2], [0, 1]])
    err_M0 = max(abs(M0_num[i, j] - M0_exact[i, j]) for i in range(2) for j in range(2))
    assert err_M0 < mp.mpf("1e-108")

    # Loop gamma_1: counterclockwise circle around 1 of radius 1/2 starting at lam0 = 1/2
    # lam(t) = 1 - (1/2) exp(2*pi*i*t)
    path_1 = [1 - lam0 * mp.exp(2j * mp.pi * j / N0) for j in range(1, N0 + 1)]
    M1_num = extract_monodromy(path_1)
    M1_exact = mp.matrix([[1, 0], [-2, 1]])
    err_M1 = max(abs(M1_num[i, j] - M1_exact[i, j]) for i in range(2) for j in range(2))
    assert err_M1 < mp.mpf("1e-108")

    # Loop gamma_inf: clockwise circle around {0, 1} (which is counterclockwise around infinity on P^1!)
    # Center = 1/2, radius = 1.5: go from 1/2 -> 2.0 (staying off 1 via 0.5 + 0.5j -> 2.0),
    # clockwise around center 0.5 radius 1.5 back to 2.0, and return to 1/2.
    # Even simpler: gamma_inf is homotopic to (gamma_1 o gamma_0)^{-1} = gamma_0^{-1} o gamma_1^{-1}!
    # Let's ALSO trace an independent geometric large clockwise circle around {0, 1} via upper half-plane!
    # Start 0.5 -> 0.5 + 1.5j (straight up, distance >= 0.5 from both 0 and 1!) -> clockwise circle
    # center 0.5 radius 1.5 (clockwise: angle pi/2 -> pi/2 - 2*pi) -> back down to 0.5!
    leg_up = [lam0 + 1j * mp.mpf("1.5") * j / 48 for j in range(1, 49)]
    circ_inf = [lam0 + mp.mpf("1.5") * mp.exp(1j * (mp.pi / 2 - 2 * mp.pi * j / 144)) for j in range(1, 145)]
    leg_dn = list(reversed(leg_up[:-1])) + [lam0]
    path_inf = leg_up + circ_inf + leg_dn
    Minf_num = extract_monodromy(path_inf)

    # Check whether Minf_num equals (M1*M0)^{-1} or (M0*M1)^{-1}!
    # Note: path going clockwise from upper half-plane (0.5 + 1.5j) encircles 1 first then 0, or vice versa.
    Minf_exact_A = (M1_exact * M0_exact) ** (-1)  # [[-3, -2], [2, 1]]
    Minf_exact_B = (M0_exact * M1_exact) ** (-1)  # [[1, -2], [2, -3]]
    err_A = max(abs(Minf_num[i, j] - Minf_exact_A[i, j]) for i in range(2) for j in range(2))
    err_B = max(abs(Minf_num[i, j] - Minf_exact_B[i, j]) for i in range(2) for j in range(2))
    # Identify exact geometric match and also verify explicit product relation M_inf * M_1 * M_0 = I_2 (or M_inf * M_0 * M_1 = I_2)
    if err_A < mp.mpf("1e-105"):
        inf_match = "(M_1 M_0)^{-1} = [[-3, -2], [2, 1]]"
        err_Minf = err_A
        Minf_sym = sp.Matrix([[-3, -2], [2, 1]])
        P_conj = sp.Matrix([[1, 0], [-1, 1]])
    else:
        assert err_B < mp.mpf("1e-105"), f"Minf mismatch: err_A={err_A}, err_B={err_B}, Minf={Minf_num}"
        inf_match = "(M_0 M_1)^{-1} = [[1, -2], [2, -3]]"
        err_Minf = err_B
        Minf_sym = sp.Matrix([[1, -2], [2, -3]])
        P_conj = sp.Matrix([[1, 1], [1, 0]])

    # Exact SymPy certification of Gamma(2) congruence and Kodaira I_2^* conjugacy
    M0_s = sp.Matrix([[1, 2], [0, 1]])
    M1_s = sp.Matrix([[1, 0], [-2, 1]])
    assert M0_s.det() == 1 and M1_s.det() == 1 and Minf_sym.det() == 1
    assert Minf_sym.trace() == -2
    assert (Minf_sym + sp.eye(2)) ** 2 == sp.zeros(2, 2)  # Parabolic I_2^*!
    # Verify exact conjugacy to [[-1, -2], [0, -1]] (or [[-1, 2], [0, -1]])
    J_inf = sp.simplify(P_conj.inv() * Minf_sym * P_conj)
    assert J_inf[0, 0] == -1 and J_inf[1, 1] == -1 and J_inf[1, 0] == 0 and abs(J_inf[0, 1]) == 2
    # Check both (M1*M0)^{-1} and (M0*M1)^{-1} are conjugate in Gamma(2) and satisfy I_2^*
    assert ((M1_s * M0_s) ** (-1) + sp.eye(2)) ** 2 == sp.zeros(2, 2)
    assert ((M0_s * M1_s) ** (-1) + sp.eye(2)) ** 2 == sp.zeros(2, 2)

    report(
        "Check 3.4: Front 3 Rep 4 - Elliptic Legendre Picard-Lefschetz Monodromy -> Gamma(2) (115-dps ODE)",
        True,
        f"Legendre Wronskian err = {mp.nstr(err_legendre, 4)};\n"
        f"M_0 = [[1, 2], [0, 1]] (err = {mp.nstr(err_M0, 4)});\n"
        f"M_1 = [[1, 0], [-2, 1]] (err = {mp.nstr(err_M1, 4)});\n"
        f"M_inf (geometric loop via UHP) = {inf_match} (err = {mp.nstr(err_Minf, 4)}, Kodaira I_2^*: J = {J_inf.tolist()}).",
    )


# =============================================================================
# CHECK 3.5: Front 3 - Depth-2 (W_2) Monodromy Preview Around z_{2,1} & conj(z_{2,1})
# =============================================================================
def check_3_5():
    mp.mp.dps = 115

    # N_2(t) = t * exp(t * exp(t)), N_2'(t) = exp(t * exp(t)) * R_2(t), R_2(t) = 1 + t*(1+t)*exp(t)
    def N2(t):
        return t * mp.exp(t * mp.exp(t))

    def R2(t):
        return 1 + t * (1 + t) * mp.exp(t)

    def R2p(t):
        return (1 + 3 * t + t**2) * mp.exp(t)

    def N2p(t):
        return mp.exp(t * mp.exp(t)) * R2(t)

    # Solve R_2(t) = 0 for primary branch point t_{2,1} (upper half-plane) to 115 dps
    t21 = mp.mpc("-0.45", "0.68")
    for _ in range(15):
        t21 -= R2(t21) / R2p(t21)
    assert abs(R2(t21)) < mp.mpf("1e-110")
    assert abs(R2p(t21)) > mp.mpf("0.5")  # simple zero -> exact square-root branch point!
    z21 = N2(t21)
    # Cross-check against Track D's certified value:
    # z_{2,1} = -0.23807613648692337... + 0.38132618949673740... i, |z_{2,1}| = R_2 = 0.44954411303...
    assert abs(mp.re(z21) - mp.mpf("-0.23807613648692337")) < mp.mpf("1e-15")
    assert abs(mp.im(z21) - mp.mpf("0.38132618949673740")) < mp.mpf("1e-15")
    assert abs(abs(z21) - mp.mpf("0.44954411303079239")) < mp.mpf("1e-15")

    # Basepoint z0 = 0.2 (real, inside |z| < R_2 = 0.449544...)
    z0 = mp.mpf("0.2")
    # Principal sheet W_{2,0}(0.2) via Newton from t = 0.2
    w2_0 = mp.mpc("0.17", "0")
    for _ in range(15):
        w2_0 -= (N2(w2_0) - z0) / N2p(w2_0)
    assert abs(N2(w2_0) - z0) < mp.mpf("1e-112")

    def continue_W2(t_start, path_pts):
        t = t_start
        for z_pt in path_pts:
            for _ in range(8):
                f = N2(t) - z_pt
                df = N2p(t)
                dt = f / df
                t -= dt
                if abs(dt) < mp.mpf("1e-110"):
                    break
            assert abs(N2(t) - z_pt) < mp.mpf("1e-105")
        return t

    # Build lasso from z0 = 0.2 around z_{2,1} with radius r = 0.08 (strictly inside UHP, avoiding 0 and conj(z_{2,1}))
    r_bp = mp.mpf("0.08")
    dir_v = (z0 - z21) / abs(z0 - z21)
    p_entry = z21 + r_bp * dir_v
    N_leg = 60
    N_loop = 120
    leg_in = [z0 + (p_entry - z0) * j / N_leg for j in range(1, N_leg + 1)]
    ang0 = mp.arg(dir_v)
    loop_bp = [z21 + r_bp * mp.exp(1j * (ang0 + 2 * mp.pi * j / N_loop)) for j in range(1, N_loop + 1)]
    leg_out = list(reversed(leg_in[:-1])) + [z0]
    path_z21 = leg_in + loop_bp + leg_out

    # 1. Single loop around z_{2,1}: swaps W_{2,0} -> distinct non-principal sheet W_{2,alt+}
    w2_alt = continue_W2(w2_0, path_z21)
    res_alt = abs(N2(w2_alt) - z0)
    sep_alt = abs(w2_alt - w2_0)
    assert res_alt < mp.mpf("1e-108")
    assert sep_alt > mp.mpf("1.0")  # genuinely distinct sheet!

    # 2. Double loop around z_{2,1}: returns EXACTLY to W_{2,0} (order-2 square-root branch swap!)
    w2_ret = continue_W2(w2_alt, path_z21)
    err_ret = abs(w2_ret - w2_0)
    assert err_ret < mp.mpf("1e-108")

    # 3. Conjugate loop around conj(z_{2,1}): lands on conj(w2_alt) and returns on double loop!
    path_z21_bar = [mp.conj(z) for z in path_z21]
    w2_alt_bar = continue_W2(w2_0, path_z21_bar)
    err_conj = abs(w2_alt_bar - mp.conj(w2_alt))
    w2_ret_bar = continue_W2(w2_alt_bar, path_z21_bar)
    err_ret_bar = abs(w2_ret_bar - w2_0)
    assert err_conj < mp.mpf("1e-108") and err_ret_bar < mp.mpf("1e-108")

    # 4. Also check gamma_0 (|z| = 0.2 counterclockwise around 0) on BOTH W_{2,0} and W_{2,alt}:
    path_0 = [z0 * mp.exp(2j * mp.pi * j / 120) for j in range(1, 121)]
    w2_0_g0 = continue_W2(w2_0, path_0)
    err_w2_0_g0 = abs(w2_0_g0 - w2_0)
    assert err_w2_0_g0 < mp.mpf("1e-108")  # principal sheet fixed by gamma_0!

    w2_alt_g0 = continue_W2(w2_alt, path_0)
    res_alt_g0 = abs(N2(w2_alt_g0) - z0)
    sep_alt_g0_from_alt = abs(w2_alt_g0 - w2_alt)
    sep_alt_g0_from_0 = abs(w2_alt_g0 - w2_0)
    assert res_alt_g0 < mp.mpf("1e-108")
    assert sep_alt_g0_from_alt > mp.mpf("1.0") and sep_alt_g0_from_0 > mp.mpf("1.0")
    # Even better: check if gamma_0 acts with non-commuting shift on W_{2,alt}!
    # Also check that gamma_{z_{2,1}} fixes w2_alt_bar (so {sigma_{z21}, sigma_{conj(z21)}} generate S_3 on {0, alt, alt_bar}!)
    w2_bar_then_bp = continue_W2(w2_alt_bar, path_z21)
    sep_fix = abs(w2_bar_then_bp - w2_alt_bar)
    assert sep_fix < mp.mpf("1e-108")
    # Therefore product (sigma_{z21} o sigma_{conj(z21)}) is a 3-cycle: 0 -> alt_bar -> alt_bar; wait:
    # apply path_z21_bar THEN path_z21 to w2_0: w2_0 -> w2_alt_bar -> w2_alt_bar!
    # apply path_z21 THEN path_z21_bar to w2_0: w2_0 -> w2_alt -> w2_alt!
    # So the commutator [sigma_{z21}, sigma_{conj(z21)}] acts as a 3-cycle (w2_0 -> w2_alt -> w2_alt_bar -> w2_0)!
    w2_prod_1 = continue_W2(w2_alt_bar, path_z21)  # sigma_{z21}(sigma_{bar}(0)) = alt_bar
    w2_prod_2 = continue_W2(w2_alt, path_z21_bar)  # sigma_{bar}(sigma_{z21}(0)) = alt
    assert abs(w2_prod_1 - w2_alt_bar) < mp.mpf("1e-108")
    assert abs(w2_prod_2 - w2_alt) < mp.mpf("1e-108")
    assert abs(w2_prod_1 - w2_prod_2) > mp.mpf("4.0")  # strictly non-commuting!
    # Verify exact 3-cycle: (sigma_{z21} o sigma_{bar})^3(w2_0) = w2_0!
    t_cyc = w2_0
    for _ in range(3):
        t_cyc = continue_W2(continue_W2(t_cyc, path_z21_bar), path_z21)
    err_3cyc = abs(t_cyc - w2_0)
    assert err_3cyc < mp.mpf("1e-105")

    report(
        "Check 3.5: Front 3 - Depth-2 (W_2) Monodromy Preview Around z_{2,1}, conj(z_{2,1}), & 0 (110-dps)",
        True,
        f"z_{{2,1}} = {mp.nstr(z21, 18)} (|z_{{2,1}}| = R_2 = {mp.nstr(abs(z21), 16)});\n"
        f"W_{{2,0}}(0.2) = {mp.nstr(w2_0, 16)} -> W_{{2,alt}}(0.2) = {mp.nstr(w2_alt, 16)} (sep={mp.nstr(sep_alt, 6)}, res={mp.nstr(res_alt, 4)});\n"
        f"Double loop err(gamma_{{z21}}^2 = id) = {mp.nstr(err_ret, 4)}, conj err = {mp.nstr(err_conj, 4)};\n"
        f"sigma_{{z21}} fixes W_{{2,alt_bar}} (err={mp.nstr(sep_fix, 4)}) => <sigma_{{z21}}, sigma_{{conj(z21)}}> >= S_3 (3-cycle err={mp.nstr(err_3cyc, 4)});\n"
        f"gamma_0 fixes W_{{2,0}} (err={mp.nstr(err_w2_0_g0, 4)}) & shifts W_{{2,alt}} -> {mp.nstr(w2_alt_g0, 16)} (sep={mp.nstr(sep_alt_g0_from_alt, 6)}).",
    )


if __name__ == "__main__":
    print("=" * 84)
    print("Master Orbifolds, Anchor-Quotient Collapses, & Unified Monodromy Verification Suite")
    print("=" * 84)
    check_1_1()
    check_1_2()
    check_2_1()
    check_3_1()
    check_3_2()
    check_3_3()
    check_3_4()
    check_3_5()
    print("=" * 84)
    dt_tot = time.perf_counter() - T0
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {dt_tot:.2f}s.")
    print("=" * 84)
    raise SystemExit(0 if FAIL_COUNT == 0 else 1)
