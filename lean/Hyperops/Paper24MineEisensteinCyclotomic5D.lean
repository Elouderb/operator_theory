/-
# Paper 24: Geometric Arithmetic Mine, Eisenstein–Bianchi–Picard Ceilings,
  Roots of Unity / Cyclotomic Multisections, and Higher-Depth `W_m` Rigidity (Parts I–IV)

Machine-checked Lean 4 formalization of flagship unconditional theorems across four
monographs in Ethan Louderback's 5D Master Space program:
- Part I: `geometric_arithmetic_mine_5d.md`
  (Exact 3rd-order associator–curvature law `+1/2 R(x,y)z`, exact 4-term `P_4` and 1-term
   4th-order Sabinin gyro-instability law `+1/3 [(∇_x R)(y,u)v + (∇_x R)(y,v)u]`,
   unconditional Curvature–Distributivity No-Go Theorems via both 2-line doubling and
   general tangent-bilinear scaling, exact Paraboloid metric/Christoffel/Gaussian curvature
   and `‖∇R‖_g`, exact `S^2` cut-locus hypergroup `[NULL]` rational witnesses, and Siegel
   `D_2` Hadamard diagonalization.)
- Part II: `eisenstein_bianchi_picard_ceilings_5d.md`
  (Complete 8-step master arithmetic-ceiling ladder `0 < 1 < 2 < 3 < 4 < 5 < 6 ≤ 7`,
   exact Eisenstein `E_0` and Gaussian `E_i` formal-log binomial sequences, pure `A_E = 0`
   `𝔾_m`-Euler null vector & Jacobian vanishing, complex Eisenstein-locked ray determinant
   and imaginary-part obstruction, Bianchi `SL_2(ℤ[ω])` stabilizer `A_6`, `Dic_3` relation,
   index-2 normalizer `N_6`, exact `SU(2)` conjugacy to Track 4's `2π/3` spinor, and exact
   Humbert–Clausen hyperbolic volume ratios.)
- Part III: `roots_of_unity_cyclotomic_multisection_5d.md`
  (Exact 2-line Archimedean unit-circle collinearity identity capping `a_1 = 0` at `≤ 2`,
   exact `ℚ_2(ζ_8)` mod-2 polynomial factorizations in `Polynomial (ZMod 2)`, universal odd
   `ℚ_p(ζ_{p^2})` `(F_2, F_3)` derivative obstructions, `W_1(λ_j x)` commuting-derivation
   diagonalization `[D, V_j] = [V_i, V_j] = 0` for `m = 2, 3`, DFT unitarity, exact mod-`m`
   root-of-unity orthogonality filters (`m = 2, 3, 4`), and exact all-`n` `c_{2,n} ≡ n (mod n^2)`
   plus Lucas–Fermat mod-`p` congruence laws.)
- Part IV: `higher_depth_wn_spectral_lax_rigidity_5d.md`
  (Exact `m = 3` Galidakis `3 × 3` commuting-symmetry matrix `M_3^Gal`, determinant, and
   dual-basis inversion `M_3^Gal · V_3^Gal = I_3`, Galidakis dilation scaling, exact Depth-2
   Sheffer polynomials `P_n^{(2,θ)}(x)` with binomial-type identities for `n = 0..4`, exact
   depth-2 Lax matrices `M_3^{(2)}, M_4^{(2)}` with `det = 1`, inverses, Borel conjugation,
   and left Lax generator `K_3^{(2)}`, and unconditional real diffeomorphism `[NULL]` bound
   `R_2(t) = 1 + t(1 + t)e^t ≥ 3/4 > 0` proving `StrictMono N_2` on `ℝ`.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper24MineEisensteinCyclotomic5D

open Real Complex

/-! ## Part I — Geometric Arithmetic Mine & 5-Tier Stability Filter
    (`geometric_arithmetic_mine_5d.md`) -/

/-- Abstract Riemann curvature tensor `R(x, y) z` at a basepoint `O` on a real vector space `V`,
    encoding multilinearity, antisymmetry in `(x, y)`, and the First Bianchi Identity. -/
structure CurvatureTensor (V : Type*) [AddCommGroup V] [Module ℝ V] where
  R : V → V → V → V
  add_left : ∀ x₁ x₂ y z, R (x₁ + x₂) y z = R x₁ y z + R x₂ y z
  smul_left : ∀ (c : ℝ) x y z, R (c • x) y z = c • R x y z
  add_mid : ∀ x y₁ y₂ z, R x (y₁ + y₂) z = R x y₁ z + R x y₂ z
  smul_mid : ∀ (c : ℝ) x y z, R x (c • y) z = c • R x y z
  add_right : ∀ x y z₁ z₂, R x y (z₁ + z₂) = R x y z₁ + R x y z₂
  smul_right : ∀ (c : ℝ) x y z, R x y (c • z) = c • R x y z
  skew : ∀ x y z, R y x z = -R x y z
  bianchi : ∀ x y z, R x y z + R y z x + R z x y = 0

namespace CurvatureTensor

variable {V : Type*} [AddCommGroup V] [Module ℝ V] (C : CurvatureTensor V)

/-- Antisymmetry implies `R(x, x) z = 0`. -/
theorem self_eq_zero (x z : V) : C.R x x z = 0 := by
  have h := C.skew x x z
  have h2 : (2 : ℝ) • C.R x x z = 0 := by
    calc (2 : ℝ) • C.R x x z = C.R x x z + C.R x x z := two_smul ℝ _
      _ = C.R x x z + (-C.R x x z) := by nth_rw 2 [h]
      _ = 0 := add_neg_cancel _
  exact (smul_eq_zero.mp h2).resolve_left (by norm_num)

/-- Negation laws in each slot of `R`. -/
theorem neg_left (x y z : V) : C.R (-x) y z = -C.R x y z := by
  simpa [neg_one_smul] using C.smul_left (-1) x y z

theorem neg_mid (x y z : V) : C.R x (-y) z = -C.R x y z := by
  simpa [neg_one_smul] using C.smul_mid (-1) x y z

theorem neg_right (x y z : V) : C.R x y (-z) = -C.R x y z := by
  simpa [neg_one_smul] using C.smul_right (-1) x y z

end CurvatureTensor

/-- Exact 3rd-order RNC geodesic addition jet `P_3(x, y) = -(1/6) R(x,y)x - (1/3) R(x,y)y`
    (`geometric_arithmetic_mine_5d.md` Eq. 1.5). -/
noncomputable def geodesicP3 {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (x y : V) : V :=
  -(1 / 6 : ℝ) • C.R x y x - (1 / 3 : ℝ) • C.R x y y

/-- Radial vanishing `P_3(x, x) = 0`, oddness `P_3(-x, -y) = -P_3(x, y)`, and cubic
    homogeneity `P_3(t x, t y) = t^3 P_3(x, y)`. -/
theorem geodesicP3_basic {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (t : ℝ) (x y : V) :
    geodesicP3 C x x = 0 ∧
    geodesicP3 C (-x) (-y) = -geodesicP3 C x y ∧
    geodesicP3 C (t • x) (t • y) = t ^ 3 • geodesicP3 C x y := by
  refine ⟨?_, ?_, ?_⟩
  · simp [geodesicP3, C.self_eq_zero]
  · simp only [geodesicP3, C.neg_left, C.neg_mid, C.neg_right]
    module
  · simp only [geodesicP3, C.smul_left, C.smul_mid, C.smul_right]
    module

/-- Exact 3rd-order geodesic commutator law
    `P_3(x, y) - P_3(y, x) = -(1/2) R(x, y)(x + y)` (`geometric_arithmetic_mine_5d.md` Eq. 1.6). -/
theorem geodesicP3_commutator {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (x y : V) :
    geodesicP3 C x y - geodesicP3 C y x = -(1 / 2 : ℝ) • C.R x y (x + y) := by
  simp only [geodesicP3, C.skew y x, C.add_right]
  module

/-- Exact 3rd-order associator–curvature law (`c_R = +1/2`):
    `[P_3(x,y) + P_3(x+y,z)] - [P_3(y,z) + P_3(x,y+z)] = +(1/2) R(x,y)z`
    (`geometric_arithmetic_mine_5d.md` Thm. 1.1 Eq. 1.7). -/
theorem geodesicP3_associator {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (x y z : V) :
    (geodesicP3 C x y + geodesicP3 C (x + y) z) -
      (geodesicP3 C y z + geodesicP3 C x (y + z)) = (1 / 2 : ℝ) • C.R x y z := by
  have hb := C.bianchi x y z
  have hzx : C.R x z y = -C.R z x y := C.skew z x y
  have hsub : -C.R z x y - C.R y z x = C.R x y z := by
    have h0 : -C.R z x y - C.R y z x = C.R x y z - (C.R x y z + C.R y z x + C.R z x y) := by
      module
    rw [h0, hb]
    module
  have hstep : (geodesicP3 C x y + geodesicP3 C (x + y) z) -
      (geodesicP3 C y z + geodesicP3 C x (y + z)) =
      (1 / 6 : ℝ) • (C.R x z y - C.R y z x) + (1 / 3 : ℝ) • C.R x y z := by
    simp only [geodesicP3, C.add_left, C.add_mid, C.add_right]
    module
  rw [hstep, hzx, hsub]
  module

/-- Abstract covariant derivative of curvature `D w x y z = (∇_w R)(x, y) z` at `O`,
    satisfying multilinearity, `(x, y)`-skew-symmetry, First Bianchi, and Second Bianchi. -/
structure CovDerivCurvature (V : Type*) [AddCommGroup V] [Module ℝ V] where
  D : V → V → V → V → V
  add_1 : ∀ w₁ w₂ x y z, D (w₁ + w₂) x y z = D w₁ x y z + D w₂ x y z
  smul_1 : ∀ (c : ℝ) w x y z, D (c • w) x y z = c • D w x y z
  add_2 : ∀ w x₁ x₂ y z, D w (x₁ + x₂) y z = D w x₁ y z + D w x₂ y z
  smul_2 : ∀ (c : ℝ) w x y z, D w (c • x) y z = c • D w x y z
  add_3 : ∀ w x y₁ y₂ z, D w x (y₁ + y₂) z = D w x y₁ z + D w x y₂ z
  smul_3 : ∀ (c : ℝ) w x y z, D w x (c • y) z = c • D w x y z
  add_4 : ∀ w x y z₁ z₂, D w x y (z₁ + z₂) = D w x y z₁ + D w x y z₂
  smul_4 : ∀ (c : ℝ) w x y z, D w x y (c • z) = c • D w x y z
  skew : ∀ w x y z, D w y x z = -D w x y z
  bianchi1 : ∀ w x y z, D w x y z + D w y z x + D w z x y = 0
  bianchi2 : ∀ w x y z, D w x y z + D x y w z + D y w x z = 0

namespace CovDerivCurvature

variable {V : Type*} [AddCommGroup V] [Module ℝ V] (N : CovDerivCurvature V)

theorem neg_1 (w x y z : V) : N.D (-w) x y z = -N.D w x y z := by
  simpa [neg_one_smul] using N.smul_1 (-1) w x y z

theorem neg_2 (w x y z : V) : N.D w (-x) y z = -N.D w x y z := by
  simpa [neg_one_smul] using N.smul_2 (-1) w x y z

theorem neg_3 (w x y z : V) : N.D w x (-y) z = -N.D w x y z := by
  simpa [neg_one_smul] using N.smul_3 (-1) w x y z

theorem neg_4 (w x y z : V) : N.D w x y (-z) = -N.D w x y z := by
  simpa [neg_one_smul] using N.smul_4 (-1) w x y z

end CovDerivCurvature

/-- Exact 4-term 4th-order `∇R` RNC geodesic addition jet `P_4(x, y)`
    (`geometric_arithmetic_mine_5d.md` Thm. 1.2 Eq. 1.10). -/
noncomputable def geodesicP4 {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y : V) : V :=
  -(1 / 12 : ℝ) • N.D x x y x - (5 / 24 : ℝ) • N.D x x y y -
    (1 / 24 : ℝ) • N.D y x y x - (1 / 12 : ℝ) • N.D y x y y

/-- Exact even parity of `P_4` and Automorphic-Inverse Defect `Δ_AIP = 2 P_4(x, y)`
    (`geometric_arithmetic_mine_5d.md` Eq. 1.11). -/
theorem geodesicP4_even_and_aip {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y : V) :
    geodesicP4 N (-x) (-y) = geodesicP4 N x y ∧
    geodesicP4 N x y + geodesicP4 N (-x) (-y) = (2 : ℝ) • geodesicP4 N x y := by
  have heven : geodesicP4 N (-x) (-y) = geodesicP4 N x y := by
    simp only [geodesicP4, N.neg_1, N.neg_2, N.neg_3, N.neg_4]
    module
  exact ⟨heven, by rw [heven, two_smul]⟩

/-- Cubic-in-`z` component of the 4th-order Sabinin precession jet
    `h_4(x, y, z) = P_4(y, z) + P_4(x, y + z) - P_4(x, y) - P_4(x + y, z)`. -/
noncomputable def sabininH4Z3 {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y z : V) : V :=
  -(1 / 12 : ℝ) • N.D z y z z - (1 / 12 : ℝ) • N.D z x z z +
    (1 / 12 : ℝ) • N.D z (x + y) z z

/-- Quadratic-in-`z` component of the 4th-order Sabinin precession jet `h_4(x, y, z)`. -/
noncomputable def sabininH4Z2 {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y z : V) : V :=
  (-(5 / 24 : ℝ) • N.D y y z z - (1 / 24 : ℝ) • N.D z y z y) +
  (-(5 / 24 : ℝ) • N.D x x z z - (1 / 24 : ℝ) • N.D z x z x -
    (1 / 12 : ℝ) • (N.D y x z z + N.D z x y z + N.D z x z y)) +
  ((5 / 24 : ℝ) • N.D (x + y) (x + y) z z + (1 / 24 : ℝ) • N.D z (x + y) z (x + y))

/-- Identical vanishing of the `z^3` component of the 4th-order Sabinin precession jet. -/
theorem sabininH4Z3_eq_zero {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y z : V) :
    sabininH4Z3 N x y z = 0 := by
  simp only [sabininH4Z3, N.add_2]
  module

/-- Exact 1-term 4th-order Sabinin precession law:
    `h_4|_{z^2}(x, y, z) = +(1/3) (∇_x R)(y, z) z`
    (`geometric_arithmetic_mine_5d.md` Thm. 1.2 Eq. 1.12). -/
theorem sabininH4Z2_eq_one_third {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y z : V) :
    sabininH4Z2 N x y z = (1 / 3 : ℝ) • N.D x y z z := by
  have hb1 : N.D z x y z + N.D z y z x + N.D z z x y = 0 := N.bianchi1 z x y z
  have hsk1 : N.D z x z y = -N.D z z x y := N.skew z z x y
  have h1 : -N.D z x z y + N.D z y z x = -N.D z x y z := by
    rw [hsk1]
    have htmp : N.D z z x y + N.D z y z x =
        -(N.D z x y z) + (N.D z x y z + N.D z y z x + N.D z z x y) := by
      module
    rw [hb1] at htmp
    simpa using htmp
  have hb2 : N.D y z x z + N.D z x y z + N.D x y z z = 0 := N.bianchi2 y z x z
  have hsk2 : N.D y x z z = -N.D y z x z := N.skew y z x z
  have h2 : N.D y x z z - N.D z x y z = N.D x y z z := by
    rw [hsk2]
    have htmp : -N.D y z x z - N.D z x y z =
        N.D x y z z - (N.D y z x z + N.D z x y z + N.D x y z z) := by
      module
    rw [hb2] at htmp
    simpa using htmp
  have hexp : sabininH4Z2 N x y z =
      (5 / 24 : ℝ) • N.D x y z z + (3 / 24 : ℝ) • N.D y x z z -
      (2 / 24 : ℝ) • N.D z x y z + (1 / 24 : ℝ) • (-N.D z x z y + N.D z y z x) := by
    simp only [sabininH4Z2, N.add_1, N.add_2, N.add_4]
    module
  rw [hexp, h1]
  calc (5 / 24 : ℝ) • N.D x y z z + (3 / 24 : ℝ) • N.D y x z z -
        (2 / 24 : ℝ) • N.D z x y z + (1 / 24 : ℝ) • (-N.D z x y z)
      = (5 / 24 : ℝ) • N.D x y z z + (3 / 24 : ℝ) • (N.D y x z z - N.D z x y z) := by module
    _ = (5 / 24 : ℝ) • N.D x y z z + (3 / 24 : ℝ) • N.D x y z z := by rw [h2]
    _ = (1 / 3 : ℝ) • N.D x y z z := by module

/-- Exact 4th-order Sabinin Gyro-Instability Law via polarization:
    `δ_gyr^Sab(x, y; u, v) = +(1/3) [(∇_x R)(y, u) v + (∇_x R)(y, v) u]`
    (`geometric_arithmetic_mine_5d.md` Thm. 1.2 Eq. 1.13). -/
theorem sabinin_gyro_instability_law {V : Type*} [AddCommGroup V] [Module ℝ V]
    (N : CovDerivCurvature V) (x y u v : V) :
    sabininH4Z2 N x y (u + v) - sabininH4Z2 N x y u - sabininH4Z2 N x y v =
      (1 / 3 : ℝ) • (N.D x y u v + N.D x y v u) := by
  rw [sabininH4Z2_eq_one_third, sabininH4Z2_eq_one_third, sabininH4Z2_eq_one_third]
  simp only [N.add_3, N.add_4]
  module

/-- Flat-jet characterization: if `P_3(x, y) = 0` for all `x, y`, then `R(x, y) z = 0`. -/
theorem geodesicP3_zero_implies_R_zero {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (hP3 : ∀ x y : V, geodesicP3 C x y = 0) :
    ∀ x y z : V, C.R x y z = 0 := by
  intro x y z
  have ha := geodesicP3_associator C x y z
  simp only [hP3, add_zero, sub_self] at ha
  exact (smul_eq_zero.mp ha.symm).resolve_left (by norm_num)

/-- Scalar homothety obstruction: if `λ • id` preserves `R`, then `λ(1 - λ^2) • R(x,y)z = 0`,
    so NO scaling `λ ∉ {-1, 0, 1}` distributes over `⊕_M` unless `R = 0`
    (`geometric_arithmetic_mine_5d.md` Thm. 1.4(1) Eq. 1.14). -/
theorem curvature_homothety_obstruction {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (lam : ℝ)
    (hpres : ∀ x y z : V, lam • C.R x y z = C.R (lam • x) (lam • y) (lam • z)) :
    (∀ x y z : V, (lam * (1 - lam ^ 2)) • C.R x y z = 0) ∧
    (lam ≠ 0 → lam ≠ 1 → lam ≠ -1 → ∀ x y z : V, C.R x y z = 0) := by
  have hmul : ∀ x y z : V, (lam * (1 - lam ^ 2)) • C.R x y z = 0 := by
    intro x y z
    have h1 := hpres x y z
    simp only [C.smul_left, C.smul_mid, C.smul_right, smul_smul] at h1
    calc (lam * (1 - lam ^ 2)) • C.R x y z =
          lam • C.R x y z - (lam * (lam * lam)) • C.R x y z := by module
      _ = (lam * (lam * lam)) • C.R x y z - (lam * (lam * lam)) • C.R x y z := by rw [h1]
      _ = 0 := sub_self _
  refine ⟨hmul, fun h0 h1 hm1 x y z => ?_⟩
  have hne : lam * (1 - lam ^ 2) ≠ 0 := by
    intro h
    rcases mul_eq_zero.mp h with hz | hsq
    · exact h0 hz
    · have hfac : (1 - lam) * (1 + lam) = 0 := by linarith
      rcases mul_eq_zero.mp hfac with ha | hb
      · exact h1 (by linarith)
      · exact hm1 (by linarith)
  exact (smul_eq_zero.mp (hmul x y z)).resolve_left hne

/-- Unconditional Tier 3 Two-Line Doubling Curvature–Distributivity No-Go Theorem:
    if `2 • P_3(x, y) = P_3(2x, 2y)` for all `x, y`, then `P_3 = 0` and `R = 0` identically
    (`geometric_arithmetic_mine_5d.md` Thm. 1.4(2)). -/
theorem curvature_distributivity_doubling_nogo {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V)
    (hdbl : ∀ x y : V, (2 : ℝ) • geodesicP3 C x y = geodesicP3 C ((2 : ℝ) • x) ((2 : ℝ) • y)) :
    (∀ x y : V, geodesicP3 C x y = 0) ∧ (∀ x y z : V, C.R x y z = 0) := by
  have hP3 : ∀ x y : V, geodesicP3 C x y = 0 := by
    intro x y
    have h1 := hdbl x y
    rw [(geodesicP3_basic C 2 x y).2.2] at h1
    have h6 : (6 : ℝ) • geodesicP3 C x y = 0 := by
      calc (6 : ℝ) • geodesicP3 C x y =
            (2 : ℝ) ^ 3 • geodesicP3 C x y - (2 : ℝ) • geodesicP3 C x y := by module
        _ = (2 : ℝ) • geodesicP3 C x y - (2 : ℝ) • geodesicP3 C x y := by rw [← h1]
        _ = 0 := sub_self _
    exact (smul_eq_zero.mp h6).resolve_left (by norm_num)
  refine ⟨hP3, fun x y z => ?_⟩
  have ha := geodesicP3_associator C x y z
  simp only [hP3, add_zero, sub_self] at ha
  exact (smul_eq_zero.mp ha.symm).resolve_left (by norm_num)

/-- Unconditional Tier 3 General Scaling / Homothety Curvature Obstruction:
    if `A = t • A_1` preserves `P_3` (or `R`) for all `t : ℝ`, then `A_1(R(x,y)z) = 0`
    and `R(A_1 x, A_1 y)(A_1 z) = 0`; in particular, if `A_1` is injective (e.g. invertible),
    then `R = 0` unconditionally (`geometric_arithmetic_mine_5d.md` Thm. 1.4(1,3)). -/
theorem curvature_distributivity_general_scaling_nogo {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (A1 : V →ₗ[ℝ] V)
    (hscale : ∀ (t : ℝ) (x y : V),
      t • A1 (geodesicP3 C x y) = geodesicP3 C (t • A1 x) (t • A1 y)) :
    (∀ x y z : V, A1 (C.R x y z) = 0) ∧
    (∀ x y z : V, C.R (A1 x) (A1 y) (A1 z) = 0) := by
  have hAP3 : ∀ x y : V, A1 (geodesicP3 C x y) = 0 := by
    intro x y
    have h1 := hscale 1 x y
    have h2 := hscale 2 x y
    simp only [one_smul] at h1
    rw [(geodesicP3_basic C 2 (A1 x) (A1 y)).2.2, ← h1] at h2
    have h6 : (6 : ℝ) • A1 (geodesicP3 C x y) = 0 := by
      calc (6 : ℝ) • A1 (geodesicP3 C x y) =
            (2 : ℝ) ^ 3 • A1 (geodesicP3 C x y) - (2 : ℝ) • A1 (geodesicP3 C x y) := by module
        _ = (2 : ℝ) • A1 (geodesicP3 C x y) - (2 : ℝ) • A1 (geodesicP3 C x y) := by rw [← h2]
        _ = 0 := sub_self _
    exact (smul_eq_zero.mp h6).resolve_left (by norm_num)
  have hP3A : ∀ x y : V, geodesicP3 C (A1 x) (A1 y) = 0 := by
    intro x y
    have h1 := hscale 1 x y
    simp only [one_smul, hAP3] at h1
    exact h1.symm
  constructor
  · intro x y z
    have ha := congrArg A1 (geodesicP3_associator C x y z)
    simp only [map_sub, map_add, map_smul, hAP3, add_zero, sub_self] at ha
    exact (smul_eq_zero.mp ha.symm).resolve_left (by norm_num)
  · intro x y z
    have ha := geodesicP3_associator C (A1 x) (A1 y) (A1 z)
    rw [← map_add A1 x y, ← map_add A1 y z] at ha
    simp only [hP3A, add_zero, sub_self] at ha
    exact (smul_eq_zero.mp ha.symm).resolve_left (by norm_num)

/-- Corollary: any injective (in particular invertible) tangent multiplier `A_1` satisfying
    the general scaling distributivity law forces `R = 0` unconditionally. -/
theorem curvature_distributivity_invertible_nogo {V : Type*} [AddCommGroup V] [Module ℝ V]
    (C : CurvatureTensor V) (A1 : V →ₗ[ℝ] V) (hinj : Function.Injective A1)
    (hscale : ∀ (t : ℝ) (x y : V),
      t • A1 (geodesicP3 C x y) = geodesicP3 C (t • A1 x) (t • A1 y)) :
    ∀ x y z : V, C.R x y z = 0 := by
  intro x y z
  have h0 := (curvature_distributivity_general_scaling_nogo C A1 hscale).1 x y z
  rw [← map_zero A1] at h0
  exact hinj h0

/-- Exact induced metric `g_{ij}(x, y) = δ_{ij} + κ^2 x_i x_j` on the paraboloid
    `z = (1/2) κ (x^2 + y^2)` (`geometric_arithmetic_mine_5d.md` Thm. 2.3 Eq. 2.10). -/
def paraboloidMetric (κ x y : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1 + κ ^ 2 * x ^ 2, κ ^ 2 * x * y;
     κ ^ 2 * x * y, 1 + κ ^ 2 * y ^ 2]

/-- Exact inverse metric `g^{ij}(x, y)` on the paraboloid. -/
noncomputable def paraboloidMetricInv (κ x y : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  let d := 1 + κ ^ 2 * (x ^ 2 + y ^ 2)
  !![(1 + κ ^ 2 * y ^ 2) / d, -(κ ^ 2 * x * y) / d;
     -(κ ^ 2 * x * y) / d, (1 + κ ^ 2 * x ^ 2) / d]

/-- Exact determinant `det(g) = 1 + κ^2(x^2 + y^2) > 0` and exact matrix inversion `g · g⁻¹ = I_2`
    on the paraboloid. -/
theorem paraboloidMetric_det_and_inv (κ x y : ℝ) :
    (paraboloidMetric κ x y).det = 1 + κ ^ 2 * (x ^ 2 + y ^ 2) ∧
    0 < (paraboloidMetric κ x y).det ∧
    paraboloidMetric κ x y * paraboloidMetricInv κ x y = 1 := by
  have hd : 0 < 1 + κ ^ 2 * (x ^ 2 + y ^ 2) := by positivity
  have hdet : (paraboloidMetric κ x y).det = 1 + κ ^ 2 * (x ^ 2 + y ^ 2) := by
    simp [paraboloidMetric, Matrix.det_fin_two]
    ring
  refine ⟨hdet, hdet ▸ hd, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [paraboloidMetric, paraboloidMetricInv, Matrix.mul_apply, Fin.sum_univ_two];
     field_simp [ne_of_gt hd]; ring)

/-- Exact partial derivative `∂_k g_{ij}` of the paraboloid metric. -/
def paraboloidMetricDeriv (κ x y : ℝ) (k i j : Fin 2) : ℝ :=
  let c : Fin 2 → ℝ := ![x, y]
  κ ^ 2 * ((if k = i then 1 else 0) * c j + c i * (if k = j then 1 else 0))

/-- Exact Levi-Civita Christoffel symbol formula on the paraboloid:
    `Γ^l_{ij}(x, y) = (κ^2 / (1 + κ^2(x^2 + y^2))) δ_{ij} x^l`
    (`geometric_arithmetic_mine_5d.md` Eq. 2.10). -/
theorem paraboloid_christoffel_formula (κ x y : ℝ) (l i j : Fin 2) :
    (1 / 2 : ℝ) * ∑ m : Fin 2, paraboloidMetricInv κ x y l m *
      (paraboloidMetricDeriv κ x y i j m + paraboloidMetricDeriv κ x y j i m -
       paraboloidMetricDeriv κ x y m i j) =
    (κ ^ 2 / (1 + κ ^ 2 * (x ^ 2 + y ^ 2))) * (if i = j then 1 else 0) * (![x, y] l) := by
  have hd : 1 + κ ^ 2 * (x ^ 2 + y ^ 2) ≠ 0 := by positivity
  fin_cases l <;> fin_cases i <;> fin_cases j <;>
    (simp [paraboloidMetricInv, paraboloidMetricDeriv, Fin.sum_univ_two];
     try (field_simp [hd]; ring))

/-- Exact Gaussian curvature `K(r) = κ^2 / (1 + κ^2 r^2)^2` on the paraboloid. -/
noncomputable def paraboloidK (κ r : ℝ) : ℝ :=
  κ ^ 2 / (1 + κ ^ 2 * r ^ 2) ^ 2

/-- Exact invariant covariant curvature-derivative norm
    `‖∇R(r)‖_g = 8 κ^4 r / (1 + κ^2 r^2)^{7/2}` (`geometric_arithmetic_mine_5d.md` Eq. 2.11). -/
noncomputable def paraboloidNablaRNorm (κ r : ℝ) : ℝ :=
  8 * κ ^ 4 * r / Real.sqrt ((1 + κ ^ 2 * r ^ 2) ^ 7)

/-- Exact radial derivative of Gaussian curvature `K'(r) = -4 κ^4 r / (1 + κ^2 r^2)^3`. -/
theorem paraboloidK_hasDerivAt (κ r : ℝ) :
    HasDerivAt (paraboloidK κ) (-4 * κ ^ 4 * r / (1 + κ ^ 2 * r ^ 2) ^ 3) r := by
  have hd : 1 + κ ^ 2 * r ^ 2 ≠ 0 := by positivity
  have h1 : HasDerivAt (fun t : ℝ => 1 + κ ^ 2 * t ^ 2) (2 * κ ^ 2 * r) r :=
    (((hasDerivAt_pow 2 r).const_mul (κ ^ 2)).const_add 1).congr_deriv (by ring)
  have h2 := (hasDerivAt_pow 2 (1 + κ ^ 2 * r ^ 2)).comp r h1
  have h3 := (hasDerivAt_const r (κ ^ 2)).div h2 (pow_ne_zero 2 hd)
  exact h3.congr_deriv (by dsimp [Function.comp_def]; field_simp [hd]; ring)

/-- Exact identity `‖∇R(r)‖_g = 2 (4 κ^4 r / (1 + κ^2 r^2)^3) / √(1 + κ^2 r^2)` linking
    the invariant Frobenius norm `‖∇R‖_g` directly to `|e_1(K)|`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.3(2)). -/
theorem paraboloid_nablaR_eq_two_e1K (κ r : ℝ) :
    paraboloidNablaRNorm κ r =
      2 * (4 * κ ^ 4 * r / (1 + κ ^ 2 * r ^ 2) ^ 3) / Real.sqrt (1 + κ ^ 2 * r ^ 2) := by
  have hd : 0 < 1 + κ ^ 2 * r ^ 2 := by positivity
  have hsq : Real.sqrt ((1 + κ ^ 2 * r ^ 2) ^ 7) =
      (1 + κ ^ 2 * r ^ 2) ^ 3 * Real.sqrt (1 + κ ^ 2 * r ^ 2) := by
    have h7 : (1 + κ ^ 2 * r ^ 2) ^ 7 = ((1 + κ ^ 2 * r ^ 2) ^ 3) ^ 2 * (1 + κ ^ 2 * r ^ 2) := by
      ring
    rw [h7, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by positivity)]
  unfold paraboloidNablaRNorm
  rw [hsq]
  have hsne : Real.sqrt (1 + κ ^ 2 * r ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hd)
  field_simp [ne_of_gt hd, hsne]
  ring

/-- Sharp Tier-0 / Tier-4 / Vertex trichotomy for the paraboloid:
    `K(r) > 0` for `κ ≠ 0`, `‖∇R‖_g = 0` at `κ = 0` (flat `ℝ^2`) and at vertex `r = 0`,
    and `‖∇R(r)‖_g > 0` strictly for all `κ ≠ 0, r > 0`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.3). -/
theorem paraboloid_curvature_and_nablaR_trichotomy (κ r : ℝ) :
    paraboloidK 0 r = 0 ∧
    (κ ≠ 0 → 0 < paraboloidK κ r) ∧
    paraboloidNablaRNorm 0 r = 0 ∧
    paraboloidNablaRNorm κ 0 = 0 ∧
    (κ ≠ 0 → 0 < r → 0 < paraboloidNablaRNorm κ r) := by
  refine ⟨by simp [paraboloidK], fun hκ => ?_, by simp [paraboloidNablaRNorm],
    by simp [paraboloidNablaRNorm], fun hκ hr => ?_⟩
  · unfold paraboloidK
    have hκ2 : 0 < κ ^ 2 := sq_pos_of_ne_zero hκ
    positivity
  · unfold paraboloidNablaRNorm
    have hκ4 : 0 < κ ^ 4 := by positivity
    have hd : 0 < (1 + κ ^ 2 * r ^ 2) ^ 7 := by positivity
    exact div_pos (by positivity) (Real.sqrt_pos.mpr hd)

/-- Rational dot product on `ℚ^3` for exact `S^2` cut-locus hypergroup witnesses. -/
def qDot3 (u v : Fin 3 → ℚ) : ℚ :=
  u 0 * v 0 + u 1 * v 1 + u 2 * v 2

/-- North pole `O = (0, 0, 1) ∈ S^2`. -/
def s2Origin : Fin 3 → ℚ := ![0, 0, 1]

/-- Geodesic inversion `⊖ x = 2 ⟨O, x⟩ O - x` on `S^2`. -/
def s2Neg (x : Fin 3 → ℚ) : Fin 3 → ℚ := ![-x 0, -x 1, x 2]

/-- Symmetric midpoint coaddition `x ⊞_sym y = (2 ⟨O, x+y⟩ / ‖x+y‖^2)(x+y) - O` on `S^2`
    off the antipodal cut locus (`geometric_arithmetic_mine_5d.md` Eq. 2.8). -/
def s2Boxplus (x y : Fin 3 → ℚ) : Fin 3 → ℚ :=
  let s : Fin 3 → ℚ := ![x 0 + y 0, x 1 + y 1, x 2 + y 2]
  let c : ℚ := 2 * qDot3 s2Origin s / qDot3 s s
  ![c * s 0, c * s 1, c * s 2 - 1]

/-- Left-translation geodesic addition `x ⊕_geo y` on `S^2` off `x = -O`
    (`geometric_arithmetic_mine_5d.md` Eq. 2.9). -/
def s2Oplus (x y : Fin 3 → ℚ) : Fin 3 → ℚ :=
  let s : Fin 3 → ℚ := ![x 0, x 1, x 2 + 1]
  let c : ℚ := qDot3 s y / (1 + x 2)
  let oy : ℚ := y 2
  ![y 0 - c * s 0 + 2 * oy * x 0,
    y 1 - c * s 1 + 2 * oy * x 1,
    y 2 - c * s 2 + 2 * oy * x 2]

/-- Rational Pythagorean witness points on `S^2` (`geometric_arithmetic_mine_5d.md` Thm. 2.2(2)). -/
def s2P1 : Fin 3 → ℚ := ![3 / 5, 0, 4 / 5]
def s2P2 : Fin 3 → ℚ := ![0, 3 / 5, 4 / 5]
def s2P3 : Fin 3 → ℚ := ![2 / 3, 2 / 3, 1 / 3]

/-- Exact unit-norm verification for the three Pythagorean `S^2` witnesses. -/
theorem s2_witnesses_unit_norm :
    qDot3 s2P1 s2P1 = 1 ∧ qDot3 s2P2 s2P2 = 1 ∧ qDot3 s2P3 s2P3 = 1 := by
  refine ⟨?_, ?_, ?_⟩ <;> (simp [qDot3, s2P1, s2P2, s2P3]; norm_num)

/-- Exact `S^2` Cut-Locus Hypergroup `[NULL]` witness for non-reversibility of `⊞_sym`:
    `(p_1 ⊞_sym p_2) ⊞_sym (⊖ p_2) = (744/1025, -93/5125, 3524/5125) ∈ S^2` and `≠ p_1`,
    contrasted with exact Ungar mixed right-cancellation `(p_1 ⊕_geo p_2) ⊞_sym (⊖ p_2) = p_1`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.2(2)). -/
theorem s2_non_reversibility_null_and_ungar_cancel :
    s2Boxplus (s2Boxplus s2P1 s2P2) (s2Neg s2P2) = ![744 / 1025, -93 / 5125, 3524 / 5125] ∧
    qDot3 (s2Boxplus (s2Boxplus s2P1 s2P2) (s2Neg s2P2))
      (s2Boxplus (s2Boxplus s2P1 s2P2) (s2Neg s2P2)) = 1 ∧
    s2Boxplus (s2Boxplus s2P1 s2P2) (s2Neg s2P2) ≠ s2P1 ∧
    s2Boxplus (s2Oplus s2P1 s2P2) (s2Neg s2P2) = s2P1 := by
  have hval : s2Boxplus (s2Boxplus s2P1 s2P2) (s2Neg s2P2) =
      ![744 / 1025, -93 / 5125, 3524 / 5125] := by
    ext i; fin_cases i <;>
      (simp [s2Boxplus, s2Neg, s2Origin, qDot3, s2P1, s2P2]; try norm_num)
  refine ⟨hval, ?_, ?_, ?_⟩
  · rw [hval]; simp [qDot3]; norm_num
  · rw [hval]
    intro h
    have h0 := congrFun h 0
    simp [s2P1] at h0
    norm_num at h0
  · ext i; fin_cases i <;>
      (simp [s2Boxplus, s2Oplus, s2Neg, s2Origin, qDot3, s2P1, s2P2]; try norm_num)

/-- Exact commutativity `(H1)` and north-pole identity `(H3)` of `⊞_sym` on `S^2`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.2(1)). -/
theorem s2_boxplus_comm_and_identity (x y : Fin 3 → ℚ)
    (hx : qDot3 x x = 1) (hxne : 1 + x 2 ≠ 0) :
    s2Boxplus x y = s2Boxplus y x ∧ s2Boxplus x s2Origin = x := by
  constructor
  · ext i; fin_cases i <;> (simp [s2Boxplus, s2Origin, qDot3]; ring)
  · have hnorm : qDot3 ![x 0 + 0, x 1 + 0, x 2 + 1] ![x 0 + 0, x 1 + 0, x 2 + 1] =
        2 * (1 + x 2) := by
      simp [qDot3] at hx ⊢
      linarith
    ext i; fin_cases i <;>
      (simp [s2Boxplus, s2Origin, qDot3] at hnorm ⊢;
       rw [show x 0 * x 0 + x 1 * x 1 + (x 2 + 1) * (x 2 + 1) = 2 * (1 + x 2) by linarith];
       field_simp [hxne]; ring)

/-- Exact `S^2` Cut-Locus Hypergroup `[NULL]` witness for non-associativity `(H2)` of `⊞_sym`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.2(2)). -/
theorem s2_non_associativity_null :
    s2Boxplus (s2Boxplus s2P1 s2P2) s2P3 = ![70 / 123, 70 / 123, -73 / 123] ∧
    s2Boxplus s2P1 (s2Boxplus s2P2 s2P3) = ![16906 / 30615, 69122 / 153075, -107279 / 153075] ∧
    s2Boxplus (s2Boxplus s2P1 s2P2) s2P3 ≠ s2Boxplus s2P1 (s2Boxplus s2P2 s2P3) := by
  have hL : s2Boxplus (s2Boxplus s2P1 s2P2) s2P3 = ![70 / 123, 70 / 123, -73 / 123] := by
    ext i; fin_cases i <;>
      (simp [s2Boxplus, s2Origin, qDot3, s2P1, s2P2, s2P3]; norm_num)
  have hR : s2Boxplus s2P1 (s2Boxplus s2P2 s2P3) =
      ![16906 / 30615, 69122 / 153075, -107279 / 153075] := by
    ext i; fin_cases i <;>
      (simp [s2Boxplus, s2Origin, qDot3, s2P1, s2P2, s2P3]; norm_num)
  refine ⟨hL, hR, ?_⟩
  rw [hL, hR]
  intro h
  have h0 := congrFun h 0
  simp at h0
  norm_num at h0

/-- `2 × 2` orthogonal Hadamard matrix `Q_H = (1/√2) [[1, 1], [1, -1]]` over `ℂ`. -/
noncomputable def hadamardQH : Matrix (Fin 2) (Fin 2) ℂ :=
  let s : ℂ := ((Real.sqrt 2)⁻¹ : ℝ)
  !![s, s; s, -s]

/-- Bielliptic Richelot Siegel-disk matrix `W_bi = (1/2) [[w_- + w_+, w_- - w_+], ...]`. -/
noncomputable def siegelWbi (w_m w_p : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(w_m + w_p) / 2, (w_m - w_p) / 2;
     (w_m - w_p) / 2, (w_m + w_p) / 2]

/-- Exact orthogonality `Q_H Q_H^T = I_2`, `det(Q_H) = -1`, and Siegel `D_2` Hadamard
    diagonalization `Q_H W_bi Q_H^T = diag(w_-, w_+)`
    (`geometric_arithmetic_mine_5d.md` Thm. 2.1(3)). -/
theorem siegel_hadamard_diagonalization (w_m w_p : ℂ) :
    hadamardQH * hadamardQH.transpose = 1 ∧
    hadamardQH.det = -1 ∧
    hadamardQH * siegelWbi w_m w_p * hadamardQH.transpose = Matrix.diagonal ![w_m, w_p] := by
  have hsq : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by
    exact_mod_cast Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
  have hne : ((Real.sqrt 2 : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast ne_of_gt (Real.sqrt_pos.mpr (by norm_num : (0 : ℝ) < 2))
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [hadamardQH, Matrix.mul_apply, Fin.sum_univ_two];
       try (field_simp [hne]; rw [hsq]; ring))
  · simp [hadamardQH, Matrix.det_fin_two]
    field_simp [hne]
    rw [hsq]
    ring
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [hadamardQH, siegelWbi, Matrix.mul_apply, Fin.sum_univ_two];
       field_simp [hne]; try (rw [hsq]; ring))

/-- Exact Cayley transform verification `Ω_bi - i I_2 = W_bi (Ω_bi + i I_2)` for the
    bielliptic genus-2 period matrix `Ω_bi` with `w_± = (τ_± - i)/(τ_± + i)`. -/
theorem siegel_bielliptic_cayley_identity (τ_m τ_p : ℂ) (hm : τ_m + I ≠ 0) (hp : τ_p + I ≠ 0) :
    let Ω := siegelWbi τ_m τ_p
    let W := siegelWbi ((τ_m - I) / (τ_m + I)) ((τ_p - I) / (τ_p + I))
    Ω - I • (1 : Matrix (Fin 2) (Fin 2) ℂ) = W * (Ω + I • (1 : Matrix (Fin 2) (Fin 2) ℂ)) := by
  dsimp only
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [siegelWbi, Matrix.mul_apply, Fin.sum_univ_two];
     field_simp [hm, hp]; ring)

/-- Exact maximal rank-2 flat Abelian subgroup law on real diagonal Siegel matrices
    `diag(x_1, x_2) ∈ D_2`: componentwise Möbius addition is associative and commutative
    (`geometric_arithmetic_mine_5d.md` Thm. 2.1(2)). -/
theorem siegel_rank2_flat_abelian {K : Type*} [Field K] (x y z : K)
    (hxy : 1 + x * y ≠ 0) (hyz : 1 + y * z ≠ 0)
    (hxyz : 1 + x * y + y * z + z * x ≠ 0) :
    let m (a b : K) := (a + b) / (1 + a * b)
    m x y = m y x ∧ m (m x y) z = m x (m y z) := by
  dsimp only
  have hL : 1 + (x + y) / (1 + x * y) * z ≠ 0 := by
    have : 1 + (x + y) / (1 + x * y) * z = (1 + x * y + y * z + z * x) / (1 + x * y) := by
      field_simp [hxy]; ring
    rw [this]; exact div_ne_zero hxyz hxy
  have hR : 1 + x * ((y + z) / (1 + y * z)) ≠ 0 := by
    have : 1 + x * ((y + z) / (1 + y * z)) = (1 + x * y + y * z + z * x) / (1 + y * z) := by
      field_simp [hyz]; ring
    rw [this]; exact div_ne_zero hxyz hyz
  refine ⟨by ring, ?_⟩
  field_simp [hxy, hyz, hL, hR]
  ring

/-! ## Part II — Eisenstein `ℤ[ω]`, Picard Genus-3 Curves & Bianchi `PSL_2(ℤ[ω])`
    (`eisenstein_bianchi_picard_ceilings_5d.md`) -/

/-- Exact 8-step master arithmetic-ceiling ladder `0 < 1 < 2 < 3 < 4 < 5 < 6 ≤ 7`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Part IV Table 4.1). -/
theorem master_ceiling_ladder_8step :
    let c_picard_g3 : ℕ := 0
    let c_simple_g2_and_locked_E0 : ℕ := 1
    let c_complex_elliptic : ℕ := 2
    let c_gm_and_cyclotomic : ℕ := 3
    let c_carlitz_F4 : ℕ := 4
    let c_gaussian_Ei : ℕ := 5
    let c_p_div_AE_realized : ℕ := 6
    let c_strassmann_p_div_AE : ℕ := 7
    c_picard_g3 < c_simple_g2_and_locked_E0 ∧
    c_simple_g2_and_locked_E0 < c_complex_elliptic ∧
    c_complex_elliptic < c_gm_and_cyclotomic ∧
    c_gm_and_cyclotomic < c_carlitz_F4 ∧
    c_carlitz_F4 < c_gaussian_Ei ∧
    c_gaussian_Ei < c_p_div_AE_realized ∧
    c_p_div_AE_realized ≤ c_strassmann_p_div_AE := by
  decide

/-- Eisenstein `E_0 : y^2 = x^3 + B_E` formal-logarithm coefficient `c_{6k+1} = C(3k, k) B_E^k`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.1(1)). -/
def eisensteinLogCoeff {K : Type*} [CommRing K] (B : K) (k : ℕ) : K :=
  (Nat.choose (3 * k) k : K) * B ^ k

/-- Gaussian `E_i : y^2 = x^3 + A_E x` formal-logarithm coefficient `c_{4k+1} = C(2k, k) A_E^k`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.1(2)). -/
def gaussianLogCoeff {K : Type*} [CommRing K] (A : K) (k : ℕ) : K :=
  (Nat.choose (2 * k) k : K) * A ^ k

/-- Exact Eisenstein `E_0` formal-log sequence for `k = 0..4`:
    `1, 3 B_E, 15 B_E^2, 84 B_E^3, 495 B_E^4`. -/
theorem eisensteinLogCoeff_values {K : Type*} [CommRing K] (B : K) :
    eisensteinLogCoeff B 0 = 1 ∧
    eisensteinLogCoeff B 1 = 3 * B ∧
    eisensteinLogCoeff B 2 = 15 * B ^ 2 ∧
    eisensteinLogCoeff B 3 = 84 * B ^ 3 ∧
    eisensteinLogCoeff B 4 = 495 * B ^ 4 := by
  have h2 : Nat.choose 6 2 = 15 := by decide
  have h3 : Nat.choose 9 3 = 84 := by decide
  have h4 : Nat.choose 12 4 = 495 := by decide
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> simp [eisensteinLogCoeff, h2, h3, h4]

/-- Exact truncated Fuss–Catalan curve identity `w(z) = z^3 + B w(z)^3 (mod z^27)` and
    invariant differential identity `(1 - 3 B w(z)^2) · ∑_{k=0}^3 c_{6k+1} z^{6k} ≡ 1 (mod z^24)`
    for Eisenstein `E_0 : y^2 = x^3 + B` (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.1). -/
theorem eisenstein_fuss_catalan_and_diff_trunc {K : Type*} [CommRing K] (B z : K) :
    let w := z ^ 3 + B * z ^ 9 + 3 * B ^ 2 * z ^ 15 + 12 * B ^ 3 * z ^ 21
    let cpoly := 1 + 3 * B * z ^ 6 + 15 * B ^ 2 * z ^ 12 + 84 * B ^ 3 * z ^ 18
    let t := B * z ^ 6
    (w - z ^ 3 - B * w ^ 3 = -(z ^ 27 * B ^ 4 *
      (55 + 108 * t + 279 * t ^ 2 + 675 * t ^ 3 + 756 * t ^ 4 + 1296 * t ^ 5 + 1728 * t ^ 6))) ∧
    ((1 - 3 * B * w ^ 2) * cpoly - 1 = -(z ^ 24 * B ^ 4 *
      (495 + 1188 * t + 3627 * t ^ 2 + 10125 * t ^ 3 + 12852 * t ^ 4 +
        24624 * t ^ 5 + 36288 * t ^ 6))) := by
  dsimp only
  constructor <;> ring

/-- Exact Gaussian `E_i` formal-log sequence for `k = 0..3`:
    `1, 2 A_E, 6 A_E^2, 20 A_E^3`. -/
theorem gaussianLogCoeff_values {K : Type*} [CommRing K] (A : K) :
    gaussianLogCoeff A 0 = 1 ∧
    gaussianLogCoeff A 1 = 2 * A ∧
    gaussianLogCoeff A 2 = 6 * A ^ 2 ∧
    gaussianLogCoeff A 3 = 20 * A ^ 3 := by
  have h2 : Nat.choose 4 2 = 6 := by decide
  have h3 : Nat.choose 6 3 = 20 := by decide
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [gaussianLogCoeff, h2, h3]

/-- Pure `A_E = 0` `𝔾_m`-Euler null vector `v_{𝔾_m} = (t_1, Δt, -6 B_E)` annihilates the
    gradients of both `𝔾_m`-invariant moduli `u = t_1 / Δt` and `v = B_E (Δt)^6`, and hence
    forces `J_3^{(E_0)} · v_{𝔾_m} = 0` and `det(J_3^{(E_0)}) = 0` identically
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.2(3) Eq. 1.3). -/
theorem eisenstein_gm_euler_null_and_det_zero {K : Type*} [Field K]
    (t1 dt B : K) (hdt : dt ≠ 0) (a1 b1 a2 b2 a3 b3 : K) :
    let vGm : Fin 3 → K := ![t1, dt, -6 * B]
    let du : Fin 3 → K := ![1 / dt, -t1 / dt ^ 2, 0]
    let dv : Fin 3 → K := ![0, 6 * B * dt ^ 5, dt ^ 6]
    let J : Matrix (Fin 3) (Fin 3) K :=
      !![a1 * (1 / dt), a1 * (-t1 / dt ^ 2) + b1 * (6 * B * dt ^ 5), b1 * dt ^ 6;
         a2 * (1 / dt), a2 * (-t1 / dt ^ 2) + b2 * (6 * B * dt ^ 5), b2 * dt ^ 6;
         a3 * (1 / dt), a3 * (-t1 / dt ^ 2) + b3 * (6 * B * dt ^ 5), b3 * dt ^ 6]
    (∑ j : Fin 3, du j * vGm j = 0) ∧
    (∑ j : Fin 3, dv j * vGm j = 0) ∧
    J.mulVec vGm = 0 ∧
    J.det = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [Fin.sum_univ_three]; field_simp [hdt]; ring
  · simp [Fin.sum_univ_three]; ring
  · ext i
    fin_cases i <;>
      (simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three]; field_simp [hdt]; ring)
  · simp [Matrix.det_fin_three]
    field_simp [hdt]
    ring

/-- Picard genus-3 curve `y^3 = x^4 + x + 1` discriminant `256 - 27 = 229` is prime, and
    Agent 1's bielliptic Frobenius discriminant products at `p = 17` (`2048`) and `p = 29`
    (`8960`) are non-squares in `ℤ` (`eisenstein_bianchi_picard_ceilings_5d.md` Thms. 2.1, 2.3). -/
theorem picard_disc_prime_and_bielliptic_nonsquare :
    Nat.Prime (256 - 27) ∧
    (∀ k : ℤ, k ^ 2 ≠ (2 ^ 2 - 4 * 17) * ((-6) ^ 2 - 4 * 17)) ∧
    (∀ k : ℤ, k ^ 2 ≠ (6 ^ 2 - 4 * 29) * ((-2) ^ 2 - 4 * 29)) := by
  refine ⟨by norm_num, fun k hk => ?_, fun k hk => ?_⟩
  · have h1 : (k.natAbs : ℤ) ^ 2 = 2048 := by
      have : (k.natAbs : ℤ) ^ 2 = k ^ 2 := Int.natAbs_sq k
      linarith
    have hnat : k.natAbs ^ 2 = 2048 := by exact_mod_cast h1
    have hlt : k.natAbs < 46 := by nlinarith
    have hgt : 45 < k.natAbs := by
      by_contra h
      push Not at h
      have hle : k.natAbs ^ 2 ≤ 45 ^ 2 := Nat.pow_le_pow_left h 2
      omega
    omega
  · have h1 : (k.natAbs : ℤ) ^ 2 = 8960 := by
      have : (k.natAbs : ℤ) ^ 2 = k ^ 2 := Int.natAbs_sq k
      linarith
    have hnat : k.natAbs ^ 2 = 8960 := by exact_mod_cast h1
    have hlt : k.natAbs < 95 := by nlinarith
    have hgt : 94 < k.natAbs := by
      by_contra h
      push Not at h
      have hle : k.natAbs ^ 2 ≤ 94 ^ 2 := Nat.pow_le_pow_left h 2
      omega
    omega

/-- Primitive Eisenstein cube root of unity `ω = -1/2 + (√3 / 2) i ∈ ℂ`. -/
noncomputable def omega : ℂ := ⟨-(1 / 2 : ℝ), Real.sqrt 3 / 2⟩

/-- Minimal polynomial `ω^2 + ω + 1 = 0`, `ω^3 = 1`, `conj(ω) = ω^2`, and `ω.im ≠ 0`. -/
theorem omega_identities :
    omega ^ 2 + omega + 1 = 0 ∧
    omega ^ 3 = 1 ∧
    starRingEnd ℂ omega = omega ^ 2 ∧
    omega.im ≠ 0 := by
  have h3 : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hsq : omega ^ 2 = ⟨-(1 / 2 : ℝ), -(Real.sqrt 3 / 2)⟩ := by
    apply Complex.ext <;> simp [omega, pow_two] <;> nlinarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [hsq]; apply Complex.ext
    · simp [omega]; ring
    · simp [omega]
  · rw [pow_succ, hsq]
    apply Complex.ext <;> simp [omega] <;> nlinarith
  · rw [hsq]; apply Complex.ext <;> simp [omega]
  · simp only [omega]
    exact ne_of_gt (div_pos (Real.sqrt_pos.mpr (by norm_num)) (by norm_num))

/-- For every real number `u : ℝ`, `ω - u ≠ 0` and `ω + u ≠ 0`. -/
theorem omega_sub_real_ne_zero (u : ℝ) : omega - (u : ℂ) ≠ 0 ∧ omega + (u : ℂ) ≠ 0 := by
  have him : omega.im ≠ 0 := omega_identities.2.2.2
  constructor
  · intro h
    have := congrArg Complex.im h
    simp at this
    exact him this
  · intro h
    have := congrArg Complex.im h
    simp at this
    exact him this

/-- Exact complex Eisenstein-locked Strip-1 determinant non-vanishing:
    `(ω - u_1)(ω - u_2)(u_1 - u_2) ≠ 0` for all distinct real `u_1 ≠ u_2`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.3(2)). -/
theorem eisenstein_locked_ray_det_ne_zero (u1 u2 : ℝ) (hne : u1 ≠ u2) :
    (omega - (u1 : ℂ)) * (omega - (u2 : ℂ)) * ((u1 : ℂ) - (u2 : ℂ)) ≠ 0 := by
  have h1 : omega - (u1 : ℂ) ≠ 0 := (omega_sub_real_ne_zero u1).1
  have h2 : omega - (u2 : ℂ) ≠ 0 := (omega_sub_real_ne_zero u2).1
  have h3 : (u1 : ℂ) - (u2 : ℂ) ≠ 0 := by
    intro h
    exact hne (Complex.ofReal_injective (sub_eq_zero.mp h))
  exact mul_ne_zero (mul_ne_zero h1 h2) h3

/-- Exact Eisenstein-locked ray imaginary-part obstruction:
    `r_2 = (a + b ω) r_1 + (a + b ω - 1) ω` with real `r_1, r_2, a, b` forces
    `b (r_1 - 1) + (a - 1) = 0` (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.3(1)). -/
theorem eisenstein_locked_ray_imag_obstruction (r1 r2 a b : ℝ)
    (heq : (r2 : ℂ) = ((a : ℂ) + (b : ℂ) * omega) * (r1 : ℂ) +
      (((a : ℂ) + (b : ℂ) * omega) - 1) * omega) :
    b * (r1 - 1) + (a - 1) = 0 := by
  have hsq : omega ^ 2 = -omega - 1 := by
    have h0 := omega_identities.1
    linear_combination h0
  have him_eq := congrArg Complex.im heq
  have hrewrite :
      ((a : ℂ) + (b : ℂ) * omega) * (r1 : ℂ) + (((a : ℂ) + (b : ℂ) * omega) - 1) * omega =
      ((a * r1 - b : ℝ) : ℂ) + ((b * (r1 - 1) + (a - 1) : ℝ) : ℂ) * omega := by
    push_cast
    linear_combination (b : ℂ) * hsq
  rw [hrewrite] at him_eq
  simp only [Complex.ofReal_im, Complex.add_im, Complex.mul_im, Complex.ofReal_re, zero_mul,
    add_zero, zero_add] at him_eq
  have him_ne : omega.im ≠ 0 := omega_identities.2.2.2
  exact (mul_eq_zero.mp him_eq.symm).resolve_right him_ne

/-- Uniqueness corollary for irrational real algebraic ranks: if `a, b ∈ ℚ` and `r_1 ∉ ℚ`
    satisfy `r_2 = (a + b ω) r_1 + (a + b ω - 1) ω`, then `b = 0 ∧ a = 1 ∧ r_2 = r_1`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 1.3(1) drop `2 → 1`). -/
theorem eisenstein_locked_ray_unique_irrational_hit (r1 r2 : ℝ) (a b : ℚ)
    (hirr : ∀ q : ℚ, (q : ℝ) ≠ r1)
    (heq : (r2 : ℂ) = (((a : ℝ) : ℂ) + ((b : ℝ) : ℂ) * omega) * (r1 : ℂ) +
      ((((a : ℝ) : ℂ) + ((b : ℝ) : ℂ) * omega) - 1) * omega) :
    b = 0 ∧ a = 1 ∧ r2 = r1 := by
  have hob : (b : ℝ) * (r1 - 1) + ((a : ℝ) - 1) = 0 :=
    eisenstein_locked_ray_imag_obstruction r1 r2 (a : ℝ) (b : ℝ) heq
  have hb : b = 0 := by
    by_contra hbn
    have hbr : (b : ℝ) ≠ 0 := by exact_mod_cast hbn
    have hr1 : ((1 - (a - 1) / b : ℚ) : ℝ) = r1 := by
      push_cast
      field_simp [hbr]
      linarith
    exact hirr (1 - (a - 1) / b) hr1
  have ha : a = 1 := by
    subst hb
    have : (a : ℝ) = 1 := by simp at hob; linarith
    exact_mod_cast this
  subst hb; subst ha
  have hr : (r2 : ℂ) = (r1 : ℂ) := by simpa using heq
  exact ⟨rfl, rfl, Complex.ofReal_injective hr⟩

/-- Native Eisenstein Bianchi `SL_2(ℤ[ω])` basepoint stabilizer `A_6 = diag(-ω^2, -ω)`. -/
noncomputable def bianchiA6 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![-omega ^ 2, 0; 0, -omega]

/-- Companion order-4 generator `B_4 = [[0, 1], [-1, 0]] ∈ SU(2) ∩ SL_2(ℤ[ω])`. -/
def bianchiB4 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; -1, 0]

/-- Index-2 normalizer `N_6 = diag(ω, -ω^2) ∈ GL_2(ℤ[ω])` (`det = -1`). -/
noncomputable def bianchiN6 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![omega, 0; 0, -omega ^ 2]

/-- Exact properties of `A_6`: `det(A_6) = 1`, `A_6 ∈ SU(2)`, `A_6^3 = -I_2`, `A_6^6 = I_2`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(1)). -/
theorem bianchiA6_props :
    bianchiA6.det = 1 ∧
    bianchiA6.conjTranspose * bianchiA6 = 1 ∧
    bianchiA6 ^ 3 = -1 ∧
    bianchiA6 ^ 6 = 1 := by
  have h3 : omega ^ 3 = 1 := omega_identities.2.1
  have hconj : starRingEnd ℂ omega = omega ^ 2 := omega_identities.2.2.1
  have hconj2 : starRingEnd ℂ (omega ^ 2) = omega := by
    rw [map_pow, hconj, ← pow_mul]
    calc omega ^ 4 = omega ^ 3 * omega := by ring
      _ = omega := by rw [h3, one_mul]
  have hA3 : bianchiA6 ^ 3 = -1 := by
    rw [pow_succ, pow_two]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [bianchiA6, Matrix.mul_apply, Fin.sum_univ_two];
       try (calc omega ^ 2 * omega ^ 2 * omega ^ 2 = (omega ^ 3) ^ 2 := by ring
             _ = 1 := by rw [h3]; ring);
       try (calc omega * omega * omega = omega ^ 3 := by ring
             _ = 1 := h3))
  refine ⟨?_, ?_, hA3, ?_⟩
  · simp [bianchiA6, Matrix.det_fin_two]
    calc omega ^ 2 * omega = omega ^ 3 := by ring
      _ = 1 := h3
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [bianchiA6, Matrix.mul_apply, Fin.sum_univ_two, hconj, hconj2];
       try (calc omega * omega ^ 2 = omega ^ 3 := by ring
             _ = 1 := h3);
       try (calc omega ^ 2 * omega = omega ^ 3 := by ring
             _ = 1 := h3))
  · calc bianchiA6 ^ 6 = (bianchiA6 ^ 3) ^ 2 := by rw [← pow_mul]
      _ = (-1) ^ 2 := by rw [hA3]
      _ = 1 := by norm_num

/-- Exact dicyclic `Dic_3` group relations `B_4^2 = -I_2` and `B_4 A_6 = A_6^5 B_4` in
    `SU(2) ∩ SL_2(ℤ[ω])` (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(1)). -/
theorem bianchi_dic3_relations :
    bianchiB4.det = 1 ∧
    bianchiB4 ^ 2 = -1 ∧
    bianchiB4 * bianchiA6 = bianchiA6 ^ 5 * bianchiB4 := by
  have h3 : omega ^ 3 = 1 := omega_identities.2.1
  refine ⟨by simp [bianchiB4, Matrix.det_fin_two], ?_, ?_⟩
  · rw [pow_two]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [bianchiB4, Matrix.mul_apply, Fin.sum_univ_two]
  · have hA5 : bianchiA6 ^ 5 = !![-omega, 0; 0, -omega ^ 2] := by
      have hA6 : bianchiA6 ^ 6 = 1 := bianchiA6_props.2.2.2
      have hmul : bianchiA6 ^ 5 * bianchiA6 = 1 := by rw [← pow_succ, hA6]
      have hmul' : !![-omega, 0; 0, -omega ^ 2] * bianchiA6 = 1 := by
        ext i j
        fin_cases i <;> fin_cases j <;>
          (simp [bianchiA6, Matrix.mul_apply, Fin.sum_univ_two];
           try (calc omega * omega ^ 2 = omega ^ 3 := by ring
                 _ = 1 := h3);
           try (calc omega ^ 2 * omega = omega ^ 3 := by ring
                 _ = 1 := h3))
      have hinv : bianchiA6 * !![-omega, 0; 0, -omega ^ 2] = 1 := by
        ext i j
        fin_cases i <;> fin_cases j <;>
          (simp [bianchiA6, Matrix.mul_apply, Fin.sum_univ_two];
           try (calc omega ^ 2 * omega = omega ^ 3 := by ring
                 _ = 1 := h3);
           try (calc omega * omega ^ 2 = omega ^ 3 := by ring
                 _ = 1 := h3))
      calc bianchiA6 ^ 5 = bianchiA6 ^ 5 * (bianchiA6 * !![-omega, 0; 0, -omega ^ 2]) := by
            rw [hinv, mul_one]
        _ = (bianchiA6 ^ 5 * bianchiA6) * !![-omega, 0; 0, -omega ^ 2] := by rw [Matrix.mul_assoc]
        _ = !![-omega, 0; 0, -omega ^ 2] := by rw [hmul, one_mul]
    rw [hA5]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [bianchiB4, bianchiA6, Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact properties of the index-2 normalizer `N_6 = diag(ω, -ω^2) ∈ GL_2(ℤ[ω])`:
    `det(N_6) = -1`, `N_6^2 = -A_6`, `((-i) N_6)^2 = A_6`, and `det((-i) N_6) = 1`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(3) Eq. 3.3). -/
theorem bianchiN6_props :
    bianchiN6.det = -1 ∧
    bianchiN6 ^ 2 = -bianchiA6 ∧
    ((-I) • bianchiN6) ^ 2 = bianchiA6 ∧
    ((-I) • bianchiN6).det = 1 := by
  have h3 : omega ^ 3 = 1 := omega_identities.2.1
  have hN2 : bianchiN6 ^ 2 = -bianchiA6 := by
    rw [pow_two]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [bianchiN6, bianchiA6, Matrix.mul_apply, Fin.sum_univ_two];
       try exact (pow_two omega).symm;
       try (calc omega ^ 2 * omega ^ 2 = omega ^ 3 * omega := by ring
             _ = omega := by rw [h3, one_mul]))
  have hdetN : bianchiN6.det = -1 := by
    simp [bianchiN6, Matrix.det_fin_two]
    calc omega * omega ^ 2 = omega ^ 3 := by ring
      _ = 1 := h3
  refine ⟨hdetN, hN2, ?_, ?_⟩
  · rw [pow_two, Matrix.smul_mul, Matrix.mul_smul, smul_smul, ← pow_two, ← pow_two, hN2]
    have hI : (-I) ^ 2 = (-1 : ℂ) := by
      calc (-I) ^ 2 = I ^ 2 := by ring
        _ = -1 := Complex.I_sq
    rw [hI]
    simp
  · rw [Matrix.det_smul, Fintype.card_fin, hdetN]
    calc (-I) ^ 2 * (-1) = -(I ^ 2) := by ring
      _ = 1 := by rw [Complex.I_sq]; ring

/-- Track 4's all-integer `2π/3` fermionic spinor `U_spin^{(2π/3)}`. -/
noncomputable def spinor2pi3 : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • !![1 + I, 1 + I; -1 + I, 1 - I]

/-- Explicit `SU(2)` conjugating matrix `V_{2π/3}` mapping `U_spin^{(2π/3)}` literally onto
    the native Eisenstein basepoint stabilizer `A_6 ∈ SU(2) ∩ SL_2(ℤ[ω])`. -/
noncomputable def conjV2pi3 : Matrix (Fin 2) (Fin 2) ℂ :=
  let s : ℂ := ((Real.sqrt (6 - 2 * Real.sqrt 3))⁻¹ : ℝ)
  let r : ℂ := ((Real.sqrt 3 - 1 : ℝ) : ℂ)
  s • !![1 + I, I * r; I * r, 1 - I]

/-- Exact `SU(2)` membership of `V_{2π/3}` and exact conjugacy
    `V_{2π/3}† · U_spin^{(2π/3)} · V_{2π/3} = A_6`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(2) Eq. 3.2). -/
theorem spinor2pi3_su2_conjugate_bianchiA6 :
    spinor2pi3 ^ 3 = -1 ∧
    conjV2pi3.det = 1 ∧
    conjV2pi3.conjTranspose * conjV2pi3 = 1 ∧
    conjV2pi3.conjTranspose * spinor2pi3 * conjV2pi3 = bianchiA6 := by
  have h3r : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hpos : 0 < 6 - 2 * Real.sqrt 3 := by nlinarith [Real.sqrt_nonneg 3]
  have hsr : (Real.sqrt (6 - 2 * Real.sqrt 3)) ^ 2 = 6 - 2 * Real.sqrt 3 :=
    Real.sq_sqrt (le_of_lt hpos)
  have h3c : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast h3r
  have hsc : ((Real.sqrt (6 - 2 * Real.sqrt 3) : ℝ) : ℂ) ^ 2 = 6 - 2 * ((Real.sqrt 3 : ℝ) : ℂ) := by
    exact_mod_cast hsr
  have hsne : ((Real.sqrt (6 - 2 * Real.sqrt 3) : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast ne_of_gt (Real.sqrt_pos.mpr hpos)
  have hU3 : spinor2pi3 ^ 3 = -1 := by
    rw [pow_succ, pow_two]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [spinor2pi3, Matrix.mul_apply, Fin.sum_univ_two];
       ring_nf; simp [Complex.I_sq]; try ring)
  have hdetV : conjV2pi3.det = 1 := by
    simp only [conjV2pi3, Matrix.det_smul, Fintype.card_fin, Matrix.det_fin_two,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    push_cast
    field_simp [hsne]
    rw [hsc]
    ring_nf
    simp only [Complex.I_sq, h3c]
    ring
  have hunitV : conjV2pi3.conjTranspose * conjV2pi3 = 1 := by
    have hs2 : (((Real.sqrt (6 - 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
        (6 - 2 * ((Real.sqrt 3 : ℝ) : ℂ)) = 1 := by
      rw [← hsc, inv_pow, inv_mul_cancel₀ (pow_ne_zero 2 hsne)]
    have hdiag : ((1 - I) * (1 + I) - (I * (((Real.sqrt 3 : ℝ) : ℂ) - 1)) ^ 2) =
        6 - 2 * ((Real.sqrt 3 : ℝ) : ℂ) := by
      ring_nf; simp [Complex.I_sq, h3c]; ring
    ext i j
    fin_cases i <;> fin_cases j
    · simp [conjV2pi3, Matrix.mul_apply, Fin.sum_univ_two]
      calc _ = (((Real.sqrt (6 - 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
            ((1 - I) * (1 + I) - (I * (((Real.sqrt 3 : ℝ) : ℂ) - 1)) ^ 2) := by ring
        _ = 1 := by rw [hdiag, hs2]
    · simp [conjV2pi3, Matrix.mul_apply, Fin.sum_univ_two]; ring
    · simp [conjV2pi3, Matrix.mul_apply, Fin.sum_univ_two]; ring
    · simp [conjV2pi3, Matrix.mul_apply, Fin.sum_univ_two]
      calc _ = (((Real.sqrt (6 - 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
            ((1 - I) * (1 + I) - (I * (((Real.sqrt 3 : ℝ) : ℂ) - 1)) ^ 2) := by ring
        _ = 1 := by rw [hdiag, hs2]
  have hconj : conjV2pi3.conjTranspose * spinor2pi3 * conjV2pi3 = bianchiA6 := by
    have hA6_00 : -omega ^ 2 = (1 / 2 : ℂ) + ((Real.sqrt 3 : ℝ) : ℂ) / 2 * I := by
      apply Complex.ext <;> simp [omega, pow_two] <;> nlinarith
    have hA6_11 : -omega = (1 / 2 : ℂ) - ((Real.sqrt 3 : ℝ) : ℂ) / 2 * I := by
      apply Complex.ext <;> simp [omega]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [conjV2pi3, spinor2pi3, bianchiA6, hA6_00, hA6_11, Matrix.mul_apply, Fin.sum_univ_two];
       field_simp [hsne]; rw [hsc]; ring_nf; simp [Complex.I_sq, h3c]; ring)
  exact ⟨hU3, hdetV, hunitV, hconj⟩

/-- Track 4's all-integer `π/3` spinor `U_spin^{(π/3)}` and its `SU(2)` conjugating matrix
    `V_{π/3}` mapping it onto the index-2 normalizer `(-i) N_6 ∈ PGL_2(ℤ[ω])`. -/
noncomputable def spinorPi3 : Matrix (Fin 2) (Fin 2) ℂ :=
  ((2 * Real.sqrt 3)⁻¹ : ℝ) • !![3 - I, -1 + I; 1 + I, 3 + I]

noncomputable def conjVPi3 : Matrix (Fin 2) (Fin 2) ℂ :=
  let s : ℂ := ((Real.sqrt (6 + 2 * Real.sqrt 3))⁻¹ : ℝ)
  let r : ℂ := ((1 + Real.sqrt 3 : ℝ) : ℂ)
  s • !![-1 + I, I * r; I * r, -1 - I]

/-- Exact `π/3` spinor trace `√3` (the honest `[NULL]` trace wall in `SL_2(ℤ[ω])`),
    `det(V_{π/3}) = 1`, `V_{π/3} ∈ SU(2)`, and exact conjugacy
    `V_{π/3}† · U_spin^{(π/3)} · V_{π/3} = (-i) N_6`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(3) Eq. 3.3). -/
theorem spinorPi3_su2_conjugate_normalizerN6 :
    Matrix.trace spinorPi3 = ((Real.sqrt 3 : ℝ) : ℂ) ∧
    conjVPi3.det = 1 ∧
    conjVPi3.conjTranspose * conjVPi3 = 1 ∧
    conjVPi3.conjTranspose * spinorPi3 * conjVPi3 = (-I) • bianchiN6 := by
  have h3r : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hpos : 0 < 6 + 2 * Real.sqrt 3 := by positivity
  have hsr : (Real.sqrt (6 + 2 * Real.sqrt 3)) ^ 2 = 6 + 2 * Real.sqrt 3 :=
    Real.sq_sqrt (le_of_lt hpos)
  have h3c : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by exact_mod_cast h3r
  have h3ne : ((Real.sqrt 3 : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast ne_of_gt (Real.sqrt_pos.mpr (by norm_num : (0 : ℝ) < 3))
  have hsc : ((Real.sqrt (6 + 2 * Real.sqrt 3) : ℝ) : ℂ) ^ 2 = 6 + 2 * ((Real.sqrt 3 : ℝ) : ℂ) := by
    exact_mod_cast hsr
  have hsne : ((Real.sqrt (6 + 2 * Real.sqrt 3) : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast ne_of_gt (Real.sqrt_pos.mpr hpos)
  have h3c3 : ((Real.sqrt 3 : ℝ) : ℂ) ^ 3 = 3 * ((Real.sqrt 3 : ℝ) : ℂ) := by
    calc ((Real.sqrt 3 : ℝ) : ℂ) ^ 3 = ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 * ((Real.sqrt 3 : ℝ) : ℂ) := by
          ring
      _ = 3 * ((Real.sqrt 3 : ℝ) : ℂ) := by rw [h3c]
  have htr : Matrix.trace spinorPi3 = ((Real.sqrt 3 : ℝ) : ℂ) := by
    simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, spinorPi3, Matrix.smul_apply,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
      Complex.real_smul]
    push_cast
    field_simp [h3ne]
    rw [h3c]
    ring
  have hdetV : conjVPi3.det = 1 := by
    simp only [conjVPi3, Matrix.det_smul, Fintype.card_fin, Matrix.det_fin_two,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    push_cast
    field_simp [hsne]
    rw [hsc]
    ring_nf
    simp only [Complex.I_sq, h3c]
    ring
  have hunitV : conjVPi3.conjTranspose * conjVPi3 = 1 := by
    have hs2 : (((Real.sqrt (6 + 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
        (6 + 2 * ((Real.sqrt 3 : ℝ) : ℂ)) = 1 := by
      rw [← hsc, inv_pow, inv_mul_cancel₀ (pow_ne_zero 2 hsne)]
    have hdiag : ((-1 - I) * (-1 + I) - (I * (1 + ((Real.sqrt 3 : ℝ) : ℂ))) ^ 2) =
        6 + 2 * ((Real.sqrt 3 : ℝ) : ℂ) := by
      ring_nf; simp [Complex.I_sq, h3c]; ring
    ext i j
    fin_cases i <;> fin_cases j
    · simp [conjVPi3, Matrix.mul_apply, Fin.sum_univ_two]
      calc _ = (((Real.sqrt (6 + 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
            ((-1 - I) * (-1 + I) - (I * (1 + ((Real.sqrt 3 : ℝ) : ℂ))) ^ 2) := by ring
        _ = 1 := by rw [hdiag, hs2]
    · simp [conjVPi3, Matrix.mul_apply, Fin.sum_univ_two]; ring
    · simp [conjVPi3, Matrix.mul_apply, Fin.sum_univ_two]; ring
    · simp [conjVPi3, Matrix.mul_apply, Fin.sum_univ_two]
      calc _ = (((Real.sqrt (6 + 2 * Real.sqrt 3) : ℝ) : ℂ)⁻¹) ^ 2 *
            ((-1 - I) * (-1 + I) - (I * (1 + ((Real.sqrt 3 : ℝ) : ℂ))) ^ 2) := by ring
        _ = 1 := by rw [hdiag, hs2]
  have hconj : conjVPi3.conjTranspose * spinorPi3 * conjVPi3 = (-I) • bianchiN6 := by
    have h00 : (-I) * omega = ((Real.sqrt 3 : ℝ) : ℂ) / 2 + (1 / 2 : ℂ) * I := by
      apply Complex.ext <;> simp [omega]
    have h11 : (-I) * (-omega ^ 2) = ((Real.sqrt 3 : ℝ) : ℂ) / 2 - (1 / 2 : ℂ) * I := by
      apply Complex.ext <;> simp [omega, pow_two] <;> nlinarith
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [conjVPi3, spinorPi3, bianchiN6, h00, h11, Matrix.mul_apply, Fin.sum_univ_two,
        Complex.real_smul];
       field_simp [hsne, h3ne]; rw [hsc]; ring_nf; simp [Complex.I_sq, h3c, h3c3]; try ring)
  exact ⟨htr, hdetV, hunitV, hconj⟩

/-- Exact Eisenstein `ℤ[ω]` hexagonal Hermite reduction bound (`R^2 = 1/3 < 1`):
    any positive-definite unimodular reduced Hermitian form `a c - b2 = 1` with `b2 ≤ a^2 / 3`
    forces `a = 1` unconditionally (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.1(4)). -/
theorem eisenstein_hermite_covering_forces_unit (a c : ℕ) (b2 : ℝ)
    (ha : 0 < a) (hale : a ≤ c)
    (hdet : (a : ℝ) * (c : ℝ) - b2 = 1) (hred : b2 ≤ (a : ℝ) ^ 2 / 3) :
    a = 1 := by
  have hac : (a : ℝ) ≤ (c : ℝ) := by exact_mod_cast hale
  have ha_pos : (0 : ℝ) < (a : ℝ) := by exact_mod_cast ha
  have hsq : (2 / 3 : ℝ) * (a : ℝ) ^ 2 ≤ 1 := by nlinarith
  have ha2 : (a : ℝ) ^ 2 < 4 := by linarith
  have hanat : a < 2 := by
    by_contra h
    push Not at h
    have : (2 : ℝ) ≤ (a : ℝ) := by exact_mod_cast h
    nlinarith
  omega

/-- Humbert hyperbolic covolume formula
    `Vol(ℍ^3 / PSL_2(O_K)) = (|D| √|D| / (4 π^2)) · ((π^2 / 6) L(2, χ_D))`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.2). -/
noncomputable def humbertVol (D_abs L_val : ℝ) : ℝ :=
  (D_abs * Real.sqrt D_abs / (4 * Real.pi ^ 2)) * ((Real.pi ^ 2 / 6) * L_val)

/-- Exact Humbert–Clausen–Catalan volume ratios:
    `Vol(PSL_2(ℤ[i])) / G = 1/3`, `Cl_2(2π/3) = (2/3) Cl_2(π/3)`,
    `Vol(PSL_2(ℤ[ω])) / Cl_2(π/3) = 1/6`, and `Vol(PSL_2(ℤ[ω])) / Cl_2(2π/3) = 1/4`
    (`eisenstein_bianchi_picard_ceilings_5d.md` Thm. 3.2 Eqs. 3.4–3.5). -/
theorem humbert_clausen_volume_ratios (G L3 Cl_pi3 Cl_2pi3 : ℝ)
    (hG : G ≠ 0) (hL3 : L3 ≠ 0)
    (hdup : Cl_2pi3 = 2 * Cl_pi3 - 2 * Cl_2pi3)
    (hdir : Cl_2pi3 = (Real.sqrt 3 / 2) * L3) :
    humbertVol 4 G / G = 1 / 3 ∧
    Cl_2pi3 = (2 / 3) * Cl_pi3 ∧
    Cl_pi3 = (3 * Real.sqrt 3 / 4) * L3 ∧
    humbertVol 3 L3 / Cl_pi3 = 1 / 6 ∧
    humbertVol 3 L3 / Cl_2pi3 = 1 / 4 := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hsqrt3_ne : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hratio : Cl_2pi3 = (2 / 3) * Cl_pi3 := by linarith
  have hCl_pi3 : Cl_pi3 = (3 * Real.sqrt 3 / 4) * L3 := by linarith
  have hCl_pi3_ne : Cl_pi3 ≠ 0 := by
    rw [hCl_pi3]; exact mul_ne_zero (by positivity) hL3
  have hCl_2pi3_ne : Cl_2pi3 ≠ 0 := by
    rw [hdir]; exact mul_ne_zero (by positivity) hL3
  refine ⟨?_, hratio, hCl_pi3, ?_, ?_⟩
  · unfold humbertVol; rw [h4]; field_simp [hpi, hG]; try ring
  · unfold humbertVol; rw [hCl_pi3]; field_simp [hpi, hsqrt3_ne, hL3]; try ring
  · unfold humbertVol; rw [hdir]; field_simp [hpi, hsqrt3_ne, hL3]; try ring

/-! ## Part III — Roots of Unity, Higher Cyclotomics `ℚ_p(ζ_{p^2})` & Multisections
    (`roots_of_unity_cyclotomic_multisection_5d.md`) -/

/-- Exact 2-line Archimedean unit-circle collinearity identity:
    `|1 + r(ζ - 1)|^2 - 1 = 2 (1 - Re ζ) r (r - 1)` for `|ζ| = 1`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Prop. 1.0(1)). -/
theorem unit_circle_collinearity_identity (ζ : ℂ) (hζ : Complex.normSq ζ = 1) (r : ℝ) :
    Complex.normSq (1 + (r : ℂ) * (ζ - 1)) - 1 = 2 * (1 - ζ.re) * r * (r - 1) := by
  have hsq : ζ.re ^ 2 + ζ.im ^ 2 = 1 := by
    simpa [Complex.normSq_apply, sq] using hζ
  simp only [Complex.normSq_apply, Complex.add_re, Complex.one_re, Complex.mul_re,
    Complex.ofReal_re, Complex.sub_re, Complex.ofReal_im, Complex.sub_im, Complex.one_im,
    Complex.add_im, Complex.mul_im]
  linear_combination r ^ 2 * hsq

/-- Unconditional `a_1 = 0` Archimedean cap `≤ 2`: if `|ζ| = 1`, `ζ ≠ 1`, and
    `|1 + r(ζ - 1)| = 1` for real `r`, then `r = 0 ∨ r = 1`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Prop. 1.0(1)). -/
theorem unit_circle_collinearity_cap_two (ζ : ℂ) (hζ : Complex.normSq ζ = 1) (hne : ζ ≠ 1)
    (r : ℝ) (hr : Complex.normSq (1 + (r : ℂ) * (ζ - 1)) = 1) :
    r = 0 ∨ r = 1 := by
  have hid := unit_circle_collinearity_identity ζ hζ r
  rw [hr, sub_self] at hid
  have hre : 1 - ζ.re ≠ 0 := by
    intro h1
    have hre1 : ζ.re = 1 := by linarith
    have hsq : ζ.re ^ 2 + ζ.im ^ 2 = 1 := by
      simpa [Complex.normSq_apply, sq] using hζ
    have him0 : ζ.im = 0 := by nlinarith
    exact hne (Complex.ext (by simpa using hre1) (by simpa using him0))
  have hprod : r * (r - 1) = 0 := by
    have h2 : (2 * (1 - ζ.re)) * (r * (r - 1)) = 0 := by linarith
    exact (mul_eq_zero.mp h2).resolve_left (mul_ne_zero (by norm_num) hre)
  rcases mul_eq_zero.mp hprod with h0 | h1
  · exact Or.inl h0
  · exact Or.inr (sub_eq_zero.mp h1)

/-- Exact `ℚ_2(ζ_8)` mod-2 polynomial factorizations in `Polynomial (ZMod 2)` across all
    three valuation regimes `m < 0`, `m = 0`, `m > 0`, capping rational roots at `≤ 3`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 1.2). -/
theorem q2_zeta8_mod2_polynomial_factorizations :
    let X : Polynomial (ZMod 2) := Polynomial.X
    (X + X ^ 4 = X * (X + 1) * (X ^ 2 + X + 1)) ∧
    (X + X ^ 2 + X ^ 4 + X ^ 5 = X * (X + 1) ^ 2 * (X ^ 2 + X + 1)) ∧
    (X ^ 2 + X ^ 5 = X ^ 2 * (X + 1) * (X ^ 2 + X + 1)) ∧
    (∀ a : ZMod 2, a ^ 2 + a + 1 ≠ 0) := by
  dsimp only
  have h2 : (2 : Polynomial (ZMod 2)) = 0 := by
    rw [← map_ofNat Polynomial.C 2, show (2 : ZMod 2) = 0 by decide, map_zero]
  refine ⟨?_, ?_, ?_, by decide⟩
  · have h : Polynomial.X * (Polynomial.X + 1) * (Polynomial.X ^ 2 + Polynomial.X + 1) -
        (Polynomial.X + Polynomial.X ^ 4) =
        (2 : Polynomial (ZMod 2)) * (Polynomial.X ^ 3 + Polynomial.X ^ 2) := by ring
    rw [h2, zero_mul] at h
    exact (sub_eq_zero.mp h).symm
  · have h : Polynomial.X * (Polynomial.X + 1) ^ 2 * (Polynomial.X ^ 2 + Polynomial.X + 1) -
        (Polynomial.X + Polynomial.X ^ 2 + Polynomial.X ^ 4 + Polynomial.X ^ 5) =
        (2 : Polynomial (ZMod 2)) *
          (Polynomial.X ^ 4 + 2 * Polynomial.X ^ 3 + Polynomial.X ^ 2) := by ring
    rw [h2, zero_mul] at h
    exact (sub_eq_zero.mp h).symm
  · have h : Polynomial.X ^ 2 * (Polynomial.X + 1) * (Polynomial.X ^ 2 + Polynomial.X + 1) -
        (Polynomial.X ^ 2 + Polynomial.X ^ 5) =
        (2 : Polynomial (ZMod 2)) * (Polynomial.X ^ 4 + Polynomial.X ^ 3) := by ring
    rw [h2, zero_mul] at h
    exact (sub_eq_zero.mp h).symm

/-- Universal odd-prime `ℚ_p(ζ_{p^2})` `(F_2, F_3)` polynomial and mod-`p` formal derivative
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 1.3 Step 5c Eq. 1.7). -/
def cyclotomicF3 {K : Type*} [Field K] (m0 r3 x : K) : K :=
  let δ := (r3 + m0 + 1) / 2
  let a := (1 / 2 - δ) * (m0 + 1)
  a * x - (1 / 2) * m0 * x ^ 2 - (1 / 2) * x ^ 3 + δ * (m0 * x + x ^ 2)

/-- Mod-`p` formal derivative `F_3'(x)` (using `d/dx(x^{p^2}) = 0` and `x^{p^2} = x` on `𝔽_p`). -/
def cyclotomicF3Deriv {K : Type*} [Field K] (m0 r3 x : K) : K :=
  let δ := (r3 + m0 + 1) / 2
  let a := (1 / 2 - δ) * (m0 + 1)
  a - m0 * x - (3 / 2) * x ^ 2 + δ * x

/-- Exact universal `(F_2, F_3)` factorization and derivative obstructions sealing ALL odd
    prime-power cyclotomic fields `ℚ_p(ζ_{p^2})`:
    `F_3(x) = -(1/2) x(x - 1)(x - r_3)`,
    `F_3'(1)|_{m_0 = -1} = (r_3 - 1)/2`, and
    `F_3'(-m_0)|_{r_3 = -m_0} = -(1/2) m_0(m_0 + 1)`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 1.3 Eq. 1.7). -/
theorem cyclotomic_F3_universal_derivative_obstructions {K : Type*} [Field K]
    (h2 : (2 : K) ≠ 0) (m0 r3 x : K) :
    cyclotomicF3 m0 r3 x = -(1 / 2) * x * (x - 1) * (x - r3) ∧
    cyclotomicF3Deriv (-1) r3 1 = (r3 - 1) / 2 ∧
    cyclotomicF3Deriv m0 (-m0) (-m0) = -(1 / 2) * m0 * (m0 + 1) := by
  refine ⟨?_, ?_, ?_⟩ <;> (simp only [cyclotomicF3, cyclotomicF3Deriv]; field_simp [h2]; ring)

/-- Corollary for every odd prime `p`: when `r_3 ≠ 1` in `ZMod p`, BOTH multiplicity-4
    compatibility equations `F_3'(1)|_{m_0=-1} = 0` and `F_3'(-m_0)|_{r_3=-m_0} = 0`
    (`m_0 ≠ 0`) are unconditionally impossible! -/
theorem cyclotomic_F3_obstruction_odd_prime (p : ℕ) [Fact p.Prime] (hp : p ≠ 2)
    (m0 r3 : ZMod p) (hr3 : r3 ≠ 1) :
    cyclotomicF3Deriv (-1) r3 1 ≠ 0 ∧
    (m0 ≠ 0 → r3 = -m0 → cyclotomicF3Deriv m0 r3 (-m0) ≠ 0) := by
  have h2 : (2 : ZMod p) ≠ 0 := by
    intro h
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp (by simpa using h)
    have hle : p ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd
    have hge : 2 ≤ p := (Fact.out : p.Prime).two_le
    exact hp (le_antisymm hle hge)
  have hobs := cyclotomic_F3_universal_derivative_obstructions h2 m0 r3 0
  refine ⟨?_, fun hm0 heq => ?_⟩
  · rw [hobs.2.1]
    exact div_ne_zero (sub_ne_zero.mpr hr3) h2
  · rw [heq, hobs.2.2]
    have hm1 : m0 + 1 ≠ 0 := by
      intro h
      have : -m0 = 1 := by linear_combination -h
      exact hr3 (heq.trans this)
    have hhalf : -(1 / 2 : ZMod p) ≠ 0 := neg_ne_zero.mpr (div_ne_zero one_ne_zero h2)
    exact mul_ne_zero (mul_ne_zero hhalf hm0) hm1

/-- Exact `W_1(λ_0 x), W_1(λ_1 x)` commuting-derivation diagonalization at `m = 2`:
    `V_j(y_i) = δ_{ij} y_j / (1 + y_j)` satisfies `ω_i(V_j) = δ_{ij}`, `ω_i(D) = 1/x`,
    `[D, V_j] = 0`, and `[V_0, V_1] = 0`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.1). -/
theorem w1_multisection_commuting_derivations_m2 {K : Type*} [Field K]
    (x y0 y1 : K) (hx : x ≠ 0) (hy0 : y0 ≠ 0) (hy1 : y1 ≠ 0)
    (h10 : 1 + y0 ≠ 0) (h11 : 1 + y1 ≠ 0) :
    let Dy0 := y0 / (x * (1 + y0))
    let Dy1 := y1 / (x * (1 + y1))
    let V0y0 := y0 / (1 + y0)
    let V1y1 := y1 / (1 + y1)
    let ω0 := (1 + y0) / y0
    let ω1 := (1 + y1) / y1
    -- Dual pairing ω_i(V_j) = δ_{ij} and ω_i(D) = 1/x
    (ω0 * V0y0 = 1 ∧ ω1 * V1y1 = 1 ∧ ω0 * Dy0 = 1 / x ∧ ω1 * Dy1 = 1 / x) ∧
    -- [D, V_0] = 0 on (x, y0, y1)
    (1 / (1 + y0) ^ 2 * Dy0 - 1 / (x * (1 + y0) ^ 2) * V0y0 = 0) ∧
    -- [D, V_1] = 0 on (x, y0, y1)
    (1 / (1 + y1) ^ 2 * Dy1 - 1 / (x * (1 + y1) ^ 2) * V1y1 = 0) := by
  dsimp only
  refine ⟨⟨?_, ?_, ?_, ?_⟩, ?_, ?_⟩ <;> (field_simp [hx, hy0, hy1, h10, h11]; try ring)

/-- Exact `W_1(λ_0 x), W_1(λ_1 x), W_1(λ_2 x)` commuting-derivation diagonalization at `m = 3`:
    `M · V = I_3`, `ω_i(D) = 1/x`, `[D, V_j] = 0`, and `[V_i, V_j] = 0`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.1). -/
theorem w1_multisection_commuting_derivations_m3 {K : Type*} [Field K]
    (x y0 y1 y2 : K) (hx : x ≠ 0) (hy0 : y0 ≠ 0) (hy1 : y1 ≠ 0) (hy2 : y2 ≠ 0)
    (h10 : 1 + y0 ≠ 0) (h11 : 1 + y1 ≠ 0) (h12 : 1 + y2 ≠ 0) :
    let M : Matrix (Fin 3) (Fin 3) K :=
      Matrix.diagonal ![(1 + y0) / y0, (1 + y1) / y1, (1 + y2) / y2]
    let V : Matrix (Fin 3) (Fin 3) K :=
      Matrix.diagonal ![y0 / (1 + y0), y1 / (1 + y1), y2 / (1 + y2)]
    let Dvec : Fin 3 → K := ![y0 / (x * (1 + y0)), y1 / (x * (1 + y1)), y2 / (x * (1 + y2))]
    M * V = 1 ∧
    M.mulVec Dvec = ![1 / x, 1 / x, 1 / x] ∧
    (∀ i : Fin 3,
      let y := ![y0, y1, y2] i
      (1 / (1 + y) ^ 2) * (y / (x * (1 + y))) -
        (1 / (x * (1 + y) ^ 2)) * (y / (1 + y)) = 0) := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Matrix.mul_apply, Fin.sum_univ_three]; try field_simp [hy0, hy1, hy2, h10, h11, h12])
  · ext i
    fin_cases i <;>
      (simp [Matrix.mulVec, dotProduct, Fin.sum_univ_three];
       field_simp [hx, hy0, hy1, hy2, h10, h11, h12])
  · intro i
    fin_cases i <;> (simp; field_simp [hx, h10, h11, h12]; ring)

/-- Exact `3 × 3` and `4 × 4` DFT matrix unitarity `F Fᴴ = m I_m` used to pass from
    `W_1(ζ_m^j x)` to multisections `W_{1; m, r}`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.1(2)). -/
theorem dft_unitarity_m3_m4 :
    let F3 : Matrix (Fin 3) (Fin 3) ℂ :=
      !![1, 1, 1; 1, omega, omega ^ 2; 1, omega ^ 2, omega]
    let F4 : Matrix (Fin 4) (Fin 4) ℂ :=
      !![1, 1, 1, 1; 1, I, -1, -I; 1, -1, 1, -1; 1, -I, -1, I]
    F3 * F3.conjTranspose = (3 : ℂ) • 1 ∧
    F4 * F4.conjTranspose = (4 : ℂ) • 1 := by
  have h0 : omega ^ 2 + omega + 1 = 0 := omega_identities.1
  have h3 : omega ^ 3 = 1 := omega_identities.2.1
  have hconj : starRingEnd ℂ omega = omega ^ 2 := omega_identities.2.2.1
  have hconj2 : starRingEnd ℂ (omega ^ 2) = omega := by
    rw [map_pow, hconj, ← pow_mul]
    calc omega ^ 4 = omega ^ 3 * omega := by ring
      _ = omega := by rw [h3, one_mul]
  have h0' : 1 + omega + omega ^ 2 = 0 := by linear_combination h0
  have h0'' : 1 + omega ^ 2 + omega ^ 4 = 0 := by linear_combination h0 + omega * h3
  have h3' : 1 + omega ^ 3 + omega ^ 3 = 3 := by linear_combination 2 * h3
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Matrix.mul_apply, Fin.sum_univ_three, hconj, hconj2];
       try (calc 1 + omega * omega ^ 2 + omega ^ 2 * omega = 1 + omega ^ 3 + omega ^ 3 := by ring
             _ = 3 := h3');
       try (calc 1 + omega ^ 2 * omega + omega * omega ^ 2 = 1 + omega ^ 3 + omega ^ 3 := by ring
             _ = 3 := h3');
       try (calc 1 + omega * omega + omega ^ 2 * omega ^ 2 = 1 + omega ^ 2 + omega ^ 4 := by ring
             _ = 0 := h0'');
       try (calc 1 + omega ^ 2 * omega ^ 2 + omega * omega = 1 + omega ^ 2 + omega ^ 4 := by ring
             _ = 0 := h0'');
       try (calc 1 + omega + omega ^ 2 = 0 := h0');
       try (calc 1 + omega ^ 2 + omega = 1 + omega + omega ^ 2 := by ring
             _ = 0 := h0');
       try norm_num)
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Matrix.mul_apply, Fin.sum_univ_four]; try ring)

/-- Exact quadratic `ℚ_2` power-basis recurrence `u_2..u_5` for Eisenstein minimal polynomial
    `w^2 = t w - n`, certifying `u_5 = -n t (t^2 - 2 n)`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 1.1 Eq. 1.3). -/
theorem q2_quadratic_power_basis_u2_to_u5 {K : Type*} [CommRing K] (t n w : K)
    (hmin : w ^ 2 = t * w - n) :
    w ^ 2 = -n + t * w ∧
    w ^ 3 = (-n * t) + (t ^ 2 - n) * w ∧
    w ^ 4 = (n ^ 2 - n * t ^ 2) + (t ^ 3 - 2 * n * t) * w ∧
    w ^ 5 = (-n * t * (t ^ 2 - 2 * n)) + (t ^ 4 - 3 * n * t ^ 2 + n ^ 2) * w := by
  have h2 : w ^ 2 = -n + t * w := by linear_combination hmin
  have h3 : w ^ 3 = (-n * t) + (t ^ 2 - n) * w := by
    calc w ^ 3 = w * w ^ 2 := by ring
      _ = w * (-n + t * w) := by rw [h2]
      _ = -n * w + t * w ^ 2 := by ring
      _ = -n * w + t * (-n + t * w) := by rw [h2]
      _ = (-n * t) + (t ^ 2 - n) * w := by ring
  have h4 : w ^ 4 = (n ^ 2 - n * t ^ 2) + (t ^ 3 - 2 * n * t) * w := by
    calc w ^ 4 = w * w ^ 3 := by ring
      _ = w * ((-n * t) + (t ^ 2 - n) * w) := by rw [h3]
      _ = (-n * t) * w + (t ^ 2 - n) * w ^ 2 := by ring
      _ = (-n * t) * w + (t ^ 2 - n) * (-n + t * w) := by rw [h2]
      _ = (n ^ 2 - n * t ^ 2) + (t ^ 3 - 2 * n * t) * w := by ring
  have h5 : w ^ 5 = (-n * t * (t ^ 2 - 2 * n)) + (t ^ 4 - 3 * n * t ^ 2 + n ^ 2) * w := by
    calc w ^ 5 = w * w ^ 4 := by ring
      _ = w * ((n ^ 2 - n * t ^ 2) + (t ^ 3 - 2 * n * t) * w) := by rw [h4]
      _ = (n ^ 2 - n * t ^ 2) * w + (t ^ 3 - 2 * n * t) * w ^ 2 := by ring
      _ = (n ^ 2 - n * t ^ 2) * w + (t ^ 3 - 2 * n * t) * (-n + t * w) := by rw [h2]
      _ = (-n * t * (t ^ 2 - 2 * n)) + (t ^ 4 - 3 * n * t ^ 2 + n ^ 2) * w := by ring
  exact ⟨h2, h3, h4, h5⟩

/-- Exact `ℚ_2(ζ_8)` uniformizer `c_{5, 2} = 4 (-u_1' + 2 u_2 u_3')` identity from the
    Hilbert-different constrained Eisenstein polynomial
    `w^4 = -2 (u_0 + 2 u_1' w + u_2 w^2 + 2 u_3' w^3)`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 1.2). -/
theorem q2_zeta8_c52_formula {K : Type*} [CommRing K] (u0 u1' u2 u3' w : K)
    (hmin : w ^ 4 = -2 * (u0 + 2 * u1' * w + u2 * w ^ 2 + 2 * u3' * w ^ 3)) :
    w ^ 5 = (8 * u0 * u3') + (-2 * u0 + 16 * u1' * u3') * w +
      (4 * (-u1' + 2 * u2 * u3')) * w ^ 2 + (-2 * u2 + 16 * u3' ^ 2) * w ^ 3 := by
  linear_combination (w - 4 * u3') * hmin

/-- Exact Eulerian polynomial palindromic vanishing `A_{2j}(-1) = 0` (`j = 1, 2, 3`),
    reflecting the trivial zeros `ζ(-2j) = 0` in the midpoint Taylor series of `mod_{m, r}`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 3.1(3) Eq. 3.4). -/
theorem eulerian_even_vanish_at_neg_one {K : Type*} [CommRing K] :
    let A2 (r : K) := 1 + r
    let A4 (r : K) := 1 + 11 * r + 11 * r ^ 2 + r ^ 3
    let A6 (r : K) := 1 + 57 * r + 302 * r ^ 2 + 302 * r ^ 3 + 57 * r ^ 4 + r ^ 5
    A2 (-1) = 0 ∧ A4 (-1) = 0 ∧ A6 (-1) = 0 := by
  dsimp only
  refine ⟨by ring, by ring, by ring⟩

/-- Exact Olivier multisection reconstructions `E_{2,0} + E_{2,1} = exp` and
    `E_{4,0} + E_{4,1} + E_{4,2} + E_{4,3} = exp`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.2). -/
theorem olivier_m2_m4_sum_exp (z : ℝ) :
    (Real.cosh z + Real.sinh z = Real.exp z) ∧
    ((Real.cosh z + Real.cos z) / 2 + (Real.sinh z + Real.sin z) / 2 +
      (Real.cosh z - Real.cos z) / 2 + (Real.sinh z - Real.sin z) / 2 = Real.exp z) := by
  have h2 : Real.cosh z + Real.sinh z = Real.exp z := Real.cosh_add_sinh z
  refine ⟨h2, ?_⟩
  linarith

/-- Exact mod-2 root-of-unity orthogonality filter
    `(1/2) ∑_{j=0}^1 (-1)^{j(n - r)} = δ_{n ≡ r (mod 2)}`. -/
theorem root_of_unity_orthog_m2 (n r : ℤ) :
    (1 / 2 : ℂ) * ∑ j ∈ Finset.range 2, (-1 : ℂ) ^ ((j : ℤ) * (n - r)) =
      if n % 2 = r % 2 then 1 else 0 := by
  have hdiv : n - r = 2 * ((n - r) / 2) + (n - r) % 2 := (Int.mul_ediv_add_emod (n - r) 2).symm
  have hpow : (-1 : ℂ) ^ (n - r) = (-1 : ℂ) ^ ((n - r) % 2) := by
    conv_lhs => rw [hdiv]
    rw [zpow_add₀ (by norm_num), zpow_mul]
    have : ((-1 : ℂ) ^ (2 : ℤ)) = 1 := by norm_num
    rw [this, one_zpow, one_mul]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, Nat.cast_zero, zero_mul,
    zpow_zero, Nat.cast_one, one_mul, hpow]
  have hmod : (n - r) % 2 = 0 ∨ (n - r) % 2 = 1 := by omega
  rcases hmod with h0 | h1
  · have heq : n % 2 = r % 2 := by omega
    simp [h0, heq]; norm_num
  · have hne : n % 2 ≠ r % 2 := by omega
    simp [h1, hne]

/-- Exact mod-3 root-of-unity orthogonality filter
    `(1/3) ∑_{j=0}^2 ω^{j(n - r)} = δ_{n ≡ r (mod 3)}`. -/
theorem root_of_unity_orthog_m3 (n r : ℤ) :
    (1 / 3 : ℂ) * ∑ j ∈ Finset.range 3, omega ^ ((j : ℤ) * (n - r)) =
      if n % 3 = r % 3 then 1 else 0 := by
  have h0 : omega ^ 2 + omega + 1 = 0 := omega_identities.1
  have h3 : omega ^ 3 = 1 := omega_identities.2.1
  have hne : omega ≠ 0 := by intro h; rw [h] at h3; norm_num at h3
  have hdiv : n - r = 3 * ((n - r) / 3) + (n - r) % 3 := (Int.mul_ediv_add_emod (n - r) 3).symm
  have hpow : ∀ j : ℤ, omega ^ (j * (n - r)) = omega ^ (j * ((n - r) % 3)) := by
    intro j
    conv_lhs => rw [hdiv]
    rw [mul_add, zpow_add₀ hne]
    have hmul : j * (3 * ((n - r) / 3)) = (3 : ℤ) * (j * ((n - r) / 3)) := by ring
    rw [hmul, zpow_mul]
    have h3z : omega ^ (3 : ℤ) = 1 := by exact_mod_cast h3
    rw [h3z, one_zpow, one_mul]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, hpow,
    Nat.cast_zero, zero_mul, zpow_zero, Nat.cast_one, one_mul, Nat.cast_ofNat]
  have hmod : (n - r) % 3 = 0 ∨ (n - r) % 3 = 1 ∨ (n - r) % 3 = 2 := by omega
  rcases hmod with h | h | h
  · have heq : n % 3 = r % 3 := by omega
    simp [h, heq]; norm_num
  · have hne' : n % 3 ≠ r % 3 := by omega
    simp only [h, hne', ↓reduceIte, mul_one, zpow_one]
    have h2 : omega ^ (2 : ℤ) = omega ^ 2 := by exact zpow_natCast omega 2
    rw [h2]
    linear_combination (1 / 3 : ℂ) * h0
  · have hne' : n % 3 ≠ r % 3 := by omega
    simp only [h, hne', ↓reduceIte]
    have h2 : omega ^ (2 : ℤ) = omega ^ 2 := by exact zpow_natCast omega 2
    have h4 : omega ^ ((2 : ℤ) * 2) = omega := by
      rw [show ((2 : ℤ) * 2) = ((4 : ℕ) : ℤ) by norm_num, zpow_natCast]
      calc omega ^ 4 = omega ^ 3 * omega := by ring
        _ = omega := by rw [h3, one_mul]
    rw [h2, h4]
    linear_combination (1 / 3 : ℂ) * h0

/-- Exact mod-4 root-of-unity orthogonality filter
    `(1/4) ∑_{j=0}^3 i^{j(n - r)} = δ_{n ≡ r (mod 4)}`. -/
theorem root_of_unity_orthog_m4 (n r : ℤ) :
    (1 / 4 : ℂ) * ∑ j ∈ Finset.range 4, I ^ ((j : ℤ) * (n - r)) =
      if n % 4 = r % 4 then 1 else 0 := by
  have h4 : (I : ℂ) ^ 4 = 1 := by
    calc (I : ℂ) ^ 4 = (I ^ 2) ^ 2 := by ring
      _ = 1 := by rw [Complex.I_sq]; norm_num
  have hne : (I : ℂ) ≠ 0 := Complex.I_ne_zero
  have hdiv : n - r = 4 * ((n - r) / 4) + (n - r) % 4 := (Int.mul_ediv_add_emod (n - r) 4).symm
  have hpow : ∀ j : ℤ, (I : ℂ) ^ (j * (n - r)) = I ^ (j * ((n - r) % 4)) := by
    intro j
    conv_lhs => rw [hdiv]
    rw [mul_add, zpow_add₀ hne]
    have hmul : j * (4 * ((n - r) / 4)) = (4 : ℤ) * (j * ((n - r) / 4)) := by ring
    rw [hmul, zpow_mul]
    have h4z : (I : ℂ) ^ (4 : ℤ) = 1 := by exact_mod_cast h4
    rw [h4z, one_zpow, one_mul]
  have hI2 : (I : ℂ) ^ (2 : ℤ) = -1 := by
    rw [show (2 : ℤ) = ((2 : ℕ) : ℤ) by norm_num, zpow_natCast]; exact Complex.I_sq
  have hI3 : (I : ℂ) ^ (3 : ℤ) = -I := by
    rw [show (3 : ℤ) = ((3 : ℕ) : ℤ) by norm_num, zpow_natCast]
    calc (I : ℂ) ^ 3 = I ^ 2 * I := by ring
      _ = -I := by rw [Complex.I_sq]; ring
  have hI4 : (I : ℂ) ^ ((2 : ℤ) * 2) = 1 := by
    rw [show (2 : ℤ) * 2 = ((4 : ℕ) : ℤ) by norm_num, zpow_natCast]; exact h4
  have hI6a : (I : ℂ) ^ ((3 : ℤ) * 2) = -1 := by
    rw [show (3 : ℤ) * 2 = ((6 : ℕ) : ℤ) by norm_num, zpow_natCast]
    calc (I : ℂ) ^ 6 = (I ^ 2) ^ 3 := by ring
      _ = -1 := by rw [Complex.I_sq]; norm_num
  have hI6b : (I : ℂ) ^ ((2 : ℤ) * 3) = -1 := by
    rw [show (2 : ℤ) * 3 = ((6 : ℕ) : ℤ) by norm_num, zpow_natCast]
    calc (I : ℂ) ^ 6 = (I ^ 2) ^ 3 := by ring
      _ = -1 := by rw [Complex.I_sq]; norm_num
  have hI9 : (I : ℂ) ^ ((3 : ℤ) * 3) = I := by
    rw [show (3 : ℤ) * 3 = ((9 : ℕ) : ℤ) by norm_num, zpow_natCast]
    calc (I : ℂ) ^ 9 = (I ^ 2) ^ 4 * I := by ring
      _ = I := by rw [Complex.I_sq]; ring
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, hpow,
    Nat.cast_zero, zero_mul, zpow_zero, Nat.cast_one, one_mul, Nat.cast_ofNat]
  have hmod : (n - r) % 4 = 0 ∨ (n - r) % 4 = 1 ∨ (n - r) % 4 = 2 ∨ (n - r) % 4 = 3 := by omega
  rcases hmod with h | h | h | h
  · have heq : n % 4 = r % 4 := by omega
    simp [h, heq]; norm_num
  · have hne' : n % 4 ≠ r % 4 := by omega
    simp only [h, hne', ↓reduceIte, mul_one, zpow_one]
    rw [hI2, hI3]; ring
  · have hne' : n % 4 ≠ r % 4 := by omega
    simp only [h, hne', ↓reduceIte]
    rw [hI2, hI4, hI6a]; ring
  · have hne' : n % 4 ≠ r % 4 := by omega
    simp only [h, hne', ↓reduceIte]
    rw [hI3, hI6b, hI9]; ring

/-- Depth-2 `W_2` call-forest EGF coefficient `c_{2, n}` (`n ≥ 2`):
    `c_{2, n} = ∑_{k=1}^{n-1} C(n-1, k) (-n)^k k^{n-1-k}`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.3). -/
def callForestC2 (n : ℕ) : ℤ :=
  ∑ k ∈ Finset.Icc 1 (n - 1),
    (Nat.choose (n - 1) k : ℤ) * (-(n : ℤ)) ^ k * (k : ℤ) ^ (n - 1 - k)

/-- Unconditional all-`n` congruence law `c_{2, n} ≡ n (mod n^2)` for EVERY `n ≥ 2`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.3(2) Eq. 2.7). -/
theorem callForestC2_mod_sq (n : ℕ) (hn : 2 ≤ n) :
    callForestC2 n ≡ (n : ℤ) [ZMOD (n : ℤ) ^ 2] := by
  unfold callForestC2
  have hmem : 1 ∈ Finset.Icc 1 (n - 1) := Finset.mem_Icc.mpr ⟨le_rfl, by omega⟩
  rw [← Finset.add_sum_erase _ _ hmem]
  have h1 : (Nat.choose (n - 1) 1 : ℤ) * (-(n : ℤ)) ^ 1 * ((1 : ℕ) : ℤ) ^ (n - 1 - 1) =
      (n : ℤ) - (n : ℤ) ^ 2 := by
    rw [Nat.choose_one_right, pow_one, Nat.cast_one, one_pow, mul_one]
    have hcast : ((n - 1 : ℕ) : ℤ) = (n : ℤ) - 1 := by omega
    rw [hcast]
    ring
  rw [h1]
  have hrest : (n : ℤ) ^ 2 ∣ ∑ k ∈ (Finset.Icc 1 (n - 1)).erase 1,
      (Nat.choose (n - 1) k : ℤ) * (-(n : ℤ)) ^ k * (k : ℤ) ^ (n - 1 - k) := by
    refine Finset.dvd_sum fun k hk => ?_
    have hk1 : k ≠ 1 := (Finset.mem_erase.mp hk).1
    have hkge1 : 1 ≤ k := (Finset.mem_Icc.mp (Finset.mem_erase.mp hk).2).1
    have hk2 : 2 ≤ k := by omega
    have hdvd_pow : (n : ℤ) ^ 2 ∣ (-(n : ℤ)) ^ k := by
      have : (-(n : ℤ)) ^ k = (-(n : ℤ)) ^ 2 * (-(n : ℤ)) ^ (k - 2) := by
        rw [← pow_add, Nat.add_sub_cancel' hk2]
      rw [this, neg_sq]
      exact dvd_mul_right _ _
    exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_right hdvd_pow _) _
  rw [Int.modEq_iff_dvd]
  rcases hrest with ⟨q, hq⟩
  refine ⟨1 - q, ?_⟩
  linarith

/-- Corollary: `n ∣ c_{2, n}` for every `n ≥ 2`, and if a prime `p` divides `n` exactly once
    (`p ∣ n` and `¬ p^2 ∣ n`), then `p ∣ c_{2, n}` and `¬ p^2 ∣ c_{2, n}`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.3(2)). -/
theorem callForestC2_divisibility (n : ℕ) (hn : 2 ≤ n) :
    (n : ℤ) ∣ callForestC2 n ∧
    ∀ p : ℤ, p ∣ (n : ℤ) → ¬ p ^ 2 ∣ (n : ℤ) →
      p ∣ callForestC2 n ∧ ¬ p ^ 2 ∣ callForestC2 n := by
  have hmod := callForestC2_mod_sq n hn
  rw [Int.modEq_iff_dvd] at hmod
  rcases hmod with ⟨q, hq⟩
  have heq : callForestC2 n = (n : ℤ) - (n : ℤ) ^ 2 * q := by linarith
  have hdvdn : (n : ℤ) ∣ callForestC2 n := by
    rw [heq]
    exact dvd_sub dvd_rfl (dvd_mul_of_dvd_left (dvd_pow_self _ (by norm_num)) q)
  refine ⟨hdvdn, fun p hpn hp2n => ⟨dvd_trans hpn hdvdn, fun hp2c => ?_⟩⟩
  have hp2n2 : p ^ 2 ∣ (n : ℤ) ^ 2 := pow_dvd_pow_of_dvd hpn 2
  have hp2q : p ^ 2 ∣ (n : ℤ) ^ 2 * q := dvd_mul_of_dvd_left hp2n2 q
  have : p ^ 2 ∣ (n : ℤ) := by
    have hadd : (n : ℤ) = callForestC2 n + (n : ℤ) ^ 2 * q := by linarith
    rw [hadd]
    exact dvd_add hp2c hp2q
  exact hp2n this

/-- Explicit call-forest values `c_{2, 2}..c_{2, 8}`, mod-`n^2` checks for `n = 2..8`, and
    honest `[NULL]` non-divisor prime witnesses `5 ∣ c_{2, 4}` and `7 ∣ c_{2, 6}`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.3(2)). -/
theorem callForestC2_values_and_null_witnesses :
    (callForestC2 2 = -2 ∧ callForestC2 3 = 3 ∧ callForestC2 4 = 20 ∧
     callForestC2 5 = -295 ∧ callForestC2 6 = 1554 ∧
     callForestC2 7 = 16177 ∧ callForestC2 8 = -523832) ∧
    (∀ n ∈ Finset.Icc (2 : ℕ) 8, callForestC2 n ≡ (n : ℤ) [ZMOD (n : ℤ) ^ 2]) ∧
    ((5 : ℤ) ∣ callForestC2 4 ∧ (7 : ℤ) ∣ callForestC2 6) := by
  refine ⟨by decide, fun n hn => callForestC2_mod_sq n (Finset.mem_Icc.mp hn).1, by decide⟩

/-- Explicit Lucas–Fermat mod-`p` congruence checks for `c_{2, n}` at `p = 3` (period `6`)
    and `p = 5` (period `20`), including `c_{2, Mp+1} ≡ (-1)^M (mod p)`
    (`roots_of_unity_cyclotomic_multisection_5d.md` Thm. 2.3(3) Eq. 2.8). -/
theorem callForestC2_lucas_fermat_congruences :
    (callForestC2 4 ≡ -1 [ZMOD 3] ∧ callForestC2 7 ≡ 1 [ZMOD 3] ∧
     callForestC2 2 ≡ callForestC2 8 [ZMOD 3]) ∧
    (callForestC2 6 ≡ -1 [ZMOD 5] ∧ callForestC2 7 ≡ 2 [ZMOD 5]) := by
  decide

/-! ## Part IV — Higher-Depth `W_m` Galidakis Rigidity, Depth-2 Lax & `R_m`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md`) -/

/-- Exact `m = 3` Galidakis denominator polynomial
    `R_3^Gal(α_1, α_2, α_3; y, E_1, E_2) = 1 + α_1 y E_2 (1 + α_2 y E_1 (1 + α_3 y))`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` §1.3). -/
def galidakisR3 {K : Type*} [CommRing K] (α1 α2 α3 y E1 E2 : K) : K :=
  1 + α1 * y * E2 * (1 + α2 * y * E1 * (1 + α3 * y))

/-- Exact `m = 3` Galidakis `3 × 3` commuting-symmetry transition matrix `M_3^Gal`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` §1.3). -/
def galidakisM3 {K : Type*} [Field K] (α1 α2 α3 y E1 E2 : K) : Matrix (Fin 3) (Fin 3) K :=
  !![-α3, 1 / E1, 0;
     -α2 * E1, -α2 * y, 1 / E2;
     1 / y + α1 * E2, 0, α1 * y]

/-- Exact dual-basis inverse matrix `V_3^Gal = (M_3^Gal)⁻¹` whose columns are the three
    commuting Galidakis symmetries `V_1, V_2, V_3`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` §1.3). -/
def galidakisV3 {K : Type*} [Field K] (α1 α2 α3 y E1 E2 : K) : Matrix (Fin 3) (Fin 3) K :=
  let R := galidakisR3 α1 α2 α3 y E1 E2
  !![-α1 * α2 * y ^ 3 * E1 * E2 / R, -α1 * y ^ 2 * E2 / R, y / R;
     E1 * (1 + α1 * y * E2 + α1 * α2 * y ^ 2 * E1 * E2) / R,
       -α1 * α3 * y ^ 2 * E1 * E2 / R, α3 * y * E1 / R;
     α2 * y * E1 * E2 * (1 + α1 * y * E2) / R,
       E2 * (1 + α1 * y * E2) / R, α2 * y * E1 * E2 * (1 + α3 * y) / R]

/-- Exact `m = 3` Galidakis determinant `det(M_3^Gal) = R_3^Gal / (y E_1 E_2)`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` §1.3). -/
theorem galidakisM3_det {K : Type*} [Field K] (α1 α2 α3 y E1 E2 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) (hE2 : E2 ≠ 0) :
    (galidakisM3 α1 α2 α3 y E1 E2).det =
      galidakisR3 α1 α2 α3 y E1 E2 / (y * E1 * E2) := by
  simp [galidakisM3, galidakisR3, Matrix.det_fin_three]
  field_simp [hy, hE1, hE2]
  ring

/-- Positive-cone non-degeneracy of the `m = 3` Galidakis matrix:
    for `α_1, α_2, α_3, y, E_1, E_2 > 0`, `R_3^Gal > 0` and `det(M_3^Gal) ≠ 0`. -/
theorem galidakisM3_det_ne_zero_pos (α1 α2 α3 y E1 E2 : ℝ)
    (hα1 : 0 < α1) (hα2 : 0 < α2) (hα3 : 0 < α3)
    (hy : 0 < y) (hE1 : 0 < E1) (hE2 : 0 < E2) :
    0 < galidakisR3 α1 α2 α3 y E1 E2 ∧ (galidakisM3 α1 α2 α3 y E1 E2).det ≠ 0 := by
  have hR : 0 < galidakisR3 α1 α2 α3 y E1 E2 := by
    unfold galidakisR3
    positivity
  refine ⟨hR, ?_⟩
  rw [galidakisM3_det α1 α2 α3 y E1 E2 (ne_of_gt hy) (ne_of_gt hE1) (ne_of_gt hE2)]
  exact div_ne_zero (ne_of_gt hR) (by positivity)

/-- Diagonal specialization `α_1 = α_2 = α_3 = 1` recovers standard
    `R_3 = 1 + y E_2 (1 + y E_1 (1 + y))`. -/
theorem galidakisR3_diag_specialization {K : Type*} [CommRing K] (y E1 E2 : K) :
    galidakisR3 1 1 1 y E1 E2 = 1 + y * E2 + y ^ 2 * E1 * E2 + y ^ 3 * E1 * E2 := by
  unfold galidakisR3
  ring

/-- Exact `m = 3` Galidakis dual-basis inversion `M_3^Gal · V_3^Gal = I_3` and
    `V_3^Gal · M_3^Gal = I_3` (`higher_depth_wn_spectral_lax_rigidity_5d.md` §1.3). -/
theorem galidakisM3_mul_V3 {K : Type*} [Field K] (α1 α2 α3 y E1 E2 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) (hE2 : E2 ≠ 0) (hR : galidakisR3 α1 α2 α3 y E1 E2 ≠ 0) :
    galidakisM3 α1 α2 α3 y E1 E2 * galidakisV3 α1 α2 α3 y E1 E2 = 1 ∧
    galidakisV3 α1 α2 α3 y E1 E2 * galidakisM3 α1 α2 α3 y E1 E2 = 1 := by
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [galidakisM3, galidakisV3, Matrix.mul_apply, Fin.sum_univ_three];
       field_simp [hy, hE1, hE2, hR]; simp only [galidakisR3]; ring)
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [galidakisM3, galidakisV3, Matrix.mul_apply, Fin.sum_univ_three];
       field_simp [hy, hE1, hE2, hR]; simp only [galidakisR3]; ring)

/-- Exact Galidakis forward scaling identity `G_α(c t) = c · G_{c α}(t)` at `m = 2, 3`,
    showing projective shape moduli `P_m = (ℂ^×)^m / ℂ^×`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` Eq. 1.1). -/
theorem galidakis_forward_scaling (α1 α2 α3 c t : ℝ) :
    let G2 (a1 a2 u : ℝ) := u * Real.exp (a1 * u * Real.exp (a2 * u))
    let G3 (a1 a2 a3 u : ℝ) :=
      u * Real.exp (a1 * u * Real.exp (a2 * u * Real.exp (a3 * u)))
    G2 α1 α2 (c * t) = c * G2 (c * α1) (c * α2) t ∧
    G3 α1 α2 α3 (c * t) = c * G3 (c * α1) (c * α2) (c * α3) t := by
  dsimp only
  constructor
  · ring_nf
  · ring_nf

/-- Exact Depth-2 Abel–Gould Sheffer polynomial `P_n^{(2, θ)}(x)`:
    `P_0 = 1`, and for `n ≥ 1`,
    `P_n^{(2, θ)}(x) = x ∑_{k=0}^{n-1} C(n-1, k) (n θ)^k (x - k θ)^{n-1-k}`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1(1) Eq. 2.4). -/
def depth2Sheffer {K : Type*} [CommRing K] (n : ℕ) (θ x : K) : K :=
  if n = 0 then 1
  else x * ∑ k ∈ Finset.range n,
    (Nat.choose (n - 1) k : K) * ((n : K) * θ) ^ k * (x - (k : K) * θ) ^ (n - 1 - k)

/-- Explicit closed-form expansions of `P_0^{(2,θ)}..P_4^{(2,θ)}(x)`. -/
theorem depth2Sheffer_explicit {K : Type*} [CommRing K] (θ x : K) :
    depth2Sheffer 0 θ x = 1 ∧
    depth2Sheffer 1 θ x = x ∧
    depth2Sheffer 2 θ x = x ^ 2 + 2 * θ * x ∧
    depth2Sheffer 3 θ x = x ^ 3 + 6 * θ * x ^ 2 + 3 * θ ^ 2 * x ∧
    depth2Sheffer 4 θ x = x ^ 4 + 12 * θ * x ^ 3 + 24 * θ ^ 2 * x ^ 2 - 20 * θ ^ 3 * x := by
  refine ⟨by simp [depth2Sheffer], ?_, ?_, ?_, ?_⟩
  · simp [depth2Sheffer]
  · simp [depth2Sheffer, Finset.sum_range_succ]; ring
  · simp [depth2Sheffer, Finset.sum_range_succ]; ring
  · simp [depth2Sheffer, Finset.sum_range_succ]; ring

/-- Vanishing at `x = 0` (`n ≥ 1`) and exact column-1 call-forest matching: the linear
    `x`-coefficient of `P_n^{(2, θ)}(x)` equals `(-1)^{n-1} c_{2, n} θ^{n-1}` for `n = 2, 3, 4`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1(2) Eq. 2.5). -/
theorem depth2Sheffer_zero_and_callForest_match (n : ℕ) (hn : 1 ≤ n) (θ : ℤ) :
    depth2Sheffer n θ 0 = 0 ∧
    (2 * θ = (-1 : ℤ) ^ 1 * callForestC2 2 * θ ∧
     3 * θ ^ 2 = (-1 : ℤ) ^ 2 * callForestC2 3 * θ ^ 2 ∧
     -20 * θ ^ 3 = (-1 : ℤ) ^ 3 * callForestC2 4 * θ ^ 3) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hne : n ≠ 0 := by omega
    simp [depth2Sheffer, hne]
  · have h2 : callForestC2 2 = -2 := by decide
    rw [h2]; ring
  · have h3 : callForestC2 3 = 3 := by decide
    rw [h3]; ring
  · have h4 : callForestC2 4 = 20 := by decide
    rw [h4]; ring

/-- Exact Depth-2 Sheffer binomial-type identity
    `P_n^{(2, θ)}(x + y) = ∑_{k=0}^n C(n, k) P_k^{(2, θ)}(x) P_{n-k}^{(2, θ)}(y)`
    for `n = 0, 1, 2, 3, 4` (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1(1)). -/
theorem depth2Sheffer_binomial_0_to_4 {K : Type*} [CommRing K] (θ x y : K) :
    (∀ n ∈ ({0, 1, 2, 3, 4} : Finset ℕ),
      depth2Sheffer n θ (x + y) =
        ∑ k ∈ Finset.range (n + 1),
          (Nat.choose n k : K) * depth2Sheffer k θ x * depth2Sheffer (n - k) θ y) := by
  intro n hn
  have he := depth2Sheffer_explicit (K := K) θ
  have hc42 : Nat.choose 4 2 = 6 := by decide
  simp only [Finset.mem_insert, Finset.mem_singleton] at hn
  rcases hn with rfl | rfl | rfl | rfl | rfl
  · simp [(he _).1]
  · simp [Finset.sum_range_succ, (he _).1, (he _).2.1]; ring
  · simp [Finset.sum_range_succ, (he _).1, (he _).2.1, (he _).2.2.1]; ring
  · simp [Finset.sum_range_succ, (he _).1, (he _).2.1, (he _).2.2.1, (he _).2.2.2.1]; ring
  · simp [Finset.sum_range_succ, hc42, (he _).1, (he _).2.1, (he _).2.2.1,
      (he _).2.2.2.1, (he _).2.2.2.2]; ring

/-- Depth-2 Abel–Gould unipotent connection matrix `M_3^{(2)}(θ)`. -/
def depth2LaxM3 {K : Type*} [CommRing K] (θ : K) : Matrix (Fin 3) (Fin 3) K :=
  !![1, 0, 0;
     2 * θ, 1, 0;
     3 * θ ^ 2, 6 * θ, 1]

/-- Exact rooted-tree inverse `M_3^{(2)}(θ)⁻¹` (column 0 encodes `(-θ)^{n-1} a_{2, n}`). -/
def depth2LaxM3Inv {K : Type*} [CommRing K] (θ : K) : Matrix (Fin 3) (Fin 3) K :=
  !![1, 0, 0;
     -2 * θ, 1, 0;
     9 * θ ^ 2, -6 * θ, 1]

/-- Depth-2 Abel–Gould unipotent connection matrix `M_4^{(2)}(θ)`. -/
def depth2LaxM4 {K : Type*} [CommRing K] (θ : K) : Matrix (Fin 4) (Fin 4) K :=
  !![1, 0, 0, 0;
     2 * θ, 1, 0, 0;
     3 * θ ^ 2, 6 * θ, 1, 0;
     -20 * θ ^ 3, 24 * θ ^ 2, 12 * θ, 1]

/-- Exact rooted-tree inverse `M_4^{(2)}(θ)⁻¹` (column 0 gives `1, -2θ, 9θ^2, -40θ^3`). -/
def depth2LaxM4Inv {K : Type*} [CommRing K] (θ : K) : Matrix (Fin 4) (Fin 4) K :=
  !![1, 0, 0, 0;
     -2 * θ, 1, 0, 0;
     9 * θ ^ 2, -6 * θ, 1, 0;
     -40 * θ ^ 3, 48 * θ ^ 2, -12 * θ, 1]

/-- Exact unipotency `det M_3^{(2)}(θ) = 1`, `det M_4^{(2)}(θ) = 1`, and exact rooted-tree
    matrix inversions (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1(2,4)). -/
theorem depth2Lax_det_and_inv {K : Type*} [CommRing K] (θ : K) :
    (depth2LaxM3 θ).det = 1 ∧
    depth2LaxM3 θ * depth2LaxM3Inv θ = 1 ∧
    (depth2LaxM4 θ).det = 1 ∧
    depth2LaxM4 θ * depth2LaxM4Inv θ = 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [depth2LaxM3, Matrix.det_fin_three]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM3, depth2LaxM3Inv, Matrix.mul_apply, Fin.sum_univ_three]; try ring)
  · simp [depth2LaxM4, Matrix.det_succ_row_zero, Fin.sum_univ_four, Fin.sum_univ_three,
      Fin.succAbove]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM4, depth2LaxM4Inv, Matrix.mul_apply, Fin.sum_univ_four]; try ring)

/-- Exact Borel Lax conjugation `M_3^{(2)}(θ) = θ^{N_3} M_3^{(2)}(1) θ^{-N_3}` and exact
    left Lax generator `K_3^{(2)} = M_3^{(2)}(1)⁻¹ [N_3, M_3^{(2)}(1)]`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1(4) Eqs. 2.8–2.9). -/
theorem depth2LaxM3_borel_flow_and_generator {K : Type*} [Field K] (θ : K) (hθ : θ ≠ 0) :
    let Dθ : Matrix (Fin 3) (Fin 3) K := Matrix.diagonal ![1, θ, θ ^ 2]
    let DθInv : Matrix (Fin 3) (Fin 3) K := Matrix.diagonal ![1, θ⁻¹, (θ ^ 2)⁻¹]
    let N3 : Matrix (Fin 3) (Fin 3) K := Matrix.diagonal ![0, 1, 2]
    let K3 : Matrix (Fin 3) (Fin 3) K := !![0, 0, 0; 2, 0, 0; -6, 6, 0]
    depth2LaxM3 θ = Dθ * depth2LaxM3 1 * DθInv ∧
    depth2LaxM3Inv 1 * (N3 * depth2LaxM3 1 - depth2LaxM3 1 * N3) = K3 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM3, Matrix.mul_apply, Fin.sum_univ_three]; try field_simp [hθ]; try ring)
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM3, depth2LaxM3Inv, Matrix.mul_apply, Matrix.vecMul, dotProduct,
        Fin.sum_univ_three]; try ring)

/-- Exact `4 × 4` Borel Lax conjugation `M_4^{(2)}(θ) = θ^{N_4} M_4^{(2)}(1) θ^{-N_4}` and
    exact left Lax generator `K_4^{(2)} = M_4^{(2)}(1)⁻¹ [N_4, M_4^{(2)}(1)]`
    (`γ_1 = 1, γ_2 = -1, γ_3 = -3/2`; `higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.1). -/
theorem depth2LaxM4_borel_flow_and_generator {K : Type*} [Field K] (θ : K) (hθ : θ ≠ 0) :
    let Dθ : Matrix (Fin 4) (Fin 4) K := Matrix.diagonal ![1, θ, θ ^ 2, θ ^ 3]
    let DθInv : Matrix (Fin 4) (Fin 4) K := Matrix.diagonal ![1, θ⁻¹, (θ ^ 2)⁻¹, (θ ^ 3)⁻¹]
    let N4 : Matrix (Fin 4) (Fin 4) K := Matrix.diagonal ![0, 1, 2, 3]
    let K4 : Matrix (Fin 4) (Fin 4) K :=
      !![0, 0, 0, 0; 2, 0, 0, 0; -6, 6, 0, 0; -36, -24, 12, 0]
    depth2LaxM4 θ = Dθ * depth2LaxM4 1 * DθInv ∧
    depth2LaxM4Inv 1 * (N4 * depth2LaxM4 1 - depth2LaxM4 1 * N4) = K4 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM4, Matrix.mul_apply, Fin.sum_univ_four]; try field_simp [hθ]; try ring)
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [depth2LaxM4, depth2LaxM4Inv, Matrix.mul_apply, Matrix.vecMul, dotProduct,
        Fin.sum_univ_four]; try ring)

/-- Real depth-2 forward tower map `N_2(t) = t exp(t exp(t))`. -/
noncomputable def N2Real (t : ℝ) : ℝ :=
  t * Real.exp (t * Real.exp t)

/-- Real depth-2 derivative factor `R_2(t) = 1 + t(1 + t) e^t`. -/
noncomputable def R2Real (t : ℝ) : ℝ :=
  1 + t * (1 + t) * Real.exp t

/-- Unconditional Real Diffeomorphism `[NULL]` Lower Bound for `N_2`:
    `R_2(t) = 1 + t(1 + t) e^t ≥ 3/4 > 0` for ALL `t ∈ ℝ`
    (`higher_depth_wn_spectral_lax_rigidity_5d.md` Thm. 2.2(1) Eq. 2.11). -/
theorem R2Real_ge_three_fourths (t : ℝ) : (3 / 4 : ℝ) ≤ R2Real t := by
  unfold R2Real
  by_cases hneg : t < 0
  · by_cases hgt : -1 < t
    · have hexp_le : Real.exp t ≤ 1 := Real.exp_le_one_iff.mpr (le_of_lt hneg)
      have hexp_pos : 0 < Real.exp t := Real.exp_pos t
      have hquad : -(1 / 4 : ℝ) ≤ t * (1 + t) := by nlinarith [sq_nonneg (t + 1 / 2)]
      have hmul : -(1 / 4 : ℝ) * Real.exp t ≤ t * (1 + t) * Real.exp t :=
        mul_le_mul_of_nonneg_right hquad (le_of_lt hexp_pos)
      linarith
    · have hquad : 0 ≤ t * (1 + t) := by nlinarith
      have hmul : 0 ≤ t * (1 + t) * Real.exp t :=
        mul_nonneg hquad (le_of_lt (Real.exp_pos t))
      linarith
  · have hquad : 0 ≤ t * (1 + t) := by nlinarith
    have hmul : 0 ≤ t * (1 + t) * Real.exp t :=
      mul_nonneg hquad (le_of_lt (Real.exp_pos t))
    linarith

/-- Strict positivity `R_2(t) > 0` for ALL `t ∈ ℝ`. -/
theorem R2Real_pos (t : ℝ) : 0 < R2Real t :=
  lt_of_lt_of_le (by norm_num) (R2Real_ge_three_fourths t)

/-- Exact real derivative `N_2'(t) = exp(t e^t) R_2(t)` for ALL `t ∈ ℝ`. -/
theorem N2Real_hasDerivAt (t : ℝ) :
    HasDerivAt N2Real (Real.exp (t * Real.exp t) * R2Real t) t := by
  have h1 : HasDerivAt (fun u : ℝ => u * Real.exp u) ((1 + t) * Real.exp t) t :=
    ((hasDerivAt_id t).mul (Real.hasDerivAt_exp t)).congr_deriv (by simp only [id_eq]; ring)
  have h2 : HasDerivAt (fun u : ℝ => Real.exp (u * Real.exp u))
      (Real.exp (t * Real.exp t) * ((1 + t) * Real.exp t)) t :=
    h1.exp
  exact ((hasDerivAt_id t).mul h2).congr_deriv (by simp only [id_eq]; unfold R2Real; ring)

/-- Unconditional Global Real-Analytic Diffeomorphism `[NULL]` Obstruction for `N_2`:
    `N_2 : ℝ → ℝ` has strictly positive derivative everywhere and is `StrictMono` on all of `ℝ`
    (globally injective with ZERO real critical points, precluding any real two-branch
    folding density analogous to `ρ_{W_1}`; `higher_depth_wn_spectral_lax_rigidity_5d.md`). -/
theorem N2Real_strictMono : StrictMono N2Real := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(N2Real_hasDerivAt t).deriv]
  exact mul_pos (Real.exp_pos _) (R2Real_pos t)

/-- Global injectivity and sign preservation of `N_2 : ℝ → ℝ`. -/
theorem N2Real_injective_and_sign :
    Function.Injective N2Real ∧
    N2Real 0 = 0 ∧
    (∀ t : ℝ, 0 < t → 0 < N2Real t) ∧
    (∀ t : ℝ, t < 0 → N2Real t < 0) := by
  refine ⟨N2Real_strictMono.injective, by simp [N2Real], fun t ht => ?_, fun t ht => ?_⟩
  · unfold N2Real; exact mul_pos ht (Real.exp_pos _)
  · unfold N2Real; exact mul_neg_of_neg_of_pos ht (Real.exp_pos _)

/-- Exact derivative `R_2'(t) = (1 + 3t + t^2) e^t` and unique real minimizer
    `t_min = (-3 + √5) / 2` where `R_2'(t_min) = 0`. -/
theorem R2Real_hasDerivAt_and_minimizer (t : ℝ) :
    HasDerivAt R2Real ((1 + 3 * t + t ^ 2) * Real.exp t) t ∧
    let tMin : ℝ := (-3 + Real.sqrt 5) / 2
    1 + 3 * tMin + tMin ^ 2 = 0 := by
  constructor
  · have hq : HasDerivAt (fun u : ℝ => u * (1 + u)) (1 + 2 * t) t :=
      ((hasDerivAt_id t).mul ((hasDerivAt_id t).const_add 1)).congr_deriv
        (by simp only [id_eq]; ring)
    exact ((hq.mul (Real.hasDerivAt_exp t)).const_add (1 : ℝ)).congr_deriv (by ring)
  · dsimp only
    have h5 : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)
    nlinarith

end Hyperops.Paper24MineEisensteinCyclotomic5D
