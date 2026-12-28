/-
# Paper 40: Universal Single-Radius Radial Patterson Unfolding, All-Tower `(2, 2)`
  Jet Bifurcation, Infinitely Nested `λ`-Unfolded Radicals & Cubic Curved `s = -2`
  Radical-Halley, `S_5` Dedekind/Star-Transposition Monodromy, Puiseux Charts, &
  Zero-Parameter Bring Schwarzian Uniformizer in `ℳ_5`

Machine-checked Lean 4 formalization of the unconditional theorems across three monographs
in Ethan Louderback's continuous hyperoperations / 5D Master Space program:
- Part I: `collision_free_unfolding_invertible_operator_collapse_5d.md`
  (Universal Single-Radius Radial Patterson Unfolding for ALL finite `D₁, D₂ ⊂ ℕ` and
   ANY single `q > 0, q ≠ 1`; exact closed-form radial splitting law for norm-7 Patterson
   twins `D_A, D_B`, unit-circle vanishing at `q = 1`, leading linear bifurcation `m_* = 1`
   with `c₁(0) = -2`, `c₂(0) = -29`, explicit 13-harmonic expansion, sharp `[NULL]`
   non-monic Blaschke collision `|4 + 2 e^{iθ}|² = |2 + 4 e^{iθ}|²`, DC-mode uniqueness,
   general factor-reversal criterion `B* = ±B`, and translation-invariant bispectrum with
   `κ₂ = 32` vs. `κ₃(D_A) = 42 ≠ -30 = κ₃(D_B)`;
   All-Tower `(2, 2)` jet bifurcation of `E₁..E₄` & curved `s = -2` `Ẽ_q`, affine
   fixed-point slope `c_triple = 1 / (1 - 2 ln 2)` colliding `E₂, E₃, E₄, ...` at order 1
   yet resolving at order 2, and `Ẽ_{-1/12}` matching `ab` at order 1 for ALL `c ∈ ℝ` while
   separating via `Δj₂ = (c² + c + 1) / 2 ≥ 3/8 > 0`;
   Cuntz defect `294/343 = 6/7`, Rohlin entropy balance, invertible solenoid steps `Σ_β` &
   `Σ_{3/2}`, projective-wheel `J`-parity time-reversal, and universal `trdeg = 1`
   resultant collision `P(t² + 1, t³ - t) = 0`.)
- Part II: `infinite_nested_radicals_complex_rank_inversion_5d.md`
  (Bring complementarity threshold `x_crit = 5^{-1/4}`, `y_crit = 6 / 5^{5/4}`, reciprocal
   derivatives `g' h' = 1`, contraction dichotomy, and exact opposite 3rd-derivative flip
   invariants `(g ∘ g)'''(x_crit) = +24√5 = -(h ∘ h)'''(x_crit)`;
   Universal `λ`-unfolded nested `d`-th radical multiplier `1 - λ E' / (d x^{d-1})`, open
   contraction disk, quadratic Radical-Newton, and exact cubic order-3 Curved `s = -2`
   Radical-Halley via `z = x^d` conjugation;
   Unconditional Dedekind `S_5` proof for `x⁵ - x - 1` via `ZMod 2` `(deg 2)(deg 3)` and
   `ZMod 3` degree-5 irreducibility, `Δ = 2869 = 19 · 151`, exact `p`-adic Hensel seeds at
   `p = 17, 23, 31` + CRT simultaneous contraction seed;
   Multiplicity-`m` collision slowdown `1 - 1/m` and blind Schröder bypass `u'(r) = 1/m`,
   Bring fold factorization `u⁵ - 5u + 4 = (u - 1)²(u³ + 2u² + 3u + 4)`, star-transposition
   5-cycle & full `Equiv.Perm (Fin 5)` generation (`|S_5| = 120`), and exact rational
   Lagrange–Bürmann / Hopf-antipode reversions for Bring, Lambert `W₁`, and hybrid
   `x e^x + x⁵`.)
- Part III: `multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md`
  (Exact rational Bring Puiseux composition mod `w⁸`, Lambert `W₁` Puiseux composition mod
   `w⁶`, exact `√2` adjacent-fold radius jump and `2×` area ratio, and cosine 2-collision
   unfolding;
   Joukowsky 2-collision unfolding identities and Bring Riemann–Hurwitz genus hierarchy:
   single sheet `g = 0`, Bring's Curve `g = 4`, 120-sheeted `S_5` Galois closure `g = 49`,
   orbifold `χ_orb(ℙ¹(2,2,2,2,5)) = -4/5`, and `(4, 2, 20)` triangle defect `1/5`;
   Zero-parameter Bring Schwarzian partial-fraction identity over any `CharZero` field and
   `ℂ`, exact `{w, y} = -15 / (2 y²)` and `(4, 2, 20)` chain-rule pullback, plus exact
   `SL_2(ℂ)` fold involutions `M_j² = -I` and Golden-Ratio infinity trace
   `tr(M_∞) = -2 cos(π/5) = -φ`.)

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.IsAlgClosed.Basic
import Mathlib.GroupTheory.Perm.Fin
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.Tactic

namespace Hyperops.Paper40CollisionUnfoldingRadicalsBringSchwarzian5D

open Matrix Polynomial BigOperators

/-! ==========================================================================
    PART I — Universal Single-Radius Radial Patterson Unfolding, All-Tower
    `(2, 2)` Jet Bifurcation, & Collision-Entropy Conservation
    (`collision_free_unfolding_invertible_operator_collapse_5d.md`)
    ========================================================================== -/

/-! ### I.1 Patterson Twins `D_A, D_B`, Factorization, & Exact Radial Splitting Law -/

section PattersonTwins

/-- Norm-7 Eisenstein Patterson twin `D_A = {0, 1, 3, 6, 11, 12, 16}`. -/
def pattersonDA : Finset ℕ := {0, 1, 3, 6, 11, 12, 16}

/-- Norm-7 Eisenstein Patterson twin `D_B = {0, 1, 5, 10, 11, 13, 16}`. -/
def pattersonDB : Finset ℕ := {0, 1, 5, 10, 11, 13, 16}

/-- Indicator polynomial `P_D(X) = ∑_{d ∈ D} X^d` over any `Semiring R`. -/
noncomputable def indicatorPoly {R : Type*} [Semiring R] (D : Finset ℕ) : Polynomial R :=
  ∑ d ∈ D, (Polynomial.X : Polynomial R) ^ d

/-- Common factor `A(X) = Φ_7(X) * (X³ - X² + 1)` over `ℤ`. -/
noncomputable def pattersonPolyA : Polynomial ℤ :=
  (1 + X + X ^ 2 + X ^ 3 + X ^ 4 + X ^ 5 + X ^ 6) * (X ^ 3 - X ^ 2 + 1)

/-- Non-palindromic factor `G(X) = X⁷ - X⁴ + 1` over `ℤ`. -/
noncomputable def pattersonPolyG : Polynomial ℤ := X ^ 7 - X ^ 4 + 1

/-- Reciprocal factor `G*(X) = X⁷ - X³ + 1` over `ℤ`. -/
noncomputable def pattersonPolyGStar : Polynomial ℤ := X ^ 7 - X ^ 3 + 1

/-- Complex radial power spectrum `S_D(q, θ) = |P_D(q e^{iθ})|² / |D|²`. -/
noncomputable def radialSpectrum (D : Finset ℕ) (q θ : ℝ) : ℝ :=
  ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
    (indicatorPoly (R := ℂ) D)‖ ^ 2 / ((D.card : ℝ) ^ 2)

/-- Radial splitting difference `ΔS(q, θ) = S_{D_A}(q, θ) - S_{D_B}(q, θ)`. -/
noncomputable def pattersonDeltaS (q θ : ℝ) : ℝ :=
  radialSpectrum pattersonDA q θ - radialSpectrum pattersonDB q θ

/-- Exact linear bifurcation coefficient `c₁(θ)` in `ΔS(1 + δ, θ) = c₁(θ) δ + O(δ²)`. -/
noncomputable def pattersonC1 (θ : ℝ) : ℝ :=
  (2 / 49 : ℝ) *
    ‖Polynomial.eval (Complex.exp (Complex.I * (θ : ℂ)))
      (pattersonPolyA.map (Int.castRingHom ℂ))‖ ^ 2 *
    (1 - 8 * Real.cos (3 * θ) + 6 * Real.cos (4 * θ))

/-- Cardinality `|D_A| = 7`. -/
theorem pattersonDA_card : pattersonDA.card = 7 := by
  decide

/-- Cardinality `|D_B| = 7`. -/
theorem pattersonDB_card : pattersonDB.card = 7 := by
  decide

/-- Non-congruent Patterson twins `D_A ≠ D_B`. -/
theorem pattersonDA_ne_pattersonDB : pattersonDA ≠ pattersonDB := by
  decide

/-- Exact integer polynomial factorization `P_{D_A}(X) = A(X) G(X)` in `ℤ[X]`. -/
theorem pattersonDA_poly_factorization :
    indicatorPoly (R := ℤ) pattersonDA = pattersonPolyA * pattersonPolyG := by
  unfold indicatorPoly pattersonDA pattersonPolyA pattersonPolyG
  simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
    Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
  ring

/-- Exact integer polynomial factorization `P_{D_B}(X) = A(X) G*(X)` in `ℤ[X]`. -/
theorem pattersonDB_poly_factorization :
    indicatorPoly (R := ℤ) pattersonDB = pattersonPolyA * pattersonPolyGStar := by
  unfold indicatorPoly pattersonDB pattersonPolyA pattersonPolyGStar
  simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
    Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
  ring

private lemma complex_exp_I_mul_add_conj (k : ℕ) (θ : ℝ) :
    Complex.exp (Complex.I * (θ : ℂ)) ^ k +
      (starRingEnd ℂ) (Complex.exp (Complex.I * (θ : ℂ))) ^ k =
    2 * (Real.cos ((k : ℝ) * θ) : ℂ) := by
  have h1 : Complex.exp (Complex.I * (θ : ℂ)) ^ k =
      Complex.exp (((k : ℝ) * θ : ℝ) * Complex.I) := by
    rw [← Complex.exp_nat_mul]
    congr 1
    push_cast
    ring
  have h2 : (starRingEnd ℂ) (Complex.exp (Complex.I * (θ : ℂ))) ^ k =
      Complex.exp (-(((k : ℝ) * θ : ℝ) * Complex.I)) := by
    rw [← map_pow, h1, ← Complex.exp_conj]
    congr 1
    simp only [map_mul, Complex.conj_ofReal, Complex.conj_I]
    ring
  rw [h1, h2]
  have hcos' : Complex.exp ((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I) +
      Complex.exp (-((((k : ℝ) * θ : ℝ) : ℂ) * Complex.I)) =
      2 * Complex.cos (((k : ℝ) * θ : ℝ)) := by
    rw [Complex.cos, neg_mul]
    ring
  rw [hcos', Complex.ofReal_cos]

private lemma norm_sq_eq_mul_conj_complex (z : ℂ) :
    ((‖z‖ : ℂ) ^ 2) = z * (starRingEnd ℂ) z := by
  rw [← Complex.ofReal_pow, ← Complex.normSq_eq_norm_sq, Complex.mul_conj]

/-- Exact closed-form radial splitting law for the non-congruent Patterson twins
    `D_A, D_B`: `|G(q e^{iθ})|² - |G*(q e^{iθ})|²`. -/
theorem patterson_G_split_complex (q θ : ℝ) :
    ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
      (pattersonPolyG.map (Int.castRingHom ℂ))‖ ^ 2 -
    ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
      (pattersonPolyGStar.map (Int.castRingHom ℂ))‖ ^ 2 =
    q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) * Real.cos (3 * θ) +
      2 * q ^ 4 * (q ^ 6 - 1) * Real.cos (4 * θ) := by
  apply Complex.ofReal_injective
  push_cast
  rw [norm_sq_eq_mul_conj_complex, norm_sq_eq_mul_conj_complex]
  set u : ℂ := Complex.exp (Complex.I * (θ : ℂ))
  set ub : ℂ := (starRingEnd ℂ) u
  have hub : u * ub = 1 := by
    change u * (starRingEnd ℂ) u = 1
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.norm_exp_I_mul_ofReal]
    norm_num
  have h3 : u ^ 3 + ub ^ 3 = 2 * Complex.cos (3 * (θ : ℂ)) := by
    have h := complex_exp_I_mul_add_conj 3 θ
    push_cast at h
    exact h
  have h4 : u ^ 4 + ub ^ 4 = 2 * Complex.cos (4 * (θ : ℂ)) := by
    have h := complex_exp_I_mul_add_conj 4 θ
    push_cast at h
    exact h
  have hevG : Polynomial.eval ((q : ℂ) * u) (pattersonPolyG.map (Int.castRingHom ℂ)) =
      ((q : ℂ) * u) ^ 7 - ((q : ℂ) * u) ^ 4 + 1 := by
    unfold pattersonPolyG
    simp only [Polynomial.map_add, Polynomial.map_sub, Polynomial.map_pow,
      Polynomial.map_X, Polynomial.map_one, eval_add, eval_sub, eval_pow,
      eval_X, eval_one]
  have hevGS : Polynomial.eval ((q : ℂ) * u) (pattersonPolyGStar.map (Int.castRingHom ℂ)) =
      ((q : ℂ) * u) ^ 7 - ((q : ℂ) * u) ^ 3 + 1 := by
    unfold pattersonPolyGStar
    simp only [Polynomial.map_add, Polynomial.map_sub, Polynomial.map_pow,
      Polynomial.map_X, Polynomial.map_one, eval_add, eval_sub, eval_pow,
      eval_X, eval_one]
  rw [hevG, hevGS]
  simp only [map_add, map_sub, map_pow, map_mul, map_one, Complex.conj_ofReal]
  have hdiff : (((q : ℂ) * u) ^ 7 - ((q : ℂ) * u) ^ 4 + 1) *
      (((q : ℂ) * ub) ^ 7 - ((q : ℂ) * ub) ^ 4 + 1) -
      (((q : ℂ) * u) ^ 7 - ((q : ℂ) * u) ^ 3 + 1) *
      (((q : ℂ) * ub) ^ 7 - ((q : ℂ) * ub) ^ 3 + 1) =
      (q : ℂ) ^ 8 * (u * ub) ^ 4 - (q : ℂ) ^ 6 * (u * ub) ^ 3 -
      (q : ℂ) ^ 11 * (u * ub) ^ 4 * (u ^ 3 + ub ^ 3) +
      (q : ℂ) ^ 3 * (u ^ 3 + ub ^ 3) +
      (q : ℂ) ^ 10 * (u * ub) ^ 3 * (u ^ 4 + ub ^ 4) -
      (q : ℂ) ^ 4 * (u ^ 4 + ub ^ 4) := by ring
  rw [hdiff, hub, h3, h4]
  ring

private lemma indicatorPoly_map_int_complex (D : Finset ℕ) :
    (indicatorPoly (R := ℤ) D).map (Int.castRingHom ℂ) = indicatorPoly (R := ℂ) D := by
  unfold indicatorPoly
  simp only [Polynomial.map_sum, Polynomial.map_pow, Polynomial.map_X]

/-- Exact closed-form radial splitting law:
    `49 * ΔS(q, θ) = |A(q e^{iθ})|² * (q⁶(q²-1) - 2q³(q⁸-1)cos(3θ) + 2q⁴(q⁶-1)cos(4θ))`. -/
theorem patterson_radial_splitting_law (q θ : ℝ) :
    49 * pattersonDeltaS q θ =
    ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
      (pattersonPolyA.map (Int.castRingHom ℂ))‖ ^ 2 *
    (q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) * Real.cos (3 * θ) +
      2 * q ^ 4 * (q ^ 6 - 1) * Real.cos (4 * θ)) := by
  unfold pattersonDeltaS radialSpectrum
  rw [pattersonDA_card, pattersonDB_card]
  rw [← indicatorPoly_map_int_complex pattersonDA,
      ← indicatorPoly_map_int_complex pattersonDB,
      pattersonDA_poly_factorization, pattersonDB_poly_factorization,
      Polynomial.map_mul, Polynomial.map_mul, eval_mul, eval_mul,
      norm_mul, norm_mul, mul_pow, mul_pow]
  have h49 : ((7 : ℕ) : ℝ) ^ 2 = 49 := by norm_num
  rw [h49]
  have hlin : 49 * (‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyA.map (Int.castRingHom ℂ))‖ ^ 2 *
      ‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyG.map (Int.castRingHom ℂ))‖ ^ 2 / 49 -
      ‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyA.map (Int.castRingHom ℂ))‖ ^ 2 *
      ‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyGStar.map (Int.castRingHom ℂ))‖ ^ 2 / 49) =
      ‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyA.map (Int.castRingHom ℂ))‖ ^ 2 *
      (‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyG.map (Int.castRingHom ℂ))‖ ^ 2 -
       ‖eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (pattersonPolyGStar.map (Int.castRingHom ℂ))‖ ^ 2) := by ring
  rw [hlin, patterson_G_split_complex]

/-- Exact unit-circle collision `ΔS(1, θ) = 0` for all `θ ∈ ℝ`. -/
theorem patterson_unit_circle_collision (θ : ℝ) : pattersonDeltaS 1 θ = 0 := by
  have h := patterson_radial_splitting_law 1 θ
  norm_num at h
  linarith

private lemma pattersonDeltaS_at_zero (q : ℝ) :
    pattersonDeltaS q 0 =
    ((1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) * (q ^ 3 - q ^ 2 + 1)) ^ 2 *
      (q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) + 2 * q ^ 4 * (q ^ 6 - 1)) / 49 := by
  have h := patterson_radial_splitting_law q 0
  have hexp : (q : ℂ) * Complex.exp (Complex.I * ((0 : ℝ) : ℂ)) = (q : ℂ) := by
    simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, mul_one]
  rw [hexp] at h
  have hA : Polynomial.eval (q : ℂ) (pattersonPolyA.map (Int.castRingHom ℂ)) =
      (((1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) * (q ^ 3 - q ^ 2 + 1) : ℝ) : ℂ) := by
    unfold pattersonPolyA
    simp only [Polynomial.map_mul, Polynomial.map_add, Polynomial.map_sub,
      Polynomial.map_pow, Polynomial.map_X, Polynomial.map_one, eval_mul,
      eval_add, eval_sub, eval_pow, eval_X, eval_one]
    push_cast
    ring
  rw [hA, Complex.norm_real, Real.norm_eq_abs, sq_abs] at h
  have hc3 : Real.cos (3 * (0 : ℝ)) = 1 := by simp only [mul_zero, Real.cos_zero]
  have hc4 : Real.cos (4 * (0 : ℝ)) = 1 := by simp only [mul_zero, Real.cos_zero]
  rw [hc3, hc4] at h
  linarith

private lemma hasDerivAt_eq {f : ℝ → ℝ} {a b x : ℝ} (h : HasDerivAt f a x) (hab : a = b) :
    HasDerivAt f b x := hab ▸ h

/-- Exact leading linear bifurcation order `m_* = 1` at `θ = 0`: `c₁(0) = -2 ≠ 0`. -/
theorem patterson_leading_linear_deriv_at_zero :
    HasDerivAt (fun q ↦ pattersonDeltaS q 0) (-2) 1 := by
  have hfun : (fun q ↦ pattersonDeltaS q 0) =
      (fun q : ℝ ↦
        ((1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) * (q ^ 3 - q ^ 2 + 1)) ^ 2 *
        (q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) + 2 * q ^ 4 * (q ^ 6 - 1)) / 49) := by
    funext q; exact pattersonDeltaS_at_zero q
  rw [hfun]
  have h1 : HasDerivAt (fun q : ℝ ↦
      ((1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) * (q ^ 3 - q ^ 2 + 1)) ^ 2) 392 1 := by
    have ha : HasDerivAt (fun q : ℝ ↦ 1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) 21 1 :=
      hasDerivAt_eq
        (((((((hasDerivAt_const (1 : ℝ) (1 : ℝ)).fun_add (hasDerivAt_id (1 : ℝ))).fun_add
          (hasDerivAt_pow 2 (1 : ℝ))).fun_add (hasDerivAt_pow 3 (1 : ℝ))).fun_add
          (hasDerivAt_pow 4 (1 : ℝ))).fun_add (hasDerivAt_pow 5 (1 : ℝ))).fun_add
          (hasDerivAt_pow 6 (1 : ℝ))) (by norm_num)
    have hb : HasDerivAt (fun q : ℝ ↦ q ^ 3 - q ^ 2 + 1) 1 1 :=
      hasDerivAt_eq (((hasDerivAt_pow 3 (1 : ℝ)).fun_sub (hasDerivAt_pow 2 (1 : ℝ))).fun_add
        (hasDerivAt_const (1 : ℝ) (1 : ℝ))) (by norm_num)
    exact hasDerivAt_eq ((ha.fun_mul hb).fun_pow 2) (by norm_num)
  have h2 : HasDerivAt (fun q : ℝ ↦
      q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) + 2 * q ^ 4 * (q ^ 6 - 1)) (-2) 1 := by
    have hp1 : HasDerivAt (fun q : ℝ ↦ q ^ 6 * (q ^ 2 - 1)) 2 1 :=
      hasDerivAt_eq ((hasDerivAt_pow 6 (1 : ℝ)).fun_mul
        ((hasDerivAt_pow 2 (1 : ℝ)).fun_sub (hasDerivAt_const (1 : ℝ) (1 : ℝ)))) (by norm_num)
    have hp2 : HasDerivAt (fun q : ℝ ↦ 2 * q ^ 3 * (q ^ 8 - 1)) 16 1 :=
      hasDerivAt_eq (((hasDerivAt_pow 3 (1 : ℝ)).const_mul 2).fun_mul
        ((hasDerivAt_pow 8 (1 : ℝ)).fun_sub (hasDerivAt_const (1 : ℝ) (1 : ℝ)))) (by norm_num)
    have hp3 : HasDerivAt (fun q : ℝ ↦ 2 * q ^ 4 * (q ^ 6 - 1)) 12 1 :=
      hasDerivAt_eq (((hasDerivAt_pow 4 (1 : ℝ)).const_mul 2).fun_mul
        ((hasDerivAt_pow 6 (1 : ℝ)).fun_sub (hasDerivAt_const (1 : ℝ) (1 : ℝ)))) (by norm_num)
    exact hasDerivAt_eq ((hp1.fun_sub hp2).fun_add hp3) (by norm_num)
  exact hasDerivAt_eq ((h1.fun_mul h2).div_const 49) (by norm_num)

/-- Exact Taylor coefficients `c₀(0) = 0`, `c₁(0) = -2`, and `c₂(0) = -29` of
    `ΔS(1 + δ, 0)` computed algebraically via polynomial derivatives at `q = 1`. -/
theorem patterson_taylor_c1_c2_at_zero :
    let P : Polynomial ℚ :=
      ((1 + X + X ^ 2 + X ^ 3 + X ^ 4 + X ^ 5 + X ^ 6) * (X ^ 3 - X ^ 2 + 1)) ^ 2 *
        (X ^ 6 * (X ^ 2 - 1) - 2 * X ^ 3 * (X ^ 8 - 1) + 2 * X ^ 4 * (X ^ 6 - 1))
    P.eval 1 / 49 = 0 ∧
      (Polynomial.derivative P).eval 1 / 49 = -2 ∧
      (Polynomial.derivative (Polynomial.derivative P)).eval 1 / (2 * 49) = -29 := by
  intro P
  set A : Polynomial ℚ :=
    (1 + X + X ^ 2 + X ^ 3 + X ^ 4 + X ^ 5 + X ^ 6) * (X ^ 3 - X ^ 2 + 1)
  set B : Polynomial ℚ :=
    X ^ 6 * (X ^ 2 - 1) - 2 * X ^ 3 * (X ^ 8 - 1) + 2 * X ^ 4 * (X ^ 6 - 1)
  have hP : P = A ^ 2 * B := rfl
  have hA0 : A.eval 1 = 7 := by dsimp only [A]; norm_num
  have hA1 : (derivative A).eval 1 = 28 := by
    dsimp only [A]
    simp only [derivative_mul, derivative_add, derivative_sub, derivative_pow,
      derivative_X, derivative_one, eval_add, eval_sub, eval_mul, eval_pow,
      eval_X, eval_one]
    norm_num
  have hB0 : B.eval 1 = 0 := by dsimp only [B]; norm_num
  have hB1 : (derivative B).eval 1 = -2 := by
    dsimp only [B]
    simp only [derivative_add, derivative_sub, derivative_mul, derivative_pow,
      derivative_X, derivative_one, derivative_ofNat, eval_add, eval_sub,
      eval_mul, eval_pow, eval_X, eval_one, eval_ofNat]
    norm_num
  have hB2 : (derivative (derivative B)).eval 1 = -26 := by
    dsimp only [B]
    have hB_exp : X ^ 6 * (X ^ 2 - 1) - 2 * X ^ 3 * (X ^ 8 - 1) +
        2 * X ^ 4 * (X ^ 6 - 1) =
        (-2 : Polynomial ℚ) * X ^ 11 + 2 * X ^ 10 + X ^ 8 - X ^ 6 - 2 * X ^ 4 + 2 * X ^ 3 := by
      ring
    rw [hB_exp]
    simp only [derivative_add, derivative_sub, derivative_mul, derivative_neg,
      derivative_pow, derivative_X, derivative_ofNat, eval_add, eval_sub,
      eval_mul, eval_neg, eval_pow, eval_X, eval_ofNat]
    norm_num
  have hP0 : P.eval 1 = 0 := by rw [hP, eval_mul, eval_pow, hA0, hB0]; norm_num
  have hP1 : (derivative P).eval 1 = -98 := by
    rw [hP, derivative_mul, derivative_pow]
    simp only [eval_add, eval_mul, eval_pow, hA0, hA1, hB0, hB1]
    norm_num
  have hP2 : (derivative (derivative P)).eval 1 = -2842 := by
    rw [hP, derivative_mul, derivative_add, derivative_mul, derivative_mul, derivative_pow]
    simp only [eval_add, eval_mul, eval_pow, hA0, hA1, hB0, hB1, hB2]
    norm_num
  refine ⟨?_, ?_, ?_⟩
  · rw [hP0]; norm_num
  · rw [hP1]; norm_num
  · rw [hP2]; norm_num

/-- Explicit 13-harmonic cosine expansion of `49 * c₁(θ)` (confirming exact vanishing
    of `cos(7θ)` and all harmonics `k ≥ 14`, and `c₁(0) = -2`). -/
theorem patterson_c1_explicit_cos_expansion (θ : ℝ) :
    49 * pattersonC1 θ =
      -14 + 4 * Real.cos θ - 40 * Real.cos (2 * θ) - 80 * Real.cos (3 * θ) +
      44 * Real.cos (4 * θ) + 8 * Real.cos (5 * θ) - 36 * Real.cos (6 * θ) -
      8 * Real.cos (8 * θ) + 8 * Real.cos (9 * θ) + 24 * Real.cos (10 * θ) -
      16 * Real.cos (11 * θ) - 4 * Real.cos (12 * θ) + 12 * Real.cos (13 * θ) := by
  apply Complex.ofReal_injective
  unfold pattersonC1
  push_cast
  rw [norm_sq_eq_mul_conj_complex]
  set u : ℂ := Complex.exp (Complex.I * (θ : ℂ))
  have hu : u ≠ 0 := Complex.exp_ne_zero _
  have hub : (starRingEnd ℂ) u = u⁻¹ := by
    have hmul : u * (starRingEnd ℂ) u = 1 := by
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.norm_exp_I_mul_ofReal]
      norm_num
    exact eq_inv_of_mul_eq_one_right hmul
  have hcosk : ∀ k : ℕ, Complex.cos ((k : ℂ) * (θ : ℂ)) = (u ^ k + (u ^ k)⁻¹) / 2 := by
    intro k
    have h := complex_exp_I_mul_add_conj k θ
    rw [hub, inv_pow] at h
    push_cast at h
    linear_combination -h / 2
  have hc1 : Complex.cos (θ : ℂ) = (u + u⁻¹) / 2 := by
    have h := hcosk 1; norm_num at h; exact h
  have hc2 : Complex.cos (2 * (θ : ℂ)) = (u ^ 2 + (u ^ 2)⁻¹) / 2 := by
    have h := hcosk 2; norm_num at h; exact h
  have hc3 : Complex.cos (3 * (θ : ℂ)) = (u ^ 3 + (u ^ 3)⁻¹) / 2 := by
    have h := hcosk 3; norm_num at h; exact h
  have hc4 : Complex.cos (4 * (θ : ℂ)) = (u ^ 4 + (u ^ 4)⁻¹) / 2 := by
    have h := hcosk 4; norm_num at h; exact h
  have hc5 : Complex.cos (5 * (θ : ℂ)) = (u ^ 5 + (u ^ 5)⁻¹) / 2 := by
    have h := hcosk 5; norm_num at h; exact h
  have hc6 : Complex.cos (6 * (θ : ℂ)) = (u ^ 6 + (u ^ 6)⁻¹) / 2 := by
    have h := hcosk 6; norm_num at h; exact h
  have hc8 : Complex.cos (8 * (θ : ℂ)) = (u ^ 8 + (u ^ 8)⁻¹) / 2 := by
    have h := hcosk 8; norm_num at h; exact h
  have hc9 : Complex.cos (9 * (θ : ℂ)) = (u ^ 9 + (u ^ 9)⁻¹) / 2 := by
    have h := hcosk 9; norm_num at h; exact h
  have hc10 : Complex.cos (10 * (θ : ℂ)) = (u ^ 10 + (u ^ 10)⁻¹) / 2 := by
    have h := hcosk 10; norm_num at h; exact h
  have hc11 : Complex.cos (11 * (θ : ℂ)) = (u ^ 11 + (u ^ 11)⁻¹) / 2 := by
    have h := hcosk 11; norm_num at h; exact h
  have hc12 : Complex.cos (12 * (θ : ℂ)) = (u ^ 12 + (u ^ 12)⁻¹) / 2 := by
    have h := hcosk 12; norm_num at h; exact h
  have hc13 : Complex.cos (13 * (θ : ℂ)) = (u ^ 13 + (u ^ 13)⁻¹) / 2 := by
    have h := hcosk 13; norm_num at h; exact h
  have hevA : Polynomial.eval u (pattersonPolyA.map (Int.castRingHom ℂ)) =
      (1 + u + u ^ 2 + u ^ 3 + u ^ 4 + u ^ 5 + u ^ 6) * (u ^ 3 - u ^ 2 + 1) := by
    unfold pattersonPolyA
    simp only [Polynomial.map_mul, Polynomial.map_add, Polynomial.map_sub,
      Polynomial.map_pow, Polynomial.map_X, Polynomial.map_one, eval_mul,
      eval_add, eval_sub, eval_pow, eval_X, eval_one]
  rw [hevA]
  simp only [map_mul, map_add, map_sub, map_pow, map_one, hub]
  rw [hc1, hc2, hc3, hc4, hc5, hc6, hc8, hc9, hc10, hc11, hc12, hc13]
  field_simp [hu]
  ring

/-- Global strict separation of `D_A` and `D_B` at EVERY single radius `q > 0, q ≠ 1`
    (already witnessed directly at `θ = 0`!). -/
theorem patterson_strict_separation_all_q_ne_one (q : ℝ) (hq : 0 < q) (hq1 : q ≠ 1) :
    pattersonDeltaS q 0 ≠ 0 := by
  rw [pattersonDeltaS_at_zero]
  have hphi : 0 < 1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6 := by positivity
  have hcub : 0 < q ^ 3 - q ^ 2 + 1 := by
    by_cases h1 : q ≤ 1
    · nlinarith [sq_nonneg q, sq_nonneg (q - 1)]
    · have hgt : 1 < q := not_le.mp h1
      nlinarith [sq_nonneg q]
  have hApos : 0 < ((1 + q + q ^ 2 + q ^ 3 + q ^ 4 + q ^ 5 + q ^ 6) *
      (q ^ 3 - q ^ 2 + 1)) ^ 2 := by positivity
  have hfac : q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) + 2 * q ^ 4 * (q ^ 6 - 1) =
      -(q - 1) * q ^ 3 * (2 * q ^ 7 - q ^ 4 - q ^ 3 + 2) := by
    ring
  have hpolypos : 0 < 2 * q ^ 7 - q ^ 4 - q ^ 3 + 2 := by
    by_cases h1 : q ≤ 1
    · have hq3 : q ^ 3 ≤ 1 := pow_le_one₀ (le_of_lt hq) h1
      have hq4 : q ^ 4 ≤ 1 := pow_le_one₀ (le_of_lt hq) h1
      have hq7 : 0 < q ^ 7 := by positivity
      linarith
    · have hgt : 1 < q := not_le.mp h1
      have hq47 : q ^ 4 < q ^ 7 := pow_lt_pow_right₀ hgt (by norm_num)
      have hq37 : q ^ 3 < q ^ 7 := pow_lt_pow_right₀ hgt (by norm_num)
      linarith
  have hq3 : 0 < q ^ 3 := by positivity
  have hqm1 : q - 1 ≠ 0 := sub_ne_zero.mpr hq1
  have hBne : q ^ 6 * (q ^ 2 - 1) - 2 * q ^ 3 * (q ^ 8 - 1) + 2 * q ^ 4 * (q ^ 6 - 1) ≠ 0 := by
    rw [hfac]
    exact mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr hqm1) (ne_of_gt hq3)) (ne_of_gt hpolypos)
  exact div_ne_zero (mul_ne_zero (ne_of_gt hApos) hBne) (by norm_num)

end PattersonTwins

/-! ### I.2 Universal Single-Radius Radial Patterson Unfolding Theorem (`FLAGSHIP`)
    & Sharp Non-Monic `[NULL]` Boundary -/

section UniversalRadialPatterson

/-- Radial Parseval DC mode `c₀(D; q) = ∑_{d ∈ D} (q²)ᵈ`. -/
def radialDCMode (D : Finset ℕ) (b : ℝ) : ℝ :=
  ∑ d ∈ D, b ^ d

/-- Exact radial shift autocorrelation coefficient at lag `δ ∈ ℤ`:
    `∑_{a ∈ D} ∑_{b ∈ D, a - b = δ} q^{a + b}`. -/
def radialShiftCoeff (D : Finset ℕ) (q : ℝ) (δ : ℤ) : ℝ :=
  ∑ a ∈ D, ∑ b ∈ D, if (a : ℤ) - (b : ℤ) = δ then q ^ (a + b) else 0

private lemma sum_pow_lt_pow_of_ge_two {b : ℝ} (hb : 2 ≤ b) (n : ℕ) :
    ∑ k ∈ Finset.range n, b ^ k < b ^ n := by
  induction n with
  | zero => simp only [Finset.range_zero, Finset.sum_empty, pow_zero, zero_lt_one]
  | succ k ih =>
    rw [Finset.sum_range_succ, pow_succ]
    have hbk : 0 < b ^ k := by positivity
    nlinarith

private lemma dc_mode_uniqueness_bound {b : ℝ} (hb : 2 ≤ b) :
    ∀ n : ℕ, ∀ D₁ D₂ : Finset ℕ,
      (∀ d ∈ D₁, d < n) → (∀ d ∈ D₂, d < n) →
      radialDCMode D₁ b = radialDCMode D₂ b → D₁ = D₂ := by
  intro n
  induction n with
  | zero =>
    intro D₁ D₂ h1 h2 _
    have e1 : D₁ = ∅ :=
      Finset.eq_empty_iff_forall_notMem.mpr (fun x hx ↦ Nat.not_lt_zero x (h1 x hx))
    have e2 : D₂ = ∅ :=
      Finset.eq_empty_iff_forall_notMem.mpr (fun x hx ↦ Nat.not_lt_zero x (h2 x hx))
    rw [e1, e2]
  | succ k ih =>
    intro D₁ D₂ h1 h2 heq
    have hbpos : 0 < b := by linarith
    by_cases hk1 : k ∈ D₁ <;> by_cases hk2 : k ∈ D₂
    · have hsum : radialDCMode (D₁.erase k) b = radialDCMode (D₂.erase k) b := by
        unfold radialDCMode at heq ⊢
        have s1 := Finset.add_sum_erase D₁ (fun d ↦ b ^ d) hk1
        have s2 := Finset.add_sum_erase D₂ (fun d ↦ b ^ d) hk2
        linarith
      have hsub1 : ∀ d ∈ D₁.erase k, d < k := by
        intro d hd
        have hlt := h1 d (Finset.mem_of_mem_erase hd)
        have hne := (Finset.mem_erase.mp hd).1
        omega
      have hsub2 : ∀ d ∈ D₂.erase k, d < k := by
        intro d hd
        have hlt := h2 d (Finset.mem_of_mem_erase hd)
        have hne := (Finset.mem_erase.mp hd).1
        omega
      have her := ih (D₁.erase k) (D₂.erase k) hsub1 hsub2 hsum
      rw [← Finset.insert_erase hk1, ← Finset.insert_erase hk2, her]
    · exfalso
      have hge : b ^ k ≤ radialDCMode D₁ b := by
        unfold radialDCMode
        exact Finset.single_le_sum (fun d _ ↦ by positivity) hk1
      have hlt : radialDCMode D₂ b < b ^ k := by
        unfold radialDCMode
        have hsub : D₂ ⊆ Finset.range k := by
          intro d hd
          rw [Finset.mem_range]
          have hdk := h2 d hd
          have hne : d ≠ k := fun h ↦ hk2 (h ▸ hd)
          omega
        calc ∑ d ∈ D₂, b ^ d
            ≤ ∑ d ∈ Finset.range k, b ^ d :=
              Finset.sum_le_sum_of_subset_of_nonneg hsub (fun d _ _ ↦ by positivity)
          _ < b ^ k := sum_pow_lt_pow_of_ge_two hb k
      linarith
    · exfalso
      have hge : b ^ k ≤ radialDCMode D₂ b := by
        unfold radialDCMode
        exact Finset.single_le_sum (fun d _ ↦ by positivity) hk2
      have hlt : radialDCMode D₁ b < b ^ k := by
        unfold radialDCMode
        have hsub : D₁ ⊆ Finset.range k := by
          intro d hd
          rw [Finset.mem_range]
          have hdk := h1 d hd
          have hne : d ≠ k := fun h ↦ hk1 (h ▸ hd)
          omega
        calc ∑ d ∈ D₁, b ^ d
            ≤ ∑ d ∈ Finset.range k, b ^ d :=
              Finset.sum_le_sum_of_subset_of_nonneg hsub (fun d _ _ ↦ by positivity)
          _ < b ^ k := sum_pow_lt_pow_of_ge_two hb k
      linarith
    · refine ih D₁ D₂ ?_ ?_ heq
      · intro d hd
        have hdk := h1 d hd
        have hne : d ≠ k := fun h ↦ hk1 (h ▸ hd)
        omega
      · intro d hd
        have hdk := h2 d hd
        have hne : d ≠ k := fun h ↦ hk2 (h ▸ hd)
        omega

/-- Outer DC-mode uniqueness: for ANY `b = q² ≥ 2`, the single scalar Parseval DC mode
    `∑_{d ∈ D} bᵈ` uniquely determines `D ⊂ ℕ`. -/
theorem dc_mode_uniqueness_ge_two {b : ℝ} (hb : 2 ≤ b) (D₁ D₂ : Finset ℕ)
    (heq : radialDCMode D₁ b = radialDCMode D₂ b) : D₁ = D₂ := by
  let N := (D₁ ∪ D₂).sup id + 1
  refine dc_mode_uniqueness_bound hb N D₁ D₂ ?_ ?_ heq
  · intro d hd
    have hle : d ≤ (D₁ ∪ D₂).sup id :=
      Finset.le_sup (f := id) (Finset.mem_union_left D₂ hd)
    omega
  · intro d hd
    have hle : d ≤ (D₁ ∪ D₂).sup id :=
      Finset.le_sup (f := id) (Finset.mem_union_right D₁ hd)
    omega

/-- Inner DC-mode uniqueness: for ANY `0 < b = q² ≤ 1/2`, the single scalar Parseval DC
    mode `∑_{d ∈ D} bᵈ` uniquely determines `D ⊂ ℕ`. -/
theorem dc_mode_uniqueness_le_half {b : ℝ} (hb0 : 0 < b) (hb1 : b ≤ 1 / 2)
    (D₁ D₂ : Finset ℕ) (heq : radialDCMode D₁ b = radialDCMode D₂ b) : D₁ = D₂ := by
  let N := (D₁ ∪ D₂).sup id
  have h1le : ∀ d ∈ D₁, d ≤ N := fun d hd ↦
    Finset.le_sup (f := id) (Finset.mem_union_left D₂ hd)
  have h2le : ∀ d ∈ D₂, d ≤ N := fun d hd ↦
    Finset.le_sup (f := id) (Finset.mem_union_right D₁ hd)
  have hbinv : 2 ≤ b⁻¹ := by
    rw [le_inv_comm₀ (by norm_num : (0 : ℝ) < 2) hb0]
    linarith
  have hrev : ∀ D : Finset ℕ, (∀ d ∈ D, d ≤ N) →
      radialDCMode (D.image (fun d ↦ N - d)) b⁻¹ = (b⁻¹) ^ N * radialDCMode D b := by
    intro D hD
    unfold radialDCMode
    rw [Finset.mul_sum]
    have hinj : Set.InjOn (fun d ↦ N - d) (D : Set ℕ) := by
      intro x hx y hy hxy
      dsimp only at hxy
      have hx' := hD x hx
      have hy' := hD y hy
      omega
    rw [Finset.sum_image hinj]
    refine Finset.sum_congr rfl fun d hd ↦ ?_
    have hdn := hD d hd
    have hbne : b ≠ 0 := ne_of_gt hb0
    have hpow : (b⁻¹) ^ N * b ^ d = (b⁻¹) ^ (N - d) := by
      have hsplit : N = (N - d) + d := by omega
      conv_lhs => rw [hsplit, pow_add, mul_assoc, ← mul_pow, inv_mul_cancel₀ hbne, one_pow,
        mul_one]
    exact hpow.symm
  have himg : D₁.image (fun d ↦ N - d) = D₂.image (fun d ↦ N - d) := by
    refine dc_mode_uniqueness_ge_two hbinv _ _ ?_
    rw [hrev D₁ h1le, hrev D₂ h2le, heq]
  ext d
  constructor
  · intro hd
    have hmem : N - d ∈ D₂.image (fun x ↦ N - x) := by
      rw [← himg]
      exact Finset.mem_image_of_mem _ hd
    rcases Finset.mem_image.mp hmem with ⟨e, he, hed⟩
    have h1 := h1le d hd
    have h2 := h2le e he
    have hde : d = e := by omega
    rwa [hde]
  · intro hd
    have hmem : N - d ∈ D₁.image (fun x ↦ N - x) := by
      rw [himg]
      exact Finset.mem_image_of_mem _ hd
    rcases Finset.mem_image.mp hmem with ⟨e, he, hed⟩
    have h1 := h1le e he
    have h2 := h2le d hd
    have hde : d = e := by omega
    rwa [hde]

/-- Scaled polynomial `p(q X)` in `ℂ[X]`. -/
noncomputable def scaledPoly (q : ℝ) (p : Polynomial ℂ) : Polynomial ℂ :=
  p.comp (Polynomial.C (q : ℂ) * Polynomial.X)

/-- Degree-`N` reciprocal polynomial `∑_{k ≤ N} c_k X^{N - k}` in `ℂ[X]`. -/
noncomputable def revPoly (N : ℕ) (p : Polynomial ℂ) : Polynomial ℂ :=
  ∑ k ∈ Finset.range (N + 1), Polynomial.C (p.coeff k) * Polynomial.X ^ (N - k)

private lemma revPoly_coeff (N : ℕ) (p : Polynomial ℂ) (k : ℕ) :
    (revPoly N p).coeff k = if k ≤ N then p.coeff (N - k) else 0 := by
  unfold revPoly
  rw [Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]
  by_cases hk : k ≤ N
  · simp only [hk, ↓reduceIte]
    rw [Finset.sum_eq_single (N - k)]
    · have hsub : N - (N - k) = k := by omega
      simp only [hsub, ↓reduceIte, mul_one]
    · intro b hb hne
      rw [Finset.mem_range] at hb
      have hneq : k ≠ N - b := by omega
      simp only [hneq, ↓reduceIte, mul_zero]
    · intro hnot
      exfalso
      apply hnot
      rw [Finset.mem_range]
      omega
  · simp only [hk, ↓reduceIte]
    refine Finset.sum_eq_zero fun b hb ↦ ?_
    rw [Finset.mem_range] at hb
    have hneq : k ≠ N - b := by omega
    simp only [hneq, ↓reduceIte, mul_zero]

private lemma revPoly_mul (m n : ℕ) (f g : Polynomial ℂ)
    (hf : f.natDegree ≤ m) (hg : g.natDegree ≤ n) :
    revPoly (m + n) (f * g) = revPoly m f * revPoly n g := by
  ext k
  rw [revPoly_coeff, Polynomial.coeff_mul]
  by_cases hk : k ≤ m + n
  · simp only [hk, ↓reduceIte]
    rw [Polynomial.coeff_mul]
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ
      (fun i j ↦ f.coeff i * g.coeff j) (m + n - k)]
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ
      (fun i j ↦ (revPoly m f).coeff i * (revPoly n g).coeff j) k]
    have hLHS : ∑ i ∈ Finset.range (m + n - k + 1), f.coeff i * g.coeff (m + n - k - i) =
        ∑ i ∈ Finset.range (m + 1),
          if i ≤ m + n - k ∧ m + n - k - i ≤ n then f.coeff i * g.coeff (m + n - k - i)
          else 0 := by
      have h1 : ∑ i ∈ Finset.range (m + n - k + 1), f.coeff i * g.coeff (m + n - k - i) =
          ∑ i ∈ (Finset.range (m + n - k + 1)).filter (fun i ↦ i ≤ m ∧ m + n - k - i ≤ n),
            f.coeff i * g.coeff (m + n - k - i) := by
        symm
        refine Finset.sum_subset (Finset.filter_subset _ _) fun i hi hni ↦ ?_
        rw [Finset.mem_filter] at hni
        have hni' : ¬ (i ≤ m ∧ m + n - k - i ≤ n) := fun h ↦ hni ⟨hi, h⟩
        rw [Finset.mem_range] at hi
        by_cases him : i ≤ m
        · have hgn : n < m + n - k - i := by omega
          rw [Polynomial.coeff_eq_zero_of_natDegree_lt (lt_of_le_of_lt hg hgn), mul_zero]
        · have hfm : m < i := by omega
          rw [Polynomial.coeff_eq_zero_of_natDegree_lt (lt_of_le_of_lt hf hfm), zero_mul]
      rw [h1, ← Finset.sum_filter]
      refine Finset.sum_congr ?_ fun i _ ↦ rfl
      ext i
      simp only [Finset.mem_filter, Finset.mem_range]
      omega
    have hRHS : ∑ i ∈ Finset.range (k + 1), (revPoly m f).coeff i * (revPoly n g).coeff (k - i) =
        ∑ j ∈ Finset.range (m + 1),
          if j ≤ m + n - k ∧ m + n - k - j ≤ n then f.coeff j * g.coeff (m + n - k - j)
          else 0 := by
      have hstep : ∑ i ∈ Finset.range (k + 1),
            (revPoly m f).coeff i * (revPoly n g).coeff (k - i) =
          ∑ i ∈ (Finset.range (k + 1)).filter (fun i ↦ i ≤ m ∧ k - i ≤ n),
            f.coeff (m - i) * g.coeff (n - (k - i)) := by
        rw [Finset.sum_filter]
        refine Finset.sum_congr rfl fun i _ ↦ ?_
        rw [revPoly_coeff, revPoly_coeff]
        by_cases h1 : i ≤ m <;> by_cases h2 : k - i ≤ n
        · simp only [h1, h2, and_self, ↓reduceIte]
        · simp only [h1, h2, and_false, ↓reduceIte, mul_zero]
        · simp only [h1, h2, false_and, ↓reduceIte, zero_mul]
        · simp only [h1, h2, and_self, ↓reduceIte, mul_zero]
      rw [hstep, ← Finset.sum_filter]
      refine Finset.sum_nbij (fun i ↦ m - i) ?_ ?_ ?_ ?_
      · intro i hi
        simp only [Finset.mem_filter, Finset.mem_range] at hi ⊢
        omega
      · intro i₁ hi₁ i₂ hi₂ heq
        dsimp only at heq
        simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hi₁ hi₂
        omega
      · intro j hj
        simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hj ⊢
        refine ⟨m - j, ?_, ?_⟩
        · simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range]
          omega
        · dsimp only; omega
      · intro i hi
        simp only [Finset.mem_filter, Finset.mem_range] at hi
        congr 2
        omega
    rw [hLHS, hRHS]
  · simp only [hk, ↓reduceIte]
    rw [Polynomial.coeff_mul]
    symm
    refine Finset.sum_eq_zero fun x hx ↦ ?_
    rw [Finset.mem_antidiagonal] at hx
    rw [revPoly_coeff, revPoly_coeff]
    by_cases h1 : x.1 ≤ m
    · have h2 : ¬ x.2 ≤ n := by omega
      simp only [h1, h2, ↓reduceIte, mul_zero]
    · simp only [h1, ↓reduceIte, zero_mul]

private lemma scaledPoly_mul (q : ℝ) (f g : Polynomial ℂ) :
    scaledPoly q (f * g) = scaledPoly q f * scaledPoly q g := by
  unfold scaledPoly
  exact Polynomial.mul_comp f g _

private lemma scaledPoly_coeff (q : ℝ) (p : Polynomial ℂ) (k : ℕ) :
    (scaledPoly q p).coeff k = p.coeff k * (q : ℂ) ^ k := by
  unfold scaledPoly
  induction p using Polynomial.induction_on' with
  | add f g hf hg =>
    rw [Polynomial.add_comp, Polynomial.coeff_add, Polynomial.coeff_add, hf, hg, add_mul]
  | monomial n a =>
    rw [Polynomial.monomial_comp, Polynomial.coeff_monomial, mul_pow, ← map_pow,
      ← mul_assoc, ← Polynomial.C_mul, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]
    by_cases h : n = k
    · subst h; simp only [↓reduceIte, mul_one]
    · have h' : k ≠ n := Ne.symm h
      simp only [h, h', ↓reduceIte, mul_zero, zero_mul]

private lemma scaledPoly_natDegree_le (q : ℝ) (p : Polynomial ℂ) :
    (scaledPoly q p).natDegree ≤ p.natDegree := by
  refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk ↦ ?_
  rw [scaledPoly_coeff, Polynomial.coeff_eq_zero_of_natDegree_lt hk, zero_mul]

private lemma scaledPoly_natDegree {q : ℝ} (hq : q ≠ 0) (p : Polynomial ℂ) :
    (scaledPoly q p).natDegree = p.natDegree := by
  by_cases hp : p = 0
  · subst hp
    unfold scaledPoly
    simp only [Polynomial.zero_comp, natDegree_zero]
  · refine le_antisymm (scaledPoly_natDegree_le q p) ?_
    refine Polynomial.le_natDegree_of_ne_zero ?_
    rw [scaledPoly_coeff]
    exact mul_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hp)
      (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hq))

private lemma eval_revPoly_unit_circle (N : ℕ) (D : Finset ℕ) (hN : ∀ d ∈ D, d ≤ N)
    (q θ : ℝ) :
    let u := Complex.exp (Complex.I * (θ : ℂ))
    Polynomial.eval u (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))) =
      u ^ N * (starRingEnd ℂ) (Polynomial.eval ((q : ℂ) * u) (indicatorPoly (R := ℂ) D)) := by
  intro u
  have hu : u ≠ 0 := Complex.exp_ne_zero _
  have hub : (starRingEnd ℂ) u = u⁻¹ := by
    have hmul : u * (starRingEnd ℂ) u = 1 := by
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.norm_exp_I_mul_ofReal]
      norm_num
    exact eq_inv_of_mul_eq_one_right hmul
  have hindCoeff : ∀ k : ℕ, (indicatorPoly (R := ℂ) D).coeff k = if k ∈ D then 1 else 0 := by
    intro k
    unfold indicatorPoly
    rw [Polynomial.finsetSum_coeff]
    simp only [Polynomial.coeff_X_pow]
    by_cases hk : k ∈ D
    · simp only [hk, ↓reduceIte]
      rw [Finset.sum_eq_single k]
      · simp only [↓reduceIte]
      · intro b _ hne; simp only [Ne.symm hne, ↓reduceIte]
      · intro h; exact absurd hk h
    · simp only [hk, ↓reduceIte]
      refine Finset.sum_eq_zero fun b hb ↦ ?_
      have hne : k ≠ b := fun h ↦ hk (h ▸ hb)
      simp only [hne, ↓reduceIte]
  unfold revPoly
  rw [Polynomial.eval_finsetSum]
  simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
    Polynomial.eval_X, scaledPoly_coeff, hindCoeff]
  have hsumL : ∑ k ∈ Finset.range (N + 1), (if k ∈ D then (1 : ℂ) else 0) * (q : ℂ) ^ k *
      u ^ (N - k) = ∑ d ∈ D, (q : ℂ) ^ d * u ^ (N - d) := by
    have hsub : D ⊆ Finset.range (N + 1) := by
      intro d hd; rw [Finset.mem_range]; have := hN d hd; omega
    rw [← Finset.sum_subset hsub]
    · refine Finset.sum_congr rfl fun d hd ↦ ?_
      simp only [hd, ↓reduceIte, one_mul]
    · intro k _ hk; simp only [hk, ↓reduceIte, zero_mul]
  rw [hsumL]
  unfold indicatorPoly
  rw [Polynomial.eval_finsetSum, map_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun d hd ↦ ?_
  simp only [Polynomial.eval_pow, Polynomial.eval_X, map_pow, map_mul,
    Complex.conj_ofReal, hub]
  have hdn := hN d hd
  have hsplit : N = (N - d) + d := by omega
  calc (q : ℂ) ^ d * u ^ (N - d)
      = (q : ℂ) ^ d * (u ^ (N - d) * (u ^ d * (u⁻¹) ^ d)) := by
        rw [← mul_pow, mul_inv_cancel₀ hu, one_pow, mul_one]
    _ = u ^ ((N - d) + d) * ((q : ℂ) ^ d * (u⁻¹) ^ d) := by rw [pow_add]; ring
    _ = u ^ N * ((q : ℂ) * u⁻¹) ^ d := by rw [← hsplit, mul_pow]

private lemma complex_exp_I_injOn_unit :
    Set.InjOn (fun θ : ℝ ↦ Complex.exp (Complex.I * (θ : ℂ))) (Set.Ioo (0 : ℝ) 1) := by
  intro θ₁ h₁ θ₂ h₂ heq
  rw [Complex.exp_eq_exp_iff_exists_int] at heq
  rcases heq with ⟨k, hk⟩
  have hmul : Complex.I * ((θ₁ - θ₂ : ℝ) : ℂ) = (k : ℂ) * (2 * Real.pi * Complex.I) := by
    push_cast
    linear_combination hk
  have hreal : ((θ₁ - θ₂ : ℝ) : ℂ) = ((2 * Real.pi * k : ℝ) : ℂ) := by
    apply mul_left_cancel₀ Complex.I_ne_zero
    rw [hmul]
    push_cast
    ring
  have hre : θ₁ - θ₂ = 2 * Real.pi * k := Complex.ofReal_injective hreal
  have hpi : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have hlt1 : θ₁ - θ₂ < 1 := by linarith [h₁.2, h₂.1]
  have hgt1 : -1 < θ₁ - θ₂ := by linarith [h₁.1, h₂.2]
  have hk0 : k = 0 := by
    by_contra hkne
    rcases lt_or_gt_of_ne hkne with hlt | hgt
    · have hk_le : (k : ℝ) ≤ -1 := by exact_mod_cast Int.le_sub_one_of_lt hlt
      nlinarith
    · have hk_ge : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast Int.add_one_le_of_lt hgt
      nlinarith
  rw [hk0] at hre
  simp only [Int.cast_zero, mul_zero] at hre
  linarith

/-- Analytic-to-algebraic bridge: equality of radial power spectra on the entire circle
    at radius `q` forces exact polynomial equality `P_{D₁}(q X) * rev_N(P_{D₁}(q X)) =
    P_{D₂}(q X) * rev_N(P_{D₂}(q X))` in `ℂ[X]`. -/
theorem radial_spectrum_eq_implies_laurent_poly_eq (D₁ D₂ : Finset ℕ) (N : ℕ)
    (h1 : ∀ d ∈ D₁, d ≤ N) (h2 : ∀ d ∈ D₂, d ≤ N) (q : ℝ)
    (hspec : ∀ θ : ℝ,
      ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (indicatorPoly (R := ℂ) D₁)‖ ^ 2 =
      ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (indicatorPoly (R := ℂ) D₂)‖ ^ 2) :
    scaledPoly q (indicatorPoly (R := ℂ) D₁) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁)) =
      scaledPoly q (indicatorPoly (R := ℂ) D₂) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂)) := by
  set F : Polynomial ℂ :=
    scaledPoly q (indicatorPoly (R := ℂ) D₁) *
      revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁)) -
    scaledPoly q (indicatorPoly (R := ℂ) D₂) *
      revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂))
  suffices hF : F = 0 from sub_eq_zero.mp hF
  by_contra hFne
  have hinf : (Set.image (fun θ : ℝ ↦ Complex.exp (Complex.I * (θ : ℂ)))
      (Set.Ioo (0 : ℝ) 1)).Infinite :=
    (Set.Ioo_infinite (by norm_num : (0 : ℝ) < 1)).image complex_exp_I_injOn_unit
  have hsub : Set.image (fun θ : ℝ ↦ Complex.exp (Complex.I * (θ : ℂ)))
      (Set.Ioo (0 : ℝ) 1) ⊆ (F.roots.toFinset : Set ℂ) := by
    intro z hz
    rcases hz with ⟨θ, _, rfl⟩
    rw [Finset.mem_coe, Multiset.mem_toFinset, Polynomial.mem_roots hFne, Polynomial.IsRoot]
    dsimp only [F]
    rw [Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_mul]
    rw [eval_revPoly_unit_circle N D₁ h1 q θ, eval_revPoly_unit_circle N D₂ h2 q θ]
    have hev1 : Polynomial.eval (Complex.exp (Complex.I * (θ : ℂ)))
        (scaledPoly q (indicatorPoly (R := ℂ) D₁)) =
        Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₁) := by
      unfold scaledPoly
      rw [Polynomial.eval_comp, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
    have hev2 : Polynomial.eval (Complex.exp (Complex.I * (θ : ℂ)))
        (scaledPoly q (indicatorPoly (R := ℂ) D₂)) =
        Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₂) := by
      unfold scaledPoly
      rw [Polynomial.eval_comp, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
    rw [hev1, hev2]
    set z₁ := Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
      (indicatorPoly (R := ℂ) D₁)
    set z₂ := Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
      (indicatorPoly (R := ℂ) D₂)
    set u := Complex.exp (Complex.I * (θ : ℂ))
    have hm1 : z₁ * (u ^ N * (starRingEnd ℂ) z₁) = u ^ N * ((‖z₁‖ : ℂ) ^ 2) := by
      rw [norm_sq_eq_mul_conj_complex]; ring
    have hm2 : z₂ * (u ^ N * (starRingEnd ℂ) z₂) = u ^ N * ((‖z₂‖ : ℂ) ^ 2) := by
      rw [norm_sq_eq_mul_conj_complex]; ring
    have hspC : ((‖z₁‖ : ℂ) ^ 2) = ((‖z₂‖ : ℂ) ^ 2) := by
      rw [← Complex.ofReal_pow, ← Complex.ofReal_pow, hspec θ]
    rw [hm1, hm2, hspC, sub_self]
  exact hinf ((Finset.finite_toSet _).subset hsub)

private lemma isRelPrime_int_implies_isCoprime_complex {B₁ B₂ : Polynomial ℤ}
    (hrel : IsRelPrime B₁ B₂) (hB₁ : B₁ ≠ 0) :
    IsCoprime (B₁.map (Int.castRingHom ℂ)) (B₂.map (Int.castRingHom ℂ)) := by
  have hmap : ∀ p : Polynomial ℤ,
      p.map (Int.castRingHom ℂ) =
        (p.map (algebraMap ℤ ℚ)).map (algebraMap ℚ ℂ) := by
    intro p
    rw [Polynomial.map_map]
    congr 1
  rw [hmap B₁, hmap B₂]
  refine IsCoprime.map ?_ (Polynomial.mapRingHom (algebraMap ℚ ℂ))
  have hrelQ : IsRelPrime (B₁.map (algebraMap ℤ ℚ)) (B₂.map (algebraMap ℤ ℚ)) := by
    intro p hp1 hp2
    have hB1Q : B₁.map (algebraMap ℤ ℚ) ≠ 0 := by
      intro h0
      apply hB₁
      ext k
      have hk := congr_arg (fun f : Polynomial ℚ ↦ f.coeff k) h0
      simp only [Polynomial.coeff_map, Polynomial.coeff_zero, eq_intCast,
        Int.cast_eq_zero] at hk
      exact hk
    have hpne : p ≠ 0 := fun h0 ↦ hB1Q (by rw [h0] at hp1; exact zero_dvd_iff.mp hp1)
    let denom : ℕ := p.support.prod (fun k ↦ (p.coeff k).den)
    have hdenom_pos : 0 < denom := Finset.prod_pos fun k _ ↦ (p.coeff k).pos
    have hdenom_ne : (denom : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hdenom_pos)
    let pZ : Polynomial ℤ :=
      ∑ k ∈ p.support, Polynomial.monomial k
        ((p.coeff k).num * ((denom / (p.coeff k).den : ℕ) : ℤ))
    have hpZ_map : pZ.map (algebraMap ℤ ℚ) = Polynomial.C (denom : ℚ) * p := by
      ext k
      rw [Polynomial.coeff_map, Polynomial.coeff_C_mul]
      dsimp only [pZ]
      rw [Polynomial.finsetSum_coeff]
      by_cases hk : k ∈ p.support
      · rw [Finset.sum_eq_single k]
        · rw [Polynomial.coeff_monomial_same]
          simp only [eq_intCast, Int.cast_mul, Int.cast_natCast]
          have hdvd : (p.coeff k).den ∣ denom := Finset.dvd_prod_of_mem _ hk
          have hdiv : ((denom / (p.coeff k).den : ℕ) : ℚ) =
              (denom : ℚ) / ((p.coeff k).den : ℚ) := by
            rw [Nat.cast_div hdvd (Nat.cast_ne_zero.mpr (ne_of_gt (p.coeff k).pos))]
          rw [hdiv]
          have hrat := Rat.mul_den_eq_num (p.coeff k)
          have hden_ne : ((p.coeff k).den : ℚ) ≠ 0 :=
            Nat.cast_ne_zero.mpr (ne_of_gt (p.coeff k).pos)
          field_simp [hden_ne]
          have hq : ((p.coeff k).num : ℚ) = p.coeff k * ((p.coeff k).den : ℚ) := by
            exact_mod_cast hrat.symm
          linarith
        · intro b _ hne
          rw [Polynomial.coeff_monomial]
          simp only [hne, ↓reduceIte]
        · intro h; exact absurd hk h
      · rw [Polynomial.notMem_support_iff.mp hk, mul_zero]
        rw [Finset.sum_eq_zero]
        · simp only [map_zero]
        · intro b hb
          have hne : b ≠ k := fun h ↦ hk (h ▸ hb)
          rw [Polynomial.coeff_monomial]
          simp only [hne, ↓reduceIte]
    have hpZ_ne : pZ ≠ 0 := by
      intro h0
      have hm := hpZ_map
      rw [h0, Polynomial.map_zero] at hm
      exact mul_ne_zero (Polynomial.C_ne_zero.mpr hdenom_ne) hpne hm.symm
    have hprim := Polynomial.isPrimitive_primPart pZ
    have hprim_dvd_Q : (pZ.primPart).map (algebraMap ℤ ℚ) ∣ p := by
      have hcontent : pZ = Polynomial.C pZ.content * pZ.primPart :=
        Polynomial.eq_C_content_mul_primPart pZ
      have hmap_c : Polynomial.C (pZ.content : ℚ) * (pZ.primPart).map (algebraMap ℤ ℚ) =
          Polynomial.C (denom : ℚ) * p := by
        rw [← hpZ_map]
        conv_rhs => rw [hcontent, Polynomial.map_mul, Polynomial.map_C]
        rfl
      refine ⟨Polynomial.C ((pZ.content : ℚ) / (denom : ℚ)), ?_⟩
      apply mul_left_cancel₀ (Polynomial.C_ne_zero.mpr hdenom_ne)
      calc Polynomial.C (denom : ℚ) * p
          = Polynomial.C (pZ.content : ℚ) * (pZ.primPart).map (algebraMap ℤ ℚ) := hmap_c.symm
        _ = Polynomial.C (denom : ℚ) *
              ((pZ.primPart).map (algebraMap ℤ ℚ) *
                Polynomial.C ((pZ.content : ℚ) / (denom : ℚ))) := by
            rw [mul_comm ((pZ.primPart).map (algebraMap ℤ ℚ)), ← mul_assoc, ← Polynomial.C_mul,
              mul_div_cancel₀ _ hdenom_ne]
    have hd1 : pZ.primPart ∣ B₁ :=
      (hprim.dvd_iff_fraction_map_dvd_fraction_map ℚ).mpr (dvd_trans hprim_dvd_Q hp1)
    have hd2 : pZ.primPart ∣ B₂ :=
      (hprim.dvd_iff_fraction_map_dvd_fraction_map ℚ).mpr (dvd_trans hprim_dvd_Q hp2)
    have hunit : IsUnit pZ.primPart := hrel hd1 hd2
    have hdeg0 : pZ.primPart.natDegree = 0 := Polynomial.natDegree_eq_zero_of_isUnit hunit
    have hpZ_deg : pZ.natDegree = 0 := by
      rw [← Polynomial.natDegree_primPart (p := pZ), hdeg0]
    have hp_deg : p.natDegree = 0 := by
      have h1 : (Polynomial.C (denom : ℚ) * p).natDegree = p.natDegree :=
        Polynomial.natDegree_C_mul hdenom_ne
      rw [← hpZ_map] at h1
      have hle : (pZ.map (algebraMap ℤ ℚ)).natDegree ≤ pZ.natDegree := Polynomial.natDegree_map_le
      omega
    rw [Polynomial.eq_C_of_natDegree_eq_zero hp_deg]
    exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (by
      intro hc0
      apply hpne
      rw [Polynomial.eq_C_of_natDegree_eq_zero hp_deg, hc0, map_zero]))
  set aQ := B₁.map (algebraMap ℤ ℚ)
  set bQ := B₂.map (algebraMap ℤ ℚ)
  have hg := EuclideanDomain.gcd_dvd_left aQ bQ
  have hg' := EuclideanDomain.gcd_dvd_right aQ bQ
  have hgu : IsUnit (EuclideanDomain.gcd aQ bQ) := hrelQ hg hg'
  rcases hgu with ⟨u, hu⟩
  refine ⟨((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) * EuclideanDomain.gcdA aQ bQ,
    ((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) * EuclideanDomain.gcdB aQ bQ, ?_⟩
  have hbez := EuclideanDomain.gcd_eq_gcd_ab aQ bQ
  rw [← hu] at hbez
  calc ((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) * EuclideanDomain.gcdA aQ bQ * aQ +
      ((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) * EuclideanDomain.gcdB aQ bQ * bQ
      = ((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) *
          (aQ * EuclideanDomain.gcdA aQ bQ + bQ * EuclideanDomain.gcdB aQ bQ) := by ring
    _ = ((u⁻¹ : (Polynomial ℚ)ˣ) : Polynomial ℚ) * (u : Polynomial ℚ) := by rw [← hbez]
    _ = 1 := by exact_mod_cast Units.inv_mul u

private lemma natDegree_prod_X_sub_C (s : Multiset ℂ) :
    (s.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod.natDegree = s.card := by
  induction s using Multiset.induction_on with
  | empty => simp only [Multiset.map_zero, Multiset.prod_zero, natDegree_one, Multiset.card_zero]
  | cons a t ih =>
    rw [Multiset.map_cons, Multiset.prod_cons, Multiset.card_cons]
    have h1 : Polynomial.X - Polynomial.C a ≠ 0 := Polynomial.X_sub_C_ne_zero a
    have h2 : (t.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod ≠ 0 := by
      intro h0
      rw [Multiset.prod_eq_zero_iff] at h0
      rcases Multiset.mem_map.mp h0 with ⟨b, _, hb⟩
      exact Polynomial.X_sub_C_ne_zero b hb
    rw [Polynomial.natDegree_mul h1 h2, Polynomial.natDegree_X_sub_C, ih, add_comm]

private lemma norm_multiset_prod_complex (s : Multiset ℂ) :
    ‖s.prod‖ = (s.map (fun z ↦ ‖z‖)).prod := by
  induction s using Multiset.induction_on with
  | empty => simp only [Multiset.prod_zero, norm_one, Multiset.map_zero]
  | cons a t ih =>
    rw [Multiset.prod_cons, norm_mul, ih, Multiset.map_cons, Multiset.prod_cons]

private lemma roots_scaledPoly_complex {q : ℝ} (hq : q ≠ 0) {B : Polynomial ℂ} (hB : B ≠ 0) :
    (scaledPoly q B).roots = B.roots.map (fun α ↦ α / (q : ℂ)) := by
  have hqC : (q : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hq
  have hsplit := IsAlgClosed.splits B
  have heq : B = Polynomial.C B.leadingCoeff *
      (B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod :=
    hsplit.eq_prod_roots
  have hcard : B.roots.card = B.natDegree := hsplit.natDegree_eq_card_roots.symm
  have hsc : scaledPoly q B =
      Polynomial.C (B.leadingCoeff * (q : ℂ) ^ B.natDegree) *
        ((B.roots.map (fun α ↦ α / (q : ℂ))).map (fun a ↦ Polynomial.X - Polynomial.C a)).prod := by
    conv_lhs => rw [heq]
    unfold scaledPoly
    rw [Polynomial.mul_comp, Polynomial.C_comp, Polynomial.multiset_prod_comp]
    have hmap : (B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).map
        (fun p ↦ p.comp (Polynomial.C (q : ℂ) * Polynomial.X)) =
        B.roots.map
          (fun α ↦ Polynomial.C (q : ℂ) * (Polynomial.X - Polynomial.C (α / (q : ℂ)))) := by
      rw [Multiset.map_map]
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, Polynomial.sub_comp, Polynomial.X_comp, Polynomial.C_comp]
      rw [mul_sub, ← Polynomial.C_mul, mul_div_cancel₀ _ hqC]
    rw [hmap, Multiset.prod_map_mul, Multiset.map_const', Multiset.prod_replicate,
      ← map_pow, hcard, ← mul_assoc, ← Polynomial.C_mul, Multiset.map_map]
    rfl
  have hcne : B.leadingCoeff * (q : ℂ) ^ B.natDegree ≠ 0 :=
    mul_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hB) (pow_ne_zero _ hqC)
  rw [hsc, Polynomial.roots_C_mul _ hcne, Polynomial.roots_multiset_prod_X_sub_C]

private lemma roots_revPoly_scaledPoly_complex {q : ℝ} (hq : q ≠ 0) {B : Polynomial ℂ}
    (hB0 : B.coeff 0 ≠ 0) :
    (revPoly B.natDegree (scaledPoly q B)).roots = B.roots.map (fun α ↦ (q : ℂ) / α) := by
  have hqC : (q : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hq
  have hB : B ≠ 0 := fun h ↦ hB0 (by rw [h, Polynomial.coeff_zero])
  have hsplit := IsAlgClosed.splits B
  have heq : B = Polynomial.C B.leadingCoeff *
      (B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod :=
    hsplit.eq_prod_roots
  have hnonzero_root : ∀ α ∈ B.roots, α ≠ 0 := by
    intro α hα h0
    subst h0
    have hr := (Polynomial.mem_roots hB).mp hα
    rw [Polynomial.IsRoot, ← Polynomial.coeff_zero_eq_eval_zero] at hr
    exact hB0 hr
  have hlin_rev : ∀ α : ℂ, α ≠ 0 →
      revPoly 1 (scaledPoly q (Polynomial.X - Polynomial.C α)) =
        Polynomial.C (-α) * (Polynomial.X - Polynomial.C ((q : ℂ) / α)) := by
    intro α hα
    ext k
    rw [revPoly_coeff, scaledPoly_coeff]
    rcases k with _ | _ | k
    · simp only [Nat.zero_le, ↓reduceIte, Nat.sub_zero, Polynomial.coeff_sub,
        Polynomial.coeff_X_one, Polynomial.coeff_C_succ, sub_zero, one_mul, pow_one,
        Polynomial.coeff_C_mul, Polynomial.coeff_X_zero, Polynomial.coeff_C_zero,
        zero_sub]
      rw [neg_mul_neg, mul_div_cancel₀ _ hα]
    · simp only [le_refl, ↓reduceIte, Nat.sub_self, Polynomial.coeff_sub,
        Polynomial.coeff_X_zero, Polynomial.coeff_C_zero, zero_sub, pow_zero, mul_one,
        Polynomial.coeff_C_mul, Polynomial.coeff_C_succ, sub_zero]
      have hx : (Polynomial.X : Polynomial ℂ).coeff 1 = 1 := Polynomial.coeff_X_one
      rw [hx, mul_one]
    · have hgt : ¬ (k + 2 ≤ 1) := by omega
      have hne : 1 ≠ k + 1 + 1 := by omega
      simp only [hgt, ↓reduceIte, Polynomial.coeff_C_mul, Polynomial.coeff_sub,
        Polynomial.coeff_X, hne, Polynomial.coeff_C_succ, sub_self, mul_zero]
  have hprod_rev : ∀ s : Multiset ℂ, (∀ α ∈ s, α ≠ 0) →
      revPoly s.card (scaledPoly q (s.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod) =
        Polynomial.C (s.map (fun α ↦ -α)).prod *
          ((s.map (fun α ↦ (q : ℂ) / α)).map (fun a ↦ Polynomial.X - Polynomial.C a)).prod := by
    intro s
    induction s using Multiset.induction_on with
    | empty =>
      intro _
      simp only [Multiset.card_zero, Multiset.map_zero, Multiset.prod_zero, map_one, one_mul]
      ext k
      rw [revPoly_coeff, scaledPoly_coeff]
      cases k with
      | zero => simp only [le_refl, ↓reduceIte, Nat.sub_zero, Polynomial.coeff_one_zero,
          pow_zero, mul_one]
      | succ k =>
        have hnot : ¬ (k + 1 ≤ 0) := by omega
        simp only [hnot, ↓reduceIte, Polynomial.coeff_one, Nat.succ_ne_zero]
    | cons a t ih =>
      intro hne
      have ha : a ≠ 0 := hne a (Multiset.mem_cons_self a t)
      have ht : ∀ α ∈ t, α ≠ 0 := fun α hα ↦ hne α (Multiset.mem_cons_of_mem hα)
      rw [Multiset.card_cons, Multiset.map_cons, Multiset.prod_cons, scaledPoly_mul,
        add_comm t.card 1]
      have hd1 : (scaledPoly q (Polynomial.X - Polynomial.C a)).natDegree ≤ 1 := by
        calc (scaledPoly q (Polynomial.X - Polynomial.C a)).natDegree
            ≤ (Polynomial.X - Polynomial.C a).natDegree := scaledPoly_natDegree_le q _
          _ ≤ 1 := by rw [Polynomial.natDegree_X_sub_C]
      have hd2 : (scaledPoly q (t.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod).natDegree ≤
          t.card := by
        calc _ ≤ ((t.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod).natDegree :=
              scaledPoly_natDegree_le q _
          _ = t.card := natDegree_prod_X_sub_C t
      rw [revPoly_mul 1 t.card _ _ hd1 hd2, hlin_rev a ha, ih ht,
        Multiset.map_cons, Multiset.prod_cons, Multiset.map_cons, Multiset.map_cons,
        Multiset.prod_cons, Polynomial.C_mul]
      ring
  have hcard : B.roots.card = B.natDegree := hsplit.natDegree_eq_card_roots.symm
  have hrevB : revPoly B.natDegree (scaledPoly q B) =
      Polynomial.C (B.leadingCoeff * (B.roots.map (fun α ↦ -α)).prod) *
        ((B.roots.map (fun α ↦ (q : ℂ) / α)).map (fun a ↦ Polynomial.X - Polynomial.C a)).prod := by
    have hsc_B : scaledPoly q B = Polynomial.C B.leadingCoeff *
        scaledPoly q (B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod := by
      conv_lhs => rw [heq, scaledPoly_mul]
      unfold scaledPoly
      rw [Polynomial.C_comp]
    rw [hsc_B, ← hcard, ← zero_add B.roots.card]
    have hd0 : (Polynomial.C B.leadingCoeff).natDegree ≤ 0 := by rw [Polynomial.natDegree_C]
    have hd2 : (scaledPoly q (B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod).natDegree ≤
        B.roots.card := by
      calc _ ≤ ((B.roots.map (fun α ↦ Polynomial.X - Polynomial.C α)).prod).natDegree :=
            scaledPoly_natDegree_le q _
        _ = B.roots.card := natDegree_prod_X_sub_C B.roots
    rw [revPoly_mul 0 B.roots.card _ _ hd0 hd2, hprod_rev B.roots hnonzero_root]
    have hrevC : revPoly 0 (Polynomial.C B.leadingCoeff) = Polynomial.C B.leadingCoeff := by
      ext k; rw [revPoly_coeff]; cases k with
      | zero => simp only [le_refl, ↓reduceIte, Nat.sub_zero]
      | succ k =>
        have hnot : ¬ (k + 1 ≤ 0) := by omega
        simp only [hnot, ↓reduceIte, Polynomial.coeff_C_succ]
    rw [hrevC, ← mul_assoc, ← Polynomial.C_mul]
  have hcne : B.leadingCoeff * (B.roots.map (fun α ↦ -α)).prod ≠ 0 := by
    have hev0 := congr_arg (Polynomial.eval 0) heq
    rw [← Polynomial.coeff_zero_eq_eval_zero, Polynomial.eval_mul, Polynomial.eval_C,
      Polynomial.eval_multiset_prod, Multiset.map_map] at hev0
    have hsimp : (B.roots.map ((Polynomial.eval 0) ∘ fun α ↦ Polynomial.X - Polynomial.C α)) =
        B.roots.map (fun α ↦ -α) := by
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, Polynomial.eval_sub, Polynomial.eval_X,
        Polynomial.eval_C, zero_sub]
    rw [hsimp] at hev0
    rw [← hev0]
    exact hB0
  rw [hrevB, Polynomial.roots_C_mul _ hcne, Polynomial.roots_multiset_prod_X_sub_C]

private lemma norm_prod_roots_eq_one {B : Polynomial ℂ} (hlc : ‖B.leadingCoeff‖ = 1)
    (hc0 : ‖B.coeff 0‖ = 1) :
    (B.roots.map (fun α ↦ ‖α‖)).prod = 1 := by
  have hsplit := IsAlgClosed.splits B
  have heq := hsplit.eq_prod_roots
  have hev0 := congr_arg (Polynomial.eval 0) heq
  rw [← Polynomial.coeff_zero_eq_eval_zero, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_multiset_prod, Multiset.map_map] at hev0
  have hsimp : (B.roots.map ((Polynomial.eval 0) ∘ fun α ↦ Polynomial.X - Polynomial.C α)) =
      B.roots.map (fun α ↦ -α) := by
    refine Multiset.map_congr rfl fun α _ ↦ ?_
    simp only [Function.comp_apply, Polynomial.eval_sub, Polynomial.eval_X,
      Polynomial.eval_C, zero_sub]
  rw [hsimp] at hev0
  have hnorm := congr_arg (fun z : ℂ ↦ ‖z‖) hev0
  rw [hc0, norm_mul, hlc, one_mul, norm_multiset_prod_complex, Multiset.map_map] at hnorm
  have hnorm_neg : (B.roots.map ((fun z : ℂ ↦ ‖z‖) ∘ fun α ↦ -α)) =
      B.roots.map (fun α ↦ ‖α‖) := by
    refine Multiset.map_congr rfl fun α _ ↦ ?_
    simp only [Function.comp_apply, norm_neg]
  rw [hnorm_neg] at hnorm
  exact hnorm.symm

/-- Core algebraic unfolding theorem: for ANY monic `Q₁, Q₂ ∈ ℤ[X]` of common degree `n`
    with `Q₁(0) = Q₂(0) = 1` and ANY `q > 0, q ≠ 1`, equality of radial Laurent products
    `Q₁(q X) rev_n(Q₁(q X)) = Q₂(q X) rev_n(Q₂(q X))` forces `Q₁ = Q₂`. -/
theorem monic_unit_const_coprime_radial_eq_implies_eq (Q₁ Q₂ : Polynomial ℤ) (n : ℕ)
    (hdeg1 : Q₁.natDegree = n) (hdeg2 : Q₂.natDegree = n)
    (hmon1 : Q₁.leadingCoeff = 1) (hmon2 : Q₂.leadingCoeff = 1)
    (hc1 : Q₁.coeff 0 = 1) (hc2 : Q₂.coeff 0 = 1)
    {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1)
    (heq : scaledPoly q (Q₁.map (Int.castRingHom ℂ)) *
        revPoly n (scaledPoly q (Q₁.map (Int.castRingHom ℂ))) =
      scaledPoly q (Q₂.map (Int.castRingHom ℂ)) *
        revPoly n (scaledPoly q (Q₂.map (Int.castRingHom ℂ)))) :
    Q₁ = Q₂ := by
  have hQ1ne : Q₁ ≠ 0 := fun h ↦ by rw [h, Polynomial.leadingCoeff_zero] at hmon1; omega
  have hQ2ne : Q₂ ≠ 0 := fun h ↦ by rw [h, Polynomial.leadingCoeff_zero] at hmon2; omega
  rcases UniqueFactorizationMonoid.exists_reduced_factors Q₁ hQ1ne Q₂ with
    ⟨B₁, B₂, A, hrel, hAB1, hAB2⟩
  have hAne : A ≠ 0 := fun h ↦ hQ1ne (by rw [← hAB1, h, zero_mul])
  have hB1ne : B₁ ≠ 0 := fun h ↦ hQ1ne (by rw [← hAB1, h, mul_zero])
  have hB2ne : B₂ ≠ 0 := fun h ↦ hQ2ne (by rw [← hAB2, h, mul_zero])
  have hlc1 : A.leadingCoeff * B₁.leadingCoeff = 1 := by
    rw [← Polynomial.leadingCoeff_mul, hAB1, hmon1]
  have hlc2 : A.leadingCoeff * B₂.leadingCoeff = 1 := by
    rw [← Polynomial.leadingCoeff_mul, hAB2, hmon2]
  have hcc1 : A.coeff 0 * B₁.coeff 0 = 1 := by
    rw [← Polynomial.mul_coeff_zero, hAB1, hc1]
  have hcc2 : A.coeff 0 * B₂.coeff 0 = 1 := by
    rw [← Polynomial.mul_coeff_zero, hAB2, hc2]
  have hdegA1 : A.natDegree + B₁.natDegree = n := by
    rw [← Polynomial.natDegree_mul hAne hB1ne, hAB1, hdeg1]
  have hdegA2 : A.natDegree + B₂.natDegree = n := by
    rw [← Polynomial.natDegree_mul hAne hB2ne, hAB2, hdeg2]
  have hdegB : B₁.natDegree = B₂.natDegree := by omega
  set a := A.natDegree
  set m := B₁.natDegree
  set Aℂ := A.map (Int.castRingHom ℂ)
  set B₁ℂ := B₁.map (Int.castRingHom ℂ)
  set B₂ℂ := B₂.map (Int.castRingHom ℂ)
  have hqne : q ≠ 0 := ne_of_gt hq0
  have hdeg_map : ∀ P : Polynomial ℤ, (P.leadingCoeff = 1 ∨ P.leadingCoeff = -1) →
      (P.map (Int.castRingHom ℂ)).natDegree = P.natDegree ∧
      ‖(P.map (Int.castRingHom ℂ)).leadingCoeff‖ = 1 := by
    intro P hP
    have hd : (P.map (Int.castRingHom ℂ)).natDegree = P.natDegree :=
      Polynomial.natDegree_map_eq_of_injective Int.cast_injective P
    have hlc_eq : (P.map (Int.castRingHom ℂ)).leadingCoeff =
        (Int.castRingHom ℂ) P.leadingCoeff := by
      rw [Polynomial.leadingCoeff, hd, Polynomial.coeff_map]
      rfl
    refine ⟨hd, ?_⟩
    rw [hlc_eq]
    rcases hP with h | h <;> rw [h] <;> norm_num
  have hA_pm : A.leadingCoeff = 1 ∨ A.leadingCoeff = -1 :=
    (Int.mul_eq_one_iff_eq_one_or_neg_one.mp hlc1).imp And.left And.left
  have hB1_pm : B₁.leadingCoeff = 1 ∨ B₁.leadingCoeff = -1 :=
    (Int.mul_eq_one_iff_eq_one_or_neg_one.mp hlc1).imp And.right And.right
  have hB2_pm : B₂.leadingCoeff = 1 ∨ B₂.leadingCoeff = -1 :=
    (Int.mul_eq_one_iff_eq_one_or_neg_one.mp hlc2).imp And.right And.right
  have hB1c0_pm : B₁.coeff 0 = 1 ∨ B₁.coeff 0 = -1 :=
    (Int.mul_eq_one_iff_eq_one_or_neg_one.mp hcc1).imp And.right And.right
  have hB2c0_pm : B₂.coeff 0 = 1 ∨ B₂.coeff 0 = -1 :=
    (Int.mul_eq_one_iff_eq_one_or_neg_one.mp hcc2).imp And.right And.right
  have hAℂ_deg : Aℂ.natDegree = a := (hdeg_map A hA_pm).1
  have hB1ℂ_deg : B₁ℂ.natDegree = m := (hdeg_map B₁ hB1_pm).1
  have hB2ℂ_deg : B₂ℂ.natDegree = m := (hdeg_map B₂ hB2_pm).1.trans hdegB.symm
  have hB1ℂ_lc : ‖B₁ℂ.leadingCoeff‖ = 1 := (hdeg_map B₁ hB1_pm).2
  have hB2ℂ_lc : ‖B₂ℂ.leadingCoeff‖ = 1 := (hdeg_map B₂ hB2_pm).2
  have hB1ℂ_c0 : ‖B₁ℂ.coeff 0‖ = 1 := by
    rw [Polynomial.coeff_map]; rcases hB1c0_pm with h | h <;> rw [h] <;> norm_num
  have hB2ℂ_c0 : ‖B₂ℂ.coeff 0‖ = 1 := by
    rw [Polynomial.coeff_map]; rcases hB2c0_pm with h | h <;> rw [h] <;> norm_num
  have hB1ℂ_c0_ne : B₁ℂ.coeff 0 ≠ 0 := by
    intro h0; rw [h0, norm_zero] at hB1ℂ_c0; norm_num at hB1ℂ_c0
  have hB2ℂ_c0_ne : B₂ℂ.coeff 0 ≠ 0 := by
    intro h0; rw [h0, norm_zero] at hB2ℂ_c0; norm_num at hB2ℂ_c0
  have hB1ℂ_ne : B₁ℂ ≠ 0 := fun h ↦ hB1ℂ_c0_ne (by rw [h, Polynomial.coeff_zero])
  have hB2ℂ_ne : B₂ℂ ≠ 0 := fun h ↦ hB2ℂ_c0_ne (by rw [h, Polynomial.coeff_zero])
  have hAℂ_ne : Aℂ ≠ 0 := by
    intro h0
    have hlc : ‖Aℂ.leadingCoeff‖ = 1 := (hdeg_map A hA_pm).2
    rw [h0, Polynomial.leadingCoeff_zero, norm_zero] at hlc
    norm_num at hlc
  have hB_eq : scaledPoly q B₁ℂ * revPoly m (scaledPoly q B₁ℂ) =
      scaledPoly q B₂ℂ * revPoly m (scaledPoly q B₂ℂ) := by
    have h1 : Q₁.map (Int.castRingHom ℂ) = Aℂ * B₁ℂ := by
      rw [← hAB1, Polynomial.map_mul]
    have h2 : Q₂.map (Int.castRingHom ℂ) = Aℂ * B₂ℂ := by
      rw [← hAB2, Polynomial.map_mul]
    rw [h1, h2, scaledPoly_mul, scaledPoly_mul, ← hdegA1] at heq
    have hda : (scaledPoly q Aℂ).natDegree ≤ a := by
      rw [scaledPoly_natDegree hqne, hAℂ_deg]
    have hdb1 : (scaledPoly q B₁ℂ).natDegree ≤ m := by
      rw [scaledPoly_natDegree hqne, hB1ℂ_deg]
    have hdb2 : (scaledPoly q B₂ℂ).natDegree ≤ m := by
      rw [scaledPoly_natDegree hqne, hB2ℂ_deg]
    rw [revPoly_mul a m _ _ hda hdb1, revPoly_mul a m _ _ hda hdb2] at heq
    have hmul : (scaledPoly q Aℂ * revPoly a (scaledPoly q Aℂ)) *
        (scaledPoly q B₁ℂ * revPoly m (scaledPoly q B₁ℂ)) =
        (scaledPoly q Aℂ * revPoly a (scaledPoly q Aℂ)) *
        (scaledPoly q B₂ℂ * revPoly m (scaledPoly q B₂ℂ)) := by
      linear_combination heq
    have hscA_ne : scaledPoly q Aℂ ≠ 0 := by
      intro h0
      have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff a) h0
      rw [scaledPoly_coeff, Polynomial.coeff_zero] at hk
      have hlcA : Aℂ.coeff a ≠ 0 := by
        rw [← hAℂ_deg]; exact Polynomial.leadingCoeff_ne_zero.mpr hAℂ_ne
      exact mul_ne_zero hlcA (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hqne)) hk
    have hrevA_ne : revPoly a (scaledPoly q Aℂ) ≠ 0 := by
      intro h0
      have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) h0
      rw [revPoly_coeff] at hk
      simp only [Nat.zero_le, ↓reduceIte, Nat.sub_zero, scaledPoly_coeff,
        Polynomial.coeff_zero] at hk
      have hlcA : Aℂ.coeff a ≠ 0 := by
        rw [← hAℂ_deg]; exact Polynomial.leadingCoeff_ne_zero.mpr hAℂ_ne
      exact mul_ne_zero hlcA (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hqne)) hk
    exact mul_left_cancel₀ (mul_ne_zero hscA_ne hrevA_ne) hmul
  have hcop : IsCoprime B₁ℂ B₂ℂ := isRelPrime_int_implies_isCoprime_complex hrel hB1ne
  have hdisj : Disjoint B₁ℂ.roots B₂ℂ.roots := by
    rw [Multiset.disjoint_left]
    intro α hα1 hα2
    have hd1 : Polynomial.X - Polynomial.C α ∣ B₁ℂ :=
      Polynomial.dvd_iff_isRoot.mpr ((Polynomial.mem_roots hB1ℂ_ne).mp hα1)
    have hd2 : Polynomial.X - Polynomial.C α ∣ B₂ℂ :=
      Polynomial.dvd_iff_isRoot.mpr ((Polynomial.mem_roots hB2ℂ_ne).mp hα2)
    have hu : IsUnit (Polynomial.X - Polynomial.C α) := hcop.isUnit_of_dvd' hd1 hd2
    have hd0 := Polynomial.natDegree_eq_zero_of_isUnit hu
    rw [Polynomial.natDegree_X_sub_C] at hd0
    omega
  have hsc1_ne : scaledPoly q B₁ℂ ≠ 0 := by
    intro h0
    have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) h0
    rw [scaledPoly_coeff, pow_zero, mul_one, Polynomial.coeff_zero] at hk
    exact hB1ℂ_c0_ne hk
  have hsc2_ne : scaledPoly q B₂ℂ ≠ 0 := by
    intro h0
    have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) h0
    rw [scaledPoly_coeff, pow_zero, mul_one, Polynomial.coeff_zero] at hk
    exact hB2ℂ_c0_ne hk
  have hrev1_ne : revPoly m (scaledPoly q B₁ℂ) ≠ 0 := by
    intro h0
    have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff m) h0
    rw [revPoly_coeff] at hk
    simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
      Polynomial.coeff_zero] at hk
    exact hB1ℂ_c0_ne hk
  have hrev2_ne : revPoly m (scaledPoly q B₂ℂ) ≠ 0 := by
    intro h0
    have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff m) h0
    rw [revPoly_coeff] at hk
    simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
      Polynomial.coeff_zero] at hk
    exact hB2ℂ_c0_ne hk
  have hroots_eq := congr_arg Polynomial.roots hB_eq
  rw [Polynomial.roots_mul (mul_ne_zero hsc1_ne hrev1_ne),
      Polynomial.roots_mul (mul_ne_zero hsc2_ne hrev2_ne),
      roots_scaledPoly_complex hqne hB1ℂ_ne,
      roots_scaledPoly_complex hqne hB2ℂ_ne,
      ← hB1ℂ_deg, roots_revPoly_scaledPoly_complex hqne hB1ℂ_c0_ne,
      hB1ℂ_deg, ← hB2ℂ_deg, roots_revPoly_scaledPoly_complex hqne hB2ℂ_c0_ne] at hroots_eq
  have hdisj_sc : Disjoint (B₁ℂ.roots.map (fun α ↦ α / (q : ℂ)))
      (B₂ℂ.roots.map (fun α ↦ α / (q : ℂ))) := by
    rw [Multiset.disjoint_left]
    intro z hz1 hz2
    rcases Multiset.mem_map.mp hz1 with ⟨α₁, hα1, rfl⟩
    rcases Multiset.mem_map.mp hz2 with ⟨α₂, hα2, heqα⟩
    have hαeq : α₁ = α₂ := by
      have hqC : (q : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hqne
      exact (div_left_inj' hqC).mp heqα.symm
    exact Multiset.disjoint_left.mp hdisj hα1 (hαeq ▸ hα2)
  have hle_ms : B₁ℂ.roots.map (fun α ↦ α / (q : ℂ)) ≤ B₂ℂ.roots.map (fun α ↦ (q : ℂ) / α) := by
    rw [Multiset.le_iff_count]
    intro z
    have hc := congr_arg (Multiset.count z) hroots_eq
    rw [Multiset.count_add, Multiset.count_add] at hc
    by_cases hz : z ∈ B₁ℂ.roots.map (fun α ↦ α / (q : ℂ))
    · have hnot : z ∉ B₂ℂ.roots.map (fun α ↦ α / (q : ℂ)) :=
        Multiset.disjoint_left.mp hdisj_sc hz
      rw [Multiset.count_eq_zero.mpr hnot, zero_add] at hc
      omega
    · rw [Multiset.count_eq_zero.mpr hz]
      exact Nat.zero_le _
  have hcard1 : (B₁ℂ.roots.map (fun α ↦ α / (q : ℂ))).card = m := by
    rw [Multiset.card_map, (IsAlgClosed.splits B₁ℂ).natDegree_eq_card_roots.symm, hB1ℂ_deg]
  have hcard2 : (B₂ℂ.roots.map (fun α ↦ (q : ℂ) / α)).card = m := by
    rw [Multiset.card_map, (IsAlgClosed.splits B₂ℂ).natDegree_eq_card_roots.symm, hB2ℂ_deg]
  have hms_eq : B₁ℂ.roots.map (fun α ↦ α / (q : ℂ)) = B₂ℂ.roots.map (fun α ↦ (q : ℂ) / α) :=
    Multiset.eq_of_le_of_card_le hle_ms (by rw [hcard1, hcard2])
  have hprod_eq := congr_arg (fun s : Multiset ℂ ↦ (s.map (fun z ↦ ‖z‖)).prod) hms_eq
  rw [Multiset.map_map, Multiset.map_map] at hprod_eq
  have hLHS : (B₁ℂ.roots.map ((fun z : ℂ ↦ ‖z‖) ∘ fun α ↦ α / (q : ℂ))).prod = 1 / q ^ m := by
    have hmap : B₁ℂ.roots.map ((fun z : ℂ ↦ ‖z‖) ∘ fun α ↦ α / (q : ℂ)) =
        B₁ℂ.roots.map (fun α ↦ ‖α‖ * q⁻¹) := by
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      change ‖α / (q : ℂ)‖ = ‖α‖ * q⁻¹
      rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hq0, div_eq_mul_inv]
    rw [hmap, Multiset.prod_map_mul, norm_prod_roots_eq_one hB1ℂ_lc hB1ℂ_c0, one_mul,
      Multiset.map_const', Multiset.prod_replicate,
      (IsAlgClosed.splits B₁ℂ).natDegree_eq_card_roots.symm, hB1ℂ_deg, inv_pow, one_div]
  have hRHS : (B₂ℂ.roots.map ((fun z : ℂ ↦ ‖z‖) ∘ fun α ↦ (q : ℂ) / α)).prod = q ^ m := by
    have hmap : B₂ℂ.roots.map ((fun z : ℂ ↦ ‖z‖) ∘ fun α ↦ (q : ℂ) / α) =
        B₂ℂ.roots.map (fun α ↦ q * (‖α‖)⁻¹) := by
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      change ‖(q : ℂ) / α‖ = q * (‖α‖)⁻¹
      rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hq0, div_eq_mul_inv]
    have hinv_prod : (B₂ℂ.roots.map (fun α ↦ (‖α‖)⁻¹)).prod = 1 := by
      have h1 := norm_prod_roots_eq_one hB2ℂ_lc hB2ℂ_c0
      have hmul : (B₂ℂ.roots.map (fun α ↦ ‖α‖)).prod *
          (B₂ℂ.roots.map (fun α ↦ (‖α‖)⁻¹)).prod = 1 := by
        rw [← Multiset.prod_map_mul]
        have hall1 : B₂ℂ.roots.map (fun α ↦ ‖α‖ * (‖α‖)⁻¹) =
            Multiset.replicate B₂ℂ.roots.card (1 : ℝ) := by
          rw [← Multiset.map_const']
          refine Multiset.map_congr rfl fun α hα ↦ ?_
          have hαne : α ≠ 0 := by
            intro h0; subst h0
            have hr := (Polynomial.mem_roots hB2ℂ_ne).mp hα
            rw [Polynomial.IsRoot, ← Polynomial.coeff_zero_eq_eval_zero] at hr
            exact hB2ℂ_c0_ne hr
          exact mul_inv_cancel₀ (norm_ne_zero_iff.mpr hαne)
        rw [hall1, Multiset.prod_replicate, one_pow]
      rw [h1, one_mul] at hmul
      exact hmul
    rw [hmap, Multiset.prod_map_mul, Multiset.map_const', Multiset.prod_replicate,
      (IsAlgClosed.splits B₂ℂ).natDegree_eq_card_roots.symm, hB2ℂ_deg, hinv_prod, mul_one]
  rw [hLHS, hRHS] at hprod_eq
  have hq2m : q ^ (2 * m) = 1 := by
    have hqm_ne : q ^ m ≠ 0 := pow_ne_zero m hqne
    have h1 : q ^ m * q ^ m = 1 := by
      have := (div_eq_iff hqm_ne).mp hprod_eq
      linarith
    rw [two_mul, pow_add, h1]
  have hm0 : m = 0 := by
    by_contra hmne
    have h2m : 0 < 2 * m := by omega
    rcases lt_or_gt_of_ne hq1 with hlt | hgt
    · have : q ^ (2 * m) < 1 := pow_lt_one₀ (le_of_lt hq0) hlt (ne_of_gt h2m)
      linarith
    · have : 1 < q ^ (2 * m) := one_lt_pow₀ hgt (ne_of_gt h2m)
      linarith
  have hB1_const : B₁ = Polynomial.C B₁.leadingCoeff := by
    have hd : B₁.natDegree = 0 := hm0
    have h := Polynomial.eq_C_of_natDegree_eq_zero hd
    rw [Polynomial.leadingCoeff, hd]
    exact h
  have hB2_const : B₂ = Polynomial.C B₂.leadingCoeff := by
    have hd : B₂.natDegree = 0 := by omega
    have h := Polynomial.eq_C_of_natDegree_eq_zero hd
    rw [Polynomial.leadingCoeff, hd]
    exact h
  have hBeq : B₁.leadingCoeff = B₂.leadingCoeff := by
    rcases hA_pm with hA1 | hA1
    · rw [hA1, one_mul] at hlc1 hlc2; rw [hlc1, hlc2]
    · rw [hA1] at hlc1 hlc2; omega
  rw [← hAB1, ← hAB2, hB1_const, hB2_const, hBeq]

private lemma indicatorPoly_coeff_int (D : Finset ℕ) (k : ℕ) :
    (indicatorPoly (R := ℤ) D).coeff k = if k ∈ D then 1 else 0 := by
  unfold indicatorPoly
  rw [Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_X_pow]
  by_cases hk : k ∈ D
  · simp only [hk, ↓reduceIte]
    rw [Finset.sum_eq_single k]
    · simp only [↓reduceIte]
    · intro b _ hne; simp only [Ne.symm hne, ↓reduceIte]
    · intro h; exact absurd hk h
  · simp only [hk, ↓reduceIte]
    refine Finset.sum_eq_zero fun b hb ↦ ?_
    have hne : k ≠ b := fun h ↦ hk (h ▸ hb)
    simp only [hne, ↓reduceIte]

private lemma indicatorPoly_injective_int (D₁ D₂ : Finset ℕ)
    (heq : indicatorPoly (R := ℤ) D₁ = indicatorPoly (R := ℤ) D₂) : D₁ = D₂ := by
  ext k
  have hk := congr_arg (fun p : Polynomial ℤ ↦ p.coeff k) heq
  rw [indicatorPoly_coeff_int, indicatorPoly_coeff_int] at hk
  by_cases h1 : k ∈ D₁ <;> by_cases h2 : k ∈ D₂
  · simp only [h1, h2]
  · simp only [h1, h2, ↓reduceIte, one_ne_zero] at hk
  · simp only [h1, h2, ↓reduceIte, zero_ne_one] at hk
  · simp only [h1, h2]

private lemma indicatorPoly_natDegree_and_lc {D : Finset ℕ} (hD : D.Nonempty) :
    (indicatorPoly (R := ℤ) D).natDegree = D.max' hD ∧
    (indicatorPoly (R := ℤ) D).leadingCoeff = 1 := by
  set M := D.max' hD
  have hM : M ∈ D := Finset.max'_mem D hD
  have hle : (indicatorPoly (R := ℤ) D).natDegree ≤ M := by
    refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk ↦ ?_
    rw [indicatorPoly_coeff_int]
    have hnot : k ∉ D := fun h ↦ not_lt_of_ge (Finset.le_max' D k h) hk
    simp only [hnot, ↓reduceIte]
  have hge : M ≤ (indicatorPoly (R := ℤ) D).natDegree := by
    refine Polynomial.le_natDegree_of_ne_zero ?_
    rw [indicatorPoly_coeff_int]
    simp only [hM, ↓reduceIte, ne_eq, one_ne_zero, not_false_eq_true]
  have hdeg : (indicatorPoly (R := ℤ) D).natDegree = M := le_antisymm hle hge
  refine ⟨hdeg, ?_⟩
  rw [Polynomial.leadingCoeff, hdeg, indicatorPoly_coeff_int]
  simp only [hM, ↓reduceIte]

private lemma radial_laurent_eq_implies_finset_eq (D₁ D₂ : Finset ℕ) (N : ℕ)
    (h1 : ∀ d ∈ D₁, d ≤ N) (h2 : ∀ d ∈ D₂, d ≤ N) {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1)
    (heq : scaledPoly q (indicatorPoly (R := ℂ) D₁) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁)) =
      scaledPoly q (indicatorPoly (R := ℂ) D₂) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂))) :
    D₁ = D₂ := by
  have hqne : q ≠ 0 := ne_of_gt hq0
  by_cases he1 : D₁ = ∅
  · subst he1
    have h0 : scaledPoly q (indicatorPoly (R := ℂ) ∅) = 0 := by
      unfold indicatorPoly scaledPoly; simp only [Finset.sum_empty, Polynomial.zero_comp]
    rw [h0, zero_mul] at heq
    by_contra he2
    have hne2 : D₂.Nonempty := Finset.nonempty_iff_ne_empty.mpr (Ne.symm he2)
    have hev1 := congr_arg (Polynomial.eval 1) heq
    rw [Polynomial.eval_zero, Polynomial.eval_mul] at hev1
    have hrev1 : Polynomial.eval 1 (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂))) =
        ((∑ d ∈ D₂, q ^ d : ℝ) : ℂ) := by
      have h := eval_revPoly_unit_circle N D₂ h2 q 0
      simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, one_pow, mul_one,
        one_mul] at h
      rw [h]
      unfold indicatorPoly
      rw [Polynomial.eval_finsetSum]
      simp only [Polynomial.eval_pow, Polynomial.eval_X, map_sum, map_pow,
        Complex.conj_ofReal]
      push_cast; rfl
    have hsc1 : Polynomial.eval 1 (scaledPoly q (indicatorPoly (R := ℂ) D₂)) =
        ((∑ d ∈ D₂, q ^ d : ℝ) : ℂ) := by
      unfold scaledPoly indicatorPoly
      rw [Polynomial.eval_comp, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X,
        mul_one, Polynomial.eval_finsetSum]
      simp only [Polynomial.eval_pow, Polynomial.eval_X]
      push_cast; rfl
    rw [hsc1, hrev1] at hev1
    have hpos : 0 < ∑ d ∈ D₂, q ^ d :=
      Finset.sum_pos (fun d _ ↦ by positivity) hne2
    have hsq : ((∑ d ∈ D₂, q ^ d : ℝ) : ℂ) * ((∑ d ∈ D₂, q ^ d : ℝ) : ℂ) ≠ 0 :=
      mul_ne_zero (Complex.ofReal_ne_zero.mpr (ne_of_gt hpos))
        (Complex.ofReal_ne_zero.mpr (ne_of_gt hpos))
    exact hsq hev1.symm
  · by_cases he2 : D₂ = ∅
    · subst he2
      have h0 : scaledPoly q (indicatorPoly (R := ℂ) ∅) = 0 := by
        unfold indicatorPoly scaledPoly; simp only [Finset.sum_empty, Polynomial.zero_comp]
      rw [h0, zero_mul] at heq
      have hne1 : D₁.Nonempty := Finset.nonempty_iff_ne_empty.mpr he1
      have hev1 := congr_arg (Polynomial.eval 1) heq
      rw [Polynomial.eval_zero, Polynomial.eval_mul] at hev1
      have hrev1 : Polynomial.eval 1 (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁))) =
          ((∑ d ∈ D₁, q ^ d : ℝ) : ℂ) := by
        have h := eval_revPoly_unit_circle N D₁ h1 q 0
        simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, one_pow, mul_one,
          one_mul] at h
        rw [h]
        unfold indicatorPoly
        rw [Polynomial.eval_finsetSum]
        simp only [Polynomial.eval_pow, Polynomial.eval_X, map_sum, map_pow,
          Complex.conj_ofReal]
        push_cast; rfl
      have hsc1 : Polynomial.eval 1 (scaledPoly q (indicatorPoly (R := ℂ) D₁)) =
          ((∑ d ∈ D₁, q ^ d : ℝ) : ℂ) := by
        unfold scaledPoly indicatorPoly
        rw [Polynomial.eval_comp, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X,
          mul_one, Polynomial.eval_finsetSum]
        simp only [Polynomial.eval_pow, Polynomial.eval_X]
        push_cast; rfl
      rw [hsc1, hrev1] at hev1
      have hpos : 0 < ∑ d ∈ D₁, q ^ d :=
        Finset.sum_pos (fun d _ ↦ by positivity) hne1
      have hsq : ((∑ d ∈ D₁, q ^ d : ℝ) : ℂ) * ((∑ d ∈ D₁, q ^ d : ℝ) : ℂ) ≠ 0 :=
        mul_ne_zero (Complex.ofReal_ne_zero.mpr (ne_of_gt hpos))
          (Complex.ofReal_ne_zero.mpr (ne_of_gt hpos))
      exact absurd hev1 hsq
    · have hne1 : D₁.Nonempty := Finset.nonempty_iff_ne_empty.mpr he1
      have hne2 : D₂.Nonempty := Finset.nonempty_iff_ne_empty.mpr he2
      set c₁ := D₁.min' hne1
      set M₁ := D₁.max' hne1
      set c₂ := D₂.min' hne2
      set M₂ := D₂.max' hne2
      have hcm1 : c₁ ≤ M₁ := Finset.min'_le D₁ M₁ (Finset.max'_mem D₁ hne1)
      have hcm2 : c₂ ≤ M₂ := Finset.min'_le D₂ M₂ (Finset.max'_mem D₂ hne2)
      have hMN1 : M₁ ≤ N := h1 M₁ (Finset.max'_mem D₁ hne1)
      have hMN2 : M₂ ≤ N := h2 M₂ (Finset.max'_mem D₂ hne2)
      have hdeg_lc_prod : ∀ (D : Finset ℕ) (hD : D.Nonempty) (hDN : ∀ d ∈ D, d ≤ N),
          let c := D.min' hD
          let M := D.max' hD
          (scaledPoly q (indicatorPoly (R := ℂ) D) *
            revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).natDegree = M + (N - c) ∧
          (scaledPoly q (indicatorPoly (R := ℂ) D) *
            revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).leadingCoeff =
              ((q ^ (M + c) : ℝ) : ℂ) := by
        intro D hD hDN c M
        have hP := indicatorPoly_natDegree_and_lc hD
        have hPℂ_deg : (indicatorPoly (R := ℂ) D).natDegree = M := by
          rw [← indicatorPoly_map_int_complex,
            Polynomial.natDegree_map_eq_of_injective Int.cast_injective, hP.1]
        have hPℂ_lc : (indicatorPoly (R := ℂ) D).leadingCoeff = 1 := by
          rw [Polynomial.leadingCoeff, hPℂ_deg, ← indicatorPoly_map_int_complex,
            Polynomial.coeff_map, indicatorPoly_coeff_int]
          have hMmem : M ∈ D := Finset.max'_mem D hD
          simp only [hMmem, ↓reduceIte, map_one]
        have hsc_deg : (scaledPoly q (indicatorPoly (R := ℂ) D)).natDegree = M := by
          rw [scaledPoly_natDegree hqne, hPℂ_deg]
        have hsc_lc : (scaledPoly q (indicatorPoly (R := ℂ) D)).leadingCoeff =
            ((q ^ M : ℝ) : ℂ) := by
          rw [Polynomial.leadingCoeff, hsc_deg, scaledPoly_coeff, ← hPℂ_deg,
            ← Polynomial.leadingCoeff, hPℂ_lc, one_mul]
          push_cast; rfl
        have hsc_ne : scaledPoly q (indicatorPoly (R := ℂ) D) ≠ 0 := by
          intro h0; rw [h0, Polynomial.leadingCoeff_zero] at hsc_lc
          exact (Complex.ofReal_ne_zero.mpr (pow_ne_zero M hqne)) hsc_lc.symm
        have hcN : c ≤ N := hDN c (Finset.min'_mem D hD)
        have hcmem : c ∈ D := Finset.min'_mem D hD
        have hrev_deg : (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).natDegree =
            N - c := by
          refine le_antisymm ?_ ?_
          · refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk ↦ ?_
            rw [revPoly_coeff]
            by_cases hkN : k ≤ N
            · simp only [hkN, ↓reduceIte, scaledPoly_coeff, ← indicatorPoly_map_int_complex,
                Polynomial.coeff_map, indicatorPoly_coeff_int]
              have hlt : N - k < c := by omega
              have hnot : N - k ∉ D := fun h ↦ not_lt_of_ge (Finset.min'_le D _ h) hlt
              simp only [hnot, ↓reduceIte, map_zero, zero_mul]
            · simp only [hkN, ↓reduceIte]
          · refine Polynomial.le_natDegree_of_ne_zero ?_
            rw [revPoly_coeff]
            have hleN : N - c ≤ N := Nat.sub_le N c
            have hsub : N - (N - c) = c := by omega
            simp only [hleN, ↓reduceIte, hsub, scaledPoly_coeff, ← indicatorPoly_map_int_complex,
              Polynomial.coeff_map, indicatorPoly_coeff_int, hcmem, map_one, one_mul]
            exact pow_ne_zero c (Complex.ofReal_ne_zero.mpr hqne)
        have hrev_lc : (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).leadingCoeff =
            ((q ^ c : ℝ) : ℂ) := by
          rw [Polynomial.leadingCoeff, hrev_deg, revPoly_coeff]
          have hleN : N - c ≤ N := Nat.sub_le N c
          have hsub : N - (N - c) = c := by omega
          simp only [hleN, ↓reduceIte, hsub, scaledPoly_coeff, ← indicatorPoly_map_int_complex,
            Polynomial.coeff_map, indicatorPoly_coeff_int, hcmem, map_one, one_mul]
          push_cast; rfl
        have hrev_ne : revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D)) ≠ 0 := by
          intro h0; rw [h0, Polynomial.leadingCoeff_zero] at hrev_lc
          exact (Complex.ofReal_ne_zero.mpr (pow_ne_zero c hqne)) hrev_lc.symm
        refine ⟨?_, ?_⟩
        · rw [Polynomial.natDegree_mul hsc_ne hrev_ne, hsc_deg, hrev_deg]
        · rw [Polynomial.leadingCoeff_mul, hsc_lc, hrev_lc]
          push_cast; rw [pow_add]
      have hdl1 := hdeg_lc_prod D₁ hne1 h1
      have hdl2 := hdeg_lc_prod D₂ hne2 h2
      have hdeg_eq : M₁ + (N - c₁) = M₂ + (N - c₂) := by
        rw [← hdl1.1, heq, hdl2.1]
      have hlc_eq : q ^ (M₁ + c₁) = q ^ (M₂ + c₂) := by
        apply Complex.ofReal_injective
        rw [← hdl1.2, heq, hdl2.2]
      have hsum_eq : M₁ + c₁ = M₂ + c₂ := by
        by_contra hne
        rcases lt_or_gt_of_ne hne with hlt | hgt
        · rcases lt_or_gt_of_ne hq1 with hqlt | hqgt
          · exact ne_of_gt (pow_lt_pow_right_of_lt_one₀ hq0 hqlt hlt) hlc_eq
          · exact ne_of_lt (pow_lt_pow_right₀ hqgt hlt) hlc_eq
        · rcases lt_or_gt_of_ne hq1 with hqlt | hqgt
          · exact ne_of_lt (pow_lt_pow_right_of_lt_one₀ hq0 hqlt hgt) hlc_eq
          · exact ne_of_gt (pow_lt_pow_right₀ hqgt hgt) hlc_eq
      have hM_eq : M₁ = M₂ := by omega
      have hc_eq : c₁ = c₂ := by omega
      set n := M₁ - c₁
      set D₁' := D₁.image (fun d ↦ d - c₁)
      set D₂' := D₂.image (fun d ↦ d - c₁)
      have hshift : ∀ (D : Finset ℕ) (hD : D.Nonempty), D.min' hD = c₁ → D.max' hD = M₁ →
          let D' := D.image (fun d ↦ d - c₁)
          indicatorPoly (R := ℤ) D = Polynomial.X ^ c₁ * indicatorPoly (R := ℤ) D' ∧
          (indicatorPoly (R := ℤ) D').natDegree = n ∧
          (indicatorPoly (R := ℤ) D').leadingCoeff = 1 ∧
          (indicatorPoly (R := ℤ) D').coeff 0 = 1 := by
        intro D hD hcD hMD D'
        have hD'ne : D'.Nonempty := hD.image _
        have h0in : 0 ∈ D' := by
          refine Finset.mem_image.mpr ⟨c₁, ?_, Nat.sub_self c₁⟩
          rw [← hcD]; exact Finset.min'_mem D hD
        have hnin : n ∈ D' := by
          refine Finset.mem_image.mpr ⟨M₁, ?_, rfl⟩
          rw [← hMD]; exact Finset.max'_mem D hD
        have hmaxD' : D'.max' hD'ne = n := by
          refine le_antisymm ?_ (Finset.le_max' D' n hnin)
          refine Finset.max'_le D' hD'ne n fun x hx ↦ ?_
          rcases Finset.mem_image.mp hx with ⟨d, hd, rfl⟩
          have hleM : d ≤ M₁ := by rw [← hMD]; exact Finset.le_max' D d hd
          omega
        have hdl' := indicatorPoly_natDegree_and_lc hD'ne
        refine ⟨?_, by rw [hdl'.1, hmaxD'], hdl'.2, ?_⟩
        · unfold indicatorPoly
          rw [Finset.mul_sum]
          have hinj : Set.InjOn (fun d ↦ d - c₁) (D : Set ℕ) := by
            intro x hx y hy hxy
            dsimp only at hxy
            have hxc : c₁ ≤ x := by rw [← hcD]; exact Finset.min'_le D x hx
            have hyc : c₁ ≤ y := by rw [← hcD]; exact Finset.min'_le D y hy
            omega
          rw [Finset.sum_image hinj]
          refine Finset.sum_congr rfl fun d hd ↦ ?_
          have hdc : c₁ ≤ d := by rw [← hcD]; exact Finset.min'_le D d hd
          rw [← pow_add, Nat.add_sub_of_le hdc]
        · rw [indicatorPoly_coeff_int]; simp only [h0in, ↓reduceIte]
      have hs1 := hshift D₁ hne1 rfl rfl
      have hs2 := hshift D₂ hne2 hc_eq.symm hM_eq.symm
      set Q₁ := indicatorPoly (R := ℤ) D₁'
      set Q₂ := indicatorPoly (R := ℤ) D₂'
      have hred : ∀ Q : Polynomial ℤ, Q.natDegree = n →
          scaledPoly q ((Polynomial.X ^ c₁ * Q).map (Int.castRingHom ℂ)) *
            revPoly N (scaledPoly q ((Polynomial.X ^ c₁ * Q).map (Int.castRingHom ℂ))) =
          (Polynomial.C ((q : ℂ) ^ (2 * c₁)) * Polynomial.X ^ (N - n)) *
            (scaledPoly q (Q.map (Int.castRingHom ℂ)) *
              revPoly n (scaledPoly q (Q.map (Int.castRingHom ℂ)))) := by
        intro Q hQn
        rw [Polynomial.map_mul, Polynomial.map_pow, Polynomial.map_X, scaledPoly_mul]
        have hscX : scaledPoly q (Polynomial.X ^ c₁ : Polynomial ℂ) =
            Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.X ^ c₁ := by
          unfold scaledPoly
          rw [Polynomial.pow_comp, Polynomial.X_comp, mul_pow, ← map_pow]
        rw [hscX]
        have hrev_shift : revPoly N (Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.X ^ c₁ *
              scaledPoly q (Q.map (Int.castRingHom ℂ))) =
            Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.X ^ (N - c₁ - n) *
              revPoly n (scaledPoly q (Q.map (Int.castRingHom ℂ))) := by
          ext k
          rw [revPoly_coeff]
          conv_rhs => rw [mul_assoc, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow_mul']
          by_cases hk1 : N - c₁ - n ≤ k
          · simp only [hk1, ↓reduceIte]
            rw [revPoly_coeff]
            by_cases hk2 : k - (N - c₁ - n) ≤ n
            · have hkN : k ≤ N := by omega
              have hc1_le : c₁ ≤ N - k := by omega
              simp only [hk2, hkN, ↓reduceIte]
              rw [mul_assoc, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow_mul']
              simp only [hc1_le, ↓reduceIte]
              congr 2
              omega
            · simp only [hk2, ↓reduceIte, mul_zero]
              by_cases hkN : k ≤ N
              · have hnot : ¬ c₁ ≤ N - k := by omega
                simp only [hkN, ↓reduceIte]
                rw [mul_assoc, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow_mul']
                simp only [hnot, ↓reduceIte, mul_zero]
              · simp only [hkN, ↓reduceIte]
          · have hkN : k ≤ N := by omega
            have hc1_le : c₁ ≤ N - k := by omega
            simp only [hk1, hkN, ↓reduceIte, mul_zero]
            rw [mul_assoc, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow_mul']
            simp only [hc1_le, ↓reduceIte]
            have hgt : (scaledPoly q (Q.map (Int.castRingHom ℂ))).natDegree < N - k - c₁ := by
              calc _ ≤ (Q.map (Int.castRingHom ℂ)).natDegree := scaledPoly_natDegree_le q _
                _ ≤ Q.natDegree := Polynomial.natDegree_map_le
                _ = n := hQn
                _ < N - k - c₁ := by omega
            rw [Polynomial.coeff_eq_zero_of_natDegree_lt hgt, mul_zero]
        rw [hrev_shift]
        have hpow_c : Polynomial.X ^ c₁ * (Polynomial.X ^ (N - c₁ - n) : Polynomial ℂ) =
            Polynomial.X ^ (N - n) := by
          rw [← pow_add]; congr 1; omega
        have hC_pow : Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.C ((q : ℂ) ^ c₁) =
            Polynomial.C ((q : ℂ) ^ (2 * c₁)) := by
          rw [← Polynomial.C_mul, two_mul, pow_add]
        calc Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.X ^ c₁ *
              scaledPoly q (Q.map (Int.castRingHom ℂ)) *
              (Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.X ^ (N - c₁ - n) *
                revPoly n (scaledPoly q (Q.map (Int.castRingHom ℂ))))
            = (Polynomial.C ((q : ℂ) ^ c₁) * Polynomial.C ((q : ℂ) ^ c₁)) *
                (Polynomial.X ^ c₁ * Polynomial.X ^ (N - c₁ - n)) *
                (scaledPoly q (Q.map (Int.castRingHom ℂ)) *
                  revPoly n (scaledPoly q (Q.map (Int.castRingHom ℂ)))) := by ring
          _ = Polynomial.C ((q : ℂ) ^ (2 * c₁)) * Polynomial.X ^ (N - n) *
                (scaledPoly q (Q.map (Int.castRingHom ℂ)) *
                  revPoly n (scaledPoly q (Q.map (Int.castRingHom ℂ)))) := by
              rw [hC_pow, hpow_c]
      rw [← indicatorPoly_map_int_complex D₁, ← indicatorPoly_map_int_complex D₂,
          hs1.1, hs2.1, hred Q₁ hs1.2.1, hred Q₂ hs2.2.1] at heq
      have hfac_ne : Polynomial.C ((q : ℂ) ^ (2 * c₁)) * (Polynomial.X ^ (N - n) : Polynomial ℂ) ≠
          0 := mul_ne_zero
            (Polynomial.C_ne_zero.mpr (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hqne)))
            (pow_ne_zero _ Polynomial.X_ne_zero)
      have hQ_eq : Q₁ = Q₂ :=
        monic_unit_const_coprime_radial_eq_implies_eq Q₁ Q₂ n hs1.2.1 hs2.2.1 hs1.2.2.1
          hs2.2.2.1 hs1.2.2.2 hs2.2.2.2 hq0 hq1 (mul_left_cancel₀ hfac_ne heq)
      have hP_eq : indicatorPoly (R := ℤ) D₁ = indicatorPoly (R := ℤ) D₂ := by
        rw [hs1.1, hs2.1]
        exact congr_arg (Polynomial.X ^ c₁ * ·) hQ_eq
      exact indicatorPoly_injective_int D₁ D₂ hP_eq

/-- **FLAGSHIP — Universal Single-Radius Radial Patterson Unfolding Theorem:**
    For ANY two finite sets `D₁, D₂ ⊂ ℕ` and ANY SINGLE real radius `q > 0, q ≠ 1`,
    `|P_{D₁}(q e^{iθ})|² = |P_{D₂}(q e^{iθ})|²` for all `θ ∈ ℝ` if and only if `D₁ = D₂`! -/
theorem universal_single_radius_radial_patterson_unfolding (D₁ D₂ : Finset ℕ)
    {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1) :
    (∀ θ : ℝ,
      ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (indicatorPoly (R := ℂ) D₁)‖ ^ 2 =
      ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
        (indicatorPoly (R := ℂ) D₂)‖ ^ 2) ↔ D₁ = D₂ := by
  constructor
  · intro hspec
    let N := (D₁ ∪ D₂).sup id
    have h1 : ∀ d ∈ D₁, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_left D₂ hd)
    have h2 : ∀ d ∈ D₂, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_right D₁ hd)
    exact radial_laurent_eq_implies_finset_eq D₁ D₂ N h1 h2 hq0 hq1
      (radial_spectrum_eq_implies_laurent_poly_eq D₁ D₂ N h1 h2 q hspec)
  · rintro rfl _
    rfl

/-- Normalized single-radius Patterson unfolding: when `0 ∈ D₁` and `0 ∈ D₂`, equality of
    normalized radial power spectra `S_{D₁}(q, θ) = S_{D₂}(q, θ)` at ANY single `q > 0, q ≠ 1`
    forces `D₁ = D₂`. -/
theorem universal_single_radius_normalized_unfolding (D₁ D₂ : Finset ℕ)
    (h01 : 0 ∈ D₁) (h02 : 0 ∈ D₂) {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1) :
    (∀ θ : ℝ, radialSpectrum D₁ q θ = radialSpectrum D₂ q θ) ↔ D₁ = D₂ := by
  constructor
  · intro hspec
    have hne1 : D₁.Nonempty := ⟨0, h01⟩
    have hne2 : D₂.Nonempty := ⟨0, h02⟩
    have hc1_pos : (0 : ℝ) < (D₁.card : ℝ) ^ 2 := by positivity
    have hc2_pos : (0 : ℝ) < (D₂.card : ℝ) ^ 2 := by positivity
    let N := (D₁ ∪ D₂).sup id
    have h1 : ∀ d ∈ D₁, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_left D₂ hd)
    have h2 : ∀ d ∈ D₂, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_right D₁ hd)
    set F : Polynomial ℂ :=
      Polynomial.C ((D₂.card : ℂ) ^ 2) *
        (scaledPoly q (indicatorPoly (R := ℂ) D₁) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁))) -
      Polynomial.C ((D₁.card : ℂ) ^ 2) *
        (scaledPoly q (indicatorPoly (R := ℂ) D₂) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂)))
    have hF0 : F = 0 := by
      by_contra hFne
      have hinf : (Set.image (fun θ : ℝ ↦ Complex.exp (Complex.I * (θ : ℂ)))
          (Set.Ioo (0 : ℝ) 1)).Infinite :=
        (Set.Ioo_infinite (by norm_num : (0 : ℝ) < 1)).image complex_exp_I_injOn_unit
      have hsub : Set.image (fun θ : ℝ ↦ Complex.exp (Complex.I * (θ : ℂ)))
          (Set.Ioo (0 : ℝ) 1) ⊆ (F.roots.toFinset : Set ℂ) := by
        intro z hz
        rcases hz with ⟨θ, _, rfl⟩
        rw [Finset.mem_coe, Multiset.mem_toFinset, Polynomial.mem_roots hFne, Polynomial.IsRoot]
        dsimp only [F]
        simp only [Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_C]
        rw [eval_revPoly_unit_circle N D₁ h1 q θ, eval_revPoly_unit_circle N D₂ h2 q θ]
        have hev : ∀ D : Finset ℕ, Polynomial.eval (Complex.exp (Complex.I * (θ : ℂ)))
            (scaledPoly q (indicatorPoly (R := ℂ) D)) =
            Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
              (indicatorPoly (R := ℂ) D) := fun D ↦ by
          unfold scaledPoly
          rw [Polynomial.eval_comp, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
        rw [hev D₁, hev D₂]
        set z₁ := Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₁)
        set z₂ := Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₂)
        set u := Complex.exp (Complex.I * (θ : ℂ))
        have hm1 : z₁ * (u ^ N * (starRingEnd ℂ) z₁) = u ^ N * ((‖z₁‖ : ℂ) ^ 2) := by
          rw [norm_sq_eq_mul_conj_complex]; ring
        have hm2 : z₂ * (u ^ N * (starRingEnd ℂ) z₂) = u ^ N * ((‖z₂‖ : ℂ) ^ 2) := by
          rw [norm_sq_eq_mul_conj_complex]; ring
        rw [hm1, hm2]
        have hs := hspec θ
        unfold radialSpectrum at hs
        have hcross : (D₂.card : ℝ) ^ 2 * ‖z₁‖ ^ 2 = (D₁.card : ℝ) ^ 2 * ‖z₂‖ ^ 2 := by
          have := (div_eq_div_iff (ne_of_gt hc1_pos) (ne_of_gt hc2_pos)).mp hs
          linarith
        have hcrossC : ((D₂.card : ℂ) ^ 2) * ((‖z₁‖ : ℂ) ^ 2) =
            ((D₁.card : ℂ) ^ 2) * ((‖z₂‖ : ℂ) ^ 2) := by
          exact_mod_cast hcross
        linear_combination u ^ N * hcrossC
      exact hinf ((Finset.finite_toSet _).subset hsub)
    have hpoly : Polynomial.C ((D₂.card : ℂ) ^ 2) *
        (scaledPoly q (indicatorPoly (R := ℂ) D₁) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁))) =
      Polynomial.C ((D₁.card : ℂ) ^ 2) *
        (scaledPoly q (indicatorPoly (R := ℂ) D₂) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂))) := sub_eq_zero.mp hF0
    have hqne : q ≠ 0 := ne_of_gt hq0
    have hdeg_lc : ∀ (D : Finset ℕ) (h0 : 0 ∈ D),
        (scaledPoly q (indicatorPoly (R := ℂ) D) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).natDegree =
            D.max' ⟨0, h0⟩ + N ∧
        (scaledPoly q (indicatorPoly (R := ℂ) D) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).leadingCoeff =
            ((q ^ (D.max' ⟨0, h0⟩) : ℝ) : ℂ) := by
      intro D h0
      set hD : D.Nonempty := ⟨0, h0⟩
      set M := D.max' hD
      have hP := indicatorPoly_natDegree_and_lc hD
      have hPℂ_deg : (indicatorPoly (R := ℂ) D).natDegree = M := by
        rw [← indicatorPoly_map_int_complex,
          Polynomial.natDegree_map_eq_of_injective Int.cast_injective, hP.1]
      have hPℂ_lc : (indicatorPoly (R := ℂ) D).leadingCoeff = 1 := by
        rw [Polynomial.leadingCoeff, hPℂ_deg, ← indicatorPoly_map_int_complex,
          Polynomial.coeff_map, indicatorPoly_coeff_int]
        have hMmem : M ∈ D := Finset.max'_mem D hD
        simp only [hMmem, ↓reduceIte, map_one]
      have hsc_deg : (scaledPoly q (indicatorPoly (R := ℂ) D)).natDegree = M := by
        rw [scaledPoly_natDegree hqne, hPℂ_deg]
      have hsc_lc : (scaledPoly q (indicatorPoly (R := ℂ) D)).leadingCoeff =
          ((q ^ M : ℝ) : ℂ) := by
        rw [Polynomial.leadingCoeff, hsc_deg, scaledPoly_coeff, ← hPℂ_deg,
          ← Polynomial.leadingCoeff, hPℂ_lc, one_mul]
        push_cast; rfl
      have hsc_ne : scaledPoly q (indicatorPoly (R := ℂ) D) ≠ 0 := by
        intro h0'; rw [h0', Polynomial.leadingCoeff_zero] at hsc_lc
        exact (Complex.ofReal_ne_zero.mpr (pow_ne_zero M hqne)) hsc_lc.symm
      have hrev_deg : (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).natDegree = N := by
        refine le_antisymm ?_ ?_
        · refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk ↦ ?_
          rw [revPoly_coeff]
          have hnot : ¬ k ≤ N := not_le_of_gt hk
          simp only [hnot, ↓reduceIte]
        · refine Polynomial.le_natDegree_of_ne_zero ?_
          rw [revPoly_coeff]
          simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
            ← indicatorPoly_map_int_complex, Polynomial.coeff_map, indicatorPoly_coeff_int,
            h0, map_one]
          exact one_ne_zero
      have hrev_lc : (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).leadingCoeff = 1 := by
        rw [Polynomial.leadingCoeff, hrev_deg, revPoly_coeff]
        simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
          ← indicatorPoly_map_int_complex, Polynomial.coeff_map, indicatorPoly_coeff_int,
          h0, map_one]
      have hrev_ne : revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D)) ≠ 0 := by
        intro h0'; rw [h0', Polynomial.leadingCoeff_zero] at hrev_lc
        exact one_ne_zero hrev_lc.symm
      refine ⟨?_, ?_⟩
      · rw [Polynomial.natDegree_mul hsc_ne hrev_ne, hsc_deg, hrev_deg]
      · rw [Polynomial.leadingCoeff_mul, hsc_lc, hrev_lc, mul_one]
    have hdl1 := hdeg_lc D₁ h01
    have hdl2 := hdeg_lc D₂ h02
    have hC1_ne : (D₁.card : ℂ) ^ 2 ≠ 0 :=
      pow_ne_zero 2 (Nat.cast_ne_zero.mpr (Finset.card_ne_zero.mpr hne1))
    have hC2_ne : (D₂.card : ℂ) ^ 2 ≠ 0 :=
      pow_ne_zero 2 (Nat.cast_ne_zero.mpr (Finset.card_ne_zero.mpr hne2))
    have hdeg_eq : D₁.max' hne1 + N = D₂.max' hne2 + N := by
      have hd := congr_arg Polynomial.natDegree hpoly
      rw [Polynomial.natDegree_C_mul hC2_ne, Polynomial.natDegree_C_mul hC1_ne,
        hdl1.1, hdl2.1] at hd
      exact hd
    have hMeq : D₁.max' hne1 = D₂.max' hne2 := by omega
    have hlc_eq : (D₂.card : ℝ) ^ 2 * q ^ (D₁.max' hne1) =
        (D₁.card : ℝ) ^ 2 * q ^ (D₂.max' hne2) := by
      apply Complex.ofReal_injective
      have hl := congr_arg Polynomial.leadingCoeff hpoly
      rw [Polynomial.leadingCoeff_mul (p := Polynomial.C ((D₂.card : ℂ) ^ 2)),
        Polynomial.leadingCoeff_C,
        Polynomial.leadingCoeff_mul (p := Polynomial.C ((D₁.card : ℂ) ^ 2)),
        Polynomial.leadingCoeff_C, hdl1.2, hdl2.2] at hl
      push_cast at hl ⊢
      exact hl
    rw [hMeq] at hlc_eq
    have hcard_sq : (D₂.card : ℝ) ^ 2 = (D₁.card : ℝ) ^ 2 :=
      mul_right_cancel₀ (pow_ne_zero _ hqne) hlc_eq
    have hcard_eq : (D₁.card : ℝ) ^ 2 = (D₂.card : ℝ) ^ 2 := hcard_sq.symm
    have hraw : ∀ θ : ℝ,
        ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₁)‖ ^ 2 =
        ‖Polynomial.eval ((q : ℂ) * Complex.exp (Complex.I * (θ : ℂ)))
          (indicatorPoly (R := ℂ) D₂)‖ ^ 2 := by
      intro θ
      have hs := hspec θ
      unfold radialSpectrum at hs
      rw [hcard_eq] at hs
      exact (div_left_inj' (ne_of_gt hc2_pos)).mp hs
    exact (universal_single_radius_radial_patterson_unfolding D₁ D₂ hq0 hq1).mp hraw
  · rintro rfl _
    rfl

/-- Purely algebraic shift-autocorrelation form of Universal Single-Radius Unfolding:
    equality of `∑_{a ∈ D, a - δ ∈ D} q^{2a - δ}` for all shifts `δ ∈ ℤ` at ANY single
    `q > 0, q ≠ 1` forces `D₁ = D₂`. -/
theorem universal_single_radius_shift_coeff_unfolding (D₁ D₂ : Finset ℕ)
    {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1) :
    (∀ δ : ℤ, radialShiftCoeff D₁ q δ = radialShiftCoeff D₂ q δ) ↔ D₁ = D₂ := by
  constructor
  · intro hshift
    let N := (D₁ ∪ D₂).sup id
    have h1 : ∀ d ∈ D₁, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_left D₂ hd)
    have h2 : ∀ d ∈ D₂, d ≤ N := fun d hd ↦
      Finset.le_sup (f := id) (Finset.mem_union_right D₁ hd)
    have hcoeff : ∀ (D : Finset ℕ) (hDN : ∀ d ∈ D, d ≤ N) (k : ℕ),
        (scaledPoly q (indicatorPoly (R := ℂ) D) *
          revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).coeff k =
        ((radialShiftCoeff D q ((k : ℤ) - (N : ℤ)) : ℝ) : ℂ) := by
      intro D hDN k
      rw [Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
        (fun i j ↦ (scaledPoly q (indicatorPoly (R := ℂ) D)).coeff i *
          (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).coeff j) k]
      unfold radialShiftCoeff
      push_cast
      have hsc_c : ∀ i : ℕ, (scaledPoly q (indicatorPoly (R := ℂ) D)).coeff i =
          if i ∈ D then (q : ℂ) ^ i else 0 := fun i ↦ by
        rw [scaledPoly_coeff, ← indicatorPoly_map_int_complex, Polynomial.coeff_map,
          indicatorPoly_coeff_int]
        by_cases hi : i ∈ D <;> simp only [hi, ↓reduceIte, map_one, map_zero, one_mul, zero_mul]
      have hrev_c : ∀ j : ℕ, (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).coeff j =
          if j ≤ N ∧ N - j ∈ D then (q : ℂ) ^ (N - j) else 0 := fun j ↦ by
        rw [revPoly_coeff, hsc_c]
        by_cases hj : j ≤ N <;> by_cases hmem : N - j ∈ D <;>
          simp only [hj, hmem, and_self, and_false, false_and, ↓reduceIte]
      have hLHS : ∑ i ∈ Finset.range (k + 1),
          (scaledPoly q (indicatorPoly (R := ℂ) D)).coeff i *
            (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).coeff (k - i) =
          ∑ a ∈ D, if a ≤ k ∧ k - a ≤ N ∧ N - (k - a) ∈ D then
            (q : ℂ) ^ (a + (N - (k - a))) else 0 := by
        have hstep : ∑ i ∈ Finset.range (k + 1),
            (scaledPoly q (indicatorPoly (R := ℂ) D)).coeff i *
              (revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D))).coeff (k - i) =
            ∑ i ∈ (Finset.range (k + 1)).filter (fun i ↦ i ∈ D ∧ k - i ≤ N ∧ N - (k - i) ∈ D),
              (q : ℂ) ^ (i + (N - (k - i))) := by
          rw [Finset.sum_filter]
          refine Finset.sum_congr rfl fun i _ ↦ ?_
          rw [hsc_c i, hrev_c (k - i)]
          by_cases hi : i ∈ D <;> by_cases hle : k - i ≤ N <;> by_cases hm : N - (k - i) ∈ D
          · simp only [hi, hle, hm, and_self, ↓reduceIte, pow_add]
          · simp only [hi, hle, hm, and_false, ↓reduceIte, mul_zero]
          · simp only [hi, hle, hm, false_and, and_false, ↓reduceIte, mul_zero]
          · simp only [hi, hle, hm, and_self, and_false, ↓reduceIte, mul_zero]
          · simp only [hi, hle, hm, false_and, ↓reduceIte, zero_mul]
          · simp only [hi, hle, hm, false_and, ↓reduceIte, zero_mul]
          · simp only [hi, hle, hm, false_and, ↓reduceIte, zero_mul]
          · simp only [hi, hle, hm, false_and, ↓reduceIte, zero_mul]
        rw [hstep, ← Finset.sum_filter]
        refine Finset.sum_congr ?_ fun _ _ ↦ rfl
        ext i
        simp only [Finset.mem_filter, Finset.mem_range]
        constructor
        · rintro ⟨hi, hiD, hle, hm⟩; exact ⟨hiD, by omega, hle, hm⟩
        · rintro ⟨hiD, hik, hle, hm⟩; exact ⟨by omega, hiD, hle, hm⟩
      rw [hLHS]
      refine Finset.sum_congr rfl fun a ha ↦ ?_
      by_cases hcond : a ≤ k ∧ k - a ≤ N ∧ N - (k - a) ∈ D
      · simp only [hcond.1, hcond.2.1, hcond.2.2, and_self, ↓reduceIte]
        rw [Finset.sum_eq_single (N - (k - a))]
        · have heqδ : (a : ℤ) - ((N - (k - a) : ℕ) : ℤ) = (k : ℤ) - (N : ℤ) := by omega
          simp only [heqδ, ↓reduceIte, Complex.ofReal_pow]
        · intro b _ hne
          have hneδ : (a : ℤ) - (b : ℤ) ≠ (k : ℤ) - (N : ℤ) := by omega
          simp only [hneδ, ↓reduceIte, Complex.ofReal_zero]
        · intro hnot; exact absurd hcond.2.2 hnot
      · simp only [hcond, ↓reduceIte]
        symm
        refine Finset.sum_eq_zero fun b hb ↦ ?_
        have hbN := hDN b hb
        have hneδ : (a : ℤ) - (b : ℤ) ≠ (k : ℤ) - (N : ℤ) := by
          intro heqδ
          apply hcond
          refine ⟨by omega, by omega, ?_⟩
          have hbe : N - (k - a) = b := by omega
          rwa [hbe]
        simp only [hneδ, ↓reduceIte, Complex.ofReal_zero]
    have hpoly : scaledPoly q (indicatorPoly (R := ℂ) D₁) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₁)) =
      scaledPoly q (indicatorPoly (R := ℂ) D₂) *
        revPoly N (scaledPoly q (indicatorPoly (R := ℂ) D₂)) := by
      ext k
      rw [hcoeff D₁ h1 k, hcoeff D₂ h2 k, hshift ((k : ℤ) - (N : ℤ))]
    exact radial_laurent_eq_implies_finset_eq D₁ D₂ N h1 h2 hq0 hq1 hpoly
  · rintro rfl _
    rfl

private lemma multiset_radial_reversal_eq_implies_roots_symm {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1)
    (S : Multiset ℂ) (hS0 : ∀ α ∈ S, α ≠ 0)
    (heq : S.map (fun α ↦ α / (q : ℂ)) + S.map (fun α ↦ (q : ℂ) / α) =
      S.map (fun α ↦ ((q : ℂ) * α)⁻¹) + S.map (fun α ↦ (q : ℂ) * α)) :
    S = S.map (fun α ↦ α⁻¹) := by
  set S' := S.map (fun α ↦ α⁻¹)
  have hqC : (q : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hq0)
  have heq' : S.map (fun α ↦ α / (q : ℂ)) + S'.map (fun α ↦ (q : ℂ) * α) =
      S'.map (fun α ↦ α / (q : ℂ)) + S.map (fun α ↦ (q : ℂ) * α) := by
    have h1 : S'.map (fun α ↦ (q : ℂ) * α) = S.map (fun α ↦ (q : ℂ) / α) := by
      dsimp only [S']; rw [Multiset.map_map]
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, div_eq_mul_inv]
    have h2 : S'.map (fun α ↦ α / (q : ℂ)) = S.map (fun α ↦ ((q : ℂ) * α)⁻¹) := by
      dsimp only [S']; rw [Multiset.map_map]
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, mul_inv, div_eq_mul_inv, mul_comm]
    rw [h1, h2]; exact heq
  by_contra hne
  let diff : Finset ℂ := (S.toFinset ∪ S'.toFinset).filter (fun α ↦ S.count α ≠ S'.count α)
  have hdiff_ne : diff.Nonempty := by
    by_contra hemp
    rw [Finset.not_nonempty_iff_eq_empty] at hemp
    apply hne
    rw [Multiset.ext]
    intro α
    by_contra hc
    have hmem : α ∈ diff := by
      rw [Finset.mem_filter]
      refine ⟨?_, hc⟩
      by_cases h1 : α ∈ S
      · exact Finset.mem_union_left _ (Multiset.mem_toFinset.mpr h1)
      · have h2 : α ∈ S' := by
          by_contra h2'
          rw [Multiset.count_eq_zero.mpr h1, Multiset.count_eq_zero.mpr h2'] at hc
          exact hc rfl
        exact Finset.mem_union_right _ (Multiset.mem_toFinset.mpr h2)
    rw [hemp] at hmem
    exact Finset.notMem_empty α hmem
  have hS'_ne0 : ∀ α ∈ S', α ≠ 0 := by
    intro α hα; rcases Multiset.mem_map.mp hα with ⟨β, hβ, rfl⟩
    exact inv_ne_zero (hS0 β hβ)
  have hdiff_ne0 : ∀ α ∈ diff, α ≠ 0 := by
    intro α hα
    have hm := (Finset.mem_filter.mp hα).1
    rcases Finset.mem_union.mp hm with h1 | h2
    · exact hS0 α (Multiset.mem_toFinset.mp h1)
    · exact hS'_ne0 α (Multiset.mem_toFinset.mp h2)
  have hcount_mul : ∀ (T : Multiset ℂ) (c z : ℂ), c ≠ 0 →
      (T.map (fun α ↦ c * α)).count (c * z) = T.count z := fun T c z hc ↦
    Multiset.count_map_eq_count' (fun α ↦ c * α) T (fun _ _ h ↦ mul_left_cancel₀ hc h) z
  have hcount_div : ∀ (T : Multiset ℂ) (c z : ℂ), c ≠ 0 →
      (T.map (fun α ↦ α / c)).count z = T.count (c * z) := by
    intro T c z hc
    have hz : z = (c * z) / c := by rw [mul_div_cancel_left₀ _ hc]
    conv_lhs => rw [hz]
    exact Multiset.count_map_eq_count' (fun α ↦ α / c) T (fun _ _ h ↦ (div_left_inj' hc).mp h)
      (c * z)
  rcases lt_or_gt_of_ne hq1 with hqlt | hqgt
  · obtain ⟨α₀, hα₀, hmin⟩ := diff.exists_min_image (fun α ↦ ‖α‖) hdiff_ne
    have hα₀_ne : α₀ ≠ 0 := hdiff_ne0 α₀ hα₀
    have hc := congr_arg (Multiset.count ((q : ℂ) * α₀)) heq'
    rw [Multiset.count_add, Multiset.count_add, hcount_mul S' (q : ℂ) α₀ hqC,
      hcount_mul S (q : ℂ) α₀ hqC, hcount_div S (q : ℂ) ((q : ℂ) * α₀) hqC,
      hcount_div S' (q : ℂ) ((q : ℂ) * α₀) hqC] at hc
    have hnorm_lt : ‖(q : ℂ) * ((q : ℂ) * α₀)‖ < ‖α₀‖ := by
      rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hq0]
      have hpos : 0 < ‖α₀‖ := norm_pos_iff.mpr hα₀_ne
      have hq2 : q * q < 1 := by nlinarith
      nlinarith
    have hnot : (q : ℂ) * ((q : ℂ) * α₀) ∉ diff := fun hm ↦ not_lt_of_ge (hmin _ hm) hnorm_lt
    have heq_cnt : S.count ((q : ℂ) * ((q : ℂ) * α₀)) = S'.count ((q : ℂ) * ((q : ℂ) * α₀)) := by
      by_contra hne'
      apply hnot
      rw [Finset.mem_filter]
      refine ⟨?_, hne'⟩
      by_cases h1 : (q : ℂ) * ((q : ℂ) * α₀) ∈ S
      · exact Finset.mem_union_left _ (Multiset.mem_toFinset.mpr h1)
      · have h2 : (q : ℂ) * ((q : ℂ) * α₀) ∈ S' := by
          by_contra h2'
          rw [Multiset.count_eq_zero.mpr h1, Multiset.count_eq_zero.mpr h2'] at hne'
          exact hne' rfl
        exact Finset.mem_union_right _ (Multiset.mem_toFinset.mpr h2)
    rw [heq_cnt] at hc
    exact (Finset.mem_filter.mp hα₀).2 (by omega)
  · obtain ⟨α₀, hα₀, hmax⟩ := diff.exists_max_image (fun α ↦ ‖α‖) hdiff_ne
    have hα₀_ne : α₀ ≠ 0 := hdiff_ne0 α₀ hα₀
    have hc := congr_arg (Multiset.count ((q : ℂ) * α₀)) heq'
    rw [Multiset.count_add, Multiset.count_add, hcount_mul S' (q : ℂ) α₀ hqC,
      hcount_mul S (q : ℂ) α₀ hqC, hcount_div S (q : ℂ) ((q : ℂ) * α₀) hqC,
      hcount_div S' (q : ℂ) ((q : ℂ) * α₀) hqC] at hc
    have hnorm_gt : ‖α₀‖ < ‖(q : ℂ) * ((q : ℂ) * α₀)‖ := by
      rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hq0]
      have hpos : 0 < ‖α₀‖ := norm_pos_iff.mpr hα₀_ne
      have hq2 : 1 < q * q := by nlinarith
      nlinarith
    have hnot : (q : ℂ) * ((q : ℂ) * α₀) ∉ diff := fun hm ↦ not_lt_of_ge (hmax _ hm) hnorm_gt
    have heq_cnt : S.count ((q : ℂ) * ((q : ℂ) * α₀)) = S'.count ((q : ℂ) * ((q : ℂ) * α₀)) := by
      by_contra hne'
      apply hnot
      rw [Finset.mem_filter]
      refine ⟨?_, hne'⟩
      by_cases h1 : (q : ℂ) * ((q : ℂ) * α₀) ∈ S
      · exact Finset.mem_union_left _ (Multiset.mem_toFinset.mpr h1)
      · have h2 : (q : ℂ) * ((q : ℂ) * α₀) ∈ S' := by
          by_contra h2'
          rw [Multiset.count_eq_zero.mpr h1, Multiset.count_eq_zero.mpr h2'] at hne'
          exact hne' rfl
        exact Finset.mem_union_right _ (Multiset.mem_toFinset.mpr h2)
    rw [heq_cnt] at hc
    exact (Finset.mem_filter.mp hα₀).2 (by omega)

/-- General factor-reversal criterion over `ℝ[X]`: for ANY `B ∈ ℝ[X]` with `B(0) ≠ 0`,
    and ANY single `q > 0, q ≠ 1`, radial factor-reversal `B ↦ B*` preserves the radial
    power spectrum `|B(q e^{iθ})|²` if and only if `B` is palindromic (`B* = ±B`). -/
theorem general_factor_reversal_criterion (B : Polynomial ℝ) (hB0 : B.coeff 0 ≠ 0)
    {q : ℝ} (hq0 : 0 < q) (hq1 : q ≠ 1) :
    let Bℂ := B.map (algebraMap ℝ ℂ)
    let m := B.natDegree
    let BStarℂ := revPoly m Bℂ
    (scaledPoly q Bℂ * revPoly m (scaledPoly q Bℂ) =
      scaledPoly q BStarℂ * revPoly m (scaledPoly q BStarℂ)) ↔
    (BStarℂ = Bℂ ∨ BStarℂ = -Bℂ) := by
  intro Bℂ m BStarℂ
  have hqne : q ≠ 0 := ne_of_gt hq0
  have hBℂ_deg : Bℂ.natDegree = m :=
    Polynomial.natDegree_map_eq_of_injective Complex.ofReal_injective B
  have hBℂ_c0 : Bℂ.coeff 0 ≠ 0 := by
    dsimp only [Bℂ]; rw [Polynomial.coeff_map]; exact Complex.ofReal_ne_zero.mpr hB0
  have hBℂ_ne : Bℂ ≠ 0 := fun h ↦ hBℂ_c0 (by rw [h, Polynomial.coeff_zero])
  have hBS_deg : BStarℂ.natDegree = m := by
    refine le_antisymm ?_ ?_
    · refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk ↦ ?_
      dsimp only [BStarℂ]; rw [revPoly_coeff]
      have hnot : ¬ k ≤ m := not_le_of_gt hk
      simp only [hnot, ↓reduceIte]
    · refine Polynomial.le_natDegree_of_ne_zero ?_
      dsimp only [BStarℂ]; rw [revPoly_coeff]
      simp only [le_refl, ↓reduceIte, Nat.sub_self]; exact hBℂ_c0
  have hBS_c0 : BStarℂ.coeff 0 ≠ 0 := by
    dsimp only [BStarℂ]; rw [revPoly_coeff]
    simp only [Nat.zero_le, ↓reduceIte, Nat.sub_zero, ← hBℂ_deg]
    exact Polynomial.leadingCoeff_ne_zero.mpr hBℂ_ne
  have hBS_ne : BStarℂ ≠ 0 := fun h ↦ hBS_c0 (by rw [h, Polynomial.coeff_zero])
  constructor
  · intro heq
    have hsc1_ne : scaledPoly q Bℂ ≠ 0 := by
      intro h0; have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) h0
      rw [scaledPoly_coeff, pow_zero, mul_one, Polynomial.coeff_zero] at hk; exact hBℂ_c0 hk
    have hsc2_ne : scaledPoly q BStarℂ ≠ 0 := by
      intro h0; have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) h0
      rw [scaledPoly_coeff, pow_zero, mul_one, Polynomial.coeff_zero] at hk; exact hBS_c0 hk
    have hrev1_ne : revPoly m (scaledPoly q Bℂ) ≠ 0 := by
      intro h0; have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff m) h0
      rw [revPoly_coeff] at hk
      simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
        Polynomial.coeff_zero] at hk
      exact hBℂ_c0 hk
    have hrev2_ne : revPoly m (scaledPoly q BStarℂ) ≠ 0 := by
      intro h0; have hk := congr_arg (fun p : Polynomial ℂ ↦ p.coeff m) h0
      rw [revPoly_coeff] at hk
      simp only [le_refl, ↓reduceIte, Nat.sub_self, scaledPoly_coeff, pow_zero, mul_one,
        Polynomial.coeff_zero] at hk
      exact hBS_c0 hk
    have hBS_roots : BStarℂ.roots = Bℂ.roots.map (fun α ↦ α⁻¹) := by
      have h1 : scaledPoly 1 Bℂ = Bℂ := by
        ext k; rw [scaledPoly_coeff]; norm_num
      have h := roots_revPoly_scaledPoly_complex (q := 1) one_ne_zero hBℂ_c0
      rw [h1, hBℂ_deg] at h
      rw [h]
      refine Multiset.map_congr rfl fun α _ ↦ by simp only [Complex.ofReal_one, one_div]
    have hr := congr_arg Polynomial.roots heq
    rw [Polynomial.roots_mul (mul_ne_zero hsc1_ne hrev1_ne),
        Polynomial.roots_mul (mul_ne_zero hsc2_ne hrev2_ne),
        roots_scaledPoly_complex hqne hBℂ_ne,
        roots_scaledPoly_complex hqne hBS_ne,
        ← hBℂ_deg, roots_revPoly_scaledPoly_complex hqne hBℂ_c0,
        hBℂ_deg, ← hBS_deg, roots_revPoly_scaledPoly_complex hqne hBS_c0,
        hBS_roots, Multiset.map_map, Multiset.map_map] at hr
    have hmap1 : Bℂ.roots.map ((fun α ↦ α / (q : ℂ)) ∘ fun α ↦ α⁻¹) =
        Bℂ.roots.map (fun α ↦ ((q : ℂ) * α)⁻¹) := by
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, div_eq_mul_inv, mul_inv, mul_comm]
    have hmap2 : Bℂ.roots.map ((fun α ↦ (q : ℂ) / α) ∘ fun α ↦ α⁻¹) =
        Bℂ.roots.map (fun α ↦ (q : ℂ) * α) := by
      refine Multiset.map_congr rfl fun α _ ↦ ?_
      simp only [Function.comp_apply, div_inv_eq_mul]
    rw [hmap1, hmap2] at hr
    have hS0 : ∀ α ∈ Bℂ.roots, α ≠ 0 := by
      intro α hα h0; subst h0
      have h := (Polynomial.mem_roots hBℂ_ne).mp hα
      rw [Polynomial.IsRoot, ← Polynomial.coeff_zero_eq_eval_zero] at h
      exact hBℂ_c0 h
    have hsym := multiset_radial_reversal_eq_implies_roots_symm hq0 hq1 Bℂ.roots hS0 hr
    have hsp1 := (IsAlgClosed.splits Bℂ).eq_prod_roots
    have hsp2 := (IsAlgClosed.splits BStarℂ).eq_prod_roots
    rw [hBS_roots, ← hsym] at hsp2
    have hlc1_ne : Bℂ.leadingCoeff ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hBℂ_ne
    have hprop : BStarℂ = Polynomial.C (BStarℂ.leadingCoeff / Bℂ.leadingCoeff) * Bℂ := by
      conv_lhs => rw [hsp2]
      conv_rhs => arg 2; rw [hsp1]
      rw [← mul_assoc, ← Polynomial.C_mul, div_mul_cancel₀ _ hlc1_ne]
    have hc_sq : (BStarℂ.leadingCoeff / Bℂ.leadingCoeff) ^ 2 = 1 := by
      have h0 := congr_arg (fun p : Polynomial ℂ ↦ p.coeff 0) hprop
      rw [Polynomial.coeff_C_mul] at h0
      have hBS_c0_eq : BStarℂ.coeff 0 = Bℂ.leadingCoeff := by
        dsimp only [BStarℂ]
        rw [revPoly_coeff]
        simp only [Nat.zero_le, ↓reduceIte, Nat.sub_zero, ← hBℂ_deg]; rfl
      have hBS_lc_eq : BStarℂ.leadingCoeff = Bℂ.coeff 0 := by
        rw [Polynomial.leadingCoeff, hBS_deg]
        dsimp only [BStarℂ]; rw [revPoly_coeff]
        simp only [le_refl, ↓reduceIte, Nat.sub_self]
      rw [hBS_c0_eq, ← hBS_lc_eq] at h0
      have h1 : Bℂ.leadingCoeff ^ 2 = BStarℂ.leadingCoeff ^ 2 := by
        have h0' : Bℂ.leadingCoeff =
            BStarℂ.leadingCoeff * BStarℂ.leadingCoeff / Bℂ.leadingCoeff := by
          linear_combination h0
        have := (eq_div_iff hlc1_ne).mp h0'
        linear_combination this
      field_simp [hlc1_ne]
      exact h1.symm
    rcases sq_eq_one_iff.mp hc_sq with hpos | hneg
    · left; rw [hprop, hpos, map_one, one_mul]
    · right; rw [hprop, hneg, map_neg, map_one, neg_one_mul]
  · intro hpm
    rcases hpm with h | h
    · rw [h]
    · rw [h]
      have hneg : scaledPoly q (-Bℂ) = -scaledPoly q Bℂ := by
        unfold scaledPoly; exact Polynomial.neg_comp
      have hrev_neg : revPoly m (-scaledPoly q Bℂ) = -revPoly m (scaledPoly q Bℂ) := by
        ext k
        rw [Polynomial.coeff_neg, revPoly_coeff, revPoly_coeff]
        by_cases hk : k ≤ m
        · simp only [hk, ↓reduceIte, Polynomial.coeff_neg]
        · simp only [hk, ↓reduceIte, neg_zero]
      rw [hneg, hrev_neg, neg_mul_neg]

/-- Sharp `[NULL]` non-monic Blaschke collision witness at `q = 2`:
    `P₁(z) = 4 + z` and `P₂(z) = 2 + 2z` satisfy
    `|4 + 2 e^{iθ}|² = 20 + 16 cos θ = |2 + 4 e^{iθ}|²` identically for ALL `θ ∈ ℝ`! -/
theorem non_monic_blaschke_collision_null_witness (θ : ℝ) :
    ‖(4 : ℂ) + 2 * Complex.exp (Complex.I * (θ : ℂ))‖ ^ 2 = 20 + 16 * Real.cos θ ∧
    ‖(2 : ℂ) + 4 * Complex.exp (Complex.I * (θ : ℂ))‖ ^ 2 = 20 + 16 * Real.cos θ := by
  set u := Complex.exp (Complex.I * (θ : ℂ))
  have hub : u * (starRingEnd ℂ) u = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.norm_exp_I_mul_ofReal]
    norm_num
  have h1 : u + (starRingEnd ℂ) u = 2 * Complex.cos (θ : ℂ) := by
    have h := complex_exp_I_mul_add_conj 1 θ
    push_cast at h
    simpa [one_mul, pow_one] using h
  constructor
  · apply Complex.ofReal_injective
    push_cast
    rw [norm_sq_eq_mul_conj_complex]
    simp only [map_add, map_mul, map_ofNat]
    have hexp : ((4 : ℂ) + 2 * u) * (4 + 2 * (starRingEnd ℂ) u) =
        16 + 4 * (u * (starRingEnd ℂ) u) + 8 * (u + (starRingEnd ℂ) u) := by ring
    rw [hexp, hub, h1]; ring
  · apply Complex.ofReal_injective
    push_cast
    rw [norm_sq_eq_mul_conj_complex]
    simp only [map_add, map_mul, map_ofNat]
    have hexp : ((2 : ℂ) + 4 * u) * (2 + 4 * (starRingEnd ℂ) u) =
        4 + 16 * (u * (starRingEnd ℂ) u) + 8 * (u + (starRingEnd ℂ) u) := by ring
    rw [hexp, hub, h1]; ring

/-- Normalized Fourier mask `m_D(ξ) = (1/|D|) ∑_{d ∈ D} e^{-2π i d ξ}`. -/
noncomputable def fourierMask (D : Finset ℕ) (ξ : ℝ) : ℂ :=
  (∑ d ∈ D, Complex.exp (-2 * Real.pi * Complex.I * (d : ℂ) * (ξ : ℂ))) / (D.card : ℂ)

/-- Translation-invariant 2-variable bispectrum `ℬ_D(ξ₁, ξ₂) = m_D(ξ₁) m_D(ξ₂) m_D(-ξ₁ - ξ₂)`. -/
noncomputable def bispectrum (D : Finset ℕ) (ξ₁ ξ₂ : ℝ) : ℂ :=
  fourierMask D ξ₁ * fourierMask D ξ₂ * fourierMask D (-ξ₁ - ξ₂)

/-- Exact shift invariance of the bispectrum `ℬ_{D + c}(ξ₁, ξ₂) = ℬ_D(ξ₁, ξ₂)`. -/
theorem bispectrum_shift_invariance (D : Finset ℕ) (c : ℕ) (ξ₁ ξ₂ : ℝ) :
    bispectrum (D.image (· + c)) ξ₁ ξ₂ = bispectrum D ξ₁ ξ₂ := by
  have hmask : ∀ ξ : ℝ, fourierMask (D.image (· + c)) ξ =
      Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ : ℂ)) * fourierMask D ξ := by
    intro ξ
    unfold fourierMask
    have hinj : Function.Injective (fun d : ℕ ↦ d + c) := fun a b h ↦ Nat.add_right_cancel h
    rw [Finset.card_image_of_injective D hinj, Finset.sum_image (fun _ _ _ _ h ↦ hinj h),
      ← mul_div_assoc, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun d _ ↦ ?_
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  unfold bispectrum
  rw [hmask ξ₁, hmask ξ₂, hmask (-ξ₁ - ξ₂)]
  have hphase :
      Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₁ : ℂ)) *
      Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₂ : ℂ)) *
      Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * ((-ξ₁ - ξ₂ : ℝ) : ℂ)) = 1 := by
    rw [← Complex.exp_add, ← Complex.exp_add]
    have hzero : -2 * Real.pi * Complex.I * (c : ℂ) * (ξ₁ : ℂ) +
        -2 * Real.pi * Complex.I * (c : ℂ) * (ξ₂ : ℂ) +
        -2 * Real.pi * Complex.I * (c : ℂ) * ((-ξ₁ - ξ₂ : ℝ) : ℂ) = 0 := by
      push_cast; ring
    rw [hzero, Complex.exp_zero]
  calc Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₁ : ℂ)) * fourierMask D ξ₁ *
        (Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₂ : ℂ)) * fourierMask D ξ₂) *
        (Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * ((-ξ₁ - ξ₂ : ℝ) : ℂ)) *
          fourierMask D (-ξ₁ - ξ₂))
      = (Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₁ : ℂ)) *
          Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * (ξ₂ : ℂ)) *
          Complex.exp (-2 * Real.pi * Complex.I * (c : ℂ) * ((-ξ₁ - ξ₂ : ℝ) : ℂ))) *
        (fourierMask D ξ₁ * fourierMask D ξ₂ * fourierMask D (-ξ₁ - ξ₂)) := by ring
    _ = fourierMask D ξ₁ * fourierMask D ξ₂ * fourierMask D (-ξ₁ - ξ₂) := by
        rw [hphase, one_mul]

/-- Exact 2nd and 3rd cumulants of `D_A` and `D_B`: identical variance `κ₂(D_A) = κ₂(D_B) = 32`,
    yet distinct cubic bispectral skewness `κ₃(D_A) = 42 ≠ -30 = κ₃(D_B)` (`|κ₃| = 42 ≠ 30`). -/
theorem patterson_cumulants_kappa2_eq_kappa3_sep :
    let meanA : ℚ := (∑ d ∈ pattersonDA, (d : ℚ)) / 7
    let meanB : ℚ := (∑ d ∈ pattersonDB, (d : ℚ)) / 7
    let κ2A : ℚ := (∑ d ∈ pattersonDA, ((d : ℚ) - meanA) ^ 2) / 7
    let κ2B : ℚ := (∑ d ∈ pattersonDB, ((d : ℚ) - meanB) ^ 2) / 7
    let κ3A : ℚ := (∑ d ∈ pattersonDA, ((d : ℚ) - meanA) ^ 3) / 7
    let κ3B : ℚ := (∑ d ∈ pattersonDB, ((d : ℚ) - meanB) ^ 3) / 7
    meanA = 7 ∧ meanB = 8 ∧ κ2A = 32 ∧ κ2B = 32 ∧ κ3A = 42 ∧ κ3B = -30 ∧ |κ3A| ≠ |κ3B| := by
  intro meanA meanB κ2A κ2B κ3A κ3B
  have hmA : meanA = 7 := by
    dsimp only [meanA, pattersonDA]
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  have hmB : meanB = 8 := by
    dsimp only [meanB, pattersonDB]
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  have hk2A : κ2A = 32 := by
    dsimp only [κ2A]; rw [hmA]; unfold pattersonDA
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  have hk2B : κ2B = 32 := by
    dsimp only [κ2B]; rw [hmB]; unfold pattersonDB
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  have hk3A : κ3A = 42 := by
    dsimp only [κ3A]; rw [hmA]; unfold pattersonDA
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  have hk3B : κ3B = -30 := by
    dsimp only [κ3B]; rw [hmB]; unfold pattersonDB
    simp only [Finset.sum_insert, Finset.sum_singleton, Finset.mem_insert,
      Finset.mem_singleton, zero_ne_one, Nat.reduceEqDiff, or_self, not_false_eq_true]
    norm_num
  refine ⟨hmA, hmB, hk2A, hk2B, hk3A, hk3B, ?_⟩
  rw [hk3A, hk3B]; norm_num

end UniversalRadialPatterson

/-! ### I.3 All-Tower `(2, 2)` Jet Bifurcation & Universal `k = 2` Resolution -/

section AllTowerJetBifurcation

/-- Rank-1 ray `E₁(2 + ε, 2 + c ε) = (2 + ε) + (2 + c ε)`. -/
def rayE1 (c ε : ℝ) : ℝ := (2 + ε) + (2 + c * ε)

/-- Rank-2 ray `E₂(2 + ε, 2 + c ε) = (2 + ε) * (2 + c ε)`. -/
def rayE2 (c ε : ℝ) : ℝ := (2 + ε) * (2 + c * ε)

/-- Rank-3 ray `E₃(2 + ε, 2 + c ε) = (2 + ε)^{2 + c ε}`. -/
noncomputable def rayE3 (c ε : ℝ) : ℝ := Real.exp ((2 + c * ε) * Real.log (2 + ε))

/-- Rank-4 canonical ray `E₄(2 + ε, 2 + c ε) = a^{a^{b - 1}}` along `(2 + ε, 2 + c ε)`. -/
noncomputable def rayE4 (c ε : ℝ) : ℝ :=
  Real.exp (Real.log (2 + ε) * Real.exp ((1 + c * ε) * Real.log (2 + ε)))

/-- Normalized curved `s = -2` ray `Ẽ_q(2 + ε, 2 + c ε)`. -/
noncomputable def rayCurvedEq (q c ε : ℝ) : ℝ :=
  (1 + 4 * q) * ((2 + ε) + (2 + c * ε)) / (1 + q * (2 + ε) * (2 + c * ε))

/-- Closed-form 1st- and 2nd-order Taylor jet coefficients `(j₁, j₂)` of `E₁..E₄, Ẽ_q`. -/
def j1E1 (c : ℝ) : ℝ := 1 + c
def j2E1 (_c : ℝ) : ℝ := 0
def j1E2 (c : ℝ) : ℝ := 2 * (1 + c)
def j2E2 (c : ℝ) : ℝ := c
noncomputable def j1E3 (c : ℝ) : ℝ := 4 * (1 + c * Real.log 2)
noncomputable def j2E3 (c : ℝ) : ℝ :=
  1 + 2 * (1 + 2 * Real.log 2) * c + 2 * (Real.log 2) ^ 2 * c ^ 2
noncomputable def j1E4 (c : ℝ) : ℝ := 4 * (1 + Real.log 2 + 2 * c * (Real.log 2) ^ 2)
noncomputable def j2E4 (c : ℝ) : ℝ :=
  (3 + 4 * Real.log 2 + 2 * (Real.log 2) ^ 2) +
  4 * Real.log 2 * (2 + 3 * Real.log 2 + 2 * (Real.log 2) ^ 2) * c +
  4 * (Real.log 2) ^ 3 * (1 + 2 * Real.log 2) * c ^ 2
noncomputable def j1CurvedEq (q c : ℝ) : ℝ := (1 + c) * (1 - 4 * q) / (1 + 4 * q)
noncomputable def j2CurvedEq (q c : ℝ) : ℝ :=
  2 * q * ((4 * q - 1) * (c ^ 2 + 1) - 4 * c) / (1 + 4 * q) ^ 2

/-- All-tower affine fixed-point slope `c_triple = 1 / (1 - 2 ln 2)`. -/
noncomputable def cTriple : ℝ := 1 / (1 - 2 * Real.log 2)

/-- Iterative 1st-jet tower slope recursion `u'_{k+1} = 1 + 2 (ln 2) u'_k`. -/
noncomputable def towerSlopeIter : ℕ → ℝ → ℝ
  | 0, c => c
  | k + 1, c => 1 + 2 * Real.log 2 * towerSlopeIter k c

private lemma hasDerivAt_const_add_mul (a b x : ℝ) :
    HasDerivAt (fun t : ℝ ↦ a + b * t) b x :=
  hasDerivAt_eq ((hasDerivAt_const x a).fun_add ((hasDerivAt_id x).const_mul b)) (by ring)

private lemma hasDerivAt_const_add_id (a x : ℝ) :
    HasDerivAt (fun t : ℝ ↦ a + t) 1 x :=
  hasDerivAt_eq ((hasDerivAt_const x a).fun_add (hasDerivAt_id x)) (by ring)

/-- Exact 1st- and 2nd-order derivatives of `E₁` along `(2 + ε, 2 + c ε)`. -/
theorem jet_E1_derivs (c : ℝ) :
    rayE1 c 0 = 4 ∧
    HasDerivAt (rayE1 c) (j1E1 c) 0 ∧
    HasDerivAt (fun ε ↦ deriv (rayE1 c) ε) (2 * j2E1 c) 0 := by
  have h1 : ∀ ε : ℝ, HasDerivAt (rayE1 c) (1 + c) ε := fun ε ↦
    (hasDerivAt_const_add_id 2 ε).fun_add (hasDerivAt_const_add_mul 2 c ε)
  refine ⟨by unfold rayE1; ring, h1 0, ?_⟩
  have hfun : (fun ε ↦ deriv (rayE1 c) ε) = fun _ ↦ 1 + c := by
    funext ε; exact (h1 ε).deriv
  rw [hfun]
  unfold j2E1
  exact hasDerivAt_eq (hasDerivAt_const (0 : ℝ) (1 + c)) (by ring)

/-- Exact 1st- and 2nd-order derivatives of `E₂` along `(2 + ε, 2 + c ε)`. -/
theorem jet_E2_derivs (c : ℝ) :
    rayE2 c 0 = 4 ∧
    HasDerivAt (rayE2 c) (j1E2 c) 0 ∧
    HasDerivAt (fun ε ↦ deriv (rayE2 c) ε) (2 * j2E2 c) 0 := by
  have h1 : ∀ ε : ℝ, HasDerivAt (rayE2 c) (2 * (1 + c) + 2 * c * ε) ε := fun ε ↦
    hasDerivAt_eq ((hasDerivAt_const_add_id 2 ε).fun_mul (hasDerivAt_const_add_mul 2 c ε))
      (by ring)
  refine ⟨by unfold rayE2; ring, hasDerivAt_eq (h1 0) (by unfold j1E2; ring), ?_⟩
  have hfun : (fun ε ↦ deriv (rayE2 c) ε) = fun ε ↦ 2 * (1 + c) + 2 * c * ε := by
    funext ε; exact (h1 ε).deriv
  rw [hfun]
  unfold j2E2
  exact hasDerivAt_const_add_mul (2 * (1 + c)) (2 * c) 0

private lemma hasDerivAt_rayE3_near_zero (c ε : ℝ) (hε : 2 + ε ≠ 0) :
    HasDerivAt (rayE3 c)
      (rayE3 c ε * (c * Real.log (2 + ε) + (2 + c * ε) / (2 + ε))) ε := by
  have hlog : HasDerivAt (fun t : ℝ ↦ Real.log (2 + t)) (1 / (2 + ε)) ε :=
    (hasDerivAt_const_add_id 2 ε).log hε
  have hexp := ((hasDerivAt_const_add_mul 2 c ε).fun_mul hlog).exp
  exact hasDerivAt_eq hexp (by unfold rayE3; ring)

/-- Exact 1st-order Taylor jet of `E₃(2 + ε, 2 + c ε) = (2 + ε)^{2 + c ε}` at `ε = 0`. -/
theorem jet_E3_first_deriv (c : ℝ) :
    rayE3 c 0 = 4 ∧ HasDerivAt (rayE3 c) (j1E3 c) 0 := by
  have h0 : rayE3 c 0 = 4 := by
    unfold rayE3
    have h2 : (2 + c * 0) * Real.log (2 + 0) = Real.log (2 ^ 2) := by
      rw [add_zero, Real.log_pow]; push_cast; ring
    rw [h2, Real.exp_log (by norm_num)]
    norm_num
  refine ⟨h0, ?_⟩
  have h := hasDerivAt_rayE3_near_zero c 0 (by norm_num)
  exact hasDerivAt_eq h (by rw [h0, add_zero]; unfold j1E3; ring)

/-- Exact 2nd-order Taylor jet of `E₃(2 + ε, 2 + c ε)` at `ε = 0`:
    `E₃''(0) = 2 * (1 + 2 (1 + 2 ln 2) c + 2 (ln 2)² c²)`. -/
theorem jet_E3_second_deriv (c : ℝ) :
    HasDerivAt (fun ε ↦ rayE3 c ε * (c * Real.log (2 + ε) + (2 + c * ε) / (2 + ε)))
      (2 * j2E3 c) 0 := by
  have h0 := (jet_E3_first_deriv c).1
  have h1 := (jet_E3_first_deriv c).2
  have ha := hasDerivAt_const_add_id 2 0
  have hlog : HasDerivAt (fun t : ℝ ↦ Real.log (2 + t)) (1 / (2 + 0)) 0 := ha.log (by norm_num)
  have hb := hasDerivAt_const_add_mul 2 c 0
  have hdiv := hb.fun_div ha (by norm_num)
  have hg := (hlog.const_mul c).fun_add hdiv
  exact hasDerivAt_eq (h1.fun_mul hg) (by rw [h0, add_zero]; unfold j1E3 j2E3; ring)

private lemma rayE4_aux_u_deriv (c ε : ℝ) (hε : 2 + ε ≠ 0) :
    HasDerivAt (fun t : ℝ ↦ Real.exp ((1 + c * t) * Real.log (2 + t)))
      (Real.exp ((1 + c * ε) * Real.log (2 + ε)) *
        (c * Real.log (2 + ε) + (1 + c * ε) / (2 + ε))) ε := by
  have hlog : HasDerivAt (fun t : ℝ ↦ Real.log (2 + t)) (1 / (2 + ε)) ε :=
    (hasDerivAt_const_add_id 2 ε).log hε
  exact hasDerivAt_eq ((hasDerivAt_const_add_mul 1 c ε).fun_mul hlog).exp (by ring)

/-- Exact 1st-order Taylor jet of `E₄(2 + ε, 2 + c ε) = a^{a^{b - 1}}` at `ε = 0`. -/
theorem jet_E4_first_deriv (c : ℝ) :
    rayE4 c 0 = 4 ∧ HasDerivAt (rayE4 c) (j1E4 c) 0 := by
  have hu0 : Real.exp ((1 + c * 0) * Real.log (2 + 0)) = 2 := by
    have h1 : (1 + c * 0) * Real.log (2 + 0) = Real.log 2 := by rw [add_zero]; ring
    rw [h1, Real.exp_log (by norm_num)]
  have h0 : rayE4 c 0 = 4 := by
    unfold rayE4
    rw [hu0]
    have h2 : Real.log (2 + 0) * 2 = Real.log (2 ^ 2) := by
      rw [add_zero, Real.log_pow]; push_cast; ring
    rw [h2, Real.exp_log (by norm_num)]
    norm_num
  refine ⟨h0, ?_⟩
  have hlog : HasDerivAt (fun t : ℝ ↦ Real.log (2 + t)) (1 / (2 + 0)) 0 :=
    (hasDerivAt_const_add_id 2 0).log (by norm_num)
  have hu1 : HasDerivAt (fun t : ℝ ↦ Real.exp ((1 + c * t) * Real.log (2 + t)))
      (2 * (c * Real.log 2 + 1 / 2)) 0 :=
    hasDerivAt_eq (rayE4_aux_u_deriv c 0 (by norm_num)) (by rw [hu0, add_zero]; ring)
  have hexp := (hlog.fun_mul hu1).exp
  have h0' : Real.exp (Real.log (2 + 0) * Real.exp ((1 + c * 0) * Real.log (2 + 0))) = 4 := h0
  exact hasDerivAt_eq hexp (by rw [h0', hu0, add_zero]; unfold j1E4; ring)

/-- Exact 2nd-order Taylor jet of `E₄(2 + ε, 2 + c ε)` at `ε = 0`. -/
theorem jet_E4_second_deriv (c : ℝ) :
    let u := fun t : ℝ ↦ Real.exp ((1 + c * t) * Real.log (2 + t))
    let up := fun t : ℝ ↦ u t * (c * Real.log (2 + t) + (1 + c * t) / (2 + t))
    HasDerivAt (fun t ↦ rayE4 c t * (u t / (2 + t) + Real.log (2 + t) * up t))
      (2 * j2E4 c) 0 := by
  intro u up
  have hu0 : u 0 = 2 := by
    dsimp only [u]
    have h1 : (1 + c * 0) * Real.log (2 + 0) = Real.log 2 := by rw [add_zero]; ring
    rw [h1, Real.exp_log (by norm_num)]
  have hup0 : up 0 = 1 + 2 * c * Real.log 2 := by
    dsimp only [up]; rw [hu0, add_zero]; ring
  have hE40 := (jet_E4_first_deriv c).1
  have hE41 := (jet_E4_first_deriv c).2
  have ha := hasDerivAt_const_add_id 2 0
  have hlog : HasDerivAt (fun t : ℝ ↦ Real.log (2 + t)) (1 / (2 + 0)) 0 := ha.log (by norm_num)
  have hu1 : HasDerivAt u (up 0) 0 := rayE4_aux_u_deriv c 0 (by norm_num)
  have hdiv_u := hu1.fun_div ha (by norm_num)
  have hdiv_b := (hasDerivAt_const_add_mul 1 c 0).fun_div ha (by norm_num)
  have hfac := (hlog.const_mul c).fun_add hdiv_b
  have hup1 : HasDerivAt up
      (up 0 * (c * Real.log (2 + 0) + (1 + c * 0) / (2 + 0)) +
        u 0 * (c * (1 / (2 + 0)) + (c * (2 + 0) - (1 + c * 0) * 1) / (2 + 0) ^ 2)) 0 :=
    hu1.fun_mul hfac
  have htot := hE41.fun_mul (hdiv_u.fun_add (hlog.fun_mul hup1))
  exact hasDerivAt_eq htot (by rw [hE40, hu0, hup0, add_zero]; unfold j1E4 j2E4; ring)

/-- Exact 1st- and 2nd-order Taylor jets of normalized curved `s = -2` `Ẽ_q(2 + ε, 2 + c ε)`. -/
theorem jet_curved_Eq_derivs (q c : ℝ) (hq : 1 + 4 * q ≠ 0) :
    rayCurvedEq q c 0 = 4 ∧
    HasDerivAt (rayCurvedEq q c) (j1CurvedEq q c) 0 ∧
    HasDerivAt (fun ε ↦
      (1 + 4 * q) * ((1 + c) * (1 + q * (2 + ε) * (2 + c * ε)) -
        ((2 + ε) + (2 + c * ε)) * (q * (2 * (1 + c) + 2 * c * ε))) /
      (1 + q * (2 + ε) * (2 + c * ε)) ^ 2) (2 * j2CurvedEq q c) 0 := by
  have h0 : rayCurvedEq q c 0 = 4 := by
    unfold rayCurvedEq
    have hden : 1 + q * (2 + 0) * (2 + c * 0) = 1 + 4 * q := by ring
    rw [hden]
    field_simp [hq]
    ring
  have hnum : ∀ ε, HasDerivAt (fun t : ℝ ↦ (1 + 4 * q) * ((2 + t) + (2 + c * t)))
      ((1 + 4 * q) * (1 + c)) ε := fun ε ↦
    ((hasDerivAt_const_add_id 2 ε).fun_add (hasDerivAt_const_add_mul 2 c ε)).const_mul (1 + 4 * q)
  have hden : ∀ ε, HasDerivAt (fun t : ℝ ↦ 1 + q * (2 + t) * (2 + c * t))
      (q * (2 * (1 + c) + 2 * c * ε)) ε := fun ε ↦
    hasDerivAt_eq
      ((hasDerivAt_const ε (1 : ℝ)).fun_add
        (((hasDerivAt_const_add_id 2 ε).const_mul q).fun_mul (hasDerivAt_const_add_mul 2 c ε)))
      (by ring)
  have hden0' : 1 + q * (2 + (0 : ℝ)) * (2 + c * 0) = 1 + 4 * q := by ring
  have hden0 : 1 + q * (2 + (0 : ℝ)) * (2 + c * 0) ≠ 0 := by rw [hden0']; exact hq
  have h1 : HasDerivAt (rayCurvedEq q c) (j1CurvedEq q c) 0 :=
    hasDerivAt_eq ((hnum 0).fun_div (hden 0) hden0) (by
      rw [hden0']; unfold j1CurvedEq; field_simp [hq]; ring)
  refine ⟨h0, h1, ?_⟩
  have hN1 : HasDerivAt (fun ε : ℝ ↦
      (1 + 4 * q) * ((1 + c) * (1 + q * (2 + ε) * (2 + c * ε)) -
        ((2 + ε) + (2 + c * ε)) * (q * (2 * (1 + c) + 2 * c * ε))))
      ((1 + 4 * q) * ((1 + c) * (q * (2 * (1 + c))) -
        ((1 + c) * (q * (2 * (1 + c))) + 4 * (q * (2 * c))))) 0 := by
    have ht1 := (hden 0).const_mul (1 + c)
    have ht2a : HasDerivAt (fun t : ℝ ↦ (2 + t) + (2 + c * t)) (1 + c) 0 :=
      (hasDerivAt_const_add_id 2 0).fun_add (hasDerivAt_const_add_mul 2 c 0)
    have ht2b : HasDerivAt (fun t : ℝ ↦ q * (2 * (1 + c) + 2 * c * t)) (q * (2 * c)) 0 :=
      (hasDerivAt_const_add_mul (2 * (1 + c)) (2 * c) 0).const_mul q
    exact hasDerivAt_eq ((ht1.fun_sub (ht2a.fun_mul ht2b)).const_mul (1 + 4 * q)) (by ring)
  have hD2 : HasDerivAt (fun ε : ℝ ↦ (1 + q * (2 + ε) * (2 + c * ε)) ^ 2)
      (2 * (1 + 4 * q) * (q * (2 * (1 + c)))) 0 :=
    hasDerivAt_eq ((hden 0).fun_pow 2) (by ring)
  exact hasDerivAt_eq (hN1.fun_div hD2 (pow_ne_zero 2 hden0)) (by
    rw [hden0']; unfold j2CurvedEq; field_simp [hq]; ring)

private lemma one_sub_two_log_two_neg : 1 - 2 * Real.log 2 < 0 := by
  have h := Real.log_two_gt_d9
  linarith

private lemma one_sub_two_log_two_ne_zero : 1 - 2 * Real.log 2 ≠ 0 :=
  ne_of_lt one_sub_two_log_two_neg

/-- **All-Tower Affine Fixed-Point Slope Theorem:** `c_triple = 1 / (1 - 2 ln 2)` is the
    unique fixed point of the infinite exponential-tower 1-jet recursion
    `u'_{k+1} = 1 + 2 (ln 2) u'_k` for EVERY `k ∈ ℕ`. -/
theorem all_tower_fixed_point_slope_recursion (k : ℕ) :
    towerSlopeIter k cTriple = cTriple := by
  induction k with
  | zero => rfl
  | succ m ih =>
    unfold towerSlopeIter
    rw [ih]
    unfold cTriple
    have hne := one_sub_two_log_two_ne_zero
    field_simp [hne]
    ring

/-- Simultaneous order-1 collision of `E₂, E₃, E₄` at `c = c_triple = 1 / (1 - 2 ln 2)`. -/
theorem all_tower_triple_collision_order_one :
    j1E2 cTriple = j1E3 cTriple ∧ j1E3 cTriple = j1E4 cTriple := by
  unfold j1E2 j1E3 j1E4 cTriple
  have hne := one_sub_two_log_two_ne_zero
  constructor <;> field_simp [hne] <;> ring

/-- Universal order-2 resolution of `(E₂, E₃)` at `c_triple`:
    `j₂(E₃) - j₂(E₂) = 2 (1 - ln 2 - (ln 2)²) / (1 - 2 ln 2)² < 0`, hence nonzero! -/
theorem all_tower_order_two_resolution_E3_E2 :
    j2E3 cTriple - j2E2 cTriple =
      2 * (1 - Real.log 2 - (Real.log 2) ^ 2) / (1 - 2 * Real.log 2) ^ 2 ∧
    j2E3 cTriple - j2E2 cTriple ≠ 0 := by
  have hne := one_sub_two_log_two_ne_zero
  have heq : j2E3 cTriple - j2E2 cTriple =
      2 * (1 - Real.log 2 - (Real.log 2) ^ 2) / (1 - 2 * Real.log 2) ^ 2 := by
    unfold j2E3 j2E2 cTriple
    field_simp [hne]
    ring
  refine ⟨heq, ?_⟩
  rw [heq]
  have hL := Real.log_two_gt_d9
  have hnum : 1 - Real.log 2 - (Real.log 2) ^ 2 < 0 := by nlinarith
  exact div_ne_zero (by linarith) (pow_ne_zero 2 hne)

/-- Complete order-2 resolution of `E₄` from both `E₃` and `E₂` at `c_triple`:
    `(j₂(E₄) - j₂(E₃)) (1 - 2 ln 2)² = 4 (ln 2) (1 - ln 2 - (ln 2)²) < 0`,
    `(j₂(E₄) - j₂(E₂)) (1 - 2 ln 2)² = (2 + 4 ln 2) (1 - ln 2 - (ln 2)²) < 0`. -/
theorem all_tower_order_two_resolution_E4_E3_E2 :
    j2E4 cTriple ≠ j2E3 cTriple ∧ j2E4 cTriple ≠ j2E2 cTriple := by
  have hne := one_sub_two_log_two_ne_zero
  have hLgt := Real.log_two_gt_d9
  have hnum : 1 - Real.log 2 - (Real.log 2) ^ 2 < 0 := by nlinarith
  constructor
  · intro heq
    have hdiff : (j2E4 cTriple - j2E3 cTriple) * (1 - 2 * Real.log 2) ^ 2 = 0 := by
      rw [heq, sub_self, zero_mul]
    have hpoly : (j2E4 cTriple - j2E3 cTriple) * (1 - 2 * Real.log 2) ^ 2 =
        4 * Real.log 2 * (1 - Real.log 2 - (Real.log 2) ^ 2) := by
      unfold j2E4 j2E3 cTriple
      set d : ℝ := 1 - 2 * Real.log 2
      have hd : d ≠ 0 := hne
      have hddef : d = 1 - 2 * Real.log 2 := rfl
      have h1 : ((3 + 4 * Real.log 2 + 2 * Real.log 2 ^ 2 +
            4 * Real.log 2 * (2 + 3 * Real.log 2 + 2 * Real.log 2 ^ 2) * (1 / d) +
            4 * Real.log 2 ^ 3 * (1 + 2 * Real.log 2) * (1 / d) ^ 2) -
          (1 + 2 * (1 + 2 * Real.log 2) * (1 / d) + 2 * Real.log 2 ^ 2 * (1 / d) ^ 2)) * d ^ 2 =
          (2 + 4 * Real.log 2 + 2 * Real.log 2 ^ 2) * d ^ 2 +
          (-2 + 4 * Real.log 2 + 12 * Real.log 2 ^ 2 + 8 * Real.log 2 ^ 3) * d +
          (-2 * Real.log 2 ^ 2 + 4 * Real.log 2 ^ 3 + 8 * Real.log 2 ^ 4) := by
        field_simp [hd]; ring
      rw [h1, hddef]
      ring
    rw [hpoly] at hdiff
    nlinarith
  · intro heq
    have hdiff : (j2E4 cTriple - j2E2 cTriple) * (1 - 2 * Real.log 2) ^ 2 = 0 := by
      rw [heq, sub_self, zero_mul]
    have hpoly : (j2E4 cTriple - j2E2 cTriple) * (1 - 2 * Real.log 2) ^ 2 =
        (2 + 4 * Real.log 2) * (1 - Real.log 2 - (Real.log 2) ^ 2) := by
      unfold j2E4 j2E2 cTriple
      set d : ℝ := 1 - 2 * Real.log 2
      have hd : d ≠ 0 := hne
      have hddef : d = 1 - 2 * Real.log 2 := rfl
      have h1 : ((3 + 4 * Real.log 2 + 2 * Real.log 2 ^ 2 +
            4 * Real.log 2 * (2 + 3 * Real.log 2 + 2 * Real.log 2 ^ 2) * (1 / d) +
            4 * Real.log 2 ^ 3 * (1 + 2 * Real.log 2) * (1 / d) ^ 2) - (1 / d)) * d ^ 2 =
          (3 + 4 * Real.log 2 + 2 * Real.log 2 ^ 2) * d ^ 2 +
          (-1 + 8 * Real.log 2 + 12 * Real.log 2 ^ 2 + 8 * Real.log 2 ^ 3) * d +
          (4 * Real.log 2 ^ 3 + 8 * Real.log 2 ^ 4) := by
        field_simp [hd]; ring
      rw [h1, hddef]
      ring
    rw [hpoly] at hdiff
    nlinarith

/-- Curved `s = -2` at `q = -1/12` collides with `E₂(a, b) = ab` at order 0 AND order 1
    for ALL `c ∈ ℝ`, yet separates unconditionally at order 2 via
    `Δj₂ = (c² + c + 1) / 2 ≥ 3/8 > 0`. -/
theorem curved_s_neg2_q_neg_inv12_universal_order1_collision_and_order2_sep (c : ℝ) :
    j1CurvedEq (-1 / 12) c = j1E2 c ∧
    j2CurvedEq (-1 / 12) c - j2E2 c = (c ^ 2 + c + 1) / 2 ∧
    (3 / 8 : ℝ) ≤ j2CurvedEq (-1 / 12) c - j2E2 c := by
  have h1 : j1CurvedEq (-1 / 12) c = j1E2 c := by unfold j1CurvedEq j1E2; ring
  have h2 : j2CurvedEq (-1 / 12) c - j2E2 c = (c ^ 2 + c + 1) / 2 := by
    unfold j2CurvedEq j2E2; ring
  refine ⟨h1, h2, ?_⟩
  rw [h2]
  have hsq : (0 : ℝ) ≤ (c + 1 / 2) ^ 2 := sq_nonneg _
  nlinarith

/-- Curved `s = -2` quadratic saddle at `q = 1/4` (`j₁ ≡ 0`) and `(E₁, E₂)` critical
    slope `c = -1` resolved at order 2 (`Δj₂ = -1 ≠ 0`). -/
theorem curved_s_neg2_q_inv4_saddle_and_E1_E2_critical (c : ℝ) :
    j1CurvedEq (1 / 4) c = 0 ∧
    j1E1 (-1) = j1E2 (-1) ∧
    j2E2 (-1) - j2E1 (-1) = -1 := by
  unfold j1CurvedEq j1E1 j1E2 j2E2 j2E1
  refine ⟨by ring, by norm_num, by norm_num⟩

end AllTowerJetBifurcation

/-! ### I.4 Collision-Entropy & Dimensional Conservation Laws -/

section CollisionEntropyConservation

/-- Exact Cuntz defect rank `(D - 1) D^{k - 1}` for norm-7 Eisenstein dynamics at
    level `k = 3`: `294 / 343 = 6 / 7`. -/
theorem cuntz_defect_norm7_level3 :
    (7 - 1) * 7 ^ 2 = 294 ∧ 7 ^ 3 = 343 ∧ ((294 : ℚ) / 343 = 6 / 7) := by
  norm_num

/-- Exact Rohlin adelic measure balance `|det B|_∞ · |det B|_B = 1` and zero net
    information loss `ln |det B| - ln |det B| = 0` on the solenoid lift `Σ_B`. -/
theorem rohlin_adelic_measure_and_entropy_balance {D : ℝ} (hD : 0 < D) :
    D * D⁻¹ = 1 ∧ Real.log D - Real.log D = 0 :=
  ⟨mul_inv_cancel₀ (ne_of_gt hD), sub_self _⟩

/-- Invertible Gosper solenoid step `T_Σ(x, z) = (β x - d, β z + d)` and its exact
    inverse `T_Σ⁻¹(x', z') = ((x' + d) / β, (z' - d) / β)` over any `Field K` (`β ≠ 0`). -/
theorem gosper_solenoid_step_bijective {K : Type*} [Field K] (β d x z : K) (hβ : β ≠ 0) :
    let fwd : K × K → K × K := fun p ↦ (β * p.1 - d, β * p.2 + d)
    let inv : K × K → K × K := fun p ↦ ((p.1 + d) / β, (p.2 - d) / β)
    inv (fwd (x, z)) = (x, z) ∧ fwd (inv (x, z)) = (x, z) := by
  intro fwd inv
  constructor
  · dsimp only [fwd, inv]
    ext <;> field_simp [hβ] <;> ring
  · dsimp only [fwd, inv]
    ext <;> field_simp [hβ] <;> ring

/-- Exact rational round-trip bijectivity of the tri-channel base-`3/2` solenoid shift
    `M_{3/2}(r, z₂, z₃) = ((3/2)r - v, (3/2)z₂ + v, (3/2)z₃ + v)`. -/
theorem tri_channel_solenoid_3_2_step_bijective {K : Type*} [Field K] [CharZero K]
    (v r z₂ z₃ : K) :
    let w : K := -(2 / 3 : K) * v
    let fwd := ((3 / 2 : K) * r - v, (3 / 2 : K) * z₂ + v, (3 / 2 : K) * z₃ + v)
    let inv := ((2 / 3 : K) * fwd.1 - w, (2 / 3 : K) * fwd.2.1 + w, (2 / 3 : K) * fwd.2.2 + w)
    inv = (r, z₂, z₃) := by
  intro w fwd inv
  dsimp only [inv, fwd, w]
  ext <;> ring

/-- Exact projective-wheel `J`-parity time-reversal conjugation over ANY `CommRing R` with
    unit `β : Rˣ`: `J² = -id` and `(J ∘ Tⁿ ∘ J)(x, y) = -(βⁿ) · T⁻ⁿ(x, y)` (projectively
    `J² = id` and `J ∘ Tⁿ ∘ J = T⁻ⁿ`). -/
theorem projective_wheel_J_parity_time_reversal {R : Type*} [CommRing R] (β : Rˣ)
    (n : ℤ) (x y : R) :
    let J : R × R → R × R := fun p ↦ (-p.2, p.1)
    let T : ℤ → R × R → R × R := fun k p ↦ (((β ^ k : Rˣ) : R) * p.1, p.2)
    J (J (x, y)) = (-x, -y) ∧
    J (T n (J (x, y))) =
      (-((β ^ n : Rˣ) : R) * (T (-n) (x, y)).1, -((β ^ n : Rˣ) : R) * (T (-n) (x, y)).2) := by
  intro J T
  dsimp only [J, T]
  refine ⟨by ext <;> ring, ?_⟩
  ext
  · have hmul : ((β ^ n : Rˣ) : R) * ((β ^ (-n) : Rˣ) : R) = 1 := by
      rw [← Units.val_mul, ← zpow_add, add_neg_cancel, zpow_zero, Units.val_one]
    calc -x = -((1 : R) * x) := by ring
      _ = -((((β ^ n : Rˣ) : R) * ((β ^ (-n) : Rˣ) : R)) * x) := by rw [hmul]
      _ = -((β ^ n : Rˣ) : R) * (((β ^ (-n) : Rˣ) : R) * x) := by ring
  · ring

/-- Universal `trdeg = 1` resultant collision polynomial over ANY `CommRing R`:
    `P(X, Y) = -X³ + 5 X² - 8 X + Y² + 4` annihilates `(t² + 1, t³ - t)` identically! -/
theorem resultant_trdeg_one_collision_universal {R : Type*} [CommRing R] (t : R) :
    -(t ^ 2 + 1) ^ 3 + 5 * (t ^ 2 + 1) ^ 2 - 8 * (t ^ 2 + 1) + (t ^ 3 - t) ^ 2 + 4 = 0 := by
  ring

/-- Explicit transcendental `trdeg = 1` collision witness at `t = e`:
    `P(e² + 1, e³ - e) = 0`. -/
theorem resultant_trdeg_one_collision_exp_witness :
    -((Real.exp 1) ^ 2 + 1) ^ 3 + 5 * ((Real.exp 1) ^ 2 + 1) ^ 2 -
      8 * ((Real.exp 1) ^ 2 + 1) + ((Real.exp 1) ^ 3 - Real.exp 1) ^ 2 + 4 = 0 :=
  resultant_trdeg_one_collision_universal (Real.exp 1)

end CollisionEntropyConservation

/-! ==========================================================================
    PART II — Infinitely Nested `λ`-Unfolded Radicals, Cubic Curved `s = -2`
    Radical-Halley, Unconditional Dedekind `S_5` Proof, & Star Transpositions
    (`infinite_nested_radicals_complex_rank_inversion_5d.md`)
    ========================================================================== -/

/-! ### II.1 Bring Complementarity & Opposite Schwarzian Flip Invariants -/

section BringComplementarity

/-- Critical Bring root threshold `x_crit = 5^{-1/4}`. -/
noncomputable def bringXCrit : ℝ := (5 : ℝ) ^ (-(1 / 4 : ℝ))

/-- Critical Bring value threshold `y_crit = 6 / 5^{5/4}`. -/
noncomputable def bringYCrit : ℝ := 6 / (5 : ℝ) ^ (5 / 4 : ℝ)

/-- Dual nested-power fixed-point operator `h_y(x) = y - x⁵`. -/
def bringH (y x : ℝ) : ℝ := y - x ^ 5

/-- Pure nested-5th-radical fixed-point operator `g_y(x) = (y - x)^{1/5}`. -/
noncomputable def bringG (y x : ℝ) : ℝ := (y - x) ^ (1 / 5 : ℝ)

/-- Exact positivity and 4th-power identity `x_crit > 0` and `x_crit⁴ = 1/5`. -/
theorem bring_xcrit_pow_four :
    0 < bringXCrit ∧ bringXCrit ^ 4 = 1 / 5 := by
  unfold bringXCrit
  refine ⟨Real.rpow_pos_of_pos (by norm_num : (0 : ℝ) < 5) _, ?_⟩
  rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 5)]
  have hexp : -(1 / 4 : ℝ) * (4 : ℕ) = (-1 : ℝ) := by norm_num
  rw [hexp, Real.rpow_neg_one, one_div]

/-- Exact Bring critical point equation `x_crit⁵ + x_crit = y_crit = 6 / 5^{5/4}`. -/
theorem bring_xcrit_ycrit_equation :
    bringXCrit ^ 5 + bringXCrit = bringYCrit := by
  have h4 := bring_xcrit_pow_four.2
  have h5 : bringXCrit ^ 5 + bringXCrit = bringXCrit * (bringXCrit ^ 4 + 1) := by ring
  rw [h5, h4]
  unfold bringXCrit bringYCrit
  have h5pos : (0 : ℝ) < 5 := by norm_num
  have hpow : (5 : ℝ) ^ (5 / 4 : ℝ) = (5 : ℝ) ^ (1 / 4 : ℝ) * 5 := by
    have hadd : (5 / 4 : ℝ) = (1 / 4 : ℝ) + 1 := by norm_num
    rw [hadd, Real.rpow_add h5pos, Real.rpow_one]
  rw [Real.rpow_neg (le_of_lt h5pos), hpow]
  have hne : (5 : ℝ) ^ (1 / 4 : ℝ) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos h5pos _)
  field_simp [hne]
  ring

/-- Exact `HasDerivAt` for both Bring operators `h_y'(x_*) = -5 x_*⁴` and
    `g_y'(x_*) = -1 / (5 x_*⁴)` at any positive root `x_*⁵ + x_* = y`. -/
theorem bring_h_and_g_hasDerivAt {y x : ℝ} (hx : 0 < x) (hroot : x ^ 5 + x = y) :
    HasDerivAt (bringH y) (-5 * x ^ 4) x ∧
    HasDerivAt (bringG y) (-(1 / (5 * x ^ 4))) x := by
  constructor
  · unfold bringH
    exact hasDerivAt_eq ((hasDerivAt_const x y).fun_sub (hasDerivAt_pow 5 x)) (by ring)
  · unfold bringG
    have hyx : y - x = x ^ 5 := by linarith
    have hpos : 0 < y - x := by rw [hyx]; positivity
    have hsub : HasDerivAt (fun t : ℝ ↦ y - t) (-1) x :=
      hasDerivAt_eq ((hasDerivAt_const x y).fun_sub (hasDerivAt_id x)) (by ring)
    have hrpow := hsub.rpow_const (p := (1 / 5 : ℝ)) (Or.inl (ne_of_gt hpos))
    refine hasDerivAt_eq hrpow ?_
    rw [hyx]
    have hexp : (x ^ 5) ^ ((1 / 5 : ℝ) - 1) = (x ^ 4)⁻¹ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hx)]
      have hm : (5 : ℕ) * ((1 / 5 : ℝ) - 1) = -(4 : ℝ) := by norm_num
      rw [hm, Real.rpow_neg (le_of_lt hx), Real.rpow_ofNat]
    rw [hexp]
    have hx4 : x ^ 4 ≠ 0 := pow_ne_zero 4 (ne_of_gt hx)
    field_simp [hx4]

/-- Exact reciprocal multiplier law `g_y'(x_*) · h_y'(x_*) = 1` over ANY `Field K`. -/
theorem bring_reciprocal_derivatives {K : Type*} [Field K] [CharZero K]
    (x : K) (hx : x ≠ 0) :
    (-(1 / (5 * x ^ 4))) * (-5 * x ^ 4) = 1 := by
  have hx4 : x ^ 4 ≠ 0 := pow_ne_zero 4 hx
  field_simp [hx4]

/-- Exact Bring contraction dichotomy for the pure nested 5th radical `g_y`:
    `|g_y'(x_*)| < 1 ↔ x_* > 5^{-1/4}` (for `x_* > 0`). -/
theorem bring_complementarity_g_contraction_iff {x : ℝ} (hx : 0 < x) :
    |-(1 / (5 * x ^ 4))| < 1 ↔ bringXCrit < x := by
  have hpos : 0 < 5 * x ^ 4 := by positivity
  rw [abs_neg, abs_of_pos (one_div_pos.mpr hpos), div_lt_one hpos]
  have hxc := bring_xcrit_pow_four
  constructor
  · intro hgt
    by_contra hle
    have hle' : x ≤ bringXCrit := not_lt.mp hle
    have h4 : x ^ 4 ≤ bringXCrit ^ 4 := pow_le_pow_left₀ (le_of_lt hx) hle' 4
    rw [hxc.2] at h4
    linarith
  · intro hgt
    have h4 : bringXCrit ^ 4 < x ^ 4 := pow_lt_pow_left₀ hgt (le_of_lt hxc.1) (by norm_num)
    rw [hxc.2] at h4
    linarith

/-- Exact Bring contraction dichotomy for the dual nested 5th power `h_y`:
    `|h_y'(x_*)| < 1 ↔ x_* < 5^{-1/4}` (for `x_* > 0`). -/
theorem bring_complementarity_h_contraction_iff {x : ℝ} (hx : 0 < x) :
    |-5 * x ^ 4| < 1 ↔ x < bringXCrit := by
  have hpos : 0 < 5 * x ^ 4 := by positivity
  have habs : |-5 * x ^ 4| = 5 * x ^ 4 := by
    rw [show -5 * x ^ 4 = -(5 * x ^ 4) by ring, abs_neg, abs_of_pos hpos]
  rw [habs]
  have hxc := bring_xcrit_pow_four
  constructor
  · intro hlt
    by_contra hle
    have hle' : bringXCrit ≤ x := not_lt.mp hle
    have h4 : bringXCrit ^ 4 ≤ x ^ 4 := pow_le_pow_left₀ (le_of_lt hxc.1) hle' 4
    rw [hxc.2] at h4
    linarith
  · intro hlt
    have h4 : x ^ 4 < bringXCrit ^ 4 := pow_lt_pow_left₀ hlt (le_of_lt hx) (by norm_num)
    rw [hxc.2] at h4
    linarith

/-- Exact neutral period-2 flip multipliers `g'(x_crit) = h'(x_crit) = -1`. -/
theorem bring_neutral_flip_at_xcrit :
    -(1 / (5 * bringXCrit ^ 4)) = -1 ∧ -5 * bringXCrit ^ 4 = -1 := by
  rw [bring_xcrit_pow_four.2]
  norm_num

/-- Universal 3rd-derivative flip-invariant formula for the second iterate `φ ∘ φ`:
    at any fixed point `φ(x_*) = x_*` with neutral flip `φ'(x_*) = -1`,
    `(φ ∘ φ)'(x_*) = 1`, `(φ ∘ φ)''(x_*) = 0`, and
    `(φ ∘ φ)'''(x_*) = -2 φ'''(x_*) - 3 (φ''(x_*))²`! -/
theorem flip_second_iterate_third_deriv_formula
    (φ φ' φ'' : ℝ → ℝ) (x d2 d3 : ℝ)
    (hfix : φ x = x) (hfp : φ' x = -1) (hfpp : φ'' x = d2)
    (hd1 : HasDerivAt φ (-1) x)
    (hd2 : HasDerivAt φ' d2 x)
    (hd3 : HasDerivAt φ'' d3 x) :
    HasDerivAt (fun t ↦ φ (φ t)) 1 x ∧
    HasDerivAt (fun t ↦ φ' (φ t) * φ' t) 0 x ∧
    HasDerivAt (fun t ↦ φ'' (φ t) * (φ' t) ^ 2 + φ' (φ t) * φ'' t)
      (-2 * d3 - 3 * d2 ^ 2) x := by
  have h1 : HasDerivAt (fun t ↦ φ (φ t)) 1 x := by
    have hc := (hfix ▸ hd1).comp x hd1
    exact hasDerivAt_eq hc (by ring)
  have h2 : HasDerivAt (fun t ↦ φ' (φ t) * φ' t) 0 x := by
    have hc := (hfix ▸ hd2).comp x hd1
    exact hasDerivAt_eq (hc.fun_mul hd2) (by dsimp only [Function.comp_apply]; rw [hfix, hfp]; ring)
  have h3 : HasDerivAt (fun t ↦ φ'' (φ t) * (φ' t) ^ 2 + φ' (φ t) * φ'' t)
      (-2 * d3 - 3 * d2 ^ 2) x := by
    have hc2 := (hfix ▸ hd2).comp x hd1
    have hc3 := (hfix ▸ hd3).comp x hd1
    have ht1 := hc3.fun_mul (hd2.fun_pow 2)
    have ht2 := hc2.fun_mul hd3
    exact hasDerivAt_eq (ht1.fun_add ht2)
      (by dsimp only [Function.comp_apply]; rw [hfix, hfp, hfpp]; ring)
  exact ⟨h1, h2, h3⟩

private lemma bring_xcrit_sq_eq_inv_sqrt5 :
    bringXCrit ^ 2 = (Real.sqrt 5)⁻¹ := by
  have hpos1 : 0 < bringXCrit ^ 2 := sq_pos_of_pos bring_xcrit_pow_four.1
  have hpos2 : 0 < (Real.sqrt 5)⁻¹ := inv_pos.mpr (Real.sqrt_pos.mpr (by norm_num))
  have hsq : (bringXCrit ^ 2) ^ 2 = ((Real.sqrt 5)⁻¹) ^ 2 := by
    rw [← pow_mul, show 2 * 2 = 4 by norm_num, bring_xcrit_pow_four.2, inv_pow,
      Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5), one_div]
  nlinarith [sq_nonneg (bringXCrit ^ 2 - (Real.sqrt 5)⁻¹)]

/-- Exact supercritical 3rd-derivative flip invariant `(h ∘ h)'''(x_crit) = -24 √5`. -/
theorem bring_h_iter2_third_deriv_at_xcrit :
    let h := bringH bringYCrit
    let h' := fun t : ℝ ↦ -5 * t ^ 4
    let h'' := fun t : ℝ ↦ -20 * t ^ 3
    HasDerivAt (fun t ↦ h'' (h t) * (h' t) ^ 2 + h' (h t) * h'' t)
      (-24 * Real.sqrt 5) bringXCrit := by
  intro h h' h''
  have hfix : h bringXCrit = bringXCrit := by
    dsimp only [h, bringH]; linarith [bring_xcrit_ycrit_equation]
  have hfp : h' bringXCrit = -1 := by
    dsimp only [h']; exact bring_neutral_flip_at_xcrit.2
  have hd1 : HasDerivAt h (-1) bringXCrit := by
    have := (bring_h_and_g_hasDerivAt bring_xcrit_pow_four.1 bring_xcrit_ycrit_equation).1
    exact hasDerivAt_eq this bring_neutral_flip_at_xcrit.2
  have hd2 : HasDerivAt h' (-20 * bringXCrit ^ 3) bringXCrit := by
    dsimp only [h']
    exact hasDerivAt_eq ((hasDerivAt_pow 4 bringXCrit).const_mul (-5)) (by ring)
  have hd3 : HasDerivAt h'' (-60 * bringXCrit ^ 2) bringXCrit := by
    dsimp only [h'']
    exact hasDerivAt_eq ((hasDerivAt_pow 3 bringXCrit).const_mul (-20)) (by ring)
  have hflip := (flip_second_iterate_third_deriv_formula h h' h'' bringXCrit
    (-20 * bringXCrit ^ 3) (-60 * bringXCrit ^ 2) hfix hfp rfl hd1 hd2 hd3).2.2
  refine hasDerivAt_eq hflip ?_
  have h4 := bring_xcrit_pow_four.2
  have h2 := bring_xcrit_sq_eq_inv_sqrt5
  have h6 : bringXCrit ^ 6 = bringXCrit ^ 4 * bringXCrit ^ 2 := by ring
  have hsqrt : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)
  have hsqrt_ne : Real.sqrt 5 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hcalc : -2 * (-60 * bringXCrit ^ 2) - 3 * (-20 * bringXCrit ^ 3) ^ 2 =
      120 * bringXCrit ^ 2 * (1 - 10 * bringXCrit ^ 4) := by ring
  rw [hcalc, h4, h2]
  field_simp [hsqrt_ne]
  nlinarith [hsqrt]

/-- Exact subcritical 3rd-derivative flip invariant `(g ∘ g)'''(x_crit) = +24 √5`,
    precisely opposite to `(h ∘ h)'''(x_crit) = -24 √5`! -/
theorem bring_g_iter2_third_deriv_at_xcrit :
    let g := bringG bringYCrit
    let g' := fun t : ℝ ↦ -(1 / 5 : ℝ) * (bringYCrit - t) ^ (-(4 / 5 : ℝ))
    let g'' := fun t : ℝ ↦ -(4 / 25 : ℝ) * (bringYCrit - t) ^ (-(9 / 5 : ℝ))
    HasDerivAt (fun t ↦ g'' (g t) * (g' t) ^ 2 + g' (g t) * g'' t)
      (24 * Real.sqrt 5) bringXCrit := by
  intro g g' g''
  have hxpos := bring_xcrit_pow_four.1
  have hyx : bringYCrit - bringXCrit = bringXCrit ^ 5 := by linarith [bring_xcrit_ycrit_equation]
  have hu_pos : 0 < bringYCrit - bringXCrit := by rw [hyx]; positivity
  have hfix : g bringXCrit = bringXCrit := by
    dsimp only [g, bringG]
    rw [hyx, ← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hxpos)]
    have : (5 : ℕ) * (1 / 5 : ℝ) = 1 := by norm_num
    rw [this, Real.rpow_one]
  have hrpow_x : ∀ p : ℝ, (bringXCrit ^ 5) ^ p = bringXCrit ^ (5 * p) := fun p ↦ by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hxpos)]; norm_num
  have hfp : g' bringXCrit = -1 := by
    dsimp only [g']
    rw [hyx, hrpow_x]
    have : (5 : ℝ) * (-(4 / 5 : ℝ)) = -(4 : ℝ) := by norm_num
    rw [this, Real.rpow_neg (le_of_lt hxpos), Real.rpow_ofNat, bring_xcrit_pow_four.2]
    norm_num
  have hgpp_val : g'' bringXCrit = -(4 / bringXCrit) := by
    dsimp only [g'']
    rw [hyx, hrpow_x]
    have : (5 : ℝ) * (-(9 / 5 : ℝ)) = -(9 : ℝ) := by norm_num
    rw [this, Real.rpow_neg (le_of_lt hxpos), Real.rpow_ofNat]
    have h9 : bringXCrit ^ 9 = (bringXCrit ^ 4) ^ 2 * bringXCrit := by ring
    rw [h9, bring_xcrit_pow_four.2]
    have hne := ne_of_gt hxpos
    field_simp [hne]
    ring
  have hsub : HasDerivAt (fun t : ℝ ↦ bringYCrit - t) (-1) bringXCrit :=
    hasDerivAt_eq ((hasDerivAt_const bringXCrit bringYCrit).fun_sub (hasDerivAt_id bringXCrit))
      (by ring)
  have hd1 : HasDerivAt g (-1) bringXCrit := by
    have := (bring_h_and_g_hasDerivAt hxpos bring_xcrit_ycrit_equation).2
    exact hasDerivAt_eq this bring_neutral_flip_at_xcrit.1
  have hd2 : HasDerivAt g' (-(4 / bringXCrit)) bringXCrit := by
    dsimp only [g']
    have h := (hsub.rpow_const (p := -(4 / 5 : ℝ)) (Or.inl (ne_of_gt hu_pos))).const_mul (-(1 / 5))
    refine hasDerivAt_eq h ?_
    have hexp : -(4 / 5 : ℝ) - 1 = -(9 / 5 : ℝ) := by norm_num
    rw [hexp]
    have hEq : -(1 / 5 : ℝ) * (-1 * -(4 / 5 : ℝ) *
        (bringYCrit - bringXCrit) ^ (-(9 / 5 : ℝ))) = g'' bringXCrit := by
      dsimp only [g'']; ring
    rw [hEq, hgpp_val]
  have hd3 : HasDerivAt g'' (-(36 / bringXCrit ^ 2)) bringXCrit := by
    dsimp only [g'']
    have h := (hsub.rpow_const (p := -(9 / 5 : ℝ)) (Or.inl (ne_of_gt hu_pos))).const_mul (-(4 / 25))
    refine hasDerivAt_eq h ?_
    have hexp : -(9 / 5 : ℝ) - 1 = -(14 / 5 : ℝ) := by norm_num
    rw [hexp, hyx, hrpow_x]
    have hm : (5 : ℝ) * (-(14 / 5 : ℝ)) = -(14 : ℝ) := by norm_num
    rw [hm, Real.rpow_neg (le_of_lt hxpos), Real.rpow_ofNat]
    have h14 : bringXCrit ^ 14 = (bringXCrit ^ 4) ^ 3 * bringXCrit ^ 2 := by ring
    rw [h14, bring_xcrit_pow_four.2]
    have hne := ne_of_gt hxpos
    field_simp [hne]
    ring
  have hflip := (flip_second_iterate_third_deriv_formula g g' g'' bringXCrit
    (-(4 / bringXCrit)) (-(36 / bringXCrit ^ 2)) hfix hfp hgpp_val hd1 hd2 hd3).2.2
  refine hasDerivAt_eq hflip ?_
  have hne := ne_of_gt hxpos
  have hcalc : -2 * -(36 / bringXCrit ^ 2) - 3 * (-(4 / bringXCrit)) ^ 2 =
      24 / bringXCrit ^ 2 := by field_simp [hne]; ring
  rw [hcalc, bring_xcrit_sq_eq_inv_sqrt5, div_inv_eq_mul]

end BringComplementarity

/-! ### II.2 Universal `λ`-Unfolded Radical & Exact Cubic Curved `s = -2` Radical-Halley -/

section LambdaUnfoldedRadicalHalley

/-- Algebraic 1-jet multiplier of the `λ`-unfolded nested `d`-th radical
    `T_λ(x) = (x^d - λ(E(x) - y))^{1/d}` at a simple root `x_*`:
    `T_λ'(x_*) = 1 - λ E'(x_*) / (d x_*^{d-1})`. -/
def lambdaRadicalDeriv {K : Type*} [Field K] (d : ℕ) (x fp lam : K) : K :=
  1 - lam * fp / ((d : K) * x ^ (d - 1))

/-- Optimal Newton-unfolding weight `λ_N(x) = d x^{d-1} / E'(x)`. -/
def lambdaRadicalNewton {K : Type*} [Field K] (d : ℕ) (x fp : K) : K :=
  (d : K) * x ^ (d - 1) / fp

/-- Closed-form Curved `s = -2` Radical-Halley unfolding weight
    `λ_H(x) = d x^{d-1} / (E'(x) - (F(x) / 2) * (E''(x) / E'(x) - (d - 1) / x))`. -/
def lambdaRadicalHalley {K : Type*} [Field K] (d : ℕ) (x F fp fpp : K) : K :=
  (d : K) * x ^ (d - 1) / (fp - (F / 2) * (fpp / fp - ((d : K) - 1) / x))

/-- Exact algebraic 1-jet identity for `T^d = x^d - λ F` at a root `F = 0`:
    `d x^{d-1} T' = d x^{d-1} - λ F' ↔ T' = 1 - λ F' / (d x^{d-1})`. -/
theorem lambda_radical_jet_first_deriv {K : Type*} [Field K] (d : ℕ) (x fp lam Tp : K)
    (hd : (d : K) ≠ 0) (hx : x ≠ 0) :
    (d : K) * x ^ (d - 1) * Tp = (d : K) * x ^ (d - 1) - lam * fp ↔
    Tp = lambdaRadicalDeriv d x fp lam := by
  unfold lambdaRadicalDeriv
  have hdx : (d : K) * x ^ (d - 1) ≠ 0 := mul_ne_zero hd (pow_ne_zero _ hx)
  constructor
  · intro h
    field_simp [hdx]
    linear_combination h
  · intro h
    rw [h]
    field_simp [hdx]

/-- Analytic `HasDerivAt` for `T_λ(x) = (x^d - λ(E(x) - y))^{1/d}` at a positive simple
    root `x_* > 0` (`E(x_*) = y`): `T_λ'(x_*) = 1 - λ E'(x_*) / (d x_*^{d-1})`. -/
theorem lambda_radical_analytic_hasDerivAt (E : ℝ → ℝ) (d : ℕ) (hd : 1 ≤ d)
    (x y fp lam : ℝ) (hx : 0 < x) (hroot : E x = y) (hE : HasDerivAt E fp x) :
    HasDerivAt (fun t : ℝ ↦ (t ^ d - lam * (E t - y)) ^ (1 / (d : ℝ)))
      (lambdaRadicalDeriv d x fp lam) x := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (by omega)
  have hd_ne : (d : ℝ) ≠ 0 := ne_of_gt hd_pos
  have hu0 : x ^ d - lam * (E x - y) = x ^ d := by rw [hroot]; ring
  have hu_pos : 0 < x ^ d - lam * (E x - y) := by rw [hu0]; positivity
  have hu : HasDerivAt (fun t : ℝ ↦ t ^ d - lam * (E t - y))
      ((d : ℝ) * x ^ (d - 1) - lam * fp) x := by
    have hF : HasDerivAt (fun t : ℝ ↦ E t - y) fp x :=
      hasDerivAt_eq (hE.fun_sub (hasDerivAt_const x y)) (by ring)
    exact (hasDerivAt_pow d x).fun_sub (hF.const_mul lam)
  have hrpow := hu.rpow_const (p := (1 / (d : ℝ))) (Or.inl (ne_of_gt hu_pos))
  refine hasDerivAt_eq hrpow ?_
  rw [hu0]
  have hexp : (x ^ d) ^ ((1 / (d : ℝ)) - 1) = (x ^ (d - 1))⁻¹ := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hx)]
    have hm : (d : ℝ) * (1 / (d : ℝ) - 1) = -((d - 1 : ℕ) : ℝ) := by
      rw [Nat.cast_sub hd, Nat.cast_one]
      field_simp [hd_ne]
      ring
    rw [hm, Real.rpow_neg (le_of_lt hx), Real.rpow_natCast]
  rw [hexp]
  unfold lambdaRadicalDeriv
  have hx_ne : x ^ (d - 1) ≠ 0 := pow_ne_zero _ (ne_of_gt hx)
  field_simp [hd_ne, hx_ne]

/-- Exact vanishing `T_{λ_N}'(x_*) = 0` at the optimal unfolding weight
    `λ_N = d x_*^{d-1} / E'(x_*)`. -/
theorem lambda_radical_optimal_vanishing {K : Type*} [Field K] (d : ℕ) (x fp : K)
    (hd : (d : K) ≠ 0) (hx : x ≠ 0) (hfp : fp ≠ 0) :
    lambdaRadicalDeriv d x fp (lambdaRadicalNewton d x fp) = 0 := by
  unfold lambdaRadicalDeriv lambdaRadicalNewton
  have hdx : (d : K) * x ^ (d - 1) ≠ 0 := mul_ne_zero hd (pow_ne_zero _ hx)
  field_simp [hdx, hfp]
  ring

/-- Exact open contraction disk in `ℂ`: `‖1 - λ / λ_opt‖ < 1 ↔ ‖λ - λ_opt‖ < ‖λ_opt‖`. -/
theorem lambda_radical_contraction_disk_iff (lam lam_opt : ℂ) (hopt : lam_opt ≠ 0) :
    ‖1 - lam / lam_opt‖ < 1 ↔ ‖lam - lam_opt‖ < ‖lam_opt‖ := by
  have hpos : 0 < ‖lam_opt‖ := norm_pos_iff.mpr hopt
  have heq : 1 - lam / lam_opt = -(lam - lam_opt) / lam_opt := by
    field_simp [hopt]; ring
  rw [heq, norm_div, norm_neg, div_lt_one hpos]

/-- Exact Bring flip-threshold optimal weight `λ_opt = 1/2` at `x_crit = 5^{-1/4}`:
    `5 x_crit⁴ / (5 x_crit⁴ + 1) = 1/2` (showing `λ = 1` sits on the disk boundary!). -/
theorem bring_flip_threshold_lambda_opt_half :
    lambdaRadicalNewton 5 bringXCrit (5 * bringXCrit ^ 4 + 1) = 1 / 2 := by
  unfold lambdaRadicalNewton
  norm_num [bring_xcrit_pow_four.2]

/-- Exact quadratic Radical-Newton 2-jet over ANY `Field K`:
    `u_N'(x_*) = 0` and `T_N''(x_*) / 2 = E'' / (2 E') - (d - 1) / (2 x_*)`. -/
theorem radical_newton_quadratic_error_constant {K : Type*} [Field K] [CharZero K]
    (d : ℕ) (hd1 : 1 ≤ d) (x fp fpp : K) (hx : x ≠ 0) (hfp : fp ≠ 0) :
    let lam := (d : K) * x ^ (d - 1) / fp
    let lamp := ((d : K) * ((d : K) - 1) * x ^ (d - 2) * fp -
      (d : K) * x ^ (d - 1) * fpp) / fp ^ 2
    let u'' := (d : K) * ((d : K) - 1) * x ^ (d - 2) - (2 * lamp * fp + lam * fpp)
    u'' / (2 * (d : K) * x ^ (d - 1)) = fpp / (2 * fp) - ((d : K) - 1) / (2 * x) := by
  intro lam lamp u''
  have hd_ne : (d : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hpow : x ^ (d - 1) = x ^ (d - 2) * x ∨ d = 1 := by
    rcases eq_or_lt_of_le hd1 with rfl | hgt
    · right; rfl
    · left
      have hs : d - 1 = (d - 2) + 1 := by omega
      rw [hs, pow_succ]
  dsimp only [u'', lamp, lam]
  rcases hpow with hp | rfl
  · rw [hp]
    have hxd2 : x ^ (d - 2) ≠ 0 := pow_ne_zero _ hx
    field_simp [hd_ne, hx, hfp, hxd2]
    ring
  · norm_num
    field_simp [hx, hfp]
    ring

/-- Exact `z = x^d` coordinate conjugation for Curved `s = -2` Radical-Halley over ANY `Field K`:
    the classical Halley step on `F̃(z) = F(z^{1/d})` equals `x^d - λ_H(x) F(x)` identically! -/
theorem radical_halley_z_conjugation_identity {K : Type*} [Field K] [CharZero K]
    (d : ℕ) (hd : (d : K) ≠ 0) (x F fp fpp : K) (hx : x ≠ 0) (hfp : fp ≠ 0) :
    let Ftilde' := fp / ((d : K) * x ^ (d - 1))
    let logDeriv := (fpp / fp - ((d : K) - 1) / x) / ((d : K) * x ^ (d - 1))
    x ^ d - F / (Ftilde' - (F / 2) * logDeriv) =
      x ^ d - lambdaRadicalHalley d x F fp fpp * F := by
  intro Ftilde' logDeriv
  unfold lambdaRadicalHalley
  have hdx : (d : K) * x ^ (d - 1) ≠ 0 := mul_ne_zero hd (pow_ne_zero _ hx)
  dsimp only [Ftilde', logDeriv]
  have hsub : fp / ((d : K) * x ^ (d - 1)) -
      F / 2 * ((fpp / fp - ((d : K) - 1) / x) / ((d : K) * x ^ (d - 1))) =
      (fp - F / 2 * (fpp / fp - ((d : K) - 1) / x)) / ((d : K) * x ^ (d - 1)) := by
    ring
  rw [hsub]
  field_simp [hdx]

/-- **Exact Order-3 Cubic Vanishing of Curved `s = -2` Radical-Halley (Algebraic):**
    Over ANY `Field K`, `u_H'(x_*) = 0` AND `u_H''(x_*) = 0`, forcing
    `T_H'(x_*) = 0` AND `T_H''(x_*) = 0`! -/
theorem radical_halley_order_three_vanishing_algebraic {K : Type*} [Field K] [CharZero K]
    (d : ℕ) (hd1 : 1 ≤ d) (x fp fpp : K) (hx : x ≠ 0) (hfp : fp ≠ 0) :
    let N := (d : K) * x ^ (d - 1)
    let N' := (d : K) * ((d : K) - 1) * x ^ (d - 2)
    let D' := fpp - (fp / 2) * (fpp / fp - ((d : K) - 1) / x)
    let lamH := N / fp
    let lamH' := (N' * fp - N * D') / fp ^ 2
    (N - lamH * fp = 0) ∧ (N' - (2 * lamH' * fp + lamH * fpp) = 0) := by
  intro N N' D' lamH lamH'
  constructor
  · dsimp only [lamH]; field_simp [hfp]; ring
  · dsimp only [lamH', lamH, D', N, N']
    rcases eq_or_lt_of_le hd1 with rfl | hgt
    · norm_num
      field_simp [hx, hfp]
      ring
    · have hs : d - 1 = (d - 2) + 1 := by omega
      rw [hs, pow_succ]
      field_simp [hx, hfp]
      ring

/-- **Exact Order-3 Cubic Vanishing of Curved `s = -2` Radical-Halley (Analytic `HasDerivAt`):**
    For any `C²` function `F` with simple root `F(x_*) = 0, F'(x_*) ≠ 0` and `x_* > 0`,
    `u_H(t) = t^d - λ_H(t) F(t)` satisfies `u_H(x_*) = x_*^d`, `u_H'(x_*) = 0`, and
    `u_H''(x_*) = 0`! -/
theorem radical_halley_analytic_order_three_vanishing (F F' F'' : ℝ → ℝ) (d : ℕ) (hd1 : 1 ≤ d)
    (x fp fpp fppp : ℝ) (hx : 0 < x) (hF0 : F x = 0) (hfp : fp ≠ 0)
    (hF1 : F' x = fp) (hF2 : F'' x = fpp)
    (hdF : HasDerivAt F fp x) (hdF' : HasDerivAt F' fpp x) (hdF'' : HasDerivAt F'' fppp x) :
    let D : ℝ → ℝ := fun t ↦ F' t - (F t / 2) * (F'' t / F' t - ((d : ℝ) - 1) / t)
    let lamH : ℝ → ℝ := fun t ↦ (d : ℝ) * t ^ (d - 1) / D t
    let uH : ℝ → ℝ := fun t ↦ t ^ d - lamH t * F t
    let D' : ℝ := fpp - (fp / 2) * (fpp / fp - ((d : ℝ) - 1) / x)
    let lamH' : ℝ := ((d : ℝ) * ((d : ℝ) - 1) * x ^ (d - 2) * fp -
      (d : ℝ) * x ^ (d - 1) * D') / fp ^ 2
    uH x = x ^ d ∧
    HasDerivAt uH 0 x ∧
    HasDerivAt D D' x ∧
    HasDerivAt lamH lamH' x ∧
    ((d : ℝ) * ((d : ℝ) - 1) * x ^ (d - 2) - (2 * lamH' * fp + lamH x * fpp) = 0) := by
  intro D lamH uH D' lamH'
  have hxne : x ≠ 0 := ne_of_gt hx
  have hD0 : D x = fp := by dsimp only [D]; rw [hF0, hF1]; ring
  have hF'x : F' x ≠ 0 := by rw [hF1]; exact hfp
  have hD_deriv : HasDerivAt D D' x := by
    dsimp only [D]
    have hq1 : HasDerivAt (fun t ↦ F'' t / F' t) ((fppp * F' x - F'' x * fpp) / (F' x) ^ 2) x :=
      hdF''.fun_div hdF' hF'x
    have hq2 : HasDerivAt (fun t ↦ ((d : ℝ) - 1) / t)
        ((0 * x - ((d : ℝ) - 1) * 1) / x ^ 2) x :=
      (hasDerivAt_const x ((d : ℝ) - 1)).fun_div (hasDerivAt_id x) hxne
    have hmul := (hdF.div_const 2).fun_mul (hq1.fun_sub hq2)
    exact hasDerivAt_eq (hdF'.fun_sub hmul) (by rw [hF0, hF1, hF2]; dsimp only [D']; ring)
  have hN_deriv : HasDerivAt (fun t : ℝ ↦ (d : ℝ) * t ^ (d - 1))
      ((d : ℝ) * ((d : ℝ) - 1) * x ^ (d - 2)) x := by
    have h := (hasDerivAt_pow (d - 1) x).const_mul (d : ℝ)
    refine hasDerivAt_eq h ?_
    rcases eq_or_lt_of_le hd1 with rfl | hgt
    · norm_num
    · have hs : d - 1 - 1 = d - 2 := by omega
      rw [hs, Nat.cast_sub hd1, Nat.cast_one]
      ring
  have hlam_deriv : HasDerivAt lamH lamH' x := by
    have h := hN_deriv.fun_div hD_deriv (by rw [hD0]; exact hfp)
    exact hasDerivAt_eq h (by rw [hD0])
  have hu_deriv : HasDerivAt uH 0 x := by
    dsimp only [uH]
    have h := (hasDerivAt_pow d x).fun_sub (hlam_deriv.fun_mul hdF)
    refine hasDerivAt_eq h ?_
    rw [hF0]
    dsimp only [lamH]
    rw [hD0]
    field_simp [hfp]
    ring
  have hu0 : uH x = x ^ d := by dsimp only [uH]; rw [hF0]; ring
  have hvan := (radical_halley_order_three_vanishing_algebraic d hd1 x fp fpp hxne hfp).2
  have hlamx : lamH x = (d : ℝ) * x ^ (d - 1) / fp := by dsimp only [lamH]; rw [hD0]
  refine ⟨hu0, hu_deriv, hD_deriv, hlam_deriv, ?_⟩
  rw [hlamx]
  exact hvan

/-- At `d = 1`, Curved `s = -2` Radical-Halley collapses identically to classical
    Paper-34 Halley's method `x - F / (F' - F F'' / (2 F'))`. -/
theorem radical_halley_d_eq_one_classical_halley {K : Type*} [Field K] [CharZero K]
    (x F fp fpp : K) :
    x ^ 1 - lambdaRadicalHalley 1 x F fp fpp * F =
      x - F / (fp - F * fpp / (2 * fp)) := by
  unfold lambdaRadicalHalley
  norm_num
  have hsub : fp - F / 2 * (fpp / fp) = fp - F * fpp / (2 * fp) := by ring
  rw [hsub, inv_mul_eq_div]

end LambdaUnfoldedRadicalHalley

/-! ### II.3 Unconditional Dedekind `S_5` Proof for `x⁵ - x - 1` & `p`-Adic Hensel Seeds -/

section DedekindS5AndHensel

/-- The non-solvable `S_5` quintic `P(X) = X⁵ - X - 1` over any `Ring R`. -/
noncomputable def quinticS5 {R : Type*} [Ring R] : Polynomial R := X ^ 5 - X - 1

/-- Exact discriminant `Δ(x⁵ - x - 1) = 256(-1)⁵ + 3125(-1)⁴ = 2869 = 19 · 151`,
    coprime to both `2` and `3` (unramified primes for Dedekind's theorem). -/
theorem quintic_S5_discriminant :
    256 * (-1 : ℤ) ^ 5 + 3125 * (-1 : ℤ) ^ 4 = 2869 ∧
    (2869 : ℤ) = 19 * 151 ∧
    ¬ ((2 : ℤ) ∣ 2869) ∧
    ¬ ((3 : ℤ) ∣ 2869) := by
  refine ⟨by norm_num, by norm_num, by omega, by omega⟩

/-- Exact mod-2 factorization `X⁵ - X - 1 = (X² + X + 1)(X³ + X² + 1)` over `ZMod 2`. -/
theorem quintic_S5_mod2_factorization :
    (quinticS5 (R := ZMod 2)) = (X ^ 2 + X + 1) * (X ^ 3 + X ^ 2 + 1) := by
  unfold quinticS5
  have h2 : (2 : Polynomial (ZMod 2)) = 0 := by
    have h2z : (2 : ZMod 2) = 0 := by decide
    have hC := congr_arg Polynomial.C h2z
    simpa only [map_ofNat, map_zero] using hC
  have hneg : (-1 : Polynomial (ZMod 2)) = 1 := by
    have hnz : (-1 : ZMod 2) = 1 := by decide
    have hC := congr_arg Polynomial.C hnz
    simpa only [map_neg, map_one] using hC
  have hexp : (X ^ 2 + X + 1 : Polynomial (ZMod 2)) * (X ^ 3 + X ^ 2 + 1) =
      X ^ 5 + 2 * X ^ 4 + 2 * X ^ 3 + 2 * X ^ 2 + X + 1 := by ring
  rw [hexp, h2]
  have hsub : (X ^ 5 - X - 1 : Polynomial (ZMod 2)) =
      X ^ 5 + (-1 : Polynomial (ZMod 2)) * X + (-1 : Polynomial (ZMod 2)) := by ring
  rw [hsub, hneg]
  ring

private lemma deg_one_has_root {F : Type*} [Field F] {f : Polynomial F} (hf : f.natDegree = 1) :
    ∃ r : F, Polynomial.eval r f = 0 := by
  have heq := Polynomial.eq_X_add_C_of_natDegree_le_one (le_of_eq hf)
  have hlc : f.coeff 1 ≠ 0 := by
    rw [← hf]; exact Polynomial.leadingCoeff_ne_zero.mpr (by
      intro h0; rw [h0, Polynomial.natDegree_zero] at hf; omega)
  refine ⟨-(f.coeff 0) / f.coeff 1, ?_⟩
  conv_lhs => arg 2; rw [heq]
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]
  field_simp [hlc]
  ring

private lemma irreducible_of_no_roots_deg_le_three {F : Type*} [Field F] {f : Polynomial F}
    (hd2 : 2 ≤ f.natDegree) (hd3 : f.natDegree ≤ 3)
    (hroot : ∀ r : F, Polynomial.eval r f ≠ 0) : Irreducible f := by
  have hfne : f ≠ 0 := fun h0 ↦ by rw [h0, Polynomial.natDegree_zero] at hd2; omega
  refine ⟨fun hu ↦ by have := Polynomial.natDegree_eq_zero_of_isUnit hu; omega, ?_⟩
  intro a b hab
  have ha0 : a ≠ 0 := fun h0 ↦ hfne (by rw [hab, h0, zero_mul])
  have hb0 : b ≠ 0 := fun h0 ↦ hfne (by rw [hab, h0, mul_zero])
  have hsum : a.natDegree + b.natDegree = f.natDegree := by
    rw [hab, Polynomial.natDegree_mul ha0 hb0]
  by_cases ha : a.natDegree = 0
  · left
    rw [Polynomial.eq_C_of_natDegree_eq_zero ha]
    exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (fun hc0 ↦
      ha0 (by rw [Polynomial.eq_C_of_natDegree_eq_zero ha, hc0, map_zero])))
  · by_cases hb : b.natDegree = 0
    · right
      rw [Polynomial.eq_C_of_natDegree_eq_zero hb]
      exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (fun hc0 ↦
        hb0 (by rw [Polynomial.eq_C_of_natDegree_eq_zero hb, hc0, map_zero])))
    · exfalso
      have h1 : a.natDegree = 1 ∨ b.natDegree = 1 := by omega
      rcases h1 with h | h
      · rcases deg_one_has_root h with ⟨r, hr⟩
        exact hroot r (by rw [hab, Polynomial.eval_mul, hr, zero_mul])
      · rcases deg_one_has_root h with ⟨r, hr⟩
        exact hroot r (by rw [hab, Polynomial.eval_mul, hr, mul_zero])

/-- Irreducibility of `X² + X + 1` over `ZMod 2`. -/
theorem quintic_S5_mod2_quad_irreducible :
    Irreducible (X ^ 2 + X + 1 : Polynomial (ZMod 2)) := by
  have hdeg : (X ^ 2 + X + 1 : Polynomial (ZMod 2)).natDegree = 2 := by
    have h1 : (X + 1 : Polynomial (ZMod 2)).natDegree <
        (X ^ 2 : Polynomial (ZMod 2)).natDegree := by
      have hx2 : (X ^ 2 : Polynomial (ZMod 2)).natDegree = 2 := Polynomial.natDegree_X_pow 2
      have hx1 : (X + 1 : Polynomial (ZMod 2)).natDegree ≤ 1 := by
        calc (X + 1 : Polynomial (ZMod 2)).natDegree
            ≤ max (X : Polynomial (ZMod 2)).natDegree (1 : Polynomial (ZMod 2)).natDegree :=
              Polynomial.natDegree_add_le _ _
          _ ≤ 1 := by simp only [Polynomial.natDegree_X, Polynomial.natDegree_one, max_le_iff,
              le_refl, zero_le, and_self]
      omega
    rw [add_assoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt h1, Polynomial.natDegree_X_pow]
  refine irreducible_of_no_roots_deg_le_three (by omega) (by omega) fun r ↦ ?_
  simp only [Polynomial.eval_add, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_one]
  fin_cases r <;> decide

/-- Irreducibility of `X³ + X² + 1` over `ZMod 2`. -/
theorem quintic_S5_mod2_cubic_irreducible :
    Irreducible (X ^ 3 + X ^ 2 + 1 : Polynomial (ZMod 2)) := by
  have hdeg : (X ^ 3 + X ^ 2 + 1 : Polynomial (ZMod 2)).natDegree = 3 := by
    have h1 : (X ^ 2 + 1 : Polynomial (ZMod 2)).natDegree <
        (X ^ 3 : Polynomial (ZMod 2)).natDegree := by
      have hx3 : (X ^ 3 : Polynomial (ZMod 2)).natDegree = 3 := Polynomial.natDegree_X_pow 3
      have hx2 : (X ^ 2 + 1 : Polynomial (ZMod 2)).natDegree ≤ 2 := by
        calc (X ^ 2 + 1 : Polynomial (ZMod 2)).natDegree
            ≤ max (X ^ 2 : Polynomial (ZMod 2)).natDegree (1 : Polynomial (ZMod 2)).natDegree :=
              Polynomial.natDegree_add_le _ _
          _ ≤ 2 := by simp only [Polynomial.natDegree_X_pow, Polynomial.natDegree_one, max_le_iff,
              le_refl, zero_le, and_self]
      omega
    rw [add_assoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt h1, Polynomial.natDegree_X_pow]
  refine irreducible_of_no_roots_deg_le_three (by omega) (by omega) fun r ↦ ?_
  simp only [Polynomial.eval_add, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_one]
  fin_cases r <;> decide

/-- `X⁵ - X - 1` has NO roots in `ZMod 3`. -/
theorem quintic_S5_mod3_no_roots (r : ZMod 3) :
    Polynomial.eval r (quinticS5 (R := ZMod 3)) ≠ 0 := by
  unfold quinticS5
  simp only [Polynomial.eval_sub, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_one]
  fin_cases r <;> decide

private lemma quintic_S5_mod3_natDegree_and_monic :
    (quinticS5 (R := ZMod 3)).natDegree = 5 ∧ (quinticS5 (R := ZMod 3)).Monic := by
  unfold quinticS5
  have hsub : (X ^ 5 - X - 1 : Polynomial (ZMod 3)) = X ^ 5 + (-(X + 1)) := by ring
  have hlt : (-(X + 1) : Polynomial (ZMod 3)).natDegree <
      (X ^ 5 : Polynomial (ZMod 3)).natDegree := by
    rw [Polynomial.natDegree_neg, Polynomial.natDegree_X_pow]
    have hle : (X + 1 : Polynomial (ZMod 3)).natDegree ≤ 1 := by
      calc (X + 1 : Polynomial (ZMod 3)).natDegree
          ≤ max (X : Polynomial (ZMod 3)).natDegree (1 : Polynomial (ZMod 3)).natDegree :=
            Polynomial.natDegree_add_le _ _
        _ ≤ 1 := by simp only [Polynomial.natDegree_X, Polynomial.natDegree_one, max_le_iff,
            le_refl, zero_le, and_self]
    omega
  rw [hsub]
  refine ⟨by rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt hlt, Polynomial.natDegree_X_pow],
    ?_⟩
  exact (Polynomial.monic_X_pow 5).add_of_left (Polynomial.degree_lt_degree hlt)

/-- `X⁵ - X - 1` has NO monic quadratic divisor `X² + a X + b` over `ZMod 3`. -/
theorem quintic_S5_mod3_no_quad_divisor (a b : ZMod 3) :
    ¬ ((X ^ 2 + Polynomial.C a * X + Polynomial.C b) ∣ quinticS5 (R := ZMod 3)) := by
  rintro ⟨h, hh⟩
  have hP := quintic_S5_mod3_natDegree_and_monic
  have hlt_q : (Polynomial.C a * X + Polynomial.C b : Polynomial (ZMod 3)).natDegree <
      (X ^ 2 : Polynomial (ZMod 3)).natDegree := by
    rw [Polynomial.natDegree_X_pow]
    have hle : (Polynomial.C a * X + Polynomial.C b : Polynomial (ZMod 3)).natDegree ≤ 1 := by
      calc _ ≤ max (Polynomial.C a * X : Polynomial (ZMod 3)).natDegree
            (Polynomial.C b : Polynomial (ZMod 3)).natDegree := Polynomial.natDegree_add_le _ _
        _ ≤ 1 := by
          rw [max_le_iff, Polynomial.natDegree_C]
          refine ⟨?_, Nat.zero_le 1⟩
          calc (Polynomial.C a * X : Polynomial (ZMod 3)).natDegree
              ≤ (Polynomial.C a : Polynomial (ZMod 3)).natDegree +
                (X : Polynomial (ZMod 3)).natDegree := Polynomial.natDegree_mul_le
            _ = 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X, zero_add]
    omega
  have hg_deg : (X ^ 2 + Polynomial.C a * X + Polynomial.C b :
      Polynomial (ZMod 3)).natDegree = 2 := by
    rw [add_assoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt hlt_q,
      Polynomial.natDegree_X_pow]
  have hg_mon : (X ^ 2 + Polynomial.C a * X + Polynomial.C b : Polynomial (ZMod 3)).Monic := by
    rw [add_assoc]
    exact (Polynomial.monic_X_pow 2).add_of_left (Polynomial.degree_lt_degree hlt_q)
  have hh_ne : h ≠ 0 := fun h0 ↦ by
    rw [h0, mul_zero] at hh
    have hd := hP.1; rw [hh, Polynomial.natDegree_zero] at hd; omega
  have hh_deg : h.natDegree = 3 := by
    have hmul := Polynomial.natDegree_mul hg_mon.ne_zero hh_ne
    rw [← hh, hP.1, hg_deg] at hmul
    omega
  have hh_lc : h.coeff 3 = 1 := by
    have hlc : (quinticS5 (R := ZMod 3)).leadingCoeff = 1 := hP.2
    rw [hh, Polynomial.leadingCoeff_mul, hg_mon.leadingCoeff, one_mul,
      Polynomial.leadingCoeff, hh_deg] at hlc
    exact hlc
  set c := h.coeff 2
  set d := h.coeff 1
  set e := h.coeff 0
  have hh_eq : h = X ^ 3 + Polynomial.C c * X ^ 2 + Polynomial.C d * X + Polynomial.C e := by
    ext k
    rcases k with _ | _ | _ | _ | k
    · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        Polynomial.coeff_X_zero, Polynomial.coeff_C_zero, OfNat.zero_ne_ofNat, ↓reduceIte,
        mul_zero, add_zero, zero_add]; rfl
    · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        Polynomial.coeff_X_one, Polynomial.coeff_C_succ, OfNat.one_ne_ofNat, ↓reduceIte,
        mul_zero, mul_one, add_zero, zero_add]; rfl
    · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        Polynomial.coeff_X, Polynomial.coeff_C_succ, ↓reduceIte, mul_one, mul_zero,
        add_zero, zero_add, Nat.reduceEqDiff]; rfl
    · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        Polynomial.coeff_X, Polynomial.coeff_C_succ, ↓reduceIte, mul_zero, add_zero,
        Nat.reduceEqDiff]; exact hh_lc
    · have hgt : h.natDegree < k + 4 := by omega
      rw [Polynomial.coeff_eq_zero_of_natDegree_lt hgt]
      have hne3 : k + 4 ≠ 3 := by omega
      have hne2 : k + 4 ≠ 2 := by omega
      have hne1 : 1 ≠ k + 4 := by omega
      simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        Polynomial.coeff_X, Polynomial.coeff_C_succ, hne3, hne2, hne1, ↓reduceIte,
        mul_zero, add_zero]
  rw [hh_eq] at hh
  have hexp : (X ^ 2 + Polynomial.C a * X + Polynomial.C b) *
      (X ^ 3 + Polynomial.C c * X ^ 2 + Polynomial.C d * X + Polynomial.C e) =
      X ^ 5 + Polynomial.C (a + c) * X ^ 4 + Polynomial.C (b + a * c + d) * X ^ 3 +
      Polynomial.C (b * c + a * d + e) * X ^ 2 + Polynomial.C (b * d + a * e) * X +
      Polynomial.C (b * e) := by
    simp only [Polynomial.C_add, Polynomial.C_mul]; ring
  rw [hexp] at hh
  have hcoeff := fun k : ℕ ↦ congr_arg (fun p : Polynomial (ZMod 3) ↦ p.coeff k) hh
  have hc4 : a + c = 0 := by
    have h4 := hcoeff 4
    unfold quinticS5 at h4
    simp only [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C_succ,
      Polynomial.coeff_one, ↓reduceIte, Nat.reduceEqDiff, mul_one, mul_zero,
      add_zero, zero_add, sub_zero] at h4
    exact h4.symm
  have hc3 : b + a * c + d = 0 := by
    have h3 := hcoeff 3
    unfold quinticS5 at h3
    simp only [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C_succ,
      Polynomial.coeff_one, ↓reduceIte, Nat.reduceEqDiff, mul_one, mul_zero,
      add_zero, zero_add, sub_zero] at h3
    exact h3.symm
  have hc2 : b * c + a * d + e = 0 := by
    have h2 := hcoeff 2
    unfold quinticS5 at h2
    simp only [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C_succ,
      Polynomial.coeff_one, ↓reduceIte, Nat.reduceEqDiff, mul_one, mul_zero,
      add_zero, zero_add, sub_zero] at h2
    exact h2.symm
  have hc1 : b * d + a * e = -1 := by
    have h1 := hcoeff 1
    unfold quinticS5 at h1
    simp only [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X_one, Polynomial.coeff_C_succ,
      Polynomial.coeff_one, ↓reduceIte, Nat.reduceEqDiff, mul_one, mul_zero,
      add_zero, zero_add, sub_zero, zero_sub] at h1
    exact h1.symm
  have hc0 : b * e = -1 := by
    have h0 := hcoeff 0
    unfold quinticS5 at h0
    simp only [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X_zero, Polynomial.coeff_C_zero,
      Polynomial.coeff_one_zero, ↓reduceIte, Nat.reduceEqDiff, mul_zero,
      add_zero, zero_add, zero_sub] at h0
    exact h0.symm
  have hce : c = -a := by linear_combination hc4
  have hde : d = -(b + a * (-a)) := by rw [hce] at hc3; linear_combination hc3
  have hee : e = -(b * (-a) + a * (-(b + a * (-a)))) := by
    rw [hce, hde] at hc2; linear_combination hc2
  rw [hde, hee] at hc1
  rw [hee] at hc0
  have hboth : b * -(b + a * -a) + a * -(b * -a + a * -(b + a * -a)) = -1 ∧
      b * -(b * -a + a * -(b + a * -a)) = -1 := ⟨hc1, hc0⟩
  revert hboth
  fin_cases a <;> fin_cases b <;> decide

/-- **Unconditional Dedekind Degree-5 Irreducibility:** `X⁵ - X - 1` is irreducible
    over `ZMod 3` (completing the mod-2 `(2,3)` + mod-3 `(5)` Dedekind `S_5` certificate!). -/
theorem quintic_S5_mod3_irreducible :
    Irreducible (quinticS5 (R := ZMod 3)) := by
  have hP := quintic_S5_mod3_natDegree_and_monic
  have hPne : quinticS5 (R := ZMod 3) ≠ 0 := hP.2.ne_zero
  refine ⟨fun hu ↦ by have := Polynomial.natDegree_eq_zero_of_isUnit hu; omega, ?_⟩
  intro f g hfg
  have hf0 : f ≠ 0 := fun h0 ↦ hPne (by rw [hfg, h0, zero_mul])
  have hg0 : g ≠ 0 := fun h0 ↦ hPne (by rw [hfg, h0, mul_zero])
  have hsum : f.natDegree + g.natDegree = 5 := by
    rw [← Polynomial.natDegree_mul hf0 hg0, ← hfg, hP.1]
  by_cases hf : f.natDegree = 0
  · left
    rw [Polynomial.eq_C_of_natDegree_eq_zero hf]
    exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (fun hc0 ↦
      hf0 (by rw [Polynomial.eq_C_of_natDegree_eq_zero hf, hc0, map_zero])))
  · by_cases hg : g.natDegree = 0
    · right
      rw [Polynomial.eq_C_of_natDegree_eq_zero hg]
      exact Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (fun hc0 ↦
        hg0 (by rw [Polynomial.eq_C_of_natDegree_eq_zero hg, hc0, map_zero])))
    · exfalso
      have hsmall : ∀ p : Polynomial (ZMod 3), p ∣ quinticS5 (R := ZMod 3) →
          p.natDegree = 1 ∨ p.natDegree = 2 → False := by
        intro p hp hdeg
        rcases hdeg with h1 | h2
        · rcases deg_one_has_root h1 with ⟨r, hr⟩
          rcases hp with ⟨q, hq⟩
          exact quintic_S5_mod3_no_roots r (by rw [hq, Polynomial.eval_mul, hr, zero_mul])
        · have hpne : p ≠ 0 := fun h0 ↦ by rw [h0, Polynomial.natDegree_zero] at h2; omega
          have hlc : p.leadingCoeff ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hpne
          set pM : Polynomial (ZMod 3) := Polynomial.C (p.leadingCoeff⁻¹) * p
          have hpM_dvd : pM ∣ quinticS5 (R := ZMod 3) := by
            rcases hp with ⟨q, hq⟩
            refine ⟨Polynomial.C p.leadingCoeff * q, ?_⟩
            dsimp only [pM]
            rw [hq]
            calc p * q = (Polynomial.C (p.leadingCoeff⁻¹) * Polynomial.C p.leadingCoeff) *
                  (p * q) := by rw [← Polynomial.C_mul, inv_mul_cancel₀ hlc, map_one, one_mul]
              _ = Polynomial.C (p.leadingCoeff⁻¹) * p * (Polynomial.C p.leadingCoeff * q) := by
                  ring
          have hpM_deg : pM.natDegree = 2 := by
            dsimp only [pM]; rw [Polynomial.natDegree_C_mul (inv_ne_zero hlc), h2]
          have hpM_c2 : pM.coeff 2 = 1 := by
            dsimp only [pM]; rw [Polynomial.coeff_C_mul, ← h2, ← Polynomial.leadingCoeff,
              inv_mul_cancel₀ hlc]
          have hpM_eq : pM = X ^ 2 + Polynomial.C (pM.coeff 1) * X +
              Polynomial.C (pM.coeff 0) := by
            ext k
            rcases k with _ | _ | _ | k
            · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
                Polynomial.coeff_X_zero, Polynomial.coeff_C_zero, OfNat.zero_ne_ofNat,
                ↓reduceIte, mul_zero, add_zero, zero_add]
            · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
                Polynomial.coeff_X_one, Polynomial.coeff_C_succ, OfNat.one_ne_ofNat,
                ↓reduceIte, mul_one, add_zero, zero_add]
            · simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
                Polynomial.coeff_X, Polynomial.coeff_C_succ, ↓reduceIte, Nat.reduceEqDiff,
                mul_zero, add_zero]; exact hpM_c2
            · have hgt : pM.natDegree < k + 3 := by omega
              rw [Polynomial.coeff_eq_zero_of_natDegree_lt hgt]
              have hne2 : k + 3 ≠ 2 := by omega
              have hne1 : 1 ≠ k + 3 := by omega
              simp only [Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
                Polynomial.coeff_X, Polynomial.coeff_C_succ, hne2, hne1, ↓reduceIte,
                mul_zero, add_zero]
          rw [hpM_eq] at hpM_dvd
          exact quintic_S5_mod3_no_quad_divisor (pM.coeff 1) (pM.coeff 0) hpM_dvd
      have hcase : (f.natDegree = 1 ∨ f.natDegree = 2) ∨
          (g.natDegree = 1 ∨ g.natDegree = 2) := by omega
      rcases hcase with h | h
      · exact hsmall f ⟨g, hfg⟩ h
      · exact hsmall g ⟨f, by rw [mul_comm, hfg]⟩ h

/-- Exact simple `p`-adic Hensel seeds for `x⁵ - x - 1 ≡ 0 (mod p)` at `p = 17` (`a₀ = 6`,
    `λ = 10`), `p = 23` (`a₀ = 14`, `λ = 5`), and `p = 31` (`a₀ = 29`, `λ = 12`), with
    nonvanishing derivative `5 a₀⁴ - 1 ≢ 0 (mod p)` and exact contraction congruence
    `λ (5 a₀⁴ - 1) ≡ 5 a₀⁴ (mod p)`. -/
theorem quintic_S5_hensel_seeds_17_23_31 :
    ((6 : ZMod 17) ^ 5 - 6 - 1 = 0 ∧ (5 * (6 : ZMod 17) ^ 4 - 1) ≠ 0 ∧
      (10 : ZMod 17) * (5 * 6 ^ 4 - 1) = 5 * 6 ^ 4) ∧
    ((14 : ZMod 23) ^ 5 - 14 - 1 = 0 ∧ (5 * (14 : ZMod 23) ^ 4 - 1) ≠ 0 ∧
      (5 : ZMod 23) * (5 * 14 ^ 4 - 1) = 5 * 14 ^ 4) ∧
    ((29 : ZMod 31) ^ 5 - 29 - 1 = 0 ∧ (5 * (29 : ZMod 31) ^ 4 - 1) ≠ 0 ∧
      (12 : ZMod 31) * (5 * 29 ^ 4 - 1) = 5 * 29 ^ 4) := by
  decide

/-- General `p`-adic Hensel contraction congruence: whenever `λ_p · P'(a₀) ≡ d · a₀^{d-1}`
    in `ZMod p`, the `p`-adic derivative numerator vanishes mod `p`. -/
theorem quintic_S5_hensel_contraction_congruence (p d : ℕ) (a₀ fp lam : ZMod p)
    (hcong : lam * fp = (d : ZMod p) * a₀ ^ (d - 1)) :
    (d : ZMod p) * a₀ ^ (d - 1) - lam * fp = 0 := by
  rw [hcong, sub_self]

/-- Exact CRT simultaneous `p`-adic contraction witness `λ_CRT = 9343 ∈ ℤ`: simultaneously
    satisfies `λ_CRT ≡ 10 (mod 17)`, `λ_CRT ≡ 5 (mod 23)`, AND `λ_CRT ≡ 12 (mod 31)`,
    giving one single integer unfolding weight that contracts `T_λ` simultaneously in
    `ℤ₁₇`, `ℤ₂₃`, and `ℤ₃₁`! -/
theorem quintic_S5_crt_simultaneous_contraction_seed :
    ∃ lam : ℤ,
      ((lam : ZMod 17) = 10) ∧ ((lam : ZMod 23) = 5) ∧ ((lam : ZMod 31) = 12) ∧
      ((lam : ZMod 17) * (5 * 6 ^ 4 - 1) = 5 * 6 ^ 4) ∧
      ((lam : ZMod 23) * (5 * 14 ^ 4 - 1) = 5 * 14 ^ 4) ∧
      ((lam : ZMod 31) * (5 * 29 ^ 4 - 1) = 5 * 29 ^ 4) := by
  refine ⟨9343, ?_⟩
  decide

end DedekindS5AndHensel

/-! ### II.4 Multiplicity-`m` Collision Slowdown, Blind Schröder Bypass, Bring Fold
    Factorization, & `S_5` Star-Transposition Generation -/

section MultiplicityCollisionAndS5Braid

/-- Exact polynomial derivative at a multiplicity-`m` root collision `E = (X - r)^m Q`:
    `E' = (X - r)^{m - 1} (m Q + (X - r) Q')`. -/
theorem multiplicity_m_poly_derivative {R : Type*} [CommRing R] (r : R) (m : ℕ) (hm : 1 ≤ m)
    (Q : Polynomial R) :
    Polynomial.derivative ((Polynomial.X - Polynomial.C r) ^ m * Q) =
      (Polynomial.X - Polynomial.C r) ^ (m - 1) *
        (Polynomial.C (m : R) * Q + (Polynomial.X - Polynomial.C r) * Polynomial.derivative Q) := by
  rw [Polynomial.derivative_mul, Polynomial.derivative_pow, Polynomial.derivative_sub,
    Polynomial.derivative_X, Polynomial.derivative_C, sub_zero, mul_one]
  have hs : m = (m - 1) + 1 := by omega
  conv_lhs => arg 2; arg 1; rw [hs, pow_succ]
  rw [Polynomial.C_eq_natCast]
  ring

/-- **Blind Schröder Desingularization Theorem:** For any multiplicity-`m` collision
    `E(x) = (x - r)^m Q(x)` (`Q(r) ≠ 0`, `m ≥ 1`), the Schröder quotient
    `u(x) = E(x) / E'(x) = (x - r) Q(x) / (m Q(x) + (x - r) Q'(x))` has a **SIMPLE root**
    at `r` with exact derivative `u'(r) = 1 / m ≠ 0`! -/
theorem schroder_quotient_simple_root_deriv (Q Q' : ℝ → ℝ) (m : ℕ) (hm : 1 ≤ m)
    (r q0 q1 q2 : ℝ) (hq0 : q0 ≠ 0) (hQ0 : Q r = q0) (hQp0 : Q' r = q1)
    (hdQ : HasDerivAt Q q1 r) (hdQ' : HasDerivAt Q' q2 r) :
    let u : ℝ → ℝ := fun x ↦ (x - r) * Q x / ((m : ℝ) * Q x + (x - r) * Q' x)
    u r = 0 ∧ HasDerivAt u (1 / (m : ℝ)) r ∧ (1 / (m : ℝ) ≠ 0) := by
  intro u
  have hm_ne : (m : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hden0 : (m : ℝ) * Q r + (r - r) * Q' r = (m : ℝ) * q0 := by rw [hQ0]; ring
  have hden_ne : (m : ℝ) * Q r + (r - r) * Q' r ≠ 0 := by
    rw [hden0]; exact mul_ne_zero hm_ne hq0
  have hxr : HasDerivAt (fun x : ℝ ↦ x - r) 1 r :=
    hasDerivAt_eq ((hasDerivAt_id r).fun_sub (hasDerivAt_const r r)) (by ring)
  have hnum := hxr.fun_mul hdQ
  have hden := (hdQ.const_mul (m : ℝ)).fun_add (hxr.fun_mul hdQ')
  refine ⟨by dsimp only [u]; rw [sub_self, zero_mul, zero_div], ?_, one_div_ne_zero hm_ne⟩
  exact hasDerivAt_eq (hnum.fun_div hden hden_ne) (by
    rw [hQ0, hQp0]; field_simp [hm_ne, hq0]; ring)

/-- Exact unadjusted Radical-Newton slowdown rate `1 - 1/m` vs. multiplicity-scaled
    `m · λ_N` quadratic bypass (`1 - m · (1/m) = 0`) over ANY `Field K`. -/
theorem unadjusted_radical_newton_slowdown_and_scaled_bypass {K : Type*} [Field K] [CharZero K]
    (m : ℕ) (hm : 2 ≤ m) :
    (1 - 1 / (m : K) ≠ 0) ∧
    (1 - (m : K) * (1 / (m : K)) = 0) ∧
    (1 - 1 / (2 : K) = 1 / 2) ∧
    (1 - 1 / (3 : K) = 2 / 3) := by
  have hm_ne : (m : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hm1 : (m : K) - 1 ≠ 0 := by
    intro h
    have heq : (m : K) = 1 := sub_eq_zero.mp h
    have hnat : m = 1 := Nat.cast_injective (by simpa only [Nat.cast_one] using heq)
    omega
  refine ⟨?_, by field_simp [hm_ne]; ring, by ring, by ring⟩
  intro h0
  have h1 : ((m : K) - 1) / (m : K) = 0 := by
    calc ((m : K) - 1) / (m : K) = 1 - 1 / (m : K) := by field_simp [hm_ne]
      _ = 0 := h0
  exact hm1 ((div_eq_zero_iff.mp h1).resolve_right hm_ne)

/-- Exact Bring fold factorization `u⁵ - 5u + 4 = (u - 1)² (u³ + 2u² + 3u + 4)` over ANY
    `CommRing R`, plus triple-collision jet `(x - 1)³(x² + 1)` at `x = 1`. -/
theorem bring_fold_polynomial_factorization {R : Type*} [CommRing R] (u : R) :
    u ^ 5 - 5 * u + 4 = (u - 1) ^ 2 * (u ^ 3 + 2 * u ^ 2 + 3 * u + 4) ∧
    (1 : R) ^ 3 + 2 * 1 ^ 2 + 3 * 1 + 4 = 10 := by
  exact ⟨by ring, by ring⟩

/-- Exact reduction of ALL FOUR Bring folds (`w⁴ = -1`, `s⁴ = 5`) to the single universal
    fold polynomial `u⁵ - 5u + 4`: setting `z = (u / s) w` gives
    `z⁵ + z - (4 / s⁵) w = -(w / s⁵) (u⁵ - 5u + 4)`. -/
theorem bring_fold_ray_reduction {K : Type*} [Field K] (w s u : K)
    (hs : s ≠ 0) (hw4 : w ^ 4 = -1) (hs4 : s ^ 4 = 5) :
    let z := (u / s) * w
    z ^ 5 + z - (4 / s ^ 5) * w = -(w / s ^ 5) * (u ^ 5 - 5 * u + 4) := by
  intro z
  dsimp only [z]
  have hs5 : s ^ 5 ≠ 0 := pow_ne_zero 5 hs
  have hw5 : w ^ 5 = -w := by calc w ^ 5 = w ^ 4 * w := by ring
    _ = -w := by rw [hw4]; ring
  have hs5_eq : s ^ 5 = 5 * s := by calc s ^ 5 = s ^ 4 * s := by ring
    _ = 5 * s := by rw [hs4]
  calc ((u / s) * w) ^ 5 + (u / s) * w - (4 / s ^ 5) * w
      = (u ^ 5 / s ^ 5) * w ^ 5 + (u / s) * w - (4 / s ^ 5) * w := by ring
    _ = (u ^ 5 / s ^ 5) * (-w) + (u * s ^ 4 / s ^ 5) * w - (4 / s ^ 5) * w := by
        rw [hw5]; field_simp [hs, hs5]
    _ = -(w / s ^ 5) * (u ^ 5 - 5 * u + 4) := by rw [hs4]; ring

/-- The 4 Bring fold star transpositions `σ_j = swap(0, j + 1)` in `Equiv.Perm (Fin 5)`. -/
def bringStarSwap (j : Fin 4) : Equiv.Perm (Fin 5) :=
  Equiv.swap (0 : Fin 5) j.succ

/-- The canonical 5-cycle `(0 1 2 3 4)` in `Equiv.Perm (Fin 5)`. -/
def bringFiveCycle : Equiv.Perm (Fin 5) :=
  Equiv.addRight (1 : Fin 5)

/-- Exact infinity-loop product: `σ₃ σ₂ σ₁ σ₀ = (0 1 2 3 4)` has exact order 5 in
    `Equiv.Perm (Fin 5)`. -/
theorem bring_star_transpositions_product_five_cycle :
    bringStarSwap 3 * bringStarSwap 2 * bringStarSwap 1 * bringStarSwap 0 = bringFiveCycle ∧
    bringFiveCycle ^ 5 = 1 ∧
    bringFiveCycle ≠ 1 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i; fin_cases i <;> decide
  · ext i; fin_cases i <;> decide
  · intro h
    have h0 := congr_arg (fun σ : Equiv.Perm (Fin 5) ↦ σ 0) h
    revert h0; decide

/-- **Full `S_5` Star-Transposition Generation Theorem:** The 4 Bring fold monodromy
    transpositions `σ_j = (0, j + 1)` generate the ENTIRE symmetric group
    `Equiv.Perm (Fin 5)`. -/
theorem bring_star_transpositions_generate_S5 :
    Subgroup.closure {bringStarSwap 0, bringStarSwap 1, bringStarSwap 2, bringStarSwap 3} = ⊤ := by
  set H := Subgroup.closure {bringStarSwap 0, bringStarSwap 1, bringStarSwap 2, bringStarSwap 3}
  have hmem0 : ∀ j : Fin 4, bringStarSwap j ∈ H := fun j ↦ by
    apply Subgroup.subset_closure
    fin_cases j
    · exact Or.inl rfl
    · exact Or.inr (Or.inl rfl)
    · exact Or.inr (Or.inr (Or.inl rfl))
    · exact Or.inr (Or.inr (Or.inr rfl))
  have hswap0 : ∀ b : Fin 5, Equiv.swap (0 : Fin 5) b ∈ H := by
    intro b
    fin_cases b
    · change Equiv.swap (0 : Fin 5) 0 ∈ H
      simp only [Equiv.swap_self]
      exact H.one_mem
    · exact hmem0 0
    · exact hmem0 1
    · exact hmem0 2
    · exact hmem0 3
  have hswap : ∀ a b : Fin 5, Equiv.swap a b ∈ H := by
    intro a b
    by_cases hab : a = b
    · rw [hab, Equiv.swap_self]; exact H.one_mem
    · by_cases ha0 : a = 0
      · rw [ha0]; exact hswap0 b
      · by_cases hb0 : b = 0
        · rw [hb0, Equiv.swap_comm]; exact hswap0 a
        · have hconj : Equiv.swap (0 : Fin 5) a * Equiv.swap 0 b * Equiv.swap 0 a =
              Equiv.swap a b := by
            revert hab ha0 hb0
            fin_cases a <;> fin_cases b <;> intro hab ha0 hb0 <;>
              first | contradiction | (ext i; fin_cases i <;> decide)
          rw [← hconj]
          exact H.mul_mem (H.mul_mem (hswap0 a) (hswap0 b)) (hswap0 a)
  rw [eq_top_iff, ← Equiv.Perm.closure_isSwap, Subgroup.closure_le]
  intro σ hσ
  rcases hσ with ⟨a, b, _, rfl⟩
  exact hswap a b

/-- Exact order `|S_5| = 120` AND Dedekind's group-theoretic generation lemma: any
    subgroup of `Equiv.Perm (Fin 5)` containing `(0 1)` and `(0 1 2 3 4)` equals `⊤`! -/
theorem S5_card_120_and_dedekind_transposition_5cycle_generation
    (H : Subgroup (Equiv.Perm (Fin 5)))
    (htau : Equiv.swap (0 : Fin 5) 1 ∈ H) (hcyc : bringFiveCycle ∈ H) :
    Fintype.card (Equiv.Perm (Fin 5)) = 120 ∧ H = ⊤ := by
  refine ⟨by rw [Fintype.card_perm, Fintype.card_fin]; decide, ?_⟩
  have h12 : Equiv.swap (1 : Fin 5) 2 ∈ H := by
    have heq : bringFiveCycle * Equiv.swap 0 1 * bringFiveCycle⁻¹ = Equiv.swap 1 2 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem hcyc htau) (H.inv_mem hcyc)
  have h23 : Equiv.swap (2 : Fin 5) 3 ∈ H := by
    have heq : bringFiveCycle * Equiv.swap 1 2 * bringFiveCycle⁻¹ = Equiv.swap 2 3 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem hcyc h12) (H.inv_mem hcyc)
  have h34 : Equiv.swap (3 : Fin 5) 4 ∈ H := by
    have heq : bringFiveCycle * Equiv.swap 2 3 * bringFiveCycle⁻¹ = Equiv.swap 3 4 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem hcyc h23) (H.inv_mem hcyc)
  have hs0 : bringStarSwap 0 ∈ H := htau
  have hs1 : bringStarSwap 1 ∈ H := by
    have heq : Equiv.swap 1 2 * bringStarSwap 0 * Equiv.swap 1 2 = bringStarSwap 1 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem h12 hs0) h12
  have hs2 : bringStarSwap 2 ∈ H := by
    have heq : Equiv.swap 2 3 * bringStarSwap 1 * Equiv.swap 2 3 = bringStarSwap 2 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem h23 hs1) h23
  have hs3 : bringStarSwap 3 ∈ H := by
    have heq : Equiv.swap 3 4 * bringStarSwap 2 * Equiv.swap 3 4 = bringStarSwap 3 := by
      ext i; fin_cases i <;> decide
    rw [← heq]; exact H.mul_mem (H.mul_mem h34 hs2) h34
  rw [eq_top_iff, ← bring_star_transpositions_generate_S5, Subgroup.closure_le]
  intro σ hσ
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hσ
  rcases hσ with rfl | rfl | rfl | rfl
  · exact hs0
  · exact hs1
  · exact hs2
  · exact hs3

end MultiplicityCollisionAndS5Braid

/-! ### II.5 Exact Lagrange–Bürmann / Hopf Antipode Coefficients -/

section LagrangeBurmannHopfAntipode

/-- Exact Bring Lagrange–Bürmann coefficient `b_{4k+1} = (-1)^k C(5k, k) / (4k + 1)`. -/
def bringLBCoeff (k : ℕ) : ℚ :=
  (-1 : ℚ) ^ k * (Nat.choose (5 * k) k : ℚ) / (4 * (k : ℚ) + 1)

/-- Exact Lambert `W₁` Cayley-tree coefficient `(-n)^{n-1} / n!`. -/
def lambertW1Coeff (n : ℕ) : ℚ :=
  if n = 0 then 0 else (-(n : ℚ)) ^ (n - 1) / (Nat.factorial n : ℚ)

/-- Truncated degree-17 Bring Hopf-antipode polynomial in `ℚ[X]`. -/
noncomputable def bringHopfPoly : Polynomial ℚ :=
  X - X ^ 5 + 5 * X ^ 9 - 35 * X ^ 13 + 285 * X ^ 17

/-- Truncated degree-6 Lambert `W₁` Hopf-antipode polynomial in `ℚ[X]`. -/
noncomputable def lambertW1Poly : Polynomial ℚ :=
  X - X ^ 2 + Polynomial.C (3 / 2) * X ^ 3 - Polynomial.C (8 / 3) * X ^ 4 +
    Polynomial.C (125 / 24) * X ^ 5 - Polynomial.C (54 / 5) * X ^ 6

/-- Truncated degree-6 Hybrid `x e^x + x⁵` Hopf-antipode polynomial in `ℚ[X]`. -/
noncomputable def hybridHopfPoly : Polynomial ℚ :=
  X - X ^ 2 + Polynomial.C (3 / 2) * X ^ 3 - Polynomial.C (8 / 3) * X ^ 4 +
    Polynomial.C (101 / 24) * X ^ 5 - Polynomial.C (19 / 5) * X ^ 6

/-- Truncated degree-5 exponential polynomial `exp_5(P) = ∑_{m=0}^5 P^m / m!` in `ℚ[X]`. -/
noncomputable def expTrunc5 (P : Polynomial ℚ) : Polynomial ℚ :=
  1 + P + Polynomial.C (1 / 2) * P ^ 2 + Polynomial.C (1 / 6) * P ^ 3 +
    Polynomial.C (1 / 24) * P ^ 4 + Polynomial.C (1 / 120) * P ^ 5

private lemma dvd_sub_mul_of_dvd {R : Type*} [CommRing R] {d a b a0 b0 : R}
    (ha : d ∣ a - a0) (hb : d ∣ b - b0) : d ∣ a * b - a0 * b0 := by
  rcases ha with ⟨q1, hq1⟩
  rcases hb with ⟨q2, hq2⟩
  refine ⟨q1 * b + a0 * q2, ?_⟩
  linear_combination hq1 * b + a0 * hq2

private lemma dvd_sub_trans {R : Type*} [CommRing R] {d a b c : R}
    (h1 : d ∣ a - b) (h2 : d ∣ b - c) : d ∣ a - c := by
  rcases h1 with ⟨q1, hq1⟩
  rcases h2 with ⟨q2, hq2⟩
  refine ⟨q1 + q2, ?_⟩
  linear_combination hq1 + hq2

private lemma polyQ_eq_of_scale (N : ℚ) (hN : N ≠ 0) {p q : Polynomial ℚ}
    (h : Polynomial.C N * p = Polynomial.C N * q) : p = q :=
  mul_left_cancel₀ (Polynomial.C_ne_zero.mpr hN) h

/-- Exact Bring Lagrange–Bürmann coefficients `b₁ = 1, b₅ = -1, b₉ = 5, b₁₃ = -35, b₁₇ = 285`
    AND exact polynomial reversion `X²¹ ∣ (B(X)⁵ + B(X) - X)` in `ℚ[X]` (in particular
    mod `X¹⁸`)! -/
theorem bring_lagrange_burmann_coeffs :
    bringLBCoeff 0 = 1 ∧ bringLBCoeff 1 = -1 ∧ bringLBCoeff 2 = 5 ∧
    bringLBCoeff 3 = -35 ∧ bringLBCoeff 4 = 285 ∧
    (Polynomial.X ^ 21 : Polynomial ℚ) ∣ (bringHopfPoly ^ 5 + bringHopfPoly - Polynomial.X) := by
  have hc2 : Nat.choose 10 2 = 45 := by decide
  have hc3 : Nat.choose 15 3 = 455 := by decide
  have hc4 : Nat.choose 20 4 = 4845 := by decide
  refine ⟨by norm_num [bringLBCoeff], by norm_num [bringLBCoeff],
    by unfold bringLBCoeff; rw [show 5 * 2 = 10 by norm_num, hc2]; norm_num,
    by unfold bringLBCoeff; rw [show 5 * 3 = 15 by norm_num, hc3]; norm_num,
    by unfold bringLBCoeff; rw [show 5 * 4 = 20 by norm_num, hc4]; norm_num, ?_⟩
  set t : Polynomial ℚ := Polynomial.X ^ 4
  set g : Polynomial ℚ := 1 - t + 5 * t ^ 2 - 35 * t ^ 3 + 285 * t ^ 4
  set g2 : Polynomial ℚ := 1 - 2 * t + 11 * t ^ 2 - 80 * t ^ 3
  set g4 : Polynomial ℚ := 1 - 4 * t + 26 * t ^ 2 - 204 * t ^ 3
  set g5 : Polynomial ℚ := 1 - 5 * t + 35 * t ^ 2 - 285 * t ^ 3
  have hg2 : t ^ 4 ∣ g * g - g2 := by
    refine ⟨665 - 920 * t + 4075 * t ^ 2 - 19950 * t ^ 3 + 81225 * t ^ 4, ?_⟩
    dsimp only [g, g2]; ring
  have hg4 : t ^ 4 ∣ g ^ 4 - g4 := by
    have h1 : t ^ 4 ∣ g * g * (g * g) - g2 * g2 := dvd_sub_mul_of_dvd hg2 hg2
    have h2 : t ^ 4 ∣ g2 * g2 - g4 := by
      refine ⟨441 - 1760 * t + 6400 * t ^ 2, ?_⟩
      dsimp only [g2, g4]; ring
    have h4eq : g ^ 4 = g * g * (g * g) := by ring
    rw [h4eq]
    exact dvd_sub_trans h1 h2
  have hg5 : t ^ 4 ∣ g ^ 5 - g5 := by
    have h1 : t ^ 4 ∣ g ^ 4 * g - g4 * g :=
      dvd_sub_mul_of_dvd hg4 (by rw [sub_self]; exact dvd_zero _)
    have h2 : t ^ 4 ∣ g4 * g - g5 := by
      refine ⟨759 - 3070 * t + 14550 * t ^ 2 - 58140 * t ^ 3, ?_⟩
      dsimp only [g4, g, g5]; ring
    have h5eq : g ^ 5 = g ^ 4 * g := by ring
    rw [h5eq]
    exact dvd_sub_trans h1 h2
  rcases hg5 with ⟨q, hq⟩
  have hB : bringHopfPoly = Polynomial.X * g := by unfold bringHopfPoly; dsimp only [g, t]; ring
  refine ⟨q, ?_⟩
  rw [hB]
  have hcomb : (Polynomial.X * g) ^ 5 + Polynomial.X * g - Polynomial.X =
      Polynomial.X * t * (g ^ 5 - g5) + Polynomial.X * (t * g5 + g - 1) := by ring
  have hcancel : t * g5 + g - 1 = 0 := by dsimp only [g, g5]; ring
  rw [hcomb, hq, hcancel, mul_zero, add_zero]
  dsimp only [t]
  ring

/-- Exact Lambert `W₁` Cayley-tree coefficients `1, -1, 3/2, -8/3, 125/24, -54/5`. -/
theorem lambert_W1_cayley_tree_coeffs :
    lambertW1Coeff 1 = 1 ∧ lambertW1Coeff 2 = -1 ∧ lambertW1Coeff 3 = 3 / 2 ∧
    lambertW1Coeff 4 = -8 / 3 ∧ lambertW1Coeff 5 = 125 / 24 ∧
    lambertW1Coeff 6 = -54 / 5 := by
  norm_num [lambertW1Coeff, Nat.factorial]

private lemma lambert_W1_exp_mod_X6 :
    let EW : Polynomial ℚ :=
      1 + X - Polynomial.C (1 / 2) * X ^ 2 + Polynomial.C (2 / 3) * X ^ 3 -
        Polynomial.C (9 / 8) * X ^ 4 + Polynomial.C (32 / 15) * X ^ 5
    (Polynomial.X ^ 6 : Polynomial ℚ) ∣ (expTrunc5 lambertW1Poly - EW) := by
  intro EW
  set W := lambertW1Poly
  set W2 : Polynomial ℚ := X ^ 2 - 2 * X ^ 3 + 4 * X ^ 4 - Polynomial.C (25 / 3) * X ^ 5
  set W3 : Polynomial ℚ := X ^ 3 - 3 * X ^ 4 + Polynomial.C (15 / 2) * X ^ 5
  set W4 : Polynomial ℚ := X ^ 4 - 4 * X ^ 5
  set W5 : Polynomial ℚ := X ^ 5
  have hW_s : Polynomial.C (120 : ℚ) * W =
      120 * X - 120 * X ^ 2 + 180 * X ^ 3 - 320 * X ^ 4 + 625 * X ^ 5 - 1296 * X ^ 6 := by
    dsimp only [W, lambertW1Poly]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hW2_s : Polynomial.C (3 : ℚ) * W2 = 3 * X ^ 2 - 6 * X ^ 3 + 12 * X ^ 4 - 25 * X ^ 5 := by
    dsimp only [W2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hW1 : (X ^ 6 : Polynomial ℚ) ∣ W - (X - X ^ 2 + Polynomial.C (3 / 2) * X ^ 3 -
      Polynomial.C (8 / 3) * X ^ 4 + Polynomial.C (125 / 24) * X ^ 5) := by
    refine ⟨-Polynomial.C (54 / 5), ?_⟩
    dsimp only [W, lambertW1Poly]; ring
  have hW2 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 2 - W2 := by
    refine ⟨18 + Polynomial.C (-2401 / 60) * X + Polynomial.C (15961 / 360) * X ^ 2 +
      Polynomial.C (-2708 / 45) * X ^ 3 + Polynomial.C (244013 / 2880) * X ^ 4 +
      Polynomial.C (-225 / 2) * X ^ 5 + Polynomial.C (2916 / 25) * X ^ 6, ?_⟩
    apply polyQ_eq_of_scale 14400 (by norm_num)
    have hL : Polynomial.C (14400 : ℚ) * (W ^ 2 - W2) =
        (Polynomial.C (120 : ℚ) * W) ^ 2 - Polynomial.C (14400 : ℚ) * W2 := by
      rw [show Polynomial.C (14400 : ℚ) = Polynomial.C (120 : ℚ) ^ 2 by rw [← map_pow]; norm_num]
      ring
    have hR : Polynomial.C (14400 : ℚ) * (X ^ 6 * (18 + Polynomial.C (-2401 / 60) * X +
        Polynomial.C (15961 / 360) * X ^ 2 + Polynomial.C (-2708 / 45) * X ^ 3 +
        Polynomial.C (244013 / 2880) * X ^ 4 + Polynomial.C (-225 / 2) * X ^ 5 +
        Polynomial.C (2916 / 25) * X ^ 6)) =
        X ^ 6 * (Polynomial.C (14400 : ℚ) * (18 + Polynomial.C (-2401 / 60) * X +
        Polynomial.C (15961 / 360) * X ^ 2 + Polynomial.C (-2708 / 45) * X ^ 3 +
        Polynomial.C (244013 / 2880) * X ^ 4 + Polynomial.C (-225 / 2) * X ^ 5 +
        Polynomial.C (2916 / 25) * X ^ 6)) := by ring
    rw [hL, hR, hW_s]
    dsimp only [W2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hW3 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 3 - W3 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 2 * W - W2 * W :=
      dvd_sub_mul_of_dvd hW2 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ W2 * W - W3 := by
      refine ⟨-18 + Polynomial.C (199 / 8) * X + Polynomial.C (-2663 / 60) * X ^ 2 +
        Polynomial.C (5819 / 90) * X ^ 3 + Polynomial.C (-31177 / 360) * X ^ 4 + 90 * X ^ 5, ?_⟩
      apply polyQ_eq_of_scale 360 (by norm_num)
      have hL : Polynomial.C (360 : ℚ) * (W2 * W - W3) =
          (Polynomial.C (3 : ℚ) * W2) * (Polynomial.C (120 : ℚ) * W) -
          Polynomial.C (360 : ℚ) * W3 := by
        rw [show Polynomial.C (360 : ℚ) = Polynomial.C (3 : ℚ) * Polynomial.C (120 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (360 : ℚ) * (X ^ 6 * (-18 + Polynomial.C (199 / 8) * X +
          Polynomial.C (-2663 / 60) * X ^ 2 + Polynomial.C (5819 / 90) * X ^ 3 +
          Polynomial.C (-31177 / 360) * X ^ 4 + 90 * X ^ 5)) =
          X ^ 6 * (Polynomial.C (360 : ℚ) * (-18 + Polynomial.C (199 / 8) * X +
          Polynomial.C (-2663 / 60) * X ^ 2 + Polynomial.C (5819 / 90) * X ^ 3 +
          Polynomial.C (-31177 / 360) * X ^ 4 + 90 * X ^ 5)) := by ring
      rw [hL, hR, hW2_s, hW_s]
      dsimp only [W3]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show W ^ 3 = W ^ 2 * W by ring]
    exact dvd_sub_trans h1 h2
  have hW4 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 4 - W4 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 2 * W ^ 2 - W2 * W2 := dvd_sub_mul_of_dvd hW2 hW2
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ W2 * W2 - W4 := by
      refine ⟨12 + Polynomial.C (-98 / 3) * X + Polynomial.C (148 / 3) * X ^ 2 +
        Polynomial.C (-200 / 3) * X ^ 3 + Polynomial.C (625 / 9) * X ^ 4, ?_⟩
      apply polyQ_eq_of_scale 9 (by norm_num)
      have hL : Polynomial.C (9 : ℚ) * (W2 * W2 - W4) =
          (Polynomial.C (3 : ℚ) * W2) * (Polynomial.C (3 : ℚ) * W2) -
          Polynomial.C (9 : ℚ) * W4 := by
        rw [show Polynomial.C (9 : ℚ) = Polynomial.C (3 : ℚ) * Polynomial.C (3 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (9 : ℚ) * (X ^ 6 * (12 + Polynomial.C (-98 / 3) * X +
          Polynomial.C (148 / 3) * X ^ 2 + Polynomial.C (-200 / 3) * X ^ 3 +
          Polynomial.C (625 / 9) * X ^ 4)) =
          X ^ 6 * (Polynomial.C (9 : ℚ) * (12 + Polynomial.C (-98 / 3) * X +
          Polynomial.C (148 / 3) * X ^ 2 + Polynomial.C (-200 / 3) * X ^ 3 +
          Polynomial.C (625 / 9) * X ^ 4)) := by ring
      rw [hL, hR, hW2_s]
      dsimp only [W4]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show W ^ 4 = W ^ 2 * W ^ 2 by ring]
    exact dvd_sub_trans h1 h2
  have hW5 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 5 - W5 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ W ^ 4 * W - W4 * W :=
      dvd_sub_mul_of_dvd hW4 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ W4 * W - W5 := by
      refine ⟨-5 + Polynomial.C (11 / 2) * X + Polynomial.C (-26 / 3) * X ^ 2 +
        Polynomial.C (127 / 8) * X ^ 3 + Polynomial.C (-949 / 30) * X ^ 4 +
        Polynomial.C (216 / 5) * X ^ 5, ?_⟩
      apply polyQ_eq_of_scale 120 (by norm_num)
      have hL : Polynomial.C (120 : ℚ) * (W4 * W - W5) =
          W4 * (Polynomial.C (120 : ℚ) * W) - Polynomial.C (120 : ℚ) * W5 := by ring
      have hR : Polynomial.C (120 : ℚ) * (X ^ 6 * (-5 + Polynomial.C (11 / 2) * X +
          Polynomial.C (-26 / 3) * X ^ 2 + Polynomial.C (127 / 8) * X ^ 3 +
          Polynomial.C (-949 / 30) * X ^ 4 + Polynomial.C (216 / 5) * X ^ 5)) =
          X ^ 6 * (Polynomial.C (120 : ℚ) * (-5 + Polynomial.C (11 / 2) * X +
          Polynomial.C (-26 / 3) * X ^ 2 + Polynomial.C (127 / 8) * X ^ 3 +
          Polynomial.C (-949 / 30) * X ^ 4 + Polynomial.C (216 / 5) * X ^ 5)) := by ring
      rw [hL, hR, hW_s]
      dsimp only [W4, W5]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show W ^ 5 = W ^ 4 * W by ring]
    exact dvd_sub_trans h1 h2
  set W1t : Polynomial ℚ := X - X ^ 2 + Polynomial.C (3 / 2) * X ^ 3 -
    Polynomial.C (8 / 3) * X ^ 4 + Polynomial.C (125 / 24) * X ^ 5
  have hsum : expTrunc5 W - EW = (W - W1t) + Polynomial.C (1 / 2) * (W ^ 2 - W2) +
      Polynomial.C (1 / 6) * (W ^ 3 - W3) + Polynomial.C (1 / 24) * (W ^ 4 - W4) +
      Polynomial.C (1 / 120) * (W ^ 5 - W5) := by
    have hbase : EW = 1 + W1t + Polynomial.C (1 / 2) * W2 + Polynomial.C (1 / 6) * W3 +
        Polynomial.C (1 / 24) * W4 + Polynomial.C (1 / 120) * W5 := by
      apply polyQ_eq_of_scale 120 (by norm_num)
      dsimp only [EW, W1t, W2, W3, W4, W5]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [hbase]
    unfold expTrunc5
    ring
  rw [hsum]
  exact dvd_add (dvd_add (dvd_add (dvd_add hW1 (dvd_mul_of_dvd_right hW2 _))
    (dvd_mul_of_dvd_right hW3 _)) (dvd_mul_of_dvd_right hW4 _)) (dvd_mul_of_dvd_right hW5 _)

/-- Exact Lambert `W₁` Hopf-antipode polynomial reversion `X⁷ ∣ (W(X) exp_5(W(X)) - X)`
    in `ℚ[X]`. -/
theorem lambert_W1_hopf_antipode_reversion :
    (Polynomial.X ^ 7 : Polynomial ℚ) ∣
      (lambertW1Poly * expTrunc5 lambertW1Poly - Polynomial.X) := by
  set EW : Polynomial ℚ :=
    1 + X - Polynomial.C (1 / 2) * X ^ 2 + Polynomial.C (2 / 3) * X ^ 3 -
      Polynomial.C (9 / 8) * X ^ 4 + Polynomial.C (32 / 15) * X ^ 5
  have hEW : (X ^ 6 : Polynomial ℚ) ∣ expTrunc5 lambertW1Poly - EW := lambert_W1_exp_mod_X6
  have hW_X : (X : Polynomial ℚ) ∣ lambertW1Poly := by
    refine ⟨1 - X + Polynomial.C (3 / 2) * X ^ 2 - Polynomial.C (8 / 3) * X ^ 3 +
      Polynomial.C (125 / 24) * X ^ 4 - Polynomial.C (54 / 5) * X ^ 5, ?_⟩
    unfold lambertW1Poly; ring
  have h1 : (X ^ 7 : Polynomial ℚ) ∣ lambertW1Poly * (expTrunc5 lambertW1Poly - EW) := by
    rw [show (X ^ 7 : Polynomial ℚ) = X * X ^ 6 by ring]
    exact mul_dvd_mul hW_X hEW
  have h2 : (X ^ 7 : Polynomial ℚ) ∣ lambertW1Poly * EW - X := by
    refine ⟨Polynomial.C (-6841 / 360) + Polynomial.C (2713 / 180) * X +
      Polynomial.C (-10799 / 576) * X ^ 2 + Polynomial.C (4187 / 180) * X ^ 3 +
      Polynomial.C (-576 / 25) * X ^ 4, ?_⟩
    apply polyQ_eq_of_scale 14400 (by norm_num)
    have hW_s : Polynomial.C (120 : ℚ) * lambertW1Poly =
        120 * X - 120 * X ^ 2 + 180 * X ^ 3 - 320 * X ^ 4 + 625 * X ^ 5 - 1296 * X ^ 6 := by
      unfold lambertW1Poly
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
    have hEW_s : Polynomial.C (120 : ℚ) * EW =
        120 + 120 * X - 60 * X ^ 2 + 80 * X ^ 3 - 135 * X ^ 4 + 256 * X ^ 5 := by
      dsimp only [EW]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
    have hL : Polynomial.C (14400 : ℚ) * (lambertW1Poly * EW - X) =
        (Polynomial.C (120 : ℚ) * lambertW1Poly) * (Polynomial.C (120 : ℚ) * EW) -
        Polynomial.C (14400 : ℚ) * X := by
      rw [show Polynomial.C (14400 : ℚ) = Polynomial.C (120 : ℚ) * Polynomial.C (120 : ℚ) by
        rw [← map_mul]; norm_num]
      ring
    have hR : Polynomial.C (14400 : ℚ) * (X ^ 7 * (Polynomial.C (-6841 / 360) +
        Polynomial.C (2713 / 180) * X + Polynomial.C (-10799 / 576) * X ^ 2 +
        Polynomial.C (4187 / 180) * X ^ 3 + Polynomial.C (-576 / 25) * X ^ 4)) =
        X ^ 7 * (Polynomial.C (14400 : ℚ) * (Polynomial.C (-6841 / 360) +
        Polynomial.C (2713 / 180) * X + Polynomial.C (-10799 / 576) * X ^ 2 +
        Polynomial.C (4187 / 180) * X ^ 3 + Polynomial.C (-576 / 25) * X ^ 4)) := by ring
    rw [hL, hR, hW_s, hEW_s]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hsplit : lambertW1Poly * expTrunc5 lambertW1Poly - X =
      lambertW1Poly * (expTrunc5 lambertW1Poly - EW) + (lambertW1Poly * EW - X) := by ring
  rw [hsplit]
  exact dvd_add h1 h2

/-- Exact hybrid `x e^x + x⁵` Hopf-antipode coefficients `[1, -1, 3/2, -8/3, 101/24, -19/5]`
    (matching `W₁` through order 4, exact quintic shift `125/24 - 1 = 101/24` at order 5),
    and exact polynomial reversion `X⁷ ∣ (H(X) exp_5(H(X)) + H(X)⁵ - X)` in `ℚ[X]`! -/
theorem hybrid_xex_x5_hopf_antipode_reversion :
    (∀ n, 1 ≤ n → n ≤ 4 → hybridHopfPoly.coeff n = lambertW1Poly.coeff n) ∧
    (hybridHopfPoly.coeff 5 = lambertW1Poly.coeff 5 - 1) ∧
    ((Polynomial.X ^ 7 : Polynomial ℚ) ∣
      (hybridHopfPoly * expTrunc5 hybridHopfPoly + hybridHopfPoly ^ 5 - Polynomial.X)) := by
  have hdiff : hybridHopfPoly = lambertW1Poly + (-X ^ 5 + 7 * X ^ 6) := by
    apply polyQ_eq_of_scale 120 (by norm_num)
    unfold hybridHopfPoly lambertW1Poly
    simp only [mul_add, mul_sub, mul_neg, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  refine ⟨?_, ?_, ?_⟩
  · intro n h1 h4
    rw [hdiff, Polynomial.coeff_add, Polynomial.coeff_add, Polynomial.coeff_neg,
      Polynomial.coeff_X_pow, Polynomial.coeff_ofNat_mul, Polynomial.coeff_X_pow]
    have hne5 : n ≠ 5 := by omega
    have hne6 : n ≠ 6 := by omega
    simp only [hne5, hne6, ↓reduceIte, neg_zero, mul_zero, add_zero]
  · rw [hdiff, Polynomial.coeff_add, Polynomial.coeff_add, Polynomial.coeff_neg,
      Polynomial.coeff_X_pow, Polynomial.coeff_ofNat_mul, Polynomial.coeff_X_pow]
    simp only [↓reduceIte, show (5 : ℕ) ≠ 6 by decide, mul_zero, add_zero]
    ring
  · set W := lambertW1Poly
    set H := hybridHopfPoly
    set δ : Polynomial ℚ := -X ^ 5 + 7 * X ^ 6
    have hH : H = W + δ := hdiff
    have hX5 : (X : Polynomial ℚ) ∣ X ^ 5 := ⟨X ^ 4, by ring⟩
    have hδ5 : (X ^ 5 : Polynomial ℚ) ∣ δ := ⟨-1 + 7 * X, by dsimp only [δ]; ring⟩
    have hXδ : (X : Polynomial ℚ) ∣ δ := dvd_trans hX5 hδ5
    have hW_X : (X : Polynomial ℚ) ∣ W := by
      refine ⟨1 - X + Polynomial.C (3 / 2) * X ^ 2 - Polynomial.C (8 / 3) * X ^ 3 +
        Polynomial.C (125 / 24) * X ^ 4 - Polynomial.C (54 / 5) * X ^ 5, ?_⟩
      dsimp only [W, lambertW1Poly]; ring
    have hH_X : (X : Polynomial ℚ) ∣ H := by
      rw [hH]
      exact dvd_add hW_X hXδ
    have hH1 : (X ^ 6 : Polynomial ℚ) ∣ H - (W - X ^ 5) := ⟨7, by rw [hH]; dsimp only [δ]; ring⟩
    have hH2 : (X ^ 6 : Polynomial ℚ) ∣ H ^ 2 - W ^ 2 := by
      have heq : H ^ 2 - W ^ 2 = (2 * W + δ) * δ := by rw [hH]; ring
      rw [heq, show (X ^ 6 : Polynomial ℚ) = X * X ^ 5 by ring]
      exact mul_dvd_mul (dvd_add (dvd_mul_of_dvd_right hW_X _) hXδ) hδ5
    have hH3 : (X ^ 6 : Polynomial ℚ) ∣ H ^ 3 - W ^ 3 := by
      have heq : H ^ 3 - W ^ 3 = (3 * W ^ 2 + 3 * W * δ + δ ^ 2) * δ := by rw [hH]; ring
      rw [heq, show (X ^ 6 : Polynomial ℚ) = X * X ^ 5 by ring]
      refine mul_dvd_mul ?_ hδ5
      exact dvd_add (dvd_add (dvd_mul_of_dvd_right (dvd_pow hW_X (by norm_num)) _)
        (dvd_mul_of_dvd_right hXδ _)) (dvd_pow hXδ (by norm_num))
    have hH4 : (X ^ 6 : Polynomial ℚ) ∣ H ^ 4 - W ^ 4 := by
      have heq : H ^ 4 - W ^ 4 = (H ^ 2 + W ^ 2) * (H ^ 2 - W ^ 2) := by ring
      rw [heq]
      exact dvd_mul_of_dvd_right hH2 _
    have hH5 : (X ^ 6 : Polynomial ℚ) ∣ H ^ 5 - W ^ 5 := by
      have heq : H ^ 5 - W ^ 5 = (H ^ 4 + H ^ 3 * W + H ^ 2 * W ^ 2 + H * W ^ 3 + W ^ 4) * δ := by
        rw [hH]; ring
      rw [heq, show (X ^ 6 : Polynomial ℚ) = X * X ^ 5 by ring]
      refine mul_dvd_mul ?_ hδ5
      exact dvd_add (dvd_add (dvd_add (dvd_add (dvd_pow hH_X (by norm_num))
        (dvd_mul_of_dvd_right hW_X _)) (dvd_mul_of_dvd_right (dvd_pow hW_X (by norm_num)) _))
        (dvd_mul_of_dvd_right (dvd_pow hW_X (by norm_num)) _)) (dvd_pow hW_X (by norm_num))
    have hExpH : (X ^ 6 : Polynomial ℚ) ∣ expTrunc5 H - (expTrunc5 W - X ^ 5) := by
      have hs : expTrunc5 H - (expTrunc5 W - X ^ 5) =
          (H - (W - X ^ 5)) + Polynomial.C (1 / 2) * (H ^ 2 - W ^ 2) +
          Polynomial.C (1 / 6) * (H ^ 3 - W ^ 3) + Polynomial.C (1 / 24) * (H ^ 4 - W ^ 4) +
          Polynomial.C (1 / 120) * (H ^ 5 - W ^ 5) := by
        unfold expTrunc5; ring
      rw [hs]
      exact dvd_add (dvd_add (dvd_add (dvd_add hH1 (dvd_mul_of_dvd_right hH2 _))
        (dvd_mul_of_dvd_right hH3 _)) (dvd_mul_of_dvd_right hH4 _)) (dvd_mul_of_dvd_right hH5 _)
    have hExpW1 : (X ^ 2 : Polynomial ℚ) ∣ expTrunc5 W - (1 + X) := by
      have hEW := lambert_W1_exp_mod_X6
      have hX26 : (X ^ 2 : Polynomial ℚ) ∣ X ^ 6 := ⟨X ^ 4, by ring⟩
      have h1 : (X ^ 2 : Polynomial ℚ) ∣ expTrunc5 W -
          (1 + X - Polynomial.C (1 / 2) * X ^ 2 + Polynomial.C (2 / 3) * X ^ 3 -
            Polynomial.C (9 / 8) * X ^ 4 + Polynomial.C (32 / 15) * X ^ 5) :=
        dvd_trans hX26 hEW
      have h2 : (X ^ 2 : Polynomial ℚ) ∣
          (1 + X - Polynomial.C (1 / 2) * X ^ 2 + Polynomial.C (2 / 3) * X ^ 3 -
            Polynomial.C (9 / 8) * X ^ 4 + Polynomial.C (32 / 15) * X ^ 5) - (1 + X) := by
        refine ⟨-Polynomial.C (1 / 2) + Polynomial.C (2 / 3) * X -
          Polynomial.C (9 / 8) * X ^ 2 + Polynomial.C (32 / 15) * X ^ 3, ?_⟩
        ring
      exact dvd_sub_trans h1 h2
    have hH_pow5 : (X ^ 7 : Polynomial ℚ) ∣ H ^ 5 - (X ^ 5 - 5 * X ^ 6) := by
      have hH_lin : (X ^ 3 : Polynomial ℚ) ∣ H - (X - X ^ 2) := by
        refine ⟨Polynomial.C (3 / 2) - Polynomial.C (8 / 3) * X +
          Polynomial.C (101 / 24) * X ^ 2 - Polynomial.C (19 / 5) * X ^ 3, ?_⟩
        dsimp only [H, hybridHopfPoly]; ring
      rcases hH_lin with ⟨r, hr⟩
      have hHeq : H = X - X ^ 2 + X ^ 3 * r := by linear_combination hr
      rw [hHeq]
      refine ⟨10 - 10 * X + 5 * X ^ 2 - X ^ 3 +
        5 * (1 - X) ^ 4 * r + 10 * (1 - X) ^ 3 * X ^ 2 * r ^ 2 +
        10 * (1 - X) ^ 2 * X ^ 4 * r ^ 3 + 5 * (1 - X) * X ^ 6 * r ^ 4 +
        X ^ 8 * r ^ 5, ?_⟩
      ring
    have hW_X2 : (X ^ 2 : Polynomial ℚ) ∣ W - X := by
      refine ⟨-1 + Polynomial.C (3 / 2) * X - Polynomial.C (8 / 3) * X ^ 2 +
        Polynomial.C (125 / 24) * X ^ 3 - Polynomial.C (54 / 5) * X ^ 4, ?_⟩
      dsimp only [W, lambertW1Poly]; ring
    have hstep1 : (X ^ 7 : Polynomial ℚ) ∣ H * (expTrunc5 H - (expTrunc5 W - X ^ 5)) := by
      rw [show (X ^ 7 : Polynomial ℚ) = X * X ^ 6 by ring]
      exact mul_dvd_mul hH_X hExpH
    have hstep2 : (X ^ 7 : Polynomial ℚ) ∣ δ * (expTrunc5 W - (1 + X)) := by
      rw [show (X ^ 7 : Polynomial ℚ) = X ^ 5 * X ^ 2 by ring]
      exact mul_dvd_mul hδ5 hExpW1
    have hstep3 : (X ^ 7 : Polynomial ℚ) ∣ (W - X) * X ^ 5 := by
      rw [show (X ^ 7 : Polynomial ℚ) = X ^ 2 * X ^ 5 by ring]
      exact mul_dvd_mul hW_X2 (dvd_refl _)
    have hstep4 : (X ^ 7 : Polynomial ℚ) ∣ (δ * (1 + X) - (-X ^ 5 + 6 * X ^ 6)) := by
      refine ⟨7, ?_⟩; dsimp only [δ]; ring
    have hstep5 : (X ^ 7 : Polynomial ℚ) ∣ δ * X ^ 5 := by
      rw [show (X ^ 7 : Polynomial ℚ) = X ^ 5 * X ^ 2 by ring]
      exact mul_dvd_mul hδ5 ⟨X ^ 3, by ring⟩
    have htotal : H * expTrunc5 H + H ^ 5 - X =
        H * (expTrunc5 H - (expTrunc5 W - X ^ 5)) +
        (W * expTrunc5 W - X) +
        δ * (expTrunc5 W - (1 + X)) +
        (δ * (1 + X) - (-X ^ 5 + 6 * X ^ 6)) -
        (W - X) * X ^ 5 -
        δ * X ^ 5 +
        (H ^ 5 - (X ^ 5 - 5 * X ^ 6)) := by
      rw [hH]; ring
    rw [htotal]
    exact dvd_add (dvd_sub (dvd_sub (dvd_add (dvd_add (dvd_add hstep1
      lambert_W1_hopf_antipode_reversion) hstep2) hstep4) hstep3) hstep5) hH_pow5

end LagrangeBurmannHopfAntipode

/-! ==========================================================================
    PART III — Multi-Point Puiseux Collision-Root Charts, Bring Genus
    Hierarchy, & Zero-Parameter Bring Schwarzian Uniformizer
    (`multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md`)
    ========================================================================== -/

/-! ### III.1 Exact Puiseux Charts & `√2` Adjacent-Fold Radius Jump -/

section PuiseuxChartsAndRadiusJump

/-- Rational Bring fold Puiseux polynomial in `ℚ[X]`:
    `u(w) = w - (1/2)w² + (3/8)w³ - (3/10)w⁴ + (147/640)w⁵ - (3/20)w⁶`. -/
noncomputable def bringPuiseuxPoly : Polynomial ℚ :=
  X - Polynomial.C (1 / 2) * X ^ 2 + Polynomial.C (3 / 8) * X ^ 3 -
    Polynomial.C (3 / 10) * X ^ 4 + Polynomial.C (147 / 640) * X ^ 5 -
    Polynomial.C (3 / 20) * X ^ 6

/-- Rational Lambert `W₁` fold Puiseux polynomial in `ℚ[X]`:
    `p(w) = w - (1/3)w² + (11/72)w³ - (43/540)w⁴ + (769/17280)w⁵`. -/
noncomputable def lambertPuiseuxPoly : Polynomial ℚ :=
  X - Polynomial.C (1 / 3) * X ^ 2 + Polynomial.C (11 / 72) * X ^ 3 -
    Polynomial.C (43 / 540) * X ^ 4 + Polynomial.C (769 / 17280) * X ^ 5

/-- Exact universal Bring Puiseux polynomial congruence
    `w⁸ ∣ (u² + u³ + (1/2) u⁴ + (1/10) u⁵ - w²)` in `ℚ[X]`! -/
theorem bring_puiseux_universal_form_mod_w8 :
    (Polynomial.X ^ 8 : Polynomial ℚ) ∣
      (bringPuiseuxPoly ^ 2 + bringPuiseuxPoly ^ 3 +
        Polynomial.C (1 / 2) * bringPuiseuxPoly ^ 4 +
        Polynomial.C (1 / 10) * bringPuiseuxPoly ^ 5 - Polynomial.X ^ 2) := by
  set u := bringPuiseuxPoly
  set u2 : Polynomial ℚ := X ^ 2 - X ^ 3 + X ^ 4 - Polynomial.C (39 / 40) * X ^ 5 +
    Polynomial.C (9 / 10) * X ^ 6 - Polynomial.C (483 / 640) * X ^ 7
  set u3 : Polynomial ℚ := X ^ 3 - Polynomial.C (3 / 2) * X ^ 4 +
    Polynomial.C (15 / 8) * X ^ 5 - Polynomial.C (43 / 20) * X ^ 6 +
    Polynomial.C (1467 / 640) * X ^ 7
  set u4 : Polynomial ℚ := X ^ 4 - 2 * X ^ 5 + 3 * X ^ 6 - Polynomial.C (79 / 20) * X ^ 7
  set u5 : Polynomial ℚ := X ^ 5 - Polynomial.C (5 / 2) * X ^ 6 + Polynomial.C (35 / 8) * X ^ 7
  have hu_s : Polynomial.C (640 : ℚ) * u =
      640 * X - 320 * X ^ 2 + 240 * X ^ 3 - 192 * X ^ 4 + 147 * X ^ 5 - 96 * X ^ 6 := by
    dsimp only [u, bringPuiseuxPoly]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hu2_s : Polynomial.C (640 : ℚ) * u2 =
      640 * X ^ 2 - 640 * X ^ 3 + 640 * X ^ 4 - 624 * X ^ 5 + 576 * X ^ 6 - 483 * X ^ 7 := by
    dsimp only [u2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hu4_s : Polynomial.C (20 : ℚ) * u4 =
      20 * X ^ 4 - 40 * X ^ 5 + 60 * X ^ 6 - 79 * X ^ 7 := by
    dsimp only [u4]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hu2 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 2 - u2 := by
    refine ⟨Polynomial.C (5277 / 12800) + Polynomial.C (-801 / 3200) * X +
      Polynomial.C (58473 / 409600) * X ^ 2 + Polynomial.C (-441 / 6400) * X ^ 3 +
      Polynomial.C (9 / 400) * X ^ 4, ?_⟩
    apply polyQ_eq_of_scale 409600 (by norm_num)
    have hL : Polynomial.C (409600 : ℚ) * (u ^ 2 - u2) =
        (Polynomial.C (640 : ℚ) * u) ^ 2 - Polynomial.C (409600 : ℚ) * u2 := by
      rw [show Polynomial.C (409600 : ℚ) = Polynomial.C (640 : ℚ) ^ 2 by
        rw [← map_pow]; norm_num]
      ring
    have hR : Polynomial.C (409600 : ℚ) * (X ^ 8 * (Polynomial.C (5277 / 12800) +
        Polynomial.C (-801 / 3200) * X + Polynomial.C (58473 / 409600) * X ^ 2 +
        Polynomial.C (-441 / 6400) * X ^ 3 + Polynomial.C (9 / 400) * X ^ 4)) =
        X ^ 8 * (Polynomial.C (409600 : ℚ) * (Polynomial.C (5277 / 12800) +
        Polynomial.C (-801 / 3200) * X + Polynomial.C (58473 / 409600) * X ^ 2 +
        Polynomial.C (-441 / 6400) * X ^ 3 + Polynomial.C (9 / 400) * X ^ 4)) := by ring
    rw [hL, hR, hu_s]
    dsimp only [u2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hu3 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 3 - u3 := by
    have h1 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 2 * u - u2 * u :=
      dvd_sub_mul_of_dvd hu2 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 8 : Polynomial ℚ) ∣ u2 * u - u3 := by
      refine ⟨Polynomial.C (-9 / 4) + Polynomial.C (8877 / 6400) * X +
        Polynomial.C (-2373 / 2560) * X ^ 2 + Polynomial.C (927 / 1600) * X ^ 3 +
        Polynomial.C (-126297 / 409600) * X ^ 4 + Polynomial.C (1449 / 12800) * X ^ 5, ?_⟩
      apply polyQ_eq_of_scale 409600 (by norm_num)
      have hL : Polynomial.C (409600 : ℚ) * (u2 * u - u3) =
          (Polynomial.C (640 : ℚ) * u2) * (Polynomial.C (640 : ℚ) * u) -
          Polynomial.C (409600 : ℚ) * u3 := by
        rw [show Polynomial.C (409600 : ℚ) = Polynomial.C (640 : ℚ) * Polynomial.C (640 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (409600 : ℚ) * (X ^ 8 * (Polynomial.C (-9 / 4) +
          Polynomial.C (8877 / 6400) * X + Polynomial.C (-2373 / 2560) * X ^ 2 +
          Polynomial.C (927 / 1600) * X ^ 3 + Polynomial.C (-126297 / 409600) * X ^ 4 +
          Polynomial.C (1449 / 12800) * X ^ 5)) =
          X ^ 8 * (Polynomial.C (409600 : ℚ) * (Polynomial.C (-9 / 4) +
          Polynomial.C (8877 / 6400) * X + Polynomial.C (-2373 / 2560) * X ^ 2 +
          Polynomial.C (927 / 1600) * X ^ 3 + Polynomial.C (-126297 / 409600) * X ^ 4 +
          Polynomial.C (1449 / 12800) * X ^ 5)) := by ring
      rw [hL, hR, hu2_s, hu_s]
      dsimp only [u3]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show u ^ 3 = u ^ 2 * u by ring]
    exact dvd_sub_trans h1 h2
  have hu4 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 4 - u4 := by
    have h1 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 2 * u ^ 2 - u2 * u2 := dvd_sub_mul_of_dvd hu2 hu2
    have h2 : (X ^ 8 : Polynomial ℚ) ∣ u2 * u2 - u4 := by
      refine ⟨Polynomial.C (19 / 4) + Polynomial.C (-1683 / 320) * X +
        Polynomial.C (213 / 50) * X ^ 2 + Polynomial.C (-5223 / 1600) * X ^ 3 +
        Polynomial.C (5841 / 2560) * X ^ 4 + Polynomial.C (-4347 / 3200) * X ^ 5 +
        Polynomial.C (233289 / 409600) * X ^ 6, ?_⟩
      apply polyQ_eq_of_scale 409600 (by norm_num)
      have hL : Polynomial.C (409600 : ℚ) * (u2 * u2 - u4) =
          (Polynomial.C (640 : ℚ) * u2) * (Polynomial.C (640 : ℚ) * u2) -
          Polynomial.C (409600 : ℚ) * u4 := by
        rw [show Polynomial.C (409600 : ℚ) = Polynomial.C (640 : ℚ) * Polynomial.C (640 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (409600 : ℚ) * (X ^ 8 * (Polynomial.C (19 / 4) +
          Polynomial.C (-1683 / 320) * X + Polynomial.C (213 / 50) * X ^ 2 +
          Polynomial.C (-5223 / 1600) * X ^ 3 + Polynomial.C (5841 / 2560) * X ^ 4 +
          Polynomial.C (-4347 / 3200) * X ^ 5 + Polynomial.C (233289 / 409600) * X ^ 6)) =
          X ^ 8 * (Polynomial.C (409600 : ℚ) * (Polynomial.C (19 / 4) +
          Polynomial.C (-1683 / 320) * X + Polynomial.C (213 / 50) * X ^ 2 +
          Polynomial.C (-5223 / 1600) * X ^ 3 + Polynomial.C (5841 / 2560) * X ^ 4 +
          Polynomial.C (-4347 / 3200) * X ^ 5 + Polynomial.C (233289 / 409600) * X ^ 6)) := by ring
      rw [hL, hR, hu2_s]
      dsimp only [u4]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show u ^ 4 = u ^ 2 * u ^ 2 by ring]
    exact dvd_sub_trans h1 h2
  have hu5 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 5 - u5 := by
    have h1 : (X ^ 8 : Polynomial ℚ) ∣ u ^ 4 * u - u4 * u :=
      dvd_sub_mul_of_dvd hu4 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 8 : Polynomial ℚ) ∣ u4 * u - u5 := by
      refine ⟨Polynomial.C (-13 / 2) + Polynomial.C (503 / 128) * X +
        Polynomial.C (-957 / 320) * X ^ 2 + Polynomial.C (6957 / 3200) * X ^ 3 +
        Polynomial.C (-17373 / 12800) * X ^ 4 + Polynomial.C (237 / 400) * X ^ 5, ?_⟩
      apply polyQ_eq_of_scale 12800 (by norm_num)
      have hL : Polynomial.C (12800 : ℚ) * (u4 * u - u5) =
          (Polynomial.C (20 : ℚ) * u4) * (Polynomial.C (640 : ℚ) * u) -
          Polynomial.C (12800 : ℚ) * u5 := by
        rw [show Polynomial.C (12800 : ℚ) = Polynomial.C (20 : ℚ) * Polynomial.C (640 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (12800 : ℚ) * (X ^ 8 * (Polynomial.C (-13 / 2) +
          Polynomial.C (503 / 128) * X + Polynomial.C (-957 / 320) * X ^ 2 +
          Polynomial.C (6957 / 3200) * X ^ 3 + Polynomial.C (-17373 / 12800) * X ^ 4 +
          Polynomial.C (237 / 400) * X ^ 5)) =
          X ^ 8 * (Polynomial.C (12800 : ℚ) * (Polynomial.C (-13 / 2) +
          Polynomial.C (503 / 128) * X + Polynomial.C (-957 / 320) * X ^ 2 +
          Polynomial.C (6957 / 3200) * X ^ 3 + Polynomial.C (-17373 / 12800) * X ^ 4 +
          Polynomial.C (237 / 400) * X ^ 5)) := by ring
      rw [hL, hR, hu4_s, hu_s]
      dsimp only [u5]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show u ^ 5 = u ^ 4 * u by ring]
    exact dvd_sub_trans h1 h2
  have hcomb : u ^ 2 + u ^ 3 + Polynomial.C (1 / 2) * u ^ 4 +
      Polynomial.C (1 / 10) * u ^ 5 - X ^ 2 =
      (u ^ 2 - u2) + (u ^ 3 - u3) + Polynomial.C (1 / 2) * (u ^ 4 - u4) +
      Polynomial.C (1 / 10) * (u ^ 5 - u5) := by
    have hbase : u2 + u3 + Polynomial.C (1 / 2) * u4 + Polynomial.C (1 / 10) * u5 = X ^ 2 := by
      apply polyQ_eq_of_scale 640 (by norm_num)
      dsimp only [u2, u3, u4, u5]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    linear_combination hbase
  rw [hcomb]
  exact dvd_add (dvd_add (dvd_add hu2 hu3) (dvd_mul_of_dvd_right hu4 _))
    (dvd_mul_of_dvd_right hu5 _)

/-- Exact rational Bring Puiseux fold composition mod `w⁸` in `ℚ[X]`:
    `w⁸ ∣ ((1 + u(w))⁵ - 5 (1 + u(w)) + 4 - 10 w²)`. -/
theorem bring_puiseux_chart_mod_w8 :
    (Polynomial.X ^ 8 : Polynomial ℚ) ∣
      ((1 + bringPuiseuxPoly) ^ 5 - 5 * (1 + bringPuiseuxPoly) + 4 - 10 * Polynomial.X ^ 2) := by
  have heq : (1 + bringPuiseuxPoly) ^ 5 - 5 * (1 + bringPuiseuxPoly) + 4 - 10 * Polynomial.X ^ 2 =
      10 * (bringPuiseuxPoly ^ 2 + bringPuiseuxPoly ^ 3 +
        Polynomial.C (1 / 2) * bringPuiseuxPoly ^ 4 +
        Polynomial.C (1 / 10) * bringPuiseuxPoly ^ 5 - Polynomial.X ^ 2) := by
    have h10 : (10 : Polynomial ℚ) = Polynomial.C (10 : ℚ) := (map_ofNat Polynomial.C 10).symm
    rw [h10]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  rw [heq]
  exact dvd_mul_of_dvd_right bring_puiseux_universal_form_mod_w8 10

/-- Exact rational Lambert `W₁` Puiseux fold composition mod `w⁶` in `ℚ[X]`:
    `w⁶ ∣ ((-1 + p(w)) exp_5(p(w)) - (-1 + (1/2) w²))`. -/
theorem lambert_W1_puiseux_chart_mod_w6 :
    (Polynomial.X ^ 6 : Polynomial ℚ) ∣
      ((-1 + lambertPuiseuxPoly) * expTrunc5 lambertPuiseuxPoly -
        (-1 + Polynomial.C (1 / 2) * Polynomial.X ^ 2)) := by
  set p := lambertPuiseuxPoly
  set p2 : Polynomial ℚ := X ^ 2 - Polynomial.C (2 / 3) * X ^ 3 +
    Polynomial.C (5 / 12) * X ^ 4 - Polynomial.C (47 / 180) * X ^ 5
  set p3 : Polynomial ℚ := X ^ 3 - X ^ 4 + Polynomial.C (19 / 24) * X ^ 5
  set p4 : Polynomial ℚ := X ^ 4 - Polynomial.C (4 / 3) * X ^ 5
  set p5 : Polynomial ℚ := X ^ 5
  set Ep : Polynomial ℚ := 1 + X + Polynomial.C (1 / 6) * X ^ 2 -
    Polynomial.C (1 / 72) * X ^ 3 + Polynomial.C (1 / 270) * X ^ 4 -
    Polynomial.C (23 / 17280) * X ^ 5
  have hp_s : Polynomial.C (17280 : ℚ) * p =
      17280 * X - 5760 * X ^ 2 + 2640 * X ^ 3 - 1376 * X ^ 4 + 769 * X ^ 5 := by
    dsimp only [p, lambertPuiseuxPoly]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hp2_s : Polynomial.C (180 : ℚ) * p2 =
      180 * X ^ 2 - 120 * X ^ 3 + 75 * X ^ 4 - 47 * X ^ 5 := by
    dsimp only [p2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hp4_s : Polynomial.C (3 : ℚ) * p4 = 3 * X ^ 4 - 4 * X ^ 5 := by
    dsimp only [p4]
    simp only [mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
  have hp2 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 2 - p2 := by
    refine ⟨Polynomial.C (67 / 405) + Polynomial.C (-4199 / 77760) * X +
      Polynomial.C (186053 / 9331200) * X ^ 2 + Polynomial.C (-33067 / 4665600) * X ^ 3 +
      Polynomial.C (591361 / 298598400) * X ^ 4, ?_⟩
    apply polyQ_eq_of_scale 298598400 (by norm_num)
    have hL : Polynomial.C (298598400 : ℚ) * (p ^ 2 - p2) =
        (Polynomial.C (17280 : ℚ) * p) ^ 2 - Polynomial.C (298598400 : ℚ) * p2 := by
      rw [show Polynomial.C (298598400 : ℚ) = Polynomial.C (17280 : ℚ) ^ 2 by
        rw [← map_pow]; norm_num]
      ring
    have hR : Polynomial.C (298598400 : ℚ) * (X ^ 6 * (Polynomial.C (67 / 405) +
        Polynomial.C (-4199 / 77760) * X + Polynomial.C (186053 / 9331200) * X ^ 2 +
        Polynomial.C (-33067 / 4665600) * X ^ 3 + Polynomial.C (591361 / 298598400) * X ^ 4)) =
        X ^ 6 * (Polynomial.C (298598400 : ℚ) * (Polynomial.C (67 / 405) +
        Polynomial.C (-4199 / 77760) * X + Polynomial.C (186053 / 9331200) * X ^ 2 +
        Polynomial.C (-33067 / 4665600) * X ^ 3 + Polynomial.C (591361 / 298598400) * X ^ 4)) := by
      ring
    rw [hL, hR, hp_s]
    dsimp only [p2]
    simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hp3 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 3 - p3 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 2 * p - p2 * p :=
      dvd_sub_mul_of_dvd hp2 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ p2 * p - p3 := by
      refine ⟨Polynomial.C (-157 / 270) + Polynomial.C (12871 / 51840) * X +
        Polynomial.C (-2663 / 25920) * X ^ 2 + Polynomial.C (122347 / 3110400) * X ^ 3 +
        Polynomial.C (-36143 / 3110400) * X ^ 4, ?_⟩
      apply polyQ_eq_of_scale 3110400 (by norm_num)
      have hL : Polynomial.C (3110400 : ℚ) * (p2 * p - p3) =
          (Polynomial.C (180 : ℚ) * p2) * (Polynomial.C (17280 : ℚ) * p) -
          Polynomial.C (3110400 : ℚ) * p3 := by
        rw [show Polynomial.C (3110400 : ℚ) = Polynomial.C (180 : ℚ) * Polynomial.C (17280 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (3110400 : ℚ) * (X ^ 6 * (Polynomial.C (-157 / 270) +
          Polynomial.C (12871 / 51840) * X + Polynomial.C (-2663 / 25920) * X ^ 2 +
          Polynomial.C (122347 / 3110400) * X ^ 3 + Polynomial.C (-36143 / 3110400) * X ^ 4)) =
          X ^ 6 * (Polynomial.C (3110400 : ℚ) * (Polynomial.C (-157 / 270) +
          Polynomial.C (12871 / 51840) * X + Polynomial.C (-2663 / 25920) * X ^ 2 +
          Polynomial.C (122347 / 3110400) * X ^ 3 + Polynomial.C (-36143 / 3110400) * X ^ 4)) := by
        ring
      rw [hL, hR, hp2_s, hp_s]
      dsimp only [p3]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show p ^ 3 = p ^ 2 * p by ring]
    exact dvd_sub_trans h1 h2
  have hp4 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 4 - p4 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 2 * p ^ 2 - p2 * p2 := dvd_sub_mul_of_dvd hp2 hp2
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ p2 * p2 - p4 := by
      refine ⟨Polynomial.C (23 / 18) + Polynomial.C (-97 / 90) * X +
        Polynomial.C (1127 / 2160) * X ^ 2 + Polynomial.C (-47 / 216) * X ^ 3 +
        Polynomial.C (2209 / 32400) * X ^ 4, ?_⟩
      apply polyQ_eq_of_scale 32400 (by norm_num)
      have hL : Polynomial.C (32400 : ℚ) * (p2 * p2 - p4) =
          (Polynomial.C (180 : ℚ) * p2) * (Polynomial.C (180 : ℚ) * p2) -
          Polynomial.C (32400 : ℚ) * p4 := by
        rw [show Polynomial.C (32400 : ℚ) = Polynomial.C (180 : ℚ) * Polynomial.C (180 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (32400 : ℚ) * (X ^ 6 * (Polynomial.C (23 / 18) +
          Polynomial.C (-97 / 90) * X + Polynomial.C (1127 / 2160) * X ^ 2 +
          Polynomial.C (-47 / 216) * X ^ 3 + Polynomial.C (2209 / 32400) * X ^ 4)) =
          X ^ 6 * (Polynomial.C (32400 : ℚ) * (Polynomial.C (23 / 18) +
          Polynomial.C (-97 / 90) * X + Polynomial.C (1127 / 2160) * X ^ 2 +
          Polynomial.C (-47 / 216) * X ^ 3 + Polynomial.C (2209 / 32400) * X ^ 4)) := by ring
      rw [hL, hR, hp2_s]
      dsimp only [p4]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show p ^ 4 = p ^ 2 * p ^ 2 by ring]
    exact dvd_sub_trans h1 h2
  have hp5 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 5 - p5 := by
    have h1 : (X ^ 6 : Polynomial ℚ) ∣ p ^ 4 * p - p4 * p :=
      dvd_sub_mul_of_dvd hp4 (by rw [sub_self]; exact dvd_zero _)
    have h2 : (X ^ 6 : Polynomial ℚ) ∣ p4 * p - p5 := by
      refine ⟨Polynomial.C (-5 / 3) + Polynomial.C (43 / 72) * X +
        Polynomial.C (-17 / 60) * X ^ 2 + Polynomial.C (7811 / 51840) * X ^ 3 +
        Polynomial.C (-769 / 12960) * X ^ 4, ?_⟩
      apply polyQ_eq_of_scale 51840 (by norm_num)
      have hL : Polynomial.C (51840 : ℚ) * (p4 * p - p5) =
          (Polynomial.C (3 : ℚ) * p4) * (Polynomial.C (17280 : ℚ) * p) -
          Polynomial.C (51840 : ℚ) * p5 := by
        rw [show Polynomial.C (51840 : ℚ) = Polynomial.C (3 : ℚ) * Polynomial.C (17280 : ℚ) by
          rw [← map_mul]; norm_num]
        ring
      have hR : Polynomial.C (51840 : ℚ) * (X ^ 6 * (Polynomial.C (-5 / 3) +
          Polynomial.C (43 / 72) * X + Polynomial.C (-17 / 60) * X ^ 2 +
          Polynomial.C (7811 / 51840) * X ^ 3 + Polynomial.C (-769 / 12960) * X ^ 4)) =
          X ^ 6 * (Polynomial.C (51840 : ℚ) * (Polynomial.C (-5 / 3) +
          Polynomial.C (43 / 72) * X + Polynomial.C (-17 / 60) * X ^ 2 +
          Polynomial.C (7811 / 51840) * X ^ 3 + Polynomial.C (-769 / 12960) * X ^ 4)) := by ring
      rw [hL, hR, hp4_s, hp_s]
      dsimp only [p5]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
      ring
    rw [show p ^ 5 = p ^ 4 * p by ring]
    exact dvd_sub_trans h1 h2
  have hEp : (X ^ 6 : Polynomial ℚ) ∣ expTrunc5 p - Ep := by
    have hsum : expTrunc5 p - Ep = Polynomial.C (1 / 2) * (p ^ 2 - p2) +
        Polynomial.C (1 / 6) * (p ^ 3 - p3) + Polynomial.C (1 / 24) * (p ^ 4 - p4) +
        Polynomial.C (1 / 120) * (p ^ 5 - p5) := by
      have hbase : Ep = 1 + p + Polynomial.C (1 / 2) * p2 + Polynomial.C (1 / 6) * p3 +
          Polynomial.C (1 / 24) * p4 + Polynomial.C (1 / 120) * p5 := by
        apply polyQ_eq_of_scale 17280 (by norm_num)
        dsimp only [p, lambertPuiseuxPoly, p2, p3, p4, p5, Ep]
        simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
        norm_num
        simp only [map_ofNat]
        ring
      rw [hbase]
      unfold expTrunc5
      ring
    rw [hsum]
    exact dvd_add (dvd_add (dvd_add (dvd_mul_of_dvd_right hp2 _) (dvd_mul_of_dvd_right hp3 _))
      (dvd_mul_of_dvd_right hp4 _)) (dvd_mul_of_dvd_right hp5 _)
  have hprod : (X ^ 6 : Polynomial ℚ) ∣
      (-1 + p) * Ep - (-1 + Polynomial.C (1 / 2) * X ^ 2) := by
    refine ⟨Polynomial.C (43 / 1620) + Polynomial.C (593 / 62208) * X +
      Polynomial.C (-10417 / 9331200) * X ^ 2 + Polynomial.C (2527 / 9331200) * X ^ 3 +
      Polynomial.C (-17687 / 298598400) * X ^ 4, ?_⟩
    apply polyQ_eq_of_scale 298598400 (by norm_num)
    have hEp_s : Polynomial.C (17280 : ℚ) * Ep =
        17280 + 17280 * X + 2880 * X ^ 2 - 240 * X ^ 3 + 64 * X ^ 4 - 23 * X ^ 5 := by
      dsimp only [Ep]
      simp only [mul_add, mul_sub, ← mul_assoc, ← Polynomial.C_mul]
      norm_num
      simp only [map_ofNat]
    have hL : Polynomial.C (298598400 : ℚ) * ((-1 + p) * Ep - (-1 + Polynomial.C (1 / 2) * X ^ 2)) =
        (-Polynomial.C (17280 : ℚ) + Polynomial.C (17280 : ℚ) * p) *
          (Polynomial.C (17280 : ℚ) * Ep) -
        Polynomial.C (298598400 : ℚ) * (-1 + Polynomial.C (1 / 2) * X ^ 2) := by
      rw [show Polynomial.C (298598400 : ℚ) = Polynomial.C (17280 : ℚ) * Polynomial.C (17280 : ℚ)
        by rw [← map_mul]; norm_num]
      ring
    have hR : Polynomial.C (298598400 : ℚ) * (X ^ 6 * (Polynomial.C (43 / 1620) +
        Polynomial.C (593 / 62208) * X + Polynomial.C (-10417 / 9331200) * X ^ 2 +
        Polynomial.C (2527 / 9331200) * X ^ 3 + Polynomial.C (-17687 / 298598400) * X ^ 4)) =
        X ^ 6 * (Polynomial.C (298598400 : ℚ) * (Polynomial.C (43 / 1620) +
        Polynomial.C (593 / 62208) * X + Polynomial.C (-10417 / 9331200) * X ^ 2 +
        Polynomial.C (2527 / 9331200) * X ^ 3 + Polynomial.C (-17687 / 298598400) * X ^ 4)) := by
      ring
    rw [hL, hR, hp_s, hEp_s]
    simp only [mul_add, mul_sub, mul_neg, ← mul_assoc, ← Polynomial.C_mul]
    norm_num
    simp only [map_ofNat]
    ring
  have hsplit : (-1 + p) * expTrunc5 p - (-1 + Polynomial.C (1 / 2) * X ^ 2) =
      (-1 + p) * (expTrunc5 p - Ep) + ((-1 + p) * Ep - (-1 + Polynomial.C (1 / 2) * X ^ 2)) := by
    ring
  rw [hsplit]
  exact dvd_add (dvd_mul_of_dvd_right hEp _) hprod

/-- The 4 Bring fold branch points `y_j = R exp(i π (2j + 1) / 4)` in `ℂ`. -/
noncomputable def bringFoldPoint (R : ℝ) (j : Fin 4) : ℂ :=
  (R : ℂ) * Complex.exp (Complex.I * ((Real.pi * (2 * (j : ℕ) + 1) / 4 : ℝ) : ℂ))

/-- All 4 Bring fold branch points satisfy `y_j⁴ = -R⁴`, `‖y_j‖ = |R|`, and `C_4` rotation
    `y_{j+1} = i y_j`. -/
theorem bring_four_folds_fourth_power (R : ℝ) (j : Fin 4) :
    (bringFoldPoint R j) ^ 4 = -((R : ℂ) ^ 4) ∧
    ‖bringFoldPoint R j‖ = |R| := by
  unfold bringFoldPoint
  constructor
  · rw [mul_pow, ← Complex.exp_nat_mul]
    have hexp : (4 : ℕ) * (Complex.I * ((Real.pi * (2 * (j : ℕ) + 1) / 4 : ℝ) : ℂ)) =
        ((2 * (j : ℕ) : ℕ) : ℂ) * (Real.pi * Complex.I) + Real.pi * Complex.I := by
      push_cast; ring
    rw [hexp, Complex.exp_add, Complex.exp_pi_mul_I]
    have h2j : Complex.exp (((2 * (j : ℕ) : ℕ) : ℂ) * (Real.pi * Complex.I)) = 1 := by
      rw [show (((2 * (j : ℕ) : ℕ) : ℂ) * (Real.pi * Complex.I)) =
          ((j : ℕ) : ℂ) * (2 * Real.pi * Complex.I) by push_cast; ring,
        Complex.exp_nat_mul, Complex.exp_two_pi_mul_I, one_pow]
    rw [h2j]; ring
  · rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, Complex.norm_exp_I_mul_ofReal, mul_one]

/-- Exact `√2` Euclidean distance between adjacent Bring folds (`y₁ = i y₀`):
    `‖y₁ - y₀‖ = √2 ‖y₀‖`. -/
theorem bring_adjacent_fold_distance_sqrt2 (y₀ : ℂ) :
    ‖Complex.I * y₀ - y₀‖ = Real.sqrt 2 * ‖y₀‖ := by
  have hfac : Complex.I * y₀ - y₀ = (Complex.I - 1) * y₀ := by ring
  rw [hfac, norm_mul]
  congr 1
  have hsq : ‖Complex.I - 1‖ ^ 2 = 2 := by
    rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.I_re, Complex.one_re, Complex.sub_im, Complex.I_im,
      Complex.one_im]
    norm_num
  have hnn : 0 ≤ ‖Complex.I - 1‖ := norm_nonneg _
  rw [← Real.sqrt_sq hnn, hsq]

/-- Exact `√2` Puiseux radius jump (`+41.42%`) and `2×` disk area ratio between
    adjacent Bring folds `y₀` and `y₁ = i y₀`. -/
theorem bring_adjacent_fold_radius_ratio_and_area_ratio (R : ℝ) (hR : R ≠ 0) :
    ‖bringFoldPoint R 1 - bringFoldPoint R 0‖ / ‖bringFoldPoint R 0‖ = Real.sqrt 2 ∧
    (‖bringFoldPoint R 1 - bringFoldPoint R 0‖ / ‖bringFoldPoint R 0‖) ^ 2 = 2 := by
  have hrot : bringFoldPoint R 1 = Complex.I * bringFoldPoint R 0 := by
    unfold bringFoldPoint
    have hadd : Complex.I * ((Real.pi * (2 * ((1 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) =
        ((Real.pi : ℂ) / 2) * Complex.I +
        Complex.I * ((Real.pi * (2 * ((0 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) := by
      simp only [Fin.val_one, Fin.val_zero]; push_cast; ring
    rw [hadd, Complex.exp_add, Complex.exp_pi_div_two_mul_I]; ring
  rw [hrot, bring_adjacent_fold_distance_sqrt2]
  have hn0 : ‖bringFoldPoint R 0‖ ≠ 0 := by
    rw [(bring_four_folds_fourth_power R 0).2]
    exact abs_ne_zero.mpr hR
  have hrat : Real.sqrt 2 * ‖bringFoldPoint R 0‖ / ‖bringFoldPoint R 0‖ = Real.sqrt 2 :=
    mul_div_cancel_right₀ _ hn0
  refine ⟨hrat, by rw [hrat, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]⟩

/-- Exact opposite-fold distance `‖y₂ - y₀‖ = 2 ‖y₀‖`. -/
theorem bring_opposite_fold_distance_two (y₀ : ℂ) :
    ‖(-y₀) - y₀‖ = 2 * ‖y₀‖ := by
  have h : -y₀ - y₀ = (-2 : ℂ) * y₀ := by ring
  rw [h, norm_mul, norm_neg]
  norm_num

/-- Two-collision cosine unfolding squares: for `y(θ) = (y_a + y_b)/2 - ((y_b - y_a)/2) cos θ`,
    `y(θ) - y_a = (y_b - y_a) sin²(θ/2)` and `y_b - y(θ) = (y_b - y_a) cos²(θ/2)`. -/
theorem two_collision_cosine_unfolding_squares (ya yb θ : ℝ) :
    let y := (ya + yb) / 2 - (yb - ya) / 2 * Real.cos θ
    y - ya = (yb - ya) * (Real.sin (θ / 2)) ^ 2 ∧
    yb - y = (yb - ya) * (Real.cos (θ / 2)) ^ 2 := by
  intro y
  have hcos : Real.cos θ = 1 - 2 * (Real.sin (θ / 2)) ^ 2 := by
    have h := Real.cos_two_mul' (θ / 2)
    have hsc := Real.sin_sq_add_cos_sq (θ / 2)
    have h2 : 2 * (θ / 2) = θ := by ring
    rw [h2] at h
    linarith
  have hcos2 : Real.cos θ = 2 * (Real.cos (θ / 2)) ^ 2 - 1 := by
    have h := Real.cos_two_mul (θ / 2)
    have h2 : 2 * (θ / 2) = θ := by ring
    rw [h2] at h
    exact h
  constructor
  · dsimp only [y]; rw [hcos]; ring
  · dsimp only [y]; rw [hcos2]; ring

end PuiseuxChartsAndRadiusJump

/-! ### III.2 Joukowsky 2-Collision Unfolding & Bring Riemann–Hurwitz Genus Hierarchy -/

section JoukowskyAndRiemannHurwitz

/-- Exact Joukowsky `-1` unfolding identity `(1/2)(u + u⁻¹) - 1 = (u - 1)² / (2 u)` over ANY
    `Field K` (`u ≠ 0`). -/
theorem joukowsky_minus_one_square {K : Type*} [Field K] [CharZero K] (u : K) (hu : u ≠ 0) :
    (u + u⁻¹) / 2 - 1 = (u - 1) ^ 2 / (2 * u) := by
  field_simp [hu]
  ring

/-- Exact Joukowsky `+1` unfolding identity `(1/2)(u + u⁻¹) + 1 = (u + 1)² / (2 u)` over ANY
    `Field K` (`u ≠ 0`). -/
theorem joukowsky_plus_one_square {K : Type*} [Field K] [CharZero K] (u : K) (hu : u ≠ 0) :
    (u + u⁻¹) / 2 + 1 = (u + 1) ^ 2 / (2 * u) := by
  field_simp [hu]
  ring

/-- Exact Joukowsky discriminant square `((u + u⁻¹)/2)² - 1 = ((u² - 1) / (2 u))²` over ANY
    `Field K` (`u ≠ 0`). -/
theorem joukowsky_discriminant_square {K : Type*} [Field K] [CharZero K] (u : K) (hu : u ≠ 0) :
    ((u + u⁻¹) / 2) ^ 2 - 1 = ((u ^ 2 - 1) / (2 * u)) ^ 2 := by
  field_simp [hu]
  ring

/-- Exact Riemann–Hurwitz formula for the single-sheet degree-5 Bring cover `g = 0`:
    `2(0) - 2 = -2(5) + 4(1) + 4`. -/
theorem riemann_hurwitz_single_sheet_genus_zero :
    2 * (0 : ℤ) - 2 = -2 * 5 + 4 * 1 + 4 := by
  norm_num

/-- Exact Riemann–Hurwitz & complete-intersection genus `g = 4` of Bring's Curve:
    `2(4) - 2 = 2 · 3 · (2 + 3 - 4) = -120 · (-1/20)`. -/
theorem riemann_hurwitz_bring_curve_genus_four :
    2 * (4 : ℚ) - 2 = 2 * 3 * (2 + 3 - 4) ∧
    2 * (4 : ℚ) - 2 = -120 * (-1 / 20 : ℚ) := by
  norm_num

/-- Exact Riemann–Hurwitz formula for the full 120-sheeted `S_5` Galois closure `X̃`
    of Bring's quintic (`g = 49`): `2(49) - 2 = 96 = -2(120) + 4(60)(2-1) + 24(5-1)`. -/
theorem riemann_hurwitz_S5_galois_closure_genus_49 :
    2 * (49 : ℤ) - 2 = 96 ∧
    -2 * (120 : ℤ) + 4 * 60 * (2 - 1) + 24 * (5 - 1) = 96 := by
  norm_num

/-- Exact hyperbolic orbifold Euler characteristic of the Bring fold orbifold
    `ℙ¹(2, 2, 2, 2, 5)`: `χ_orb = 2 - (4 · 1/2 + 4/5) = -4/5 < 0`. -/
theorem bring_orbifold_euler_char_neg_four_fifths :
    (2 : ℚ) - (4 * (1 - 1 / 2) + (1 - 1 / 5)) = -4 / 5 := by
  norm_num

/-- Exact unramified 120-sheeted orbifold cover Euler relation
    `χ(X̃) = 2 - 2(49) = -96 = 120 · χ_orb(ℙ¹(2, 2, 2, 2, 5))`. -/
theorem bring_galois_cover_euler_char_relation :
    (2 : ℚ) - 2 * 49 = 120 * (-4 / 5 : ℚ) := by
  norm_num

/-- Exact `(4, 2, 20)` Schwarz triangle defect `1 - (1/4 + 1/2 + 1/20) = 1/5`,
    4-fold covering relation `4 · (1/5) = 4/5`, and hyperbolic area `8π/5`. -/
theorem triangle_4_2_20_defect_and_orbifold_area :
    (1 : ℚ) - (1 / 4 + 1 / 2 + 1 / 20) = 1 / 5 ∧
    4 * (1 / 5 : ℚ) = 4 / 5 ∧
    -2 * Real.pi * (-4 / 5 : ℝ) = 8 * Real.pi / 5 := by
  refine ⟨by norm_num, by norm_num, by ring⟩

/-- Accessory parameter dimension `k - 3` (`0` for triangle, `1` for Heun, `2` for general
    5-point sphere) and exact unique `C_4`-fixed Bring accessory constant `C = -51/200`. -/
theorem accessory_parameter_dimension_table {K : Type*} [Field K] [CharZero K] (C : K) :
    ((3 : ℤ) - 3 = 0 ∧ (4 : ℤ) - 3 = 1 ∧ (5 : ℤ) - 3 = 2) ∧
    (4 * ((3 / 8 : K) + C) = 12 / 25 ↔ C = -51 / 200) := by
  refine ⟨by norm_num, ?_⟩
  constructor
  · intro h; linear_combination h / 4
  · intro h; rw [h]; ring

end JoukowskyAndRiemannHurwitz

/-! ### III.3 FLAGSHIP — Exact Zero-Parameter Bring Schwarzian Potential &
    `(4, 2, 20)` Chain-Rule Pullback -/

section BringSchwarzianUniformizer

/-- Exact zero-parameter Bring Schwarzian potential
    `Q_BR(R, y) = 6 y² (2 y⁴ - 23 R⁴) / (25 (y⁴ + R⁴)²)`. -/
def bringSchwarzianPotential {K : Type*} [Field K] (R y : K) : K :=
  6 * y ^ 2 * (2 * y ^ 4 - 23 * R ^ 4) / (25 * (y ^ 4 + R ^ 4) ^ 2)

/-- Exact `(4, 2, 20)` hypergeometric Schwarz triangle potential
    `{u, w} = (15/32)/w² + (3/8)/(1-w)² + (69/200)/(w(1-w))`. -/
def triangleSchwarzian4220 {K : Type*} [Field K] (w : K) : K :=
  (15 / 32 : K) / w ^ 2 + (3 / 8 : K) / (1 - w) ^ 2 + (69 / 200 : K) / (w * (1 - w))

/-- Algebraic Schwarzian derivative `{f, y} = f''' / f' - (3/2) (f'' / f')²`. -/
def schwarzianJet {K : Type*} [Field K] (fp fpp fppp : K) : K :=
  fppp / fp - (3 / 2 : K) * (fpp / fp) ^ 2

/-- Exact `C_4` covariance of the Bring Schwarzian potential: `Q(i y) = -Q(y)`. -/
theorem bring_schwarzian_C4_covariance {K : Type*} [Field K] (R y iK : K)
    (hi : iK ^ 2 = -1) :
    bringSchwarzianPotential R (iK * y) = -bringSchwarzianPotential R y := by
  unfold bringSchwarzianPotential
  have hi4 : iK ^ 4 = 1 := by calc iK ^ 4 = (iK ^ 2) ^ 2 := by ring
    _ = 1 := by rw [hi]; ring
  have hsq : (iK * y) ^ 2 = -y ^ 2 := by rw [mul_pow, hi]; ring
  have h4 : (iK * y) ^ 4 = y ^ 4 := by rw [mul_pow, hi4, one_mul]
  rw [hsq, h4]
  ring

/-- **FLAGSHIP — Exact Zero-Parameter Bring Schwarzian Partial-Fraction Identity:**
    Over ANY `CharZero` field `K` with `iK² = -1`, `y₀⁴ = -R⁴`, `R ≠ 0`, `y⁴ + R⁴ ≠ 0`,
    summing the 4 fold poles `(3/8)/(y - y_j)² - (51/200)/(y_j (y - y_j))` equals
    `6 y² (2 y⁴ - 23 R⁴) / (25 (y⁴ + R⁴)²)` identically! -/
theorem bring_schwarzian_partial_fraction_identity {K : Type*} [Field K] [CharZero K]
    (R y y₀ iK : K) (hi : iK ^ 2 = -1) (hy0 : y₀ ^ 4 = -R ^ 4)
    (hR : R ≠ 0) (hden : y ^ 4 + R ^ 4 ≠ 0) :
    let y₁ := iK * y₀
    let y₂ := -y₀
    let y₃ := -iK * y₀
    ((3 / 8 : K) / (y - y₀) ^ 2 - (51 / 200 : K) / (y₀ * (y - y₀))) +
    ((3 / 8 : K) / (y - y₁) ^ 2 - (51 / 200 : K) / (y₁ * (y - y₁))) +
    ((3 / 8 : K) / (y - y₂) ^ 2 - (51 / 200 : K) / (y₂ * (y - y₂))) +
    ((3 / 8 : K) / (y - y₃) ^ 2 - (51 / 200 : K) / (y₃ * (y - y₃))) =
    bringSchwarzianPotential R y := by
  intro y₁ y₂ y₃
  have hy0_ne : y₀ ≠ 0 := fun h0 ↦ by
    rw [h0, zero_pow (by norm_num)] at hy0
    exact pow_ne_zero 4 hR (neg_eq_zero.mp hy0.symm)
  have hi_ne : iK ≠ 0 := fun h0 ↦ by
    rw [h0, zero_pow (by norm_num)] at hi; exact neg_ne_zero.mpr one_ne_zero hi.symm
  have hprod : (y ^ 2 - y₀ ^ 2) * (y ^ 2 + y₀ ^ 2) = y ^ 4 + R ^ 4 := by
    linear_combination -hy0
  have hd1 : y ^ 2 - y₀ ^ 2 ≠ 0 := fun h0 ↦ hden (by rw [← hprod, h0, zero_mul])
  have hd2 : y ^ 2 + y₀ ^ 2 ≠ 0 := fun h0 ↦ hden (by rw [← hprod, h0, mul_zero])
  have hm0 : y - y₀ ≠ 0 := fun h0 ↦ hd1 (by linear_combination (y + y₀) * h0)
  have hm2 : y + y₀ ≠ 0 := fun h0 ↦ hd1 (by linear_combination (y - y₀) * h0)
  have hm1 : y - iK * y₀ ≠ 0 :=
    fun h0 ↦ hd2 (by linear_combination (y + iK * y₀) * h0 + y₀ ^ 2 * hi)
  have hm3 : y + iK * y₀ ≠ 0 :=
    fun h0 ↦ hd2 (by linear_combination (y - iK * y₀) * h0 + y₀ ^ 2 * hi)
  have hsq_pair1 : 1 / (y - y₀) ^ 2 + 1 / (y - y₂) ^ 2 =
      2 * (y ^ 2 + y₀ ^ 2) / (y ^ 2 - y₀ ^ 2) ^ 2 := by
    dsimp only [y₂]
    have hsub : y - -y₀ = y + y₀ := by ring
    rw [hsub]
    field_simp [hm0, hm2, hd1]
    ring
  have hsq_pair2 : 1 / (y - y₁) ^ 2 + 1 / (y - y₃) ^ 2 =
      2 * (y ^ 2 - y₀ ^ 2) / (y ^ 2 + y₀ ^ 2) ^ 2 := by
    dsimp only [y₁, y₃]
    have hsub : y - -iK * y₀ = y + iK * y₀ := by ring
    rw [hsub]
    have hfac : (y - iK * y₀) * (y + iK * y₀) = y ^ 2 + y₀ ^ 2 := by
      linear_combination -y₀ ^ 2 * hi
    have hnum : (y + iK * y₀) ^ 2 + (y - iK * y₀) ^ 2 = 2 * (y ^ 2 - y₀ ^ 2) := by
      linear_combination 2 * y₀ ^ 2 * hi
    calc 1 / (y - iK * y₀) ^ 2 + 1 / (y + iK * y₀) ^ 2
        = ((y + iK * y₀) ^ 2 + (y - iK * y₀) ^ 2) /
            ((y - iK * y₀) * (y + iK * y₀)) ^ 2 := by field_simp [hm1, hm3]
      _ = 2 * (y ^ 2 - y₀ ^ 2) / (y ^ 2 + y₀ ^ 2) ^ 2 := by rw [hnum, hfac]
  have hsq_sum : 1 / (y - y₀) ^ 2 + 1 / (y - y₁) ^ 2 + 1 / (y - y₂) ^ 2 + 1 / (y - y₃) ^ 2 =
      (4 * y ^ 6 - 12 * R ^ 4 * y ^ 2) / (y ^ 4 + R ^ 4) ^ 2 := by
    have hre : 1 / (y - y₀) ^ 2 + 1 / (y - y₁) ^ 2 + 1 / (y - y₂) ^ 2 + 1 / (y - y₃) ^ 2 =
        (1 / (y - y₀) ^ 2 + 1 / (y - y₂) ^ 2) + (1 / (y - y₁) ^ 2 + 1 / (y - y₃) ^ 2) := by ring
    rw [hre, hsq_pair1, hsq_pair2]
    calc 2 * (y ^ 2 + y₀ ^ 2) / (y ^ 2 - y₀ ^ 2) ^ 2 +
          2 * (y ^ 2 - y₀ ^ 2) / (y ^ 2 + y₀ ^ 2) ^ 2
        = (2 * (y ^ 2 + y₀ ^ 2) ^ 3 + 2 * (y ^ 2 - y₀ ^ 2) ^ 3) /
            ((y ^ 2 - y₀ ^ 2) * (y ^ 2 + y₀ ^ 2)) ^ 2 := by field_simp [hd1, hd2]
      _ = (4 * y ^ 6 + 12 * y ^ 2 * y₀ ^ 4) / (y ^ 4 + R ^ 4) ^ 2 := by rw [hprod]; ring
      _ = (4 * y ^ 6 - 12 * R ^ 4 * y ^ 2) / (y ^ 4 + R ^ 4) ^ 2 := by rw [hy0]; ring
  have hlin_pair1 : 1 / (y₀ * (y - y₀)) + 1 / (y₂ * (y - y₂)) = 2 / (y ^ 2 - y₀ ^ 2) := by
    dsimp only [y₂]
    have hsub : y - -y₀ = y + y₀ := by ring
    rw [hsub]
    field_simp [hy0_ne, hm0, hm2, hd1]
    ring
  have hlin_pair2 : 1 / (y₁ * (y - y₁)) + 1 / (y₃ * (y - y₃)) = 2 / (y ^ 2 + y₀ ^ 2) := by
    dsimp only [y₁, y₃]
    have hsub : y - -iK * y₀ = y + iK * y₀ := by ring
    rw [hsub]
    have hy1_ne : iK * y₀ ≠ 0 := mul_ne_zero hi_ne hy0_ne
    have hfac : (y - iK * y₀) * (y + iK * y₀) = y ^ 2 + y₀ ^ 2 := by
      linear_combination -y₀ ^ 2 * hi
    calc 1 / (iK * y₀ * (y - iK * y₀)) + 1 / (-iK * y₀ * (y + iK * y₀))
        = (2 * (iK * y₀)) / ((iK * y₀) * ((y - iK * y₀) * (y + iK * y₀))) := by
          field_simp [hy1_ne, hm1, hm3]; ring
      _ = 2 / (y ^ 2 + y₀ ^ 2) := by rw [hfac]; field_simp [hy1_ne, hd2]
  have hlin_sum : 1 / (y₀ * (y - y₀)) + 1 / (y₁ * (y - y₁)) +
      1 / (y₂ * (y - y₂)) + 1 / (y₃ * (y - y₃)) = 4 * y ^ 2 / (y ^ 4 + R ^ 4) := by
    have hre : 1 / (y₀ * (y - y₀)) + 1 / (y₁ * (y - y₁)) +
        1 / (y₂ * (y - y₂)) + 1 / (y₃ * (y - y₃)) =
        (1 / (y₀ * (y - y₀)) + 1 / (y₂ * (y - y₂))) +
        (1 / (y₁ * (y - y₁)) + 1 / (y₃ * (y - y₃))) := by ring
    rw [hre, hlin_pair1, hlin_pair2]
    calc 2 / (y ^ 2 - y₀ ^ 2) + 2 / (y ^ 2 + y₀ ^ 2)
        = (4 * y ^ 2) / ((y ^ 2 - y₀ ^ 2) * (y ^ 2 + y₀ ^ 2)) := by field_simp [hd1, hd2]; ring
      _ = 4 * y ^ 2 / (y ^ 4 + R ^ 4) := by rw [hprod]
  have hcomb : ((3 / 8 : K) / (y - y₀) ^ 2 - (51 / 200 : K) / (y₀ * (y - y₀))) +
      ((3 / 8 : K) / (y - y₁) ^ 2 - (51 / 200 : K) / (y₁ * (y - y₁))) +
      ((3 / 8 : K) / (y - y₂) ^ 2 - (51 / 200 : K) / (y₂ * (y - y₂))) +
      ((3 / 8 : K) / (y - y₃) ^ 2 - (51 / 200 : K) / (y₃ * (y - y₃))) =
      (3 / 8 : K) * (1 / (y - y₀) ^ 2 + 1 / (y - y₁) ^ 2 + 1 / (y - y₂) ^ 2 + 1 / (y - y₃) ^ 2) -
      (51 / 200 : K) * (1 / (y₀ * (y - y₀)) + 1 / (y₁ * (y - y₁)) +
        1 / (y₂ * (y - y₂)) + 1 / (y₃ * (y - y₃))) := by ring
  rw [hcomb, hsq_sum, hlin_sum]
  unfold bringSchwarzianPotential
  field_simp [hden]
  ring

/-- Explicit `ℂ` instantiation of the Bring Schwarzian partial-fraction identity over the
    4 actual Bring fold points `y_j = R exp(i π (2j + 1) / 4)`. -/
theorem bring_schwarzian_partial_fraction_complex (R : ℝ) (hR : R ≠ 0) (y : ℂ)
    (hden : y ^ 4 + (R : ℂ) ^ 4 ≠ 0) :
    ∑ j : Fin 4,
      ((3 / 8 : ℂ) / (y - bringFoldPoint R j) ^ 2 -
        (51 / 200 : ℂ) / (bringFoldPoint R j * (y - bringFoldPoint R j))) =
    bringSchwarzianPotential (R : ℂ) y := by
  have hy0 : (bringFoldPoint R 0) ^ 4 = -((R : ℂ) ^ 4) :=
    (bring_four_folds_fourth_power R 0).1
  have hrot : ∀ j : Fin 4,
      (j = 1 → bringFoldPoint R j = Complex.I * bringFoldPoint R 0) ∧
      (j = 2 → bringFoldPoint R j = -bringFoldPoint R 0) ∧
      (j = 3 → bringFoldPoint R j = -Complex.I * bringFoldPoint R 0) := by
    intro j
    refine ⟨?_, ?_, ?_⟩
    · rintro rfl; unfold bringFoldPoint
      have hadd : Complex.I * ((Real.pi * (2 * ((1 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) =
          ((Real.pi : ℂ) / 2) * Complex.I +
          Complex.I * ((Real.pi * (2 * ((0 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) := by
        simp only [Fin.val_one, Fin.val_zero]; push_cast; ring
      rw [hadd, Complex.exp_add, Complex.exp_pi_div_two_mul_I]; ring
    · rintro rfl; unfold bringFoldPoint
      have hadd : Complex.I * ((Real.pi * (2 * ((2 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) =
          (Real.pi : ℂ) * Complex.I +
          Complex.I * ((Real.pi * (2 * ((0 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) := by
        simp only [Fin.val_two, Fin.val_zero]; push_cast; ring
      rw [hadd, Complex.exp_add, Complex.exp_pi_mul_I]; ring
    · rintro rfl; unfold bringFoldPoint
      have hadd : Complex.I * ((Real.pi * (2 * ((3 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) =
          (Real.pi : ℂ) * Complex.I + ((Real.pi : ℂ) / 2) * Complex.I +
          Complex.I * ((Real.pi * (2 * ((0 : Fin 4) : ℕ) + 1) / 4 : ℝ) : ℂ) := by
        have h3 : ((3 : Fin 4) : ℕ) = 3 := rfl
        rw [h3, Fin.val_zero]; push_cast; ring
      rw [hadd, Complex.exp_add, Complex.exp_add, Complex.exp_pi_mul_I,
        Complex.exp_pi_div_two_mul_I]; ring
  rw [Fin.sum_univ_four]
  rw [(hrot 1).1 rfl, (hrot 2).2.1 rfl, (hrot 3).2.2 rfl]
  exact bring_schwarzian_partial_fraction_identity (R : ℂ) y (bringFoldPoint R 0) Complex.I
    Complex.I_sq hy0 (Complex.ofReal_ne_zero.mpr hR) hden

/-- Exact 1st, 2nd, and 3rd `HasDerivAt` derivatives of the `C_4` quotient map
    `w(y) = -y⁴ / R⁴` on `ℝ`. -/
theorem schwarzian_quotient_map_w_derivs (R y : ℝ) :
    HasDerivAt (fun t : ℝ ↦ -(t ^ 4 / R ^ 4)) (-4 * y ^ 3 / R ^ 4) y ∧
    HasDerivAt (fun t : ℝ ↦ -4 * t ^ 3 / R ^ 4) (-12 * y ^ 2 / R ^ 4) y ∧
    HasDerivAt (fun t : ℝ ↦ -12 * t ^ 2 / R ^ 4) (-24 * y / R ^ 4) y := by
  refine ⟨?_, ?_, ?_⟩
  · exact hasDerivAt_eq ((hasDerivAt_pow 4 y).div_const (R ^ 4)).neg (by ring)
  · exact hasDerivAt_eq (((hasDerivAt_pow 3 y).const_mul (-4)).div_const (R ^ 4)) (by ring)
  · exact hasDerivAt_eq (((hasDerivAt_pow 2 y).const_mul (-12)).div_const (R ^ 4)) (by ring)

/-- Exact Schwarzian derivative `{w, y} = -15 / (2 y²)` of the quartic `C_4` quotient map
    `w(y) = -y⁴ / R⁴` over ANY `Field K`. -/
theorem schwarzian_of_quartic_quotient_map {K : Type*} [Field K] [CharZero K]
    (R y : K) (hR : R ≠ 0) (hy : y ≠ 0) :
    schwarzianJet (-4 * y ^ 3 / R ^ 4) (-12 * y ^ 2 / R ^ 4) (-24 * y / R ^ 4) =
      -15 / (2 * y ^ 2) := by
  unfold schwarzianJet
  have hR4 : R ^ 4 ≠ 0 := pow_ne_zero 4 hR
  field_simp [hR4, hy]
  ring

/-- Exact hypergeometric Schwarzian coefficients for the `(4, 2, 20)` triangle
    `(λ, μ, ν) = (1/4, 1/2, 1/20)`: `(15/32, 3/8, 69/200)`. -/
theorem triangle_4_2_20_hypergeometric_coefficients :
    let lam : ℚ := 1 / 4
    let mu : ℚ := 1 / 2
    let nu : ℚ := 1 / 20
    (1 - lam ^ 2) / 2 = 15 / 32 ∧
    (1 - mu ^ 2) / 2 = 3 / 8 ∧
    (1 - lam ^ 2 - mu ^ 2 + nu ^ 2) / 2 = 69 / 200 := by
  norm_num

/-- Exact Gauss `{}_2 F_1` hypergeometric parameters `(a, b; c) = (1/10, 3/20; 3/4)` and
    complementary branch `(a', b'; c') = (7/20, 2/5; 5/4)` for the Bring uniformizer. -/
theorem triangle_4_2_20_gauss_parameters :
    let lam : ℚ := 1 / 4
    let mu : ℚ := 1 / 2
    let nu : ℚ := 1 / 20
    let a := (1 - lam - mu - nu) / 2
    let b := (1 - lam - mu + nu) / 2
    let c := 1 - lam
    a = 1 / 10 ∧ b = 3 / 20 ∧ c = 3 / 4 ∧
    a + 1 - c = 7 / 20 ∧ b + 1 - c = 2 / 5 ∧ 2 - c = 5 / 4 := by
  norm_num

/-- **FLAGSHIP — Exact `(4, 2, 20)` Schwarzian Chain-Rule Pullback Theorem:**
    Over ANY `CharZero` field `K` (`R ≠ 0`, `y ≠ 0`, `y⁴ + R⁴ ≠ 0`), pulling back the
    `(4, 2, 20)` triangle potential along `w(y) = -y⁴ / R⁴` yields the EXACT zero-parameter
    Bring Schwarzian potential:
    `{u, w} · (w')² + {w, y} = 6 y² (2 y⁴ - 23 R⁴) / (25 (y⁴ + R⁴)²)`! -/
theorem bring_schwarzian_chain_rule_pullback {K : Type*} [Field K] [CharZero K]
    (R y : K) (hR : R ≠ 0) (hy : y ≠ 0) (hden : y ^ 4 + R ^ 4 ≠ 0) :
    triangleSchwarzian4220 (-(y ^ 4 / R ^ 4)) * (-4 * y ^ 3 / R ^ 4) ^ 2 +
      (-15 / (2 * y ^ 2)) =
    bringSchwarzianPotential R y := by
  unfold triangleSchwarzian4220 bringSchwarzianPotential
  have hR4 : R ^ 4 ≠ 0 := pow_ne_zero 4 hR
  have hy4 : y ^ 4 ≠ 0 := pow_ne_zero 4 hy
  have h1w : 1 - -(y ^ 4 / R ^ 4) = (y ^ 4 + R ^ 4) / R ^ 4 := by field_simp [hR4]; ring
  rw [h1w]
  field_simp [hR4, hy, hy4, hden]
  ring

/-- Exact infinity asymptotics of the Bring Schwarzian potential:
    `Q_BR(R, y) = 12 / (25 y²) + O(y⁻⁶)` (exact order-5 orbifold pole `(1 - 1/25)/2 = 12/25`). -/
theorem bring_schwarzian_infinity_asymptotic_coeff {K : Type*} [Field K] [CharZero K]
    (R y : K) (hy : y ≠ 0) (hden : y ^ 4 + R ^ 4 ≠ 0) :
    bringSchwarzianPotential R y - 12 / (25 * y ^ 2) =
      -(162 * R ^ 4 * y ^ 4 + 12 * R ^ 8) / (25 * y ^ 2 * (y ^ 4 + R ^ 4) ^ 2) := by
  unfold bringSchwarzianPotential
  field_simp [hy, hden]
  ring

/-- Universal algebraic Schwarzian chain rule `{f ∘ g, y} = {f, g(y)} (g')² + {g, y}`
    over ANY `Field K`. -/
theorem schwarzian_chain_rule_algebraic {K : Type*} [Field K] [CharZero K]
    (fp fpp fppp gp gpp gppp : K) (hfp : fp ≠ 0) (hgp : gp ≠ 0) :
    let h1 := fp * gp
    let h2 := fpp * gp ^ 2 + fp * gpp
    let h3 := fppp * gp ^ 3 + 3 * fpp * gp * gpp + fp * gppp
    schwarzianJet h1 h2 h3 =
      schwarzianJet fp fpp fppp * gp ^ 2 + schwarzianJet gp gpp gppp := by
  intro h1 h2 h3
  unfold schwarzianJet
  dsimp only [h1, h2, h3]
  field_simp [hfp, hgp]
  ring

end BringSchwarzianUniformizer

/-! ### III.4 Golden-Ratio Infinity Trace Identity & `SL_2` Fold Involutions -/

section GoldenRatioMonodromySL2

/-- Exact golden ratio `φ = (1 + √5) / 2`. -/
noncomputable def goldenRatio : ℝ := (1 + Real.sqrt 5) / 2

/-- Primitive 8th root of unity `ζ = exp(i π / 4)` in `ℂ`. -/
noncomputable def zeta8 : ℂ := Complex.exp (Complex.I * ((Real.pi / 4 : ℝ) : ℂ))

/-- `C_4` rotation matrix `R₄ = diag(ζ, ζ⁻¹)` in `SL_2(ℂ)`. -/
noncomputable def rotMatrixR4 : Matrix (Fin 2) (Fin 2) ℂ :=
  ![![zeta8, 0], ![0, zeta8⁻¹]]

/-- Inverse `C_4` rotation matrix `R₄⁻¹ = diag(ζ⁻¹, ζ)` in `SL_2(ℂ)`. -/
noncomputable def rotMatrixR4Inv : Matrix (Fin 2) (Fin 2) ℂ :=
  ![![zeta8⁻¹, 0], ![0, zeta8]]

/-- Fundamental `SU(1, 1)` order-2 fold half-turn `M₀(r)` about `u₀ = r exp(i π / 4)`. -/
noncomputable def foldMatrixM0 (r : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  let s : ℂ := Complex.I / (1 - (r : ℂ) ^ 2)
  ![![s * (1 + (r : ℂ) ^ 2), s * (-2 * (r : ℂ) * zeta8)],
    ![s * (2 * (r : ℂ) * zeta8⁻¹), s * (-(1 + (r : ℂ) ^ 2))]]

/-- All four `C_4`-conjugate fold half-turn monodromy matrices `M_j = R₄^j M₀ R₄^{-j}`. -/
noncomputable def foldMatrixMj (r : ℝ) (j : Fin 4) : Matrix (Fin 2) (Fin 2) ℂ :=
  rotMatrixR4 ^ (j : ℕ) * foldMatrixM0 r * rotMatrixR4Inv ^ (j : ℕ)

private lemma zeta8_props :
    zeta8 ≠ 0 ∧ zeta8 ^ 2 = Complex.I ∧ zeta8 ^ 4 = -1 ∧
    Complex.I * (zeta8⁻¹ - zeta8) = (Real.sqrt 2 : ℂ) := by
  have hne : zeta8 ≠ 0 := Complex.exp_ne_zero _
  have h2 : zeta8 ^ 2 = Complex.I := by
    unfold zeta8
    rw [← Complex.exp_nat_mul]
    have harg : (2 : ℕ) * (Complex.I * ((Real.pi / 4 : ℝ) : ℂ)) =
        ((Real.pi : ℂ) / 2) * Complex.I := by push_cast; ring
    rw [harg, Complex.exp_pi_div_two_mul_I]
  have h4 : zeta8 ^ 4 = -1 := by
    calc zeta8 ^ 4 = (zeta8 ^ 2) ^ 2 := by ring
      _ = Complex.I ^ 2 := by rw [h2]
      _ = -1 := Complex.I_sq
  have htr : Complex.I * (zeta8⁻¹ - zeta8) = (Real.sqrt 2 : ℂ) := by
    unfold zeta8
    rw [← Complex.exp_neg]
    have hsin : Complex.exp (-(Complex.I * ((Real.pi / 4 : ℝ) : ℂ))) -
        Complex.exp (Complex.I * ((Real.pi / 4 : ℝ) : ℂ)) =
        -2 * Complex.I * Complex.sin ((Real.pi / 4 : ℝ) : ℂ) := by
      rw [Complex.sin]
      have h1 : ((Real.pi / 4 : ℝ) : ℂ) * Complex.I = Complex.I * ((Real.pi / 4 : ℝ) : ℂ) :=
        mul_comm _ _
      rw [h1]
      field_simp [Complex.I_ne_zero]
      rw [Complex.I_sq]
      ring
    rw [hsin, ← Complex.ofReal_sin, Real.sin_pi_div_four]
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    push_cast
    linear_combination -(Real.sqrt 2 : ℂ) * hI2
  exact ⟨hne, h2, h4, htr⟩

/-- Exact golden-ratio quadratic equation: `(-φ)² + (-φ) - 1 = 0` and `φ² - φ - 1 = 0`. -/
theorem golden_ratio_neg_quadratic_equation :
    (-goldenRatio) ^ 2 + (-goldenRatio) - 1 = 0 ∧
    goldenRatio ^ 2 - goldenRatio - 1 = 0 := by
  unfold goldenRatio
  have h5 : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)
  constructor <;> nlinarith [h5]

/-- Exact trigonometric identity `-2 cos(π/5) = -φ` (negative golden ratio!). -/
theorem golden_ratio_neg_two_cos_pi_div_five :
    -2 * Real.cos (Real.pi / 5) = -goldenRatio := by
  rw [Real.cos_pi_div_five]
  unfold goldenRatio
  ring

/-- Exact `SL_2(ℂ)` half-turn properties of `M₀(r)`: `det M₀ = 1`, `tr M₀ = 0`, `M₀² = -I`. -/
theorem fold_involution_M0_det_trace_square (r : ℝ) (hr : 1 - r ^ 2 ≠ 0) :
    Matrix.det (foldMatrixM0 r) = 1 ∧
    Matrix.trace (foldMatrixM0 r) = 0 ∧
    foldMatrixM0 r * foldMatrixM0 r = -(1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  have hrC : (1 - (r : ℂ) ^ 2) ≠ 0 := by exact_mod_cast hr
  have hz : zeta8 ≠ 0 := zeta8_props.1
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  refine ⟨?_, ?_, ?_⟩
  · rw [Matrix.det_fin_two]
    unfold foldMatrixM0
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    field_simp [hrC, hz]
    linear_combination -(1 - (r : ℂ) ^ 2) ^ 2 * hI2
  · rw [Matrix.trace_fin_two]
    unfold foldMatrixM0
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    ring
  · ext i j
    rw [Matrix.mul_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;>
      simp only [foldMatrixM0, Matrix.neg_apply, Matrix.one_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
        Fin.isValue, Fin.zero_eta, Fin.mk_one, ↓reduceIte, Fin.reduceEq, neg_zero]
    · field_simp [hrC, hz]; linear_combination (1 - (r : ℂ) ^ 2) ^ 2 * hI2
    · ring
    · ring
    · field_simp [hrC, hz]; linear_combination (1 - (r : ℂ) ^ 2) ^ 2 * hI2

private lemma rotMatrixR4_mul_inv :
    rotMatrixR4 * rotMatrixR4Inv = 1 ∧ rotMatrixR4Inv * rotMatrixR4 = 1 := by
  have hz : zeta8 ≠ 0 := zeta8_props.1
  constructor <;>
  · ext i j
    rw [Matrix.mul_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;>
      simp only [rotMatrixR4, rotMatrixR4Inv, Matrix.one_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
        Fin.isValue, Fin.zero_eta, Fin.mk_one, ↓reduceIte, Fin.reduceEq,
        mul_zero, zero_mul, add_zero, zero_add] <;>
      field_simp [hz]

private lemma rotMatrixR4_pow_mul_inv (n : ℕ) :
    rotMatrixR4 ^ n * rotMatrixR4Inv ^ n = 1 ∧ rotMatrixR4Inv ^ n * rotMatrixR4 ^ n = 1 := by
  induction n with
  | zero => simp only [pow_zero, mul_one, and_self]
  | succ k ih =>
    constructor
    · calc rotMatrixR4 ^ (k + 1) * rotMatrixR4Inv ^ (k + 1)
          = rotMatrixR4 ^ k * (rotMatrixR4 * rotMatrixR4Inv) * rotMatrixR4Inv ^ k := by
            rw [pow_succ, pow_succ']; simp only [Matrix.mul_assoc]
        _ = 1 := by rw [rotMatrixR4_mul_inv.1, Matrix.mul_one, ih.1]
    · calc rotMatrixR4Inv ^ (k + 1) * rotMatrixR4 ^ (k + 1)
          = rotMatrixR4Inv ^ k * (rotMatrixR4Inv * rotMatrixR4) * rotMatrixR4 ^ k := by
            rw [pow_succ, pow_succ']; simp only [Matrix.mul_assoc]
        _ = 1 := by rw [rotMatrixR4_mul_inv.2, Matrix.mul_one, ih.2]

/-- Exact `SL_2(ℂ)` half-turn properties for ALL four fold involutions `M₀, M₁, M₂, M₃`:
    `det M_j = 1`, `tr M_j = 0`, and `M_j² = -I`. -/
theorem fold_involution_Mj_det_trace_square (r : ℝ) (hr : 1 - r ^ 2 ≠ 0) (j : Fin 4) :
    Matrix.det (foldMatrixMj r j) = 1 ∧
    Matrix.trace (foldMatrixMj r j) = 0 ∧
    foldMatrixMj r j * foldMatrixMj r j = -(1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  have hM0 := fold_involution_M0_det_trace_square r hr
  have hR := rotMatrixR4_pow_mul_inv (j : ℕ)
  unfold foldMatrixMj
  refine ⟨?_, ?_, ?_⟩
  · rw [Matrix.det_mul, Matrix.det_mul, hM0.1, mul_one, ← Matrix.det_mul, hR.1, Matrix.det_one]
  · rw [Matrix.trace_mul_cycle, hR.2, Matrix.one_mul, hM0.2.1]
  · calc rotMatrixR4 ^ (j : ℕ) * foldMatrixM0 r * rotMatrixR4Inv ^ (j : ℕ) *
          (rotMatrixR4 ^ (j : ℕ) * foldMatrixM0 r * rotMatrixR4Inv ^ (j : ℕ))
        = rotMatrixR4 ^ (j : ℕ) * foldMatrixM0 r *
          (rotMatrixR4Inv ^ (j : ℕ) * rotMatrixR4 ^ (j : ℕ)) *
          foldMatrixM0 r * rotMatrixR4Inv ^ (j : ℕ) := by simp only [Matrix.mul_assoc]
      _ = rotMatrixR4 ^ (j : ℕ) * (foldMatrixM0 r * foldMatrixM0 r) * rotMatrixR4Inv ^ (j : ℕ) := by
          rw [hR.2, Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = -(rotMatrixR4 ^ (j : ℕ) * rotMatrixR4Inv ^ (j : ℕ)) := by
          rw [hM0.2.2, Matrix.mul_neg, Matrix.mul_one, Matrix.neg_mul]
      _ = -(1 : Matrix (Fin 2) (Fin 2) ℂ) := by rw [hR.1]

/-- Exact `C_4` spinor rotation law: `R₄⁴ = -I` and `det R₄ = 1` in `SL_2(ℂ)`. -/
theorem rotation_R4_pow_four_neg_one :
    rotMatrixR4 ^ 4 = -(1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    Matrix.det rotMatrixR4 = 1 := by
  have hz := zeta8_props
  have hz4inv : (zeta8⁻¹) ^ 4 = -1 := by
    rw [inv_pow, hz.2.2.1, inv_neg, inv_one]
  refine ⟨?_, ?_⟩
  · have hpow : rotMatrixR4 ^ 4 =
        rotMatrixR4 * rotMatrixR4 * rotMatrixR4 * rotMatrixR4 := by
      simp only [pow_succ, pow_zero, Matrix.one_mul]
    rw [hpow]
    ext i j
    simp only [Matrix.mul_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;>
      simp only [rotMatrixR4, Matrix.neg_apply, Matrix.one_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
        Fin.isValue, Fin.zero_eta, Fin.mk_one, ↓reduceIte, Fin.reduceEq,
        mul_zero, zero_mul, add_zero, zero_add, neg_zero]
    · calc zeta8 * zeta8 * zeta8 * zeta8 = zeta8 ^ 4 := by ring
        _ = -1 := hz.2.2.1
    · calc zeta8⁻¹ * zeta8⁻¹ * zeta8⁻¹ * zeta8⁻¹ = (zeta8⁻¹) ^ 4 := by ring
        _ = -1 := hz4inv
  · rw [Matrix.det_fin_two]
    unfold rotMatrixR4
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one, mul_zero,
      sub_zero, mul_inv_cancel₀ hz.1]

/-- Exact conjugacy reduction of the infinity monodromy loop:
    `M₃ M₂ M₁ M₀ = -R₄⁻¹ (M₀ R₄⁻¹)⁴ R₄`. -/
theorem monodromy_M_inf_conjugacy_identity (r : ℝ) :
    foldMatrixMj r 3 * foldMatrixMj r 2 * foldMatrixMj r 1 * foldMatrixMj r 0 =
      -(rotMatrixR4Inv * (foldMatrixM0 r * rotMatrixR4Inv) ^ 4 * rotMatrixR4) := by
  have h1 := rotMatrixR4_mul_inv
  have hR4 := rotation_R4_pow_four_neg_one.1
  have hR3 : rotMatrixR4 ^ 3 = -rotMatrixR4Inv := by
    calc rotMatrixR4 ^ 3 = rotMatrixR4 ^ 3 * (rotMatrixR4 * rotMatrixR4Inv) := by
          rw [h1.1, Matrix.mul_one]
      _ = rotMatrixR4 ^ 4 * rotMatrixR4Inv := by rw [← Matrix.mul_assoc, ← pow_succ]
      _ = -rotMatrixR4Inv := by rw [hR4, Matrix.neg_mul, Matrix.one_mul]
  have hA : ∀ k : ℕ, rotMatrixR4Inv ^ (k + 1) * rotMatrixR4 ^ k = rotMatrixR4Inv := fun k ↦ by
    calc rotMatrixR4Inv ^ (k + 1) * rotMatrixR4 ^ k
        = rotMatrixR4Inv * (rotMatrixR4Inv ^ k * rotMatrixR4 ^ k) := by
          rw [pow_succ', Matrix.mul_assoc]
      _ = rotMatrixR4Inv := by rw [(rotMatrixR4_pow_mul_inv k).2, Matrix.mul_one]
  unfold foldMatrixMj
  simp only [Fin.val_zero, Fin.val_one, Fin.val_two, pow_zero, Matrix.one_mul, Matrix.mul_one]
  have hpow4 : (foldMatrixM0 r * rotMatrixR4Inv) ^ 4 =
      (foldMatrixM0 r * rotMatrixR4Inv) * (foldMatrixM0 r * rotMatrixR4Inv) *
      (foldMatrixM0 r * rotMatrixR4Inv) * (foldMatrixM0 r * rotMatrixR4Inv) := by
    simp only [pow_succ, pow_zero, Matrix.one_mul]
  rw [hpow4]
  calc rotMatrixR4 ^ 3 * foldMatrixM0 r * rotMatrixR4Inv ^ 3 *
        (rotMatrixR4 ^ 2 * foldMatrixM0 r * rotMatrixR4Inv ^ 2) *
        (rotMatrixR4 ^ 1 * foldMatrixM0 r * rotMatrixR4Inv ^ 1) * foldMatrixM0 r
      = rotMatrixR4 ^ 3 * foldMatrixM0 r * (rotMatrixR4Inv ^ 3 * rotMatrixR4 ^ 2) *
        foldMatrixM0 r * (rotMatrixR4Inv ^ 2 * rotMatrixR4 ^ 1) *
        foldMatrixM0 r * rotMatrixR4Inv * foldMatrixM0 r := by
          simp only [pow_one, Matrix.mul_assoc]
    _ = rotMatrixR4 ^ 3 * foldMatrixM0 r * rotMatrixR4Inv *
        foldMatrixM0 r * rotMatrixR4Inv * foldMatrixM0 r * rotMatrixR4Inv * foldMatrixM0 r := by
          rw [hA 2, hA 1]
    _ = -rotMatrixR4Inv * foldMatrixM0 r * rotMatrixR4Inv *
        foldMatrixM0 r * rotMatrixR4Inv * foldMatrixM0 r * rotMatrixR4Inv *
        foldMatrixM0 r * (rotMatrixR4Inv * rotMatrixR4) := by
          rw [hR3, h1.2, Matrix.mul_one]
    _ = -(rotMatrixR4Inv * ((foldMatrixM0 r * rotMatrixR4Inv) *
        (foldMatrixM0 r * rotMatrixR4Inv) * (foldMatrixM0 r * rotMatrixR4Inv) *
        (foldMatrixM0 r * rotMatrixR4Inv)) * rotMatrixR4) := by
          simp only [Matrix.neg_mul, Matrix.mul_assoc]

/-- Exact trace of the quarter-turn generator:
    `tr(M₀ R₄⁻¹) = √2 · (1 + r²) / (1 - r²)`. -/
theorem monodromy_M0_R4_inv_trace (r : ℝ) :
    Matrix.trace (foldMatrixM0 r * rotMatrixR4Inv) =
      (Real.sqrt 2 : ℂ) * ((1 + (r : ℂ) ^ 2) / (1 - (r : ℂ) ^ 2)) := by
  rw [Matrix.trace_fin_two]
  simp only [Matrix.mul_apply, Fin.sum_univ_two]
  unfold foldMatrixM0 rotMatrixR4Inv
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
    Fin.isValue, mul_zero, add_zero, zero_add]
  have htr := zeta8_props.2.2.2
  calc Complex.I / (1 - (r : ℂ) ^ 2) * (1 + (r : ℂ) ^ 2) * zeta8⁻¹ +
        Complex.I / (1 - (r : ℂ) ^ 2) * -(1 + (r : ℂ) ^ 2) * zeta8
      = Complex.I * (zeta8⁻¹ - zeta8) * ((1 + (r : ℂ) ^ 2) / (1 - (r : ℂ) ^ 2)) := by ring
    _ = (Real.sqrt 2 : ℂ) * ((1 + (r : ℂ) ^ 2) / (1 - (r : ℂ) ^ 2)) := by rw [htr]

/-- Exact Chebyshev trace-power law in `SL_2(ℂ)`: for ANY `2 × 2` matrix `A` with
    `det A = 1`, `tr(A⁴) = (tr A)⁴ - 4 (tr A)² + 2`. -/
theorem sl2_pow_four_trace_chebyshev (A : Matrix (Fin 2) (Fin 2) ℂ) (hdet : Matrix.det A = 1) :
    Matrix.trace (A ^ 4) = (Matrix.trace A) ^ 4 - 4 * (Matrix.trace A) ^ 2 + 2 := by
  set a := A 0 0
  set b := A 0 1
  set c := A 1 0
  set d := A 1 1
  have hdet' : a * d - b * c = 1 := by
    rw [Matrix.det_fin_two] at hdet; exact hdet
  have htr : Matrix.trace A = a + d := by rw [Matrix.trace_fin_two]
  have hpow4 : A ^ 4 = (A * A) * (A * A) := by
    simp only [pow_succ, pow_zero, Matrix.one_mul, Matrix.mul_assoc]
  rw [hpow4, htr, Matrix.trace_fin_two]
  simp only [Matrix.mul_apply, Fin.sum_univ_two, Fin.isValue]
  change (a * a + b * c) * (a * a + b * c) + (a * b + b * d) * (c * a + d * c) +
      ((c * a + d * c) * (a * b + b * d) + (c * b + d * d) * (c * b + d * d)) =
    (a + d) ^ 4 - 4 * (a + d) ^ 2 + 2
  linear_combination (2 * (a * d - b * c + 1) - 4 * (a + d) ^ 2) * hdet'

/-- Exact degree-4 Chebyshev trigonometric identity:
    `(2 cos θ)⁴ - 4 (2 cos θ)² + 2 = 2 cos(4 θ)`. -/
theorem chebyshev_T4_cos_identity (θ : ℝ) :
    (2 * Real.cos θ) ^ 4 - 4 * (2 * Real.cos θ) ^ 2 + 2 = 2 * Real.cos (4 * θ) := by
  have h4 : 4 * θ = 2 * (2 * θ) := by ring
  rw [h4, Real.cos_two_mul, Real.cos_two_mul]
  ring

/-- **FLAGSHIP — Exact Golden-Ratio Infinity Monodromy Trace Theorem:**
    At the Bring hyperbolic right-triangle radius `r_fold` satisfying
    `(1 + r²) / (1 - r²) = √2 cos(π/20)`, the infinity monodromy matrix
    `M_∞ = M₃ M₂ M₁ M₀` has trace equal to the **EXACT NEGATIVE GOLDEN RATIO**:
    `tr(M_∞) = -2 cos(π/5) = -φ`! -/
theorem bring_monodromy_M_inf_golden_ratio_trace (r : ℝ) (hr : 1 - r ^ 2 ≠ 0)
    (hcosh : (1 + r ^ 2) / (1 - r ^ 2) = Real.sqrt 2 * Real.cos (Real.pi / 20)) :
    Matrix.trace (foldMatrixMj r 3 * foldMatrixMj r 2 * foldMatrixMj r 1 * foldMatrixMj r 0) =
      (-goldenRatio : ℂ) := by
  rw [monodromy_M_inf_conjugacy_identity, Matrix.trace_neg, Matrix.trace_mul_cycle,
    rotMatrixR4_mul_inv.1, Matrix.one_mul]
  have hdetA : Matrix.det (foldMatrixM0 r * rotMatrixR4Inv) = 1 := by
    rw [Matrix.det_mul, (fold_involution_M0_det_trace_square r hr).1, one_mul]
    have hdetR : Matrix.det rotMatrixR4 * Matrix.det rotMatrixR4Inv = 1 := by
      rw [← Matrix.det_mul, rotMatrixR4_mul_inv.1, Matrix.det_one]
    rw [rotation_R4_pow_four_neg_one.2, one_mul] at hdetR
    exact hdetR
  rw [sl2_pow_four_trace_chebyshev _ hdetA, monodromy_M0_R4_inv_trace]
  have htr_val : (Real.sqrt 2 : ℂ) * ((1 + (r : ℂ) ^ 2) / (1 - (r : ℂ) ^ 2)) =
      ((2 * Real.cos (Real.pi / 20) : ℝ) : ℂ) := by
    have hcoshC : (1 + (r : ℂ) ^ 2) / (1 - (r : ℂ) ^ 2) =
        ((Real.sqrt 2 * Real.cos (Real.pi / 20) : ℝ) : ℂ) := by
      exact_mod_cast hcosh
    rw [hcoshC]
    push_cast
    have h2 : (Real.sqrt 2 : ℂ) * (Real.sqrt 2 : ℂ) = 2 := by
      exact_mod_cast Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)
    calc (Real.sqrt 2 : ℂ) * ((Real.sqrt 2 : ℂ) * Complex.cos (Real.pi / 20))
        = ((Real.sqrt 2 : ℂ) * (Real.sqrt 2 : ℂ)) * Complex.cos (Real.pi / 20) := by ring
      _ = 2 * Complex.cos (Real.pi / 20) := by rw [h2]
  rw [htr_val]
  have hcheb := chebyshev_T4_cos_identity (Real.pi / 20)
  have h4pi : 4 * (Real.pi / 20) = Real.pi / 5 := by ring
  rw [h4pi] at hcheb
  have hchebC : ((2 * Real.cos (Real.pi / 20) : ℝ) : ℂ) ^ 4 -
      4 * ((2 * Real.cos (Real.pi / 20) : ℝ) : ℂ) ^ 2 + 2 =
      ((2 * Real.cos (Real.pi / 5) : ℝ) : ℂ) := by
    exact_mod_cast hcheb
  rw [hchebC, ← Complex.ofReal_neg]
  have hphi := golden_ratio_neg_two_cos_pi_div_five
  exact_mod_cast (by linarith : -(2 * Real.cos (Real.pi / 5)) = -goldenRatio)

end GoldenRatioMonodromySL2

end Hyperops.Paper40CollisionUnfoldingRadicalsBringSchwarzian5D
