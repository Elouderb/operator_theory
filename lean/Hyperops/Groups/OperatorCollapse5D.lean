/-
# Operator Collapse Structure, Conjugate-Pair Elimination, Rational Derivative Transport,
  `s = -1 ↔ s = +1` Polynomiality Mirror Involution, and Elliptic Fold Peak Identity

Machine-checked formalization of core structural, calculus, and mirror-duality theorems from:
- `theorems/operator_collapse_structure_5d.md` (Thms. I.1, II.1, IV.1)
- `theorems/universal_function_encoding_5d.md` (Thms. I.1, I.2, IV.1)
- `theorems/poly_encoding_unification_5d.md` (Thms. II.1, III.2)
- `theorems/transcendental_operations_forcing_5d.md` (Thm. III.1 — exact `(e, e)` fold landmark)

Main formalized results (100% `sorry`-free, standard Mathlib axioms only):
1. **Universal Strip-`k` Collapse Function, Fold Derivative & Exact Peak Formula**:
   - `D_strip`, `R_strip`, `h_fold`, `hasDerivAt_D_strip`, `hasDerivAt_h_fold`,
     `hasDerivAt_R_strip`,
   - Universal peak formula `R_strip_at_fold`: `R_strip k A B y = (k + 1) + 1 / (y - 1)`
     (simultaneously certifying Strip-1 `2 + 1 / (y - 1)` and Strip-2 `3 + 1 / (y - 1)`),
   - Exact pole identity `h_fold_at_pole`,
   - Lambert-`W` fold equivalence `h_fold_eq_zero_iff_wexp`,
   - Exact closed-form `(e, e)` lower-fold landmark `h_fold_e_e` and `R_strip_e_e`,
   - Global diffeomorphism positivity criterion `h_fold_ge_log_div`, `h_fold_eq_log_div_iff`,
     `h_fold_pos_of_gt`, `R_strip_deriv_neg_of_gt`, and `strictAntiOn_R_strip_of_gt`.
2. **Exact `(A, B)`-Free Conjugate-Pair Identity**:
   - General strip-`k` elimination `conjugate_pair_strip_AB_free`,
   - Strip-1 flagship `conjugate_pair_AB_free`:
     `y₁ / y₂ = Real.exp (((r - 2) / (r - 1)) * (y₁ - y₂))`,
   - Strip-2 specialization `conjugate_pair_strip2_AB_free`:
     `y₁ / y₂ = Real.exp (((r - 3) / (r - 2)) * (y₁ - y₂))`.
3. **Logarithm-Free Rational Derivative Transport Law**:
   - `log_elim_of_R_strip`, `D_strip_eq_of_R_strip`, `R_strip_deriv_log_free`,
   - `hasDerivAt_rank_profile_log_free` and inverse transport `deriv_transport_log_free`.
4. **`s = -1 ↔ s = +1` Polynomiality Mirror Involution & Box–Cox `s = -1` Global Isometry**:
   - `phiDeriv`, `phiDerivFull`, `polynomiality_mirror_involution`,
     `polynomiality_mirror_involution_full`, `phiDeriv_inv_mirror`,
   - `A_neg1_BC`, `r_neg1_BC`, `A_neg1_BC_eq_affine`, `A_neg1_BC_eq_affine_iff`,
     `r_neg1_BC_left_inv`, `r_neg1_BC_right_inv`, `r_neg1_BC_two_two`,
     `r_neg1_BC_two_two_isometry`, `r_neg1_BC_universal_midpoint`, `r_neg1_BC_strip1_confined`.
5. **Exact Elliptic Fold Peak Identity**:
   - `D_ell`, `R_ell`, `h_ell`, `hasDerivAt_D_ell`, `hasDerivAt_R_ell`, `hasDerivAt_h_ell`,
   - `D_ell_at_fold`, `R_ell_at_fold`, `R_ell_at_fold_alt`, `R_ell_at_fold_inv`.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Calculus.MeanValue

namespace Hyperops.Groups.OperatorCollapse5D

open Real Set

/-! ## Part 1: Universal Strip-`k` Collapse Function, Fold Derivative & Exact Peak Formula -/

/-- Universal Strip-`k` collapse denominator `D(y) = (A - y) + log (y / B)`. -/
noncomputable def D_strip (A B y : ℝ) : ℝ :=
  (A - y) + Real.log (y / B)

/-- Universal Strip-`k` collapse rank map `R_k(y) = k + (A - y) / D(y)`. -/
noncomputable def R_strip (k A B y : ℝ) : ℝ :=
  k + (A - y) / D_strip A B y

/-- Universal Strip-`k` fold detector `h(y) = A / y - 1 + log (y / B)`. -/
noncomputable def h_fold (A B y : ℝ) : ℝ :=
  A / y - 1 + Real.log (y / B)

/-- Exact derivative of `D_strip A B` at any `y > 0` (`B > 0`). -/
theorem hasDerivAt_D_strip {A B y : ℝ} (hy : 0 < y) (hB : 0 < B) :
    HasDerivAt (D_strip A B) (1 / y - 1) y := by
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hdiv0 : y / B ≠ 0 := div_ne_zero hy0 hB0
  have h1 : HasDerivAt (fun t : ℝ => A - t) (-1) y :=
    (hasDerivAt_id y).const_sub A
  have h2 : HasDerivAt (fun t : ℝ => t / B) (1 / B) y := by
    simpa using (hasDerivAt_id y).div_const B
  have h3 : HasDerivAt (fun t : ℝ => Real.log (t / B)) ((1 / B) / (y / B)) y :=
    h2.log hdiv0
  have hsum := h1.add h3
  have heq : (-1 : ℝ) + (1 / B) / (y / B) = 1 / y - 1 := by
    field_simp [hy0, hB0]
    ring
  rw [heq] at hsum
  exact hsum

/-- Exact derivative of `h_fold A B`: `h'(y) = (y - A) / y ^ 2`. -/
theorem hasDerivAt_h_fold {A B y : ℝ} (hy : 0 < y) (hB : 0 < B) :
    HasDerivAt (h_fold A B) ((y - A) / y ^ 2) y := by
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hdiv0 : y / B ≠ 0 := div_ne_zero hy0 hB0
  have h1 : HasDerivAt (fun t : ℝ => A / t) (-A / y ^ 2) y := by
    have h1' : HasDerivAt (fun t : ℝ => A * t⁻¹) (A * -(y ^ 2)⁻¹) y :=
      (hasDerivAt_inv hy0).const_mul A
    have hfn : (fun t : ℝ => A * t⁻¹) = (fun t : ℝ => A / t) :=
      funext fun t => (div_eq_mul_inv A t).symm
    have hd : A * -(y ^ 2)⁻¹ = -A / y ^ 2 := by ring
    rwa [hfn, hd] at h1'
  have h2 : HasDerivAt (fun t : ℝ => A / t - 1) (-A / y ^ 2) y :=
    h1.sub_const (1 : ℝ)
  have h3 : HasDerivAt (fun t : ℝ => t / B) (1 / B) y := by
    simpa using (hasDerivAt_id y).div_const B
  have h4 : HasDerivAt (fun t : ℝ => Real.log (t / B)) ((1 / B) / (y / B)) y :=
    h3.log hdiv0
  have hsum := h2.add h4
  have heq : -A / y ^ 2 + (1 / B) / (y / B) = (y - A) / y ^ 2 := by
    field_simp [hy0, hB0]
    ring
  rw [heq] at hsum
  exact hsum

/-- **Exact Strip-`k` Collapse Derivative** (`operator_collapse_structure_5d.md` Thms. I.1 & II.1):
for `y > 0`, `B > 0`, `D_strip A B y ≠ 0`,
`(R_strip k A B)'(y) = -h_fold A B y / (D_strip A B y) ^ 2`. -/
theorem hasDerivAt_R_strip {k A B y : ℝ} (hy : 0 < y) (hB : 0 < B)
    (hD : D_strip A B y ≠ 0) :
    HasDerivAt (R_strip k A B) (-h_fold A B y / (D_strip A B y) ^ 2) y := by
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hN : HasDerivAt (fun t : ℝ => A - t) (-1) y :=
    (hasDerivAt_id y).const_sub A
  have hD' : HasDerivAt (D_strip A B) (1 / y - 1) y := hasDerivAt_D_strip hy hB
  have hq : HasDerivAt (fun t : ℝ => (A - t) / D_strip A B t)
      ((-1 * D_strip A B y - (A - y) * (1 / y - 1)) / (D_strip A B y) ^ 2) y :=
    hN.div hD' hD
  have hadd : HasDerivAt (R_strip k A B)
      (0 + (-1 * D_strip A B y - (A - y) * (1 / y - 1)) / (D_strip A B y) ^ 2) y :=
    (hasDerivAt_const y k).add hq
  have heq : 0 + (-1 * D_strip A B y - (A - y) * (1 / y - 1)) / (D_strip A B y) ^ 2 =
      -h_fold A B y / (D_strip A B y) ^ 2 := by
    unfold D_strip h_fold
    have hnum : -1 * ((A - y) + Real.log (y / B)) - (A - y) * (1 / y - 1) =
        -(A / y - 1 + Real.log (y / B)) := by
      field_simp [hy0]
      ring
    rw [zero_add, hnum]
  rw [heq] at hadd
  exact hadd

/-- Exact denominator factorization at any fold point `h_fold A B y = 0`. -/
theorem D_strip_at_fold {A B y : ℝ} (hfold : h_fold A B y = 0) (hy : y ≠ 0) :
    D_strip A B y = (y - 1) * (A - y) / y := by
  unfold D_strip
  have hlog : Real.log (y / B) = 1 - A / y := by
    unfold h_fold at hfold
    linarith
  rw [hlog]
  field_simp [hy]
  ring

/-- Non-vanishing of `D_strip` at any non-degenerate fold point (`y > 0, y ≠ 1, y ≠ A`). -/
theorem D_strip_at_fold_ne_zero {A B y : ℝ} (hfold : h_fold A B y = 0)
    (hy : 0 < y) (hy1 : y ≠ 1) (hyA : y ≠ A) :
    D_strip A B y ≠ 0 := by
  rw [D_strip_at_fold hfold (ne_of_gt hy)]
  apply div_ne_zero
  · exact mul_ne_zero (sub_ne_zero.mpr hy1) (sub_ne_zero.mpr (Ne.symm hyA))
  · exact ne_of_gt hy

/-- **Flagship Universal Peak Formula** (`operator_collapse_structure_5d.md` Thms. I.1 & II.1):
at every fold point `h_fold A B y = 0` (`y > 0`, `y ≠ 1`, `y ≠ A`),
`R_strip k A B y = (k + 1) + 1 / (y - 1)`. -/
theorem R_strip_at_fold {k A B y : ℝ} (hfold : h_fold A B y = 0)
    (hy : 0 < y) (hy1 : y ≠ 1) (hyA : y ≠ A) :
    R_strip k A B y = (k + 1) + 1 / (y - 1) := by
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hy1' : y - 1 ≠ 0 := sub_ne_zero.mpr hy1
  have hAy : A - y ≠ 0 := sub_ne_zero.mpr (Ne.symm hyA)
  unfold R_strip
  rw [D_strip_at_fold hfold hy0]
  field_simp [hy0, hy1', hAy]
  ring

/-- Strip-1 specialization of the Universal Peak Formula: `R_strip 1 A B y = 2 + 1 / (y - 1)`. -/
theorem R_strip1_at_fold {A B y : ℝ} (hfold : h_fold A B y = 0)
    (hy : 0 < y) (hy1 : y ≠ 1) (hyA : y ≠ A) :
    R_strip 1 A B y = 2 + 1 / (y - 1) := by
  simpa [show (1 : ℝ) + 1 = 2 by norm_num] using R_strip_at_fold (k := 1) hfold hy hy1 hyA

/-- Strip-2 specialization of the Universal Peak Formula: `R_strip 2 A B y = 3 + 1 / (y - 1)`. -/
theorem R_strip2_at_fold {A B y : ℝ} (hfold : h_fold A B y = 0)
    (hy : 0 < y) (hy1 : y ≠ 1) (hyA : y ≠ A) :
    R_strip 2 A B y = 3 + 1 / (y - 1) := by
  simpa [show (2 : ℝ) + 1 = 3 by norm_num] using R_strip_at_fold (k := 2) hfold hy hy1 hyA

/-- Exact pole identity (`operator_collapse_structure_5d.md` eq. I.2):
at any pole `D_strip A B y = 0` (`y ≠ 0`), `h_fold A B y = (y - 1) * (y - A) / y`. -/
theorem h_fold_at_pole {A B y : ℝ} (hD : D_strip A B y = 0) (hy : y ≠ 0) :
    h_fold A B y = (y - 1) * (y - A) / y := by
  unfold h_fold
  have hlog : Real.log (y / B) = y - A := by
    unfold D_strip at hD
    linarith
  rw [hlog]
  field_simp [hy]
  ring

/-- **Lambert-`W` Fold Equivalence** (`operator_collapse_structure_5d.md` Thm. I.1):
for `A > 0, B > 0, y > 0`,
`h_fold A B y = 0 ↔ (-A / y) * Real.exp (-A / y) = -A / (Real.exp 1 * B)`. -/
theorem h_fold_eq_zero_iff_wexp {A B y : ℝ} (hA : 0 < A) (hB : 0 < B) (hy : 0 < y) :
    h_fold A B y = 0 ↔ (-A / y) * Real.exp (-A / y) = -A / (Real.exp 1 * B) := by
  have hA0 : A ≠ 0 := ne_of_gt hA
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hy0 : y ≠ 0 := ne_of_gt hy
  have he0 : Real.exp 1 ≠ 0 := Real.exp_ne_zero 1
  have hyB : 0 < y / B := div_pos hy hB
  constructor
  · intro hfold
    have hlog : Real.log (y / B) = 1 - A / y := by
      unfold h_fold at hfold
      linarith
    have hexp : y / B = Real.exp (1 - A / y) := by
      rw [← hlog, Real.exp_log hyB]
    have hexp' : y / B = Real.exp 1 * Real.exp (-A / y) := by
      rw [hexp, sub_eq_add_neg, Real.exp_add, neg_div]
    have he1 : Real.exp (-A / y) = y / (Real.exp 1 * B) := by
      have := congrArg (fun t => t / Real.exp 1) hexp'
      field_simp [hB0, he0] at this ⊢
      linarith
    rw [he1]
    field_simp [hA0, hB0, hy0, he0]
  · intro hw
    have hexp : Real.exp (-A / y) = y / (Real.exp 1 * B) := by
      have hmul := congrArg (fun t => (-y / A) * t) hw
      have hlhs : (-y / A) * ((-A / y) * Real.exp (-A / y)) = Real.exp (-A / y) := by
        field_simp [hA0, hy0]
      have hrhs : (-y / A) * (-A / (Real.exp 1 * B)) = y / (Real.exp 1 * B) := by
        field_simp [hA0, hB0, hy0, he0]
      rw [hlhs, hrhs] at hmul
      exact hmul
    have hyB_eq : y / B = Real.exp (1 - A / y) := by
      rw [sub_eq_add_neg, Real.exp_add, ← neg_div, hexp]
      field_simp [hB0, he0]
    unfold h_fold
    rw [hyB_eq, Real.log_exp]
    ring

/-- **Exact Closed-Form `(e, e)` Lower-Fold Landmark**
(`transcendental_operations_forcing_5d.md` Thm. III.1):
at `a = b = e`, `A = 2e`, `B = e²`, `y = e` is an exact zero of `h_fold`. -/
theorem h_fold_e_e :
    h_fold (2 * Real.exp 1) (Real.exp 2) (Real.exp 1) = 0 := by
  unfold h_fold
  have he : Real.exp 1 ≠ 0 := Real.exp_ne_zero 1
  have h1 : 2 * Real.exp 1 / Real.exp 1 = 2 := by
    field_simp [he]
  have h2 : Real.exp 1 / Real.exp 2 = Real.exp (-1) := by
    rw [← Real.exp_sub]
    norm_num
  rw [h1, h2, Real.log_exp]
  ring

/-- Exact closed-form peak value at the `(e, e)` lower-fold landmark:
`R_strip 1 (2e) (e²) e = 2 + 1 / (e - 1)`. -/
theorem R_strip_e_e :
    R_strip 1 (2 * Real.exp 1) (Real.exp 2) (Real.exp 1) = 2 + 1 / (Real.exp 1 - 1) := by
  have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
  have he_gt_one : 1 < Real.exp 1 := Real.one_lt_exp_iff.mpr zero_lt_one
  have he_ne_one : Real.exp 1 ≠ 1 := ne_of_gt he_gt_one
  have he_ne_two : Real.exp 1 ≠ 2 * Real.exp 1 := by linarith
  exact R_strip1_at_fold h_fold_e_e he_pos he_ne_one he_ne_two

/-- **Global Diffeomorphism Positivity Criterion** (`universal_function_encoding_5d.md` Thm. I.2):
for all `A > 0, B > 0, y > 0`, `h_fold A B y ≥ log (A / B)`. -/
theorem h_fold_ge_log_div {A B y : ℝ} (hA : 0 < A) (hB : 0 < B) (hy : 0 < y) :
    Real.log (A / B) ≤ h_fold A B y := by
  have hA0 : A ≠ 0 := ne_of_gt hA
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hAy_pos : 0 < A / y := div_pos hA hy
  have hlog_id : Real.log (y / B) - Real.log (A / B) = -Real.log (A / y) := by
    rw [Real.log_div hy0 hB0, Real.log_div hA0 hB0, Real.log_div hA0 hy0]
    ring
  have hineq : Real.log (A / y) ≤ A / y - 1 := Real.log_le_sub_one_of_pos hAy_pos
  unfold h_fold
  linarith

/-- Exact global minimum characterization: `h_fold A B y = log (A / B) ↔ y = A`. -/
theorem h_fold_eq_log_div_iff {A B y : ℝ} (hA : 0 < A) (hB : 0 < B) (hy : 0 < y) :
    h_fold A B y = Real.log (A / B) ↔ y = A := by
  have hA0 : A ≠ 0 := ne_of_gt hA
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hAy_pos : 0 < A / y := div_pos hA hy
  have hlog_id : Real.log (y / B) - Real.log (A / B) = -Real.log (A / y) := by
    rw [Real.log_div hy0 hB0, Real.log_div hA0 hB0, Real.log_div hA0 hy0]
    ring
  constructor
  · intro heq
    have hlog_eq : Real.log (A / y) = A / y - 1 := by
      unfold h_fold at heq
      linarith
    by_contra hne
    have hAy_ne : A / y ≠ 1 := by
      intro h1
      apply hne
      have := (div_eq_one_iff_eq hy0).mp h1
      exact this.symm
    have hlt : Real.log (A / y) < A / y - 1 := Real.log_lt_sub_one_of_pos hAy_pos hAy_ne
    linarith
  · intro hEq
    subst hEq
    unfold h_fold
    rw [div_self hy0]
    ring

/-- Whenever `A > B > 0` (`a + b > ab`), `h_fold A B y > 0` globally for ALL `y > 0`
(zero fold points!). -/
theorem h_fold_pos_of_gt {A B y : ℝ} (hB : 0 < B) (hAB : B < A) (hy : 0 < y) :
    0 < h_fold A B y := by
  have hA : 0 < A := lt_trans hB hAB
  have h1 : 1 < A / B := (one_lt_div hB).mpr hAB
  have hlog_pos : 0 < Real.log (A / B) := Real.log_pos h1
  exact lt_of_lt_of_le hlog_pos (h_fold_ge_log_div hA hB hy)

/-- In Regime II (`A > B > 0`), the derivative of `R_strip k A B` is strictly negative
everywhere off the poles. -/
theorem R_strip_deriv_neg_of_gt {A B y : ℝ} (hB : 0 < B) (hAB : B < A) (hy : 0 < y)
    (hD : D_strip A B y ≠ 0) :
    -h_fold A B y / (D_strip A B y) ^ 2 < 0 := by
  have hh : 0 < h_fold A B y := h_fold_pos_of_gt hB hAB hy
  have hD2 : 0 < (D_strip A B y) ^ 2 := sq_pos_of_ne_zero hD
  exact div_neg_of_neg_of_pos (neg_lt_zero.mpr hh) hD2

/-- In Regime II (`A > B > 0`), `R_strip k A B` is strictly decreasing on every convex
pole-free subset of `(0, ∞)`. -/
theorem strictAntiOn_R_strip_of_gt {k A B : ℝ} (hB : 0 < B) (hAB : B < A)
    {s : Set ℝ} (hs_conv : Convex ℝ s)
    (hs_pos : ∀ y ∈ s, 0 < y) (hs_D : ∀ y ∈ s, D_strip A B y ≠ 0) :
    StrictAntiOn (R_strip k A B) s := by
  apply strictAntiOn_of_deriv_neg hs_conv
  · intro y hy
    exact (hasDerivAt_R_strip (hs_pos y hy) hB (hs_D y hy)).continuousAt.continuousWithinAt
  · intro y hy
    have hys : y ∈ s := interior_subset hy
    have hd := hasDerivAt_R_strip (k := k) (hs_pos y hys) hB (hs_D y hys)
    rw [hd.deriv]
    exact R_strip_deriv_neg_of_gt hB hAB (hs_pos y hys) (hs_D y hys)

/-! ## Part 2: Exact `(A, B)`-Free Conjugate-Pair Identity -/

/-- General Strip-`k` logarithm elimination: if `R_strip k A B y = r` with `r ≠ k`, then
`log (y / B) = (A - y) * (k + 1 - r) / (r - k)`. -/
theorem log_elim_of_R_strip_general {k A B y r : ℝ}
    (hD : D_strip A B y ≠ 0) (hR : R_strip k A B y = r) (hr : r ≠ k) :
    Real.log (y / B) = (A - y) * (k + 1 - r) / (r - k) := by
  have hrk : r - k ≠ 0 := sub_ne_zero.mpr hr
  have hfrac : (A - y) / D_strip A B y = r - k := by
    unfold R_strip at hR
    linarith
  have hmul : A - y = (r - k) * D_strip A B y := (div_eq_iff hD).mp hfrac
  unfold D_strip at hmul
  have hlin : (r - k) * Real.log (y / B) = (A - y) * (k + 1 - r) := by
    linarith
  exact (eq_div_iff_mul_eq hrk).mpr (by rw [mul_comm]; exact hlin)

/-- **General Strip-`k` `(A, B)`-Free Conjugate-Pair Identity**:
for any `y₁, y₂ > 0`, `B > 0` with `R_strip k A B y₁ = R_strip k A B y₂ = r ≠ k`,
both `A` and `B` cancel completely:
`y₁ / y₂ = Real.exp (((r - (k + 1)) / (r - k)) * (y₁ - y₂))`. -/
theorem conjugate_pair_strip_AB_free {k A B y₁ y₂ r : ℝ}
    (hB : 0 < B) (hy₁ : 0 < y₁) (hy₂ : 0 < y₂)
    (hD₁ : D_strip A B y₁ ≠ 0) (hD₂ : D_strip A B y₂ ≠ 0)
    (hR₁ : R_strip k A B y₁ = r) (hR₂ : R_strip k A B y₂ = r) (hr : r ≠ k) :
    y₁ / y₂ = Real.exp (((r - (k + 1)) / (r - k)) * (y₁ - y₂)) := by
  have hB0 : B ≠ 0 := ne_of_gt hB
  have hy₁0 : y₁ ≠ 0 := ne_of_gt hy₁
  have hy₂0 : y₂ ≠ 0 := ne_of_gt hy₂
  have hlog₁ := log_elim_of_R_strip_general hD₁ hR₁ hr
  have hlog₂ := log_elim_of_R_strip_general hD₂ hR₂ hr
  have hdiff : Real.log (y₁ / y₂) = ((r - (k + 1)) / (r - k)) * (y₁ - y₂) := by
    have hlog_sub : Real.log (y₁ / y₂) = Real.log (y₁ / B) - Real.log (y₂ / B) := by
      rw [Real.log_div hy₁0 hy₂0, Real.log_div hy₁0 hB0, Real.log_div hy₂0 hB0]
      ring
    rw [hlog_sub, hlog₁, hlog₂]
    ring
  rw [← hdiff, Real.exp_log (div_pos hy₁ hy₂)]

/-- **Flagship Strip-1 `(A, B)`-Free Conjugate-Pair Identity**
(`operator_collapse_structure_5d.md` + `pi_pi_unified_group_jets_5d7d.md`):
for any `A, B, y₁, y₂ > 0` with `R_strip 1 A B y₁ = R_strip 1 A B y₂ = r ≠ 1`,
`y₁ / y₂ = Real.exp (((r - 2) / (r - 1)) * (y₁ - y₂))`. -/
theorem conjugate_pair_AB_free {A B y₁ y₂ r : ℝ}
    (hB : 0 < B) (hy₁ : 0 < y₁) (hy₂ : 0 < y₂)
    (hD₁ : D_strip A B y₁ ≠ 0) (hD₂ : D_strip A B y₂ ≠ 0)
    (hR₁ : R_strip 1 A B y₁ = r) (hR₂ : R_strip 1 A B y₂ = r) (hr : r ≠ 1) :
    y₁ / y₂ = Real.exp (((r - 2) / (r - 1)) * (y₁ - y₂)) := by
  simpa [show (1 : ℝ) + 1 = 2 by norm_num] using
    conjugate_pair_strip_AB_free (k := 1) hB hy₁ hy₂ hD₁ hD₂ hR₁ hR₂ hr

/-- **Strip-2 `(A, B)`-Free Conjugate-Pair Identity**:
for any `A, B, y₁, y₂ > 0` with `R_strip 2 A B y₁ = R_strip 2 A B y₂ = r ≠ 2`,
`y₁ / y₂ = Real.exp (((r - 3) / (r - 2)) * (y₁ - y₂))`. -/
theorem conjugate_pair_strip2_AB_free {A B y₁ y₂ r : ℝ}
    (hB : 0 < B) (hy₁ : 0 < y₁) (hy₂ : 0 < y₂)
    (hD₁ : D_strip A B y₁ ≠ 0) (hD₂ : D_strip A B y₂ ≠ 0)
    (hR₁ : R_strip 2 A B y₁ = r) (hR₂ : R_strip 2 A B y₂ = r) (hr : r ≠ 2) :
    y₁ / y₂ = Real.exp (((r - 3) / (r - 2)) * (y₁ - y₂)) := by
  simpa [show (2 : ℝ) + 1 = 3 by norm_num] using
    conjugate_pair_strip_AB_free (k := 2) hB hy₁ hy₂ hD₁ hD₂ hR₁ hR₂ hr

/-! ## Part 3: Logarithm-Free Rational Derivative Transport Law -/

/-- Strip-1 logarithm elimination (`universal_function_encoding_5d.md` Thm. IV.1):
if `R_strip 1 A B y = r`, `D_strip A B y ≠ 0`, `r ≠ 1`, then
`Real.log (y / B) = (A - y) * (2 - r) / (r - 1)`. -/
theorem log_elim_of_R_strip {A B y r : ℝ}
    (hD : D_strip A B y ≠ 0) (hR : R_strip 1 A B y = r) (hr : r ≠ 1) :
    Real.log (y / B) = (A - y) * (2 - r) / (r - 1) := by
  simpa [show (1 : ℝ) + 1 = 2 by norm_num] using
    log_elim_of_R_strip_general (k := 1) hD hR hr

/-- Rational expression for `D_strip A B y` in terms of `r = R_strip 1 A B y`. -/
theorem D_strip_eq_of_R_strip {A B y r : ℝ}
    (hD : D_strip A B y ≠ 0) (hR : R_strip 1 A B y = r) (hr : r ≠ 1) :
    D_strip A B y = (A - y) / (r - 1) := by
  have hr1 : r - 1 ≠ 0 := sub_ne_zero.mpr hr
  have hfrac : (A - y) / D_strip A B y = r - 1 := by
    unfold R_strip at hR
    linarith
  have hmul : A - y = (r - 1) * D_strip A B y := (div_eq_iff hD).mp hfrac
  exact (eq_div_iff_mul_eq hr1).mpr (by rw [mul_comm]; exact hmul.symm)

/-- **Logarithm-Free Rational Derivative Identity** (`universal_function_encoding_5d.md` Thm. IV.1):
`-h_fold A B y / (D_strip A B y) ^ 2 = -((r - 1) * ((2 - r) * y + (r - 1))) / (y * (A - y))`. -/
theorem R_strip_deriv_log_free {A B y r : ℝ}
    (hD : D_strip A B y ≠ 0) (hR : R_strip 1 A B y = r) (hr : r ≠ 1)
    (hy : 0 < y) (hyA : y ≠ A) :
    -h_fold A B y / (D_strip A B y) ^ 2 =
      -((r - 1) * ((2 - r) * y + (r - 1))) / (y * (A - y)) := by
  have hy0 : y ≠ 0 := ne_of_gt hy
  have hAy : A - y ≠ 0 := sub_ne_zero.mpr (Ne.symm hyA)
  have hr1 : r - 1 ≠ 0 := sub_ne_zero.mpr hr
  have hlog := log_elim_of_R_strip hD hR hr
  have hD_eq := D_strip_eq_of_R_strip hD hR hr
  rw [hD_eq]
  unfold h_fold
  rw [hlog]
  field_simp [hy0, hAy, hr1]
  ring

/-- Forward logarithm-free chain rule for a 5D rank profile `r_f(t) = R_strip 1 A B (f t)`. -/
theorem hasDerivAt_rank_profile_log_free {A B x f' r : ℝ} {f : ℝ → ℝ}
    (hf : HasDerivAt f f' x) (hB : 0 < B) (hfx : 0 < f x) (hfxA : f x ≠ A)
    (hD : D_strip A B (f x) ≠ 0) (hR : R_strip 1 A B (f x) = r) (hr : r ≠ 1) :
    HasDerivAt (fun t => R_strip 1 A B (f t))
      (-((r - 1) * ((2 - r) * f x + (r - 1))) / (f x * (A - f x)) * f') x := by
  have hcomp : HasDerivAt (fun t => R_strip 1 A B (f t))
      ((-h_fold A B (f x) / (D_strip A B (f x)) ^ 2) * f') x :=
    (hasDerivAt_R_strip (k := 1) hfx hB hD).comp x hf
  rw [R_strip_deriv_log_free hD hR hr hfx hfxA] at hcomp
  exact hcomp

/-- **Inverse Logarithm-Free Rational Derivative Transport Law**
(`universal_function_encoding_5d.md` Thm. IV.1, eq. 4.4):
`f'(x) = -(f(x) * (A - f(x))) / ((r - 1) * ((2 - r) * f(x) + (r - 1))) * r_f'(x)`. -/
theorem deriv_transport_log_free {A B x f' r r' : ℝ} {f : ℝ → ℝ}
    (hf : HasDerivAt f f' x)
    (hr_deriv : HasDerivAt (fun t => R_strip 1 A B (f t)) r' x)
    (hB : 0 < B) (hfx : 0 < f x) (hfxA : f x ≠ A)
    (hD : D_strip A B (f x) ≠ 0) (hR : R_strip 1 A B (f x) = r) (hr : r ≠ 1)
    (hden : (2 - r) * f x + (r - 1) ≠ 0) :
    f' = -(f x * (A - f x)) / ((r - 1) * ((2 - r) * f x + (r - 1))) * r' := by
  have hcomp := hasDerivAt_rank_profile_log_free hf hB hfx hfxA hD hR hr
  have heq : r' = -((r - 1) * ((2 - r) * f x + (r - 1))) / (f x * (A - f x)) * f' :=
    hr_deriv.unique hcomp
  have hfx0 : f x ≠ 0 := ne_of_gt hfx
  have hAy : A - f x ≠ 0 := sub_ne_zero.mpr (Ne.symm hfxA)
  have hr1 : r - 1 ≠ 0 := sub_ne_zero.mpr hr
  have hden' : f x * (2 - r) + (r - 1) ≠ 0 := by rwa [mul_comm]
  rw [heq]
  field_simp [hfx0, hAy, hr1, hden']

/-! ## Part 4: The `s = -1 ↔ s = +1` Polynomiality Mirror Involution & Box–Cox `s = -1` Isometry -/

/-- Power-mean generator derivative `Φ'_{s, q}(y) = ((1 - q) + q * y ^ (-s)) ^ (1 / s)`. -/
noncomputable def phiDeriv (s q y : ℝ) : ℝ :=
  ((1 - q) + q * y ^ (-s)) ^ (1 / s)

/-- Full `s ∈ ℝ` generator derivative extending `phiDeriv` continuously to `s = 0` via `y ^ (-q)`. -/
noncomputable def phiDerivFull (s q y : ℝ) : ℝ :=
  if s = 0 then y ^ (-q) else phiDeriv s q y

/-- **Flagship Polynomiality Mirror Involution** (`poly_encoding_unification_5d.md` Thm. III.2):
for all `y > 0`, `q ∈ (0, 1)`, and `s ≠ 0`,
`(y * phiDeriv s q y) * phiDeriv (-s) (1 - q) y = 1`. -/
theorem polynomiality_mirror_involution {s q y : ℝ}
    (hy : 0 < y) (hq0 : 0 < q) (hq1 : q < 1) (hs : s ≠ 0) :
    (y * phiDeriv s q y) * phiDeriv (-s) (1 - q) y = 1 := by
  unfold phiDeriv
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  have hy_nn : 0 ≤ y := le_of_lt hy
  have hys_pos : 0 < y ^ s := Real.rpow_pos_of_pos hy s
  have hyms_pos : 0 < y ^ (-s) := Real.rpow_pos_of_pos hy (-s)
  have hu_pos : 0 < (1 - q) + q * y ^ (-s) := add_pos h1q (mul_pos hq0 hyms_pos)
  have hbase : (1 - (1 - q)) + (1 - q) * y ^ (-(-s)) =
      y ^ s * ((1 - q) + q * y ^ (-s)) := by
    rw [neg_neg]
    have hprod : y ^ s * y ^ (-s) = 1 := by
      rw [← Real.rpow_add hy, add_neg_cancel, Real.rpow_zero]
    calc
      (1 - (1 - q)) + (1 - q) * y ^ s
          = (1 - q) * y ^ s + q * 1 := by ring
      _ = (1 - q) * y ^ s + q * (y ^ s * y ^ (-s)) := by rw [hprod]
      _ = y ^ s * ((1 - q) + q * y ^ (-s)) := by ring
  rw [hbase, div_neg, Real.mul_rpow (le_of_lt hys_pos) (le_of_lt hu_pos)]
  rw [← Real.rpow_mul hy_nn]
  have hexp : s * -(1 / s) = -1 := by
    field_simp [hs]
  rw [hexp, Real.rpow_neg_one, Real.rpow_neg (le_of_lt hu_pos)]
  have hpow_ne : ((1 - q) + q * y ^ (-s)) ^ (1 / s) ≠ 0 :=
    ne_of_gt (Real.rpow_pos_of_pos hu_pos (1 / s))
  have hy0 : y ≠ 0 := ne_of_gt hy
  field_simp [hy0, hpow_ne]

/-- Extension of the Polynomiality Mirror Involution across the entire `s ∈ ℝ` line
(including the self-dual Box–Cox seam `s = 0`). -/
theorem polynomiality_mirror_involution_full {s q y : ℝ}
    (hy : 0 < y) (hq0 : 0 < q) (hq1 : q < 1) :
    (y * phiDerivFull s q y) * phiDerivFull (-s) (1 - q) y = 1 := by
  by_cases hs : s = 0
  · subst hs
    simp only [phiDerivFull, neg_zero, ↓reduceIte]
    calc
      y * y ^ (-q) * y ^ (-(1 - q))
          = y ^ (1 : ℝ) * y ^ (-q) * y ^ (-(1 - q)) := by rw [Real.rpow_one]
      _ = y ^ (1 + (-q)) * y ^ (-(1 - q)) := by rw [← Real.rpow_add hy]
      _ = y ^ (1 + (-q) + -(1 - q)) := by rw [← Real.rpow_add hy]
      _ = y ^ (0 : ℝ) := by congr 1; ring
      _ = 1 := Real.rpow_zero y
  · have hns : -s ≠ 0 := neg_ne_zero.mpr hs
    simp only [phiDerivFull, hs, hns, ↓reduceIte]
    exact polynomiality_mirror_involution hy hq0 hq1 hs

/-- Companion reciprocal mirror identity (`poly_encoding_unification_5d.md` eq. 3.8):
`phiDeriv s q y * phiDeriv (-s) q y⁻¹ = 1`. -/
theorem phiDeriv_inv_mirror {s q y : ℝ}
    (hy : 0 < y) (hq0 : 0 < q) (hq1 : q < 1) :
    phiDeriv s q y * phiDeriv (-s) q y⁻¹ = 1 := by
  unfold phiDeriv
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  have hyms_pos : 0 < y ^ (-s) := Real.rpow_pos_of_pos hy (-s)
  have hu_pos : 0 < (1 - q) + q * y ^ (-s) := add_pos h1q (mul_pos hq0 hyms_pos)
  rw [neg_neg, Real.inv_rpow (le_of_lt hy), ← Real.rpow_neg (le_of_lt hy)]
  rw [div_neg, Real.rpow_neg (le_of_lt hu_pos)]
  have hpow_ne : ((1 - q) + q * y ^ (-s)) ^ (1 / s) ≠ 0 :=
    ne_of_gt (Real.rpow_pos_of_pos hu_pos (1 / s))
  exact mul_inv_cancel₀ hpow_ne

/-- Exact `s = -1` Box–Cox Strip-1 binary operation
`A_{-1, q}^{BC}(a, b) = (a + b - 1) + q * (a - 1) * (b - 1)`. -/
def A_neg1_BC (q a b : ℝ) : ℝ :=
  (a + b - 1) + q * (a - 1) * (b - 1)

/-- Exact `s = -1` Box–Cox global affine rank profile
`r_neg1_BC a b y = 1 + (y - (a + b - 1)) / ((a - 1) * (b - 1))`. -/
noncomputable def r_neg1_BC (a b y : ℝ) : ℝ :=
  1 + (y - (a + b - 1)) / ((a - 1) * (b - 1))

/-- **Exact Multiplicative-to-Affine Identity for Box–Cox `s = -1`**
(`poly_encoding_unification_5d.md` Thm. II.1):
`((1 - q) + q * a) * ((1 - q) + q * b) = (1 - q) + q * A_neg1_BC q a b`. -/
theorem A_neg1_BC_eq_affine (q a b : ℝ) :
    ((1 - q) + q * a) * ((1 - q) + q * b) = (1 - q) + q * A_neg1_BC q a b := by
  unfold A_neg1_BC
  ring

/-- Equivalence form of the `s = -1` Box–Cox equation for `q ≠ 0`:
`((1 - q) + q * a) * ((1 - q) + q * b) = (1 - q) + q * u ↔ u = A_neg1_BC q a b`. -/
theorem A_neg1_BC_eq_affine_iff {q a b u : ℝ} (hq : q ≠ 0) :
    ((1 - q) + q * a) * ((1 - q) + q * b) = (1 - q) + q * u ↔ u = A_neg1_BC q a b := by
  rw [A_neg1_BC_eq_affine]
  constructor
  · intro h
    have hmul : q * A_neg1_BC q a b = q * u := by linarith
    exact (mul_left_cancel₀ hq hmul).symm
  · intro h
    rw [h]

/-- Left inverse of the global `s = -1` Box–Cox bijection (whenever `(a - 1) * (b - 1) ≠ 0`). -/
theorem r_neg1_BC_left_inv {a b r : ℝ} (hab : (a - 1) * (b - 1) ≠ 0) :
    r_neg1_BC a b (A_neg1_BC (r - 1) a b) = r := by
  unfold r_neg1_BC A_neg1_BC
  have hnum : (a + b - 1) + (r - 1) * (a - 1) * (b - 1) - (a + b - 1) =
      (r - 1) * ((a - 1) * (b - 1)) := by ring
  rw [hnum, mul_div_cancel_right₀ _ hab]
  ring

/-- Right inverse of the global `s = -1` Box–Cox bijection (whenever `(a - 1) * (b - 1) ≠ 0`). -/
theorem r_neg1_BC_right_inv {a b y : ℝ} (hab : (a - 1) * (b - 1) ≠ 0) :
    A_neg1_BC (r_neg1_BC a b y - 1) a b = y := by
  unfold r_neg1_BC A_neg1_BC
  have h1 : (1 + (y - (a + b - 1)) / ((a - 1) * (b - 1)) - 1) * (a - 1) * (b - 1) =
      (y - (a + b - 1)) / ((a - 1) * (b - 1)) * ((a - 1) * (b - 1)) := by ring
  rw [h1, div_mul_cancel₀ _ hab]
  ring

/-- Universal `(2, 2)` specialization (`universal_function_encoding_5d.md` Thm. I.1):
`r_neg1_BC 2 2 y = y - 2` globally on `ℝ`. -/
theorem r_neg1_BC_two_two (y : ℝ) :
    r_neg1_BC 2 2 y = y - 2 := by
  unfold r_neg1_BC
  ring

/-- Global unit isometry at base `(2, 2)`:
`|r_neg1_BC 2 2 y₁ - r_neg1_BC 2 2 y₂| = |y₁ - y₂|`. -/
theorem r_neg1_BC_two_two_isometry (y₁ y₂ : ℝ) :
    |r_neg1_BC 2 2 y₁ - r_neg1_BC 2 2 y₂| = |y₁ - y₂| := by
  rw [r_neg1_BC_two_two, r_neg1_BC_two_two]
  congr 1
  ring

/-- Universal Box–Cox midpoint base (`poly_encoding_unification_5d.md` Thm. II.1(1)):
for any `c₀ > 0`, base `(c₀ + 1, c₀ / (c₀ + 2))` fixes `r_neg1_BC = 3 / 2`. -/
theorem r_neg1_BC_universal_midpoint {c₀ : ℝ} (hc : 0 < c₀) :
    r_neg1_BC (c₀ + 1) (c₀ / (c₀ + 2)) c₀ = 3 / 2 := by
  unfold r_neg1_BC
  have hc0 : c₀ ≠ 0 := ne_of_gt hc
  have hc2 : c₀ + 2 ≠ 0 := by linarith
  field_simp [hc0, hc2]
  ring

/-- Strict Strip-1 confinement (`universal_function_encoding_5d.md` Thm. I.1(2a)):
for `0 < m ≤ y ≤ M`, the positive base `(M + 1, m / (2 * (M + 1)))` confines
`r_neg1_BC` strictly inside `(1, 2)`. -/
theorem r_neg1_BC_strip1_confined {m M y : ℝ} (hm : 0 < m) (hmy : m ≤ y) (hyM : y ≤ M) :
    1 < r_neg1_BC (M + 1) (m / (2 * (M + 1))) y ∧
      r_neg1_BC (M + 1) (m / (2 * (M + 1))) y < 2 := by
  have hM : 0 < M := lt_of_lt_of_le hm (le_trans hmy hyM)
  have hM1 : 0 < M + 1 := by linarith
  have hden_neg : (M + 1 - 1) * (m / (2 * (M + 1)) - 1) < 0 := by
    have h1 : 0 < M + 1 - 1 := by linarith
    have h2 : m / (2 * (M + 1)) < 1 := by
      rw [div_lt_one (by linarith)]
      linarith
    exact mul_neg_of_pos_of_neg h1 (sub_neg.mpr h2)
  have hnum_neg : y - ((M + 1) + m / (2 * (M + 1)) - 1) < 0 := by
    have hpos : 0 < m / (2 * (M + 1)) := div_pos hm (by linarith)
    linarith
  have hdiff_pos : (M + 1 - 1) * (m / (2 * (M + 1)) - 1) <
      y - ((M + 1) + m / (2 * (M + 1)) - 1) := by
    have hlhs : (M + 1 - 1) * (m / (2 * (M + 1)) - 1) =
        m * M / (2 * (M + 1)) - M := by
      have hM10 : M + 1 ≠ 0 := ne_of_gt hM1
      field_simp [hM10]
      ring
    have hsub : y - ((M + 1) + m / (2 * (M + 1)) - 1) -
        ((M + 1 - 1) * (m / (2 * (M + 1)) - 1)) = y - m / 2 := by
      have hM10 : M + 1 ≠ 0 := ne_of_gt hM1
      field_simp [hM10]
      ring
    linarith
  unfold r_neg1_BC
  constructor
  · have hq_pos : 0 < (y - (M + 1 + m / (2 * (M + 1)) - 1)) /
        ((M + 1 - 1) * (m / (2 * (M + 1)) - 1)) :=
      div_pos_of_neg_of_neg hnum_neg hden_neg
    linarith
  · have hq_lt1 : (y - (M + 1 + m / (2 * (M + 1)) - 1)) /
        ((M + 1 - 1) * (m / (2 * (M + 1)) - 1)) < 1 := by
      rw [div_lt_one_of_neg hden_neg]
      exact hdiff_pos
    linarith

/-! ## Part 5: Exact Elliptic Fold Peak Identity (`operator_collapse_structure_5d.md` Thm. IV.1) -/

/-- Elliptic Strip-1 collapse denominator `D_ell(u) = (u - A) + (ζ(u) - B)`. -/
def D_ell (ζ : ℝ → ℝ) (A B u : ℝ) : ℝ :=
  (u - A) + (ζ u - B)

/-- Elliptic Strip-1 collapse rank map `R_ell(u) = 1 + (u - A) / D_ell(u)`. -/
noncomputable def R_ell (ζ : ℝ → ℝ) (A B u : ℝ) : ℝ :=
  1 + (u - A) / D_ell ζ A B u

/-- Elliptic fold detector `h_ell(u) = -(ζ(u) - B) - (u - A) * ℘(u)`. -/
def h_ell (ζ ℘ : ℝ → ℝ) (A B u : ℝ) : ℝ :=
  -(ζ u - B) - (u - A) * ℘ u

/-- Derivative of `D_ell` under the Weierstrass differential equation `ζ'(u) = -℘(u)`. -/
theorem hasDerivAt_D_ell {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hζ : HasDerivAt ζ (-℘ u) u) :
    HasDerivAt (D_ell ζ A B) (1 - ℘ u) u := by
  have h1 : HasDerivAt (fun t : ℝ => t - A) 1 u := (hasDerivAt_id u).sub_const A
  have h2 : HasDerivAt (fun t : ℝ => ζ t - B) (-℘ u) u := hζ.sub_const B
  have hsum := h1.add h2
  have heq : (1 : ℝ) + -℘ u = 1 - ℘ u := by ring
  rw [heq] at hsum
  exact hsum

/-- **Exact Elliptic Collapse Derivative** (`operator_collapse_structure_5d.md` Thm. IV.1, eq. IV.2):
under `ζ'(u) = -℘(u)` and `D_ell ζ A B u ≠ 0`,
`(R_ell ζ A B)'(u) = -h_ell ζ ℘ A B u / (D_ell ζ A B u) ^ 2`. -/
theorem hasDerivAt_R_ell {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hζ : HasDerivAt ζ (-℘ u) u) (hD : D_ell ζ A B u ≠ 0) :
    HasDerivAt (R_ell ζ A B) (-h_ell ζ ℘ A B u / (D_ell ζ A B u) ^ 2) u := by
  have hN : HasDerivAt (fun t : ℝ => t - A) 1 u := (hasDerivAt_id u).sub_const A
  have hD' : HasDerivAt (D_ell ζ A B) (1 - ℘ u) u := hasDerivAt_D_ell hζ
  have hq : HasDerivAt (fun t : ℝ => (t - A) / D_ell ζ A B t)
      ((1 * D_ell ζ A B u - (u - A) * (1 - ℘ u)) / (D_ell ζ A B u) ^ 2) u :=
    hN.div hD' hD
  have hadd : HasDerivAt (R_ell ζ A B)
      (0 + (1 * D_ell ζ A B u - (u - A) * (1 - ℘ u)) / (D_ell ζ A B u) ^ 2) u :=
    (hasDerivAt_const u (1 : ℝ)).add hq
  have heq : 0 + (1 * D_ell ζ A B u - (u - A) * (1 - ℘ u)) / (D_ell ζ A B u) ^ 2 =
      -h_ell ζ ℘ A B u / (D_ell ζ A B u) ^ 2 := by
    unfold D_ell h_ell
    ring
  rw [heq] at hadd
  exact hadd

/-- **Exact Elliptic Fold-Detector Derivative** (`operator_collapse_structure_5d.md` eq. IV.3):
under `ζ'(u) = -℘(u)` and `℘'(u) = ℘'`, `(h_ell ζ ℘ A B)'(u) = (A - u) * ℘'`
(immediately certifying that every 2-torsion point `℘'(ω₁) = 0` is a critical point of `h_ell`!). -/
theorem hasDerivAt_h_ell {ζ ℘ : ℝ → ℝ} {A B u ℘' : ℝ}
    (hζ : HasDerivAt ζ (-℘ u) u) (h℘ : HasDerivAt ℘ ℘' u) :
    HasDerivAt (h_ell ζ ℘ A B) ((A - u) * ℘') u := by
  have h1 : HasDerivAt (fun t : ℝ => -(ζ t - B)) (℘ u) u := by
    have h1' : HasDerivAt (fun t : ℝ => B - ζ t) (-(-℘ u)) u := hζ.const_sub B
    have hfn : (fun t : ℝ => B - ζ t) = (fun t : ℝ => -(ζ t - B)) :=
      funext fun t => by ring
    have hd : -(-℘ u) = ℘ u := by ring
    rwa [hfn, hd] at h1'
  have h2 : HasDerivAt (fun t : ℝ => (t - A) * ℘ t) (1 * ℘ u + (u - A) * ℘') u :=
    ((hasDerivAt_id u).sub_const A).mul h℘
  have hsub := h1.sub h2
  have heq : ℘ u - (1 * ℘ u + (u - A) * ℘') = (A - u) * ℘' := by ring
  rw [heq] at hsub
  exact hsub

/-- Exact denominator factorization at an elliptic fold `h_ell ζ ℘ A B u = 0`:
`D_ell ζ A B u = (u - A) * (1 - ℘ u)`. -/
theorem D_ell_at_fold {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hfold : h_ell ζ ℘ A B u = 0) :
    D_ell ζ A B u = (u - A) * (1 - ℘ u) := by
  unfold D_ell
  unfold h_ell at hfold
  linarith

/-- **Flagship Elliptic Fold Peak Identity** (`operator_collapse_structure_5d.md` Thm. IV.1, eq. IV.4):
at every elliptic fold `h_ell ζ ℘ A B u = 0` with `u ≠ A` and `1 - ℘ u ≠ 0`,
`R_ell ζ A B u = 1 + 1 / (1 - ℘ u)`. -/
theorem R_ell_at_fold {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hfold : h_ell ζ ℘ A B u = 0) (huA : u ≠ A) (h℘1 : 1 - ℘ u ≠ 0) :
    R_ell ζ A B u = 1 + 1 / (1 - ℘ u) := by
  have huA' : u - A ≠ 0 := sub_ne_zero.mpr huA
  unfold R_ell
  rw [D_ell_at_fold hfold]
  field_simp [huA', h℘1]

/-- Equivalent form of the Elliptic Fold Peak Identity:
`R_ell ζ A B u = 2 + ℘ u / (1 - ℘ u)`. -/
theorem R_ell_at_fold_alt {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hfold : h_ell ζ ℘ A B u = 0) (huA : u ≠ A) (h℘1 : 1 - ℘ u ≠ 0) :
    R_ell ζ A B u = 2 + ℘ u / (1 - ℘ u) := by
  rw [R_ell_at_fold hfold huA h℘1]
  field_simp [h℘1]
  ring

/-- Reciprocal `℘⁻¹` form directly generalizing the rational peak `2 + 1 / (y - 1)`:
`R_ell ζ A B u = 2 + 1 / ((℘ u)⁻¹ - 1)`. -/
theorem R_ell_at_fold_inv {ζ ℘ : ℝ → ℝ} {A B u : ℝ}
    (hfold : h_ell ζ ℘ A B u = 0) (huA : u ≠ A) (h℘0 : ℘ u ≠ 0) (h℘1 : 1 - ℘ u ≠ 0) :
    R_ell ζ A B u = 2 + 1 / ((℘ u)⁻¹ - 1) := by
  rw [R_ell_at_fold_alt hfold huA h℘1]
  have hinv1 : (℘ u)⁻¹ - 1 ≠ 0 := by
    intro h
    apply h℘1
    have h1 : (℘ u)⁻¹ = 1 := sub_eq_zero.mp h
    have h2 : ℘ u = 1 := by
      have := congrArg Inv.inv h1
      simpa using this
    linarith
  field_simp [h℘0, h℘1, hinv1]

end Hyperops.Groups.OperatorCollapse5D
