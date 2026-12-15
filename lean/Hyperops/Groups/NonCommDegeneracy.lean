/-
# Non-Commuting Degeneracy Witnesses, Geometric Bifurcation, Operator Collapse,
  Operator-Valued Rank Positive Spectrum, and Bilinear Algebra Pencils

Formalizes five core results across `cross_algebra_eisenstein.md`, `weyl_operator_rank.md`,
and `algebra_interpolation.md`:

1. **120° Eisenstein-Angle Quaternionic Non-Commuting Degeneracy Witness**
   (`cross_algebra_eisenstein.md`, Thm. 1.2):
   `qA = i`, `qB = -(1/2)i + (√3/2)j` in `Quaternion ℝ` satisfy `qA * qB ≠ qB * qA`,
   `qA + qB ≠ qA * qB`, all three of `qA`, `qB`, `qA + qB` are unit pure imaginary
   quaternions, and `PhiQuat q qA + PhiQuat q qB = PhiQuat q (qA + qB)` for all `q : ℝ`.

2. **The `cot` vs. `coth` Geometric Bifurcation**
   (`weyl_operator_rank.md`, Thm. 1.4(3)):
   `rcoth r = r * (cosh r / sinh r)` is strictly increasing on `(0, ∞)`, `coth` is strictly
   decreasing on `(0, ∞)`, and `rcoth R < rcoth r₁ + rcoth r₂` whenever `0 < r₁, r₂, R` and
   `R < r₁ + r₂` (obstruction to non-commuting degeneracy on `SPD₂`), in sharp contrast with
   the quaternionic witness `θ₁ cot θ₁ + θ₂ cot θ₂ = w cot w = 0` at `θ₁ = θ₂ = w = π/2`.

3. **General-`n` Operator Degeneracy Collapse Core**
   (`weyl_operator_rank.md`, Thm. 1.4(2)):
   - `am_gm_eq_one_of_prod_eq_one_sum_le`: positive `μ : Fin n → ℝ` with `∏ μᵢ = 1` and
     `∑ μᵢ ≤ n` forces `∀ i, μ i = 1` (via `log μᵢ ≤ μᵢ - 1`).
   - `spd_eq_one_of_det_eq_one_trace_le`: `M.PosDef`, `M.det = 1`, `M.trace ≤ n` forces `M = 1`.
   - `op_degeneracy_comm_of_gt`: given `A.PosDef`, `B.PosDef`, `(A⁻¹ + B⁻¹).det = 1`, and
     `(A⁻¹ + B⁻¹).trace ≤ n` (from weak Golden–Thompson), proves `A⁻¹ + B⁻¹ = 1`,
     `A + B = A * B`, and `A * B = B * A`.

4. **Operator-Valued Rank `0 < Q ≤ I` Positive-Spectrum Factorization**
   (`weyl_operator_rank.md`, Thm. 2.3):
   - `posDef_prod_eigenvalue_pos`: every real eigenvalue of `P * K` for symmetric positive
     definite `P, K` is strictly positive.
   - `inv_sub_one_posSemidef` & `weyl_rank_spectrum_pos`: for `0 < L_Q ≤ 1` and `M_A > 0`,
     `(1 - L_Q) + L_Q * M_A = L_Q * ((L_Q⁻¹ - 1) + M_A)` has strictly positive real spectrum
     (zero fold points).

5. **Universal Bilinear Algebra Pencil & Exact `q = 1/2` Octonion Zero-Divisor Witness**
   (`algebra_interpolation.md`, Thm. 1.2 & Thm. 2.4):
   - `pencil_unital`, `pencil_stationary_iff`, `pencil_assoc_quadratic`.
   - `octPencil_half_zero_divisor`: for every `r : ℝ`, `x = (i, r • j)` and
     `y = (-(r/2) • i, j)` satisfy `x ≠ 0`, `y ≠ 0`, and `octPencil (1/2) x y = 0`.
-/
import Hyperops.Groups.Hermitian

namespace Hyperops.Groups.NonCommDegeneracy

open Matrix Finset

/-!
## 1. The 120° Non-Commuting Quaternionic Degeneracy Witness
(`cross_algebra_eisenstein.md`, Theorem 1.2)
-/

/-- First unit pure imaginary witness: `qA = i`. -/
noncomputable def qA : Quaternion ℝ := ⟨0, 1, 0, 0⟩

/-- Second unit pure imaginary witness at 120° Eisenstein angle:
`qB = -(1/2)i + (√3/2)j`. -/
noncomputable def qB : Quaternion ℝ := ⟨0, -(1 / 2), Real.sqrt 3 / 2, 0⟩

/-- Principal quaternion logarithm restricted to unit pure imaginary quaternions
(`u.re = 0`, `normSq u = 1`): `ln u = (π/2) • u`. -/
noncomputable def unitPureLog (u : Quaternion ℝ) : Quaternion ℝ := (Real.pi / 2) • u

/-- Construction A generator on unit pure imaginary quaternions:
`PhiQuat q u = (1 - q) • u + q • unitPureLog u`. -/
noncomputable def PhiQuat (q : ℝ) (u : Quaternion ℝ) : Quaternion ℝ :=
  (1 - q) • u + q • unitPureLog u

/-- The Eisenstein-angle witnesses `qA` and `qB` do not commute. -/
theorem quat_witness_noncomm : qA * qB ≠ qB * qA := by
  intro h
  have hk := congrArg QuaternionAlgebra.imK h
  simp only [Quaternion.imK_mul] at hk
  dsimp [qA, qB] at hk
  have hsqrt : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  linarith

/-- The Eisenstein-angle witnesses do not lie on the algebraic hyperbola `a + b = a * b`. -/
theorem quat_witness_off_hyperbola : qA + qB ≠ qA * qB := by
  intro h
  have hre := congrArg QuaternionAlgebra.re h
  simp only [Quaternion.re_add, Quaternion.re_mul] at hre
  dsimp [qA, qB] at hre
  norm_num at hre

/-- All three quaternions `qA`, `qB`, and `qA + qB` are unit pure imaginaries. -/
theorem quat_witness_unit_pure :
    qA.re = 0 ∧ qB.re = 0 ∧ (qA + qB).re = 0 ∧
    Quaternion.normSq qA = 1 ∧ Quaternion.normSq qB = 1 ∧
    Quaternion.normSq (qA + qB) = 1 := by
  have hsq3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  refine ⟨rfl, rfl, ?_, ?_, ?_, ?_⟩
  · rw [Quaternion.re_add]; dsimp [qA, qB]; norm_num
  · rw [Quaternion.normSq_def']; dsimp [qA]; norm_num
  · rw [Quaternion.normSq_def']; dsimp [qB]; nlinarith [hsq3]
  · rw [Quaternion.normSq_def']
    simp only [Quaternion.re_add, Quaternion.imI_add, Quaternion.imJ_add, Quaternion.imK_add]
    dsimp [qA, qB]
    nlinarith [hsq3]

/-- Exact quaternionic non-commuting degeneracy for all `q : ℝ`:
`PhiQuat q qA + PhiQuat q qB = PhiQuat q (qA + qB)`. -/
theorem quat_witness_degeneracy (q : ℝ) :
    PhiQuat q qA + PhiQuat q qB = PhiQuat q (qA + qB) := by
  simp only [PhiQuat, unitPureLog, smul_add]
  abel

/-!
## 2. The `cot` vs. `coth` Geometric Bifurcation
(`weyl_operator_rank.md`, Theorem 1.4(3))
-/

/-- The hyperbolic degeneracy function `r * coth r = r * (cosh r / sinh r)`. -/
noncomputable def rcoth (r : ℝ) : ℝ := r * (Real.cosh r / Real.sinh r)

/-- Elementary strict inequality `1 < cosh x` for `x > 0`. -/
private lemma one_lt_cosh_of_pos {x : ℝ} (hx : 0 < x) : 1 < Real.cosh x := by
  rw [Real.cosh_eq]
  have hexp : 1 < Real.exp x := Real.one_lt_exp_iff.mpr hx
  have hexp_pos : 0 < Real.exp x := Real.exp_pos x
  have hsq : 0 < (Real.exp x - 1) ^ 2 := sq_pos_of_pos (by linarith)
  have hinv : Real.exp (-x) = (Real.exp x)⁻¹ := Real.exp_neg x
  rw [hinv]
  have hne : Real.exp x ≠ 0 := hexp_pos.ne'
  have h1 : 2 < Real.exp x + (Real.exp x)⁻¹ := by
    have hmul : 2 * Real.exp x < Real.exp x * Real.exp x + 1 := by nlinarith
    have hdiv : (2 * Real.exp x) / Real.exp x < (Real.exp x * Real.exp x + 1) / Real.exp x :=
      div_lt_div_of_pos_right hmul hexp_pos
    have hlhs : (2 * Real.exp x) / Real.exp x = 2 := by field_simp
    have hrhs : (Real.exp x * Real.exp x + 1) / Real.exp x = Real.exp x + (Real.exp x)⁻¹ := by
      field_simp
    linarith
  linarith

/-- Elementary strict inequality `x < sinh x` for `x > 0`. -/
theorem lt_sinh_of_pos {x : ℝ} (hx : 0 < x) : x < Real.sinh x := by
  let f : ℝ → ℝ := fun t => Real.sinh t - t
  have hderiv : ∀ t ∈ interior (Set.Ici (0 : ℝ)), 0 < deriv f t := by
    intro t ht
    rw [interior_Ici] at ht
    have hhas : HasDerivAt f (Real.cosh t - 1) t :=
      (Real.hasDerivAt_sinh t).sub (hasDerivAt_id t)
    rw [hhas.deriv]
    linarith [one_lt_cosh_of_pos ht]
  have hcont : ContinuousOn f (Set.Ici 0) :=
    (Real.continuous_sinh.sub continuous_id).continuousOn
  have hmono : StrictMonoOn f (Set.Ici 0) :=
    strictMonoOn_of_deriv_pos (convex_Ici 0) hcont hderiv
  have hlt : f 0 < f x := hmono (Set.mem_Ici.mpr le_rfl) (le_of_lt hx) hx
  simp only [f, Real.sinh_zero, sub_self] at hlt
  linarith

/-- On `(0, ∞)`, `r ↦ r * coth r` is strictly increasing. -/
theorem rcoth_strictMono : StrictMonoOn rcoth (Set.Ioi 0) := by
  have hsinh_ne : ∀ t ∈ Set.Ioi (0 : ℝ), Real.sinh t ≠ 0 :=
    fun t ht => (Real.sinh_pos_iff.mpr ht).ne'
  have hcont : ContinuousOn rcoth (Set.Ioi 0) := by
    unfold rcoth
    exact continuousOn_id.mul
      (Real.continuous_cosh.continuousOn.div Real.continuous_sinh.continuousOn hsinh_ne)
  have hderiv : ∀ t ∈ interior (Set.Ioi (0 : ℝ)), 0 < deriv rcoth t := by
    intro t ht
    rw [interior_Ioi] at ht
    have hs_pos : 0 < Real.sinh t := Real.sinh_pos_iff.mpr ht
    have hs_ne : Real.sinh t ≠ 0 := hs_pos.ne'
    have hquot : HasDerivAt (fun x => Real.cosh x / Real.sinh x)
        ((Real.sinh t * Real.sinh t - Real.cosh t * Real.cosh t) / (Real.sinh t) ^ 2) t :=
      (Real.hasDerivAt_cosh t).div (Real.hasDerivAt_sinh t) hs_ne
    have hprod : HasDerivAt rcoth
        (1 * (Real.cosh t / Real.sinh t) +
          t * ((Real.sinh t * Real.sinh t - Real.cosh t * Real.cosh t) / (Real.sinh t) ^ 2)) t :=
      (hasDerivAt_id t).mul hquot
    rw [hprod.deriv]
    have hcs : Real.cosh t ^ 2 - Real.sinh t ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq t
    have hnum : Real.sinh t * Real.sinh t - Real.cosh t * Real.cosh t = -1 := by
      nlinarith [hcs]
    have hsimp : 1 * (Real.cosh t / Real.sinh t) +
        t * ((Real.sinh t * Real.sinh t - Real.cosh t * Real.cosh t) / (Real.sinh t) ^ 2) =
        (Real.sinh t * Real.cosh t - t) / (Real.sinh t) ^ 2 := by
      rw [hnum]
      field_simp
      ring
    rw [hsimp]
    apply div_pos _ (sq_pos_of_pos hs_pos)
    have ht_pos : 0 < t := ht
    have h2t : 2 * t < Real.sinh (2 * t) := lt_sinh_of_pos (by linarith)
    rw [Real.sinh_two_mul] at h2t
    linarith
  exact strictMonoOn_of_deriv_pos (convex_Ioi 0) hcont hderiv

/-- On `(0, ∞)`, `r ↦ coth r = cosh r / sinh r` is strictly decreasing. -/
theorem coth_strictAnti : StrictAntiOn (fun r => Real.cosh r / Real.sinh r) (Set.Ioi 0) := by
  intro a ha b hb hab
  have ha_pos : 0 < Real.sinh a := Real.sinh_pos_iff.mpr ha
  have hb_pos : 0 < Real.sinh b := Real.sinh_pos_iff.mpr hb
  have hsub_pos : 0 < Real.sinh (b - a) := Real.sinh_pos_iff.mpr (sub_pos.mpr hab)
  rw [Real.sinh_sub] at hsub_pos
  rw [div_lt_div_iff₀ hb_pos ha_pos]
  linarith

/-- The `SPD₂` hyperbolic obstruction: for `r₁, r₂, R > 0` with `R < r₁ + r₂`,
`rcoth R < rcoth r₁ + rcoth r₂`, so `r₁ coth r₁ + r₂ coth r₂ = R coth R` has no solutions. -/
theorem spd2_coth_obstruction {r₁ r₂ R : ℝ}
    (hr₁ : 0 < r₁) (hr₂ : 0 < r₂) (hR : 0 < R) (hlt : R < r₁ + r₂) :
    rcoth R < rcoth r₁ + rcoth r₂ := by
  have hsum_pos : 0 < r₁ + r₂ := add_pos hr₁ hr₂
  have h1 : rcoth R < rcoth (r₁ + r₂) := rcoth_strictMono hR hsum_pos hlt
  have h2 : Real.cosh (r₁ + r₂) / Real.sinh (r₁ + r₂) < Real.cosh r₁ / Real.sinh r₁ :=
    coth_strictAnti hr₁ hsum_pos (by linarith)
  have h3 : Real.cosh (r₁ + r₂) / Real.sinh (r₁ + r₂) < Real.cosh r₂ / Real.sinh r₂ :=
    coth_strictAnti hr₂ hsum_pos (by linarith)
  have h4 : rcoth (r₁ + r₂) < rcoth r₁ + rcoth r₂ := by
    unfold rcoth
    have h2' : r₁ * (Real.cosh (r₁ + r₂) / Real.sinh (r₁ + r₂)) <
        r₁ * (Real.cosh r₁ / Real.sinh r₁) := mul_lt_mul_of_pos_left h2 hr₁
    have h3' : r₂ * (Real.cosh (r₁ + r₂) / Real.sinh (r₁ + r₂)) <
        r₂ * (Real.cosh r₂ / Real.sinh r₂) := mul_lt_mul_of_pos_left h3 hr₂
    linarith
  exact lt_trans h1 h4

/-- Contrast on `ℍ`: at the Eisenstein witness `θ₁ = θ₂ = w = π/2`, the spherical
cotangent law `θ₁ cot θ₁ + θ₂ cot θ₂ = w cot w` is satisfied identically (all equal `0`). -/
theorem quat_cot_witness :
    let θ₁ : ℝ := Real.pi / 2
    let θ₂ : ℝ := Real.pi / 2
    let w : ℝ := Real.pi / 2
    θ₁ * Real.cot θ₁ + θ₂ * Real.cot θ₂ = w * Real.cot w ∧
    w * Real.cot w = 0 := by
  have hcot : Real.cot (Real.pi / 2) = 0 := by
    rw [Real.cot_eq_cos_div_sin, Real.cos_pi_div_two, zero_div]
  simp [hcot]

/-!
## 3. General-`n` Operator Degeneracy Collapse Core
(`weyl_operator_rank.md`, Theorem 1.4(2))
-/

/-- Eigenvalue AM–GM rigidity via `log μᵢ ≤ μᵢ - 1`: if `μ : Fin n → ℝ` is strictly positive
with `∏ i, μ i = 1` and `∑ i, μ i ≤ n`, then every `μ i = 1`. -/
theorem am_gm_eq_one_of_prod_eq_one_sum_le {n : ℕ} (μ : Fin n → ℝ)
    (hpos : ∀ i, 0 < μ i) (hprod : ∏ i, μ i = 1) (hsum : ∑ i, μ i ≤ n) :
    ∀ i, μ i = 1 := by
  have hlog_sum : ∑ i : Fin n, Real.log (μ i) = 0 := by
    have hne : ∀ i ∈ (Finset.univ : Finset (Fin n)), μ i ≠ 0 := fun i _ => (hpos i).ne'
    rw [← Real.log_prod hne, hprod, Real.log_one]
  have hterm_nonneg : ∀ i ∈ (Finset.univ : Finset (Fin n)),
      0 ≤ (μ i - 1) - Real.log (μ i) := by
    intro i _
    linarith [Real.log_le_sub_one_of_pos (hpos i)]
  have hdiff_sum_le : ∑ i : Fin n, ((μ i - 1) - Real.log (μ i)) ≤ 0 := by
    have hsub : ∑ i : Fin n, ((μ i - 1) - Real.log (μ i)) =
        (∑ i : Fin n, μ i) - (n : ℝ) - ∑ i : Fin n, Real.log (μ i) := by
      simp [Finset.sum_sub_distrib]
    linarith
  have hdiff_sum_eq : ∑ i : Fin n, ((μ i - 1) - Real.log (μ i)) = 0 :=
    le_antisymm hdiff_sum_le (Finset.sum_nonneg hterm_nonneg)
  have hzero : ∀ i ∈ (Finset.univ : Finset (Fin n)), (μ i - 1) - Real.log (μ i) = 0 :=
    (Finset.sum_eq_zero_iff_of_nonneg hterm_nonneg).mp hdiff_sum_eq
  intro i
  have hlog_eq : Real.log (μ i) = μ i - 1 := by linarith [hzero i (Finset.mem_univ i)]
  by_contra hne
  have hlog_ne : Real.log (μ i) ≠ 0 := by
    intro h0
    have := congrArg Real.exp h0
    rw [Real.exp_log (hpos i), Real.exp_zero] at this
    exact hne this
  have hstrict := Real.add_one_lt_exp hlog_ne
  rw [Real.exp_log (hpos i)] at hstrict
  linarith

/-- Any symmetric positive-definite `n × n` real matrix with `det M = 1` and `trace M ≤ n`
must be the identity matrix `1`. -/
theorem spd_eq_one_of_det_eq_one_trace_le {n : ℕ} (M : Matrix (Fin n) (Fin n) ℝ)
    (hM : M.PosDef) (hdet : M.det = 1) (htr : M.trace ≤ n) : M = 1 := by
  have hH : M.IsHermitian := hM.isHermitian
  have hpos : ∀ i : Fin n, 0 < hH.eigenvalues i := hM.eigenvalues_pos
  have hprod : ∏ i : Fin n, hH.eigenvalues i = 1 := by
    simpa [hdet] using hH.det_eq_prod_eigenvalues.symm
  have hsum : ∑ i : Fin n, hH.eigenvalues i ≤ n := by
    simpa [hH.trace_eq_sum_eigenvalues] using htr
  have heig1 : ∀ i : Fin n, hH.eigenvalues i = 1 :=
    am_gm_eq_one_of_prod_eq_one_sum_le hH.eigenvalues hpos hprod hsum
  have hspec := hH.spectral_theorem
  have hdiag : Matrix.diagonal (RCLike.ofReal ∘ hH.eigenvalues) = (1 : Matrix (Fin n) (Fin n) ℝ) := by
    ext i j
    simp [Matrix.diagonal, Matrix.one_apply, heig1]
  rw [hspec, hdiag, map_one]

/-- Helper: if `A, B` are positive definite with `det(A + B) = det(A) * det(B)` (as holds
whenever `A + B = exp(ln A + ln B)`), then `det(A⁻¹ + B⁻¹) = 1`. -/
theorem op_degeneracy_det_inv_sum_eq_one {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ)
    (hA : A.PosDef) (hB : B.PosDef) (hdet : (A + B).det = A.det * B.det) :
    (A⁻¹ + B⁻¹).det = 1 := by
  have hAdet : A.det ≠ 0 := hA.det_pos.ne'
  have hBdet : B.det ≠ 0 := hB.det_pos.ne'
  have hAinv : A * A⁻¹ = 1 := Matrix.mul_nonsing_inv A (isUnit_iff_ne_zero.mpr hAdet)
  have hBinv : B⁻¹ * B = 1 := Matrix.nonsing_inv_mul B (isUnit_iff_ne_zero.mpr hBdet)
  have hmul : A * (A⁻¹ + B⁻¹) * B = A + B := by
    calc A * (A⁻¹ + B⁻¹) * B
        = A * A⁻¹ * B + A * (B⁻¹ * B) := by noncomm_ring
      _ = 1 * B + A * 1 := by rw [hAinv, hBinv]
      _ = A + B := by simp [add_comm]
  have hdet_eq : A.det * (A⁻¹ + B⁻¹).det * B.det = A.det * B.det := by
    calc A.det * (A⁻¹ + B⁻¹).det * B.det
        = (A * (A⁻¹ + B⁻¹) * B).det := by simp [Matrix.det_mul]
      _ = (A + B).det := by rw [hmul]
      _ = A.det * B.det := hdet
  have hAB : A.det * B.det ≠ 0 := mul_ne_zero hAdet hBdet
  have : (A⁻¹ + B⁻¹).det * (A.det * B.det) = 1 * (A.det * B.det) := by linarith
  exact mul_right_cancel₀ hAB this

/-- General-`n` operator degeneracy collapse (`weyl_operator_rank.md`, Thm. 1.4(2)):
given `A, B ∈ SPD_n` satisfying the weak Golden–Thompson trace bound `Tr(A⁻¹ + B⁻¹) ≤ n`
and `det(A⁻¹ + B⁻¹) = 1`, we necessarily have `A⁻¹ + B⁻¹ = 1`, `A + B = A * B`, and
`A * B = B * A`. -/
theorem op_degeneracy_comm_of_gt {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ)
    (hA : A.PosDef) (hB : B.PosDef)
    (hdet : (A⁻¹ + B⁻¹).det = 1) (htr : (A⁻¹ + B⁻¹).trace ≤ n) :
    A⁻¹ + B⁻¹ = 1 ∧ A + B = A * B ∧ A * B = B * A := by
  have hM : (A⁻¹ + B⁻¹).PosDef := hA.inv.add hB.inv
  have hinv_sum : A⁻¹ + B⁻¹ = 1 :=
    spd_eq_one_of_det_eq_one_trace_le (A⁻¹ + B⁻¹) hM hdet htr
  have hAinv : A * A⁻¹ = 1 := Matrix.mul_nonsing_inv A (isUnit_iff_ne_zero.mpr hA.det_pos.ne')
  have hBinv : B⁻¹ * B = 1 := Matrix.nonsing_inv_mul B (isUnit_iff_ne_zero.mpr hB.det_pos.ne')
  have hAB : A * B = A + B := by
    calc A * B = A * 1 * B := by simp
      _ = A * (A⁻¹ + B⁻¹) * B := by rw [hinv_sum]
      _ = A * A⁻¹ * B + A * (B⁻¹ * B) := by noncomm_ring
      _ = 1 * B + A * 1 := by rw [hAinv, hBinv]
      _ = A + B := by simp [add_comm]
  have hcomm : A * B = B * A := Hyperops.Groups.Hermitian.degeneracy_comm A B hAB
  exact ⟨hinv_sum, hAB.symm, hcomm⟩

/-!
## 4. Operator-Valued Rank `0 < Q ≤ I` Positive-Spectrum Factorization
(`weyl_operator_rank.md`, Theorem 2.3)
-/

/-- Every real eigenvalue of the product `P * K` of two real symmetric positive-definite
matrices is strictly positive. -/
theorem posDef_prod_eigenvalue_pos {n : ℕ} {P K : Matrix (Fin n) (Fin n) ℝ}
    (hP : P.PosDef) (hK : K.PosDef) {v : Fin n → ℝ} {lam : ℝ}
    (hv : v ≠ 0) (heig : (P * K).mulVec v = lam • v) : 0 < lam := by
  have hKv_pos : 0 < dotProduct v (K.mulVec v) := by
    simpa [star_trivial] using hK.dotProduct_mulVec_pos hv
  have hKv_ne : K.mulVec v ≠ 0 := by
    intro h0
    rw [h0, dotProduct_zero] at hKv_pos
    exact lt_irrefl 0 hKv_pos
  have hPKv_pos : 0 < dotProduct (K.mulVec v) (P.mulVec (K.mulVec v)) := by
    simpa [star_trivial] using hP.dotProduct_mulVec_pos hKv_ne
  have hprod : dotProduct (K.mulVec v) (P.mulVec (K.mulVec v)) =
      lam * dotProduct v (K.mulVec v) := by
    rw [Matrix.mulVec_mulVec, heig, dotProduct_smul, smul_eq_mul, dotProduct_comm]
  rw [hprod] at hPKv_pos
  exact pos_of_mul_pos_left hPKv_pos hKv_pos.le

/-- Algebraic factorization of the Weyl rank-`Q` Jacobian:
`L_Q * ((L_Q⁻¹ - 1) + M_A) = (1 - L_Q) + L_Q * M_A`. -/
theorem weyl_jacobian_factorization {n : ℕ} (L_Q M_A : Matrix (Fin n) (Fin n) ℝ)
    (hLQ : L_Q.PosDef) :
    L_Q * ((L_Q⁻¹ - 1) + M_A) = (1 - L_Q) + L_Q * M_A := by
  have hinv : L_Q * L_Q⁻¹ = 1 :=
    Matrix.mul_nonsing_inv L_Q (isUnit_iff_ne_zero.mpr hLQ.det_pos.ne')
  calc L_Q * ((L_Q⁻¹ - 1) + M_A)
      = L_Q * L_Q⁻¹ - L_Q + L_Q * M_A := by noncomm_ring
    _ = (1 - L_Q) + L_Q * M_A := by rw [hinv]

/-- If `0 < L_Q ≤ 1` (i.e. `L_Q.PosDef` and `(1 - L_Q).PosSemidef`), then
`L_Q⁻¹ - 1` is positive semidefinite, via the exact congruence identity
`L_Q⁻¹ - 1 = (1 - L_Q) + (1 - L_Q) * L_Q⁻¹ * (1 - L_Q)`. -/
theorem inv_sub_one_posSemidef {n : ℕ} {L_Q : Matrix (Fin n) (Fin n) ℝ}
    (hLQ : L_Q.PosDef) (hLQ_le : (1 - L_Q).PosSemidef) :
    (L_Q⁻¹ - 1).PosSemidef := by
  have hinv_r : L_Q * L_Q⁻¹ = 1 :=
    Matrix.mul_nonsing_inv L_Q (isUnit_iff_ne_zero.mpr hLQ.det_pos.ne')
  have hinv_l : L_Q⁻¹ * L_Q = 1 :=
    Matrix.nonsing_inv_mul L_Q (isUnit_iff_ne_zero.mpr hLQ.det_pos.ne')
  have hid : (1 - L_Q) + (1 - L_Q) * L_Q⁻¹ * (1 - L_Q) = L_Q⁻¹ - 1 := by
    calc (1 - L_Q) + (1 - L_Q) * L_Q⁻¹ * (1 - L_Q)
        = (1 - L_Q) + (L_Q⁻¹ - L_Q * L_Q⁻¹) * (1 - L_Q) := by noncomm_ring
      _ = (1 - L_Q) + (L_Q⁻¹ - 1) * (1 - L_Q) := by rw [hinv_r]
      _ = 1 - L_Q + L_Q⁻¹ - L_Q⁻¹ * L_Q - 1 + L_Q := by noncomm_ring
      _ = 1 - L_Q + L_Q⁻¹ - 1 - 1 + L_Q := by rw [hinv_l]
      _ = L_Q⁻¹ - 1 := by abel
  rw [← hid]
  have hsymm : (1 - L_Q)ᴴ = 1 - L_Q := hLQ_le.isHermitian
  have hcong : ((1 - L_Q) * L_Q⁻¹ * (1 - L_Q)).PosSemidef := by
    have := hLQ.inv.posSemidef.conjTranspose_mul_mul_same (1 - L_Q)
    rwa [hsymm] at this
  exact hLQ_le.add hcong

/-- Positive-spectrum factorization for operator-valued rank `0 < Q ≤ I`:
every real eigenvalue of the Weyl Jacobian `(1 - L_Q) + L_Q * M_A = L_Q * ((L_Q⁻¹ - 1) + M_A)`
is strictly positive (no fold points can ever occur for `0 < Q ≤ I`). -/
theorem weyl_rank_spectrum_pos {n : ℕ} {L_Q M_A : Matrix (Fin n) (Fin n) ℝ}
    (hLQ : L_Q.PosDef) (hLQ_le : (1 - L_Q).PosSemidef) (hMA : M_A.PosDef)
    {v : Fin n → ℝ} {lam : ℝ}
    (hv : v ≠ 0) (heig : ((1 - L_Q) + L_Q * M_A).mulVec v = lam • v) : 0 < lam := by
  have hK : ((L_Q⁻¹ - 1) + M_A).PosDef :=
    Matrix.PosDef.posSemidef_add (inv_sub_one_posSemidef hLQ hLQ_le) hMA
  rw [← weyl_jacobian_factorization L_Q M_A hLQ] at heig
  exact posDef_prod_eigenvalue_pos hLQ hK hv heig

/-- Corollary (Zero fold points on `0 < Q ≤ I`): the Weyl Jacobian `(1 - L_Q) + L_Q * M_A`
has trivial kernel, hence is invertible everywhere on `SPD_n`. -/
theorem weyl_rank_no_fold_points {n : ℕ} {L_Q M_A : Matrix (Fin n) (Fin n) ℝ}
    (hLQ : L_Q.PosDef) (hLQ_le : (1 - L_Q).PosSemidef) (hMA : M_A.PosDef)
    {v : Fin n → ℝ} (hker : ((1 - L_Q) + L_Q * M_A).mulVec v = 0) : v = 0 := by
  by_contra hv
  have hpos := weyl_rank_spectrum_pos hLQ hLQ_le hMA hv (by rw [zero_smul]; exact hker)
  exact lt_irrefl 0 hpos

/-!
## 5. Universal Bilinear Algebra Pencil & Exact `q = 1/2` Octonion Zero-Divisor Witness
(`algebra_interpolation.md`, Theorem 1.2 & Theorem 2.4)
-/

section BilinearPencil

variable {A : Type*} [AddCommGroup A] [Module ℝ A]

/-- Universal bilinear algebra pencil `m_q = (1 - q) • m₀ + q • m₁`. -/
def pencil (m₀ m₁ : A →ₗ[ℝ] A →ₗ[ℝ] A) (q : ℝ) : A →ₗ[ℝ] A →ₗ[ℝ] A :=
  (1 - q) • m₀ + q • m₁

/-- Associator `[x, y, z]_m := m(m(x, y), z) - m(x, m(y, z))`. -/
def assoc (m : A →ₗ[ℝ] A →ₗ[ℝ] A) (x y z : A) : A :=
  m (m x y) z - m x (m y z)

/-- Mixed associator
`M(x, y, z) := m₀(m₁(x, y), z) + m₁(m₀(x, y), z) - m₀(x, m₁(y, z)) - m₁(x, m₀(y, z))`. -/
def mixedAssoc (m₀ m₁ : A →ₗ[ℝ] A →ₗ[ℝ] A) (x y z : A) : A :=
  m₀ (m₁ x y) z + m₁ (m₀ x y) z - m₀ x (m₁ y z) - m₁ x (m₀ y z)

/-- Unitality persistence: a common two-sided unit `e` of `m₀` and `m₁` remains a two-sided
unit of `pencil m₀ m₁ q` for every `q : ℝ`. -/
theorem pencil_unital (m₀ m₁ : A →ₗ[ℝ] A →ₗ[ℝ] A) (e : A)
    (h₀ : ∀ x, m₀ e x = x ∧ m₀ x e = x)
    (h₁ : ∀ x, m₁ e x = x ∧ m₁ x e = x)
    (q : ℝ) (x : A) :
    pencil m₀ m₁ q e x = x ∧ pencil m₀ m₁ q x e = x := by
  constructor
  · simp only [pencil, LinearMap.add_apply, LinearMap.smul_apply, (h₀ x).1, (h₁ x).1]
    module
  · simp only [pencil, LinearMap.add_apply, LinearMap.smul_apply, (h₀ x).2, (h₁ x).2]
    module

/-- Stationary-set characterization: for `q ≠ 0`, `pencil m₀ m₁ q x y = m₀ x y` iff
`m₁ x y = m₀ x y`. -/
theorem pencil_stationary_iff (m₀ m₁ : A →ₗ[ℝ] A →ₗ[ℝ] A) {q : ℝ} (hq : q ≠ 0) (x y : A) :
    pencil m₀ m₁ q x y = m₀ x y ↔ m₁ x y = m₀ x y := by
  simp only [pencil, LinearMap.add_apply, LinearMap.smul_apply]
  constructor
  · intro h
    have hdiff : q • (m₁ x y - m₀ x y) = 0 := by
      calc q • (m₁ x y - m₀ x y)
          = ((1 - q) • m₀ x y + q • m₁ x y) - m₀ x y := by module
        _ = m₀ x y - m₀ x y := by rw [h]
        _ = 0 := sub_self _
    have hsub : m₁ x y - m₀ x y = 0 := (smul_eq_zero.mp hdiff).resolve_left hq
    exact sub_eq_zero.mp hsub
  · intro h
    rw [h]
    module

/-- Exact quadratic associator identity for bilinear pencils (`algebra_interpolation.md`, (1.6)):
`[x, y, z]_q = (1 - q)^2 • [x, y, z]₀ + q^2 • [x, y, z]₁ + (q * (1 - q)) • M(x, y, z)`. -/
theorem pencil_assoc_quadratic (m₀ m₁ : A →ₗ[ℝ] A →ₗ[ℝ] A) (q : ℝ) (x y z : A) :
    assoc (pencil m₀ m₁ q) x y z =
      (1 - q) ^ 2 • assoc m₀ x y z +
      q ^ 2 • assoc m₁ x y z +
      (q * (1 - q)) • mixedAssoc m₀ m₁ x y z := by
  simp only [assoc, mixedAssoc, pencil, LinearMap.add_apply, LinearMap.smul_apply,
    map_add, map_smul]
  module

end BilinearPencil

/-- Dual-quaternion multiplication `mDQ` on `ℍ × ℍ`:
`(a, b) *₀ (c, d) = (a * c, a * d + b * c)`. -/
noncomputable def mDQ (x y : Quaternion ℝ × Quaternion ℝ) : Quaternion ℝ × Quaternion ℝ :=
  (x.1 * y.1, x.1 * y.2 + x.2 * y.1)

/-- Cayley–Dickson octonion multiplication `mOct` on `ℍ × ℍ`:
`(a, b) *₁ (c, d) = (a * c - star d * b, d * a + b * star c)`. -/
noncomputable def mOct (x y : Quaternion ℝ × Quaternion ℝ) : Quaternion ℝ × Quaternion ℝ :=
  (x.1 * y.1 - star y.2 * x.2, y.2 * x.1 + x.2 * star y.1)

/-- Dual-quaternion-to-octonion bilinear pencil on `ℍ × ℍ`:
`octPencil q x y = (1 - q) • mDQ x y + q • mOct x y`. -/
noncomputable def octPencil (q : ℝ) (x y : Quaternion ℝ × Quaternion ℝ) :
    Quaternion ℝ × Quaternion ℝ :=
  (1 - q) • mDQ x y + q • mOct x y

/-- Exact `q = 1/2` octonion-pencil zero-divisor witness family (`algebra_interpolation.md`,
Thm. 2.4(2)): for every `r : ℝ`, `x = (i, r • j)` and `y = (-(r/2) • i, j)` are both
nonzero and satisfy `octPencil (1/2) x y = 0`. -/
theorem octPencil_half_zero_divisor (r : ℝ) :
    let qI : Quaternion ℝ := ⟨0, 1, 0, 0⟩
    let qJ : Quaternion ℝ := ⟨0, 0, 1, 0⟩
    let x : Quaternion ℝ × Quaternion ℝ := (qI, r • qJ)
    let y : Quaternion ℝ × Quaternion ℝ := ((-(r / 2)) • qI, qJ)
    x ≠ 0 ∧ y ≠ 0 ∧ octPencil (1 / 2) x y = 0 := by
  intro qI qJ x y
  have hI_sq : qI * qI = (-1 : Quaternion ℝ) := by
    apply QuaternionAlgebra.ext
    · rw [Quaternion.re_mul, Quaternion.re_neg, Quaternion.re_one]; dsimp [qI]; norm_num
    · rw [Quaternion.imI_mul, Quaternion.imI_neg, Quaternion.imI_one]; dsimp [qI]; norm_num
    · rw [Quaternion.imJ_mul, Quaternion.imJ_neg, Quaternion.imJ_one]; dsimp [qI]; norm_num
    · rw [Quaternion.imK_mul, Quaternion.imK_neg, Quaternion.imK_one]; dsimp [qI]; norm_num
  have hJ_sq : qJ * qJ = (-1 : Quaternion ℝ) := by
    apply QuaternionAlgebra.ext
    · rw [Quaternion.re_mul, Quaternion.re_neg, Quaternion.re_one]; dsimp [qJ]; norm_num
    · rw [Quaternion.imI_mul, Quaternion.imI_neg, Quaternion.imI_one]; dsimp [qJ]; norm_num
    · rw [Quaternion.imJ_mul, Quaternion.imJ_neg, Quaternion.imJ_one]; dsimp [qJ]; norm_num
    · rw [Quaternion.imK_mul, Quaternion.imK_neg, Quaternion.imK_one]; dsimp [qJ]; norm_num
  have hJI : qJ * qI = -(qI * qJ) := by
    apply QuaternionAlgebra.ext
    · rw [Quaternion.re_mul, Quaternion.re_neg, Quaternion.re_mul]; dsimp [qI, qJ]; norm_num
    · rw [Quaternion.imI_mul, Quaternion.imI_neg, Quaternion.imI_mul]; dsimp [qI, qJ]; norm_num
    · rw [Quaternion.imJ_mul, Quaternion.imJ_neg, Quaternion.imJ_mul]; dsimp [qI, qJ]; norm_num
    · rw [Quaternion.imK_mul, Quaternion.imK_neg, Quaternion.imK_mul]; dsimp [qI, qJ]; norm_num
  have hI_star : star qI = -qI := Quaternion.star_eq_neg.mpr rfl
  have hJ_star : star qJ = -qJ := Quaternion.star_eq_neg.mpr rfl
  refine ⟨?_, ?_, ?_⟩
  · intro hx
    have h1 := congrArg (fun p : Quaternion ℝ × Quaternion ℝ => p.1.imI) hx
    rw [Prod.fst_zero, Quaternion.imI_zero] at h1
    dsimp [x, qI] at h1
    norm_num at h1
  · intro hy
    have h2 := congrArg (fun p : Quaternion ℝ × Quaternion ℝ => p.2.imJ) hy
    rw [Prod.snd_zero, Quaternion.imJ_zero] at h2
    dsimp [y, qJ] at h2
    norm_num at h2
  · apply Prod.ext
    · simp only [octPencil, mDQ, mOct, x, y, Prod.fst_add, Prod.smul_fst, Prod.fst_zero,
        mul_smul_comm, smul_mul_assoc, hI_sq, hJ_star, neg_mul, hJ_sq]
      module
    · simp only [octPencil, mDQ, mOct, x, y, Prod.snd_add, Prod.smul_snd, Prod.snd_zero,
        Quaternion.star_smul, hI_star, mul_smul_comm, smul_mul_assoc, mul_neg, hJI]
      module

end Hyperops.Groups.NonCommDegeneracy

#print axioms Hyperops.Groups.NonCommDegeneracy.quat_witness_noncomm
#print axioms Hyperops.Groups.NonCommDegeneracy.quat_witness_off_hyperbola
#print axioms Hyperops.Groups.NonCommDegeneracy.quat_witness_unit_pure
#print axioms Hyperops.Groups.NonCommDegeneracy.quat_witness_degeneracy
#print axioms Hyperops.Groups.NonCommDegeneracy.rcoth_strictMono
#print axioms Hyperops.Groups.NonCommDegeneracy.coth_strictAnti
#print axioms Hyperops.Groups.NonCommDegeneracy.spd2_coth_obstruction
#print axioms Hyperops.Groups.NonCommDegeneracy.quat_cot_witness
#print axioms Hyperops.Groups.NonCommDegeneracy.am_gm_eq_one_of_prod_eq_one_sum_le
#print axioms Hyperops.Groups.NonCommDegeneracy.spd_eq_one_of_det_eq_one_trace_le
#print axioms Hyperops.Groups.NonCommDegeneracy.op_degeneracy_det_inv_sum_eq_one
#print axioms Hyperops.Groups.NonCommDegeneracy.op_degeneracy_comm_of_gt
#print axioms Hyperops.Groups.NonCommDegeneracy.posDef_prod_eigenvalue_pos
#print axioms Hyperops.Groups.NonCommDegeneracy.weyl_jacobian_factorization
#print axioms Hyperops.Groups.NonCommDegeneracy.inv_sub_one_posSemidef
#print axioms Hyperops.Groups.NonCommDegeneracy.weyl_rank_spectrum_pos
#print axioms Hyperops.Groups.NonCommDegeneracy.weyl_rank_no_fold_points
#print axioms Hyperops.Groups.NonCommDegeneracy.pencil_unital
#print axioms Hyperops.Groups.NonCommDegeneracy.pencil_stationary_iff
#print axioms Hyperops.Groups.NonCommDegeneracy.pencil_assoc_quadratic
#print axioms Hyperops.Groups.NonCommDegeneracy.octPencil_half_zero_divisor
