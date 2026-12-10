/-
# Hilbert-space side of Construction A: algebraic core lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\hilbert_rank.md`.
Self-contained. `Φ_q(z) = (1−q) z + q log z`, crossover / ω-zero `c = q/(1−q)`.

* `im_Phi_pos`      : `0 ≤ q ≤ 1`, `Im z > 0` ⇒ `Im Φ_q(z) > 0` (Φ_q is a Pick function).
* `im_Phi_negAxis`  : on the negative axis (principal log) `Im Φ_q(x) = q π`: the boundary
                      `(−∞,0)` goes to the horizontal line `Im u = qπ` (the slit).
* `dPhi_omega_zero` : `Φ_q′(−c) = 0`: the fold of that boundary sits at the ω-zero.
* `slit_tip`        : `Φ_q(−c) = q(−1 − ln α)` with `α = (1−q)/q`, i.e. the slit tip is the image
                      of the Wright-ω branch point `−1 + iπ` under `w ↦ q(w − ln α)`.
* `fold_on_carrier_iff` : for `q ≠ 1`, the zero `q/(q−1)` of `Φ_q′` lies in `(0,∞)` iff `q < 0 ∨ 1 < q`
                      (the cases where the rank-q translations stop being a unitary group).
* `transition_kernel_identity` : `q′B − (1−q′)A = (q−q′)η` (collapse of the `F_q → F_q′` kernel).
* `ratio_sub_left`, `ratio_sub_right` : the commutator ratio `r = Φ_q′/Φ_{q′}′` minus its two
                      end values `q/q′` (x→0) and `(1−q)/(1−q′)` (x→∞), in closed form.
-/
import Mathlib

namespace Hyperops.Groups.HilbertRank

open Complex

/-- `Φ_q` on `ℂ` with the principal logarithm. -/
noncomputable def PhiC (q : ℝ) (z : ℂ) : ℂ := ((1 - q : ℝ) : ℂ) * z + (q : ℂ) * Complex.log z

lemma im_PhiC (q : ℝ) (z : ℂ) : (PhiC q z).im = (1 - q) * z.im + q * z.arg := by
  simp [PhiC, Complex.log_im]

theorem im_Phi_pos {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) {z : ℂ} (hz : 0 < z.im) :
    0 < (PhiC q z).im := by
  rw [im_PhiC]
  have harg : 0 ≤ z.arg := Complex.arg_nonneg_iff.mpr hz.le
  rcases lt_or_eq_of_le hq1 with h | h
  · have : 0 < (1 - q) * z.im := mul_pos (by linarith) hz
    nlinarith [mul_nonneg hq0 harg]
  · subst h
    have hne : z.arg ≠ 0 := by
      intro h0
      have := (Complex.arg_eq_zero_iff.mp h0).2
      linarith
    have : 0 < z.arg := lt_of_le_of_ne harg (Ne.symm hne)
    simpa using this

theorem im_Phi_negAxis (q : ℝ) {x : ℝ} (hx : x < 0) :
    (PhiC q (x : ℂ)).im = q * Real.pi := by
  rw [im_PhiC, Complex.arg_ofReal_of_neg hx]
  simp

theorem dPhi_omega_zero {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    (1 - q) + q / (-(q / (1 - q))) = 0 := by
  have h1 : (1 - q) ≠ 0 := by linarith
  have h2 : q ≠ 0 := hq0.ne'
  field_simp
  ring

theorem slit_tip {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    (1 - q) * (-(q / (1 - q))) + q * Real.log (q / (1 - q))
      = q * (-1 - Real.log ((1 - q) / q)) := by
  have h1 : (1 - q) ≠ 0 := by linarith
  have hl : Real.log (q / (1 - q)) = - Real.log ((1 - q) / q) := by
    rw [← Real.log_inv, inv_div]
  rw [hl]
  field_simp
  ring

theorem fold_on_carrier_iff {q : ℝ} (_hq : q ≠ 1) :
    0 < q / (q - 1) ↔ q < 0 ∨ 1 < q := by
  rw [div_pos_iff]
  constructor
  · rintro (⟨h1, h2⟩ | ⟨h1, h2⟩)
    · right; linarith
    · left; exact h1
  · rintro (h | h)
    · right; exact ⟨h, by linarith⟩
    · left; exact ⟨by linarith, by linarith⟩

theorem transition_kernel_identity (q q' ξ η : ℝ) :
    q' * ((1 - q') * ξ - (1 - q) * η) - (1 - q') * (q' * ξ - q * η) = (q - q') * η := by
  ring

/-- `r(x) − q/q′ = x (q′ − q) / (q′ ((1−q′)x + q′))`. -/
theorem ratio_sub_left {q q' x : ℝ} (hq' : q' ≠ 0) (hd : (1 - q') * x + q' ≠ 0) :
    ((1 - q) * x + q) / ((1 - q') * x + q') - q / q'
      = x * (q' - q) / (q' * ((1 - q') * x + q')) := by
  rw [div_sub_div _ _ hd hq', div_eq_div_iff (mul_ne_zero hd hq') (mul_ne_zero hq' hd)]
  ring

/-- `r(x) − (1−q)/(1−q′) = (q − q′) / ((1−q′)((1−q′)x + q′))`. -/
theorem ratio_sub_right {q q' x : ℝ} (hq' : 1 - q' ≠ 0) (hd : (1 - q') * x + q' ≠ 0) :
    ((1 - q) * x + q) / ((1 - q') * x + q') - (1 - q) / (1 - q')
      = (q - q') / ((1 - q') * ((1 - q') * x + q')) := by
  rw [div_sub_div _ _ hd hq', div_eq_div_iff (mul_ne_zero hd hq') (mul_ne_zero hq' hd)]
  ring

end Hyperops.Groups.HilbertRank

#print axioms Hyperops.Groups.HilbertRank.im_Phi_pos
#print axioms Hyperops.Groups.HilbertRank.slit_tip
#print axioms Hyperops.Groups.HilbertRank.ratio_sub_right
