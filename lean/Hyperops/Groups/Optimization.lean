/-
# The rank-q generator as a mirror map

Informal source: `D:\claudes_corner\notes\opgroups2\optimization.md`.

Mirror potential `psi_q x = (1-q) x^2/2 + q (x log x - x)` on `x > 0`; its derivative is the generator
`Phi_q x = (1-q) x + q log x`. We prove:
* `conj_value`: the Legendre value at the dual point `Phi_q x` is `(1-q) x^2/2 + q x`;
* `bregman_eq`: the Bregman divergence is `q * KL + (1-q)/2 * (x-y)^2`;
* `bregman_nonneg`: it is nonnegative for `0 ≤ q ≤ 1` (hence Fenchel–Young);
* `hess_ge_one`: the curvature `(1-q) + q/x` is `≥ 1` on `(0,1]` (1-strong convexity on the simplex, all q);
* `prox_stationary`: `Phi_q x = (1-q) v` is the stationarity condition of the entropy prox
  `argmin q (x log x - x) + (1-q)/2 (x - v)^2` (so `Phi_q⁻¹` is the prox of the entropy, a known Lambert-W map).
-/
import Mathlib

namespace Hyperops.Groups.Optimization

open Real

noncomputable def Phi (q x : ℝ) : ℝ := (1 - q) * x + q * Real.log x

noncomputable def psi (q x : ℝ) : ℝ := (1 - q) * x ^ 2 / 2 + q * (x * Real.log x - x)

/-- generalized KL term -/
noncomputable def kl (x y : ℝ) : ℝ := x * Real.log (x / y) - x + y

theorem hasDerivAt_xlogx {x : ℝ} (hx : 0 < x) :
    HasDerivAt (fun y => y * Real.log y) (Real.log x + 1) x := by
  have h := (hasDerivAt_id' x).mul (Real.hasDerivAt_log hx.ne')
  exact h.congr_deriv (by rw [mul_inv_cancel₀ hx.ne']; ring)

theorem hasDerivAt_psi (q : ℝ) {x : ℝ} (hx : 0 < x) : HasDerivAt (psi q) (Phi q x) x := by
  have h2 : HasDerivAt (fun y : ℝ => y ^ 2) (2 * x) x :=
    (hasDerivAt_pow 2 x).congr_deriv (by norm_num)
  have h := ((h2.const_mul (1 - q)).div_const 2).add
    (((hasDerivAt_xlogx hx).sub (hasDerivAt_id' x)).const_mul q)
  show HasDerivAt (fun y => (1 - q) * y ^ 2 / 2 + q * (y * Real.log y - y)) (Phi q x) x
  exact h.congr_deriv (by unfold Phi; ring)

theorem conj_value (q x : ℝ) : Phi q x * x - psi q x = (1 - q) * x ^ 2 / 2 + q * x := by
  unfold Phi psi; ring

theorem bregman_eq (q : ℝ) {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    psi q x - psi q y - Phi q y * (x - y) = q * kl x y + (1 - q) / 2 * (x - y) ^ 2 := by
  unfold psi Phi kl
  rw [Real.log_div hx.ne' hy.ne']
  ring

theorem kl_nonneg {x y : ℝ} (hx : 0 < x) (hy : 0 < y) : 0 ≤ kl x y := by
  unfold kl
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  have hl : Real.log (x / y) = - Real.log (y / x) := by
    rw [← Real.log_inv, inv_div]
  rw [hl]
  have : x * Real.log (y / x) ≤ x * (y / x - 1) := mul_le_mul_of_nonneg_left h hx.le
  have e : x * (y / x - 1) = y - x := by field_simp
  nlinarith [this, e]

theorem bregman_nonneg {q x y : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hx : 0 < x) (hy : 0 < y) :
    0 ≤ psi q x - psi q y - Phi q y * (x - y) := by
  rw [bregman_eq q hx hy]
  have := kl_nonneg hx hy
  have : 0 ≤ (1 - q) / 2 * (x - y) ^ 2 := by
    apply mul_nonneg; linarith; positivity
  positivity

/-- Fenchel–Young with equality case: `θ y - psi y ≤ θ x - psi x` when `θ = Phi x`. -/
theorem fenchel_young {q x y : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hx : 0 < x) (hy : 0 < y) :
    Phi q x * y - psi q y ≤ (1 - q) * x ^ 2 / 2 + q * x := by
  have h := bregman_nonneg hq0 hq1 hy hx
  rw [← conj_value q x]
  nlinarith [h]

theorem hess_ge_one {q x : ℝ} (hq0 : 0 ≤ q) (hx : 0 < x) (hx1 : x ≤ 1) : 1 ≤ (1 - q) + q / x := by
  have : q ≤ q / x := by
    rw [le_div_iff₀ hx]; nlinarith
  linarith

/-- the entropy-prox objective has derivative `Phi q x - (1-q) v`. -/
theorem prox_stationary (q v : ℝ) {x : ℝ} (hx : 0 < x) :
    HasDerivAt (fun x => q * (x * Real.log x - x) + (1 - q) / 2 * (x - v) ^ 2)
      (Phi q x - (1 - q) * v) x := by
  have h2 : HasDerivAt (fun y : ℝ => (y - v) ^ 2) (2 * (x - v)) x :=
    (((hasDerivAt_id' x).sub_const v).pow 2).congr_deriv (by norm_num)
  have h := (((hasDerivAt_xlogx hx).sub (hasDerivAt_id' x)).const_mul q).add
    (h2.const_mul ((1 - q) / 2))
  exact h.congr_deriv (by unfold Phi; ring)

end Hyperops.Groups.Optimization
