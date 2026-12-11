/-
# Round 2: the s = 1/2 slice is a Tsallis + log-barrier hybrid

Informal source: `D:\claudes_corner\notes\opgroups2\optimization.md`, Round 2 §R1.

On the (s,q) surface, `Phi'_{s,q}(x) = ((1-q) + q x^{-s})^{1/s}`. At `s = 1/2` this is `((1-q) + q/√x)^2`, and an
antiderivative is

  `(1-q)^2 x + 4 q (1-q) √x + q^2 log x`,

so `-Phi_{1/2,q}` = (linear) + `4q(1-q)` · (1/2-Tsallis, `-√x`) + `q^2` · (log barrier, `-log x`).
On the simplex the linear term is constant, so FTRL with `A · (-Phi_{1/2,q})` is exactly FTRL with the
Tsallis + log-barrier hybrid with weights `4 A q(1-q)` and `A q^2`.
-/
import Mathlib

namespace Hyperops.Groups.Optimization2

open Real

/-- antiderivative of `((1-q) + q/√x)^2` on `x > 0`. -/
noncomputable def PhiHalf (q x : ℝ) : ℝ :=
  (1 - q) ^ 2 * x + 4 * q * (1 - q) * Real.sqrt x + q ^ 2 * Real.log x

theorem hasDerivAt_PhiHalf (q : ℝ) {x : ℝ} (hx : 0 < x) :
    HasDerivAt (PhiHalf q) (((1 - q) + q / Real.sqrt x) ^ 2) x := by
  have hs := Real.hasDerivAt_sqrt hx.ne'
  have h := (((hasDerivAt_id' x).const_mul ((1 - q) ^ 2)).add (hs.const_mul (4 * q * (1 - q)))).add
    ((Real.hasDerivAt_log hx.ne').const_mul (q ^ 2))
  show HasDerivAt (fun y => (1 - q) ^ 2 * y + 4 * q * (1 - q) * Real.sqrt y + q ^ 2 * Real.log y) _ x
  refine h.congr_deriv ?_
  have h2 : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx
  have h1 : Real.sqrt x ^ 2 = x := Real.sq_sqrt hx.le
  rw [show x⁻¹ = (Real.sqrt x ^ 2)⁻¹ by rw [h1]]
  field_simp
  ring

/-- the decomposition of `-PhiHalf` into linear + Tsallis + log-barrier parts (definitional). -/
theorem neg_PhiHalf_decomp (q x : ℝ) :
    -PhiHalf q x = (1 - q) ^ 2 * (-x) + 4 * q * (1 - q) * (-Real.sqrt x) + q ^ 2 * (-Real.log x) := by
  unfold PhiHalf; ring

/-- the hybrid weights: Tsallis weight `4q(1-q) ≥ 0` and log-barrier weight `q^2 ≥ 0` on `[0,1]`;
their ratio (log-barrier : Tsallis) is `c/4` with `c = q/(1-q)`. -/
theorem hybrid_weights {q : ℝ} (h0 : 0 ≤ q) (h1 : q < 1) :
    0 ≤ 4 * q * (1 - q) ∧ 0 ≤ q ^ 2 ∧ q ^ 2 / (4 * q * (1 - q)) = (q / (1 - q)) / 4 ∨ q = 0 := by
  rcases eq_or_lt_of_le h0 with h | h
  · right; exact h.symm
  · left
    refine ⟨by nlinarith, by positivity, ?_⟩
    have : (1 - q) ≠ 0 := by linarith
    field_simp

end Hyperops.Groups.Optimization2
