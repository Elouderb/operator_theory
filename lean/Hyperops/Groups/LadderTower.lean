/-
# The ladder as a tower: where the ω-zero sits

Informal source: `claudes_corner/notes/opgroups2/ladder_tower.md` (round 5).

Every commutative strip `n → n+1` has generator `G = (1-q)·V + q·log ∘ V` with `V = log^{n-1}`
(Construction A is `V = id`; strip `0 → 1` is `V = exp`).  The ω-zero of every strip is the
pull-back of Construction A's single zero `p_q = -q/(1-q)`:

* `omega_zero` : `(1-q) + q / p_q = 0`  (the zero of `ω_q = (1-q)dx + q dx/x`);
* `strip_deriv_zero` : if `V x = p_q` then `G` is critical at `x`;
* `strip_deriv_ne_zero` : if `V' x ≠ 0` and `V x ∉ {0, p_q}` then `G' x ≠ 0` (no other zeros);
* `step_inverse_crit` : the strip-3→4 step inverse `g = Φ_q / c` is critical exactly at `p_q`
  (special case `V = id`).
-/
import Mathlib

namespace Hyperops.Groups.LadderTower

open Real

/-- The zero of `ω_q`. -/
noncomputable def pz (q : ℝ) : ℝ := -q / (1 - q)

theorem pz_ne_zero {q : ℝ} (hq0 : q ≠ 0) (hq1 : q ≠ 1) : pz q ≠ 0 := by
  unfold pz
  have : (1 - q) ≠ 0 := sub_ne_zero.mpr (Ne.symm hq1)
  exact div_ne_zero (neg_ne_zero.mpr hq0) this

theorem omega_zero {q : ℝ} (hq0 : q ≠ 0) (hq1 : q ≠ 1) : (1 - q) + q / pz q = 0 := by
  unfold pz
  have h1 : (1 - q) ≠ 0 := sub_ne_zero.mpr (Ne.symm hq1)
  field_simp
  ring

/-- Derivative of a strip generator `(1-q) V + q log V`. -/
theorem strip_hasDeriv {V : ℝ → ℝ} {v x q : ℝ} (hV : HasDerivAt V v x) (hx : V x ≠ 0) :
    HasDerivAt (fun y => (1 - q) * V y + q * Real.log (V y))
      (v * ((1 - q) + q / V x)) x := by
  have h := ((hV.const_mul (1 - q)).add ((hV.log hx).const_mul q))
  have e : (1 - q) * v + q * (v / V x) = v * ((1 - q) + q / V x) := by ring
  rw [e] at h
  exact h

/-- The pulled-back zero: wherever `V x = p_q` the strip generator is critical. -/
theorem strip_deriv_zero {V : ℝ → ℝ} {v x q : ℝ} (hq0 : q ≠ 0) (hq1 : q ≠ 1)
    (hV : HasDerivAt V v x) (hx : V x = pz q) :
    HasDerivAt (fun y => (1 - q) * V y + q * Real.log (V y)) 0 x := by
  have hne : V x ≠ 0 := by rw [hx]; exact pz_ne_zero hq0 hq1
  have h := strip_hasDeriv (q := q) hV hne
  rw [hx, omega_zero hq0 hq1, mul_zero] at h
  exact h

/-- No other critical points: if `V' ≠ 0` and `V x ∉ {0, p_q}`, the derivative is nonzero. -/
theorem strip_deriv_ne_zero {V : ℝ → ℝ} {v x q : ℝ} (hq1 : q ≠ 1) (hv : v ≠ 0)
    (hx0 : V x ≠ 0) (hxp : V x ≠ pz q) :
    v * ((1 - q) + q / V x) ≠ 0 := by
  refine mul_ne_zero hv ?_
  intro h
  apply hxp
  have h1 : (1 - q) ≠ 0 := sub_ne_zero.mpr (Ne.symm hq1)
  unfold pz
  field_simp at h ⊢
  linarith

/-- Strip 3→4: the step inverse `g = Φ_q / c` has derivative `((1-q) + q/x)/c`, zero at `p_q`. -/
theorem step_inverse_crit {q c : ℝ} (hq0 : q ≠ 0) (hq1 : q ≠ 1) :
    HasDerivAt (fun y => ((1 - q) * y + q * Real.log y) / c) 0 (pz q) := by
  have h := (strip_deriv_zero (V := id) (v := 1) (x := pz q) hq0 hq1 (hasDerivAt_id _) rfl)
  have h2 := h.div_const c
  simpa using h2

end Hyperops.Groups.LadderTower
