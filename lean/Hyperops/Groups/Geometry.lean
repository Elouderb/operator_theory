/-
# Geometric readings of the strips: elementary identities

Informal source: `D:\claudes_corner\notes\opgroups2\geometry.md`.

* `sqrt2_self_measuring` : the side-`√2` cube has volume 2 in dimension 2 and 4 in dimension 4;
* `lse_base_forced`      : `2 b² = b⁴ ↔ b² = 2` for `b > 0` (two `b`-squares = one `b`-tesseract);
* `elasticity`           : `L Φ_q'(L) − Φ_q(L) = q (1 − log L)`, so the self-measuring dimension
                           is parabolic (`λ = 1`) exactly at `L = e`, for every `q`;
* `midpoint_two_four`    : `Φ_q 4 = 2 Φ_q 2` (2 is the `μ_q`-midpoint of `e_q` and 4);
* `wedge_pencil`         : `ω_q ∧ ω_{q'} = (q' − q) du∧dv` (coefficient identity);
* `two_two_iff`          : for the sl₂ law with curvature `τ` and identity `e`,
                           `2 ∘ 2 = 4 ↔ e = τ (4−e)(2−e)²`;
* `aff_rung_noncomm`, `aff_rung_nonassoc` : the `ε = 1` Aff(1) projection `a ⋆ b = a + a b`
                           is neither commutative nor associative.
-/
import Hyperops.ConstructionA

namespace Hyperops.Groups.Geometry

open Hyperops

theorem sqrt2_self_measuring : Real.sqrt 2 ^ 2 = 2 ∧ Real.sqrt 2 ^ 4 = 4 := by
  have h : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  refine ⟨h, ?_⟩
  have : Real.sqrt 2 ^ 4 = (Real.sqrt 2 ^ 2) ^ 2 := by ring
  rw [this, h]; norm_num

theorem lse_base_forced {b : ℝ} (hb : 0 < b) : 2 * b ^ 2 = b ^ 4 ↔ b ^ 2 = 2 := by
  have hb2 : 0 < b ^ 2 := by positivity
  constructor
  · intro h
    have : b ^ 2 * (b ^ 2 - 2) = 0 := by nlinarith
    rcases mul_eq_zero.mp this with h0 | h0
    · linarith
    · linarith
  · intro h
    have : b ^ 4 = (b ^ 2) ^ 2 := by ring
    rw [this, h]; norm_num

/-- The derivative of `Φ_q`. -/
noncomputable def dΦ (q x : ℝ) : ℝ := (1 - q) + q / x

theorem elasticity (q : ℝ) {L : ℝ} (hL : 0 < L) :
    L * dΦ q L - Φ q L = q * (1 - Real.log L) := by
  simp only [dΦ, Φ]
  field_simp
  ring

theorem midpoint_two_four (q : ℝ) : Φ q 4 = 2 * Φ q 2 := by
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    have : (4 : ℝ) = 2 ^ 2 := by norm_num
    rw [this, Real.log_pow]; norm_num
  simp only [Φ]
  rw [h4]; ring

theorem wedge_pencil (q q' : ℝ) : (1 - q) * q' - q * (1 - q') = q' - q := by ring

/-- The sl₂ law `F_τ` transported so that its identity is `e`. -/
noncomputable def lawE (τ e a b : ℝ) : ℝ := e + ((a - e) + (b - e)) / (1 - τ * (a - e) * (b - e))

theorem two_two_iff (τ e : ℝ) (hd : 1 - τ * (2 - e) * (2 - e) ≠ 0) :
    lawE τ e 2 2 = 4 ↔ e = τ * (4 - e) * (2 - e) ^ 2 := by
  unfold lawE
  constructor
  · intro h
    have h' : ((2 - e) + (2 - e)) / (1 - τ * (2 - e) * (2 - e)) = 4 - e := by linarith
    rw [div_eq_iff hd] at h'
    nlinarith [h']
  · intro h
    have h' : ((2 - e) + (2 - e)) / (1 - τ * (2 - e) * (2 - e)) = 4 - e := by
      rw [div_eq_iff hd]
      nlinarith [h]
    linarith

/-- The `ε = 1` rung of the Aff(1) projection: `a ⋆ b = a + a b`. -/
def affStar (a b : ℝ) : ℝ := a + a * b

theorem aff_rung_noncomm : affStar 1 2 ≠ affStar 2 1 := by
  norm_num [affStar]

theorem aff_rung_nonassoc : affStar (affStar 1 1) 1 ≠ affStar 1 (affStar 1 1) := by
  norm_num [affStar]

end Hyperops.Groups.Geometry

#print axioms Hyperops.Groups.Geometry.two_two_iff
#print axioms Hyperops.Groups.Geometry.elasticity
#print axioms Hyperops.Groups.Geometry.midpoint_two_four
#print axioms Hyperops.Groups.Geometry.sqrt2_self_measuring
