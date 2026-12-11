/-
# The fourth strip: clean algebraic lemmas

Informal source: `claudes_corner/notes/opgroups2/pentation.md`.

* `phi_four_eq_two_phi_two`: `Φ_q(4) = 2 Φ_q(2)` for every `q`, so `M_q(2,2) = 4` and, through the fold
  identities `T⁽⁴⁾_q(a,2) = T_q(a,a)`, `T_q(a,2) = M_q(a,a)`, `2[4+q]2 = 2[3+q]2 = 2[2+q]2 = 4`.
* `rung_four_witness`: the strip-3 value at height `-1` is `Φ_q(1)/Φ_q(a) = (1-q)/Φ_q(a)`; it vanishes
  (the strip-4 value at height `-1`) iff `q = 1`.  This is the witness in the rung-4 stack-of-strips theorem.
* `inflection_split`: the exact identity behind the wobble × profile reduction of Q7.1:
  with `T = Π ∘ w`, `w = e^u`, `T''/T' = u' (D - R)`, `D = 1 + u''/u'^2`, `R = -w Π''/Π'`.
* `profile_transport`: differentiating `Π(μ w) = g(Π(w))` twice, `R(μ w) = R(w) - w Π'(w) g''/g'`;
  with `g'' < 0 < g'`, `Π' > 0`, `w > 0` the profile strictly increases along `w ↦ μ w`.
-/
import Mathlib

namespace Hyperops.Groups.Pentation

open Real

/-- `Φ_q(4) = 2 Φ_q(2)`, `Φ_q(x) = (1-q) x + q log x`: the pencil fixes `2 ∘ 2 = 4` at every rank. -/
theorem phi_four_eq_two_phi_two (q : ℝ) :
    (1 - q) * 4 + q * Real.log 4 = 2 * ((1 - q) * 2 + q * Real.log 2) := by
  have : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; push_cast; ring
  rw [this]; ring

/-- Rung-4 witness: `T_q(a,-1) = Φ_q(1)/Φ_q(a)` vanishes iff `q = 1`. -/
theorem rung_four_witness (q c : ℝ) (hc : c ≠ 0) :
    ((1 - q) * 1 + q * Real.log 1) / c = 0 ↔ q = 1 := by
  rw [Real.log_one, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h hc
  · intro h; left; rw [h]; ring

/-- The inflection split: `T' = P₁ w'`, `T'' = P₂ w'^2 + P₁ w''`, `w' = u' w`, `w'' = (u'' + u'^2) w`
give `T''/T' = u' (D - R)` with `D = 1 + u''/u'^2`, `R = -w P₂/P₁`. -/
theorem inflection_split (P₁ P₂ w u₁ u₂ : ℝ) (hP : P₁ ≠ 0) (hw : w ≠ 0) (hu : u₁ ≠ 0) :
    (P₂ * (u₁ * w) ^ 2 + P₁ * ((u₂ + u₁ ^ 2) * w)) / (P₁ * (u₁ * w))
      = u₁ * ((1 + u₂ / u₁ ^ 2) - (-(w * P₂ / P₁))) := by
  field_simp
  ring

/-- Profile transport along the multiplicative orbit of the Poincaré function. -/
theorem profile_transport (μ w P₁ P₂ Q₁ Q₂ g₁ g₂ : ℝ) (hμ : 0 < μ) (hw : 0 < w) (hP : 0 < P₁)
    (hg₁ : 0 < g₁) (hQ : Q₁ ≠ 0)
    (h1 : μ * Q₁ = g₁ * P₁) (h2 : μ ^ 2 * Q₂ = g₂ * P₁ ^ 2 + g₁ * P₂) :
    -(μ * w) * Q₂ / Q₁ = -w * P₂ / P₁ - w * P₁ * g₂ / g₁ := by
  have hQ1 : Q₁ = g₁ * P₁ / μ := by field_simp; linarith
  have hQ2 : Q₂ = (g₂ * P₁ ^ 2 + g₁ * P₂) / μ ^ 2 := by field_simp; linarith
  subst hQ1; subst hQ2
  field_simp
  ring

/-- ... and with `g₂ < 0` the profile strictly increases along `w ↦ μ w`. -/
theorem profile_increases (μ w P₁ P₂ Q₁ Q₂ g₁ g₂ : ℝ) (hμ : 0 < μ) (hw : 0 < w) (hP : 0 < P₁)
    (hg₁ : 0 < g₁) (hg₂ : g₂ < 0) (hQ : Q₁ ≠ 0)
    (h1 : μ * Q₁ = g₁ * P₁) (h2 : μ ^ 2 * Q₂ = g₂ * P₁ ^ 2 + g₁ * P₂) :
    -w * P₂ / P₁ < -(μ * w) * Q₂ / Q₁ := by
  rw [profile_transport μ w P₁ P₂ Q₁ Q₂ g₁ g₂ hμ hw hP hg₁ hQ h1 h2]
  have : 0 < -(w * P₁ * g₂ / g₁) := by
    rw [neg_pos]; apply div_neg_of_neg_of_pos _ hg₁
    exact mul_neg_of_pos_of_neg (mul_pos hw hP) hg₂
  linarith

end Hyperops.Groups.Pentation
